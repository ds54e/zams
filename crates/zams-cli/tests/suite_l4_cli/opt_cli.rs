//! Real executable, fresh deck and an independent primal DC solve.
#![forbid(unsafe_code)]

use crate::{
    json::{parse, Json},
    test_dir,
};
use std::{fs, path::PathBuf, process::Command};
use zams_cli::pdk_install::{hex, sha256_bytes};

struct Case(PathBuf);

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("opt-cli"));
        fs::write(case.0.join("case.sp"), deck).unwrap();
        case
    }

    fn run(&self, args: &[&str], code: i32) -> String {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
        if code == 0 {
            assert!(output.stderr.is_empty(), "{output:?}");
        }
        String::from_utf8(output.stdout).unwrap()
    }

    fn check_input_error(&self, cmd: &str, diagnostic: &str) {
        for threads in [1, 4] {
            let args = format!("{cmd} --threads {threads} --json");
            let report = parse(&self.run(&args.split_whitespace().collect::<Vec<_>>(), 3));
            assert_eq!(report["exit_code"].number(), 3.);
            assert!(report["runs"].array().is_empty());
            let error = &report["diagnostics"].array()[0];
            assert_eq!(error["code"].string(), "INPUT");
            let message = error["message"].string();
            assert!(message.contains(diagnostic), "{cmd}: {message}");
        }
    }

    fn dc(&self, settings: &[&str]) -> [f64; 2] {
        let args = [
            &["dc", "case.sp", "--probe", "v(out),i(vdd)", "--json"][..],
            settings,
        ]
        .concat();
        let doc = parse(&self.run(&args, 0));
        let point = &doc["runs"].array()[0]["table"]["rows"].array()[0];
        [point.at(0), point.at(1)]
    }

    fn optimize(&self, threads: &str) -> String {
        self.run(
            &[
                "opt",
                "case.sp",
                "--param",
                "top=500:2k",
                "--param",
                "bot=500:3k",
                "--objective",
                "(v(out)-600m)^2;v(out)>=580m;v(out)<=620m;i(vdd)>=-800u",
                "--budget",
                "64",
                "--threads",
                threads,
                "--json",
            ],
            0,
        )
    }
}

const DIVIDER: &str = "* diode loaded divider
.param top=1.6k bot=900
.options reltol=1e-10 abstol=1e-15 vntol=1e-12
Vdd rail 0 1.2
Rtop rail out {top}
Rbot out 0 {bot}
D1 out 0 junction
.model junction D(is=1e-14 n=1)
.op
.print dc v(out)
.save v(out)
.end
";

// These study commands build solver templates directly. Use one deck so
// their input diagnostics and nominal operating points can be compared.
#[test]
fn study_commands_agree_on_spice_validation_and_divider_voltage() {
    let commands = [
        "opt case.sp --param drive=0.5:2 --objective v(out) --budget 16",
        "yield case.sp --vary drive=0.05 --node out --lower 0.62 --samples 512 --target-sigma 0.5",
        "fork zoom case.sp --from 1n --to 4n --step 1n --probe v(out)",
        "delta case.sp case.sp",
    ];
    let divider = |upper: &str| {
        Case::new(&format!(
            "* divider\n.param drive=1\nV1 in 0 {{drive}}\n{upper}\n\
             R2 out 0 3k\n.tran 1n 8n\n.end\n"
        ))
    };
    for (upper, message) in [
        (
            ".options rseries=10\nR1 in out 1k",
            "unknown .options name rseries",
        ),
        ("R1 in out 1k\nr1 in out 2k", "duplicate element r1"),
        (
            ".model dm d is=1p\n.model DM d is=2p\nR1 in out 1k",
            "duplicate .model dm",
        ),
        (
            ".model dm d is=1p IS=2p\nR1 in out 1k",
            ".model dm: duplicate model parameter is",
        ),
    ] {
        let b = divider(upper);
        for cmd in commands {
            let args = format!("{cmd} --json");
            let report = b.run(&args.split_whitespace().collect::<Vec<_>>(), 3);
            assert!(
                report.contains(message) && report.contains(":4"),
                "{cmd}: {report}"
            );
            if message.starts_with("duplicate") {
                assert!(
                    report.contains("first defined at") && report.contains(":5:"),
                    "{cmd}: {report}"
                );
            }
            assert!(parse(&report)["runs"].array().is_empty());
        }
    }
    for (upper, expected) in [
        ("R1 in out 1k m=2 M=3", 0.9),
        (
            ".options ITL2=50 itl3=4 itl5=5000 itl6=10 pivrel=1e-3 srcsteps=10 nomod noinit noopiter\n\
             .subckt cell a b\nR1 a b 1k\n.ends\nX1 in out cell m=2 M=3",
            0.9,
        ),
        (
            ".subckt cell a b\nR1 a b 1k tc1=.005\n.option tnom=60\n.ends\nX1 in out cell",
            3000. / 3835.,
        ),
        (".param temper=77\nR1 in out 1k tc1=5m", 3000. / 4250.),
        (".param temper=77\n.temp {temper}\nR1 in out 1k tc1=5m", 3000. / 4250.),
        (".param temper=77\n.options temp={temper}\nR1 in out 1k tc1=5m", 3000. / 4250.),
        (".step param temper list 77\nR1 in out 1k tc1=5m", 3000. / 4250.),
    ] {
        let b = divider(upper);
        for cmd in commands {
            let run = |n| {
                let args = format!("{cmd} --threads {n} --json");
                b.run(&args.split_whitespace().collect::<Vec<_>>(), 0)
            };
            let serial = run(1);
            assert_eq!(serial, run(4), "{cmd}");
            assert_eq!(serial, run(8), "{cmd}");
            let doc = parse(&serial);
            let summary = &doc["summary"];
            let value = match doc["command"].string() {
                "opt" => summary["initial_objective"].number(),
                "yield" => summary["nominal_value"].number(),
                "fork" => doc["runs"].array()[0]["final_v"].number(),
                "delta" => summary["endpoints"]["v(out)"].number(),
                _ => unreachable!(),
            };
            assert!((value - expected).abs() < 1e-14, "{cmd}: {serial}");
        }
    }
}

#[test]
fn op_delta_and_opt_reject_duplicate_model_keys_before_solving() {
    let circuit = |model: &str| {
        Case::new(&format!(
            "* diode\n.param drive=1\nV1 in 0 {{drive}}\nR1 in out 1k\nD1 out 0 dm\n\
             C1 out 0 1p\n.model dm {model}\n.tran 1n 20n\n.end\n"
        ))
    };
    let valid = circuit("d is=1e-14");
    for cmd in [
        "op case.sp",
        "delta case.sp case.sp",
        "opt case.sp --param drive=0.5:2 --objective v(out) --budget 16",
    ] {
        for model in ["d is=1e-14 is=1e-10", "D(IS=1e-14,\n+ is=1e-10)"] {
            circuit(model).check_input_error(cmd, ":7: .model dm: duplicate model parameter is");
        }
        let voltage = |threads| {
            let args = format!("{cmd} --threads {threads} --json");
            let report = parse(&valid.run(&args.split_whitespace().collect::<Vec<_>>(), 0));
            match report["command"].string() {
                "op" => report["runs"].array()[0]["table"]["rows"].array()[0].at(1),
                "delta" => report["summary"]["endpoints"]["v(out)"].number(),
                "opt" => report["summary"]["initial_objective"].number(),
                _ => unreachable!(),
            }
        };
        let serial = voltage(1);
        assert!((serial - 0.62944).abs() < 1e-5, "{cmd}: {serial}");
        assert_eq!(serial.to_bits(), voltage(4).to_bits(), "{cmd}");
    }
}

#[test]
fn commands_locate_duplicate_model_keys_in_spice_and_spectre() {
    for (deck, diagnostic) in [
        (
            "* divider\n.param drive=1\n.model rm r rsh=100 RSH=200\n\
             V1 in 0 {drive}\nR1 in out 1k\nR2 out 0 3k\n.tran 1n 8n\n.end",
            ":3: .model rm: duplicate model parameter rsh",
        ),
        (
            "simulator lang=spectre\nparameters drive=1\nmodel rm resistor rsh=100 rsh=200\n\
             V1 (in 0) vsource dc=drive\nR1 (in out) resistor r=1k\nR2 (out 0) resistor r=3k\n\
             tran1 tran stop=8n step=1n",
            ":3: model rm: duplicate parameter rsh",
        ),
    ] {
        let case = Case::new(deck);
        for cmd in [
            "op case.sp",
            "dc case.sp",
            "ac case.sp --probe v(out)",
            "sim case.sp --probe v(out)",
            "noise case.sp",
            "stb case.sp",
            "mc case.sp --runs 2 --probe v(out)",
            "delta case.sp case.sp",
            "opt case.sp --param drive=0.5:2 --objective v(out) --budget 16",
            "yield case.sp --vary drive=0.05 --node out --lower 0.62 --samples 512 --target-sigma 0.5",
        ] {
            case.check_input_error(cmd, diagnostic);
        }
    }
}

#[test]
fn opt_rejects_temperature_aliases_of_swept_parameters() {
    for (sweep, parameter) in [
        (".step temp list 27", "temper"),
        (".step param temper list 27", "temp"),
        (".temp 27 77", "temper"),
    ] {
        let case = Case::new(&format!(
            "* temperature\n.param temper=50\n{sweep}\nV1 out 0 {{temper}}\n.op"
        ));
        let mut args = format!("opt case.sp --param {parameter}=0:100 --objective v(out) --json");
        if sweep.starts_with(".temp") {
            args.push_str(" --mode minimax-pvt");
        }
        let report = case.run(&args.split_whitespace().collect::<Vec<_>>(), 2);
        assert!(report.contains("cannot optimize"), "{report}");
    }
}

#[test]
fn temper_corners_change_minimax_feasibility_and_yield_nominal() {
    let divider = |cards| {
        Case::new(&format!(
            "temperature corners\n.param ra=1k vs=1\nV1 in 0 {{vs}}\nR1 in out {{ra}}\n\
             R2 out 0 1k tc1=5m\n{cards}\n.op\n.end"
        ))
    };
    let run = |case: &Case, command: &str, threads, code| {
        let args = format!("{command} --threads {threads} --json");
        case.run(&args.split_whitespace().collect::<Vec<_>>(), code)
    };
    let corners = divider(".step param TeMpEr list 27 77");
    let opt = "opt case.sp --mode minimax-pvt --param ra=999:1001 --budget 40 --objective";
    let feasible = format!("{opt} v(out);v(out)<=0.58");
    let serial = run(&corners, &feasible, 1, 0);
    assert_eq!(serial, run(&corners, &feasible, 4, 0));
    let report = parse(&serial);
    let summary = &report["summary"];
    let ra = summary["parameters"]["ra"].number();
    assert_eq!(summary["corners"].array().len(), 2);
    for (row, r2) in summary["corners"].array().iter().zip([1000., 1250.]) {
        assert!((row["objective"].number() - r2 / (ra + r2)).abs() < 1e-14);
    }
    assert_eq!(summary["active_objective_corners"].at(0), 1.);
    let infeasible = format!("{opt} v(out);v(out)<=0.52");
    let hot = divider(".param temper=77");
    let signoff =
        "yield case.sp --node out --vary vs=10m --upper 0.54 --samples 512 --target-sigma 3";
    for threads in [1, 4] {
        assert!(run(&corners, &infeasible, threads, 4).contains("feasibility"));
        assert!(run(&hot, signoff, threads, 4).contains("strictly safe nominal"));
    }
}

#[test]
fn spectre_options_accept_report_controls_and_reject_unknown_names() {
    let circuit = "simulator lang=spectre\n\
        simOpts options digits=8 cols=80 maxwarns=5 reltol=1e-4\n\
        V1 (in 0) vsource dc=1\nR1 (in out) resistor r=1k\nR2 (out 0) resistor r=3k";
    let args = ["op", "case.sp", "--json"];
    let doc = parse(&Case::new(circuit).run(&args, 0));
    assert_eq!(
        doc["runs"].array()[0]["table"]["rows"].array()[0].at(1),
        0.75
    );

    let invalid = circuit.replace("cols=80", "cols=80 rseries=10");
    let report = Case::new(&invalid).run(&args, 3);
    assert!(
        report.contains("rseries") && report.contains(":2:"),
        "{report}"
    );
    assert!(parse(&report)["runs"].array().is_empty());
}

#[test]
fn mixed_language_operating_point_uses_subcircuit_tnom() {
    let b = Case::new(
        "simulator lang=spectre\nsimulator lang=spice\n\
         V1 in 0 1\n.subckt cell a b\nR1 a b 1k tc1=.005\n.options tnom=60\n.ends\n\
         X1 in out cell\nR2 out 0 3k\n.end\n",
    );
    let doc = parse(&b.run(&["op", "case.sp", "--json"], 0));
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(table["columns"].array()[1]["name"].string(), "v(out)");
    assert!((table["rows"].array()[0].at(1) - 3000. / 3835.).abs() < 1e-14);
}

#[test]
fn nonlinear_diode_sizing_replays_in_dc() {
    let b = Case::new(DIVIDER);
    let [start, _] = b.dc(&[]);
    let raw = b.optimize("1");
    let report = parse(&raw);
    assert_eq!(report["schema"].string(), "zams.result/2");
    assert_eq!(report["status"].string(), "PASS");
    assert!(report["diagnostics"].array().is_empty());
    let s = &report["summary"];
    assert!(matches!(s["converged"], Json::True));
    let top = s["parameters"]["top"].number();
    let bot = s["parameters"]["bot"].number();
    assert!((500.0..=2000.).contains(&top) && (500.0..=3000.).contains(&bot));
    let [v, i] = b.dc(&[
        "--set",
        &format!("top={top}"),
        "--set",
        &format!("bot={bot}"),
    ]);
    let objective = s["objective"].number();
    assert!((s["initial_objective"].number() - (start - 0.6).powi(2)).abs() < 1e-10);
    assert!(
        start < 0.58 && objective < 1e-8 * (start - 0.6).powi(2),
        "{raw}"
    );
    assert!((objective - (v - 0.6).powi(2)).abs() < 1e-12);
    assert!((v - s["responses"]["v(out)"].number()).abs() < 1e-9);
    assert!((i - s["responses"]["i(vdd)"].number()).abs() < 1e-12);
    let checks = report["checks"].array();
    assert_eq!(checks.len(), 5);
    for (name, expected) in [
        ("top", (top - 500.).min(2000. - top)),
        ("bot", (bot - 500.).min(3000. - bot)),
        ("v(out)>=580m", v - 0.58),
        ("v(out)<=620m", 0.62 - v),
        ("i(vdd)>=-800u", i + 8e-4),
    ] {
        let margin = s["constraint_margins"][name].number();
        assert!(margin >= 0. && (margin - expected).abs() < 1e-9);
        assert!(checks.iter().any(|c| c["name"].string() == name
            && c["status"].string() == "PASS"
            && c["margin"].number() == margin));
    }
    let evaluations = s["evaluations"].number();
    assert!(evaluations > 9. && evaluations <= 64.);
    assert_eq!(evaluations, s["circuit_evaluations"].number());
    let digest = s["sha256"].string();
    let summary = raw
        .split_once(r#""summary":"#)
        .unwrap()
        .1
        .split_once(r#","runs":"#)
        .unwrap()
        .0;
    let canonical = summary.replace(&format!(r#","sha256":"{digest}""#), "");
    assert_eq!(hex(&sha256_bytes(canonical.as_bytes())), digest);
    println!("v(out) {start} -> {v} V in {evaluations} designs, sha256 {digest}");
}

#[test]
fn deterministic_workers_and_fail_closed_usage() {
    let b = Case::new(DIVIDER);
    assert_eq!(b.optimize("1"), b.optimize("4"));
    for (args, reason) in [
        (
            vec!["case.sp", "--param", "top=2k:500", "--objective", "v(out)"],
            "bounds",
        ),
        (
            vec!["case.sp", "--param", "top=1k:1k", "--objective", "v(out)"],
            "bounds",
        ),
        (
            vec![
                "absent.sp",
                "--param",
                "top=500:2k",
                "--objective",
                "v(out)",
            ],
            "missing",
        ),
        (
            vec!["--param", "top=500:2k", "--objective", "v(out)"],
            "missing SPICE deck",
        ),
        (vec![], "missing SPICE deck"),
        (
            vec!["case.sp", "--param", "top=500:2k"],
            "missing --objective",
        ),
        (vec!["--no-such-option"], "unknown option"),
        (vec!["case.sp", "--budget", "0"], "--budget"),
        (vec!["case.sp", "--threads", "0"], "--threads"),
    ] {
        let args = [&["opt"][..], &args, &["--json"]].concat();
        let report = parse(&b.run(&args, 2));
        assert_eq!(report["command"].string(), "opt");
        assert_eq!(report["status"].string(), "ERROR");
        assert_eq!(report["exit_code"].number(), 2.);
        assert!(report["runs"].array().is_empty());
        let diagnostics = report["diagnostics"].array();
        assert_eq!(diagnostics.len(), 1);
        assert_eq!(diagnostics[0]["code"].string(), "USAGE");
        assert!(
            diagnostics[0]["message"].string().contains(reason),
            "{diagnostics:?}"
        );
    }
}

#[test]
fn malformed_scalars_and_limits_are_usage_errors() {
    let b = Case::new(DIVIDER);
    for (param, objective, extra) in [
        ("top=bad:2k", "v(out)", &[][..]),
        ("top=500:1e999", "v(out)", &[]),
        ("top=500:2k:0", "v(out)>=0.5", &["--sigma", "6"]),
        ("top=500:2k:NaN", "v(out)>=0.5", &["--sigma", "6"]),
        ("top=500:2k:1", "v(out)>=0.5", &["--sigma", "inf"]),
        ("top=500:2k:1", "v(out)>=0.5", &["--sigma", "-1"]),
        ("top=500:2k", "v(out)=NaN", &[]),
        ("top=500:2k", "v(out);v(out)<0.6", &[]),
        ("top=500:2k", "v(out);v(out)>=1e999", &[]),
        ("top=500:2k", "v(out);v(out)>=0.6;v(out)<=0.5", &[]),
        ("top=500:2k", "v(out);v(out)<=0.5;v(out)<=0.6", &[]),
    ] {
        let args = [
            &[
                "opt",
                "case.sp",
                "--param",
                param,
                "--objective",
                objective,
                "--json",
            ][..],
            extra,
        ]
        .concat();
        let report = parse(&b.run(&args, 2));
        assert_eq!(report["diagnostics"].array()[0]["code"].string(), "USAGE");
        assert_eq!(report["exit_code"].number(), 2.);
    }
}

#[test]
fn local_backtracks_respect_budget_and_binding_limits() {
    let b = Case::new(DIVIDER);
    // The target lies above the allowed window. The best feasible design
    // remains available even when the budget expires during a line search.
    let args = [
        "opt",
        "case.sp",
        "--method",
        "sqp",
        "--param",
        "top=500:2k",
        "--param",
        "bot=500:3k",
        "--objective",
        "v(out)=0.7;v(out)<=0.5",
        "--budget",
        "6",
    ];
    let text = b.run(&args, 0);
    let doc = parse(&b.run(&[&args[..], &["--json"]].concat(), 0));
    let s = &doc["summary"];
    assert_eq!(s["evaluations"].number(), 6.);
    assert!(matches!(s["converged"], Json::False));
    let warning = &doc["diagnostics"].array()[0];
    assert_eq!(warning["code"].string(), "OPT_NOT_CONVERGED");
    assert_eq!(warning["severity"].string(), "warning");
    assert!(s["objective"].number() < s["initial_objective"].number());
    assert!(s["responses"]["v(out)"].number() <= 0.5);
    assert!(text.contains(&format!("sha256={}", s["sha256"].string())));
    let failed = parse(&b.run(
        &[
            "opt",
            "case.sp",
            "--param",
            "top=500:2k",
            "--objective",
            "v(out)=0.6;v(out)>=580m",
            "--budget",
            "1",
            "--json",
        ],
        1,
    ));
    assert_eq!(failed["status"].string(), "FAIL");
    assert_eq!(failed["summary"]["evaluations"].number(), 1.);
    assert!(failed["summary"]["constraint_margins"]["v(out)>=580m"].number() < 0.);
}

const POWER_SWITCH: &str = "smallest PMOS power switch with a limited drop
.param w=11m
Vdd vdd 0 1.8
M1 out 0 vdd vdd p w={w} l=0.18u
RL out 0 18
Varea area 0 {w}
.model p pmos(level=1 vto=-0.45 kp=80u)
.op
.end";

#[test]
fn issue_2106_tight_budget_preserves_the_feasible_start_across_retries() {
    let b = Case::new(&POWER_SWITCH.replace("11m", "95m"));
    // At evaluation 12 the second penalty has reached the feasible 100 mm
    // upper bound, but has yet to improve on the initial 95 mm design.
    let result = parse(&b.run(
        &[
            "opt",
            "case.sp",
            "--method",
            "sqp",
            "--param",
            "w=10m:100m",
            "--objective",
            "v(area);v(out)>=1.7982",
            "--budget",
            "12",
            "--json",
        ],
        0,
    ));
    let s = &result["summary"];
    assert_eq!(s["evaluations"].number(), 12.);
    assert_eq!(s["circuit_evaluations"].number(), 12.);
    assert!(matches!(s["converged"], Json::False));
    assert!(s["constraint_margins"]["v(out)>=1.7982"].number() >= 0.);
    assert_eq!(s["initial_objective"].number(), 0.095);
    assert!(s["objective"].number() <= s["initial_objective"].number());
    assert!(s["parameters"]["w"].number() <= 0.095);
}

#[test]
fn issue_2106_switch_width_is_invariant_to_supply_offset() {
    let drop = 1.8e-3;
    let width = (1.7982 / 18.) * 0.18e-6 / (80e-6 * drop * (1.35 - drop / 2.));
    for initial in ["11m", "50m"] {
        let b = Case::new(&POWER_SWITCH.replace("11m", initial));
        for method in ["dbo", "sqp"] {
            for limit in ["v(out)>=1.7982", "v(vdd,out)<=1.8m"] {
                let report = parse(&b.run(
                    &[
                        "opt",
                        "case.sp",
                        "--method",
                        method,
                        "--param",
                        "w=10m:100m",
                        "--objective",
                        &format!("v(area);{limit}"),
                        "--budget",
                        "100",
                        "--json",
                    ],
                    0,
                ));
                let s = &report["summary"];
                assert!(s["evaluations"].number() <= 100.);
                // Known gap: subtracting the two near-1.8 V nodes resolves
                // the optimum width but can stall SQP in the 1.8 mV hinge.
                if limit == "v(out)>=1.7982" {
                    assert!(matches!(s["converged"], Json::True), "{s:?}");
                } else if matches!(s["converged"], Json::False) {
                    assert!(report["diagnostics"]
                        .array()
                        .iter()
                        .any(|d| d["code"].string() == "OPT_NOT_CONVERGED"));
                }
                assert_eq!(s["evaluations"].number(), s["circuit_evaluations"].number());
                assert!(s["constraint_margins"][limit].number() >= 0.);
                assert!(
                    (s["parameters"]["w"].number() / width - 1.).abs() < 1e-5,
                    "{s:?}"
                );
            }
        }
    }

    // The local minimum at 10 mm consumes two evaluations. The next one
    // starts the new penalty and must still fit inside the original budget.
    let b = Case::new(POWER_SWITCH);
    let result = parse(&b.run(
        &[
            "opt",
            "case.sp",
            "--method",
            "sqp",
            "--param",
            "w=10m:100m",
            "--objective",
            "v(area);v(out)>=1.7982",
            "--budget",
            "3",
            "--json",
        ],
        1,
    ));
    let s = &result["summary"];
    assert_eq!(s["evaluations"].number(), 3.);
    assert_eq!(s["circuit_evaluations"].number(), 3.);
    assert!(matches!(s["converged"], Json::False));
    assert!(s["constraint_margins"]["v(out)>=1.7982"].number() < 0.);
}

#[test]
fn sqp_converges_at_a_binding_voltage_limit() {
    let b = Case::new(DIVIDER);
    for (extra, target, limit, sign) in [
        (&["--param", "bot=500:3k"][..], 0.7, "v(out)<=0.5", -1.),
        (&[][..], 0.4, "v(out)>=0.5", 1.),
    ] {
        let objective = format!("v(out)={target};{limit}");
        let args = [
            &["opt", "case.sp", "--method", "sqp", "--param", "top=500:2k"][..],
            extra,
            &["--objective", &objective, "--budget", "64", "--json"],
        ]
        .concat();
        let raw = b.run(&args, 0);
        let doc = parse(&raw);
        let s = &doc["summary"];
        assert!(matches!(s["converged"], Json::True), "{raw}");
        assert!(s["evaluations"].number() < 64., "{raw}");
        assert!(doc["diagnostics"].array().is_empty());
        let v = s["responses"]["v(out)"].number();
        let margin = sign * (v - 0.5);
        assert!((0.0..1e-7).contains(&margin), "{raw}");
        assert_eq!(s["constraint_margins"][limit].number(), margin);
        assert!((s["objective"].number() - (v - target).powi(2)).abs() < 1e-14);
    }
}

fn bias_resistor(start: &str) -> Case {
    Case::new(&format!(
        "bias resistor
.param rb={start}
V1 vdd 0 1
R1 vdd s {{rb}}
Vs s 0 0
H1 y 0 Vs 1meg
.op
.end"
    ))
}

#[test]
fn sqp_rechecks_small_gradients_when_merit_is_just_above_tolerance() {
    let b = bias_resistor("20k");
    let run = |budget| {
        let args = format!("opt case.sp --method sqp --param rb=1k:100meg --objective i(vs)=10u --budget {budget} --json");
        parse(&b.run(&args.split_whitespace().collect::<Vec<_>>(), 0))
    };
    // At the first quarter-box step the current is only 40 nA.
    let limited = run(2);
    assert!(matches!(limited["summary"]["converged"], Json::False));
    let report = run(100);
    let s = &report["summary"];
    assert!(matches!(s["converged"], Json::True), "{s:?}");
    assert!(
        (s["parameters"]["rb"].number() - 100_000.).abs() < 1.,
        "{s:?}"
    );
    assert!((s["responses"]["i(vs)"].number() / 10e-6 - 1.).abs() < 1e-5);
    assert!(s["circuit_evaluations"].number() <= 100.);
}

#[test]
fn steep_initial_slope_does_not_certify_a_missed_current_target() {
    for start in ["1k", "100"] {
        let b = bias_resistor(start);
        for (method, limit) in [("dbo", 9), ("sqp", 2)] {
            for (objective, probe, target) in
                [("i(vs)=10u", "i(vs)", 10e-6), ("v(y)=10", "v(y)", 10.)]
            {
                let run = |threads, budget| {
                    let args = format!("opt case.sp --method {method} --param rb=100:1meg --objective {objective} --budget {budget} --threads {threads} --json");
                    b.run(&args.split_whitespace().collect::<Vec<_>>(), 0)
                };
                let serial = run(1, 100);
                assert_eq!(serial, run(4, 100));
                let doc = parse(&serial);
                let s = &doc["summary"];
                assert!(matches!(s["converged"], Json::True), "{serial}");
                assert!(
                    (s["parameters"]["rb"].number() - 100_000.).abs() < 1.,
                    "{serial}"
                );
                assert!((s["responses"][probe].number() / target - 1.).abs() < 1e-5);
                assert!(s["evaluations"].number() <= 100.);
                assert_eq!(s["evaluations"].number(), s["circuit_evaluations"].number());

                let limited = parse(&run(1, limit));
                let s = &limited["summary"];
                assert!(matches!(s["converged"], Json::False));
                assert_eq!(s["evaluations"].number(), f64::from(limit));
            }
        }
    }
}

#[test]
fn sqp_rechecks_every_restart_within_the_solve_budget() {
    // Each quarter-box step reduces the gradient by more than 10^6.
    // The projected gradient in local units only vanishes at the lower bound.
    let b = Case::new("source\n.param drive=1\nV1 out 0 {drive}\nR1 out 0 1k\n.op\n.end");
    for budget in 2..=5 {
        let args = format!("opt case.sp --method sqp --param drive=0:1 --objective v(out)^64 --budget {budget} --json");
        let doc = parse(&b.run(&args.split_whitespace().collect::<Vec<_>>(), 0));
        let s = &doc["summary"];
        assert_eq!(s["circuit_evaluations"].number(), f64::from(budget));
        assert_eq!(s["evaluations"].number(), f64::from(budget));
        assert_eq!(
            s["parameters"]["drive"].number(),
            1. - 0.25 * f64::from(budget - 1)
        );
        assert_eq!(matches!(s["converged"], Json::True), budget == 5);
    }
}

#[test]
fn local_sqp_resolves_a_squared_current_error_in_amperes() {
    let b = Case::new(DIVIDER);
    let args = [
        "opt",
        "case.sp",
        "--method",
        "sqp",
        "--param",
        "top=500:2k",
        "--param",
        "bot=500:3k",
        "--objective",
        "i(vdd)=-600u",
        "--budget",
        "32",
        "--json",
    ];
    let report = parse(&b.run(&args, 0));
    let s = &report["summary"];
    assert!(s["evaluations"].number() > 1.);
    assert!(s["objective"].number() < 1e-16, "{s:?}");
    let current = s["responses"]["i(vdd)"].number();
    assert!((current + 600e-6).abs() < 1e-8);
}

#[test]
fn terminal_adjoint_combines_shared_scaled_resistors() {
    let b = Case::new(
        "* pulsed RC
.param r=2k c=2p
V1 in 0 pulse(0 1 0.1n 0.1n 0.1n 20n 40n)
R1 in x {r*0.25}
R2 x out {r*0.75}
C1 out 0 {c}
.tran 0.03n 3n
.end
",
    );
    let args = [
        "opt",
        "case.sp",
        "--method",
        "sqp",
        "--param",
        "r=1k:5k",
        "--param",
        "c=1p:3p",
        "--objective",
        "v(out)=0.8",
        "--budget",
        "32",
        "--json",
    ];
    let report = parse(&b.run(&args, 0));
    let s = &report["summary"];
    let tau = s["parameters"]["r"].number() * s["parameters"]["c"].number();
    // Closed-form response to a 100 ps linear ramp starting at 100 ps.
    // Allow 20 uV for transient integration error on the 30 ps grid.
    let v = 1. - tau / 1e-10 * (1e-10 / tau).exp_m1() * (-2.9e-9 / tau).exp();
    assert!((v - s["responses"]["v(out)"].number()).abs() < 2e-5);
    assert!(s["objective"].number() < 1e-10);
}

const PVT_DECK: &str = "* transient divider
.param vdd=1 r=2
.step param vdd list 0.9 1.1
.temp 27 50
Vdd rail 0 {vdd}
R1 rail out {r*1k}
R2 out 0 1k
C1 out 0 1p
.tran 1n 4n
.end
";
const PVT_ARGS: &[&str] = &[
    "opt",
    "case.sp",
    "--method",
    "pvt",
    "--param",
    "r=0.5:2.5",
    "--objective",
    "v(out)>=0.35;v(out)<=0.65",
];

#[test]
fn pvt_window_centers_the_worst_of_four_transient_corners() {
    let b = Case::new(PVT_DECK);
    let run = |n| b.run(&[PVT_ARGS, &["--threads", n, "--json"]].concat(), 0);
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let report = parse(&raw);
    let s = &report["summary"];
    // At equal resistance the two supply endpoints are 0.45 and 0.55 V.
    assert!(s["initial_objective"].number() < 0.);
    assert!((s["parameters"]["r"].number() - 1.).abs() < 1e-8);
    assert!((s["objective"].number() - 0.1).abs() < 1e-8);
    assert_eq!(
        s["circuit_evaluations"].number(),
        4. * s["evaluations"].number()
    );
    for i in 0..4 {
        assert!((s["constraint_margins"][&format!("corner[{i}]")].number() - 0.1).abs() < 1e-8);
    }
}

const SIGMA_DECK: &str = "* reference
.param ref=0.46
Vref in 0 {ref}
R1 in out 1k
R2 out 0 1k
.op
.end
";
const SIGMA_ARGS: &[&str] = &[
    "opt",
    "case.sp",
    "--param",
    "ref=0.4:0.6:0.01",
    "--sigma",
    "6",
    "--objective",
    "v(out)>=0.215;v(out)<=0.285",
];

#[test]
fn six_sigma_uses_dc_margin_adjoints() {
    let b = Case::new(SIGMA_DECK);
    let run = |n| b.run(&[SIGMA_ARGS, &["--threads", n, "--json"]].concat(), 0);
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let report = parse(&raw);
    let s = &report["summary"];
    // 10 mV input sigma gives 5 mV output sigma, centered 35 mV from either edge.
    assert!((s["initial_objective"].number() - 3.).abs() < 1e-8);
    assert!((s["parameters"]["ref"].number() - 0.5).abs() < 1e-8);
    assert!((s["objective"].number() - 7.).abs() < 1e-8);
    assert!((s["constraint_margins"]["beta>=6"].number() - 1.).abs() < 1e-8);
    assert!(s["circuit_evaluations"].number() > s["evaluations"].number());
}

#[test]
fn sigma_and_pvt_bound_actual_design_evaluations() {
    for (deck, args, budgets) in [
        (SIGMA_DECK, SIGMA_ARGS, &[1, 8, 40][..]),
        (PVT_DECK, PVT_ARGS, &[1, 5][..]),
    ] {
        let b = Case::new(deck);
        for &budget in budgets {
            // Both starting designs miss their specifications.
            let code = i32::from(budget == 1);
            let raw = b.run(
                &[args, &["--budget", &budget.to_string(), "--json"]].concat(),
                code,
            );
            let report = parse(&raw);
            let s = &report["summary"];
            let n = s["evaluations"].number();
            assert!((1.0..=f64::from(budget)).contains(&n), "{raw}");
            if budget == 1 {
                assert!(matches!(s["converged"], Json::False));
                assert_eq!(s["objective"].number(), s["initial_objective"].number());
                assert!(report["diagnostics"]
                    .array()
                    .iter()
                    .any(|d| d["code"].string() == "OPT_NOT_CONVERGED"));
            } else {
                assert!(s["objective"].number() > s["initial_objective"].number());
            }
            if args == PVT_ARGS {
                assert_eq!(s["circuit_evaluations"].number(), 4. * n);
            } else {
                assert!(s["circuit_evaluations"].number() > n);
            }
        }
    }
}

#[test]
fn pvt_reserves_vdd_even_without_a_supply_sweep() {
    let b = Case::new(&PVT_DECK.replace(".step param vdd list 0.9 1.1", ""));
    let report = parse(&b.run(
        &[
            "opt",
            "case.sp",
            "--method",
            "pvt",
            "--param",
            "VDD=0.8:1.2",
            "--objective",
            "v(out)>=0.35",
            "--json",
        ],
        2,
    ));
    let error = &report["diagnostics"].array()[0];
    assert_eq!(error["code"].string(), "USAGE");
    assert!(error["message"].string().contains("corner parameter vdd"));
}

const WCD_DECK: &str = "* divider with correlated resistance factors
.param size=1.12 top=1 bot=1
Vdd rail 0 1
Rtop rail out {1k*size*top}
Rbot out 0 {1k*bot}
.op
.end
";
const WCD_ARGS: &[&str] = &[
    "opt",
    "case.sp",
    "--mode",
    "wcd",
    "--param",
    "size=0.6:1.4",
    "--objective",
    "v(out)>=0.46;v(out)<=0.54",
    "--sigma",
    "6",
    "--process",
    "top,bot",
    "--covariance",
    "4e-4,2e-4;2e-4,4e-4",
];

#[test]
fn wcd_centers_correlated_divider_and_replays_both_certified_boundaries() {
    let b = Case::new(WCD_DECK);
    let run = |n| b.run(&[WCD_ARGS, &["--threads", n, "--json"]].concat(), 0);
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let doc = parse(&raw);
    assert_eq!(doc["status"].string(), "PASS");
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "wcd");
    assert_eq!(s["gradient_provenance"].string(), "dc_adjoint");
    assert_eq!(s["adjoint_engine"].string(), "Circuit::dc_sensitivity");
    assert!(matches!(s["converged"], Json::True), "{raw}");
    let size = s["parameters"]["size"].number();
    let start = s["initial_min_beta_sigma"].number();
    let beta = s["min_beta_sigma"].number();
    assert!(beta > start && beta > 6. && start < 6., "{raw}");
    assert!((size - 1.).abs() < 1e-9);
    assert!(s["min_tangent_curvature"].number() > 0.);
    assert_eq!(s["objective"].number(), beta);
    assert_eq!(s["initial_objective"].number(), start);
    assert_eq!(s["constraint_margins"]["beta>=6"].number(), beta - 6.);
    // The limit at V is the plane (1-V)*bot - V*size*top = 0.
    // Its variance includes the off-diagonal covariance twice.
    let distance = |v: f64, size: f64| {
        let (a, b) = (v * size, 1. - v);
        (b - a).abs() / (0.0004 * (a * a + b * b - a * b)).sqrt()
    };
    assert!((start - distance(0.46, 1.12)).abs() < 1e-8);
    assert_eq!(s["wcp"].array().len(), 2);
    for (p, v) in s["wcp"].array().iter().zip([0.46, 0.54]) {
        let d = p["beta_sigma"].number();
        assert!((d - distance(v, size)).abs() < 1e-8);
        assert!((p["u"].at(0).hypot(p["u"].at(1)) - d).abs() < 1e-10);
        assert!(p["kkt_residual"].number() <= 1e-10);
        assert!(p["g"].number().abs() <= 1e-12);
        assert!((p["min_tangent_curvature"].number() - 1.).abs() < 1e-7);
        let slope = (distance(v, size + 1e-6) - distance(v, size - 1e-6)) / 2e-6;
        assert!((p["gradient"]["size"].number() - slope).abs() < 1e-6);
        let [replay, _] = b.dc(&[
            "--set",
            &format!("size={size}"),
            "--set",
            &format!("top={}", p["s"]["top"].number()),
            "--set",
            &format!("bot={}", p["s"]["bot"].number()),
        ]);
        assert!((v - replay).abs() < 1e-10);
    }
    let text = b.run(WCD_ARGS, 0);
    assert_eq!(text.matches("wcp ").count(), 2);
    assert!(text.contains("min_tangent_curvature=") && text.contains("param size="));
    println!("WCD {start} -> {beta} sigma, size={size}, 1T = 4T");
}

const MINIMAX_DECK: &str = "* process and temperature dependent divider
.param size=1.45 p=1 vdd=1
.step param p list 0.9 1 1.1
.step param vdd list 0.9 1 1.1
.temp -40 25 90
Vdd rail 0 {vdd}
Rtop rail out {1k*size*p*(1+0.001*(temp-25))}
Rbot out 0 1k
.op
.end
";
const MINIMAX_ARGS: &[&str] = &[
    "opt",
    "case.sp",
    "--mode",
    "minimax-pvt",
    "--param",
    "size=0.5:1.6",
    "--objective",
    "v(out)=0.5;v(out)>=0.2;i(vdd)>=-2m",
];

#[test]
fn minimax_pvt_certifies_competing_extrema_on_all_27_dc_corners() {
    let b = Case::new(MINIMAX_DECK);
    let run = |n| b.run(&[MINIMAX_ARGS, &["--threads", n, "--json"]].concat(), 0);
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let doc = parse(&raw);
    assert_eq!(doc["status"].string(), "PASS");
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "minimax-pvt");
    assert_eq!(s["adjoint_engine"].string(), "Circuit::dc_design");
    assert!(matches!(s["converged"], Json::True));
    let size = s["parameters"]["size"].number();
    let start = s["initial_objective"].number();
    let worst = s["objective"].number();
    assert!(worst < start, "{raw}");
    assert_eq!(s["corners_total"].number(), 27.);
    assert_eq!(s["corners"].array().len(), 27);
    let active = &s["active_objective_corners"];
    assert_eq!(active.array().len(), 2, "{raw}");
    assert_eq!([active.at(0), active.at(1)], [6., 20.]);
    let mut baseline = 0_f64;
    let mut primal = 0_f64;
    let mut stationarity = 0.;
    let mut total = 0.;
    let mut min_v = f64::INFINITY;
    for (i, row) in s["corners"].array().iter().enumerate() {
        let coords = &row["coordinates"];
        let p = [0.9, 1., 1.1][i / 9];
        let rail = [0.9, 1., 1.1][(i / 3) % 3];
        let temp = [-40., 25., 90.][i % 3];
        assert_eq!(coords["p"].number(), p);
        assert_eq!(coords["vdd"].number(), rail);
        assert_eq!(coords["temp"].number(), temp);
        let factor = p * (1. + 0.001 * (temp - 25.));
        let v = rail / (1. + size * factor);
        min_v = min_v.min(v);
        let cost = (v - 0.5).powi(2);
        baseline = baseline.max((rail / (1. + 1.45 * factor) - 0.5).powi(2));
        primal = primal.max(cost);
        assert!((row["objective"].number() - cost).abs() < 1e-12);
        let weight = row["lambda"].number();
        assert_eq!(weight > 0., matches!(i, 6 | 20));
        total += weight;
        stationarity -= weight * 2. * (v - 0.5) * rail * factor / (1. + size * factor).powi(2);
    }
    assert!((total - 1.).abs() < 1e-10);
    assert!(stationarity.abs() <= 1e-7);
    assert!((start - baseline).abs() < 1e-12 && (worst - primal).abs() < 1e-12);
    assert!((s["constraint_margins"]["v(out)>=0.2"].number() - (min_v - 0.2)).abs() < 1e-12);
    assert!(s["kkt_stationarity_residual"].number() <= 1e-7);
    assert!(s["complementarity_residual"].number() <= 1e-9);
    assert_eq!(s["max_constraint_violation"].number(), 0.);
    let full = 27. * (1. + s["iterations"].number());
    let saved = 1. - s["adjoint_evals"].number() / full;
    assert!(saved > 0.5 && s["adjoint_pruning_ratio"].number() == saved);
    assert_eq!(s["corner_evals"].number(), 27. * s["evaluations"].number());
    // The same Cartesian product supplied on the command line has the
    // same ordered corner report and canonical optimization digest.
    let nominal = MINIMAX_DECK
        .lines()
        .filter(|s| !s.starts_with(".step") && !s.starts_with(".temp"))
        .collect::<Vec<_>>()
        .join("\n");
    let inline = Case::new(&nominal).run(
        &[
            MINIMAX_ARGS,
            &[
                "--corners",
                "p=0.9,1,1.1;vdd=0.9,1,1.1;temp=-40,25,90",
                "--json",
            ],
        ]
        .concat(),
        0,
    );
    assert_eq!(
        parse(&inline)["summary"]["sha256"].string(),
        s["sha256"].string()
    );
    let text = b.run(MINIMAX_ARGS, 0);
    assert!(text.contains("active corner[6]") && text.contains("active corner[20]"));
    assert!(text.contains("kkt_stationarity_residual=") && text.contains("adjoint_pruning_ratio="));
    println!("27 PVT corners, worst {start} -> {worst}, KKT {stationarity:e}, pruned {saved:.2}, 1T = 4T");
}

#[test]
fn robust_opt_rejects_bad_covariance_empty_corners_and_conflicting_flags() {
    let b = Case::new(WCD_DECK);
    let wcd = &WCD_ARGS[..WCD_ARGS.len() - 1];
    let no_matrix = &wcd[..wcd.len() - 1];
    let no_process = &no_matrix[..no_matrix.len() - 2];
    for (args, reason) in [
        ([wcd, &["1,2;2,1"]].concat(), "positive definite"),
        ([wcd, &["1,0;0.1,1"]].concat(), "asymmetric"),
        ([wcd, &["1,0;0"]].concat(), "covariance"),
        ([wcd, &["1,0;0,NaN"]].concat(), "covariance"),
        (no_matrix.to_vec(), "--covariance"),
        (no_process.to_vec(), "--process"),
        (
            [
                no_process,
                &["--process", "top,TOP", "--covariance", "1,0;0,1"],
            ]
            .concat(),
            "repeated",
        ),
        (
            [no_process, &["--process", "size", "--covariance", "1"]].concat(),
            "distinct",
        ),
        ([WCD_ARGS, &["--method", "sqp"]].concat(), "--method"),
        (MINIMAX_ARGS.to_vec(), "requires corners"),
        ([MINIMAX_ARGS, &["--corners", "typo=1,2"]].concat(), "typo"),
        (
            [MINIMAX_ARGS, &["--corners", "temp=-300,0"]].concat(),
            "temperature",
        ),
        (
            [MINIMAX_ARGS, &["--corners", "top=1,2;TOP=0.9"]].concat(),
            "duplicate",
        ),
        (
            [MINIMAX_ARGS, &["--corners", "temp="]].concat(),
            "--corners",
        ),
        (
            [MINIMAX_ARGS, &["--corners", "size=0.9,1.1"]].concat(),
            "swept parameter",
        ),
        ([MINIMAX_ARGS, &["--sigma", "6"]].concat(), "--sigma"),
    ] {
        let raw = b.run(&[args, vec!["--json"]].concat(), 2);
        let doc = parse(&raw);
        let diag = &doc["diagnostics"].array()[0];
        assert_eq!(diag["code"].string(), "USAGE");
        assert!(diag["message"].string().contains(reason), "{raw}");
    }
    let raw = b.run(&[WCD_ARGS, &["--budget", "1", "--json"]].concat(), 1);
    let doc = parse(&raw);
    assert_eq!(doc["status"].string(), "FAIL");
    assert_eq!(doc["summary"]["evaluations"].number(), 1.);
    assert!(matches!(doc["summary"]["converged"], Json::False));
    let raw =
        Case::new(MINIMAX_DECK).run(&[MINIMAX_ARGS, &["--budget", "1", "--json"]].concat(), 4);
    assert!(parse(&raw)["diagnostics"].array()[0]["message"]
        .string()
        .contains("budget"));
}

#[test]
fn wcd_curvature_matches_the_divider_with_correlated_supply_and_load() {
    let b = Case::new(
        "* source and load variation
.param scale=1.15 supply=1 load=1
Vdd rail 0 {supply}
Rtop rail out {scale*1k}
Rbot out 0 {1k*load}
.op
.end
",
    );
    let run = |n| {
        b.run(
            &[
                "opt",
                "case.sp",
                "--mode",
                "wcd",
                "--param",
                "scale=0.7:1.4",
                "--objective",
                "v(out)>=0.44;v(out)<=0.56",
                "--sigma",
                "6",
                "--process",
                "supply,load",
                "--covariance",
                "1e-4,-2e-5;-2e-5,1e-4",
                "--threads",
                n,
                "--json",
            ],
            0,
        )
    };
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let doc = parse(&raw);
    let s = &doc["summary"];
    assert!(s["initial_min_beta_sigma"].number() < 6. && s["min_beta_sigma"].number() > 6.);
    assert_eq!(s["wcp"].array().len(), 2);
    for (p, (v, sign)) in s["wcp"].array().iter().zip([(0.44, -1.), (0.56, 1.)]) {
        // On the boundary q = supply*load - v*(scale+load) = 0 the
        // positive divider denominator cancels from the curvature.
        // Rotate L' grad(q) by 90 degrees, then map the unit tangent
        // back with L. The only nonzero Hessian entries are cross terms.
        let supply = p["s"]["supply"].number();
        let load = p["s"]["load"].number();
        let l22 = 0.000096_f64.sqrt();
        let a = 0.01 * load - 0.002 * (supply - v);
        let b = l22 * (supply - v);
        let norm = a.hypot(b);
        let ds = -0.01 * b / norm;
        let dl = (0.002 * b + l22 * a) / norm;
        let expected = 1. - sign * p["beta_sigma"].number() * 2. * ds * dl / norm;
        assert!((expected - p["min_tangent_curvature"].number()).abs() < 1e-7);
    }
    assert!((0.89..0.90).contains(&s["min_tangent_curvature"].number()));
}

#[test]
fn minimax_pvt_separates_a_binding_limit_from_the_worst_objective_and_counts_backtracks() {
    let b = Case::new(
        "* constrained summer
.param x=0.1 vdd=1
Vx in 0 {x}
Vdd supply 0 {vdd}
R1 in out 1k
R2 supply out 1k
.op
.end
",
    );
    let args = [
        "opt",
        "case.sp",
        "--mode",
        "minimax-pvt",
        "--corners",
        "vdd=0.9,1.1",
        "--param",
        "x=0:1",
        "--objective",
        "v(out)=0.9;v(out)<=0.75",
        "--json",
    ];
    let doc = parse(&b.run(&args, 0));
    let s = &doc["summary"];
    // The high rail limits x to 0.4 V. The low rail sets the worst
    // squared error (0.65 - 0.9)^2 even though its limit is slack.
    assert!((s["parameters"]["x"].number() - 0.4).abs() < 1e-9);
    assert!((s["objective"].number() - 0.0625).abs() < 1e-9);
    assert_eq!(s["active_objective_corners"].array().len(), 1);
    assert_eq!(s["active_objective_corners"].at(0), 0.);
    assert!(s["constraint_margins"]["v(out)<=0.75"].number().abs() < 1e-9);
    let linearizations = 1. + s["iterations"].number();
    assert!(s["evaluations"].number() > linearizations);
    let capped = b.run(
        &[&args[..], &["--budget", &linearizations.to_string()]].concat(),
        4,
    );
    assert!(parse(&capped)["diagnostics"].array()[0]["message"]
        .string()
        .contains("budget"));
}

const PARETO_ARGS: &[&str] = &[
    "opt",
    "case.sp",
    "--mode",
    "pareto",
    "--param",
    "top=500:2k",
    "--weights",
    "9",
    "--objective",
    "-1.2*i(vdd);-v(out);v(out)>=350m",
];

#[test]
fn pareto_replays_nondominated_power_voltage_frontier_and_dc_adjoints() {
    let b = Case::new(DIVIDER);
    let run = |n| {
        b.run(
            &[PARETO_ARGS, &["--threads", n, "--budget", "256", "--json"]].concat(),
            0,
        )
    };
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let doc = parse(&raw);
    assert_eq!(doc["status"].string(), "PASS");
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "pareto");
    assert_eq!(s["gradient_provenance"].string(), "dc_adjoint");
    assert_eq!(s["adjoint_engine"].string(), "Circuit::dc_design");
    assert!(matches!(s["converged"], Json::True));
    let points = s["frontier"].array();
    assert!((3..=9).contains(&points.len()), "{raw}");
    assert_eq!(s["pareto_points"].number(), points.len() as f64);
    assert_eq!(s["num_weights"].number(), 9.);
    let calls = s["evaluations"].number();
    assert!(calls > points.len() as f64 && calls <= 256.);
    assert_eq!(calls, s["circuit_evaluations"].number());
    assert!(s["endpoint_evals"].number() >= 3.);
    assert_eq!(
        calls,
        s["endpoint_evals"].number() + s["sweep_evals"].number()
    );
    let dc = |r| b.dc(&["--set", &format!("top={r}")]);
    let [v0, i0] = b.dc(&[]);
    assert!((s["initial_objectives"].at(0) + 1.2 * i0).abs() < 1e-12);
    assert!((s["initial_objectives"].at(1) + v0).abs() < 1e-9);
    let mut pairs = Vec::new();
    for p in points {
        let r = p["parameters"]["top"].number();
        assert!((500.0..=2000.).contains(&r));
        let [v, i] = dc(r);
        let power = p["objectives"].at(0);
        let neg_v = p["objectives"].at(1);
        assert!((power + 1.2 * i).abs() < 1e-12 && (neg_v + v).abs() < 1e-9);
        let margin = p["constraint_margins"]["v(out)>=350m"].number();
        assert!(margin >= 0. && (margin - (v - 0.35)).abs() < 1e-9);
        let dp = p["gradients"].array()[0]["top"].number();
        let dv = p["gradients"].array()[1]["top"].number();
        assert!(dp < 0. && dv > 0.);
        let alpha = &p["alpha"];
        assert!((alpha.at(0) + alpha.at(1) - 1.).abs() < 1e-14);
        assert!(p["kkt_residual"].number() <= 1e-10);
        if r > 500. && r < 2000. {
            // Differentiate independent primal solves at a 10 milliohm step.
            let [vp, ip] = dc(r + 0.01);
            let [vm, im] = dc(r - 0.01);
            assert!((dp / (-1.2 * (ip - im) / 0.02) - 1.).abs() < 1e-6);
            assert!((dv / (-(vp - vm) / 0.02) - 1.).abs() < 1e-6);
            assert!((p["tradeoff"].number() - dv / dp).abs() < 1e-7);
        }
        pairs.push([power, neg_v]);
    }
    // Both coordinates are minimized. Increasing power must buy strictly
    // higher voltage. Integrate the disjoint strips under the reported reference.
    pairs.sort_by(|a, b| a[0].total_cmp(&b[0]));
    for pair in pairs.windows(2) {
        assert!(pair[0][0] < pair[1][0] && pair[0][1] > pair[1][1]);
    }
    let first = pairs[0];
    let last = pairs[pairs.len() - 1];
    assert_eq!(s["objective"].number(), first[0]);
    assert!(last[0] - first[0] > 1e-4 && first[1] - last[1] > 0.1);
    for j in 0..2 {
        assert_eq!(s["spread"].at(j), (last[j] - first[j]).abs());
    }
    let reference = &s["reference_point"];
    let mut top = reference.at(1);
    let mut area = 0.;
    for [power, neg_v] in pairs {
        assert!(reference.at(0) > power && top > neg_v);
        area += (reference.at(0) - power) * (top - neg_v);
        top = neg_v;
    }
    assert!(area > 0. && (s["hypervolume"].number() - area).abs() < 1e-15);
    let text = b.run(PARETO_ARGS, 0);
    assert_eq!(text.matches("pareto[").count(), points.len());
    assert!(text.contains("hypervolume=") && text.contains("tradeoff="));
    let capped = b.run(
        &[
            PARETO_ARGS,
            &["--budget", &(calls - 1.).to_string(), "--json"],
        ]
        .concat(),
        4,
    );
    assert!(parse(&capped)["diagnostics"].array()[0]["message"]
        .string()
        .contains("budget"));
    println!(
        "Pareto {} points, hypervolume {area}, {calls} DC solves, 1T = 4T",
        points.len()
    );
}

// With nearly opposing current gradients, the middle point still admits
// descent at the iteration limit. Both endpoints hit box bounds.
fn pareto_currents(unit: f64) -> Json {
    let start = 20_000. / unit;
    let range = format!("{}:{}", 10_000. / unit, 30_000. / unit);
    let b = Case::new(&format!(
        "* independent resistor currents
.param x={start} y={start}
Vx a 0 1
Vy b 0 1
Rx a 0 {{{unit}*x}}
Ry b 0 {{{unit}*y}}
.op
.end
"
    ));
    let (x, y) = (format!("x={range}"), format!("y={range}"));
    let args = [
        &PARETO_ARGS[..4],
        &["--param", &x, "--param", &y],
        &["--objective", "-i(vx)-i(vy);i(vx)+0.999*i(vy)"],
        &["--weights", "3", "--budget", "264", "--json"],
    ]
    .concat();
    parse(&b.run(&args, 0))
}

#[test]
fn pareto_kkt_is_invariant_to_resistor_units() {
    let certificate = |unit| {
        let doc = pareto_currents(unit);
        let s = &doc["summary"];
        (
            matches!(s["converged"], Json::True),
            s["max_kkt_residual"].number(),
        )
    };
    // A power of two keeps the reparameterization exact in binary64.
    assert_eq!(certificate(1.), certificate(2_f64.powi(20)));
}

#[test]
fn pareto_rejects_nonstationary_high_resistance_point() {
    let doc = pareto_currents(1.);
    let s = &doc["summary"];
    let p = &s["frontier"].array()[1];
    let [a, b] = [0, 1].map(|i| {
        let span = s["nadir"].at(i) - s["utopia"].at(i);
        ["x", "y"].map(|name| {
            let g = p["gradients"].array()[i][name].number();
            assert!(g.abs() < 1e-7);
            g * 20_000. / span
        })
    });
    // At this interior point the residual is the distance from zero to
    // the line segment joining the two normalized gradients.
    let distance = (a[0] * b[1] - a[1] * b[0]).abs() / (a[0] - b[0]).hypot(a[1] - b[1]);
    assert!(distance > 1e-7 && (p["kkt_residual"].number() - distance).abs() < 1e-12);
    assert_eq!(s["max_kkt_residual"].number(), p["kkt_residual"].number());
    assert!(matches!(s["converged"], Json::False));
}

const EXTRACTED: &str = "* split resistor, series wiring and shunt load
.param size=1.6
Vdd rail 0 1.2
Rwire rail mid 120
Ra mid tap {250*size}
Rb tap out {750*size}
Rbot out 0 1k
Rload out 0 9k
.op
.end
";
const SCHEMATIC: &str = "* schematic with a different default and primitive map
.param size=1
Vdd rail 0 1.2
Rtop rail out {1k*size}
Rbot out 0 1k
.op
.end
";
const MF_ARGS: &[&str] = &[
    "opt",
    "case.sp",
    "--mode",
    "multifidelity",
    "--low-deck",
    "schematic.sp",
    "--param",
    "size=0.4:2",
    "--objective",
    "v(out)=0.6;i(vdd)>=-800u",
];

#[test]
fn multifidelity_corrects_schematic_and_certifies_extracted_design() {
    let b = Case::new(EXTRACTED);
    fs::write(b.0.join("schematic.sp"), SCHEMATIC).unwrap();
    let run = |n| {
        b.run(
            &[MF_ARGS, &["--threads", n, "--budget", "20", "--json"]].concat(),
            0,
        )
    };
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let doc = parse(&raw);
    assert_eq!(doc["status"].string(), "PASS");
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "multifidelity");
    assert_eq!(s["gradient_provenance"].string(), "dc_adjoint");
    assert_eq!(s["adjoint_engine"].string(), "Circuit::dc_design");
    assert!(matches!(s["converged"], Json::True));
    assert!(matches!(s["hf_certified"], Json::True));
    assert!(s["kkt_residual"].number() <= 1e-7);
    let high = s["hf_evals"].number();
    let low = s["lf_evals"].number();
    assert!((2.0..=20.).contains(&high) && high < low, "{raw}");
    assert_eq!(s["evaluations"].number(), high);
    assert_eq!(s["circuit_evaluations"].number(), high + low);
    assert_eq!(
        high,
        1. + s["accepted_trials"].number() + s["rejected_trials"].number()
    );
    assert_eq!(s["hf_budget_reduction"].number(), 1. - high / low);
    let [start, _] = b.dc(&[]);
    let size = s["parameters"]["size"].number();
    let [v, i] = b.dc(&["--set", &format!("size={size}")]);
    // The true 900 ohm parallel load must match 120 + 1000*size.
    // The uncorrected schematic instead reaches 0.6 V at size=1.
    assert!((size - 0.78).abs() < 1e-6, "{raw}");
    assert!((s["responses"]["v(out)"].number() - v).abs() < 1e-12);
    assert!((s["responses"]["i(vdd)"].number() - i).abs() < 1e-12);
    assert!((s["constraint_margins"]["i(vdd)>=-800u"].number() - (i + 8e-4)).abs() < 1e-12);
    let f0 = s["initial_hf_objective"].number();
    let f = s["hf_objective"].number();
    assert_eq!(f0, s["initial_objective"].number());
    assert_eq!(f, s["objective"].number());
    assert!((f0 - (start - 0.6).powi(2)).abs() < 1e-12);
    assert!((s["initial_lf_objective"].number() - (1.2_f64 / 2.6 - 0.6).powi(2)).abs() < 1e-12);
    assert!(f < f0 && f < 1e-12 && (f - (v - 0.6).powi(2)).abs() < 1e-15);
    let text = b.run(MF_ARGS, 0);
    assert!(text.contains("hf_certified=true") && text.contains("hf_budget_reduction="));
    assert!(text.contains(&format!("hf_evals={high}  lf_evals={low}")));
    let capped = b.run(
        &[MF_ARGS, &["--budget", &(high - 1.).to_string(), "--json"]].concat(),
        4,
    );
    assert!(parse(&capped)["diagnostics"].array()[0]["message"]
        .string()
        .contains("budget"));
    println!("Extracted objective {f0} -> {f}, size={size}, HF={high} LF={low}, 1T = 4T");
}

#[test]
fn multifidelity_certifies_binding_limit_and_small_current_error_on_the_exact_deck() {
    let b = Case::new(EXTRACTED);
    fs::write(b.0.join("schematic.sp"), SCHEMATIC).unwrap();
    for (objective, expected) in [
        ("v(out)=0.7;v(out)<=0.55", 1.08 / 0.55 - 1.02),
        ("i(vdd)=-600u", 0.98),
    ] {
        let args = [&MF_ARGS[..MF_ARGS.len() - 1], &[objective, "--json"]].concat();
        let doc = parse(&b.run(&args, 0));
        let s = &doc["summary"];
        let size = s["parameters"]["size"].number();
        assert!((size - expected).abs() < 1e-6);
        assert!(matches!(s["hf_certified"], Json::True));
        let [v, i] = b.dc(&["--set", &format!("size={size}")]);
        if objective.starts_with('v') {
            assert!((0.0..1e-7).contains(&(0.55 - v)));
            assert!((s["hf_objective"].number() - (v - 0.7).powi(2)).abs() < 1e-12);
        } else {
            assert!((i + 600e-6).abs() < 1e-10);
            assert!(s["hf_objective"].number() < 1e-20);
        }
    }
}

#[test]
fn pareto_and_multifidelity_reject_invalid_specs_decks_and_budgets() {
    let b = Case::new(EXTRACTED);
    fs::write(b.0.join("schematic.sp"), SCHEMATIC).unwrap();
    fs::write(b.0.join("tran.sp"), SCHEMATIC.replace(".op", ".tran 1n 2n")).unwrap();
    fs::write(b.0.join("other.sp"), SCHEMATIC.replace("size", "other")).unwrap();
    for (mode, objective, extra) in [
        ("pareto", "-v(out)", &[][..]),
        ("pareto", "v(out);v(out)", &[]),
        ("pareto", "1;-v(out)", &[]),
        ("pareto", "v(out);42", &[]),
        ("pareto", "-i(vdd);-v(out);v(out)>=0.5;v(out)<=0.4", &[]),
        ("pareto", "-i(vdd);-v(out);i(vdd)", &[]),
        ("pareto", "-i(vdd);-v(out)", &["--weights", "2"]),
        ("pareto", "-i(vdd);-v(out)", &["--budget", "0"]),
        ("pareto", "-i(vdd);-v(out)", &["--low-deck", "schematic.sp"]),
        ("pareto", "-i(vdd);-v(out)", &["--sigma", "3"]),
        ("multifidelity", "v(out)", &[]),
        ("multifidelity", "v(out)", &["--low-deck", "case.sp"]),
        ("multifidelity", "v(out)", &["--low-deck", "tran.sp"]),
        ("multifidelity", "v(out)", &["--low-deck", "other.sp"]),
        (
            "multifidelity",
            "v(out)",
            &["--low-deck", "schematic.sp", "--budget", "0"],
        ),
        ("multifidelity", "v(out)", &["--weights", "5"]),
        (
            "multifidelity",
            "v(out)=NaN",
            &["--low-deck", "schematic.sp"],
        ),
    ] {
        let args = [
            &[
                "opt",
                "case.sp",
                "--mode",
                mode,
                "--param",
                "size=0.4:2",
                "--objective",
                objective,
                "--json",
            ][..],
            extra,
        ]
        .concat();
        let raw = b.run(&args, 2);
        let doc = parse(&raw);
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "USAGE");
        assert!(doc["runs"].array().is_empty());
    }
    for (args, reason) in [
        (
            [
                &PARETO_ARGS[..4],
                &["--param", "size=0.4:2", "--objective", "v(missing);-v(out)"],
            ]
            .concat(),
            "missing",
        ),
        (
            [&MF_ARGS[..MF_ARGS.len() - 1], &["1/(v(out)-v(out))"]].concat(),
            "non-finite",
        ),
        ([MF_ARGS, &["--budget", "1"]].concat(), "budget"),
    ] {
        let fail = |n| b.run(&[args.as_slice(), &["--threads", n, "--json"]].concat(), 4);
        let raw = fail("1");
        assert_eq!(raw, fail("4"));
        let doc = parse(&raw);
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(reason));
        assert!(matches!(&doc["summary"], Json::Object(fields) if fields.is_empty()));
    }
}
