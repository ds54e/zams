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
fn yield_and_opt_use_the_command_objective_with_deck_measurements() {
    let deck =
        "* RC\n.param r=1k\nV1 in 0 pwl(0 0 1p 1)\nR1 in out {r}\nC1 out 0 1p\n.tran 10p 1n\n.end";
    let plain = Case::new(deck);
    let measured = Case::new(&deck.replace(
        ".end",
        ".meas tran vend find v(out)\n+ at=1n\n.MEASURE tran peak max v(out)\n.plot tran v(out)\n.width out=80\n.end",
    ));
    for (cmd, fields) in [
        ("yield case.sp --analysis tran --node out --lower 0.5 --vary r=50 --target-sigma 4 --samples 512",
         ["nominal_value", "sigma_equiv"]),
        ("opt case.sp --param r=500:2k --objective v(out) --budget 16",
         ["initial_objective", "objective"]),
    ] {
        let args = format!("{cmd} --threads 1 --json");
        let args = args.split_whitespace().collect::<Vec<_>>();
        let results = |case: &Case| {
            let report = parse(&case.run(&args, 0));
            fields.map(|key| report["summary"][key].number())
        };
        assert_eq!(results(&measured), results(&plain));
    }
}

#[test]
fn study_commands_preserve_spice_units_and_numeric_node_names() {
    let deck = "* units
.param r1v=1kOhm
V1 3V 0 PULSE(0 1V 0.1ns 0.3ns 0.3ns 3ns 8ns)
R1 3V o {r1v}
R2 o 0 1kohm
C1 o 0 1pF
.tran 50ps 1ns
.end";
    let units = Case::new(deck);
    let plain = Case::new(
        &deck
            .replace("1V", "1")
            .replace("ns", "n")
            .replace("ps", "p")
            .replace("Ohm", "")
            .replace("ohm", "")
            .replace("pF", "p"),
    );
    for cmd in [
        "delta case.sp case.sp",
        "fork campaign case.sp --at 0.2n --branch r1v=2k --probe v(o) --verify-cold",
        "yield case.sp --node o --vary r1v=50 --upper 0.45 --target-sigma 2 --analysis tran --samples 512",
    ] {
        let args = format!("{cmd} --threads 1 --json");
        let args: Vec<_> = args.split_whitespace().collect();
        assert_eq!(units.run(&args, 0), plain.run(&args, 0), "{cmd}");
    }
}

#[test]
fn study_commands_accept_named_inductance() {
    let deck = "* RL divider
.param r=1k
V1 in 0 PWL(0 0 1n 1)
R1 in out {r}
L1 out 0 l=1m
R2 out 0 1k
.tran 10n 1u
.end";
    let named = Case::new(deck);
    let plain = Case::new(&deck.replace("l=1m", "1m"));
    for cmd in [
        "delta case.sp case.sp",
        "opt case.sp --objective v(out)=0.2 --param r=100:10k --budget 16",
        "yield case.sp --node out --vary r=20 --upper 0.32 --target-sigma 2 --analysis tran --samples 512",
    ] {
        let args = format!("{cmd} --threads 1 --json");
        let args: Vec<_> = args.split_whitespace().collect();
        assert_eq!(named.run(&args, 0), plain.run(&args, 0), "{cmd}");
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

// Assert bit-for-bit repeatability of all reported values, including the
// chosen design, evaluation counts and digest, for each limit set.
fn sigma_report<const N: usize>(
    case: &Case,
    params: [&str; N],
    limits: &str,
    method: &str,
    target: &str,
    code: i32,
) -> Json {
    let mut args = vec!["opt", "case.sp", "--method", method, "--objective", limits];
    for param in params {
        args.extend(["--param", param]);
    }
    args.extend(["--sigma", target, "--threads"]);
    let run = |threads| case.run(&[&args[..], &[threads, "--json"]].concat(), code);
    let raw = run("1");
    assert_eq!(raw, run("4"));
    let report = parse(&raw);
    let warnings: Vec<_> = report["diagnostics"]
        .array()
        .iter()
        .filter(|d| d["severity"].string() == "warning" && d["code"].string().contains("MPP"))
        .map(|d| format!("warning: {}", d["message"].string()))
        .collect();
    if !warnings.is_empty() {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&case.0)
            .args(args)
            .arg("1")
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(code), "{output:?}");
        let stderr = String::from_utf8(output.stderr).unwrap();
        for warning in warnings {
            assert_eq!(
                stderr.lines().filter(|&s| s == warning).count(),
                1,
                "{stderr}"
            );
        }
    }
    report
}

fn sigma_failure(case: &Case, params: [&str; 2], limits: &str, method: &str) -> f64 {
    let report = sigma_report(case, params, limits, method, "6", 1);
    assert_eq!(report["status"].string(), "FAIL");
    let summary = &report["summary"];
    let beta = summary["responses"]["beta"].number();
    assert_eq!(summary["constraint_margins"]["beta>=6"].number(), beta - 6.);
    beta
}

const INDEPENDENT_BIASES: [&str; 2] = ["va=0.999:1.001:0.05", "vb=0.499:0.501:0.01"];

#[test]
fn six_sigma_retries_when_every_boundary_is_beyond_the_search_cap() {
    let case = Case::new("* distant voltage floor\n.param va=1\nVa out 0 {va}\n.end\n");
    for target in ["3", "6"] {
        let report = sigma_report(
            &case,
            ["va=0.999:1.001:5m"],
            "v(out)>=0.5",
            "sqp",
            target,
            0,
        );
        assert_eq!(report["status"].string(), "PASS");
        let s = &report["summary"];
        assert!((s["initial_objective"].number() - 100.).abs() < 1e-10);
        assert!((s["responses"]["beta"].number() - 100.2).abs() < 1e-10);
    }
}

#[test]
fn six_sigma_warns_when_more_than_six_draws_skip_corner_probes() {
    let case = Case::new(
        "* independent biases
.param a=1 b=1 c=1 d=1 e=1 f=1 g=1
Va out 0 {a}
Vb b 0 {b}
Vc c 0 {c}
Vd d 0 {d}
Ve e 0 {e}
Vf f 0 {f}
Vg g 0 {g}
.end
",
    );
    let params = [
        "a=0.99:1.01:0.05",
        "b=0.99:1.01:0.05",
        "c=0.99:1.01:0.05",
        "d=0.99:1.01:0.05",
        "e=0.99:1.01:0.05",
        "f=0.99:1.01:0.05",
        "g=0.99:1.01:0.05",
    ];
    let report = sigma_report(&case, params, "v(out)>=0.5", "sqp", "6", 0);
    let warnings = report["diagnostics"].array();
    assert_eq!(warnings.len(), 1);
    assert_eq!(warnings[0]["code"].string(), "MPP_CORNERS_SKIPPED");
    assert_eq!(warnings[0]["severity"].string(), "warning");
}

#[test]
fn six_sigma_finds_the_diode_boundary_in_both_limit_orders() {
    let case = Case::new(
        "* independent voltage and diode current
.param va=1 vb=0.5
.temp 27
Va out 0 {va}
Vb in 0 {vb}
Vm in d 0
D1 d 0 junction
.model junction D(is=1e-15 n=1)
.end
",
    );
    // Invert the Shockley law at 27 C. Allow 1e-5 sigma for shunt
    // conductance. The voltage floor is 6.5 sigma from nominal.
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    let initial = (vt * (1.167e-6_f64 / 1e-15).ln_1p() - 0.5) / 0.01;
    for limits in ["v(out)>=0.675;i(vm)<=1.167u", "i(vm)<=1.167u;v(out)>=0.675"] {
        let report = sigma_report(&case, INDEPENDENT_BIASES, limits, "sqp", "6", 1);
        assert_eq!(report["status"].string(), "FAIL");
        let s = &report["summary"];
        assert!((s["initial_objective"].number() - initial).abs() < 1e-5);
        // Only the diode bias can improve the worst beta, by 0.1 sigma.
        assert_eq!(s["parameters"]["va"].number(), 1.);
        assert_eq!(s["parameters"]["vb"].number(), 0.499);
        assert!((s["responses"]["beta"].number() - (initial + 0.1)).abs() < 1e-5);
    }
}

#[test]
fn six_sigma_finds_a_correlated_diode_limit_between_axis_starts() {
    // At nominal and all four axis starts, tangent selection favors the
    // voltage floor. The nearest failure instead moves both supplies.
    let case = Case::new(
        "* diode bias is vb - 0.6 * va
.param va=1 vb=0.9
.temp 27
Va out 0 {va}
Vb in 0 {vb}
Eshift drive in out 0 -0.6
Vm drive m 0
Rlim m d 1k
D1 d 0 junction
.model junction D(is=1e-15 n=1)
.end
",
    );
    let params = ["va=0.999:1.001:0.05", "vb=0.899:0.901:0.03"];
    // Include the resistor drop at 1.6 uA. Each draw contributes 30 mV
    // to the bias spread. Allow 1e-5 sigma for shunt conductance.
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    let boundary = vt * (1.6e-6_f64 / 1e-15).ln_1p() + 1.6e-3;
    let expected = (boundary - (0.899 - 0.6 * 1.001)) / 0.03_f64.hypot(0.03);
    for limits in ["v(out)>=0.675;i(vm)<=1.6u", "i(vm)<=1.6u;v(out)>=0.675"] {
        let beta = sigma_failure(&case, params, limits, "sqp");
        assert!((beta - expected).abs() < 1e-5, "{beta}");
    }
}

#[test]
fn six_sigma_checks_cutoff_current_away_from_nominal() {
    let deck = "* level 1 MOS with independent gate bias
.param va=1 vb=0.5
Va out 0 {va}
Vb gate 0 {vb}
Vdd supply 0 1
Vm supply d 0
M1 d gate 0 0 n1 W=10u L=1u
.model n1 NMOS(level=1 vto=0.53 kp=100u)
.end
";
    let case = Case::new(deck);
    // Reverse the bias and move turn-on to -7 sigma, beyond the default
    // six-sigma starts. The -8 sigma probe reaches 50 nA.
    let reverse = Case::new(
        &deck
            .replace("Vb gate 0", "Vb supply gate")
            .replace("vto=0.53", "vto=0.57"),
    );
    // At nominal the last device is on, but its -6 sigma seed is in cutoff.
    let on = Case::new(&deck.replace("vto=0.53", "vto=0.47"));
    // In saturation Id = 0.5 mA/V² * (Vgs - Vto)². Bias adjustment
    // gains 0.1 sigma. For the loose 1 uA bound the voltage floor wins.
    for (case, limits, target, code, expected) in [
        (&case, "v(out)>=0.675;i(vm)<=200n", "6", 1, 5.1),
        (&case, "i(vm)<=1u;v(out)>=0.675", "6", 0, 6.52),
        (
            &reverse,
            "v(out)>=0.575;i(vm)<=20n",
            "8",
            1,
            7.1 + 0.4_f64.sqrt(),
        ),
        (&on, "v(out)>=0.675;i(vm)<=3.2u", "6", 1, 5.1),
    ] {
        let report = sigma_report(case, INDEPENDENT_BIASES, limits, "dbo", target, code);
        let beta = report["summary"]["responses"]["beta"].number();
        assert!((beta - expected).abs() < 1e-4, "{limits}: {beta}");
        if limits.contains("3.2u") {
            assert!(report["diagnostics"]
                .array()
                .iter()
                .any(|d| d["code"].string() == "FLAT_MPP_START"));
        }
    }
}

#[test]
fn six_sigma_follows_a_single_current_limit_beyond_the_start_radius() {
    let case = Case::new(
        "* cutoff MOS
.param vb=0.5
Vb gate 0 {vb}
Vdd supply 0 1
Vm supply d 0
M1 d gate 0 0 n1 W=10u L=1u
.model n1 NMOS(level=1 vto=0.53 kp=100u)
.end
",
    );
    // The 200 nA boundary is at Vg = 0.55 V. At the lower bound even
    // the +6 sigma start is below turn-on, but +12 is conducting.
    let report = sigma_report(&case, ["vb=0.46:0.501:0.01"], "i(vm)<=200n", "sqp", "6", 0);
    let s = &report["summary"];
    assert!((s["initial_objective"].number() - 5.).abs() < 1e-4, "{s:?}");
    assert!((s["responses"]["beta"].number() - 9.).abs() < 1e-4, "{s:?}");
    assert_eq!(s["parameters"]["vb"].number(), 0.46);
    assert!(report["diagnostics"].array().is_empty(), "{report:?}");
}

#[test]
fn six_sigma_recovers_the_nearer_boundary_from_a_violated_cutoff_probe() {
    let case = Case::new(
        "* M1 turning on cuts M2 off
.param va=1 vb=0.5
Va a 0 {va}
Vb b 0 {vb}
Rl a g2 1meg
M1 g2 b 0 0 n1 W=10u L=1u
Vdd supply 0 1
Vm supply d 0
M2 d g2 0 0 n2 W=10u L=1u
.model n1 NMOS(level=1 vto=0.53 kp=100u)
.model n2 NMOS(level=1 vto=0.6 kp=100u)
.end
",
    );
    // At vb + 6 sigma, M2 is off and has no slope. Its 1.25 uA boundary
    // is g2 = 0.65 V. Minimize x² + y² on x = (y - 3)² - 7 for y > 3
    // (3.1 and 7.02 at the best biases). Allow 1e-4 sigma for shunts.
    let report = sigma_report(&case, INDEPENDENT_BIASES, "i(vm)>=1.25u", "dbo", "6", 1);
    assert_eq!(report["status"].string(), "FAIL");
    let s = &report["summary"];
    assert!(
        (s["initial_objective"].number() - 5.53928016).abs() < 1e-4,
        "{s:?}"
    );
    assert!(
        (s["responses"]["beta"].number() - 5.64125876).abs() < 1e-4,
        "{s:?}"
    );
}

#[test]
fn six_sigma_checks_the_crossing_on_a_leaky_violated_corner_ray() {
    let deck = "* M1 turns on only off axis, cutting M2 off
.param va=1 vb=0.5
Va a 0 {va}
Vb b 0 {vb}
Eg g1 b a 0 0.2
Rl a g2 10meg
M1 g2 g1 0 0 n1 W=10u L=1u
Vdd supply 0 1
Vm supply d 0
M2 d g2 0 0 n2 W=1u L=1u
Rleak d a 10meg
.model n1 NMOS(level=1 vto=0.7605 kp=100u)
.model n2 NMOS(level=1 vto=0.6 kp=100u)
.end
";
    let narrow = Case::new(deck);
    let wide = Case::new(&deck.replace("n2 W=1u", "n2 W=10u"));
    // Axis starts find the low-va boundary at about 7 sigma. With M1 on,
    // minimize x² + y² subject to g2 = a - 0.5*(x+y-6.05)² and
    // 50u*(W/L)*(g2-0.6)² + (1-a)/10meg = Imin, where a = va + 0.05*x.
    // At the best biases (0.999, 0.499) replace 6.05 by 6.17.
    // For the wider M2 the leaky corner projection stalls at the cap.
    // At some DBO trial designs the positive axes also step into cutoff.
    for (case, limit, initial, best) in [
        (&narrow, "i(vm)>=160n", 4.99552795, 5.08176015),
        (&wide, "i(vm)>=1.25u", 5.00207585, 5.08831622),
    ] {
        for method in ["sqp", "dbo"] {
            let report = sigma_report(case, INDEPENDENT_BIASES, limit, method, "6", 1);
            assert_eq!(report["status"].string(), "FAIL");
            let s = &report["summary"];
            assert!(
                (s["initial_objective"].number() - initial).abs() < 1e-4,
                "{s:?}"
            );
            assert!(
                (s["responses"]["beta"].number() - best).abs() < 1e-4,
                "{s:?}"
            );
        }
    }
}

const OFF_AXIS_CUTOFF: &str = "* cutoff gate bias is vb + 0.2 * va
.param va=1 vb=0.3
Va out 0 {va}
Vb bias 0 {vb}
Eg gate bias out 0 0.2
Vdd supply 0 1
Vm supply d 0
M1 d gate 0 0 n1 W=10u L=1u
.model n1 NMOS(level=1 vto=0.565 kp=100u)
.end
";
const OFF_AXIS_BIASES: [&str; 2] = ["va=0.999:1.001:0.05", "vb=0.299:0.301:0.01"];

#[test]
fn six_sigma_finds_off_axis_cutoff_current_in_both_limit_orders() {
    let case = Case::new(OFF_AXIS_CUTOFF);
    // Each axis reaches only 0.56 V. The (+6,+6) corner violates both
    // current bounds, but only 100 nA is reachable within six sigma.
    for (limits, current, code) in [
        ("v(out)>=0.675;i(vm)<=100n", 100e-9, 1),
        ("i(vm)<=100n;v(out)>=0.675", 100e-9, 1),
        ("v(out)>=0.675;i(vm)<=250n", 250e-9, 0),
        ("i(vm)<=250n;v(out)>=0.675", 250e-9, 0),
    ] {
        let report = sigma_report(&case, OFF_AXIS_BIASES, limits, "dbo", "6", code);
        assert_eq!(
            report["status"].string(),
            if code == 1 { "FAIL" } else { "PASS" }
        );
        let s = &report["summary"];
        let gate = 0.565 + (current / 0.5e-3_f64).sqrt();
        let spread = 0.01_f64.hypot(0.01);
        // Allow 1e-5 sigma for the drain shunt conductance.
        assert!((s["initial_objective"].number() - (gate - 0.5) / spread).abs() < 1e-5);
        let expected = (gate - (0.299 + 0.2 * 0.999)) / spread;
        let beta = s["responses"]["beta"].number();
        assert!((beta - expected).abs() < 1e-5, "{limits}: {beta}");
    }
}

#[test]
fn six_sigma_rejects_the_far_side_of_a_crowbar_peak() {
    let case = Case::new(&OFF_AXIS_CUTOFF.replace(
        "Vm supply d 0",
        "Vm supply s 0
M2 d gate s s p1 W=10u L=1u
.model p1 PMOS(level=1 vto=-0.375 kp=100u)",
    ));
    // The (+6,+6) corner projects to the falling side of the current peak.
    // M1 first reaches 100 nA at gate = 0.565 + sqrt(100n / 0.5m).
    // At the best biases the mean is 0.4988 V and sigma is sqrt(2) * 10 mV.
    for limits in ["v(out)>=0.675;i(vm)<=100n", "i(vm)<=100n;v(out)>=0.675"] {
        let beta = sigma_failure(&case, OFF_AXIS_BIASES, limits, "dbo");
        assert!((beta - 5.68104689).abs() < 1e-5, "{limits}: {beta}");
    }
}

fn crowbar_deck() -> String {
    OFF_AXIS_CUTOFF.replace(
        "Vm supply d 0",
        "Vm supply s 0
M2 d gate s s p1 W=10u L=1u
.model p1 PMOS(level=1 vto=-0.385 kp=100u)",
    )
}

#[test]
fn six_sigma_probes_the_crowbar_peak_inside_a_safe_corner() {
    // At (+6,+6) the PMOS has already switched off. Along that direction
    // at six sigma both devices conduct and the 100 nA limit fails.
    let deck = crowbar_deck();
    let leaky = deck.replace(".end", "Rleak s out 10meg\n.end");
    let initial = (0.565 + (100e-9 / 0.5e-3_f64).sqrt() - 0.5) / 0.01_f64.hypot(0.01);
    // With leakage, minimize x² + y² on y = 6.5 - x + sqrt(2 + 0.1x)
    // at nominal and y = 6.62 - x + sqrt(1.998 + 0.1x) at the best biases.
    for (deck, initial, best) in [
        (&deck, initial, 5.68104689),
        (&leaky, 5.69144378, 5.77721333),
    ] {
        let case = Case::new(deck);
        for limits in ["v(out)>=0.675;i(vm)<=100n", "i(vm)<=100n;v(out)>=0.675"] {
            let report = sigma_report(&case, OFF_AXIS_BIASES, limits, "dbo", "6", 1);
            assert_eq!(report["status"].string(), "FAIL");
            assert!(report["diagnostics"]
                .array()
                .iter()
                .all(|d| d["code"].string() != "UNSEARCHED_MPP_LIMIT"));
            let s = &report["summary"];
            assert!(
                (s["initial_objective"].number() - initial).abs() < 1e-5,
                "{s:?}"
            );
            assert!(
                (s["responses"]["beta"].number() - best).abs() < 1e-5,
                "{s:?}"
            );
        }
    }
}

#[test]
fn six_sigma_follows_a_safe_leaky_sphere_probe_with_an_unrelated_draw() {
    let case = Case::new(
        &crowbar_deck().replace(".end", "Rleak s out 10meg\n.param vc=1\nVc c 0 {vc}\n.end"),
    );
    let [va, vb] = OFF_AXIS_BIASES;
    let params = [va, vb, "vc=0.999:1.001:0.05"];
    // The third draw leaves the two-draw MPP unchanged. It reduces the
    // sphere probe's gate excursion to 6 * sqrt(2/3) sigma, where the
    // current is still safe but already rising faster than leakage alone.
    for limits in ["v(out)>=0.675;i(vm)<=100n", "i(vm)<=100n;v(out)>=0.675"] {
        let report = sigma_report(&case, params, limits, "dbo", "6", 1);
        assert_eq!(report["status"].string(), "FAIL");
        let s = &report["summary"];
        assert!(
            (s["initial_objective"].number() - 5.69144378).abs() < 1e-5,
            "{s:?}"
        );
        assert!(
            (s["responses"]["beta"].number() - 5.77721333).abs() < 1e-5,
            "{s:?}"
        );
    }
}

#[test]
fn six_sigma_one_draw_sees_the_crowbar_only_at_the_voltage_projection() {
    // At nominal and ±6 one transistor is off. Only the voltage limit's
    // projection to +4.25 sigma sees both conduct, at a gate bias of 0.585 V.
    let case = Case::new(&crowbar_deck());
    let crossing = (0.565 + (100e-9 / 0.5e-3_f64).sqrt() - 0.5) / 0.02;
    for (current, initial, unsearched) in [("100n", crossing, false), ("1u", 4.25, true)] {
        let limits = format!("v(out)<=1.425;i(vm)<={current}");
        let report = sigma_report(&case, ["va=0.999:1.001:0.1"], &limits, "sqp", "6", 1);
        assert_eq!(report["status"].string(), "FAIL");
        let s = &report["summary"];
        assert!((s["initial_objective"].number() - initial).abs() < 1e-5);
        // Lowering va by 1 mV moves either crossing out by 0.01 sigma.
        assert!((s["responses"]["beta"].number() - (initial + 0.01)).abs() < 1e-5);
        assert_eq!(
            report["diagnostics"]
                .array()
                .iter()
                .any(|d| d["code"].string() == "UNSEARCHED_MPP_LIMIT"),
            unsearched
        );
    }
}

#[test]
fn six_sigma_warns_when_the_crowbar_peak_stays_below_the_limit() {
    // The peak is 0.5 mA/V² * (25 mV)² = 312.5 nA. Its slope at the
    // sphere probe starts a search, but there is no 1 uA crossing.
    let case = Case::new(&crowbar_deck());
    for (limits, code) in [("v(out)>=0.675;i(vm)<=1u", 0), ("i(vm)<=1u", 5)] {
        let report = sigma_report(&case, OFF_AXIS_BIASES, limits, "dbo", "6", code);
        assert!(report["diagnostics"].array().iter().any(|d| {
            d["code"].string() == "UNSEARCHED_MPP_LIMIT"
                && d["message"].string().contains("i(vm)<=1u")
        }));
        if code == 0 {
            assert_eq!(report["status"].string(), "PASS");
            assert!((report["summary"]["responses"]["beta"].number() - 6.52).abs() < 1e-10);
        } else {
            assert_eq!(report["status"].string(), "INCONCLUSIVE");
        }
    }
}

#[test]
fn six_sigma_warns_when_a_safe_peak_stalls_but_leakage_has_a_boundary() {
    // At 5 megohms leakage reaches 350 nA at -35 sigma. The sphere
    // projection stalls at the safe crowbar peak, leaving the voltage
    // floor as the closest boundary.
    let case = Case::new(&crowbar_deck().replace(".end", "Rleak s out 5meg\n.end"));
    let report = sigma_report(
        &case,
        OFF_AXIS_BIASES,
        "v(out)>=0.675;i(vm)<=350n",
        "dbo",
        "6",
        0,
    );
    assert_eq!(report["status"].string(), "PASS");
    assert!((report["summary"]["responses"]["beta"].number() - 6.52).abs() < 1e-10);
    let diagnostics = report["diagnostics"].array();
    assert!(diagnostics
        .iter()
        .any(|d| d["code"].string() == "STALLED_MPP_PROBE"));
    assert!(diagnostics
        .iter()
        .all(|d| d["code"].string() != "UNSEARCHED_MPP_LIMIT"));
}

#[test]
fn six_sigma_checks_violated_corners_even_with_a_nominal_leakage_slope() {
    let case = Case::new(&OFF_AXIS_CUTOFF.replace(".end", "Rleak d out 10meg\n.end"));
    // The resistor alone projects to -20 sigma on va. With M1 on at the
    // best biases, minimize x² + y² on y = 6.62 - x + sqrt(1.998 + 0.1x).
    for limits in ["v(out)>=0.675;i(vm)<=100n", "i(vm)<=100n;v(out)>=0.675"] {
        let beta = sigma_failure(&case, OFF_AXIS_BIASES, limits, "dbo");
        assert!((beta - 5.77721333).abs() < 1e-5, "{limits}: {beta}");
    }
}

#[test]
fn six_sigma_accepts_a_constant_safe_limit() {
    let case = Case::new(
        "* fixed rail with varying loads
.param va=1 vb=0.5
Va out 0 {va}
Vb bias 0 {vb}
Vref fixed 0 1
Ra fixed out 1k
Rb fixed bias 2k
.end
",
    );
    let report = sigma_report(
        &case,
        INDEPENDENT_BIASES,
        "v(fixed)<=1.01;v(out)>=0.675",
        "sqp",
        "6",
        0,
    );
    assert_eq!(report["status"].string(), "PASS");
    let beta = report["summary"]["responses"]["beta"].number();
    assert!((beta - 6.52).abs() < 1e-10, "{beta}");
}

#[test]
fn six_sigma_names_each_unsearched_limit_including_a_fixed_diode_bias() {
    // The variable load changes the work needed for the joint Newton
    // solve. The separate diode bias is independent of both draws.
    let case = Case::new(
        "* independent fixed diode bias and variable diode load
.param va=1 vb=0.5
Va out 0 {va}
Vb in 0 {vb}
Vref rail 0 1
Rbias rail fixed 10k
D1 fixed 0 junction
Rload out load 1k
D2 load 0 junction
.model junction D(is=1e-15 n=1)
.end
",
    );
    let flat = "v(fixed)<=0.70;v(rail)>=0.99";
    let check = |report: &Json| {
        let warnings: Vec<_> = report["diagnostics"]
            .array()
            .iter()
            .filter(|d| d["code"].string() == "UNSEARCHED_MPP_LIMIT")
            .collect();
        assert_eq!(warnings.len(), 2, "{report:?}");
        for (warning, name) in warnings.iter().zip(flat.split(';')) {
            assert_eq!(warning["severity"].string(), "warning");
            assert!(warning["message"].string().contains(name), "{warning:?}");
        }
    };
    let report = sigma_report(
        &case,
        INDEPENDENT_BIASES,
        &format!("{flat};v(out)>=0.675"),
        "sqp",
        "6",
        0,
    );
    check(&report);
    assert!((report["summary"]["responses"]["beta"].number() - 6.52).abs() < 1e-10);
    // Without a measured boundary there is no beta to publish.
    let report = sigma_report(&case, INDEPENDENT_BIASES, flat, "sqp", "6", 5);
    assert_eq!(report["status"].string(), "INCONCLUSIVE");
    check(&report);
}

#[test]
fn six_sigma_reports_an_unresolved_violated_probe_identically_across_workers() {
    // At -5.5 sigma the channel current and its slope both vanish.
    // With no shunt or junction leakage the -6 probe is exactly on the
    // zero-current plateau, with no regular MPP at its edge.
    let case = Case::new(
        "* cutoff at 5.5 sigma
.options gmin=0
.param vb=0.5
Vb b 0 {vb}
Vdd supply 0 1
Vm supply d 0
M1 d b 0 0 n1 W=10u L=1u
.model n1 NMOS(level=1 vto=0.445 kp=100u is=0)
.end
",
    );
    let report = sigma_report(&case, ["vb=0.499:0.501:0.01"], "i(vm)>=0", "sqp", "6", 4);
    assert_eq!(report["status"].string(), "ERROR");
    assert_eq!(report["exit_code"].number(), 4.);
    assert_eq!(report["provenance"]["thread_scope"].string(), "circuit");
    let diagnostics = report["diagnostics"].array();
    assert_eq!(diagnostics.len(), 1);
    assert_eq!(diagnostics[0]["code"].string(), "EXECUTION");
    assert_eq!(diagnostics[0]["severity"].string(), "error");
    let message = diagnostics[0]["message"].string();
    // The rejected trial at cutoff is closer than the original -6 seed.
    // Both distances should locate the edge within the MPP tolerance.
    let (probe, crossing) = message
        .strip_prefix("no converged MPP for limit 1 within the violated probe at ")
        .and_then(|s| s.strip_suffix(" sigma)"))
        .and_then(|s| s.split_once(" sigma (ray crossing at "))
        .unwrap_or_else(|| panic!("{message}"));
    for radius in [probe, crossing] {
        assert!(
            (radius.parse::<f64>().unwrap() - 5.5).abs() <= 1e-10,
            "{message}"
        );
    }
}

#[test]
fn six_sigma_rejects_a_violated_varying_limit_alongside_a_safe_one() {
    let case = Case::new(
        "* independent varying voltages
.param va=1 vb=0.5
Va out 0 {va}
Vb bias 0 {vb}
.end
",
    );
    for limits in ["v(out)>=0.675;v(bias)<=0.49", "v(bias)<=0.49;v(out)>=0.675"] {
        let report = sigma_report(&case, INDEPENDENT_BIASES, limits, "sqp", "6", 4);
        let message = report["diagnostics"].array()[0]["message"].string();
        assert!(
            message.contains("strictly safe nominal design"),
            "{message}"
        );
    }
}

#[test]
fn six_sigma_compares_voltage_and_current_in_standard_deviations() {
    let stack = "* stacked supplies
.param va=1 vb=1
V1 a 0 {va}
V2 out a {vb}
R1 out m 1k
Vm m 0 0
.end
";
    let case = Case::new(stack);
    let params = ["va=0.999:1.001:0.05", "vb=0.999:1.001:0.05"];
    let beta = |limits| sigma_failure(&case, params, limits, "dbo");
    let lower = beta("v(out)>=1.64645");
    let expected = (2.002 - 1.64645) / 0.05_f64.hypot(0.05);
    assert!((lower - expected).abs() < 1e-10);
    for limits in [
        "v(out)>=1.64645;i(vm)<=2.565685m",
        "i(vm)<=2.565685m;v(out)>=1.64645",
        "v(out)>=1.64645;v(out)<=2.565685",
    ] {
        assert!((beta(limits) - lower).abs() < 1e-10, "{limits}");
    }

    // With a milliohm load the current now has the larger numerical margin.
    let low_r = Case::new(&stack.replace("1k", "1m"));
    let current = sigma_failure(&low_r, params, "v(out)<=2.565685;i(vm)>=1646.45", "dbo");
    assert!((current - expected).abs() < 1e-10);
}

#[test]
fn six_sigma_compares_transient_timing_slack_and_gain() {
    // At 1 mA, v(out) measures transimpedance in kOhm. The ramp crosses
    // v(out) at v(out) * 1 ns/V, so v(slack) reads 1 ns minus that crossing
    // time at 1 V/s. The gain floor is nearer than the timing deadline.
    let case = Case::new(
        "* gain and timing
.param ra=500 rb=500
Iin 0 out 1m
R1 out mid {ra}
R2 mid 0 {rb}
Vclk ramp 0 PWL(0 0 2n 2)
Eslack slack 0 ramp out 1n
.tran 100p 1n
.end
",
    );
    let beta = sigma_failure(
        &case,
        ["ra=499:501:50", "rb=499:501:50"],
        "v(out)>=0.64645;v(slack)>=-565.685p",
        "sqp",
    );
    let expected = (1002. - 646.45) / 50_f64.hypot(50.);
    assert!((beta - expected).abs() < 1e-10);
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
fn resistor_multipliers_preserve_wcd_distance_and_design_bindings() {
    let divider = |load: &str| {
        Case::new(&format!(
            "Parallel load
.param rl=1k rp=1k vs=1
Vdd in 0 {{vs}}
R1 in out {{rl}}
{load}
.op
.end"
        ))
    };
    let args = [
        "opt",
        "case.sp",
        "--mode",
        "wcd",
        "--objective",
        "v(out)>=0.41",
        "--param",
        "rl=999:1001",
        "--process",
        "vs,rp",
        "--covariance",
        "0.0004,0;0,2500",
        "--sigma",
        "6",
        "--threads",
        "1",
        "--json",
    ];
    for load in [
        "R2 out 0 {rp}",
        "R2 out 0 {rp*4} m=4",
        ".subckt load d\nR2 d 0 {rp*4}\n.ends\nXload out load m=4",
    ] {
        let doc = parse(&divider(load).run(&args, 1));
        let s = &doc["summary"];
        assert!(matches!(s["converged"], Json::True));
        // Minimize ((vs-1)/.02)^2 + ((rp-1000)/50)^2 on
        // rp = .41 * 999 / (vs-.41).
        assert!((s["min_beta_sigma"].number() - 5.43488969).abs() < 1e-7);
        let point = &s["wcp"].array()[0]["s"];
        assert!((point["vs"].number() - 0.94618075).abs() < 1e-7);
        assert!((point["rp"].number() - 763.90285).abs() < 1e-4);
    }

    let doc = parse(&divider("R2 out 0 {rp} m=4").run(
        &[
            "opt",
            "case.sp",
            "--objective",
            "v(out)=0.3",
            "--param",
            "rp=100:10k",
            "--json",
        ],
        0,
    ));
    let s = &doc["summary"];
    assert!((s["responses"]["v(out)"].number() - 0.3).abs() < 1e-6);
    assert!((s["parameters"]["rp"].number() - 4000. * 0.3 / 0.7).abs() < 0.01);
}

#[test]
fn issue_1529_wcd_correlated_common_source_reaches_stationarity() {
    let case = Case::new(
        "common source
.param w=1.7u rd=5.7k vb=1
V1 a 0 1.8
Vg g 0 {vb}
R1 a o {rd}
M1 o g 0 0 mn w={w} l=1u
.model mn nmos level=1 vto=0.4 kp=200u
.op
.end",
    );
    let run = |cov, n| {
        let cmd = format!(
            "opt case.sp --mode wcd --objective v(o)>=1.35;v(o)<=1.6 --param vb=0.8:1.2 \
             --process w,rd --covariance 4.624e-15,-{cov};-{cov},51984 --threads {n} --json"
        );
        case.run(&cmd.split_whitespace().collect::<Vec<_>>(), 0)
    };
    // At correlation -0.6 the symmetric boundary just loses curvature.
    // The two limits require factors 0.8 and 1.2 on both w and rd,
    // giving a distance of 5 * sqrt(2 / (1 + rho)) in the ideal model.
    let raw = run("9.3024e-6", 1);
    assert_eq!(raw, run("9.3024e-6", 4));
    assert_eq!(raw, run("9.3024e-6", 8));
    let doc = parse(&raw);
    let summary = &doc["summary"];
    let beta = summary["min_beta_sigma"].number();
    assert!((beta - 5. * 5_f64.sqrt()).abs() < 1e-5);
    for p in summary["wcp"].array() {
        assert!(p["kkt_residual"].number() <= 1e-11);
        assert!(p["g"].number().abs() <= 1e-12);
        assert!(p["min_tangent_curvature"].number() > 1e-9);
    }
    let distance = |cov| parse(&run(cov, 1))["summary"]["min_beta_sigma"].number();
    assert!((distance("7.752e-6") - 10.).abs() < 1e-5);
    assert!(distance("9.3e-6") < beta && beta < distance("9.4e-6"));
}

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
fn issue_1551_minimax_grades_binding_limits_at_solver_precision() {
    let c = Case::new(
        "* common source
.param rl=10k
VDD vdd 0 1.8
VG g 0 0.8
RL vdd out 'rl'
M1 out g 0 0 nch w=5u l=1u
.model nch nmos level=1 vto=0.5 kp=200u lambda=0.05
.end",
    );
    let solve = |limit, exit| {
        let args = format!("opt case.sp --objective -i(vdd)*1e6;v(out)>={limit} --param rl=5k:40k --mode minimax-pvt --corners temp=-40,85 --json");
        parse(&c.run(&args.split_whitespace().collect::<Vec<_>>(), exit))
    };
    for limit in ["0.46", "0.76"] {
        let report = solve(limit, 0);
        assert_eq!(report["status"].string(), "PASS");
        let s = &report["summary"];
        assert!(matches!(s["converged"], Json::True));
        let margin = s["constraint_margins"][format!("v(out)>={limit}").as_str()].number();
        assert!(margin.abs() < 1e-12);
        assert_eq!(s["max_constraint_violation"].number(), (-margin).max(0.));
    }
    assert_eq!(solve("2.0", 4)["status"].string(), "ERROR");
}

#[test]
fn issue_1365_minimax_pvt_current_units_give_the_same_optimum() {
    let b = Case::new(
        "* divider: minimise the supply current over three supplies
.param r=2meg vdd=1.8
Vdd vdd 0 {vdd}
R1 vdd out {r}
R2 out 0 {r}
.step param vdd list 1.6 1.8 2.0
.end",
    );
    for objective in ["-i(vdd)", "-i(vdd)*1e6"] {
        let raw = b.run(
            &[
                "opt",
                "case.sp",
                "--mode",
                "minimax-pvt",
                "--param",
                "r=100k:20meg",
                "--objective",
                objective,
                "--json",
            ],
            0,
        );
        let report = parse(&raw);
        let s = &report["summary"];
        assert!(matches!(s["converged"], Json::True));
        assert_eq!(s["parameters"]["r"].number(), 20e6, "{raw}");
        assert!(s["objective"].number() < s["initial_objective"].number());
    }
}

#[test]
fn issue_1365_minimax_pvt_reaches_a_current_limit_alongside_a_voltage_limit() {
    let b = Case::new(
        "* loaded divider and a second branch
.param ra=5k rb=5k
VDD vdd 0 5
VM vdd a 0
Ra a out {ra}
Rb out 0 {rb}
RL out 0 2k
VN vdd b 0
Rn b 0 {rb}
.op
.end",
    );
    let raw = b.run(
        &[
            "opt",
            "case.sp",
            "--mode",
            "minimax-pvt",
            "--corners",
            "temp=27",
            "--param",
            "ra=1k:9k",
            "--param",
            "rb=1k:9k",
            "--objective",
            "1e3*(i(vm)+i(vn));v(vdd,out)<=3.5;i(vn)>=1.2m",
            "--json",
        ],
        0,
    );
    let report = parse(&raw);
    let s = &report["summary"];
    let ra = s["parameters"]["ra"].number();
    let rb = s["parameters"]["rb"].number();
    let load = 1. / (1. / rb + 1. / 2000.);
    assert!((5. / rb - 1.2e-3).abs() <= 1e-9, "{raw}");
    assert!((5. * ra / (ra + load) - 3.5).abs() <= 1e-8, "{raw}");
}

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
            // The reported multipliers balance W/ohm and V/ohm derivatives.
            let weighted_dp = alpha.at(0) * dp;
            assert!((weighted_dp + alpha.at(1) * dv).abs() < 1e-10 * weighted_dp.abs());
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

#[test]
fn pareto_inactive_current_limit_preserves_the_front() {
    let b = Case::new(
        "divider with a one ohm current sensor
.param ra=2k rb=2k
VDD vdd 0 1
EX y 0 s t 1000
RY y 0 1k
VM vdd s 0
RS s t 1
R1 t out {ra}
R2 out 0 {rb}
.op
.end
",
    );
    let run = |limit: &str| {
        let objective = format!("i(vm);-v(out){limit}");
        let args = [
            &PARETO_ARGS[..4],
            &["--param", "ra=1k:4k", "--param", "rb=1k:4k"],
            &["--weights", "5", "--json", "--objective", &objective],
        ]
        .concat();
        parse(&b.run(&args, 0))
    };
    let control = run("");
    let expected = &control["summary"];
    // Even the largest possible current (1/2001 A) is below the limit.
    for (limit, scale) in [("i(vm)<=1m", 1.), ("v(y)<=1", 1000.)] {
        let doc = run(&format!(";{limit}"));
        let s = &doc["summary"];
        let points = s["frontier"].array();
        let vmax = -points.last().unwrap()["objectives"].at(1);
        assert!((vmax - 4000. / 5001.).abs() < 1e-8, "{limit}: {vmax}");
        assert_eq!(points.len(), expected["frontier"].array().len());
        for (p, q) in points.iter().zip(expected["frontier"].array()) {
            for i in 0..2 {
                assert!((p["objectives"].at(i) - q["objectives"].at(i)).abs() < 1e-9);
            }
            let margin = p["constraint_margins"][limit].number();
            assert!((margin / scale - (1e-3 - p["objectives"].at(0))).abs() < 1e-12);
        }
    }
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

#[test]
fn issue_1685_wcd_selects_the_closer_opposite_failure_boundary() {
    let c = Case::new(
        "two diode paths
.param vs=0.9 rl=10k r1=10k
V1 a 0 {vs}
V2 b 0 {-3*vs}
R1 a c {r1}
D1 c o dm
D2 b o dm
RL o 0 {rl}
.model dm d is=1e-14
.op
.end\n",
    );
    let run = |threads| {
        c.run(
            &[
                "opt",
                "case.sp",
                "--mode",
                "wcd",
                "--param",
                "rl=8k:12k",
                "--process",
                "vs,r1",
                "--covariance",
                "0.16,0;0,1e4",
                "--objective",
                "v(o)<=1.5",
                "--sigma",
                "6",
                "--threads",
                threads,
                "--json",
            ],
            1,
        )
        .replace(&format!(r#""threads":{threads}"#), r#""threads":1"#)
    };
    let raw = run("1");
    assert_eq!(raw, run("4"));
    assert_eq!(raw, run("8"));
    let doc = parse(&raw);
    let s = &doc["summary"];
    // D2 alone reaches the limit near vs = -0.704 V, about 4 sigma below 0.9 V.
    assert!((s["min_beta_sigma"].number() - 4.01).abs() < 0.01, "{raw}");
    assert!((s["wcp"].array()[0]["s"]["vs"].number() + 0.704).abs() < 0.002);
    assert!(s["constraint_margins"]["beta>=6"].number() < 0.);
}

#[test]
fn study_commands_preserve_file_waveform_samples() {
    let deck = "* file drive
.param r=1k
V1 in 0 PWL FILE=\"drive.txt\"
R1 in out {r}
R2 out 0 1k
C1 out 0 1p
.tran 100p 10n
.end";
    let file = Case::new(deck);
    fs::write(file.0.join("drive.txt"), "0 0\n1n 1\n").unwrap();
    let inline = Case::new(&deck.replace("FILE=\"drive.txt\"", "(0 0 1n 1)"));
    for cmd in [
        "delta case.sp case.sp",
        "fork campaign case.sp --at 2n --branch r=2k --probe v(out)",
        "opt case.sp --objective v(out)=0.4 --param r=100:10k --budget 40",
        "yield case.sp --analysis tran --node out --vary r=50 --upper 0.6 --samples 512 --target-sigma 2",
    ] {
        let args = format!("{cmd} --threads 1 --json");
        let args: Vec<_> = args.split_whitespace().collect();
        assert_eq!(file.run(&args, 0), inline.run(&args, 0), "{cmd}");
    }
    let current = deck
        .replace("V1 in 0", "I1 0 in DC 0 AC 1")
        .replace("drive.txt\"", "drive.txt\" td=1n m=2");
    fs::write(file.0.join("case.sp"), &current).unwrap();
    let plain = Case::new(&current.replace("FILE=\"drive.txt\"", "(0 0 1n 1)"));
    let args = ["delta", "case.sp", "case.sp", "--json"];
    assert_eq!(file.run(&args, 0), plain.run(&args, 0));
}

#[test]
fn study_commands_preserve_parameters_after_model_bin_bounds() {
    let case = Case::new(
        "* binned MOS
.param rl=10k
Vdd dd 0 1.8
Vg g 0 0.8
Rl dd out {rl}
M1 out g 0 0 nb w=2u l=0.6u
.model nb.1 nmos level=1 lmin=0.1u lmax=5u wmin=0.05u wmax=3u
+ vto=0.6 kp=100u
.model nb.2 nmos level=1 lmin=0.1u lmax=5u wmin=3u wmax=100u vto=0.55 kp=100u
.end",
    );
    let report = case.run(
        &[
            "yield",
            "case.sp",
            "--node",
            "out",
            "--vary",
            "rl=1k",
            "--upper",
            "1.7",
            "--target-sigma",
            "3",
            "--json",
        ],
        4,
    );
    assert!(report.contains("strictly safe nominal"), "{report}");
}

#[test]
fn study_commands_apply_element_sweeps_to_each_corner() {
    let deck = "divider
.param ra=1k vs=1
V1 in 0 {vs}
R1 in out {ra}
R2 out 0 1k
.step R2 list 1k 3k
.op
.end";
    let args = "opt case.sp --mode minimax-pvt --param ra=900:1100 --objective v(out) --json";
    let report = parse(&Case::new(deck).run(&args.split_whitespace().collect::<Vec<_>>(), 0));
    let summary = &report["summary"];
    let ra = summary["parameters"]["ra"].number();
    let corners = summary["corners"].array();
    assert_eq!(corners.len(), 2);
    for (row, r) in corners.iter().zip([1000., 3000.]) {
        assert!((row["objective"].number() - r / (ra + r)).abs() < 1e-14);
    }
    let case = Case::new(
        &deck
            .replace("1k 3k", "3k")
            .replace(".op", "C1 out 0 1p\n.tran 0.1n 20n"),
    );
    let cmd =
        "yield case.sp --node out --vary vs=10m --upper 0.53 --samples 512 --target-sigma 3 --json";
    assert!(case
        .run(&cmd.split_whitespace().collect::<Vec<_>>(), 4)
        .contains("strictly safe nominal"));
    for cmd in [
        "delta case.sp case.sp",
        "fork campaign case.sp --at 10n --branch vs=1 --probe v(out)",
    ] {
        let args = format!("{cmd} --json");
        let doc = parse(&case.run(&args.split_whitespace().collect::<Vec<_>>(), 0));
        let out = if cmd.starts_with("delta") {
            doc["summary"]["endpoints"]["v(out)"].number()
        } else {
            doc["runs"].array()[0]["final_v"].number()
        };
        assert!((out - 0.75).abs() < 1e-12, "{cmd}: {out}");
    }
}

#[test]
fn issue_1537_studies_expand_functions_and_keep_nominal_draws_symbolic() {
    let deck = "divider
.param top=1k
V1 in 0 1
R1 in out {top}
R2 out 0 1k
.tran 1n 8n
.end";
    let function = deck.replace(
        "R2 out 0 1k",
        "R2 out 0 {2*par(1k,1k)}\n.func par(x,y) {x*y/(x+y)}",
    );
    let draw = deck
        .replace("top=1k", "top=1k r=agauss(top,10,1)")
        .replace("{top}", "{r}");
    for cmd in [
        "opt case.sp --param top=100:10k --objective v(out)=0.6 --budget 40",
        "delta case.sp case.sp",
        "yield case.sp --vary top=50 --node out --lower 0.45 --samples 512 --target-sigma 1",
    ] {
        let run = |text| {
            let args = format!("{cmd} --threads 1 --json");
            Case::new(text).run(&args.split_whitespace().collect::<Vec<_>>(), 0)
        };
        let plain = run(deck);
        assert_eq!(run(&function), plain, "{cmd}");
        if cmd.starts_with("yield") {
            Case::new(&draw).check_input_error(cmd, "specify all random variations");
        } else {
            assert_eq!(run(&draw), plain, "{cmd}");
        }
    }
    // The implicit nominal switch must not hide an explicit read or
    // override a later definition. The spread still needs validation.
    let opt = "opt case.sp --param top=100:10k --objective v(out)=0.6 --budget 40";
    for (binding, reason) in [
        (
            "other=sw_stat_mismatch",
            "undefined parameter sw_stat_mismatch",
        ),
        ("sw_stat_mismatch=1", "disabled mismatch"),
        ("other=agauss(2,1,0)", "positive nsigma"),
    ] {
        Case::new(&draw.replace("V1 in", &format!(".param {binding}\nV1 in")))
            .check_input_error(opt, reason);
    }
}
