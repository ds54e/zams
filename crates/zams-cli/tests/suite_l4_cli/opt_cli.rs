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
