//! Exercise the binding verdict and the location independently of presentation order.
#[path = "../support/wave_a.rs"]
mod wave_a;
use wave_a::{json::Json, Fixture};
const CLEAN: &str = "R1 vdd out 20k\nC1 out 0 1p";
const NO_TRACE: &str = "Vbad vdd 0 2";
fn check(rule: &str, body: &str, args: &[&str], code: i32) -> Json {
    let f = Fixture::new(&format!("erc\nVDD vdd 0 1\n{body}\n.tran 100p 3n\n.end\n"));
    let mut argv = vec!["check", "--erc", "test.sp"];
    if !rule.is_empty() {
        argv.extend(["--rules", rule]);
    }
    argv.extend(args);
    let d = f.deterministic(&argv, code);
    let checks = d["checks"].array();
    assert!(checks.iter().all(|c| matches!(c["binding"], Json::True)));
    if !rule.is_empty() {
        let aggregate = checks.iter().find(|c| c["name"].string() == rule).unwrap();
        assert_eq!(
            aggregate["status"].string(),
            match code {
                0 => "PASS",
                1 => "FAIL",
                _ => "INCONCLUSIVE",
            }
        );
    }
    if code == 1 {
        let hits: Vec<_> = checks
            .iter()
            .filter(|c| matches!(c["object"], Json::String(_)))
            .collect();
        assert_eq!(hits.len() as f64, d["summary"]["violations"].number());
        assert!(!hits.is_empty());
        for hit in hits {
            assert!(hit["t_s"].number() >= 0.);
            let diag = d["diagnostics"]
                .array()
                .iter()
                .find(|v| {
                    v["code"].string() == rule
                        && v["severity"].string() == "error"
                        && v["object"].string() == hit["object"].string()
                })
                .unwrap();
            assert_eq!(diag["t_s"].number(), hit["t_s"].number());
            assert!(diag["file"].string().ends_with("test.sp"));
            let source = std::fs::read_to_string(f.0.join("test.sp")).unwrap();
            let line = source
                .lines()
                .nth(diag["line"].number() as usize - 1)
                .unwrap();
            assert!(
                line.to_ascii_lowercase()
                    .split_whitespace()
                    .any(|token| token == diag["object"].string()),
                "{line} {diag:?}"
            );
        }
    } else {
        assert_eq!(d["summary"]["violations"].number(), 0.);
    }
    d
}
fn oracle(rule: &str, planted: &str, near: &str, unknown: &str, args: &[&str]) {
    check(rule, planted, args, 1);
    check(rule, near, args, 0);
    check(rule, unknown, args, 5);
    check(rule, CLEAN, args, 0);
}
#[test]
fn floating_gate() {
    let m = ".model m nmos(level=1 vto=.4)\nMgate vdd g 0 0 m w=1u l=1u";
    oracle(
        "floating_gate",
        m,
        &format!("{m}\nRweak g 0 1t"),
        &format!("{m}\nBweak g 0 i=v(g)*v(g)"),
        &[],
    );
    let many = (0..8)
        .map(|i| format!("M{i} vdd g{i} 0 0 m w=1u l=1u\n"))
        .collect::<String>();
    let d = check("floating_gate", &format!("{m}\n{many}"), &[], 1);
    assert_eq!(d["summary"]["violations"].number(), 9.);
}
#[test]
fn level_shifter() {
    let m = ".model m pmos(level=1 vto=-.3)\nMrecv out gate vdd vdd m w=1u l=1u\nR1 out 0 10k";
    let drive =
        |v: &str| format!("{m}\nVlow l 0 {v}\nMdriver n 0 l l m w=1u l=1u\nRpass n gate 1k");
    oracle("level_shifter", &drive(".699"), &drive(".701"), m, &[]);
}
#[test]
fn bulk_diode() {
    let m = ".model m nmos(level=1 vto=.4)\nMbad vdd vdd 0 b m w=1u l=1u";
    oracle(
        "bulk_diode",
        &format!("{m}\nVb b 0 .301"),
        &format!("{m}\nVb b 0 .299"),
        &format!("{m}\n{NO_TRACE}"),
        &[],
    );
}
#[test]
fn dyn_highz() {
    oracle(
        "dyn_highz",
        "Rweak vdd g 1.01g\nC1 g 0 1p",
        "Rweak vdd g 999meg\nC1 g 0 1p",
        NO_TRACE,
        &[],
    );
}
#[test]
fn dyn_dcpath() {
    // Both threshold crossings lie strictly inside source ramps. V/R
    // exceeds 1 mA from 0.15 ns until the falling ramp midpoint.
    for (fall, zero, exit) in [("1.099n", "1.199n", 0), ("1.101n", "1.201n", 1)] {
        check(
            "dyn_dcpath",
            &format!("Vdrive in 0 pwl(0 0 .1n 0 .2n 1 {fall} 1 {zero} 0 2n 0)\nRpath in 0 500"),
            &[],
            exit,
        );
    }

    oracle(
        "dyn_dcpath",
        "Rbad vdd 0 999",
        "Rbad vdd 0 1001",
        NO_TRACE,
        &[],
    );
    for (duration, exit) in [("2.999n", 1), ("3.001n", 5)] {
        let d = check(
            "dyn_dcpath",
            "R1 vdd a 100\nR2 a 0 500",
            &["--t-min", duration],
            exit,
        );
        assert!(d["summary"]["max_step"].number() <= d["summary"]["t_min"].number() / 2.);
    }
}
#[test]
fn dyn_floatdcpath() {
    let m = ".model m nmos(level=1 vto=.3 kp=.01)\nMpath vdd g 0 0 m w=1u l=1u";
    oracle(
        "dyn_floatdcpath",
        &format!("{m}\nRweak vdd g 1.01g"),
        &format!("{m}\nRweak vdd g 999meg"),
        NO_TRACE,
        &[],
    );
    check(
        "dyn_floatdcpath",
        &format!("{m}\nRweak 0 g 1.01g\nRbad vdd 0 10"),
        &[],
        0,
    );
}
#[test]
fn dyn_nodecap() {
    oracle(
        "dyn_nodecap",
        "Cbad vdd 0 1.001p",
        "Cbad vdd 0 .999p",
        NO_TRACE,
        &["--cap-max", "1p"],
    );
}
#[test]
fn slew() {
    oracle(
        "slew",
        "Vslow in 0 pwl(0 0 2n 1)",
        "Vslow in 0 pwl(0 0 1.98n 1)",
        NO_TRACE,
        &["--slew-max", "1.59n"],
    );
    check(
        "slew",
        "Vfast in 0 pwl(0 1 1n 0)",
        &["--slew-min", ".81n"],
        1,
    );
}
#[test]
fn all_rules_and_static_priority() {
    let clean = check("", CLEAN, &[], 0);
    assert_eq!(clean["checks"].array().len(), 8);
    let f=Fixture::new("floating\nVDD vdd 0 1\n.model m nmos(level=1 vto=.4)\nMgate vdd g 0 0 m w=1u l=1u\n.tran 100p 3n\n.end\n");
    let d = f.deterministic(&["check", "--erc", "test.sp"], 1);
    let checks = d["checks"].array();
    for name in [
        "dyn_highz",
        "dyn_dcpath",
        "dyn_floatdcpath",
        "dyn_nodecap",
        "slew",
    ] {
        assert!(checks
            .iter()
            .any(|c| c["name"].string() == name && c["status"].string() == "INCONCLUSIVE"));
    }
}

#[cfg(unix)]
#[test]
fn missing_native_quantity_identifies_the_device() {
    let f=wave_a::native("native\n.model mod mos4\nVdd rail 0 1\nMnative rail rail 0 0 mod rd=1\n.tran 1n 2n\n.end\n");
    let d = f.deterministic(
        &[
            "check",
            "--erc",
            "test.sp",
            "--osdi",
            "./mos.osdi",
            "--rules",
            "dyn_dcpath",
        ],
        5,
    );
    assert_eq!(d["diagnostics"].array()[0]["object"].string(), "mnative");
    assert_eq!(d["diagnostics"].array()[0]["line"].number(), 4.);
    let d = f.deterministic(
        &[
            "why",
            "convergence",
            "test.sp",
            "--osdi",
            "./mos.osdi",
            "--cmin",
            "1f",
        ],
        0,
    );
    assert_eq!(d["provenance"]["cmin"]["nodes"].number(), 1.);
}

#[test]
fn storage_does_not_certify_an_unresolved_nonlinear_soa_peak() {
    let f=Fixture::new("nonlinear with storage\nV1 in 0 pwl(0 0 1n 1)\nR1 in x 1k\nC1 x 0 1p\nD1 x 0 diode\n.model diode D(is=1e-14)\n.tran .1n 2n\n.end\n");
    let text = f.run(
        &[
            "sim", "--soa", "test.sp", "--probe", "i(v1)", "--limit", "1", "--probe", "v(in)",
            "--limit", "2", "--json",
        ],
        5,
    );
    let d = wave_a::json::parse(&text);
    assert_eq!(d["status"].string(), "INCONCLUSIVE");
    let checks = d["checks"].array();
    assert_eq!(checks[0]["status"].string(), "INCONCLUSIVE");
    assert_eq!(checks[1]["status"].string(), "PASS");
}

#[test]
fn series_and_controlled_currents_connect_rails() {
    for (device, body) in [
        ("vmeter", "Vmeter vdd a 0\nRload a 0 500"),
        ("vh", "Vh vh vdd .1\nRload vh 0 200"),
        ("rload", "Vh vh vdd 1\nRload vh vdd 100"),
        ("vmeter", "Vh vh vdd 1\nVmeter vh a 0\nRload a vdd 100"),
        ("g1", "G1 vdd 0 vdd 0 12m"),
        ("f1", "Vsense vdd a 0\nRref a 0 2k\nF1 vdd 0 Vsense 10"),
        // Open the collector or emitter to isolate the other junction.
        (
            "q1",
            ".model np npn(is=1e-14 bf=1)\nRb vdd b 100\nQ1 0 b e np",
        ),
        (
            "q1",
            ".model np npn(is=1e-14 bf=1)\nRb vdd b 100\nQ1 c b 0 np",
        ),
    ] {
        let d = check("dyn_dcpath", body, &[], 1);
        assert!(
            d["checks"]
                .array()
                .iter()
                .any(|c| matches!(&c["object"], Json::String(s) if s == device)),
            "{body} {d:?}"
        );
    }
    check("dyn_dcpath", "Vh vh vdd 1\nRload vh vdd 2k", &[], 0);
    check("dyn_dcpath", "Vh vh vdd 1\nCload vh 0 1p", &[], 0);
    check("dyn_dcpath", "Vmeter vdd a 0\nRload a 0 2k", &[], 0);
    check(
        "dyn_dcpath",
        "Gfilter vdd 0 LAPLACE vdd 0 1m / 1,1n",
        &[],
        5,
    );
}

#[test]
fn unfinished_slew_uses_elapsed_time_as_lower_bound() {
    for (stop, exit) in [("100n", 1), ("15n", 5)] {
        let f = Fixture::new(&format!(
            "RC rise\nV1 in 0 pwl(0 0 1n 1)\nR1 in out 1k\nC1 out 0 100p\n.tran 1n {stop}\n.end\n"
        ));
        let d = f.deterministic(
            &[
                "check",
                "--erc",
                "test.sp",
                "--rules",
                "slew",
                "--node",
                "out",
                "--slew-max",
                "10n",
            ],
            exit,
        );
        if exit == 1 {
            let hit = &d["checks"].array()[1];
            assert_eq!(hit["object"].string(), "out");
            assert!((88e-9..90e-9).contains(&hit["value"].number()));
        }
    }
    check(
        "slew",
        "Vfall out 0 pwl(0 1 1n .5)",
        &["--slew-max", "1n"],
        1,
    );
}

#[test]
fn slew_already_in_progress_at_start() {
    let limits = ["--slew-max", "1n", "--node", "out"];
    check("slew", "V1 out 0 pwl(0 .15 2n 1)", &limits, 1);
    check("slew", "V1 out 0 pwl(0 .15 .5n .15 3n .8)", &limits, 1);
    check("slew", "V1 out 0 pwl(0 .85 2n .5)", &limits, 1);
    check("slew", "V1 out 0 pwl(0 .15 .2n 1)", &limits, 5);
    check("slew", "R1 vdd out 1k\nR2 out 0 1k", &limits, 0);

    for (stop, exit) in [("88n", 1), ("5n", 5)] {
        let f = Fixture::new(&format!(
            "initial charge\nV1 in 0 1\nR1 in out 1k\nC1 out 0 100p ic=.15\n.tran 1n {stop} uic\n.end\n"
        ));
        f.deterministic(
            &[
                "check", "--erc", "test.sp", "--rules", "slew", "--node", "out",
            ],
            exit,
        );
    }
}

#[test]
fn midband_ripple_is_not_a_slew_transition() {
    for body in [
        "V1 out 0 sin(.5 1m 50meg)",
        "V1 out 0 sin(.5 1m 1meg)",
        "V1 out 0 pwl(0 .5 1n .501 200n .501)",
        "V1 ck 0 pulse(0 1 1n 100p 100p 4n 10n)\nR1 vdd out 1k\nR2 out 0 1k\nCc ck out 1f",
    ] {
        let f = Fixture::new(&format!(
            "ripple\nVdd vdd 0 1\n{body}\n.tran 1n 200n\n.end\n"
        ));
        f.deterministic(
            &[
                "check", "--erc", "test.sp", "--rules", "slew", "--node", "out",
            ],
            0,
        );
    }
}

#[test]
fn duration_requires_a_full_window_and_bulk_tracks_transient() {
    for rule in ["dyn_highz", "dyn_dcpath", "dyn_floatdcpath"] {
        check(rule, CLEAN, &["--t-min", "4n"], 5);
    }
    let d = check(
        "bulk_diode",
        ".model m nmos(level=1 vto=.4)\nM1 vdd vdd 0 b m w=1u l=1u\nVb b 0 pwl(0 0 1n 0 1.1n .6)",
        &[],
        1,
    );
    assert!(d["checks"].array()[1]["t_s"].number() > 1e-9);
}

#[test]
fn standalone_slew_and_capacitance_sample_short_pulses() {
    for (rule, limit, value) in [
        ("slew", "--slew-min", "100p"),
        ("dyn_nodecap", "--cap-max", "1p"),
    ] {
        let f = Fixture::new("glitch\nVdd vdd 0 1\nB1 a 0 v=exp(-1*((time-1080p)/5p)^2)\nC1 a 0 Q={v(a)*v(a)*1p}\n.tran 1n 3n\n.end\n");
        let d = f.deterministic(
            &[
                "check", "--erc", "test.sp", "--rules", rule, "--t-min", "5p", "--node", "a",
                limit, value,
            ],
            1,
        );
        assert!(d["summary"]["max_step"].number() <= 2.5e-12);
    }
}
