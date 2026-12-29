#[path = "../support/wave_b.rs"]
mod support;
use support::{json::Json, Case};
const DECK: &str = "delay
V1 in 0 pulse(0 1 1n 1p 1p 10n 20n) ac 1
R1 in a 1k
R2 a b 1k
C1 b 0 1f
.tran 1p 4n
.meas tran td trig v(in) val=0.5 rise=1 targ v(b) val=0.5 rise=1
.ac dec 10 1meg 1g
.meas ac gain find vm(b) at=1g
.end";
const NETWORK: &str = "*|NET b 0
Rw b b:1 1k
Cw b:1 0 100f
*|NET a 0
Ra a a:1 1
Ca a:1 0 1f
";
fn run(c: &Case, spec: &str, extra: &[&str], code: i32) -> Json {
    c.run(
        &[
            &[
                "why",
                "pex",
                "d.sp",
                "--parasitics",
                "x.dspf",
                "--spec",
                spec,
            ][..],
            extra,
        ]
        .concat(),
        code,
    )
}
#[test]
fn thirteen_solves_identify_then_repair() {
    let c = Case::new(DECK);
    let mut layout = NETWORK.to_string();
    for i in 1..=3 {
        layout.push_str(&format!("*|NET t{i} 0\nRt{i} t{i} 0 1k\nCt{i} t{i} 0 1f\n"));
    }
    c.write("x.dspf", &layout);
    let report = run(&c, "td < 50p", &["-o", "blame.json"], 0);
    let s = &report["summary"];
    assert_eq!(s["verdict"].string(), "EXPLAINED");
    assert_eq!(s["solves"].number(), 13.);
    assert_eq!(s["nets"].array()[0]["nets"].array()[0].string(), "b");
    assert!(s["m_sch"].number() < 50e-12 && s["m_full"].number() > 50e-12);
    assert_eq!(s["residual_ratio"].number(), 0.);
    assert_eq!(s["m_sch"].number(), s["m_joint"].number());
    assert!(c.0.join("blame.json").exists());
    c.write(
        "x.dspf",
        &layout.replace("100f", "4f").replace("b:1 1k", "b:1 100"),
    );
    let fixed = run(&c, "td < 50p", &[], 0);
    assert_eq!(fixed["summary"]["verdict"].string(), "NO_VIOLATION");
    assert_eq!(fixed["summary"]["solves"].number(), 2.);
}
#[test]
fn partial_exit_five_and_atomic_pair() {
    let c = Case::new(DECK);
    c.write(
        "x.dspf",
        &format!("{NETWORK}*|NET dummy 0\nRd dummy 0 1meg\nCd dummy 0 1p"),
    );
    let report = run(&c, "td < 50p", &["--top-nets", "1"], 5);
    let s = &report["summary"];
    assert_eq!(s["verdict"].string(), "PARTIAL");
    assert!(s["residual_ratio"].number() > 0.3);
    assert_eq!(s["solves"].number(), 5.);
    assert!(report["checks"]
        .array()
        .iter()
        .any(|r| r["status"].string() == "FAIL" && matches!(r["binding"], Json::False)));
    c.write("x.dspf", NETWORK);
    let report = run(&c, "td < 50p", &["--pair", "a,b"], 0);
    let s = &report["summary"];
    assert_eq!(s["solves"].number(), 5.);
    assert_eq!(s["nets"].array()[0]["nets"].array().len(), 2);
    assert_eq!(s["nets"].array()[0]["interaction"].number(), 0.);
}
#[test]
fn ac_settling_and_vco() {
    let c = Case::new(DECK);
    c.write("x.dspf", NETWORK);
    let report = run(&c, "gain > 0.9", &[], 0);
    assert!(report["summary"]["adjoint_passes"].number() > 0.);
    assert_eq!(report["summary"]["verdict"].string(), "EXPLAINED");
    let report = run(&c, "settling < 1.1n", &["--probe", "v(b)"], 0);
    assert_eq!(report["summary"]["verdict"].string(), "EXPLAINED");
    c.write("d.sp", include_str!("../analysis/leeson_rlc.sp"));
    c.write("x.dspf", "*|NET tank 0\nCc tank 0 1p");
    let report = run(&c, "f_0 > 50.3meg", &["--probe", "v(tank)"], 0);
    assert!(report["summary"]["m_full"].number() < 50.3e6);
    assert_eq!(report["summary"]["verdict"].string(), "EXPLAINED");
}
#[test]
fn no_crossing_has_no_invented_metric() {
    let c = Case::new(&DECK.replace("4n", "1.05n"));
    c.write("x.dspf", NETWORK);
    let report = run(&c, "td < 50p", &[], 5);
    assert_eq!(report["summary"]["verdict"].string(), "INCONCLUSIVE");
    assert!(matches!(report["summary"]["m_full"], Json::Null));
}

#[test]
fn shunt_caps_mask_each_other() {
    let c = Case::new(DECK);
    c.write("x.dspf", "*|NET a 0\nCa a 0 100p\n*|NET b 0\nCb b 0 100p");
    let report = run(&c, "gain > 0.9", &[], 0);
    for row in report["summary"]["nets"].array() {
        assert!(matches!(row["masked"], Json::True));
        assert!(row["loo"].number().abs() < 0.01);
        assert!(row["aoi"].number().abs() > 0.99);
    }
}

#[test]
fn reversed_stb_probe_warns_once_across_pex_solves() {
    let c = Case::new(
        "reversed probe\nRp p 0 1k\nRn n 0 1k\nG1 p 0 n 0 8m\nVprobe n p 0\n.stb Vprobe lin 2 0 1k\n.end",
    );
    c.write("x.dspf", "*|NET p 0\nCwire p 0 1p");
    let report = run(&c, "gm > 3", &[], 5);
    assert!(matches!(report["summary"]["m_full"], Json::Null));
    let warnings = report["diagnostics"].array();
    assert_eq!(warnings.len(), 1);
    assert_eq!(warnings[0]["code"].string(), "STB_PROBE_ORIENTATION");
    assert_eq!(warnings[0]["severity"].string(), "warning");
    let message = warnings[0]["message"].string();
    assert!(message.contains("reversed probe vprobe"));
    assert!(message.contains("withheld"));
}

#[test]
fn three_pole_stability_metrics() {
    let c = Case::new(
        "stability
Vprobe out fb 0
E1 aa 0 0 fb 10
Ra aa ab 1k
Ca ab 0 1p
Ea ba 0 ab 0 1
Rb ba bb 1k
Cb bb 0 1p
Eb a 0 bb 0 1
R1 a out 1k
C1 out 0 1p
R2 fb 0 1meg
.stb Vprobe dec 10 1k 100g
.end",
    );
    c.write("x.dspf", "*|NET out 0\nCc out 0 1p");
    for spec in ["ugbw > 250meg", "pm > 0", "gm > 0"] {
        let report = run(&c, spec, &[], 0);
        let s = &report["summary"];
        assert_eq!(s["verdict"].string(), "EXPLAINED");
        assert_eq!(s["solves"].number(), 5.);
        assert_ne!(s["m_sch"].number(), s["m_full"].number());
    }
}

#[test]
fn dc_adjoint_uses_the_full_operating_point() {
    let c = Case::new("DC\nV1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.end");
    c.write("x.dspf", "*|NET out 0\nRw out 0 1k");
    let report = run(&c, "v(out) > 0.4", &[], 0);
    let s = &report["summary"];
    assert_eq!(s["adjoint_passes"].number(), 1.);
    assert_eq!(s["m_sch"].number(), 0.5);
    assert_eq!(s["m_full"].number(), 1. / 3.);
    assert_eq!(s["nets"].array()[0]["interaction"].number(), 0.);
}

#[test]
fn escaped_owners_keep_pins_and_coupling_roots() {
    let deck = "divider
V1 in 0 1 ac 1
R1 in aq 1k
R2 aq b 1k
R3 b 0 1k
.ac dec 10 1meg 1g
.meas ac gain find vm(b) at=1g
.end";
    let c = Case::new(deck);
    let spef = "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET aq 105
*CONN
*I R1:2 B
*I R2:1 B
*CAP
1 R1:2 100
2 R2:1 b:1 5
*RES
1 R1:2 aq 100
2 aq R2:1 100
*END
*D_NET b 6
*CAP
1 b:1 1
2 b:1 R2:1 5
*RES
1 b b:1 10
*END";
    let dspf = "*|NET aq 105f
*|I (R1:2 R1 2 B)
*|I (R2:1 R2 1 B)
C1 R1:2 0 100f
Cc R2:1 b:1 5f
Ra R1:2 aq 100
Rb aq R2:1 100
*|NET b 6f
C2 b:1 0 1f
Rc b b:1 10";
    for (path, layout) in [("x.spef", spef), ("x.dspf", dspf)] {
        let mut reference = None;
        for (node, owner) in [
            ("aq", "aq"),
            ("u1/n3", r"u1\/n3"),
            ("u1$a", r"u1\$a"),
            ("d[3]", r"d\[3\]"),
        ] {
            c.write("d.sp", &deck.replace("aq", node));
            c.write(path, &layout.replace("aq", owner));
            let out = c.run(
                &[
                    "why",
                    "pex",
                    "d.sp",
                    "--parasitics",
                    path,
                    "--spec",
                    "gain > 0.32",
                    "--top-nets",
                    "1",
                ],
                0,
            );
            let s = &out["summary"];
            assert_eq!(s["verdict"].string(), "EXPLAINED");
            let net = &s["nets"].array()[0];
            assert_eq!(
                net["nets"].array()[0].string(),
                if node == "d[3]" { node } else { owner }
            );
            let metrics = [
                net["aoi"].number(),
                net["loo"].number(),
                s["residual_ratio"].number(),
            ];
            assert_ne!(metrics[0], 0.);
            assert_eq!(*reference.get_or_insert(metrics), metrics);
        }
    }
}

#[test]
fn lumped_load_outranks_small_rc_nets_and_pairs_allow_spaces() {
    let c = Case::new(DECK);
    let mut layout = String::from("*|NET b 300f\nCload b 0 300f\n");
    for i in 1..=5 {
        layout.push_str(&format!(
            "*|NET t{i} 1f\nRt{i} t{i} 0 1k\nCt{i} t{i} 0 1f\n"
        ));
    }
    c.write("x.dspf", &layout);
    let report = run(&c, "td < 50p", &[], 0);
    let s = &report["summary"];
    assert_eq!(s["verdict"].string(), "EXPLAINED");
    assert_eq!(s["nets"].array()[0]["nets"].array()[0].string(), "b");
    c.write("x.dspf", NETWORK);
    let pair = run(&c, "td < 50p", &["--pair", " A, B "], 0);
    assert_eq!(pair["summary"]["k"].number(), 1.);
}

#[test]
fn ac_wire_ranks_and_pex_use_the_explicit_bias_even_with_a_pulse() {
    let c = Case::new(
        "diode divider
V1 in 0 dc 2 ac 1 pulse(0 2 1n 1n 1n 5n 20n)
R1 in out 1k
D1 out 0 dm
.model dm D is=1e-14
.ac lin 2 1meg 2meg
.meas ac gain find vm(out) at=1meg
.end",
    );
    c.write(
        "x.dspf",
        "*|DSPF 1.3
*|NET out 1p
*|P (out O)
*|I (R1:2 R1 2 B)
*|I (D1:1 D1 1 B)
R1 R1:2 out 500
R2 out D1:1 10
C1 out 0 1p",
    );
    let ac = c.run(
        &["ac", "d.sp", "--parasitics", "x.dspf", "--probe", "v(out)"],
        0,
    );
    let gain = ac["runs"].array()[0]["measurements"]["gain"].number();
    assert!((gain - 0.02533).abs() < 1e-5);
    for mode in ["none", "schur", "ticer"] {
        let rank = c.run(
            &[
                "sens",
                "d.sp",
                "--spef",
                "--parasitics",
                "x.dspf",
                "--probe",
                "vm(out)",
                "--start",
                "1meg",
                "--reduction",
                mode,
            ],
            0,
        );
        let s = &rank["summary"];
        assert!((s["value"].number() - gain).abs() < 1e-10);
        let wire = &s["culprits"].array()[0];
        assert_eq!(wire["segment"].string(), "R2");
        assert!((wire["fractional_impact"].number() - 0.00645).abs() < 1e-5);
    }
    let spec = "gain > 0.5";
    let why = c.run(
        &["why", "d.sp", "--parasitics", "x.dspf", "--spec", spec],
        1,
    );
    assert!((why["summary"]["value"].number() - gain).abs() < 1e-10);
    let pex = run(&c, spec, &[], 0);
    let s = &pex["summary"];
    assert_eq!(s["verdict"].string(), "EXPLAINED");
    assert!((s["m_full"].number() - gain).abs() < 1e-10);
    assert_eq!(s["m_sch"].number(), s["m_joint"].number());
    assert!(s["nets"].array()[0]["loo"].number() > 0.006);
}

#[test]
fn pex_selects_the_source_by_metric_on_a_mixed_deck() {
    let c = Case::new(
        "divider
V1 in 0 dc 1 pulse(0 1 1n 1n 1n 5n 20n)
R1 in out 1k
R2 out 0 1k
.tran 1p 4n
.meas tran early find v(out) at=0.5n
.meas tran late find v(out) at=3n
.end",
    );
    c.write(
        "x.dspf",
        "*|NET out 0
*|P (out O)
*|I (R1:2 R1 2 B)
*|I (R2:1 R2 1 B)
R1 R1:2 out 485
R2 out R2:1 10",
    );
    let spec = "v(out) > 0.45";
    let why = c.run(
        &["why", "d.sp", "--parasitics", "x.dspf", "--spec", spec],
        1,
    );
    let voltage = 1010. / 2495.;
    assert!((why["summary"]["value"].number() - voltage).abs() < 1e-12);
    for spec in [spec, "late > 0.45"] {
        let result = run(&c, spec, &[], 0);
        let s = &result["summary"];
        assert_eq!(s["verdict"].string(), "EXPLAINED");
        assert!((s["m_full"].number() - voltage).abs() < 1e-12);
        assert!((s["m_sch"].number() - 0.5).abs() < 1e-12);
    }
    assert_eq!(
        run(&c, "early < 0.01", &[], 0)["summary"]["m_full"].number(),
        0.
    );
}
