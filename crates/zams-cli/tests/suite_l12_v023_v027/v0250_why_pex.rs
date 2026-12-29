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
fn issue_1935_f0_uses_transient_rows_only_for_shooting() {
    let c = Case::new(
        &include_str!("../analysis/leeson_rlc.sp")
            .replace("C1 tank 0 200p", "C1 tank 0 {ctank}")
            .replace(
                ".tran 200p 400n",
                ".data osc ctank\n200p\n.enddata\n.tran 200p 400n sweep data=osc",
            ),
    );
    c.write("x.dspf", "*|NET tank 0\nCc tank 0 1p");
    let check = |extra: &[&str]| {
        let report = run(&c, "f0 > 50.3meg", extra, 0);
        let s = &report["summary"];
        assert!(s["m_sch"].number() > 50.3e6);
        assert!(s["m_full"].number() < 50.3e6);
        assert_eq!(s["verdict"].string(), "EXPLAINED");
    };
    check(&["--probe", "v(tank)", "--engine", "shooting"]);

    // The autonomous HB grid is independent of the two transient points.
    c.write(
        "d.sp",
        "Autonomous oscillator
L1 tank 0 50n
.param ctank=200p
C1 tank 0 {ctank}
Rloss tank 0 1meg
Blimit tank 0 I=-2u*v(tank)+1.3333333333333333u*v(tank)*v(tank)*v(tank)
.hb auto 50meg 15 v(tank)
.data osc ctank
1p
2p
.enddata
.tran 200p 400n sweep data=osc
.end",
    );
    check(&[]);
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

#[test]
fn issue_1934_lumped_pin_couplings_rank_by_declared_net() {
    let c = Case::new(
        "quiet victim
Va a 0 DC 0 AC 1
Vb b 0 DC 0 AC 1
Ra1 a 0 1k
Ra2 a 0 1k
Rb b 0 1k
Rvic vic 0 1k
.ac lin 1 1meg 1meg
.meas ac g find vm(vic) at=1meg
.end",
    );
    c.write(
        "x.spef",
        "*SPEF
*DELIMITER :
*C_UNIT 1 PF
*R_UNIT 1 OHM
*D_NET vic 20
*CONN
*I Rvic:1 I
*CAP
1 vic Ra1:1 6
2 Ra2:1 vic 6
3 vic Rb:1 8
*END
*D_NET a 12
*CONN
*I Ra1:1 I
*I Ra2:1 I
*CAP
1 Ra1:1 vic 6
2 Ra2:1 vic 6
*END
*D_NET b 8
*CONN
*I Rb:1 I
*CAP
1 Rb:1 vic 8
*END",
    );
    let args = ["d.sp", "--parasitics", "x.spef", "--spec", "g<0.01"];
    let pex = [&["why", "pex"][..], &args].concat();
    let report = c.run(&pex, 0);
    let summary = &report["summary"];
    let gain = |pf: f64| {
        let x = std::f64::consts::TAU * 1e-3 * pf;
        x / (1. + x * x).sqrt()
    };
    assert!((summary["m_full"].number() - gain(20.)).abs() < 1e-12);
    let nets = summary["nets"].array();
    assert_eq!(nets.len(), 3);
    for (row, name, left) in [(1, "a", 8.), (2, "b", 12.)] {
        assert_eq!(nets[row]["nets"].array()[0].string(), name);
        assert!((nets[row]["loo"].number() - (gain(20.) - gain(left))).abs() < 1e-12);
    }
    c.run(&[&pex[..], &["--pair", "vic,a"]].concat(), 0);
    for report in [
        c.run(&[&["why"][..], &args].concat(), 1),
        c.run(&[&["sens", "--spef"][..], &args].concat(), 1),
    ] {
        let partners: Vec<_> = report["summary"]["culprits"]
            .array()
            .iter()
            .map(|wire| wire["aggressor_net"].string())
            .collect();
        assert_eq!(partners, ["b", "a", "a"]);
    }
}

#[test]
fn issue_1935_power_and_pex_ignore_noise_rows() {
    let deck = "supply
.param rload=100
Vin vdd 0 DC 1 AC 1
R1 vdd out 100
Rl out 0 {rload}
C1 out 0 10p
.data char rload
100k
.enddata
.noise v(out) Vin lin 1 1k 1k sweep data=char
.tran 1n 100n
.meas tran vend find v(out) at=100n
.end";
    let c = Case::new(deck);
    c.write(
        "x.dspf",
        "*|DSPF 1.3
*|NET vdd 0
*|P (vdd I)
*|I (R1:1 R1 1 B)
Rw1 vdd R1:1 1 W=1u layer=M1",
    );
    c.write(
        "m.toml",
        "[M1]\navg = \"2 mA/um\"\nrms = \"2 mA/um\"\npeak = \"2 mA/um\"\n",
    );
    c.write(
        "p.json",
        r#"{"schema":"zams.pmic/1","tests":[{"kind":"psrr","name":"supply",
        "netlist":"d.sp","source":"Vin","probe":"v(out)","frequencies":[1000]}]}"#,
    );
    let emir = [
        "emir",
        "--netlist",
        "d.sp",
        "--parasitics",
        "x.dspf",
        "--pad",
        "vdd",
        "--limits",
        "m.toml",
    ];
    let pmic = c.run(&["pmic", "p.json"], 0);
    assert!((pmic["checks"].array()[0]["value"].number() - 6.0206).abs() < 1e-5);
    // The inactive noise grid must not require its table's parameters either.
    c.write(
        "d.sp",
        &deck
            .replace("char rload", "char freq")
            .replace("1k 1k", "{freq} {freq}"),
    );
    c.run(&emir, 1);
    run(&c, "vend > 0.9", &[], 0);
    for (tran, load, code) in [("", 100., 1), (" sweep data=light", 1000., 0)] {
        c.write(
            "d.sp",
            &deck
                .replace("100n\n.meas", &format!("100n{tran}\n.meas"))
                .replace(".tran", ".data light rload\n1k\n.enddata\n.tran"),
        );
        let power = c.run(&emir, code);
        let current = power["summary"]["segments"].array()[0]["i_avg_a"].number();
        assert!((current - 1. / (101. + load)).abs() < 1e-12);
        let pex = run(&c, "vend > 0.9", &[], 0);
        let s = &pex["summary"];
        assert!((s["m_full"].number() - load / (101. + load)).abs() < 1e-10);
        assert_eq!(
            s["verdict"].string(),
            if code == 1 {
                "EXPLAINED"
            } else {
                "NO_VIOLATION"
            }
        );
    }
    // At bias the DC corner alone overloads the wire. An explicit transient
    // with no table must still use the light default load.
    let bias = deck
        .split_once(".tran")
        .unwrap()
        .0
        .replace("rload=100", "rload=1k");
    for (analysis, load, code) in [
        ("", 100., 1),
        (".tran 1n 100n", 1000., 0),
        (".if (0)\n.tran 1n 100n\n.endif", 100., 1),
        (".if (1)\n.tran 1n 100n\n.endif", 1000., 0),
    ] {
        c.write(
            "d.sp",
            &format!("{bias}.data heavy rload\n100\n.enddata\n.dc data=heavy\n{analysis}\n.end"),
        );
        let report = c.run(&emir, code);
        let current = report["summary"]["segments"].array()[0]["i_avg_a"].number();
        assert!((current - 1. / (101. + load)).abs() < 1e-12);
    }
}

#[test]
fn issue_1936_wire_sensitivity_uses_the_objectives_table() {
    let deck = "divider
.param rl=1k
V1 in 0 DC 1 AC 1
R1 in out 1k
R2 out x {rl}
R3 x 0 1
C1 out 0 1p
.data tt rl
3k
.enddata
.ac lin 1 1meg 1meg sweep data=tt
.meas ac gg find vm(out) at=1meg
.end";
    let c = Case::new(deck);
    c.write(
        "x.dspf",
        "*|DSPF 1.3
*|NET out 1f
*|I (R1:2 R1 2 B)
*|I (R2:1 R2 1 B)
Rw1 R1:2 out 100
Rw2 out R2:1 10
C1 out 0 1f",
    );
    let sens = [
        "sens",
        "d.sp",
        "--spef",
        "--parasitics",
        "x.dspf",
        "--probe",
        "v(out)",
    ];
    let ac = [&sens[..], &["--start", "1meg"]].concat();
    let why = ["why", "d.sp", "--parasitics", "x.dspf", "--spec", "gg<0.6"];
    let readout = |report: &Json| {
        let s = &report["summary"];
        let wire = s["culprits"]
            .array()
            .iter()
            .find(|r| r["segment"].string() == "Rw1")
            .unwrap();
        (s["value"].number(), wire["sensitivity"].number())
    };
    let mut reference = None;
    for input in [
        deck.replace("rl=1k", "rl=3k").replace(" sweep data=tt", ""),
        deck.to_owned(),
        deck.replace(".param rl=1k\n", ""),
        deck.replace(
            ".ac",
            ".data other rl\n4k\n5k\n.enddata\n.dc data=other\n.ac",
        ),
    ] {
        c.write("d.sp", &input);
        let pex = run(&c, "gg<0.6", &[], 0);
        assert!((pex["summary"]["m_full"].number() - 0.73242).abs() < 1e-5);
        for report in [c.run(&why, 1), c.run(&ac, 0), c.run(&sens, 0)] {
            let pair = readout(&report);
            assert!((pair.0 - 0.73242).abs() < 1e-5);
            assert!((pair.1 + 1.7817e-4).abs() < 1e-8);
            assert_eq!(pair, *reference.get_or_insert(pair));
        }
    }
    c.write("d.sp", &deck.replace("3k\n", "3k\n4k\n"));
    c.run(&why, 2);
    c.run(&ac, 2);
    c.write("d.sp", &deck.replace(".ac", ".sens v(out) DC\n.ac"));
    let dc = c.run(&sens, 0);
    assert!((dc["summary"]["value"].number() - 1011. / 2111.).abs() < 1e-12);
    // The named FIND wins over .sens even when only elaboration sees it.
    let scoped = deck.replace(
        ".meas ac gg find vm(out) at=1meg",
        ".sens v(out) dc\n.subckt tap p\n.meas ac gg find vm(p) at=1meg\n.ends\nX1 out tap",
    );
    for input in [scoped.clone(), scoped.replace(".param rl=1k\n", "")] {
        c.write("d.sp", &input);
        let report = c.run(
            &[
                "why",
                "d.sp",
                "--parasitics",
                "x.dspf",
                "--spec",
                "x1.gg<0.6",
            ],
            1,
        );
        assert_eq!(readout(&report), reference.unwrap());
    }
    let divider = deck
        .split_once(".ac")
        .unwrap()
        .0
        .replace(".param rl=1k\n", "");
    for card in [
        "",
        ".param rl=1k",
        ".sens v(out) dc",
        ".if (rl > 2k)\n.sens v(out) dc\n.endif",
    ] {
        c.write("d.sp", &format!("{divider}{card}\n.dc data=tt\n.end"));
        let dc = c.run(&sens, 0);
        assert!((dc["summary"]["value"].number() - 3011. / 4111.).abs() < 1e-12);
        let pex = run(&c, "v(out)>0.9", &[], 0);
        assert!((pex["summary"]["m_full"].number() - 3011. / 4111.).abs() < 1e-12);
        assert!((pex["summary"]["m_sch"].number() - 3001. / 4001.).abs() < 1e-12);
    }
}
