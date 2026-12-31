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
fn floating_gate_distinguishes_spectre_vccs_control_pins() {
    for (pins, gm, code) in [
        ("0 g in 0", "1u", 1),
        ("g 0 in 0", "-1u", 1),
        ("g 0 g 0", "1u", 0),
        ("g 0 g 0", "-1u", 1),
        ("0 g g 0", "-1u", 0),
    ] {
        let f = Fixture::new("");
        std::fs::write(
            f.0.join("gate.scs"),
            format!(
                "simulator lang=spectre
model n mos1 type=n vto=.5
V1 (vdd 0) vsource dc=1
VI (in 0) vsource dc=0.5
G1 ({pins}) vccs gm={gm}
M1 (vdd g 0 0) n w=1u l=1u
C1 (g 0) capacitor c=1p
t1 tran stop=20n\n"
            ),
        )
        .unwrap();
        let doc = f.deterministic(
            &["check", "--erc", "gate.scs", "--rules", "floating_gate"],
            code,
        );
        if code == 1 {
            assert_eq!(doc["checks"].array()[1]["object"].string(), "m1");
        }
    }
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

#[cfg(unix)]
#[test]
fn floating_gate_keeps_osdi_uncertainty_local_to_the_bias_net() {
    let deck = "OSDI divider
.model rva resistor r=27k
.model nm nmos level=1 vto=0.4 kp=200u
Vdd vdd 0 1.2
N1 vdd g rva
N2 g 0 rva
M1 d g 0 0 nm w=2u l=0.13u
RL vdd d 1k
.tran 1n 3n
.end\n";
    let f = Fixture::new(deck);
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    assert!(std::process::Command::new("cc")
        .current_dir(&f.0)
        .args(["-shared", "-fPIC"])
        .arg(source)
        .args(["-lm", "-o", "res.osdi"])
        .status()
        .unwrap()
        .success());
    let run = |rules, exit| {
        f.deterministic(
            &[
                "check",
                "--erc",
                "test.sp",
                "--osdi",
                "./res.osdi",
                "--rules",
                rules,
            ],
            exit,
        )
    };
    let d = run("floating_gate,dyn_highz", 5);
    assert_eq!(d["summary"]["violations"].number(), 0.);
    assert!(d["checks"]
        .array()
        .iter()
        .all(|c| c["status"].string() == "INCONCLUSIVE"));
    assert_eq!(d["diagnostics"].array()[0]["object"].string(), "n1");

    // The uncertainty reaches M1 through a resistor, but cannot hide M2.
    let remote = deck.replace("M1 d g", "Rg g gate 100\nM1 d gate");
    std::fs::write(f.0.join("test.sp"), &remote).unwrap();
    run("floating_gate", 5);
    let mixed = remote.replace(
        ".end",
        "M2 d other 0 0 nm w=2u l=0.13u\nC2 other 0 1p\n.end",
    );
    std::fs::write(f.0.join("test.sp"), mixed).unwrap();
    let d = run("floating_gate", 1);
    assert_eq!(d["summary"]["violations"].number(), 1.);
    assert_eq!(d["checks"].array()[1]["object"].string(), "m2");
}

#[test]
fn level_shifter_checks_nonpositive_signal_highs() {
    for (low, high, source, drop) in [
        ("-1.65", "0", "vp", 1.65),
        ("-3.3", "-1.5", "0", 1.5),
        ("-1.65", "0.01", "vp", 1.64),
    ] {
        for (gate, link) in [
            ("in", ""),
            ("gate", "Rpass in gate 1k"),
            ("gate", "Mpass gate 0 in vp mp w=2u l=0.2u"),
        ] {
            let body = format!(
                ".model mp pmos level=1 vto=-0.4 kp=80u
VP vp 0 1.65
Vin in 0 pulse({low} {high} 1n .1n .1n 5n 10n)
{link}
MP2 b {gate} {source} {source} mp w=2u l=0.2u"
            );
            let doc = check("level_shifter", &body, &[], 1);
            let hit = &doc["checks"].array()[1];
            assert_eq!(hit["object"].string(), "mp2");
            assert!((hit["value"].number() - drop).abs() < 1e-12);
        }
    }
}

#[test]
fn level_shifter() {
    let m = ".model m pmos(level=1 vto=-.3)\nMrecv out gate vdd vdd m w=1u l=1u\nR1 out 0 10k";
    let drive =
        |v: &str| format!("{m}\nVlow l 0 {v}\nMdriver n 0 l l m w=1u l=1u\nRpass n gate 1k");
    oracle("level_shifter", &drive(".699"), &drive(".701"), m, &[]);
}

#[test]
fn level_shifter_keeps_the_lowest_gate_domain_through_a_selector() {
    let mux = ".model mp pmos level=1 vto=-0.4 kp=80u
VH hi 0 3.3
VL lo 0 1.2
VS s 0 0
VSB sb 0 3.3
MP2 b c hi hi mp w=2u l=0.2u";
    let low = "MA c s lo hi mp w=2u l=0.2u";
    let high = "MB c sb hi hi mp w=2u l=0.2u";
    for legs in [
        format!("{low}\n{high}"),
        format!("{high}\n{low}"),
        format!("{low}\nEunknown x 0 hi 0 0.8\nRpass x c 1k"),
        format!("{low}\n{}", high.replace("sb hi", "sb lo")),
        low.into(),
    ] {
        let doc = check("level_shifter", &format!("{mux}\n{legs}"), &[], 1);
        let hit = doc["checks"]
            .array()
            .iter()
            .find(|c| matches!(&c["object"], Json::String(name) if name == "mp2"))
            .unwrap();
        assert!((hit["value"].number() - 2.1).abs() < 1e-12);
    }
    check("level_shifter", &format!("{mux}\n{high}"), &[], 0);
    // A gate tied to its own source sees the same selection on both pins.
    let tied = mux.replace("MP2 b c hi hi", "MP2 b c c c");
    check(
        "level_shifter",
        &format!("{tied}\n{}\n{high}", low.replace("c s", "c 0")),
        &[],
        0,
    );
}

#[test]
fn level_shifter_tracks_the_selected_supply_through_a_buffer() {
    let mux = ".model mp pmos level=1 vto=-0.4 kp=80u
VH hi 0 3.3
VL lo 0 1.2
VS s 0 0
VSB sb 0 3.3
MA vx s lo hi mp w=2u l=0.2u
MB vx sb hi hi mp w=2u l=0.2u
Vin in 0 pulse(0 3.3 1n .1n .1n 5n 10n)
MP1 g in vx vx mp w=2u l=0.2u";
    for (supply, link) in [
        ("vx", ""),
        ("measured", "Vm1 vx tap 0\nVm2 measured tap DC 0"),
    ] {
        let body = format!("{mux}\n{link}\nMP2 out g {supply} {supply} mp w=2u l=0.2u");
        check("level_shifter", &body, &[], 0);
        // A separate pull-up to lo can still leave MP2 on at 3.3 V.
        let doc = check("level_shifter", &format!("{body}\nRleg lo g 1k"), &[], 1);
        assert_eq!(doc["summary"]["violations"].number(), 1.);
        let hit = &doc["checks"].array()[1];
        assert_eq!(hit["object"].string(), "mp2");
        assert!((hit["value"].number() - 2.1).abs() < 1e-12);
    }
}

#[test]
fn level_shifter_ignores_gate_pull_downs_to_return_rails() {
    for (rail, bias) in [
        ("0", ""),
        ("vss", "VSS vss 0 0"),
        ("vss", "VSS vss 0 DC -1.65"),
        ("vss", "VSS 0 vss 1.65"),
    ] {
        let body = format!(
            ".model mp pmos level=1 vto=-0.4 kp=80u
VP vp 0 1.8
{bias}
Vin in 0 pulse(0 1.8 1n .1n .1n 5n 10n)
MP1 g in vp vp mp w=2u l=0.2u
RPD g {rail} 100k
MP2 out g vp vp mp w=2u l=0.2u"
        );
        check("level_shifter", &body, &[], 0);
    }
}

#[test]
fn level_shifter_follows_metered_and_buffered_mux_rails() {
    let mux = "V33 hi 0 3.3
V12 lo 0 1.2
Von on 0 1
Voff off 0 0
S1 measured local on 0 sw
S2 lo local off 0 sw
.model sw sw vt=0.5 vh=0 ron=10 roff=1g
Vsig in 0 1.2
MP out in local local p w=4u l=1u
.model p pmos level=1 vto=-0.6 kp=50u
Rload out 0 10k";
    let violation = |deck: &str| {
        let d = check("level_shifter", deck, &[], 1);
        let hit = &d["checks"].array()[1];
        assert_eq!(hit["object"].string(), "mp");
        assert_eq!(hit["value"].number().to_bits(), (3.3_f64 - 1.2).to_bits());
    };
    for link in [
        "Vam hi measured 0",
        "Vam measured hi DC 0",
        ".param sense=0\nVam hi measured {sense}",
        "Vam1 mid hi 0\nVam2 mid measured 0",
        "Ebuf measured 0 hi 0 1",
        "Rshunt hi measured 1m",
    ] {
        violation(&format!("{mux}\n{link}"));
    }
    // The grounded gate source starts at zero but has a known 1.2 V high.
    let pulse = mux.replace("Vsig in 0 1.2", "Vsig in 0 PULSE(0 1.2 1n 1p 1p 3n 10n)");
    violation(&format!("{pulse}\nVam hi measured 0"));
    let single = mux.replace("S2 lo local off 0 sw", "");
    violation(&format!("{single}\nVam hi measured 0"));
    // Neither a DC offset nor a zero-starting waveform is a short.
    for link in [
        "Vam hi measured 2.1",
        "Vam hi measured DC 0 PULSE(0 2.1 1n 1p 1p 3n 10n)",
        "Ebuf measured 0 hi 0 0.8",
        "Hbuf measured 0 V33 10",
        "Ebuf measured 0 hi 0 1 TD=1n",
        "Bbuf measured 0 V=v(hi)*0.9",
        "Ebuf measured 0 VALUE={v(hi)*0.9}",
        "Ebuf measured 0 LAPLACE hi 0 1 / 1,1n",
    ] {
        for circuit in [mux, &single] {
            check("level_shifter", &format!("{circuit}\n{link}"), &[], 5);
        }
    }

    // An unresolved leg cannot erase an independent 3.3 V violation.
    let other = "Ebuf measured 0 hi 0 0.8";
    check(
        "level_shifter",
        &format!("{mux}\n{other}\nS3 hi local on 0 sw"),
        &[],
        1,
    );
    // The negative output is ground. It must not taint unrelated branches.
    check(
        "level_shifter",
        &format!("{mux}\nEother x 0 hi 0 0.8\nRtie measured 0 1k"),
        &[],
        0,
    );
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
fn bulk_diode_uses_dc_and_still_checks_the_trajectory() {
    let deck = "forward-biased body
Vdd vdd 0 DC 1.8 PWL(0 0 1u 1.8)
Vb b 0 DC 1.2 PWL(0 0 1u 1.2)
Vg g 0 1
Rs s 0 1k
RD vdd d 1k
M1 d g s b nm w=1u l=1u
.model nm nmos(level=1 vto=0.4 kp=100u)";
    let args = ["check", "--erc", "test.sp", "--rules", "bulk_diode"];
    let dc = Fixture::new(deck).deterministic(&args, 1);
    assert_eq!(dc["summary"]["violations"].number(), 1.);
    let ramp = deck.replace("DC 1.2", "DC 0");
    Fixture::new(&ramp).deterministic(&args, 0);
    Fixture::new(&format!("{ramp}\n.tran 5n 1u")).deterministic(&args, 1);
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

const BJT_DRIVER: &str = "BiCMOS driver
VDD vdd 0 1.8
VIN in 0 pulse(0 1.8 5n 1n 1n 100n 200n)
RB in b 20k
Q1 x b 0 qn
M2 x in vdd vdd p w=10u l=1u
CL x 0 50f
M8 o x 0 0 n w=1u l=1u
RO vdd o 10k
.model qn npn is=1e-15 bf=100
.model n nmos level=1 vto=0.4 kp=100u
.model p pmos level=1 vto=-0.4 kp=50u
.tran 1n 40n
.end";

fn check_driver(deck: &str, extra: &[&str], exit: i32) {
    let fixture = Fixture::new(deck);
    let [one, four] = ["1", "4"].map(|workers| {
        let mut args = vec!["check", "--erc", "test.sp", "--rules", "dyn_highz"];
        args.extend(["--threads", workers]);
        args.extend_from_slice(extra);
        fixture.run(&args, exit)
    });
    assert_eq!(one, four);
    assert!(one.contains(if exit == 0 {
        "PASS dyn_highz"
    } else {
        "FAIL dyn_highz(x)"
    }));
}

#[test]
fn issue_1527_dyn_highz_measures_bjt_base_junction_drive() {
    for (kind, emitter, rail, current) in [("npn", "0", "vdd", "10u"), ("pnp", "vdd", "0", "-10u")]
    {
        let deck = format!("Ib 0 b {current}\nRc {rail} c 100\nQ1 c b {emitter} q\n.model q {kind} bf=100 is=1e-16");
        // At 27 C the biased junction presents Ib / Vt, about 387 uS.
        for (limit, exit) in [("300u", 0), ("400u", 1)] {
            check("dyn_highz", &deck, &["--node", "b", "--g-min", limit], exit);
        }
    }
    // Both junctions conduct, sharing one base resistor. At 10 uA
    // the total input resistance is 10k + Vt/Ib, about 12.59 kohm.
    let tied = "Ib 0 b 10u\nQ1 0 b 0 q\n.model q npn rb=10k bf=100 is=1e-16";
    for (limit, exit) in [("79u", 0), ("80u", 1)] {
        check("dyn_highz", tied, &["--node", "b", "--g-min", limit], exit);
    }
}

#[test]
fn issue_1527_dyn_highz_reflects_emitter_and_collector_resistance_into_the_base() {
    for (kind, rail, supply, current) in [("npn", "0", "hi", "10u"), ("pnp", "hi", "0", "-10u")] {
        for (collector, emitter, resistor, model) in [
            (supply, "e", format!("Re e {rail} 1k"), ""),
            (supply, rail, String::new(), "re=1k"),
            ("c", supply, format!("Rc c {rail} 1k"), ""),
            (rail, supply, String::new(), "rc=1k"),
        ] {
            let deck = format!(
                "Vcc hi 0 3\nIb 0 b {current}\nQ1 {collector} b {emitter} q\n{resistor}\n.model q {kind} bf=100 br=100 is=1e-16 {model}"
            );
            // Rin = Vt/Ib + (BF + 1) Re = 103.59 kohm at 27 C.
            // Swapping C and E gives the same result with BR and Rc.
            for (limit, exit) in [("9.64u", 0), ("9.66u", 1)] {
                check("dyn_highz", &deck, &["--node", "b", "--g-min", limit], exit);
            }
        }
    }
}

#[test]
fn issue_1527_dyn_highz_does_not_certify_a_coupled_emitter_load() {
    let deck = "Vcc hi 0 3\nIb 0 b 10u\nQ1 hi b e q\nRe e 0 1k\nRfb b e 1meg\n.model q npn bf=100 is=1e-16";
    // Rfb couples the base to the load. Only the Rfb + Re path is certain.
    for (limit, exit) in [("0.9u", 0), ("100u", 5)] {
        check("dyn_highz", deck, &["--node", "b", "--g-min", limit], exit);
    }
}

#[test]
fn issue_1527_dyn_highz_accounts_for_biased_fet_loads() {
    // The conducting switch dominates Rp. The passive network alone cannot
    // establish the base impedance, even across a series resistor.
    let nmos = "M1 e hi 0 0 sw w=10u l=1u\n.model sw nmos level=1 vto=.5 kp=1m";
    let pmos = "M1 e 0 hi hi sw w=10u l=1u\n.model sw pmos level=1 vto=-.5 kp=1m";
    let jfet = "Rs e d 10\nJ1 d 0 0 sw\n.model sw njf vto=-1 beta=10m";
    for (kind, current, pins, rail, switch) in [
        ("npn", "10u", "hi b e", "0", nmos),
        ("pnp", "-10u", "0 b e", "hi", pmos),
        ("npn", "10u", "e b hi", "0", jfet),
    ] {
        let deck = format!(
            "Vcc hi 0 3\nIb 0 b {current}\nQ1 {pins} q\nRp e {rail} 1g\n{switch}\n.model q {kind} bf=100 br=100 is=1e-16"
        );
        let d = check("dyn_highz", &deck, &["--node", "b", "--g-min", "100u"], 5);
        assert_eq!(d["diagnostics"].array()[0]["object"].string(), "q1");
        let driven = format!("{deck}\nRb b {rail} 1meg");
        check("dyn_highz", &driven, &["--node", "b", "--g-min", "0.9u"], 0);
    }
}

#[test]
fn issue_1527_dyn_highz_keeps_junctions_to_a_clamped_base() {
    for (kind, base, current) in [("npn", "hi", "10u"), ("pnp", "0", "-10u")] {
        let deck = format!(
            "Vcc hi 0 3\nQ1 e {base} e q\nIload e 0 {current}\n.model q {kind} bf=100 br=100 is=1e-16"
        );
        // The tied C/E lead sees both junctions in parallel, Iload / Vt.
        for (limit, exit) in [("300u", 0), ("400u", 1)] {
            check("dyn_highz", &deck, &["--node", "e", "--g-min", limit], exit);
        }
        // Opening either terminal leaves the other junction connected.
        for pins in [format!("open {base} e"), format!("e {base} open")] {
            let open = deck.replace(&format!("e {base} e"), &pins);
            check("dyn_highz", &open, &["--node", "e", "--g-min", "100u"], 0);
        }
    }
    // Both junctions share one base contact, giving 10k + Vt/Iload.
    let tied = "Q1 e vdd e q\nIload e 0 10u\n.model q npn rb=10k bf=100 is=1e-16";
    for (limit, exit) in [("79u", 0), ("80u", 1)] {
        check("dyn_highz", tied, &["--node", "e", "--g-min", limit], exit);
    }
    // A clamped collector and finite Re leave the B-E junction conducting
    // even when the passive C-E channel alone has negligible slope.
    let access = "Vcc hi 0 3\nQ1 hi vdd e q\nIload e 0 10u\n.model q npn re=1k bf=100 is=1e-16";
    check("dyn_highz", access, &["--node", "e", "--g-min", "1u"], 0);
}

#[test]
fn issue_1527_dyn_highz_counts_each_clamped_base_contact_once() {
    for (kind, bias) in [("npn", "0.8"), ("pnp", "-0.8")] {
        // Swap the gains with C/E so the Re case has the same intrinsic
        // slopes. Both paths from the probe share one 100 ohm contact.
        for (node, load, model) in [
            ("c", "Re e 0 1", "bf=100 rc=100"),
            ("e", "Rc c 0 1", "bf=1 br=100 re=100"),
        ] {
            let deck = format!(
                "Vb b 0 {bias}\nQ1 c b e q\n{load}\nC1 {node} 0 1p\n.model q {kind} {model} is=1e-16"
            );
            check("dyn_highz", &deck, &["--node", node, "--g-min", "8m"], 0);
            let d = check("dyn_highz", &deck, &["--node", node, "--g-min", "12m"], 1);
            // At 27 C the intrinsic network and load add about 10.3 ohms.
            let g = d["checks"].array()[1]["value"].number();
            assert!((9.06e-3..9.08e-3).contains(&g), "{deck}: {g} S");
        }
    }
}

#[test]
fn issue_1527_dyn_highz_diode_connected_bjt_with_emitter_resistor() {
    let deck = "Ib 0 b 10u\nQ1 b b e q\nRe e 0 1k\n.model q npn bf=100 is=1e-16";
    // The common C/B lead sees Re + Vt/I, about 3.59 kohm.
    for (limit, exit) in [("275u", 0), ("280u", 1)] {
        check("dyn_highz", deck, &["--node", "b", "--g-min", limit], exit);
    }
}

#[test]
fn dyn_highz_saturated_bjt_holds_a_discharged_gate() {
    // At 18 mV the collector current settles to zero. Grounding the
    // base instead leaves the gate genuinely floating after M2 turns off.
    check_driver(BJT_DRIVER, &[], 0);
    check_driver(&BJT_DRIVER.replace("RB in", "RB 0"), &[], 1);
}

#[test]
fn dyn_highz_forward_active_bjt_discharges_a_large_gate_load() {
    // Q1 sinks about 0.55 mA throughout the slow discharge, with no Early effect.
    let slow = BJT_DRIVER
        .replace("RB in b 20k", "RB in b 200k")
        .replace("CL x 0 50f", "CL x 0 100p");
    check_driver(&slow, &[], 0);
}

fn check_gate(deck: &str, g_min: &str, exit: i32) {
    check_driver(deck, &["--node", "x", "--g-min", g_min], exit);
}

fn with_bsim4(deck: &str) -> String {
    deck.replace(
        "level=1 vto=0.4 kp=100u",
        "level=54 vth0=.4 k1=.53 k2=-.0186",
    )
}

#[test]
fn dyn_highz_pnp_charges_and_holds_a_gate() {
    let pnp = BJT_DRIVER
        .replace("pulse(0 1.8", "pulse(1.8 0")
        .replace("Q1 x b 0 qn", "Q1 x b vdd qp")
        .replace("M2 x in vdd vdd p", "M2 x in 0 0 n")
        .replace("qn npn", "qp pnp");
    check_gate(&pnp, "10u", 0);
    check_gate(&pnp.replace("RB in", "RB vdd"), "10u", 1);
    // A negative collector current charges the load throughout the ramp.
    let slow = pnp.replace("20k", "200k").replace("50f", "100p");
    check_gate(&slow, "10u", 0);
}

#[test]
fn dyn_highz_forward_active_emitter_follower_drives_a_mos_gate() {
    let follower = "Emitter follower with a current sink
VDD vdd 0 3.3
VIN in 0 1.8
VBIAS bias 0 0.7
Q1 vdd in x qn
Q2 x bias 0 qn
M8 o x 0 0 n w=1u l=1u
RO vdd o 10k
.model qn npn is=1e-15 bf=100
.model n nmos level=1 vto=0.4 kp=100u
.tran 1n 10n
.end";
    check_driver(follower, &[], 0);
    // Reflect the follower about mid-supply to check the PNP gm sign.
    let pnp = follower
        .replace("in 0 1.8", "in 0 1.5")
        .replace("bias 0 0.7", "bias 0 2.6")
        .replace("Q1 vdd in x qn", "Q1 0 in x qp")
        .replace("Q2 x bias 0 qn", "Q2 x bias vdd qp")
        .replace("qn npn", "qp pnp");
    check_gate(&pnp, "10u", 0);
}

#[test]
fn dyn_highz_source_follower_drives_a_mos_gate() {
    // Both channels are saturated. Only the source of the upper device
    // supplies the 300 µS slope at x, independent of printed D/S order.
    for pins in ["vdd in x", "x in vdd"] {
        let deck = |bias, devices| {
            format!(
                "Source follower
VDD vdd 0 3.3
VIN in 0 1.8
VBIAS bias 0 {bias}
{devices}
M8 o x 0 0 n w=1u l=1u
RO vdd o 10k
.model n nmos level=1 vto=0.4 kp=100u
.tran 1n 10n
.end"
            )
        };
        let mos = deck(
            "0.7",
            format!("M1 {pins} 0 n w=10u l=1u\nM2 x bias 0 0 n w=10u l=1u"),
        );
        let jfet = deck(
            "-0.7",
            format!("J1 {pins} j\nJ2 x bias 0 j\n.model j njf vto=-1 beta=500u"),
        );
        check_gate(&with_bsim4(&mos), "50u", 0);
        // With the bulk fixed, gmbs adds 61.7 µS at Vs = 0.8792 V.
        // Shorting it to the source keeps the original 300 µS slope.
        let body = mos.replace("kp=100u", "kp=100u gamma=.5 phi=.6");
        check_gate(&body, "360u", 0);
        check_gate(&body, "363u", 1);
        let tied = body.replace(&format!("M1 {pins} 0 n"), &format!("M1 {pins} x n"));
        for follower in [mos, jfet, tied] {
            check_gate(&follower, "10u", 0);
            check_gate(&follower, "299u", 0);
            check_gate(&follower, "301u", 1);
        }
    }
}

#[test]
fn dyn_highz_depletion_load_charges_through_the_source() {
    // At fixed Vgs the DC slope vanishes. The 1.75 mA source current
    // still charges x, with the opposite sign to the active drain flow.
    for device in [
        "J1 dd x x j\n.model j njf vto=-1 beta=1.75m",
        "J1 x g dd j\nRG x g 100\n.model j njf vto=-1 beta=1.75m",
        "M1 dd x x x n w=1u l=1u\n.model n nmos level=1 vto=-1 kp=3.5m",
    ] {
        let deck = format!(
            "Depletion load\nVdd dd 0 3\n{device}\nCL x 0 100p ic=0\n.tran 100p 10n uic\n.end"
        );
        check_gate(&deck, "10u", 0);
        check_gate(&deck, "1m", 1);
    }
}

#[test]
fn dyn_highz_saturated_fet_discharges_a_large_gate_load() {
    let slew = |device: &str| {
        BJT_DRIVER
            .replace("RB in b 20k\nQ1 x b 0 qn", device)
            .replace("50f", "100p")
    };
    // A 0.98 mA channel discharges x even where gds vanishes.
    check_gate(&slew("M1 y in 0 0 n w=10u l=1u\nRW y x 1"), "10u", 0);
    let opposed =
        slew("M1 y in 0 0 n w=10u l=1u\nRW y x 1\nIhold 0 x pulse(0 975u 5n 1n 1n 100n 200n)");
    check_gate(&opposed, "1u", 0);
    check_gate(&opposed, "10u", 1);
    // Both channels saturate. Only after the upper FET reaches the
    // capacitor can the lower one see the 0.32 mA discharge through y.
    let tail = "M1 y in 0 0 tail w=10u l=1u";
    let upper = "M3 x vdd y 0 n w=40u l=1u";
    for pair in [[tail, upper], [upper, tail]] {
        let stack = format!(
            "{}\n.model tail nmos level=1 vto=1 kp=100u",
            pair.join("\n")
        );
        check_gate(&slew(&stack), "10u", 0);
    }
    for (d, s) in [("x", "0"), ("0", "x")] {
        let mos = slew(&format!("M1 {d} in {s} 0 n w=10u l=1u"));
        check_gate(&mos, "10u", 0);
        check_gate(&with_bsim4(&mos), "200u", 0);
        // Opposing current leaves just 5 µA discharging the load.
        let balanced = mos.replace("CL x", "Ihold 0 x pulse(0 975u 5n 1n 1n 100n 200n)\nCL x");
        check_gate(&balanced, "1u", 0);
        check_gate(&balanced, "10u", 1);
        let jfet = format!(
            "Vctl ctl 0 pulse(-1.8 0 5n 1n 1n 100n 200n)
J1 {d} ctl {s} j
.model j njf vto=-1.4 beta=500u"
        );
        check_gate(&slew(&jfet), "10u", 0);
    }
}

#[test]
fn dyn_highz_diode_connected_mirror_input_includes_transconductance() {
    // The 120 kΩ feed alone falls below 10 µS. Tying the gate to the
    // active drain makes the MOS1 channel contribute about 145 µS.
    for pins in ["x x 0", "0 x x"] {
        let mirror = format!(
            "NMOS mirror
VDD vdd 0 1.8
R1 vdd x 120k
M1 {pins} 0 n w=10u l=1u
M2 o x 0 0 n w=10u l=1u
RO vdd o 10k
.model n nmos level=1 vto=0.4 kp=100u
.tran 1n 10n
.end"
        );
        check_gate(&mirror, "10u", 0);
        check_gate(&mirror, "150u", 1);
        let via_rg = mirror
            .replace(&format!("M1 {pins} 0 n"), "M1 x g 0 0 n")
            .replace("RO vdd", "RG x g 100\nRO vdd");
        check_gate(&via_rg, "10u", 0);
        // A 10 µV central difference along Vg = Vd gives 246.4 µS.
        // The fixed bulk contributes no gmbs to the diode slope.
        let bsim = with_bsim4(&mirror);
        check_gate(&bsim, "10u", 0);
        check_gate(&bsim, "245u", 0);
        check_gate(&bsim, "248u", 1);
        let jfet = mirror.replace(
            &format!("M1 {pins} 0 n w=10u l=1u"),
            &format!("J1 {pins} j\n.model j njf vto=-.01 beta=200u"),
        );
        check_gate(&jfet, "10u", 0);
    }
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
fn dyn_dcpath_splits_reversals_between_accepted_samples() {
    // Both pulses exceed 1 mA for 883 ps. The reversal spends 17 ps below it.
    for middle in ["", "0.9n 0"] {
        let body = format!(
            "V1 a 0 PWL(0 0 0.1n 1.2 0.8n 1.2 {middle} 1n -1.2 1.7n -1.2 1.8n 0 3n 0)\nR1 a 0 100"
        );
        check("dyn_dcpath", &body, &[], 0);
        // A longer second pulse still fails, dated from the negative threshold.
        let long = body.replace("1.7n", "2n").replace("1.8n", "2.1n");
        let report = check("dyn_dcpath", &long, &[], 1);
        let hit = &report["checks"].array()[1];
        assert_eq!(hit["object"].string(), "r1");
        assert!((hit["t_s"].number() - 0.908333333e-9).abs() < 1e-15);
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
fn dyn_nodecap_refers_series_junctions_to_external_pins() {
    for (device, limit, expected) in [
        ("D1 a 0 dd\n.model dd d cjo=10p rs=5", "5p", 10e-12),
        (
            "J1 a 0 0 jj\n.model jj njf vto=-0.1 beta=1u cgd=10p rd=5",
            "5p",
            10e-12,
        ),
        (
            "Q1 vdd a 0 qq\n.model qq npn is=1e-18 cje=1p cjc=5p rb=100",
            "2p",
            4.78e-12,
        ),
        (
            "M1 a 0 0 0 nn w=1u l=1u\n.model nn nmos level=1 cbd=10p rd=5",
            "5p",
            10e-12,
        ),
    ] {
        for extra in ["", "D9 0 vdd dz\n.model dz d"] {
            let body = format!("R1 a 0 1k\n{device}\n{extra}");
            let doc = check(
                "dyn_nodecap",
                &body,
                &["--node", "a", "--cap-max", limit],
                1,
            );
            let hit = &doc["checks"].array()[1];
            let cap = hit["value"].number();
            assert!((cap - expected).abs() < 0.01e-12, "{body}: {cap:e}");
        }
    }
}
#[test]
fn dyn_nodecap_counts_each_jfet_and_shunt_once() {
    let body = ".options cshunt=2p
R1 a 0 1k
R2 b 0 1k
J1 a 0 0 j1
J2 b 0 0 j2
J3 a 0 0 j3
.model j1 njf vto=-0.1 beta=1u cgd=3p
.model j2 njf vto=-0.1 beta=1u cgd=11p rd=5
.model j3 njf vto=-0.1 beta=1u cgd=7p";
    // At zero bias Gds = 2 beta |Vto|. The external Cgd contribution
    // is attenuated twice through RD. The shunt is on the public pin.
    let b = 2e-12 + 11e-12 / (1.0_f64 + 5. * 2. * 1e-6 * 0.1).powi(2);
    for (node, expected) in [("a", 12e-12), ("b", b)] {
        let doc = check("dyn_nodecap", body, &["--node", node, "--cap-max", "0"], 1);
        let cap = doc["checks"].array()[1]["value"].number();
        assert!((cap - expected).abs() < 1e-20, "{node}: {cap:e}");
    }
}

#[test]
fn dyn_nodecap_keeps_meyer_storage_in_mixed_decks() {
    for extra in [
        "",
        "D1 0 vdd dz\n.model dz d is=1e-14",
        "J1 vdd 0 0 jj\n.model jj njf vto=-1 beta=1u",
    ] {
        for (overlap, added) in [("", 0.), ("cgso=0.1n", 1e-15)] {
            let body = format!(
                "{extra}
Rg g 0 1k
MP out g vdd vdd pm w=20u l=1u
MN out g 0 0 nm w=10u l=1u
CL out 0 10f
.model nm nmos level=1 vto=0.4 kp=200u tox=10n {overlap}
.model pm pmos level=1 vto=-0.4 kp=80u tox=10n"
            );
            let doc = check(
                "dyn_nodecap",
                &body,
                &["--node", "g", "--cap-max", "80f"],
                1,
            );
            let hit = &doc["checks"].array()[1];
            assert_eq!(hit["t_s"].number(), 0.);
            // Full PMOS oxide and 2/3 of the NMOS oxide, plus overlap once.
            let cap = hit["value"].number();
            assert!((cap - (92.08e-15 + added)).abs() < 0.01e-15, "{cap:e}");
        }
    }
}
#[test]
fn ideal_line_carries_a_drive_but_does_not_supply_one() {
    let rule = [
        "check",
        "--erc",
        "test.sp",
        "--rules",
        "floating_gate,dyn_highz",
    ];
    for (drive, reference, init, exit) in [
        ("Vin a 0 1", "0", "", 0),
        ("Vin a 0 1\nVref r 0 0.1", "r", "", 0),
        ("", "0", "uic", 1),
    ] {
        // UIC gives the open line a trajectory without a singular DC solve.
        let f = Fixture::new(&format!(
            "gate\nVdd dd 0 1\n{drive}\nT1 a 0 b {reference} z0=50 td=1n
Mgate dd b 0 0 n w=1u l=1u
.model n nmos level=1 vto=.4
.tran 100p 3n {init}\n.end"
        ));
        let doc = f.deterministic(&rule, exit);
        for rule in ["floating_gate", "dyn_highz"] {
            let check = doc["checks"]
                .array()
                .iter()
                .find(|c| c["name"].string() == rule)
                .unwrap();
            assert_eq!(
                check["status"].string(),
                if exit == 0 { "PASS" } else { "FAIL" }
            );
        }
    }
}

#[test]
fn distributed_line_capacitance_requires_a_terminal_model() {
    // TD/Z0 and length times C each give 20 pF of distributed capacitance.
    for line in [
        "T1 a 0 b 0 z0=50 td=1n",
        "O1 a 0 b 0 wire\n.model wire LTRA(len=1 l=50n c=20p)",
        "W1 N=1 a 0 b 0 RLGCMODEL=wire L=1\n.model wire W MODELTYPE=RLGC N=1 Lo=50n Co=20p",
    ] {
        let body = format!("Vin a 0 1\n{line}\nRload b 0 1k\n{CLEAN}");
        for opts in [
            &["--cap-max", "5p"][..],
            &["--node", "b", "--cap-max", "5p"][..],
        ] {
            let doc = check("dyn_nodecap", &body, opts, 5);
            assert!(doc["checks"].array()[0]["reason"]
                .string()
                .contains("distributed capacitance"));
        }
        check(
            "dyn_nodecap",
            &body,
            &["--node", "out", "--cap-max", "5p"],
            0,
        );
        // A line can supply missing capacitance but cannot undo an excess.
        let limits = ["--node", "b", "--cap-min", "1p", "--cap-max", "5p"];
        for (cap, exit) in [("0.5p", 5), ("5p", 5), ("6p", 1)] {
            let deck = format!("{body}\nCload b 0 {cap}");
            check("dyn_nodecap", &deck, &limits, exit);
        }
    }
}

#[test]
fn violated_assertion_keeps_the_erc_violation() {
    let f = Fixture::new(&format!(
        "assertion\nVDD vdd 0 1\n{CLEAN}\n.assert v(out) max=0.7\n.tran 100p 3n\n.end"
    ));
    let doc = f.deterministic(
        &[
            "check",
            "--erc",
            "test.sp",
            "--rules",
            "dyn_nodecap",
            "--cap-max",
            "0.5p",
        ],
        1,
    );
    for kind in ["assert", "dyn_nodecap"] {
        assert!(doc["checks"]
            .array()
            .iter()
            .any(|c| { c["kind"].string() == kind && c["status"].string() == "FAIL" }));
    }
}

#[test]
fn deck_assertions_bind_with_default_and_static_erc_rules() {
    for (limit, exit) in [("0.7", 1), ("1.1", 0)] {
        let f = Fixture::new(&format!(
            "assertion\nVDD vdd 0 1\n{CLEAN}\n.assert v(out) max={limit}\n.tran 100p 3n\n.end"
        ));
        for args in [
            &["check", "--erc", "test.sp"][..],
            &["check", "--erc", "test.sp", "--rules", "floating_gate"][..],
        ] {
            let doc = f.deterministic(args, exit);
            let assertion = doc["checks"]
                .array()
                .iter()
                .find(|c| c["kind"].string() == "assert")
                .unwrap();
            assert_eq!(assertion["name"].string(), "v(out)");
            assert_eq!(
                assertion["status"].string(),
                if exit == 0 { "PASS" } else { "FAIL" }
            );
            assert!(matches!(assertion["binding"], Json::True));
        }
    }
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

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

fn osdi_highz(f: &Fixture, limit: &str, exit: i32) -> Json {
    f.deterministic(
        &[
            "check",
            "--erc",
            "test.sp",
            "--rules",
            "dyn_highz",
            "--node",
            "o",
            "--g-min",
            limit,
            "--osdi",
            "./mos.osdi",
        ],
        exit,
    )
}

#[test]
fn dyn_highz_prefers_osdi_pin_stamp_and_falls_back_to_native_gds() {
    // Export intrinsic gds in place of ids. Small RD makes the private AC
    // block singular in this fixture. RD=2 also invalidates the fallback.
    let source = include_str!("../../../zams-osdi/tests/osdi_mock/mock_mos4.c")
        .replace("\"ids\"", "\"gds\"")
        .replace(
            "return limited ?",
            "i->op=i->rd==2 ? NAN : gds;
            if (i->rd<=2 && (info->flags & ANALYSIS_AC)) i->g[4*N+4]=0;
            return limited ?",
        );
    let deck = |rd| {
        format!("native\n.model mod mos4\nVg g 0 1\nM1 o g 0 0 mod rd={rd}\nC1 o 0 1p\n.tran 100p 2n\n.end")
    };
    let f = Fixture::new(&deck("2k"));
    let src = f.0.join("channel.c");
    std::fs::write(&src, source).unwrap();
    native::compile(&src, &f.0.join("mos.osdi"), &[]);
    let fail = osdi_highz(&f, "1m", 1);
    let g = fail["checks"].array()[1]["value"].number();
    assert!((g - 0.006 / 13.).abs() < 1e-15, "{g}");
    std::fs::write(f.0.join("test.sp"), deck("1")).unwrap();
    osdi_highz(&f, "6m", 0);
    osdi_highz(&f, "6.01m", 1);
    std::fs::write(f.0.join("test.sp"), deck("2")).unwrap();
    osdi_highz(&f, "1m", 5);
}

#[cfg(unix)]
#[test]
fn dyn_highz_samples_osdi_channel_without_a_native_gds_output() {
    // The mock has an ids output and a D/G/S/B Jacobian. At Vds = 0,
    // beta * (Vgs - Vth) is 6 mS in either terminal orientation.
    for pins in ["o g 0", "0 g o"] {
        let f = wave_a::native(&format!(
            "native\n.model mod mos4\nVg g 0 1\nM1 {pins} 0 mod\nC1 o 0 1p\n.tran 100p 2n\n.end"
        ));
        for (limit, exit) in [("6m", 0), ("6.01m", 1)] {
            osdi_highz(&f, limit, exit);
        }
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

#[test]
fn nodecap_reduces_derivative_rows_at_each_bias() {
    let deck = include_str!("../../../../tests/fixtures/issues/1304/law.sp");
    let run = |deck: &str, limit, value, exit| {
        Fixture::new(deck).deterministic(
            &[
                "check",
                "--erc",
                "test.sp",
                "--rules",
                "dyn_nodecap",
                "--node",
                "b",
                limit,
                value,
            ],
            exit,
        )
    };
    let law = "C2 b 0 c='1p*(1+v(b))'";
    for card in [law, "C2 b 0 q='1p*(v(b)+v(b)*v(b)/2)'"] {
        let deck = deck.replace(law, card);
        let initial = run(&deck, "--cap-max", "0.9p", 1);
        let hit = &initial["checks"].array()[1];
        assert_eq!(hit["t_s"].number(), 0.);
        assert_eq!(hit["value"].number(), 1e-12);
        run(&deck, "--cap-min", "0.5p", 0);
        let later = run(&deck, "--cap-max", "1.5p", 1);
        let hit = &later["checks"].array()[1];
        assert!(hit["t_s"].number() > 1e-9);
        assert!((1.5e-12..1.6e-12).contains(&hit["value"].number()));
    }
    // Count each direct Q stamp only once in a mixed deck.
    let mixed = deck.replace(
        law,
        &format!("{law}\nC3 b 0 0.2p\nC4 b 0 q='0.3p*v(b)'\nD1 0 in d\n.model d d"),
    );
    for case in [mixed, deck.replace(law, "B2 b 0 i='1.5p*ddt(v(b))'")] {
        let result = run(&case, "--cap-max", "1.4p", 1);
        assert!((result["checks"].array()[1]["value"].number() - 1.5e-12).abs() < 1e-24);
    }
    // The solver can eliminate a prescribed derivative. Without a stamp
    // the rule cannot certify the node as having zero capacitance.
    run(
        &deck.replace("R1 in b 1k", "V2 b 0 1"),
        "--cap-max",
        "1.5p",
        5,
    );
}

#[test]
fn analytic_sources_set_domains_and_default_slew_swing() {
    let domain = include_str!("../../../../tests/fixtures/issues/1305/domain.sp");
    let exp = "exp(0 3.3 1n 1n 500n 1n)";
    for source in [
        exp,
        "dc 1.2 exp(0 3.3 1n 1n 500n 1n)",
        "sin(1.65 -1.65 10meg)",
    ] {
        let f = Fixture::new(&domain.replace(exp, source));
        let result = f.deterministic(
            &["check", "--erc", "test.sp", "--rules", "level_shifter"],
            1,
        );
        let hit = &result["checks"].array()[1];
        assert_eq!(hit["object"].string(), "mp2");
        assert!((hit["value"].number() - 2.1).abs() < 1e-12);
    }
    let deck = include_str!("../../../../tests/fixtures/issues/1305/sine.sp");
    let sin = "sin(0.5 0.5 10meg)";
    let args = [
        "check",
        "--erc",
        "test.sp",
        "--rules",
        "slew",
        "--slew-max",
        "20n",
    ];
    for source in [sin, "sffm(0.5 0.5 10meg 0 1meg)"] {
        let f = Fixture::new(&deck.replace(sin, source));
        let result = f.deterministic(&args, 1);
        assert_eq!(result["summary"]["vdd"].number(), 1.);
        let duration = result["checks"].array()[1]["value"].number();
        assert!((duration - 0.8_f64.asin() / (std::f64::consts::PI * 1e7)).abs() < 1e-12);
        f.deterministic(&[&args[..], &["--vdd", "0.5"]].concat(), 0);
    }
    let am = Fixture::new(&deck.replace(sin, "am(0.5 0 1 1meg 10meg)"));
    let result = am.deterministic(
        &["check", "--erc", "test.sp", "--rules", "level_shifter"],
        0,
    );
    assert_eq!(result["summary"]["vdd"].number(), 1.5);
    // A finite second supply cannot bound a growing sine.
    let growing = Fixture::new(&deck.replace(sin, "sin(0.5 0.5 10meg 0 -1e5)\nV2 other 0 1"));
    growing.deterministic(&args, 5);
    growing.deterministic(&[&args[..], &["--vdd", "1"]].concat(), 1);
}

#[test]
fn parasitic_resistors_join_gate_and_current_paths() {
    let short = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/1325/short.sp"
    ));
    let args = [
        "check",
        "--erc",
        "test.sp",
        "--slew-max",
        "1",
        "--parasitics",
    ];
    for (name, contents, line) in [
        (
            "short.dspf",
            include_str!("../../../../tests/fixtures/issues/1325/short.dspf"),
            4.,
        ),
        (
            "short.spef",
            include_str!("../../../../tests/fixtures/issues/1325/short.spef"),
            10.,
        ),
    ] {
        std::fs::write(short.0.join(name), contents).unwrap();
        let report = short.deterministic(&[&args[..], &[name]].concat(), 1);
        assert_eq!(report["summary"]["violations"].number(), 2.);
        let diagnostics = report["diagnostics"].array();
        assert!(diagnostics
            .iter()
            .any(|d| d["code"].string() == "dyn_dcpath" && d["object"].string() == "m1"));
        assert!(diagnostics
            .iter()
            .any(|d| d["code"].string() == "dyn_dcpath"
                && d["file"].string().ends_with(name)
                && d["line"].number() == line));
        short.deterministic(&[&args[..], &[name, "--i-min", "20m"]].concat(), 0);
    }
    let ports = Fixture::new(
        &include_str!("../../../../tests/fixtures/issues/1325/short.sp").replace("M1 vdd", "M1 vd"),
    );
    std::fs::write(
        ports.0.join("boundary.spef"),
        include_str!("../../../../tests/fixtures/issues/1325/boundary.spef"),
    )
    .unwrap();
    let report = ports.deterministic(&[&args[..], &["boundary.spef"]].concat(), 1);
    assert!(report["diagnostics"]
        .array()
        .iter()
        .any(|d| d["code"].string() == "dyn_dcpath" && d["object"].string() == "m1"));
    let gate = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/1325/gate.sp"
    ));
    std::fs::write(
        gate.0.join("gate.dspf"),
        include_str!("../../../../tests/fixtures/issues/1325/gate.dspf"),
    )
    .unwrap();
    gate.deterministic(&[&args[..], &["gate.dspf"]].concat(), 0);
}

#[test]
fn slew_closes_a_touch_or_hold_at_either_entry_threshold() {
    for (rail, threshold) in [(1, "0.9"), (0, "0.1")] {
        for (leave, exit) in [(11, 5), (12, 5), (22, 1)] {
            let f = Fixture::new(&format!(
                "threshold return\nVdd vdd 0 1\nV1 a 0 PWL(0 {rail} 10n {rail} 11n {threshold} \
                 {leave}n {threshold} {}n {rail} 60n {rail})\nR1 a 0 1k\n.tran 0.1n 60n\n.end\n",
                leave + 1
            ));
            let report = f.deterministic(&["check", "--erc", "test.sp", "--rules", "slew"], exit);
            if exit == 1 {
                assert!((report["checks"].array()[1]["value"].number() - 11e-9).abs() < 1e-15);
            }
        }
    }
}

#[test]
fn slew_keeps_slow_excursions_that_return_through_the_entry_threshold() {
    let ramp = include_str!("../../../../tests/fixtures/issues/1340/ramp.sp");
    let pass = include_str!("../../../../tests/fixtures/issues/1340/pass.sp");
    let run = |deck: &str, node, exit| {
        Fixture::new(deck).deterministic(
            &[
                "check", "--erc", "test.sp", "--rules", "slew", "--node", node,
            ],
            exit,
        )
    };
    let long = ramp.replace(".tran 1n 100n", ".tran 1n 250n");
    for wave in [
        &long,
        &long.replace(
            "0 0 100n 1.6 200n 0 300n 0",
            "0 1.8 100n 0.2 200n 1.8 300n 1.8",
        ),
    ] {
        let result = run(wave, "n", 1);
        let hit = &result["checks"].array()[1];
        assert!((hit["t_s"].number() - 11.25e-9).abs() < 1e-15);
        assert!((hit["value"].number() - 177.5e-9).abs() < 1e-15);
    }
    run(ramp, "n", 1);
    run(pass, "out", 1);
    run(&pass.replace("110n", "200n"), "out", 1);
    run(&long.replace("100n", "1n").replace("200n", "2n"), "n", 5);
}

fn ports(body: &str, rules: &str, code: i32) -> Json {
    let deck = format!("port integrity\n.subckt S P G\n{body}\n.ends\nX1 p g S\n.end\n");
    Fixture::new(&deck).deterministic(&["check", "--erc", "test.sp", "--rules", rules], code)
}

fn port_message(d: &Json) -> &str {
    assert_eq!(d["summary"]["violations"].number(), 1.);
    let hit = d["checks"]
        .array()
        .iter()
        .find(|c| matches!(c["object"], Json::String(_)))
        .unwrap();
    let message = hit["reason"].string();
    assert!(message.contains("not connected in this netlist (extractor_name)"));
    message
}

#[test]
fn broken_rail_groups_fragments_and_rules() {
    let d = ports(
        "C1 P 0 1f\nM1 P.t9 G P.N2 0 NM\nR1 P.n2 P.n1 1",
        "pex_ports",
        1,
    );
    let msg = port_message(&d);
    assert!(
        msg.contains("2 fragments") && msg.contains("p.n1, p.n2, p.t9"),
        "{msg}"
    );
    assert!(d["checks"]
        .array()
        .iter()
        .all(|c| c["status"].string() == "FAIL"));
    let single = ports("R1 P P.t1 1\nM1 P.n1 G 0 0 NM", "isolated_rail", 1);
    port_message(&single);
    // A capacitor can be a non-MOS terminal on the orphan side.
    port_message(&ports("R1 P P.t1 1\nC1 P.n1 0 1f", "isolated_rail", 1));
}

#[test]
fn cap_only_port_proves_severed_rail_by_itself() {
    port_message(&ports("C1 P 0 1f\nM1 P.t1 G 0 0 NM", "isolated_rail", 1));
}

#[test]
fn severed_rail_keeps_only_bulk_or_one_terminal() {
    for body in [
        "M1 P.t1 G 0 P NM",
        "M1 P G P.t1 0 NM\nL1 P.t1 P.n2 1n",
        ".subckt Wire a b\nR1 a b 1\n.ends\nM1 P G P.t1 0 NM\nX1 P.t1 P.n2 Wire",
        "M1 P G P.t1 0 NM\nR1 G G.n2 1",
    ] {
        port_message(&ports(body, "isolated_rail", 1));
    }
}

#[test]
fn bulk_only_island_is_suppressed() {
    ports("R1 P P.t1 1\nM1 P G 0 P.t2 NM", "pex_ports", 0);
}

#[test]
fn parallel_pmos_finger_reports_mos_bridge() {
    let d = ports(
        "R1 P P.t1 1\nM1 d G P.t1 P PM\nM2 d G P.t2 P PM",
        "pex_ports",
        1,
    );
    assert!(port_message(&d).contains("MOS D/S bridge"));
}

#[test]
fn island_tied_to_a_port_ground_or_global_is_suppressed() {
    for anchor in ["G", "0", "bias"] {
        ports(
            &format!(".global bias\nR1 P P.t1 1\nV1 P.t2 {anchor} 0\nM1 P.t2 G 0 0 NM"),
            "pex_ports",
            0,
        );
    }
}

#[test]
fn lineage_requires_the_whole_local_port_name() {
    let f = Fixture::new("local\n.subckt S VDD G\nR1 VDD VDD.n1 1\nM1 VVDD.t1 G x.VDD.t2 VDD NM\n.ends\nX1 a b S\n.end");
    f.deterministic(&["check", "--erc", "test.sp", "--rules", "pex_ports"], 0);
}

#[test]
fn wrapped_mos_uses_the_inner_terminal_order() {
    let wrapper = ".subckt W B S G D\nM1 D G S B NM\n.ends\nR1 P P.t1 1";
    ports(&format!("{wrapper}\nX1 P.t2 0 G P W"), "pex_ports", 0);
    port_message(&ports(
        &format!("{wrapper}\nX1 P 0 G P.t2 W"),
        "pex_ports",
        1,
    ));
    let d = ports("R1 P P.t1 1\nX1 0 0 G P.t2 missing", "isolated_rail", 1);
    assert!(port_message(&d).contains("unresolved"));
}

#[test]
fn nested_pex_checked_once_with_no_testbench_connections() {
    let f = Fixture::new(
        "bench
.subckt unused p
.ends
.subckt dut VCTRL g
C1 VCTRL 0 1f
M1 VCTRL.t2 g 0 0 NM
.ends
.subckt bench p g
R1 p 0 1
X1 p g dut
X2 p g dut
.ends
Xt 0 0 bench
.end",
    );
    let d = f.deterministic(&["check", "--erc", "test.sp", "--rules", "pex_ports"], 1);
    assert!(port_message(&d).contains("dut.vctrl"));
}

#[test]
fn handwritten_dotted_node_has_unproven_lineage() {
    let f =
        Fixture::new("handwritten\n.subckt S out g\nM1 out g out.t1 0 NM\n.ends\nX1 a b S\n.end");
    let d = f.deterministic(&["check", "--erc", "test.sp", "--rules", "pex_ports"], 0);
    assert!(d["diagnostics"].array()[0]["message"]
        .string()
        .contains("lineage unproven"));
}

#[test]
fn ignore_port_waives_both_and_notes_unmatched_globs() {
    let f = Fixture::new(
        "waive\n.subckt S VDD G\nC1 VDD 0 1f\nM1 VDD.t1 G 0 0 NM\n.ends\nX1 a b S\n.end",
    );
    let d = f.deterministic(
        &[
            "check",
            "--erc",
            "test.sp",
            "--rules",
            "pex_ports",
            "--ignore-port",
            "V?d*",
            "--ignore-port",
            "unused*",
        ],
        0,
    );
    let notes = d["diagnostics"].array();
    assert_eq!(notes.len(), 1);
    assert!(notes[0]["message"].string().contains("unused*"));
}

#[test]
fn default_erc_remains_the_original_eight_rules() {
    let f = Fixture::new(
        "defaults\n.subckt S p\nC1 p 0 1f\n.ends\nX1 a S\nV1 a 0 1\n.tran 100p 3n\n.end",
    );
    let rules = "floating_gate,level_shifter,bulk_diode,dyn_highz,dyn_dcpath,dyn_floatdcpath,dyn_nodecap,slew";
    for extra in [vec![], vec!["--json"]] {
        let run = |selection: &[&str]| {
            f.run(
                &[&["check", "--erc", "test.sp"][..], selection, &extra].concat(),
                0,
            )
        };
        let default = run(&[]);
        assert_eq!(default, run(&["--rules", rules]));
        for name in rules.split(',') {
            assert!(default.contains(name));
        }
    }
}

#[test]
fn dyn_nodecap_counts_intrinsic_storage_behind_access_resistors() {
    for extra in ["", "D1 0 vdd dz\n.model dz d"] {
        let body = format!(
            "{extra}
Vcc c 0 3.3
Vb b 0 1.05
Q1 c b e qn
Re e 0 200
.model qn npn is=1e-16 bf=120 cje=20f cjc=15f tf=15p rb=80"
        );
        let report = check(
            "dyn_nodecap",
            &format!("{body}\nCe e 0 3p"),
            &["--node", "e", "--cap-max", "1p"],
            1,
        );
        let cap = report["checks"].array()[1]["value"].number();
        // 3 pF of fixed storage plus about 0.8 pF of base-emitter charge.
        assert!((3.75e-12..3.85e-12).contains(&cap), "{cap}");
        check("dyn_nodecap", &body, &[], 0);

        let mos = format!(
            "{extra}
Vd d 0 3.3
Vg g 0 1.5
M1 d g s 0 n w=2000u l=1u
Rs s 0 1k
Cs s 0 3p
.model n nmos level=1 vto=0.4 kp=100u tox=10n cgso=1n rs=100"
        );
        let report = check("dyn_nodecap", &mos, &["--node", "s", "--cap-max", "5p"], 1);
        let cap = report["checks"].array()[1]["value"].number();
        // 3 pF fixed + 2 pF overlap + 2/3 of the oxide capacitance.
        assert!((9.5e-12..9.7e-12).contains(&cap), "{cap}");
    }
}

#[test]
fn smooth_switch_drives_nodes_and_carries_supply_current() {
    for switch in [
        "Vc c 0 1.2\nS1 vdd x c 0 sw\n.model sw sw vt=0.6 vh=-0.1",
        "Ic 0 c 1.2m\nVs c 0 0\nW1 vdd x Vs sw\n.model sw csw it=0.6m ih=-0.1m",
    ] {
        let deck = format!("{switch} ron=100 roff=1e13");
        let short = format!("{deck}\nR1 x 0 1");
        // Exclude the current switch's independent 1.2 mA control loop.
        let doc = check("dyn_dcpath", &short, &["--i-min", "2m"], 1);
        assert_eq!(doc["summary"]["violations"].number(), 2.);
        check("dyn_highz", &format!("{deck}\nC1 x 0 1p"), &[], 0);
        // At the transition center half the on conductance gives about 5 mA.
        let middle = short.replace("1.2", "0.6");
        check("dyn_dcpath", &middle, &["--i-min", "4m"], 1);
        check("dyn_dcpath", &middle, &["--i-min", "6m"], 0);
        check("dyn_dcpath", &short.replace("1.2", "0.1"), &[], 0);
    }
}

#[test]
fn level_shifter_checks_both_ends_of_pmos_selectors() {
    for channel in ["out enb vh", "vh enb out"] {
        let deck = format!(
            "Vh vh 0 3.3
Vl vl 0 1.2
Ven enb 0 PULSE(0 1.2 1n 1n 1n 20n 40n)
Vb gl 0 0
MA {channel} vh p W=10u L=1u
MB out gl vl vh p W=10u L=1u
RL out 0 10k
.model p pmos level=1 vto=-0.5 kp=50u"
        );
        let doc = check("level_shifter", &deck, &[], 1);
        let hit = &doc["checks"].array()[1];
        assert_eq!(hit["object"].string(), "ma");
        assert!((hit["value"].number() - 2.1).abs() < 1e-12);
    }

    // Reversing the pull-up that drives a downstream gate must also
    // preserve that gate's high level.
    for pullup in ["g 0 vl", "vl 0 g"] {
        let deck = format!(
            "Vh vh 0 3.3
Vl vl 0 1.2
Mdrive {pullup} vl p W=10u L=1u
Mrecv out g vh vh p W=10u L=1u
RL out 0 10k
.model p pmos level=1 vto=-0.5 kp=50u"
        );
        let doc = check("level_shifter", &deck, &[], 1);
        assert_eq!(doc["checks"].array()[1]["object"].string(), "mrecv");
    }
}

#[test]
fn level_shifter_uses_binned_bsim4_threshold() {
    for (model, exit) in [
        ("vth0=-0.4", 1),
        ("vth0=-0.7 lvth0=0.3", 1),
        ("vth0=-0.7 wvth0=3", 1),
        ("vth0=-0.7 pvth0=3", 1),
        ("vtho=-0.7 lvtho=0.15 lint=0.25u", 1),
        ("vth0=-0.7 binunit=2 wvth0=3u", 1),
        ("vth0=-0.7", 0),
        ("vth0=-0.4 lvth0=-0.3", 0),
    ] {
        let deck = format!(
            ".model p pmos level=54 toxe=5n {model}
VH vh 0 1.8
VG g 0 1.2
MP out g vh vh p w=10u l=1u
RL out 0 10k"
        );
        let doc = check("level_shifter", &deck, &[], exit);
        if exit == 1 {
            let hit = &doc["checks"].array()[1];
            assert_eq!(hit["object"].string(), "mp");
            assert!((hit["max"].number() - 0.4).abs() < 1e-12);
        }
    }
    // The same model can supply different thresholds in one circuit.
    let mixed = ".model p pmos level=54 toxe=5n vth0=-0.7 lvth0=0.3
.model n nmos level=54 toxe=5n vth0=0.8
VH vh 0 1.8
VG g 0 1.2
MN out g 0 0 n w=2u l=1u
Mlong d g vh vh p w=10u l=4u
Mshort out g vh vh p w=10u l=1u
Mshift y g vh vh p w=10u l=1u delvt0=-0.3";
    let doc = check("level_shifter", mixed, &[], 1);
    assert_eq!(doc["summary"]["violations"].number(), 1.);
    assert_eq!(doc["checks"].array()[1]["object"].string(), "mshort");
}

#[test]
fn slew_measures_the_swing_from_a_negative_low() {
    let args = [
        "check", "--erc", "test.sp", "--rules", "slew", "--node", "x",
    ];
    for levels in ["-1.2 0", "0 -1.2", "-0.6 0.6", "0 1.2"] {
        let f = Fixture::new(&format!(
            "shifted logic\nVin in 0 pulse({levels} 5n 30n 30n 100n 300n)\n\
             R1 in x 1\nC1 x 0 1f\n.tran 1n 250n\n.end\n"
        ));
        for flags in [&["--vdd", "1.2"][..], &[]] {
            let d = f.deterministic(&[&args[..], flags].concat(), 1);
            assert_eq!(d["summary"]["vdd"].number(), 1.2);
            let hit = &d["checks"].array()[1];
            assert!((hit["t_s"].number() - 8e-9).abs() < 1e-12);
            assert!((hit["value"].number() - 24e-9).abs() < 1e-12);
        }
    }
    let mixed = Fixture::new(
        "mixed rails\nVneg n 0 pwl(0 -1.2 30n 0)\nVpos x 0 pwl(0 0 30n 1.2)\n.tran 1n 40n\n.end\n",
    );
    let d = mixed.deterministic(&args[..5], 1);
    assert_eq!(d["summary"]["violations"].number(), 2.);
}

#[test]
fn slew_follows_reversed_and_stacked_supplies() {
    let args = [
        "check", "--erc", "test.sp", "--rules", "slew", "--node", "o",
    ];
    for supply in [
        "Vdd 0 vdd -3.3",
        "Va va 0 1.2\nVdd vdd va 2.1",
        "Vdd va vdd -2.1\nVa 0 va -1.2",
        "Vdd vdd 0 3.3",
    ] {
        let f = Fixture::new(&format!(
            "inverter\n{supply}\nVin in 0 pulse(0 1.2 20n 0.1n 0.1n 100n 300n)\n\
             M1 o in 0 0 nm w=1000u l=1u\nRl vdd o 5k\nCl o 0 1p\n\
             .model nm nmos level=1 vto=0.5 kp=200u\n.tran 0.5n 250n\n.end\n"
        ));
        let d = f.deterministic(&args, 1);
        assert!((d["summary"]["vdd"].number() - 3.3).abs() < 1e-12);
        // The pull-up charges the output through 5 kohm and 1 pF.
        let rise = d["checks"].array()[1]["value"].number();
        assert!((rise - 5e-9 * 9_f64.ln()).abs() < 0.05e-9);
        f.deterministic(&[&args[..], &["--vdd", "1.2"]].concat(), 0);
    }
}

#[test]
fn slew_grades_an_inferred_edge_before_a_reversal() {
    for (peak, sag) in [("1.5", "1.49"), ("0.3", "0.31")] {
        let f = Fixture::new(&format!(
            "reversal\nVDD vdd 0 1.8\nV1 n 0 pwl(0 0.9 100n {peak} 102n {sag} 130n {sag})\n\
             R1 n 0 1k\n.tran 1n 130n\n.end\n"
        ));
        let args = [
            "check", "--erc", "test.sp", "--rules", "slew", "--node", "n",
        ];
        let d = f.deterministic(&args, 1);
        let hit = &d["checks"].array()[1];
        assert!((hit["value"].number() - 100e-9).abs() < 1e-15);
        // With neither threshold observed, this is only a lower bound.
        f.deterministic(&[&args[..], &["--slew-max", "110n"]].concat(), 5);
    }
}

#[test]
fn slew_tracks_midband_motion_below_the_per_step_voltage_tolerance() {
    // Scale vntol and the step cap together to keep the 1 ms ramp inexpensive.
    // Each step moves at most 0.45 mV, below the 1 mV Newton tolerance.
    for end in ["1.8", "0"] {
        let f = Fixture::new(&format!(
            "slow ramp\nVDD vdd 0 1.8\nV1 n 0 pwl(0 0.9 10u 0.9 1.01m {end})\n\
             R1 n 0 1k\n.options vntol=1m\n.tran 1u 1.01m\n.end\n"
        ));
        let d = f.deterministic(
            &[
                "check", "--erc", "test.sp", "--rules", "slew", "--node", "n", "--t-min", "1u",
            ],
            1,
        );
        let hit = &d["checks"].array()[1];
        // The last sample within 1 mV precedes departure by at most one step.
        let start = hit["t_s"].number();
        let departure = 10e-6 + 1e-3 / 900.;
        assert!((departure - 0.5e-6..=departure).contains(&start));
        assert!((start + hit["value"].number() - 810e-6).abs() < 1e-12);
    }
}

#[test]
fn dyn_highz_dates_hysteretic_switches_at_the_control_crossing() {
    let args = [
        "check",
        "--erc",
        "test.sp",
        "--rules",
        "dyn_highz",
        "--node",
        "x",
        "--t-min",
        "100n",
    ];
    for mesh in ["", " 0 1n"] {
        let run = |model: &str, control: &str, exit| {
            Fixture::new(&format!(
                "switched load\n.model sw sw {model} ron=100 roff=1e13\nVDD vdd 0 1\n\
                 Vc c 0 pwl({control})\nS1 x vdd c 0 sw\nC1 x 0 1p\n.tran 1u 1u{mesh}\n.end\n"
            ))
            .deterministic(&args, exit)
        };
        // Both closing thresholds are 0.6 V, reached at 130 ns.
        for model in ["vt=0.6 vh=0", "vt=0.5 vh=0.1"] {
            run(model, "0 0 260n 1.2", 1);
        }
        // Open at 300 ns, then either reclose after 70 ns or stay open.
        let model = "vt=0.6 vh=0";
        run(model, "0 1.2 150n 1.2 370n 0.32 370.2n 1.2", 0);
        let d = run(model, "0 1.2 150n 1.2 370n 0.32", 1);
        assert!((d["checks"].array()[1]["t_s"].number() - 300e-9).abs() < 1e-12);
    }
}

#[test]
fn slew_counts_crossings_at_pwl_and_switch_jumps() {
    let args = [
        "check", "--erc", "test.sp", "--rules", "slew", "--node", "x",
    ];
    let pwl = |points: &str| format!("VDD vdd 0 1\nV1 x 0 pwl({points})\nR1 x 0 1k");
    let deck = |body: &str| Fixture::new(&format!("jump\n{body}\n.tran 1n 300n\n.end\n"));
    for body in [
        pwl("0 0 100n 0.8 100n 1 200n 1 201n 0 300n 0"),
        ".model sw sw vt=0.5 vh=0 ron=1 roff=1e12\n\
         VDD vdd 0 pwl(0 1 250n 1 251n 0 300n 0)\n\
         Va a 0 pwl(0 0 100n 0.8 300n 0.8)\nR1 a x 1k\n\
         Vc c 0 pwl(0 0 99.9n 0 100.1n 1 300n 1)\nS1 vdd x c 0 sw"
            .into(),
    ] {
        let d = deck(&body).deterministic(&args, 1);
        let hit = &d["checks"].array()[1];
        assert!((hit["t_s"].number() - 12.5e-9).abs() < 1e-12);
        assert!((hit["value"].number() - 87.5e-9).abs() < 1e-12);
    }
    deck(&pwl("0 1 100n 1 101n 0.5 101n 0 300n 0")).deterministic(&args, 0);
    // A single jump through both thresholds takes zero time.
    let minimum = [&args[..], &["--slew-min", "1p"]].concat();
    let run = |time: &str, stop: &str, exit| {
        let wave = pwl(&format!("0 0 {time} 0 {time} 1 300n 1"));
        Fixture::new(&format!("step\n{wave}\n.tran 1n {stop}\n.end\n"))
            .deterministic(&minimum, exit)
    };
    for stop in ["300n", "100n"] {
        let d = run("100n", stop, 1);
        assert_eq!(d["checks"].array()[1]["value"].number(), 0.);
    }
    // A distinct knot just beyond the requested window must stay excluded.
    run("1.0000000000000001e-7", "100n", 0);
}

#[test]
fn slew_keeps_ground_referenced_logic_separate_from_bipolar_sources() {
    let args = [
        "check", "--erc", "test.sp", "--rules", "slew", "--node", "x",
    ];
    for (points, exit) in [
        ("0 1.8 20n 1.8 21n 0", 0),
        ("0 0 20n 0 21n 0.8 121n 1.8", 1),
    ] {
        let signal = format!("V1 x 0 pwl({points})");
        let mut sources = ["VDD vdd 0 1.8", "Vin in 0 sin(0 0.9 1meg)", &signal];
        for _ in 0..2 {
            let deck = format!(
                "mixed reference\n{}\nR1 x 0 1k\n.tran 1n 250n\n.end\n",
                sources.join("\n")
            );
            let f = Fixture::new(&deck);
            for flags in [&[][..], &["--vdd", "1.8"]] {
                let cmd = [&args[..], flags].concat();
                let d = f.deterministic(&cmd, exit);
                assert_eq!(d["summary"]["vdd"].number(), 1.8);
                if exit == 0 {
                    // A tighter minimum proves the clean fall was actually measured.
                    let d = f.deterministic(&[&cmd[..], &["--slew-min", "0.81n"]].concat(), 1);
                    let hit = &d["checks"].array()[1];
                    assert!((hit["t_s"].number() - 20.1e-9).abs() < 1e-15);
                    assert!((hit["value"].number() - 0.8e-9).abs() < 1e-15);
                } else {
                    // 0.18 V at 20.225 ns and 1.62 V at 103 ns.
                    let hit = &d["checks"].array()[1];
                    assert!((hit["t_s"].number() - 20.225e-9).abs() < 1e-15);
                    assert!((hit["value"].number() - 82.775e-9).abs() < 1e-15);
                }
            }
            sources.reverse();
        }
    }
}

#[test]
fn slew_selects_the_local_reference_across_a_passive_load() {
    let args = [
        "check", "--erc", "test.sp", "--rules", "slew", "--node", "x",
    ];
    for (sources, width) in [
        (
            "VDD vdd 0 3.3\nVin in 0 pulse(-0.6 0.6 5n 30n 30n 100n 300n)",
            "1.2",
        ),
        (
            "Vin in 0 pulse(0 1.8 5n 30n 30n 100n 300n)\nVa a 0 sin(0 2 1meg)",
            "1.8",
        ),
    ] {
        let f = Fixture::new(&format!(
            "mixed load\n{sources}\nR1 in x 1\nC1 x 0 1f\n.tran 1n 250n\n.end\n"
        ));
        for flags in [&[][..], &["--vdd", width]] {
            let d = f.deterministic(&[&args[..], flags].concat(), 1);
            let hit = &d["checks"].array()[1];
            assert!((hit["t_s"].number() - 8e-9).abs() < 1e-12);
            assert!((hit["value"].number() - 24e-9).abs() < 1e-12);
        }
    }
    // A single width cannot disambiguate two different low levels.
    for sources in [
        "VDD vdd 0 1.8\nVin in 0 sin(0 0.9 1meg)",
        "VDD vdd 0 0.9\nVin in 0 -0.9",
    ] {
        let f = Fixture::new(&format!(
            "mixed drivers\n{sources}\nR1 in x 1k\nR2 vdd x 1k\n.tran 1n 250n\n.end\n",
        ));
        for flags in [&[][..], &["--vdd", "1.8"]] {
            let d = f.deterministic(&[&args[..], flags].concat(), 5);
            assert!(d["checks"].array()[0]["reason"]
                .string()
                .contains("Ambiguous slew reference on x"));
        }
    }

    // Both domains must retain their own thresholds in one unfiltered run.
    let mixed = "mixed logic\nVDD vdd 0 3.3\nVin in 0 pulse(-0.6 0.6 5n 30n 30n 100n 300n)\n\
                 Vx x 0 pwl(0 3.3 20n 3.3 21n 0)\n.tran 1n 250n\n.end\n";
    let d = Fixture::new(mixed).deterministic(&args[..5], 1);
    assert_eq!(d["summary"]["violations"].number(), 1.);
    let hit = &d["checks"].array()[1];
    assert_eq!(hit["object"].string(), "in");
    assert!((hit["value"].number() - 24e-9).abs() < 1e-12);

    // A violation on one drive could mask an ambiguous reference elsewhere.
    let clean = Fixture::new(&mixed.replace("30n 30n", "1n 1n"));
    let d = clean.deterministic(&args[..5], 0);
    assert_eq!(d["summary"]["violations"].number(), 0.);
    assert!(d["checks"]
        .array()
        .iter()
        .all(|c| c["status"].string() == "PASS"));
}

fn check_noisy_hold(points: &str) {
    let f = Fixture::new(&format!(
        "noisy hold\nVDD vdd 0 1.8\nV1 n 0 pwl({points})\nR1 n 0 1k\n.tran 1n 40n\n.end\n"
    ));
    // The entry threshold is unobserved, so the short edge is inconclusive.
    let d = f.deterministic(
        &[
            "check", "--erc", "test.sp", "--rules", "slew", "--node", "n",
        ],
        5,
    );
    assert_eq!(d["summary"]["violations"].number(), 0., "{points}");
}

#[test]
fn slew_excludes_noisy_holds_before_motion_and_at_turns() {
    for points in [
        "0 0.9 1n 0.9000001 2n 0.9 20n 0.9 21n 1.8",
        "0 0.9 1n 0.8999999 2n 0.9 20n 0.9 21n 0",
        "0 0.9 1n 1.5 2n 1.4999999 20n 1.4999999 21n 0",
        "0 0.9 1n 0.3 2n 0.3000001 20n 0.3000001 21n 1.8",
        "0 0.9 1n 1.5 18n 1.5 19n 1.5000001 20n 1.5 21n 0",
    ] {
        check_noisy_hold(points);
    }
}

// Each sample is within 1 uV of the bias, but the pair spans 1.2 uV.
#[test]
fn slew_two_sided_noise_before_fall() {
    check_noisy_hold("0 0.9 1n 0.9000006 2n 0.8999994 3n 0.9 20n 0.9 21n 0");
}

#[test]
fn slew_two_sided_noise_held_at_lower_bias_before_fall() {
    check_noisy_hold("0 0.9 1n 0.9000006 2n 0.8999994 20n 0.8999994 21n 0");
}

#[test]
fn slew_two_sided_noise_before_rise() {
    check_noisy_hold("0 0.9 1n 0.8999994 2n 0.9000006 3n 0.9 20n 0.9 21n 1.8");
}

#[test]
fn slew_two_sided_noise_at_peak() {
    check_noisy_hold("0 0.9 1n 1.5000006 2n 1.4999994 3n 1.5 20n 1.5 21n 0");
}

#[test]
fn slew_two_sided_noise_at_trough() {
    check_noisy_hold("0 0.9 1n 0.2999994 2n 0.3000006 3n 0.3 20n 0.3 21n 1.8");
}

#[test]
fn slew_ignores_sub_tolerance_retreats_from_an_inferred_extremum() {
    let args = [
        "check", "--erc", "test.sp", "--rules", "slew", "--node", "n",
    ];
    for points in [
        "0 0.9 4n 1.2 30n 1.1999999 34n 1.8",
        "0 0.9 4n 0.6 30n 0.6000001 34n 0",
    ] {
        let f = Fixture::new(&format!(
            "small sag\nVDD vdd 0 1.8\nV1 n 0 pwl({points})\nR1 n 0 1k\n.tran 1n 40n\n.end\n"
        ));
        let d = f.deterministic(&args, 1);
        let hit = &d["checks"].array()[1];
        assert!(hit["t_s"].number() < 1e-15);
        assert!((hit["value"].number() - 32.8e-9).abs() < 1e-15);
    }
    // The retreat reaches 1 uV at 14 ns. The last sample within that
    // tolerance starts the falling edge, which crosses 0.18 V at 32.8 ns.
    let f = Fixture::new(
        "slow reversal\nVDD vdd 0 1.8\nV1 n 0 pwl(0 1.2 4n 1.5 24n 1.499998 34n 0)\n\
         R1 n 0 1k\n.tran 1n 40n\n.end\n",
    );
    for t_min in ["1n", "0.1n"] {
        let d = f.deterministic(&[&args[..], &["--t-min", t_min]].concat(), 1);
        let hit = &d["checks"].array()[1];
        let step = d["summary"]["max_step"].number();
        let start = hit["t_s"].number();
        let duration = hit["value"].number();
        assert!((14e-9 - step..=14e-9).contains(&start));
        assert!((duration - 18.8e-9).abs() <= step);
        assert!((start + duration - 32.8e-9).abs() < 1e-14);
    }
}

#[test]
fn slew_tracks_a_slow_midband_rc_ramp_through_a_small_sag() {
    // At 0.9 V/ms and a step cap of at most 1 us, every step moves
    // less than vntol. The 100 uV sag must not split the ramp in two.
    for ramp in [
        "410u 1.26 450u 1.2599 1.05m 1.7999",
        "410u 0.54 450u 0.5401 1.05m 0.0001",
    ] {
        let f = Fixture::new(&format!(
            "RC ramp\nVDD vdd 0 1.8\nV1 n 0 pwl(0 0.9 10u 0.9 {ramp})\n\
             R1 n x 1k\nC1 x 0 1n\n.options vntol=1m\n.tran 1u 1.05m\n.end\n",
        ));
        for t_min in ["0.5u", "1u", "2u"] {
            let d = f.deterministic(
                &[
                    "check",
                    "--erc",
                    "test.sp",
                    "--rules",
                    "slew",
                    "--node",
                    "x",
                    "--t-min",
                    t_min,
                    "--slew-max",
                    "600u",
                ],
                1,
            );
            let hit = &d["checks"].array()[1];
            // After 400 time constants the RC output lags the ramp by 1 us.
            let crossing = 450e-6 + 0.3601 / 900. + 1e-6;
            // The output moves 1 mV about 2 us into the ramp. Allow one
            // step (at most 1 us) for the last sample inside the deadband.
            let start = hit["t_s"].number();
            assert!((11e-6..=12e-6).contains(&start));
            assert!((start + hit["value"].number() - crossing).abs() < 1e-9);
        }
    }
}

#[test]
fn slew_grades_a_tstop_jump_with_a_capacitive_mos_load() {
    let args = [
        "check",
        "--erc",
        "test.sp",
        "--rules",
        "slew",
        "--node",
        "x",
        "--slew-min",
        "1p",
    ];
    // Vmark forces a stop at exactly 1e-7 s. The rounded 100n PWL
    // jump then needs a final step of one ulp to reach the same bound.
    for (time, exit) in [("100n", 1), ("1.0000000000000001e-7", 0)] {
        let f = Fixture::new(&format!(
            "loaded gate\nVDD vdd 0 1\nV1 x 0 pwl(0 0 {time} 0 {time} 1 300n 1)\n\
             .model n nmos level=1 vto=0.4 kp=200u\nM1 out x 0 0 n w=10u l=1u\n\
             R1 vdd out 1k\nC1 out 0 1p\nVmark mark 0 pwl(0 0 1e-7 0 2e-7 0.1)\n\
             .tran 1n 100n\n.end\n"
        ));
        let d = f.deterministic(&args, exit);
        if exit == 1 {
            let hit = &d["checks"].array()[1];
            assert_eq!(hit["t_s"].number(), 1e-7_f64.next_up());
            assert_eq!(hit["value"].number(), 0.);
        }
        // No time has elapsed for the output capacitance to discharge.
        f.deterministic(&[&args[..6], &["out"]].concat(), 0);
    }
}
