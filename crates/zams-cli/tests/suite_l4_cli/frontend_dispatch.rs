//! Exercise deck loading and dispatch through the public executable.
use std::{fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str], code: i32) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn direct(name: &str, deck: &str, options: &[&str], code: i32) -> String {
    let dir = super::scratch("frontend");
    fs::write(dir.join(name), deck).unwrap();
    let mut args = vec![name];
    args.extend_from_slice(options);
    let output = run(&dir, &args, code);
    fs::remove_dir_all(dir).unwrap();
    output
}

#[test]
fn spectre_measurements_are_directives_in_every_analysis() {
    for (source, analysis, probe, expected) in [
        (
            "dc=1",
            "dc dev=v1 start=0 stop=2 step=1",
            "dc vmax max v(in)",
            2.,
        ),
        (
            "mag=1",
            "ac start=1k stop=10k dec=1",
            "ac vmax max vm(in)",
            1.,
        ),
        (
            "type=sine ampl=1 freq=1M",
            "tran stop=1u step=0.25u",
            "tran vmax max v(in)",
            1.,
        ),
    ] {
        for keyword in [".meas", ".measure"] {
            let deck = format!("simulator lang=spectre\nv1 (in 0) vsource {source}\nr1 (in 0) resistor r=1k\na1 {analysis}\n{keyword} {probe}\n");
            let report = super::json::parse(&direct("a.scs", &deck, &["--json"], 0));
            let runs = report["runs"].array();
            assert_eq!(runs.len(), 1);
            assert!((runs[0]["measurements"]["vmax"].number() - expected).abs() < 1e-8);
            direct("a.scs", &deck.replace("(in)", "(nosuchnode)"), &[], 3);
        }
    }
}

#[test]
fn altermod_replaces_aliases_in_both_directions() {
    let mos = "mobility
V1 a 0 5
R1 a c 10k
VG b 0 2
M1 c b 0 0 nm w=2u l=1u
.model nm nmos(level=1 vto=1 CARD=600 tox=20n)
.control
op
print v(c)
altermod nm EDIT=1200
op
print v(c)
.endc
.end";
    let diode = "diode
V1 a 0 DC -2 AC 1
R1 a c 1k
D1 c 0 dm pj=1
.model dm d(is=1e-14 cjo=100p PARAMS)
.control
altermod dm EDIT=VALUE
ac lin 1 1meg 1meg
print vm(c)
.endc
.end";
    for (deck, a, b, expected) in [
        (mos.to_owned(), "uo", "u0", 2.92811369),
        (
            diode
                .replace("PARAMS", "CARD=0.3 cjsw=1p")
                .replace("VALUE", "0.5"),
            "mj",
            "m",
            0.93873494,
        ),
        (
            diode
                .replace("PARAMS", "mj=0.3 CARD=1p")
                .replace("VALUE", "50p"),
            "cjsw",
            "cjp",
            0.83056782,
        ),
    ] {
        for (card, edit) in [(a, b), (b, a)] {
            let deck = deck.replace("CARD", card);
            let simulate = |key| direct("a.sp", &deck.replace("EDIT", key), &[], 0);
            let output = simulate(edit);
            assert_eq!(output, simulate(card));
            let value: f64 = output
                .lines()
                .filter_map(|line| line.split_once(" = "))
                .next_back()
                .unwrap()
                .1
                .parse()
                .unwrap();
            assert!((value - expected).abs() < 1e-8, "{output}");
        }
    }
}

#[test]
fn foreach_expands_list_fields_and_preserves_quoted_scalars() {
    for (value, count) in [
        ("( 1k 2k 3k )", 3),
        ("(1k,2k,3k)", 3),
        ("( 1k 2k )", 2),
        ("\"1k 2k 3k\"", 1),
    ] {
        let deck = format!("values\nV1 a 0 1\nR1 a 0 1k\n.control\nset vals = {value}\nforeach z $vals\necho point $z\nend\nop\n.endc\n.end");
        let text = direct("a.sp", &deck, &[], 0);
        assert_eq!(text.matches("point ").count(), count, "{text}");
    }
    let deck = "values\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n.control\nset vals = ( 1k 2k 3k )\nforeach z $vals\nalter r2 = $z\nop\nprint v(b)\nend\n.endc\n.end";
    let out = direct("a.sp", deck, &[], 0);
    let literal = deck.replace("$vals", "1k 2k 3k");
    assert_eq!(out, direct("a.sp", &literal, &[], 0));
    assert_eq!(out.matches("v(b)").count(), 3);
}

#[test]
fn shared_spice_syntax_cannot_short_ground() {
    let dir = super::scratch("dialect");
    for extra in [
        ".param icur=1m",
        ".param vvol=2m",
        ".param q='1'",
        ".param tt={temper}",
        ".option probe",
        "Ex y 0 poly(1) vin 0 0 1\nRy y 0 1k",
    ] {
        let deck = format!("* bounce\n{extra}\n.param k={{pow(4,0.5)}}\nV1 vin 0 5\nI1 vin ground 100m\nRgnd ground 0 1\n.tran 1n 2n\n.meas tran vmax max v(ground)\n.assert v(ground) max=50m\n.end");
        fs::write(dir.join("a.sp"), deck).unwrap();
        assert!(run(&dir, &["compat", "a.sp"], 0).contains("Dialect spice"));
        let out = run(&dir, &["a.sp"], 1);
        assert!(out.contains("v(ground)"), "{extra} {out}");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn dialect_follows_logical_cards_across_nested_includes() {
    let dir = super::scratch("dialect");
    fs::write(dir.join("inner.inc"), ".include opts.inc\n").unwrap();
    for marker in [
        ".option post",
        ".param wn='1u*2'",
        "E1 y 0 VOL = 'V(in)'",
        "G1 y 0 CUR = 'V(in)'\nRy y 0 1k",
    ] {
        fs::write(dir.join("opts.inc"), marker).unwrap();
        for body in [marker, ".include inner.inc"] {
            let deck = format!("* divider\n.global vdd! gnd!\nV1 in 0 1\nR1 in out 1k\nR2 out gnd! 1k\n{body}\n.tran 1n 2n\n.meas tran vo max v(out)\n.end");
            fs::write(dir.join("a.sp"), deck).unwrap();
            assert!(
                run(&dir, &["compat", "a.sp"], 0).contains("Dialect hspice"),
                "{body}"
            );
            let report = super::json::parse(&run(&dir, &["a.sp", "--json"], 0));
            assert_eq!(
                report["runs"].array()[0]["measurements"]["vo"].number(),
                0.5
            );
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn hspice_draws_only_in_statistical_runs() {
    let source = "* divider
.option post
.param r=agauss(1k,300,3) q='gauss(1k,0.3,3)'
V1 a 0 1
R1 a b r
R2 b 0 1k
R3 a c q
R4 c 0 1k
.subckt leg p n
.param d=agauss(0,0.1,1)
R1 p n '1k*(1+d)'
.ends
X1 a x leg
X2 x 0 leg
.op
.dc V1 1 1 1
.tran 1n 10n
.print op v(b) v(c) v(x)
.print dc v(b) v(c) v(x)
.print tran v(b) v(c) v(x)
.meas tran vb find v(b) at=5n
.meas tran vc find v(c) at=5n
.meas tran vx find v(x) at=5n
.end";
    let report = super::json::parse(&direct("a.sp", source, &["--json"], 0));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 3);
    for (run, skip) in runs.iter().zip([0, 1, 1]) {
        for row in run["table"]["rows"].array() {
            let voltages = &row.array()[skip..];
            assert_eq!(voltages.len(), 3);
            assert!(voltages.iter().all(|v| v.number() == 0.5));
        }
    }
    for name in ["vb", "vc", "vx"] {
        assert_eq!(runs[2]["measurements"][name].number(), 0.5);
    }
    let monte = source.replace(".tran 1n 10n", ".tran 1n 10n sweep monte=3");
    let mc = super::json::parse(&direct("a.sp", &monte, &["--json"], 0));
    let spice = super::json::parse(&direct(
        "a.sp",
        &source.replace(".option post", ""),
        &["--json"],
        0,
    ));
    let trials = &mc["runs"].array()[2..];
    assert_eq!(trials.len(), 3);
    for name in ["vb", "vc", "vx"] {
        let first = trials[0]["measurements"][name].number();
        assert_ne!(first, 0.5);
        assert_ne!(first, trials[1]["measurements"][name].number());
        assert_eq!(
            first,
            spice["runs"].array()[2]["measurements"][name].number()
        );
    }
}

#[test]
fn conditional_options_select_ground_aliases_only_in_active_arms() {
    for (guard, expected) in [
        (".if (1)\n.option post\n.endif", 0.5),
        (".if (0)\n.option post\n.endif", 1.0),
        (
            ".if (0)\n.option plotwinsize=0\n.elseif (2>1)\n.option post\n.endif",
            0.5,
        ),
        (
            ".if (1)\n.if (0)\n.option post\n.endif\n.else\n.option post\n.endif",
            1.0,
        ),
    ] {
        let deck = format!("* divider\n{guard}\nV1 in 0 1\nR1 in out 1k\nR2 out gnd! 1k\n.tran 1n 2n\n.meas tran vo max v(out)\n.end");
        let report = super::json::parse(&direct("a.sp", &deck, &["--json"], 0));
        assert_eq!(
            report["runs"].array()[0]["measurements"]["vo"].number(),
            expected,
            "{guard}"
        );
    }
}

#[test]
fn unbraced_voltage_over_current_sets_resistance() {
    for (value, load) in [("1V/1mA", "1k"), ("100mV/10uA", "10k")] {
        let deck = format!("* divider\nV1 a 0 1\nR1 a b {value}\nR2 b 0 {load}\n.tran 1n 2n\n.meas tran vo max v(b)\n.end");
        let report = super::json::parse(&direct("a.sp", &deck, &["--json"], 0));
        assert!((report["runs"].array()[0]["measurements"]["vo"].number() - 0.5).abs() < 1e-12);
    }
    for card in ["R1 a b 1k 50V", "C1 a b 10u 16V"] {
        direct(
            "a.sp",
            &format!("* rating\nV1 a 0 1\n{card}\nR2 b 0 1k\n.op\n.end"),
            &[],
            3,
        );
    }
}

#[test]
fn passive_ratings_require_explicit_arithmetic() {
    let dir = super::scratch("rating");
    for (kind, value) in [
        ("C", "100nF/50V"),
        ("R", "1k/2W"),
        ("L", "1mH/2A"),
        ("R", "1K / 250mW"),
        ("C", "4.7uF/6.3v"),
        ("C", "100µF/25V"),
    ] {
        for prefix in ["", &format!("{kind}=")] {
            let deck = format!("* value\nV1 in 0 ac 1\n{kind}1 in out {prefix}{value}\nR2 out 0 1k\n.ac lin 1 1k 1k\n.end");
            fs::write(dir.join("a.sp"), deck).unwrap();
            run(&dir, &["a.sp"], 3);
            let report = run(&dir, &["compat", "a.sp"], 3);
            assert!(report.contains("rating"), "{report}");
        }
    }
    for value in ["100nF", "{100n/50}", "'100n/50'", "100n/50", "{100nF/50V}"] {
        let deck = format!("* cap\nV1 in 0 ac 1\nC1 in out {value}\nR2 out 0 10k\n.ac lin 1 1k 1k\n.meas ac vb find vm(out) at=1k\n.end");
        let report = super::json::parse(&direct("a.sp", &deck, &["--json"], 0));
        let gain = report["runs"].array()[0]["measurements"]["vb"].number();
        let expected = if value == "100nF" { 0.987570 } else { 0.124683 };
        assert!((gain - expected).abs() < 1e-6);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn positional_solver_options_preserve_the_analysis_schedule() {
    let source = "mixed\nV1 in 0 dc 1 ac 1 pulse(0 1 0 1n 1n 50n 100n)\nR1 in a 1k\nC1 a 0 10p";
    let ac = ".ac dec 10 1meg 1g\n.meas ac bw when vdb(a)=-3 fall=1";
    let mixed = format!("{source}\n.op\n.dc V1 0 1 1\n{ac}\n.noise v(a) V1 dec 1 1k 10k\n.tran 1n 100n\n.meas tran t50 when v(a)=0.5 rise=1\n.end");
    let controls = format!("{source}\n.control\nforeach rv 1k 2k\nalter r1 = $rv\ntran 0.1n 50n\nmeas tran t50 when v(a)=0.5 rise=1\nend\n.endc\n.end");
    for (deck, count) in [
        (&mixed, 5),
        (&format!("{source}\n{ac}\n.end"), 1),
        (&controls, 2),
    ] {
        let baseline = super::json::parse(&direct("a.sp", deck, &["--json"], 0));
        let reference = baseline["runs"].array();
        assert_eq!(reference.len(), count);
        for (flag, value) in [
            ("--preset", "cx"),
            ("--reltol", "1e-5"),
            ("--method", "gear"),
        ] {
            let actual = super::json::parse(&direct("a.sp", deck, &[flag, value, "--json"], 0));
            let runs = actual["runs"].array();
            assert_eq!(runs.len(), count);
            for (run, previous) in runs.iter().zip(reference) {
                assert_eq!(run["analysis"].string(), previous["analysis"].string());
                if run["analysis"].string() == "ac" {
                    assert_eq!(
                        run["measurements"]["bw"].number(),
                        previous["measurements"]["bw"].number()
                    );
                } else if run["analysis"].string() == "tran" {
                    let delay = run["measurements"]["t50"].number();
                    assert!(delay > 7e-9 && delay < 15e-9);
                    if flag == "--preset" {
                        assert_eq!(delay, previous["measurements"]["t50"].number());
                    }
                    if flag == "--reltol" {
                        assert_ne!(delay, previous["measurements"]["t50"].number());
                    }
                }
            }
        }
    }
}

#[test]
fn positional_preset_is_bit_identical_across_thread_counts() {
    let dir = super::scratch("threads");
    fs::write(dir.join("a.sp"),"deck\nV1 in 0 1 ac 1\nR1 in x 1k\nC1 x 0 1p\n.ac dec 2 1k 1meg\n.tran 1n 10n\n.meas tran vx max v(x)\n.end").unwrap();
    let simulate = |threads| {
        let out = run(
            &dir,
            &["a.sp", "--preset", "cx", "--threads", threads, "--json"],
            0,
        );
        let doc = super::json::parse(&out);
        assert_eq!(
            doc["resolved_policy"]["permanent_shunt_siemens"].number(),
            0.
        );
        super::result::serial_provenance(&out)
    };
    assert_eq!(simulate("1"), simulate("4"));
    fs::remove_dir_all(dir).unwrap();
}
