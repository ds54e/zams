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
