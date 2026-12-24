#[path = "../support/wave_b.rs"]
mod support;
use support::{json::Json, rows, Case};
const DECK: &str = "single owner
.model n nmos level=1 kp=100u vto=0.4
.subckt inv a y
m1 y a 0 0 n w=2u l=1u
.ends
v1 a 0 1
v2 v 0 1
r1 v y 10k
x1 a y inv
.end";
const DSPF: &str = "*|DSPF 1.0
.subckt inv a y
*|NET y 1f
*|I (M1:D M1 D B 0 0 0)
Rw y M1:D 100 $l=2u
Cw M1:D 0 1f
* Instance Section
M1 M1:D a 0 0 n w=2u l=1u
.ends";
const DC: &[&str] = &["dc", "d.sp", "--probe", "v(y)", "--dspf", "x.dspf"];
fn fails(c: &Case, args: &[&str], n: usize) {
    let out = c.run(args, 3);
    let d = &out["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), format!("STITCH-{n:03}"));
    assert!(
        d["line"].number() >= 1.
            && !d["file"].string().is_empty()
            && !d["hint"].string().is_empty()
    );
}
#[test]
fn rejects_bad_owners_ports_devices_geometry_taps_and_dialect() {
    let c = Case::new(DECK);
    for (n, from, to) in [
        (1, "inv", "other"),
        (2, "inv a y", "inv y a"),
        (4, "M1 M1:D", "M2 M1:D"),
        (5, "2u", "3u"),
        (5, "0 n w", "0 bad w"),
        (6, "*|I (", "* ("),
        (6, "M1 D B", "M1 S B"),
        (7, "*|DSPF", "*|DELIMITER !\n*|DSPF"),
        (7, "*|DSPF", "*|UNKNOWN"),
    ] {
        c.write("x.dspf", &DSPF.replace(from, to));
        fails(&c, DC, n);
    }
    c.write("x.dspf", &DSPF.replace("M1 D B", "M1 S B"));
    fails(
        &c,
        &[
            "pss", "d.sp", "--period", "1u", "--probe", "v(y)", "--dspf", "x.dspf",
        ],
        6,
    );
    c.write("x.dspf", DSPF);
    c.write("d.sp", &DECK.replace(".model", ".option scale=1u\n.model"));
    fails(&c, DC, 5);
    c.write(
        "d.sp",
        &DECK.replace("x1 a", ".dspf_include \"x.dspf\"\nx1 a"),
    );
    fails(&c, DC, 3);
}
#[test]
fn one_owner_fingers_and_occurrence_only() {
    let c = Case::new(DECK);
    c.write("x.dspf", DSPF);
    let value = rows(&c.run(DC, 0))[0].at(0);
    assert!((value - 0.64).abs() < 1e-6);
    let split = DSPF
        .replace("2u", "1u")
        .replace(".ends", "M1@2 y a 0 0 n w=1u l=1u\n.ends");
    c.write("x.dspf", &split);
    assert!((rows(&c.run(DC, 0))[0].at(0) - value).abs() < 1e-6);
    c.write("x.dspf", &split.replace("w=1u", "w=2u"));
    fails(&c, DC, 5);
    let hierarchy = DECK.replace(
        "x1 a y inv",
        ".subckt pair a y\nxchild a y inv\n.ends\nx1 a y pair\nx2 a z pair\nr2 v z 10k",
    );
    let args = ["dc", "d.sp", "--probe", "v(y),v(z)"];
    c.write("d.sp", &hierarchy);
    let plain = c.run(&args, 0);
    c.write(
        "d.sp",
        &hierarchy.replace("x1 a", ".dspf_include \"x.dspf\" inst=x1.xchild\nx1 a"),
    );
    c.write("x.dspf", DSPF);
    let stitched = c.run(&args, 0);
    assert_ne!(rows(&plain)[0].at(0), rows(&stitched)[0].at(0));
    assert_eq!(rows(&plain)[0].at(1), rows(&stitched)[0].at(1));
}
#[test]
fn legacy_warnings_and_wire_guards() {
    let c = Case::new("legacy\nv1 y 0 1\nr1 y 0 1k\n.end");
    c.write("x.dspf", &DSPF.replace("*|I (", "* ("));
    let out = c.run(
        &["dc", "d.sp", "--parasitics", "x.dspf", "--probe", "v(y)"],
        0,
    );
    assert_eq!(out["diagnostics"].array().len(), 2);
    c.write("x.dspf", "*|NET y 0\nR1 y y:1 0.5u\nC1 y:1 0 1p");
    for args in [
        &["emir", "d.sp", "--dspf", "x.dspf"][..],
        &["sens", "d.sp", "--spef", "--parasitics", "x.dspf"],
        &[
            "why",
            "d.sp",
            "--spec",
            "v(y) > 0",
            "--parasitics",
            "x.dspf",
        ],
        &[
            "why",
            "pex",
            "d.sp",
            "--spec",
            "v(y) > 0",
            "--parasitics",
            "x.dspf",
        ],
    ] {
        fails(&c, &[args, &["--collapse-shorts"]].concat(), 8);
    }
}
#[test]
fn cumulative_cap_survives_driven_ground() {
    let c = Case::new("shorts\nv1 y 0 1\nv2 ref 0 0.25\nr1 y 0 1k\n.end");
    let mut s = String::from("*|GROUND_NET ref\n*|NET y 0\nR0 y y:0 0.9u\n");
    for i in 1..1000 {
        s.push_str(&format!("R{i} y:{} y:{i} 0.9u\n", i - 1));
    }
    s.push_str("Rload y:999 ref 1k\n");
    c.write("x.dspf", &s);
    let out = c.run(
        &[
            "dc",
            "d.sp",
            "--parasitics",
            "x.dspf",
            "--collapse-shorts",
            "--probe",
            "v(y)",
        ],
        0,
    );
    assert_eq!(out["summary"]["collapsed_count"].number(), 1.);
    assert!(out["summary"]["max_component_ohm"].number() <= 1e-6);
}

#[test]
fn wrapper_lde_is_passed_through_and_required() {
    let params = "sa=1u sb=1u sd=1u nf=1 m=1";
    let wrapper =
        format!(".subckt wrap d g s b w=1u l=1u {params}\nr1 d s {{1k*(sa+sb+sd)/1u*nf*m}}\n.ends");
    let deck = DECK
        .replace(".subckt inv", &format!("{wrapper}\n.subckt inv"))
        .replace(
            "m1 y a 0 0 n w=2u l=1u",
            &format!("x1 y a 0 0 wrap w=2u l=1u {params}"),
        );
    let c = Case::new(&deck);
    let dspf = DSPF
        .replace("M1", "X1")
        .replace("0 n w=2u l=1u", &format!("0 wrap w=2u l=1u {params}"));
    c.write("x.dspf", &dspf);
    let nominal = rows(&c.run(DC, 0))[0].at(0);
    for key in params.split_whitespace() {
        c.write("x.dspf", &dspf.replace(key, ""));
        fails(&c, DC, 5);
        let mut changed = dspf.replace(key, &key.replace('1', "2"));
        if !key.starts_with('s') {
            changed = changed.replace("w=2u", "w=1u");
        }
        c.write("x.dspf", &changed);
        assert!(rows(&c.run(DC, 0))[0].at(0) > nominal);
    }
}

#[test]
fn extraction_dummies_need_an_explicit_allow_list() {
    let c = Case::new(DECK);
    let extra = DSPF.replace(".ends", "Mdum y 0 0 0 n w=1u l=1u\n.ends");
    c.write("x.dspf", &extra);
    fails(&c, DC, 4);
    let card = ".dspf_include \"x.dspf\" cell=inv allow_extra=mdum";
    c.write("d.sp", &DECK.replace("x1 a", &format!("{card}\nx1 a")));
    c.run(&DC[..4], 0);
    c.write("x.dspf", &extra.replace("M1 M1:D a 0 0 n w=2u l=1u", ""));
    fails(&c, &DC[..4], 4);
    c.write("d.sp", DECK);
    c.write("x.dspf", DSPF);
    fails(&c, &[DC, &["--parasitics", "x.dspf"]].concat(), 3);
}

#[test]
fn emir_reports_the_original_half_microohm_tap() {
    let c = Case::new("Supply\nVp pad 0 1\nIload out 0 1m\n.tran 1n 5n\n.end");
    c.write("x.dspf", "*|NET pad 0\nR1 pad out 0.5u W=2u L=3u layer=M1");
    c.write(
        "l.toml",
        "[M1]\navg=\"1 mA/um\"\nrms=\"1 mA/um\"\npeak=\"1 mA/um\"",
    );
    let args = [
        "emir", "d.sp", "--dspf", "x.dspf", "--limits", "l.toml", "--pad", "pad",
    ];
    let result = c.run(&args, 0);
    let segments = result["summary"]["segments"].array();
    assert_eq!(segments.len(), 1);
    assert_eq!(segments[0]["r_ohm"].number(), 0.5e-6);
    assert_eq!(segments[0]["i_avg_a"].number(), 0.001);
    fails(&c, &[&args[..], &["--collapse-shorts"]].concat(), 8);
}

#[test]
fn primitive_ownership_values_and_numbered_taps() {
    let c = Case::new(DECK);
    for (device, changed) in [
        ("r1 y 0 5k", "r1 y 0 50"),
        ("c1 y 0 1p", "c1 y 0 10p"),
        ("l1 y 0 1n", "l1 y 0 10n"),
        ("i1 y 0 dc 1u ac 1", "i1 y 0 dc 2u ac 1"),
        ("v1 y 0 1", "v1 y 0 2"),
        ("j1 y a 0 mod", "j1 y a 0 other"),
        ("r1 y 0 1k m=2", "r1 y 0 1k m=3"),
    ] {
        c.write("d.sp", &DECK.replace(".ends", &format!("{device}\n.ends")));
        c.write("x.dspf", DSPF);
        fails(&c, DC, 4);
        c.write(
            "x.dspf",
            &DSPF.replace(".ends", &format!("{changed}\n.ends")),
        );
        fails(&c, DC, 5);
        c.write("d.sp", DECK);
        fails(&c, DC, 4);
    }
    c.write(
        "d.sp",
        &DECK.replace(".ends", "r1 y 0 5k\ni1 y 0 dc 1u ac 1\n.ends"),
    );
    let tapped = DSPF
        .replace("Rw y", "*|I (r1:1 r1 1 B)\nRt y r1:1 10\nRw y")
        .replace(".ends", "r1 r1:1 0 5000\ni1 y 0 dc 1u ac 1\n.ends");
    c.write("x.dspf", &tapped);
    c.run(DC, 0);
    let omitted = tapped.replace("*|I (r1:1 r1 1 B)", "");
    for bad in [
        omitted.clone(),
        omitted.replace("r1 r1:1", "r1 y"),
        omitted.replace("r1 r1:1", "r1 y").replace("r1:1", "r1:pos"),
    ] {
        c.write("x.dspf", &bad);
        fails(&c, DC, 6);
    }
}

fn assert_ground_matches_import(deck: &str, mode: &str, cell: &str, flat: &str) -> Json {
    let c = Case::new(deck);
    let args = [mode, "d.sp", "--probe", "v(y)"];
    c.write("flat.dspf", flat);
    let reference = c.run(&[&args[..], &["--parasitics", "flat.dspf"]].concat(), 0);
    c.write("x.dspf", cell);
    let flag = c.run(&[&args[..], &["--dspf", "x.dspf"]].concat(), 0);
    let (title, body) = deck.split_once('\n').unwrap();
    c.write(
        "d.sp",
        &format!("{title}\n.dspf_include \"x.dspf\"\n{body}"),
    );
    let card = c.run(&args, 0);
    for (entry, result) in [("--dspf", flag), (".dspf_include", card)] {
        assert_eq!(rows(&result).len(), rows(&reference).len());
        for (actual, expected) in rows(&result).iter().zip(rows(&reference)) {
            assert_eq!(actual.array().len(), expected.array().len());
            for (a, b) in actual.array().iter().zip(expected.array()) {
                assert_eq!(
                    a.number().to_bits(),
                    b.number().to_bits(),
                    "{entry} {mode}: {a:?} vs {b:?}"
                );
            }
        }
    }
    reference
}

#[test]
fn named_ground_matches_import_for_dc_and_ac() {
    let deck = "divider
.subckt inv a y
r1 a y 1k
.ends
v1 a 0 1 ac 1
x1 a y inv
.ac lin 2 1k 1meg
.end";
    let dspf = "*|GROUND_NET vss
.subckt inv a y
*|NET y 0
Rw y vss 1k
Cw y vss 1p
* Instance Section
r1 a y 1k
.ends";
    for (mode, layout) in [
        ("dc", dspf.to_string()),
        ("ac", dspf.replace("Rw y vss 1k", "")),
        ("ac", dspf.replace("Rw y vss 1k", "C0 y 0 1p")),
    ] {
        let import = assert_ground_matches_import(deck, mode, &layout, &layout);
        if mode == "dc" {
            assert_eq!(rows(&import)[0].at(0), 0.5);
        } else {
            assert_eq!(rows(&import).len(), 2);
            assert!(rows(&import).iter().all(|row| row.at(1).is_finite()));
        }
    }
}

#[test]
fn check_and_compat_validate_included_stitch() {
    let c = Case::new(&DECK.replace("x1 a", ".dspf_include \"x.dspf\"\nx1 a"));
    c.write("x.dspf", &DSPF.replace("*|I (", "* ("));
    fails(&c, &["check", "--netlist", "d.sp"], 6);
    fails(&c, &["check", "--netlist", "d.sp", "--probe", "v(y)"], 6);
    fails(&c, &["compat", "d.sp"], 6);
    c.write("x.dspf", DSPF);
    c.run(&["compat", "d.sp"], 0);
}

#[test]
fn formal_and_driven_global_returns_follow_the_host_supply() {
    for (global, port) in [("", " vss"), (".global vss", "")] {
        let deck = format!(
            "driven return
{global}
.subckt inv a y{port}
r1 a y 1k
r2 y vss 1k
.ends
v1 a 0 1 ac 0
vret vss 0 0.2 ac 1
x1 a y{port} inv
.ac lin 2 1k 1meg
.end"
        );
        let dspf = format!(
            "*|GROUND_NET VsS
.subckt inv a y{port}
*|NET y 0
Rw y vss 1k
* Instance Section
r1 a y 1k
r2 y vss 1k
.ends"
        );
        for (mode, index, expected) in [("dc", 0, 1.4 / 3.), ("ac", 1, 2. / 3.)] {
            let import = assert_ground_matches_import(&deck, mode, &dspf, &dspf);
            assert!((rows(&import)[0].at(index) - expected).abs() < 1e-14);
        }
    }
}

#[test]
fn tapped_mos_source_uses_the_actual_return_node() {
    let deck = DECK
        .replace("inv a y", "inv a y vss")
        .replace("m1 y a 0 0", "m1 y a vss vss")
        .replace("x1 a y inv", "vret ref 0 0.2\nx1 a y ref inv");
    let c = Case::new(&deck.replace("m1 y a vss", "rw vss s 100\nm1 y a s"));
    let reference = rows(&c.run(&DC[..4], 0))[0].at(0);
    let dspf = "*|GROUND_NET vss
.subckt inv a y vss
*|NET vss 0
*|I (M1:S M1 S B)
Rw vss M1:S 100
* Instance Section
M1 y a M1:S vss n w=2u l=1u
.ends";
    // Flat import addresses the actual return and the hierarchical MOS pin.
    let flat = dspf
        .replace("vss", "ref")
        .replace("M1:S M1 S", "M1:S X1/M1 S");
    let import = assert_ground_matches_import(&deck, "dc", dspf, &flat);
    assert!((rows(&import)[0].at(0) - reference).abs() < 1e-12);
}

#[test]
fn local_ground_ignores_unrelated_host_voltage_and_undriven_global() {
    let dspf = "*|GROUND_NET vss
.subckt inv a y
*|NET y 0
Rw y vss 1k
* Instance Section
r1 a y 1k
.ends";
    // Only the non-global supply needs a distinct name in a flat deck.
    for (supply, ground) in [
        ("vret vss 0 0.2", "local_return"),
        (".global vss\nrret vss 0 1k", "vss"),
    ] {
        let deck = format!(
            "divider
{supply}
.subckt inv a y
r1 a y 1k
.ends
v1 a 0 1
x1 a y inv
.end"
        );
        let flat = dspf.replace("vss", ground);
        let import = assert_ground_matches_import(&deck, "dc", dspf, &flat);
        assert_eq!(rows(&import)[0].at(0), 0.5);
    }
}

#[test]
fn local_tap_does_not_hide_a_same_named_global_supply_resistor() {
    let deck = "global return
.global vss
.subckt inv a y
r1 a y 1k
r2 y vss 1k
.ends
v1 a 0 1 ac 0
vret q 0 0.2 ac 1
r2 q vss 10
x1 a y inv
.ac lin 2 1k 1meg
.end";
    let c = Case::new(deck);
    c.write(
        "x.dspf",
        "*|GROUND_NET vss
.subckt inv a y
*|NET vss 0
*|I (r2:n r2 n B)
Rt vss r2:n 1
* Instance Section
r1 a y 1k
r2 y r2:n 1k
.ends",
    );
    let reference = deck.replace("r2 y vss 1k", "r2 y tap 1k\nRt vss tap 1");
    for mode in ["dc", "ac"] {
        let args = [mode, "d.sp", "--probe", "v(y)"];
        c.write("d.sp", &reference);
        let expected = c.run(&args, 0);
        c.write("d.sp", deck);
        let flag = c.run(&[&args[..], &["--dspf", "x.dspf"]].concat(), 0);
        c.write(
            "d.sp",
            &deck.replace("x1 a", ".dspf_include \"x.dspf\"\nx1 a"),
        );
        let card = c.run(&args, 0);
        for result in [flag, card] {
            let index = usize::from(mode == "ac");
            assert!((rows(&result)[0].at(index) - rows(&expected)[0].at(index)).abs() < 1e-12);
        }
    }
}
