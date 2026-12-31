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
fn issue_1608_capacitive_dspf_pins_share_their_net_in_overlay_and_stitch() {
    let c =
        Case::new("divider\nV1 in 0 AC 1\nR1 in b 1k\nR2 b 0 1k\n.ac lin 1 100meg 100meg\n.end");
    let pins = "*|NET b 5p\n*|I (R1:n R1 n B)\n*|I (R2:p R2 p B)\nC1 b 0 5p";
    c.write("x.dspf", pins);
    let ac = ["ac", "d.sp", "--probe", "v(b)", "--parasitics", "x.dspf"];
    let result = c.run(&ac, 0);
    assert!(result["diagnostics"].array().is_empty());
    assert!((rows(&result)[0].at(3) - 0.268515).abs() < 1e-6);
    c.write("x.dspf", &pins.replace("R1:n", "0"));
    c.run(&ac, 3);

    let cell = DSPF.replace("Rw y M1:D 100 $l=2u\n", "");
    c.write(
        "d.sp",
        &DECK.replace("v1 a 0 1", "v1 a 0 1 AC 1\n.ac lin 1 1g 1g"),
    );
    let ac = ["ac", "d.sp", "--probe", "v(y)", "--dspf", "x.dspf"];
    c.write(
        "x.dspf",
        &cell
            .replace("*|I (M1:D M1 D B 0 0 0)\n", "")
            .replace("M1:D", "y"),
    );
    let reference = c.run(&ac, 0);
    for tap in ["M1:D", "y"] {
        c.write("x.dspf", &cell.replace("M1 M1:D", &format!("M1 {tap}")));
        let stitched = c.run(&ac, 0);
        for i in [1, 2] {
            assert_eq!(rows(&stitched)[0].at(i), rows(&reference)[0].at(i));
        }
    }
    c.write("x.dspf", &cell.replace("M1 D B", "M1 S B"));
    fails(&c, &ac, 6);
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

#[test]
fn mos_mismatch_survives_geometry_only_extraction() {
    let deck = DECK
        .replace(".model", ".param dv=agauss(0,20m,1)\n.model")
        .replace("l=1u", "l=1u delvto={dv}");
    let layout = DSPF.replace("100 $l=2u", "1");
    let c = Case::new(&deck);
    c.write("x.dspf", &layout);
    let args = [
        "mc",
        "d.sp",
        "--analysis",
        "op",
        "--runs",
        "400",
        "--seed",
        "1",
        "--probe",
        "v(y)",
        "--spec",
        "v(y) < 0.66",
        "--min-yield",
        "95",
    ];
    let reference = c.run(&args, 1);
    let flag = c.run(&[&args[..], &DC[4..]].concat(), 1);
    c.write(
        "d.sp",
        &deck.replace("x1 a", ".dspf_include \"x.dspf\" cell=inv\nx1 a"),
    );
    let card = c.run(&args, 1);
    c.write(
        "x.dspf",
        &layout
            .replace("w=2u", "w=1u")
            .replace(".ends", "M1@2 y a 0 0 n w=1u l=1u\n.ends"),
    );
    let fingers = c.run(&args, 1);
    let sigma = rows(&reference)[0].at(2);
    assert!((0.02..0.03).contains(&sigma));
    for result in [flag, card, fingers] {
        assert!((rows(&result)[0].at(2) - sigma).abs() < 1e-5);
        assert_eq!(
            result["checks"].array()[0]["value"].number(),
            reference["checks"].array()[0]["value"].number()
        );
    }
    // An inline draw would be resampled independently for each finger.
    c.write("d.sp", &deck.replace("{dv}", "{agauss(0,20m,1)}"));
    let bad = c.run(DC, 3);
    let d = &bad["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), "STITCH-005");
    assert!(d["message"].string().contains("delvto"));
}

#[test]
fn issue_1489_changed_multiplicity_requires_explicit_junctions_and_squares() {
    let c = Case::new(DECK);
    for (host, layout) in [("2u", "1u m=2"), ("1u m=2", "2u m=1"), ("2u", "1u nf=2")] {
        for key in ["ad", "as", "pd", "ps", "nrd", "nrs"] {
            c.write("d.sp", &DECK.replace("2u", &format!("{host} {key}=1p")));
            c.write("x.dspf", &DSPF.replace("w=2u", &format!("w={layout}")));
            let bad = c.run(DC, 3);
            let d = &bad["diagnostics"].array()[0];
            assert_eq!(d["code"].string(), "STITCH-005");
            assert!(d["message"].string().contains(key));
        }
    }
    c.write("d.sp", &DECK.replace("2u", "2u ad=2p"));
    c.write("x.dspf", &DSPF.replace("w=2u", "w=1u m=2 ad=1p"));
    c.run(DC, 0);
}

#[test]
fn mos_electrical_parameters_are_inherited_and_conflicts_are_named() {
    let deck = DECK.replace("vto=0.4", "vto=0.4 rsh=100");
    let c = Case::new(&deck);
    for param in ["delvto=50m", "temp=100", "dtemp=70", "nrd=5 nrs=5"] {
        let values = format!("l=1u {param}");
        c.write("d.sp", &deck.replace("l=1u", &values));
        c.write("x.dspf", &DSPF.replace("l=1u", &values));
        let explicit = rows(&c.run(DC, 0))[0].at(0);
        c.write("x.dspf", DSPF);
        assert_eq!(rows(&c.run(DC, 0))[0].at(0), explicit, "{param}");
        let key = param.split_once('=').unwrap().0;
        c.write("x.dspf", &DSPF.replace("l=1u", &format!("l=1u {key}=1")));
        let bad = c.run(DC, 3);
        let d = &bad["diagnostics"].array()[0];
        assert_eq!(d["code"].string(), "STITCH-005");
        assert!(d["message"].string().contains(key));
    }
    c.write(
        "d.sp",
        &deck.replace("l=1u", "l=1u ad=1p as=1p pd=1u ps=1u"),
    );
    c.write(
        "x.dspf",
        &DSPF.replace("l=1u", "l=1u ad=2p as=2p pd=2u ps=2u"),
    );
    c.run(DC, 0);
}

const TAPPED_CELL: &str = "*|DSPF 1.3
.subckt cell a y
*|NET y 1f
*|P (y X 0 0 0)
*|I (R1:2 R1 2 X 0 0 0)
Ra y y:1 1e-8
Rb y:1 y:2 1e-8
Rw y:2 R1:2 1e-8
* Instance Section
R1 a R1:2 5000
.ends";

#[test]
fn issue_1585_collapsing_taps_keeps_each_numerical_shunt() {
    let deck = "shunted divider
V1 a 0 dc 1 pulse(0 1 0 1n 1n 50n 100n)
X1 a y cell
Rl y 0 5k
.subckt cell a y
R1 a y 5k
.ends
.tran 1n 40n
.meas tran m avg v(y)
.end";
    let c = Case::new(deck);
    c.write("x.dspf", TAPPED_CELL);
    let args = ["sim", "d.sp", "--dspf", "x.dspf", "--collapse-shorts"];
    let plain = c.run(&args, 0);
    let measure = |j: &Json| j["runs"].array()[0]["measurements"]["m"].number();
    for zero in ["0", "0p"] {
        let out = c.run(&[&args[..], &["--cmin", zero]].concat(), 0);
        assert_eq!(out["summary"]["collapsed_count"].number(), 2.);
        assert_eq!(measure(&out).to_bits(), measure(&plain).to_bits());
        assert!(out["diagnostics"].array().is_empty());
    }
    c.run(&[&args[..], &["--cmin", "-1p"]].concat(), 2);
    for (opts, flags) in [
        (".options rshunt=20k", &[][..]),
        (".option cshunt = 1p", &[][..]),
        ("", &["--cmin", "1p"][..]),
        (".option cshunt=1p", &["--cmin", "0"][..]),
    ] {
        c.write("d.sp", &deck.replace(".tran", &format!("{opts}\n.tran")));
        let args = [&["sim", "d.sp", "--dspf", "x.dspf"][..], flags].concat();
        let reference = c.run(&args, 0);
        let collapsed = c.run(&[&args[..], &["--collapse-shorts"]].concat(), 0);
        assert_eq!(measure(&reference), measure(&collapsed), "{opts} {flags:?}");
        assert_eq!(collapsed["summary"]["collapsed_count"].number(), 0.);
    }
    c.write(
        "wire.dspf",
        "*|NET y 0\nRa y y:1 1e-8\nRb y:1 y:2 1e-8\nRw y:2 0 1k",
    );
    for (opts, count) in [("RSHUNT=20k", 0.), ("cshunt=0", 2.)] {
        c.write(
            "d.sp",
            &format!("tap shunts\nV1 y 0 1\n.options {opts}\n.end"),
        );
        let out = c.run(
            &[
                "op",
                "d.sp",
                "--parasitics",
                "wire.dspf",
                "--collapse-shorts",
            ],
            0,
        );
        assert_eq!(out["summary"]["collapsed_count"].number(), count);
    }
}

#[test]
fn cosim_and_mc_apply_the_same_stitch_as_the_include_card() {
    const HOST: &str = include_str!("../../../../tests/fixtures/issues/1321/host.sp");
    const CELL: &str = include_str!("../../../../tests/fixtures/issues/1321/cell.dspf");
    let c = Case::new(HOST);
    c.write("cell.dspf", CELL);
    c.write(
        "dut.sv",
        include_str!("../../../../tests/fixtures/issues/1321/dut.sv"),
    );
    c.write(
        "map.json",
        include_str!("../../../../tests/fixtures/issues/1321/map.json"),
    );
    let common = [
        "--sv",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "map.json",
        "--probe",
        "v(s)",
        "--digital-backend",
        "icarus",
    ];
    let solo = ["cosim", "d.sp", "--no-wave"];
    let mc = ["mc", "d.sp", "--analysis", "cosim", "--runs", "2"];
    for args in [&solo[..], &mc[..]] {
        fails(
            &c,
            &[args, &common, &["--dspf", "missing.dspf"]].concat(),
            7,
        );
        c.run(&[args, &common, &["--collapse-shorts"]].concat(), 3);
    }
    if std::process::Command::new("iverilog")
        .arg("-V")
        .output()
        .is_err()
    {
        return;
    }
    let run = |args: &[&str], extra: &[&str]| c.run(&[args, &common, extra].concat(), 0);
    let flag = ["--dspf", "cell.dspf"];
    let bare = run(&solo, &[]);
    let stitched = run(&solo, &flag);
    let batch = run(&mc, &flag);
    c.write(
        "short.dspf",
        &CELL.replace("Rw1 a", "Rw0 a mid 0.1u\nRw1 mid"),
    );
    let collapsed = run(&solo, &["--dspf", "short.dspf", "--collapse-shorts"]);
    assert_eq!(collapsed["summary"]["collapsed_count"].number(), 1.);
    c.write(
        "d.sp",
        &HOST.replace(".tran", ".dspf_include \"cell.dspf\" cell=cell\n.tran"),
    );
    let include = run(&solo, &[]);
    let hash = "committed_trajectory_hash";
    let expected = include["summary"][hash].string();
    assert_ne!(bare["summary"][hash].string(), expected);
    assert_eq!(stitched["summary"][hash].string(), expected);
    assert_eq!(collapsed["summary"][hash].string(), expected);
    assert_eq!(rows(&batch).len(), 2);
    for row in rows(&batch) {
        assert!((row.at(2) - (1. - (-1_f64).exp())).abs() < 0.005);
        assert_eq!(row.array()[3].string(), expected);
    }
}

#[test]
fn issue_1536_stitch_checks_passives_at_each_selected_call() {
    let deck = "divider
.param rv=5k cv=1p
V1 a 0 1
X1 a y cell rx={rv}
Rl y 0 5k
.subckt cell a y rx=1k
R1 a y {rx}
C1 y 0 {cv}
.ends
.end";
    let c = Case::new(deck);
    c.write(
        "x.dspf",
        "*|DSPF 1.3
.subckt cell a y
*|NET y 1f
*|I (R1:2 R1 2 X 0 0 0)
Rw y R1:2 1
Cw y 0 1f
* Instance Section
R1 a R1:2 5000
C1 y 0 1p
.ends",
    );
    let value = rows(&c.run(DC, 0))[0].at(0);
    assert!((value - 5000. / 10001.).abs() < 1e-12);
    for bad in [
        deck.replace("cv=1p", "cv=2p"),
        deck.replace("rx={rv}", "rx=4k"),
    ] {
        c.write("d.sp", &bad);
        fails(&c, DC, 5);
    }
    let two = deck.replace("Rl y", "X2 a z cell rx=2k\nRl y");
    c.write("d.sp", &two);
    fails(&c, DC, 5);
    c.write(
        "d.sp",
        &two.replace("V1 a", ".dspf_include x.dspf inst=x1\nV1 a"),
    );
    assert_eq!(rows(&c.run(&DC[..4], 0))[0].at(0), value);
}

#[test]
fn issue_1544_stitch_keeps_the_model_include_in_a_child_wrapper() {
    let model = ".model n nmos level=1 kp=100u vto=0.4";
    let wrapper = ".subckt nfet d g s b w=1u l=1u
.include card.inc
m1 d g s b n w={w} l={l}
.ends";
    let deck = DECK
        .replace(model, wrapper)
        .replace("m1 y a 0 0 n ", "x1 y a 0 0 nfet ");
    let c = Case::new(&deck);
    c.write("card.inc", model);
    c.write(
        "x.dspf",
        &DSPF.replace("M1", "X1").replace("0 0 n ", "0 0 nfet "),
    );
    let value = rows(&c.run(DC, 0))[0].at(0);
    assert!((value - 0.64).abs() < 1e-6);
    c.write(
        "d.sp",
        &deck.replace("x1 a y inv", ".dspf_include x.dspf inst=x1\nx1 a y inv"),
    );
    assert_eq!(rows(&c.run(&DC[..4], 0))[0].at(0), value);
    c.write(
        "d.sp",
        &deck.replace(".subckt inv a y", ".subckt inv a y\n.inc card.inc"),
    );
    fails(&c, DC, 1);
}

#[test]
fn stitch_only_restricts_conditions_that_can_change_the_target() {
    let c = Case::new(DECK);
    c.write("x.dspf", DSPF);
    let expected = rows(&c.run(DC, 0))[0].at(0);
    let include = ".dspf_include \"x.dspf\" cell=inv inst=x1";
    for other in [
        ".subckt other p q\n.param k=1\n.if (k>0)\nR1 p q 1k\n.else\nR1 p q 2k\n.endif\n.ends",
        ".param k=1\n.if (k>0)\n.if (k<2)\n.param z=1\n.endif\n.endif",
    ] {
        let deck = DECK.replace(".subckt inv", &format!("{other}\n.subckt inv"));
        c.write("d.sp", &deck);
        assert_eq!(rows(&c.run(DC, 0))[0].at(0), expected);
        c.write("d.sp", &deck.replace("x1 a", &format!("{include}\nx1 a")));
        assert_eq!(rows(&c.run(&DC[..4], 0))[0].at(0), expected);
    }
    for deck in [
        DECK.replace(".subckt inv", ".if 1\n.subckt inv")
            .replace(".ends", ".ends\n.endif"),
        DECK.replace("m1 y", ".if 1\nm1 y")
            .replace(".ends", ".endif\n.ends"),
        DECK.replace("x1 a y inv", ".if 1\nx1 a y inv\n.endif"),
    ] {
        c.write("d.sp", &deck);
        fails(&c, DC, 1);
        c.write(
            "d.sp",
            &deck.replace(".model", &format!("{include}\n.model")),
        );
        fails(&c, &DC[..4], 1);
    }
}

#[test]
fn x_taps_accept_formals_or_positions_without_rebinding_other_pins() {
    let c = Case::new("");
    for (first, last, p, n) in [
        ("a", "b", "a", "b"),
        ("a", "b", "1", "2"),
        ("n", "p", "n", "p"),
        ("2", "1", "2", "1"),
        ("a", "gnd", "a", "gnd"),
        ("a", "gnd", "1", "2"),
    ] {
        let master = format!(".subckt rpoly {first} {last}\nR1 {first} {last} 1k\n.ends");
        let body = format!("* resistor cell\nV1 i 0 1\nRL o 0 1k\n{master}");
        let deck = format!("{body}\nXc i o amp\n.subckt amp i o\nX1 i o rpoly\n.ends\n.end");
        let dspf = format!(
            "*|DSPF 1.3
.SUBCKT amp i o
*|NET i 0
*|P (i I)
*|I (X1:{p} X1 {p} B)
R1 i X1:{p} 100
*|NET o 0
*|P (o O)
*|I (X1:{n} X1 {n} B)
R2 X1:{n} o 100
*|INSTANCE_SECTION
X1 X1:{p} X1:{n} rpoly
.ENDS"
        );
        c.write("x.dspf", &dspf);
        let dc = ["dc", "d.sp", "--probe", "v(o)"];
        c.write("d.sp", &deck);
        let args = [&dc[..], &DC[4..]].concat();
        let flat_args = [&dc[..], &["--parasitics", "x.dspf"]].concat();
        let flat_deck = format!("{body}\nX1 i o rpoly\n.end");
        if last == "gnd" {
            fails(&c, &args, 6);
            c.write("d.sp", &flat_deck);
            c.run(&flat_args, 3);
            continue;
        }
        let stitched = rows(&c.run(&args, 0))[0].at(0);
        assert!((stitched - 1. / 2.2).abs() < 1e-12);
        c.write("d.sp", &flat_deck);
        let flat = c.run(&flat_args, 0);
        assert_eq!(rows(&flat)[0].at(0), stitched);
        c.write("d.sp", &deck);
        c.write(
            "x.dspf",
            &dspf.replace(&format!("X1 {p} B"), &format!("X1 {n} B")),
        );
        fails(&c, &args, 6);
    }
}

#[test]
fn known_dspf_metadata_is_inert_but_unknown_delimiters_still_fail() {
    let c = Case::new(DECK);
    c.write("x.dspf", DSPF);
    let expected = rows(&c.run(DC, 0))[0].at(0);
    let headers = "*|OPERATING_TEMPERATURE 25\n*|DeviceFingerDelim \"@\"\n*|DELIMITER \":\"";
    c.write(
        "x.dspf",
        &DSPF.replace(".subckt", &format!("{headers}\n.subckt")),
    );
    assert_eq!(rows(&c.run(DC, 0))[0].at(0), expected);
    for unsupported in [
        "*|DELIMITER \"!\"",
        "*|DeviceFingerDelim \"%\"",
        "*|UNKNOWN",
    ] {
        c.write("x.dspf", &format!("{unsupported}\n{DSPF}"));
        let err = c.run(DC, 3);
        let d = &err["diagnostics"].array()[0];
        assert_eq!(d["code"].string(), "STITCH-007");
        assert!(d["message"].string().contains(unsupported));
    }
}

#[test]
fn wrapped_dspf_branches_keep_geometry_and_first_line_across_importers() {
    let c = Case::new("divider\nV1 vdd 0 1\nRl load 0 1k\n.tran 1n 10n\n.end");
    c.write(
        "limits.toml",
        "[M1]\navg=\"2 mA/um\"\nrms=\"2 mA/um\"\npeak=\"2 mA/um\"",
    );
    for r in [
        "R1 vdd load 1k\n+ W=1u layer=M1",
        "R1 vdd load\n+ 1k W=1u layer=M1",
        "R1 vdd\n* comment\n+ load 1k$ comment\n + W=1u\n+ layer=M1",
    ] {
        c.write(
            "x.dspf",
            &format!("*|DSPF 1.3\n*|NET vdd 0\n{r}\nC1 load 0\n+ 1p"),
        );
        let layout = ["--parasitics", "x.dspf"];
        let dc = c.run(
            &[&["dc", "d.sp", "--probe", "v(load)"][..], &layout].concat(),
            0,
        );
        assert_eq!(rows(&dc)[0].at(0), 0.5);
        let rc = c.run(&["pdk", "rc", "--netlist", "x.dspf"], 0);
        assert!(rc["summary"]["text"]
            .string()
            .contains("resistors=1 capacitors=1"));
        let emir = c.run(
            &[
                &["emir", "d.sp", "--pad", "vdd", "--limits", "limits.toml"][..],
                &layout,
            ]
            .concat(),
            0,
        );
        let seg = &emir["summary"]["segments"].array()[0];
        assert_eq!(seg["line"].number(), 3.);
        assert_eq!(seg["width_m"].number(), 1e-6);
        assert_eq!(seg["layer"].string(), "M1");
    }
    for bad in [
        "+ 1k",
        "R1 vdd load 1k\n+ W=1u W=2u",
        "R1 vdd load\n*|NET load 0\n+ 1k",
    ] {
        c.write("x.dspf", &format!("*|NET vdd 0\n{bad}"));
        c.run(&["pdk", "rc", "--netlist", "x.dspf"], 3);
    }
}

#[test]
fn issue_1407_short_contraction_keeps_voltage_expression_taps() {
    let c = Case::new("");
    c.write(
        "wire.dspf",
        "*|DSPF 1.3
*|NET mid 0
*|I (R1:2 R1 2 B 0 0 0)
*|I (R2:1 R2 1 B 0 0 0)
Rx1 R1:2 mid:1 10
Rx2 mid:1 mid:2 1e-8
Rx3 mid:2 mid:3 1e-8
Rx4 mid:3 R2:1 10",
    );
    for source in [
        "B1 e 0 V=v(mid:3)*2",
        "B1 e 0 V=v(MID:2,0)*2",
        "E1 e 0 vol='-2*v(0,mid:3)'",
        "B1 e 0 V=v( mid:3 )*2",
        "B1 e 0 V=v (mid:3)*2",
    ] {
        c.write(
            "d.sp",
            &format!("divider\nV1 in 0 1\nR1 in mid 1k\nR2 mid 0 1k\n{source}\nRe e 0 1k\n.end"),
        );
        let out = c.run(
            &[
                "dc",
                "d.sp",
                "--parasitics",
                "wire.dspf",
                "--collapse-shorts",
                "--probe",
                "v(e)",
            ],
            0,
        );
        assert!((rows(&out)[0].at(0) - 1.).abs() < 1e-8, "{source}");
        assert_eq!(out["summary"]["collapsed_count"].number(), 2.);
    }
    c.write(
        "d.sp",
        "divider\nV1 in 0 1\nR1 in mid 1k\nR2 mid 0 1k\n.end",
    );
    let out = c.run(
        &[
            "dc",
            "d.sp",
            "--parasitics",
            "wire.dspf",
            "--collapse-shorts",
            "--probe",
            "v(mid:3)",
        ],
        0,
    );
    assert!((rows(&out)[0].at(0) - 0.5).abs() < 1e-8);
    assert_eq!(out["summary"]["collapsed_count"].number(), 2.);
}

#[test]
fn issue_1407_stitched_taps_survive_expression_and_cli_probes() {
    let c = Case::new("");
    c.write("x.dspf", TAPPED_CELL);
    for (source, probe, expected, count) in [
        ("", "v(y)", 0.5, 2.),
        ("B1 e 0 V=v(x1.y:2)*2", "v(e)", 1., 1.),
        ("", "v(x1.y:2)", 0.5, 1.),
        ("", "v(a,x1.y:2)", 0.5, 1.),
    ] {
        c.write(
            "d.sp",
            &format!(
                "stitched divider
V1 a 0 1
X1 a y cell
Rl y 0 5k
.subckt cell a y
R1 a y 5k
.ends
{source}
.end"
            ),
        );
        let args = ["dc", "d.sp", "--dspf", "x.dspf", "--probe", probe];
        let reference = c.run(&args, 0);
        let out = c.run(&[&args[..], &["--collapse-shorts"]].concat(), 0);
        let value = rows(&out)[0].at(0);
        assert!((value - expected).abs() < 1e-8, "{source} {probe}");
        assert!((value - rows(&reference)[0].at(0)).abs() < 1e-8);
        assert_eq!(out["summary"]["collapsed_count"].number(), count);
    }
}

#[test]
fn issue_1272_short_contraction_keeps_unannotated_internal_nodes() {
    let c = Case::new(
        "* divider
V1 in 0 1
X1 out cell
R2 out 0 1k
.subckt cell o
R1 mid o 1k
R3 mid 0 1k
.ends
.op
.end",
    );
    c.write(
        "wire.dspf",
        "*|DSPF 1.3\n*|DIVIDER .\n*|NET in 0\nR1 in x1.mid 0.5u",
    );
    c.write(
        "wire.spef",
        "*SPEF \"IEEE 1481-1998\"
*DIVIDER .
*DELIMITER :
*R_UNIT 1 OHM
*C_UNIT 1 PF
*D_NET in 0
*RES
1 in in:1 5e-7
2 in:1 X1.MID 4e-7
*END",
    );
    for (file, count) in [("wire.dspf", 0.), ("wire.spef", 1.)] {
        let out = c.run(
            &["op", "d.sp", "--parasitics", file, "--collapse-shorts"],
            0,
        );
        let row = &rows(&out)[0];
        assert!((row.at(1) - 0.5).abs() < 1e-8, "{out:?}");
        assert!((row.at(2) - 1.).abs() < 1e-8);
        assert!((row.at(3) + 0.0015).abs() < 1e-10);
        assert_eq!(out["summary"]["collapsed_count"].number(), count);
    }
}

#[test]
fn stitched_dspf_rc_keeps_dollars_and_continuations_after_comments() {
    let c = Case::new(DECK);
    c.write("x.dspf", DSPF);
    let reference = rows(&c.run(DC, 0))[0].at(0);
    c.write("d.sp", &DECK.replace("m1 ", "m$1 "));
    let layout = DSPF.replace("M1", "M$1");
    for comment in ["$ via", "// metal1", "; layer"] {
        let rc = layout
            .replace(" 100 $l=2u", &format!(" {comment}\n+ 100 {comment}"))
            .replace(
                "Cw M$1:D 0 1f",
                &format!("C$w M$1:D {comment}\n+ 0 1f {comment}"),
            );
        c.write("x.dspf", &rc);
        assert_eq!(rows(&c.run(DC, 0))[0].at(0), reference);
        c.write("x.dspf", &rc.replace("+ 100 ", "+ 100 extra "));
        fails(&c, DC, 7);
    }
}

#[test]
fn stitched_dspf_double_slashes_reach_the_solver_on_device_terminals() {
    let c = Case::new(DECK);
    c.write("x.dspf", DSPF);
    let reference = rows(&c.run(DC, 0))[0].at(0);
    c.write("x.dspf", &DSPF.replace("M1:D", "drain//tap"));
    assert_eq!(rows(&c.run(DC, 0))[0].at(0), reference);
    c.write(
        "d.sp",
        &DECK.replace("x1 a", ".dspf_include \"x.dspf\"\nx1 a"),
    );
    assert_eq!(rows(&c.run(&DC[..4], 0))[0].at(0), reference);
}

#[test]
fn stitched_dspf_ignores_initial_bom_and_device_comment_tails() {
    let deck = include_str!("../../../../tests/fixtures/issues/1323/top.sp");
    let clean = include_str!("../../../../tests/fixtures/issues/1323/clean.dspf");
    let c = Case::new(deck);
    let base = ["dc", "d.sp", "--probe", "v(out)"];
    let args = [&base[..], &["--dspf", "amp.dspf"]].concat();
    c.write("amp.dspf", clean);
    let reference = rows(&c.run(&args, 0))[0].at(0);
    assert!((reference - 0.19096289).abs() < 1e-8);
    let check = |args: &[&str]| assert_eq!(rows(&c.run(args, 0))[0].at(0), reference);
    let sim = [
        "sim", "d.sp", "--probe", "v(out)", "--dspf", "amp.dspf", "-o", "out.csv",
    ];
    c.run(&sim, 0);
    let wave = || std::fs::read(c.0.join("out.csv")).unwrap();
    let plain = wave();
    c.write("amp.dspf", &format!("\u{feff}{clean}"));
    c.run(&sim, 0);
    assert_eq!(wave(), plain);
    let include = deck.replace(".op", ".dspf_include \"amp.dspf\" cell=amp\n.op");
    for comment in ["$X=1.0 $Y=2.0", "$ first finger", "; poly"] {
        let data = clean
            .replace("w=2u l=1u", &format!("w=2u {comment}\n+ l=1u {comment}"))
            .replace(" 10k", &format!(" 10k {comment}"));
        c.write("amp.dspf", &data);
        c.write("d.sp", deck);
        check(&args);
        c.write("d.sp", &include);
        check(&base);
        c.write("amp.dspf", &data.replace("l=1u", "l=3u"));
        fails(&c, &base, 5);
    }
    // The device and its RC tap share a name containing two separators.
    c.write("amp.dspf", &clean.replace("R1:1", "a//b"));
    c.write("d.sp", deck);
    check(&args);
    c.write("d.sp", &include);
    check(&base);
    // A dollar within a device name is part of the name.
    c.write("d.sp", &deck.replace("M1 ", "M$1 "));
    c.write(
        "amp.dspf",
        &clean.replace("M1 ", "M$1 ").replace("l=1u", "l=1u $X=1"),
    );
    check(&args);
}

#[test]
fn mos_terminal_aliases_bind_the_original_taps_in_dspf_and_spef() {
    let flat = include_str!("../../../../tests/fixtures/issues/1326/flat.sp");
    let cell = include_str!("../../../../tests/fixtures/issues/1326/cell.sp");
    let layout = include_str!("../../../../tests/fixtures/issues/1326/cell.dspf");
    let c = Case::new(flat);
    let check = |args: &[&str]| {
        let out = c.run(args, 0);
        let row = &rows(&out)[0];
        // 10k load and 100 ohms between the source tap and the load.
        assert!((row.at(0) - 0.18993372323).abs() < 1e-9);
        assert!((row.at(1) - 1.01 * row.at(0)).abs() < 1e-9);
        assert!(row.at(2).abs() < 1e-9);
    };
    for (file, data) in [
        (
            "flat.dspf",
            include_str!("../../../../tests/fixtures/issues/1326/flat.dspf"),
        ),
        (
            "flat.spef",
            include_str!("../../../../tests/fixtures/issues/1326/flat.spef"),
        ),
    ] {
        c.write(file, data);
        check(&[
            "dc",
            "d.sp",
            "--parasitics",
            file,
            "--probe",
            "v(out),v(m1:src),v(m1:bulk)",
        ]);
        c.write(file, &data.replace("DRN", "DRAIN").replace("SRC", "SOURCE"));
        check(&[
            "dc",
            "d.sp",
            "--parasitics",
            file,
            "--probe",
            "v(out),v(m1:source),v(m1:bulk)",
        ]);
    }
    let base = ["dc", "d.sp", "--probe", "v(out),v(x1.m1:src),v(x1.m1:bulk)"];
    let args = [&base[..], &["--dspf", "cell.dspf"]].concat();
    c.write("d.sp", cell);
    c.write("cell.dspf", layout);
    check(&args);
    c.write(
        "cell.dspf",
        &layout
            .replace(" DRN ", " DRAIN ")
            .replace(" SRC ", " SOURCE "),
    );
    c.write(
        "d.sp",
        &cell.replace(".op", ".dspf_include \"cell.dspf\" cell=amp\n.op"),
    );
    check(&base);
    c.write("cell.dspf", &layout.replace(" DRN ", " SRC "));
    fails(&c, &base, 6);
}

#[test]
fn extracted_rc_inherits_the_net_scope_and_emir_grades_one_copy() {
    let c = Case::new(
        "parallel copies
V1 vdd 0 1 AC 1
.subckt cell a
Rs a n 90
Rl n 0 810
.ends
.subckt bank a
X1 a cell m=2
.ends
Xbank vdd bank m=3
.tran 1n 10n
.ac lin 1 1meg 1meg
.end",
    );
    c.write(
        "x.dspf",
        "*|DSPF 1.0
*|NET Xbank/X1/n 1n
*|I (Xbank/X1/Rs:2 Xbank/X1/Rs 2 B 0)
*|I (Xbank/X1/Rl:1 Xbank/X1/Rl 1 B 0)
R1 Xbank/X1/Rs:2 Xbank/X1/Rl:1 100 W=1u layer=M1
C1 Xbank/X1/Rl:1 0 1n
*|NET vdd 0
R2 vdd 0 2k W=1u layer=M1
.END",
    );
    let op = c.run(&["op", "d.sp", "--parasitics", "x.dspf"], 0);
    // Six 1 kΩ paths and one shared 2 kΩ load.
    let current = rows(&op)[0].array().last().unwrap().number();
    assert!((current + 6.5e-3).abs() < 1e-14);
    let sens = c.run(
        &["sens", "d.sp", "--parasitics", "x.dspf", "--probe", "i(V1)"],
        0,
    );
    let wire = rows(&sens)
        .iter()
        .find(|r| r.array()[0].string() == "r1")
        .unwrap();
    assert_eq!(wire.at(1), 100.);
    assert!((wire.at(2) - 6e-6).abs() < 1e-16);
    let ac = c.run(
        &[
            "ac",
            "d.sp",
            "--parasitics",
            "x.dspf",
            "--probe",
            "v(xbank/x1/rl:1)",
        ],
        0,
    );
    // All copies have the same pole as one 190 Ω / (810 Ω || 1 nF) divider.
    let magnitude = 1. / (1. + 190. / 810_f64).hypot(190. * std::f64::consts::TAU * 1e-3);
    assert!((rows(&ac)[0].at(3) - magnitude).abs() < 1e-10);
    c.write(
        "lim.toml",
        r#"[M1]
avg="1.5 mA/um"
rms="1.5 mA/um"
peak="1.5 mA/um"
"#,
    );
    let report = c.run(
        &[
            "emir", "d.sp", "--dspf", "x.dspf", "--pad", "vdd", "--limits", "lim.toml",
        ],
        0,
    );
    let wires = report["summary"]["segments"].array();
    assert_eq!(report["status"].string(), "PASS");
    assert!((wires[0]["i_avg_a"].number() - 1e-3).abs() < 1e-14);
    assert!((wires[1]["i_avg_a"].number() - 0.5e-3).abs() < 1e-14);
}

const COUPLED_CELL: &str = "parallel capacitive feedthrough
V1 vdd 0 AC 1 PULSE(0 1 1p 2p 2p 100p 200p)
.subckt cell a
R1 n 0 1k
.ends
X1 vdd cell m=2
.ac lin 1 10g 10g
.tran 1p 20p
.end";

fn coupled(c: &Case, mode: &str, extra: &[&str], status: i32) -> Json {
    let args = [mode, "d.sp", "--parasitics", "x.spef", "--probe", "v(x1.n)"];
    c.run(&[&args[..], extra].concat(), status)
}

#[test]
fn spef_coupling_uses_the_child_scope_in_either_order_and_on_shared_net_alone() {
    let c = Case::new(COUPLED_CELL);
    let shared = "*D_NET vdd 10\n*CAP\n1 vdd x1/n 10\n*END\n";
    let child = "*D_NET x1/n 10\n*CAP\n1 x1/n vdd 10\n*END\n";
    let run = |blocks: &str| {
        c.write("x.spef", &format!("*DIVIDER /\n*C_UNIT 1 FF\n{blocks}"));
        let ac = coupled(&c, "ac", &[], 0);
        coupled(&c, "sim", &["-o", "wave.csv"], 0);
        let tran = std::fs::read_to_string(c.0.join("wave.csv")).unwrap();
        let sens = coupled(&c, "sens", &["--start", "10g"], 0);
        let caps: Vec<_> = rows(&sens)
            .iter()
            .filter(|row| row.array()[1].string().starts_with("c_spef_"))
            .collect();
        assert_eq!(caps.len(), 1);
        let cap = caps[0];

        // H = jx/(1+jx), x = w * 500 ohms * 20 fF. Differentiate
        // with respect to the original 10 fF, which changes both copies.
        let x = std::f64::consts::TAU * 10e9 * 500. * 20e-15;
        let den = 1. + x * x;
        assert!((rows(&ac)[0].at(3) - x / den.sqrt()).abs() < 1e-14);
        assert!((cap.at(2) - 10e-15).abs() < 1e-28);
        assert!((cap.at(3) * cap.at(2) - 2. * x * x / den.powi(2)).abs() < 1e-14);
        assert!((cap.at(4) * cap.at(2) - x * (1. - x * x) / den.powi(2)).abs() < 1e-14);
        // A 2 ps ramp followed by 17 ps of decay, with tau = 10 ps.
        let expected = 5. * (1. - (-0.2_f64).exp()) * (-1.7_f64).exp();
        let last = tran
            .lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap();
        assert!((last - expected).abs() < 3e-4);
        let mut bits = vec![cap.at(3).to_bits(), cap.at(4).to_bits()];
        bits.extend(rows(&ac)[0].array().iter().map(|v| v.number().to_bits()));
        (bits, tran)
    };
    let reference = run(&format!("{child}{shared}"));
    assert_eq!(run(&format!("{shared}{child}")), reference);
    assert_eq!(run(&format!("{shared}*D_NET x1/n 0\n*END\n")), reference);
    assert_eq!(run(shared), reference);
}

#[test]
fn spef_coupling_rejects_unequal_sibling_multipliers() {
    let c = Case::new(&COUPLED_CELL.replace(".ac", "X2 vdd cell m=3\n.ac"));
    for (a, b) in [("x1/n", "x2/n"), ("x2/n", "x1/n")] {
        c.write("x.spef", &format!("*C_UNIT 1 FF\n*D_NET {a} 10 *CAP 1 {a} {b} 10 *END\n*D_NET {b} 10 *CAP 1 {b} {a} 10 *END"));
        let out = coupled(&c, "ac", &[], 3);
        let message = out["diagnostics"].array()[0]["message"].string();
        assert!(
            message.contains("ambiguous SPEF coupling")
                && message.contains("x1 (m=2)")
                && message.contains("x2 (m=3)"),
            "{message}"
        );
    }
}

#[test]
fn spef_coupling_and_resistor_scales_survive_ticer_and_short_collapse() {
    let c = Case::new(&COUPLED_CELL.replace(".tran", ".meas tran vt find v(x1.n) at=20p\n.tran"));
    let spef = "*DIVIDER /
*C_UNIT 1 FF
*R_UNIT 1 OHM
*D_NET vdd 10
*CAP
1 vdd x1/n 10
*END
*D_NET x1/n 10
*CAP
1 x1/n vdd 10
*RES
1 x1/n n:tap 500
2 n:tap 0 500
*END";
    c.write("x.spef", spef);
    // Each copy now has a second 1 kOhm path. R_eq = 250 ohms.
    let x = std::f64::consts::TAU * 10e9 * 250. * 20e-15;
    let magnitude = x / (1. + x * x).sqrt();
    let impact = magnitude / (1. + x * x);
    for mode in ["none", "ticer"] {
        let wire = coupled(&c, "sens", &["--spef", "--reduction", mode], 0);
        let s = &wire["summary"];
        assert_eq!(s["eliminated"].number(), f64::from(mode == "ticer"));
        assert!((s["value"].number() - magnitude).abs() < 1e-14);
        let wires = s["culprits"].array();
        assert_eq!(wires.len(), 3);
        for wire in wires {
            let expected = if wire["kind"].string() == "R" {
                impact / 4.
            } else {
                impact
            };
            assert!((wire["fractional_impact"].number() - expected).abs() < 1e-14);
        }
    }
    let terminal = |extra: &[&str]| {
        coupled(&c, "sim", extra, 0)["runs"].array()[0]["measurements"]["vt"].number()
    };
    // cx and mx own different adaptive meshes. Compare each to the exact
    // series equivalent using its own mesh and the same coupling.
    let reference = spef.replace("1 x1/n n:tap 500\n2 n:tap 0 500", "1 x1/n 0 1000");
    for preset in ["cx", "mx"] {
        let args = ["--preset", preset];
        c.write("x.spef", spef);
        let full = terminal(&args);
        c.write("x.spef", &reference);
        assert!((full - terminal(&args)).abs() < 1e-14, "{preset}");
    }

    c.write(
        "x.spef",
        &spef.replace(
            "vdd 10\n*CAP",
            "vdd 20\n*RES\n1 vdd vdd:1 1e-8\n*CAP\n2 vdd vdd:1 10",
        ),
    );
    let ac = coupled(&c, "ac", &["--collapse-shorts"], 0);
    assert_eq!(ac["summary"]["collapsed_count"].number(), 1.);
    assert!((rows(&ac)[0].at(3) - magnitude).abs() < 1e-14);
}

#[test]
fn self_heating_uses_one_physical_wire_of_a_multiplied_net() {
    let c = Case::new(
        "two parallel wires
.subckt cell in
R1 in n 100
.ends
X1 vdd cell m=2
I1 0 vdd 2m
.tran 1n 10n
.end",
    );
    c.write(
        "x.dspf",
        "*|DSPF 1.0\n*|DIVIDER /\n*|NET x1/n 0\nRwire x1/n 0 100 W=1u layer=M1\n.END",
    );
    c.write(
        "lim.toml",
        "[M1]\navg=\"1.5 mA/um\"\nrms=\"1.5 mA/um\"\npeak=\"1.5 mA/um\"\n",
    );
    let report = c.run(
        &[
            "emir",
            "d.sp",
            "--parasitics",
            "x.dspf",
            "--pad",
            "vdd",
            "--limits",
            "lim.toml",
            "--solver",
            "amg",
            "--self-heating",
        ],
        0,
    );
    let summary = &report["summary"];
    assert!((summary["segments"].array()[0]["i_avg_a"].number() - 1e-3).abs() < 1e-14);
    // 1 mA per 100 ohm copy, 100 K/W to ambient, TCR 0.0039/K.
    let rise = 0.01 / (1. - 0.01 * 0.0039);
    for key in ["max_delta_t_k", "peak_transient_delta_t_k"] {
        assert!((summary["self_heating"][key].number() - rise).abs() < 1e-12);
    }
}

#[test]
fn symbolic_studies_stitch_before_building_the_netlist() {
    let c = Case::new(
        "extracted divider
.param rl=10k
V1 in 0 1
Xc in out cell
Rl out 0 {rl}
.subckt cell a y
R1 a y 1k
.ends
.dspf_include \"cell.dspf\" cell=cell
.tran 1n 100n
.end",
    );
    let yield_args = [
        "yield", "d.sp", "--node", "out", "--vary", "rl=100", "--lower", "0.88",
    ];
    let fork = [
        "fork", "campaign", "d.sp", "--at", "10n", "--branch", "rl=10k", "--probe", "v(out)",
    ];
    let delta = ["delta", "d.sp", "d.sp"];
    for args in [yield_args.as_slice(), &fork, &delta] {
        fails(&c, args, 7);
    }

    c.write(
        "cell.dspf",
        "*|DSPF 1.3
.SUBCKT cell a y
*|GROUND_NET 0
*|NET a 1f
*|I (R1:1 R1 1 X 0 0 0)
Ra a R1:1 4k
Ca a 0 1f
*|NET y 1f
*|I (R1:2 R1 2 X 0 0 0)
Ry R1:2 y 5k
Cy y 0 1f
* Instance Section
R1 R1:1 R1:2 1k
.ENDS",
    );
    // The extracted arm is 10k, so 0.5 V already violates the yield limit.
    let report = c.run(&yield_args, 4);
    assert!(report["diagnostics"].array()[0]["message"]
        .string()
        .contains("strictly safe nominal"));
    assert!((c.run(&fork, 0)["runs"].array()[0]["final_v"].number() - 0.5).abs() < 1e-9);
    assert!((c.run(&delta, 0)["summary"]["endpoints"]["v(out)"].number() - 0.5).abs() < 1e-9);
}
