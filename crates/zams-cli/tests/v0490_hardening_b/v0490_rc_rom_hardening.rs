//! Black-box regressions for standalone extraction, TICER and certified RC export.

use crate::cold_cli::Bench;
use std::{collections::BTreeMap, fmt::Write, fs};
use zams_cli::{cosim_config::reader::Json, pdk_install::sha256_file};
use zams_solve::passive::touchstone64;

const SPEF: &str = r#"*SPEF "IEEE 1481-1998"
*R_UNIT 1 OHM *C_UNIT 1 FF
*NAME_MAP *9 near *2 far *4 tap
*PORTS *9 I *2 O
*D_NET *9 12
*CONN *P *9 I *C -1 0 *P *2 O
*CAP 1 *4 10 2 *9 *2 2
*RES 1 *9 *4 20 2 *4 *2 30 3 *2 0 180
*END
*D_NET *2 2 *CAP 1 *2 *9 2 *END
"#;

const DSPF: &str = ".subckt link far
+ near
*|NET near 12f
*|P (near I)
R1 near tap 20
R2 tap far 30
C1 tap 0 10f
C2 near far 2f
*|NET far 2f
*|P (far O)
R3 far 0 180
.ends
";

fn fields(text: &str) -> BTreeMap<String, &str> {
    let mut result = BTreeMap::new();
    let mut j = Json::new(text, "pdk rc");
    j.object(|key, j| {
        let start = j.rest();
        j.skip_value(32)?;
        result.insert(key.to_owned(), start[..start.len() - j.rest().len()].trim());
        Ok(())
    })
    .unwrap();
    assert!(j.rest().is_empty());
    result
}

const REDUCE: &[&str] = &["--reduce", "out.dspf"];
const ROM: &[&str] = &["--subckt-out", "out.subckt", "--touchstone-out", "out.s2p"];

fn with_ports<'a>(mode: &'a [&str], ports: &'a str) -> Vec<&'a str> {
    [mode, &["--ports", ports]].concat()
}

fn reject(b: &Bench, file: &str, flags: &[&str], code: i32, reason: &str) {
    let input = fs::read(b.0.join(file)).unwrap();
    for path in ["out.dspf", "out.subckt"] {
        fs::write(b.0.join(path), "previous").unwrap();
    }
    let args = [&["pdk", "rc", "--netlist", file, "--json"][..], flags].concat();
    let out = b.run(&args, false);
    let log = String::from_utf8_lossy(&out.stderr);
    assert!(!log.contains("panicked"), "{args:?}: {log}");
    assert_eq!(out.status.code(), Some(code), "{args:?}: {log}");
    let json = String::from_utf8(out.stdout).unwrap();
    let doc = fields(&json);
    assert_eq!(doc["status"], r#""ERROR""#);
    assert_eq!(doc["exit_code"], code.to_string());
    assert_eq!(doc["artifacts"], "[]");
    assert!(doc["diagnostics"].contains(reason), "{json}");
    assert_eq!(fs::read(b.0.join(file)).unwrap(), input);
    assert_eq!(b.text("out.dspf"), "previous");
    assert_eq!(b.text("out.subckt"), "previous");
    assert!(!b.0.join("out.s2p").exists());
}

fn invalid_extraction(b: &Bench, file: &str, text: &str, reason: &str) {
    fs::write(b.0.join(file), text).unwrap();
    reject(b, file, &[], 3, reason);
    for flags in [REDUCE, ROM] {
        reject(b, file, &with_ports(flags, "far,near"), 3, reason);
    }
}

#[test]
fn malformed_spef_cannot_publish_a_valid_prefix() {
    let b = Bench::new();
    for (before, after, reason) in [
        ("*9 2 *END", "*9 2", "missing *END"),
        ("*9 2 *END", "*9 2 *END /*", "unterminated SPEF block"),
        ("*2 0 180", "*2 0", "missing resistance"),
        ("1 *2 *9 2", "1 *2", "missing RC value"),
        ("*4 tap", "*4", "missing mapped name"),
        ("*4 20", "*42 20", "undefined SPEF name"),
        ("*P *2 O", "*P *2 O 1 near far -1", "unexpected"),
        ("*C -1 0", "*C -1", "coordinate"),
        ("*C -1 0", "*D *75", "undefined SPEF name"),
        ("*C -1 0", "*S 1", "invalid SPEF slew"),
        ("*9 I *2 O", "*9 I Near I *2 O", "duplicate SPEF port"),
        ("*P *2 O", "*P *2 O *P FAR B", "duplicate SPEF port"),
    ] {
        invalid_extraction(&b, "bad.spef", &SPEF.replace(before, after), reason);
    }
    // Folding the short used to remove R1 while its DSPF group still held its index.
    invalid_extraction(
        &b,
        "mixed.dspf",
        "*|NET near 0\nR1 near far 10\n*SPEF\n*R_UNIT 1 OHM\n*D_NET near 0 *RES 1 near far 0 *END\n",
        "SPEF",
    );
}

#[test]
fn issue_1607_rounded_numeric_net_total_preserves_complete_cap_lines() {
    let b = Bench::new();
    let deck = "V1 1 0 AC 1\nR1 1 2 1k\nR2 2 0 1k\nR3 3 0 1k\n.ac lin 1 100meg 100meg";
    let ac = ["ac", "case.sp", "--probe", "v(2)"];
    b.deck(&format!("{deck}\nC1 2 0 0.5p\nC2 2 3 0.7301p"));
    let expected = b.ok(&ac);
    b.deck(deck);
    for total in ["1.23", "1.231"] {
        let spef = format!("*C_UNIT 1 PF\n*D_NET 2 {total}\n*CAP\n1 2 0.5\n2 2 3 0.7301\n*END");
        fs::write(b.0.join("caps.spef"), spef).unwrap();
        assert_eq!(
            b.ok(&[&ac[..], &["--parasitics", "caps.spef"]].concat()),
            expected
        );
    }
}

#[test]
fn wrapped_cap_value_is_distinct_from_a_dangling_index() {
    let b = Bench::new();
    let cards = |suffix: &str| SPEF.replace("1 *4 10 2 *9 *2 2", suffix);
    for bad in [
        "1 tap 12\n2",
        "1 tap -1\n2",
        "1 tap -1\n2 1 far 2",
        "1 tap NaN\n2 1 far 2",
    ] {
        invalid_extraction(&b, "bad.spef", &cards(bad), "invalid SPEF CAP records");
    }
    // Node 10 and a wrapped 12 fF coupling, with exact and rounded totals.
    for total in ["12", "12.00001"] {
        let deck = cards("1 tap 10\n12").replace("*9 12", &format!("*9 {total}"));
        fs::write(b.0.join("ok.spef"), deck).unwrap();
        let report = b.ok(&["pdk", "rc", "--netlist", "ok.spef"]);
        assert_eq!(report.trim(), "nodes=5 resistors=3 capacitors=2");
    }
}

#[test]
fn invalid_values_fail_in_inspection_reduction_and_export() {
    let b = Bench::new();
    for (from, to) in [
        ("*4 20", "*4 -1"),
        ("*4 20", "*4 NaN"),
        ("*4 10", "*4 -1"),
        ("*9 2 *END", "*9 -1 *END"),
        ("*9 2 *END", "*9 1:2:NaN *END"),
        ("*9 12", "*9 -1"),
        ("*C -1 0", "*L NaN"),
    ] {
        invalid_extraction(
            &b,
            "bad.spef",
            &SPEF.replace(from, to),
            "invalid parasitic RC value",
        );
    }
    for (from, to, reason) in [
        ("tap 20", "tap 0", "invalid parasitic RC value"),
        (
            "R1 near tap 20",
            "R__zams_short_x near tap 0",
            "invalid parasitic RC value",
        ),
        ("tap 20", "tap -1", "invalid parasitic RC value"),
        ("tap 20", "tap NaN", "non-finite scalar"),
        ("0 10f", "0 -1f", "invalid parasitic RC value"),
        ("0 10f", "0 NaN", "non-finite scalar"),
        ("0 10f", "0 1e-999", "invalid parasitic RC value"),
        ("near 12f", "near -1f", "invalid parasitic RC value"),
        ("near 12f", "near NaN", "non-finite scalar"),
        ("+ near", "+ near FAR", "duplicate DSPF"),
        ("+ near", "+ near 0 GnD", "duplicate DSPF"),
        ("*|P (far O)", "*|P (far O)\n*|P (FAR B)", "duplicate DSPF"),
    ] {
        invalid_extraction(&b, "bad.dspf", &DSPF.replace(from, to), reason);
    }
}

#[test]
fn port_identity_and_floating_interiors_are_checked_before_export() {
    let b = Bench::new();
    fs::write(b.0.join("link.dspf"), DSPF).unwrap();
    for flags in [REDUCE, ROM] {
        for (ports, code, reason) in [
            ("near, NEAR", 3, "duplicate"),
            ("near,missing", 3, "unknown"),
            ("near,", 2, "--ports"),
        ] {
            reject(&b, "link.dspf", &with_ports(flags, ports), code, reason);
        }
    }
    for (extra, ports, reason) in [
        ("Rf x y 1\nCf x near 1p", "near,far", "interior"),
        ("Cf x near 1p", "near,far", "interior"),
        ("", "near,GnD", "ground"),
    ] {
        b.deck(&format!(
            "{extra}\nR1 near tap 20\nR2 tap far 30\nC1 tap 0 1p"
        ));
        reject(&b, "case.sp", &with_ports(ROM, ports), 3, reason);
    }
}

#[test]
fn rom_distinguishes_spice_titles_from_truncated_devices() {
    let b = Bench::new();
    let deck = "R1 near tap 20\nR2 tap far 30\nC1 tap 0 1p\n.end\n";
    let flags = with_ports(ROM, "far,near");
    for card in ["Rbroken near tap", "Cbroken tap 0"] {
        fs::write(b.0.join("case.sp"), format!("{card}\n{deck}")).unwrap();
        reject(&b, "case.sp", &flags, 3, "missing RC value");
    }
    let run = |title| {
        fs::write(b.0.join("case.sp"), format!("{title}\n{deck}")).unwrap();
        let args = ["pdk", "rc", "--netlist", "case.sp", "--json"];
        b.ok(&[&args[..], &flags].concat())
    };
    assert_eq!(run("RC bus model"), run("* RC bus model"));
}

#[test]
fn reduced_extraction_cannot_share_a_new_json_destination() {
    let b = Bench::new();
    fs::write(b.0.join("link.dspf"), DSPF).unwrap();
    reject(
        &b,
        "link.dspf",
        &["--reduce", "same.json", "-o", "./same.json"],
        2,
        "overwrite",
    );
    assert!(!b.0.join("same.json").exists());
}

#[test]
fn spef_short_preserves_both_terminals_but_cannot_supply_two_rom_ports() {
    let b = Bench::new();
    let line = SPEF.replace("*RES 1", "*RES 4 alias *9 0 1");
    fs::write(b.0.join("line.spef"), line).unwrap();
    let args = [
        "pdk",
        "rc",
        "--netlist",
        "line.spef",
        "--ports",
        "near,alias",
    ];
    let err = b.error(&[&args[..], ROM].concat());
    assert!(err.contains("duplicate electrical port"), "{err}");
    assert!(!b.0.join("out.subckt").exists());
    assert!(!b.0.join("out.s2p").exists());
    b.ok(&[&args[..], REDUCE, &["--rtol", "0"]].concat());
    let dspf = b.text("out.dspf");
    assert!(dspf.starts_with(".subckt extracted\n+ near far alias\n"));
    assert!(dspf.contains("R__zams_short_0 alias near 0\n"));
}

#[test]
fn ticer_and_rom_outputs_are_byte_identical_at_one_and_four_threads() {
    for (file, deck, formals) in [
        ("link.spef", SPEF, "+ near far"),
        ("link.dspf", DSPF, "+ far near"),
    ] {
        // The certificate includes absolute artifact paths. Keep the output
        // directory fixed so the worker count is the only changing input.
        let b = Bench::new();
        fs::write(b.0.join(file), deck).unwrap();
        let run = |threads| {
            let args = [
                "pdk",
                "rc",
                "--netlist",
                file,
                "--ports",
                "far,near",
                "--threads",
                threads,
                "--json",
                "-o",
                "result.json",
            ];
            let rc = b.ok(&[&args[..], REDUCE].concat());
            assert_eq!(rc, b.text("result.json"));
            assert!(
                fields(&rc)["summary"].contains("eliminated=1 resistors=2 capacitors=2 mode=ticer")
            );
            let reduced = b.text("out.dspf");
            assert_eq!(reduced.lines().nth(1), Some(formals));

            let rom = b.ok(&[&args[..], ROM].concat());
            assert_eq!(rom, b.text("result.json"));
            let doc = fields(&rom);
            assert_eq!(doc["status"], r#""PASS""#);
            let summary = fields(doc["summary"]);
            assert_eq!(summary["ports"], r#"["far","near"]"#);
            assert_eq!(summary["passive"], "true");
            assert_eq!(summary["reciprocal"], "true");
            assert_eq!(summary["order"], "1");
            assert!(summary["relative_bound"].parse::<f64>().unwrap() <= 1e-4);
            for (key, file) in [
                ("subckt_sha256", "out.subckt"),
                ("touchstone_sha256", "out.s2p"),
            ] {
                assert_eq!(
                    summary[key].trim_matches('"'),
                    sha256_file(&b.0.join(file)).unwrap()
                );
            }
            let spice = b.text("out.subckt");
            assert!(spice.starts_with(".subckt rc_rom p1 p2\n"));
            // At DC the 50-ohm line is shunted by 180 ohms at far only.
            // Its two reflection coefficients distinguish the actual pin order.
            let snp = b.text("out.s2p");
            let data = touchstone64::parse_touchstone(&snp, Some(2)).unwrap();
            let dc = &data.samples()[0];
            assert_eq!(dc.freq_hz, 0.);
            assert!((dc.s[0].re - 0.125).abs() < 1e-12);
            assert!((dc.s[3].re - 0.28125).abs() < 1e-12);
            (rc, reduced, rom, spice, snp)
        };
        assert_eq!(run("1"), run("4"), "{file}");
    }
}

#[test]
fn ticer_parallel_blocks_preserve_reduction_and_replay_bytes() {
    let b = Bench::new();
    // Span at least four 1024-node blocks, including approximate RC pivots.
    let mut deck = String::from(".subckt fan far near\n");
    for i in 0..4096 {
        writeln!(deck, "Ra{i} near x{i} 1\nRb{i} x{i} far 1\nC{i} x{i} 0 1f").unwrap();
    }
    deck.push_str(".ends\n");
    fs::write(b.0.join("fan.dspf"), deck).unwrap();
    let run = |threads, path| {
        let report = b.ok(&[
            "pdk",
            "rc",
            "--netlist",
            "fan.dspf",
            "--reduce",
            path,
            "--threads",
            threads,
            "--json",
        ]);
        assert!(report.contains("eliminated=4096 "), "{report}");
        (report, fs::read(b.0.join(path)).unwrap())
    };
    let serial = run("1", "one.dspf");
    let parallel = run("4", "four.dspf");
    assert_eq!(serial.0, parallel.0.replace("four.dspf", "one.dspf"));
    assert!(
        serial.1 == parallel.1,
        "TICER output changed with worker count"
    );
}
