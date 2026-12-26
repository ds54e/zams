//! Exercise the public readers and writers, including publication on error.
#![forbid(unsafe_code)]

#[path = "support/cold_cli.rs"]
mod cold_cli;
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use std::fs;

const TWO: &str = "10 0 0 .5 0 .25 0 0 0";
const V2: &str = "[Version] 2.1
# MHz S RI R 50
[Number of Ports] 2
[Two-Port Data Order] 12_21
[Number of Frequencies] 1
[Reference] 50 50
[Network Data]
10 0 0 .25 0 .5 0 0 0
[End]";

fn reject(b: &Bench, name: &str, data: &str, reason: &str) {
    fs::write(b.0.join(name), data).unwrap();
    fs::write(b.0.join("response.csv"), "previous").unwrap();
    let result = b
        .command(&["sp", "step", name, "--stop", "4n", "--out", "response.csv"])
        .output()
        .unwrap();
    let error = String::from_utf8(result.stderr).unwrap();
    assert_eq!(
        result.status.code(),
        Some(3),
        "{name} {data:.200}: {error:.200}"
    );
    assert!(error.contains(reason) && error.len() < 1024, "{error:.200}");
    assert!(result.stdout.is_empty());
    assert_eq!(b.text("response.csv"), "previous");
}

#[test]
fn incomplete_records_and_bad_frequencies_never_publish() {
    let b = Bench::new();
    for (name, width) in [("bad.s2p", 9), ("bad.s4p", 33)] {
        for fields in 1..width {
            let data = format!("# Hz S RI\n1{}", " 0".repeat(fields - 1));
            reject(&b, name, &data, "incomplete");
        }
    }
    for (row, reason) in [
        ("11 0 0 0 0", "incomplete"),
        ("11 0 0 0\n0 0 0 0", "incomplete"),
        ("11 0 0 0 0 0 0 0 0 0", "too many"),
        ("10 0 0 0 0 0 0 0 0", "strictly increasing"),
        ("9 0 0 0 0 0 0 0 0", "strictly increasing"),
        ("11 0 0 NaN 0 0 0 0 0", "non-finite"),
        ("11 0 0 0 0 0 0 0 -inf", "non-finite"),
    ] {
        reject(&b, "bad.s2p", &format!("# Hz S RI\n{TWO}\n{row}"), reason);
    }
    for (hz, reason) in [
        ("-1", "nonnegative"),
        ("1e308", "finite"),
        ("NaN", "non-finite"),
        ("inf", "non-finite"),
        ("-1e-500", "underflow"),
    ] {
        let row = format!("{hz} 0 0 .5 0 0 0 0 0");
        reject(&b, "bad.s2p", &format!("# GHz S RI\n{row}"), reason);
        reject(
            &b,
            "bad.s2p",
            &V2.replace("10 0 0 .25 0 .5 0 0 0", &row),
            reason,
        );
    }
}

#[test]
fn malformed_options_counts_and_section_boundaries() {
    let b = Bench::new();
    for (options, reason) in [
        ("Hz S RI", "option line"),
        ("# Hz Hz", "repeated"),
        ("# S Z", "repeated"),
        ("# RI MA", "repeated"),
        ("# Hz S ABC", "unsupported"),
        ("# R", "missing reference"),
        ("# R 50 R 25", "repeated"),
        ("# R 50 75 20", "one reference"),
        ("# R 50 75 RI", "must end"),
    ] {
        reject(&b, "bad.s2p", &format!("{options}\n{TWO}"), reason);
    }
    for (r, reason) in [
        ("0", "invalid reference"),
        ("-5", "invalid reference"),
        ("1e-320", "invalid reference"),
        ("NaN", "non-finite"),
        ("Inf", "non-finite"),
    ] {
        reject(&b, "bad.s2p", &format!("# Hz S RI R {r}\n{TWO}"), reason);
        reject(
            &b,
            "bad.s2p",
            &V2.replace("50 50", &format!("50 {r}")),
            reason,
        );
    }
    for (from, to, reason) in [
        ("Ports] 2", "Ports] 65", "must match"),
        ("Ports] 2", "Ports] 999999999999999999999", "too large"),
        ("Frequencies] 1", "Frequencies] 4000001", "16,000,000"),
        ("Frequencies] 1", "Frequencies] 2", "frequency count"),
        ("[End]", "11 0 0 0 0 0 0 0 0\n[End]", "frequency count"),
        ("[End]", "[Noise Data]\n1 1 0 0 0\n[End]", "frequency count"),
        ("50 50", "50", "incomplete"),
        ("R 50", "R 50 75", "unsupported"),
        ("[End]", "", "missing [End]"),
        ("[End]", "[End]\n# Hz S RI", "after [End]"),
        ("[End]", "[End]\n0", "after [End]"),
        (".5 0 0 0", ".5 0 0", "incomplete"),
    ] {
        reject(&b, "bad.s2p", &V2.replace(from, to), reason);
    }
    assert!(b
        .error(&["sp", "step", "large.s65p", "--stop", "4n"])
        .contains(".s64p"));
    let triangular = "[Version] 2.0\n#\n[Number of Ports] 64\n[Matrix Format] Lower\n[Number of Frequencies] 3907\n[Network Data]\n[End]";
    reject(&b, "bad.s64p", triangular, "16,000,000");
}

#[test]
fn malformed_long_tokens_do_not_expand_into_file_sized_diagnostics() {
    let b = Bench::new();
    let huge = "測".repeat(8192);
    for (data, reason) in [
        (format!("# {huge}\n{TWO}"), "option"),
        (format!("# Hz S RI\n{huge}"), "invalid number"),
        (V2.replace("[Reference]", &format!("[{huge}]")), "keyword"),
    ] {
        reject(&b, "bad.s2p", &data, reason);
    }
}

fn noise_v2(count: usize, rows: &str) -> String {
    V2.replace(
        "[Reference]",
        &format!("[Number of Noise Frequencies] {count}\n[Reference]"),
    )
    .replace("[End]", &format!("[Noise Data]\n{rows}\n[End]"))
}

#[test]
fn noise_is_checked_even_though_only_the_network_is_fitted() {
    let b = Bench::new();
    for (rows, reason) in [
        ("2 3 .1 -70 0\n2 1 .2 45 4", "noise frequencies"),
        ("2 3 .1 -70 0\n1 1 .2 45 4", "noise frequencies"),
        ("2 3 .1 -70 0\n3 1 .2 45", "noise record"),
        ("2 3 .1 -70 0\n3 1 .2 45 1 4", "noise record"),
        ("2 3 .1 -70 0\n3 NaN .2 45 1", "non-finite"),
        ("-1 3 .1 -70 0", "noise frequencies"),
        ("1 3 -.1 -70 0", "noise"),
        ("1 3 .1 -70 -1", "noise"),
    ] {
        reject(&b, "bad.s2p", &format!("# MHz S RI\n{TWO}\n{rows}"), reason);
        reject(&b, "bad.s2p", &noise_v2(rows.lines().count(), rows), reason);
    }
    reject(
        &b,
        "bad.s2p",
        &noise_v2(1, "11 3 .1 -70 0"),
        "noise frequency",
    );
    reject(
        &b,
        "bad.s2p",
        &noise_v2(2, "1 3 .1 -70 0"),
        "frequency count",
    );
    reject(
        &b,
        "bad.s2p",
        &noise_v2(1, "1 3 .1 -70 0\n2 3 .1 -70 0"),
        "frequency count",
    );
    reject(&b, "bad.s2p", &noise_v2(0, ""), "frequency count");
}

#[test]
fn legacy_and_v2_noise_may_restart_at_the_last_network_frequency() {
    let b = Bench::new();
    let rows = "10 1 0 0 0\n11 2 .3 -90 7";
    for input in [
        format!("# s R 50 MHz ri\n{TWO}\n{rows}"),
        "# Hz S RI\n-0e-500 0 0 .5 0 0 0 0 0\n0e5 2 .3 -90 7".to_owned(),
        noise_v2(2, rows).replace("50 50", "50 ! split\n# ignored\n50"),
        V2.replace("2.1", "2.0")
            .replace("[End]", "[End] ! trailing comment"),
    ] {
        fs::write(b.0.join("valid.s2p"), input).unwrap();
        let csv = b.ok(&["sp", "step", "valid.s2p", "--stop", "4n", "--points", "3"]);
        assert_eq!(csv, "time_s,s2_1_step\n0e0,5e-1\n2e-9,5e-1\n4e-9,5e-1\n");
    }
}

#[test]
fn asymmetric_networks_round_trip_at_one_and_four_workers() {
    let b = Bench::new();
    for n in [2, 4] {
        let input = format!("source.s{n}p");
        let output = format!("export.s{n}p");
        let terminals = (1..=n).map(|p| format!("n{p} 0")).collect::<Vec<_>>();
        let mut deck = String::new();
        for (i, pair) in terminals.iter().enumerate() {
            deck.push_str(&format!("P{} {pair}\n", i + 1));
        }
        b.deck(&format!(
            "{deck}Y1 {} nport file=\"{input}\"\n.sp lin 2 1meg 1g 0",
            terminals.join(" ")
        ));
        // A matched, unilateral network. The four-port has a second,
        // opposite-direction path with a different gain.
        let row = if n == 2 {
            "0 0 .5 0 0 0 0 0"
        } else {
            "0 0 0 0 0 0 0 0\n.5 0 0 0 0 0 0 0\n0 0 0 0 0 0 -.25 0\n0 0 0 0 0 0 0 0"
        };
        let legacy = format!("# MHz S RI R 50\n1 {row}\n1000 {row}");
        let export = |source: &str, threads: &str| {
            fs::write(b.0.join(&input), source).unwrap();
            b.ok(&[
                "sp",
                "--netlist",
                "case.sp",
                "--touchstone",
                &output,
                "--threads",
                threads,
            ]);
            b.text(&output)
        };
        let bytes = export(&legacy, "1");
        assert!(bytes.starts_with("# HZ S RI R 50\n1e6 "));
        assert!(bytes.contains("\n1e9 "));
        assert_eq!(export(&legacy, "4"), bytes);
        assert_eq!(export(&bytes, "4"), bytes);

        let order = if n == 2 {
            "[Two-Port Data Order] 12_21\n"
        } else {
            ""
        };
        let row = if n == 2 { "0 0 0 0 .5 0 0 0" } else { row };
        let v2 = format!("[Version] 2.0\n# kHz S RI\n[Number of Ports] {n}\n{order}[Number of Frequencies] 2\n[Network Data]\n1000 {row} 1e6 {row}\n[End]");
        assert_eq!(export(&v2, "1"), bytes);
        for (entry, expected) in [("2,1", 0.5), ("1,2", 0.), ("3,4", -0.25)]
            .into_iter()
            .take(if n == 2 { 2 } else { 3 })
        {
            let csv = b.ok(&[
                "sp", "step", &output, "--entry", entry, "--stop", "4n", "--points", "3",
            ]);
            let values: Vec<f64> = csv
                .lines()
                .skip(1)
                .map(|s| s.split_once(',').unwrap().1.parse().unwrap())
                .collect();
            assert_eq!(values, [expected; 3]);
        }
    }
}

fn characterize(b: &Bench, spec: &str, threads: &str, code: i32) -> json::Json {
    fs::write(b.0.join("cell.toml"), spec).unwrap();
    fs::write(b.0.join("cell.lib"), "previous").unwrap();
    // Require rejection by the generator even when no validator is installed.
    let result = b
        .command(&[
            "char",
            "--liberty",
            "cell.toml",
            "--out",
            "cell.lib",
            "--format",
            "json",
            "--audit",
            "--threads",
            threads,
        ])
        .env("PATH", &b.0)
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.code(), Some(code), "{spec}: {err}");
    assert!(!err.contains("panicked"), "{err}");
    let report = json::parse(&String::from_utf8(result.stdout).unwrap());
    assert_eq!(
        report["status"].string(),
        if code == 0 { "PASS" } else { "ERROR" }
    );
    if code != 0 {
        assert_eq!(b.text("cell.lib"), "previous");
    }
    report
}

#[test]
fn invalid_axes_and_unquotable_names_leave_the_old_library_in_place() {
    let b = Bench::new();
    for spec in [
        "slews_ps=[NaN]",
        "loads_ff=[inf]",
        "vdd=-inf",
        "derate=NaN",
        "slews_ps=[0]",
        "loads_ff=[-1]",
        "loads_ff=[]",
        "loads_ff=[0,-0]",
        "slews_ps=[10,20,10]",
        "cells=[\"INV\",\"INV\"]",
        "cell=\"INV\\\"\"",
        "netlist=\"case.sp\"\n[macro]\nname=\"bad);\"\nsupplies=[\"vdd:1\"]",
        "netlist=\"case.sp\"\n[macro]\nname=\"Mac\"\nsupplies=[\"vdd:1\"]\npins=[\"a$:input:vdd\"]",
    ] {
        characterize(&b, spec, "1", 3);
    }
}

#[test]
fn distinct_f64_points_that_collapse_in_liberty_are_rejected() {
    let b = Bench::new();
    for spec in [
        "slews_ps=[20.0000001,20]",
        "loads_ff=[5,5.0000001]",
        "loads_ff=[1e-35]",
    ] {
        let report = characterize(&b, spec, "1", 4);
        assert!(report["payload"]["error"].string().contains("Liberty axis"));
    }
}

#[test]
fn failed_measurements_and_overflow_in_published_units_are_rejected() {
    let b = Bench::new();
    let spec = "netlist=\"case.sp\"\nslews_ps=[20]\nloads_ff=[5]";
    let inv = "E1 mid 0 vdd a 1\nRout mid y 1000\nRin a 0 1k";
    let pulse = "I1 vdd 0 pwl(0 0 1p 1e306 500p 1e306 501p 0)";
    for (device, reason) in [
        ("C1 a n 1f\nE2 n 0 a 0 2", "receiver capacitance"),
        ("I1 vdd 0 1e300", "leakage"),
        ("I1 vdd 0 1e299", "cell leakage"),
        (pulse, "energy"),
    ] {
        b.deck(&format!("{inv}\n{device}"));
        let report = characterize(&b, spec, "4", 4);
        let error = report["payload"]["error"].string();
        assert!(error.contains(reason), "{error}");
    }
    // The same pulse overflows the macro energy table after conversion to pJ.
    b.deck(&format!("{inv}\n{pulse}"));
    let macro_spec = format!(
        r#"{spec}
[macro]
name="Mac"
supplies=["vdd:1"]
pins=["a:input:vdd","y:output:vdd"]
states=["0","1"]
arcs=["a:y:0"]"#
    );
    let report = characterize(&b, &macro_spec, "1", 4);
    assert!(report["payload"]["error"].string().contains("energy"));
}

#[test]
fn cancelling_rail_powers_cannot_hide_overflow_or_confuse_identifiers() {
    let b = Bench::new();
    let spec = "netlist=\"case.sp\"\n[macro]\nname=\"NaN\"\nsupplies=[\"vdd:1\",\"inf:1\"]";
    b.deck("I1 vdd inf 1e300");
    let report = characterize(&b, spec, "1", 4);
    assert!(report["payload"]["error"].string().contains("leakage"));
    b.deck("I1 vdd inf 1e-8");
    characterize(&b, spec, "1", 0);
    assert!(b.text("cell.lib").contains("cell (NaN)"));
}

#[test]
fn liberty_tables_round_trip_the_audit_in_sorted_grid_order() {
    let b = Bench::new();
    let spec = "cell=\"INV\"\nslews_ps=[40,20]\nloads_ff=[15,5]";
    let report = characterize(&b, spec, "1", 0);
    let lib = b.text("cell.lib");
    for reordered in [spec, "cell=\"INV\"\nslews_ps=[20,40]\nloads_ff=[5,15]"] {
        characterize(&b, reordered, "4", 0);
        assert!(b.text("cell.lib") == lib, "Liberty bytes changed");
    }
    assert!(lib.contains("index_1 (\"2.00000000000000e-2, 4.00000000000000e-2\");"));
    assert!(lib.contains("index_2 (\"5.00000000000000e-3, 1.50000000000000e-2\");"));
    assert!(lib.contains("pin (y) { direction : output; function : \"!a\";"));
    let samples = report["payload"]["measurements"].array();
    assert_eq!(samples.len(), 8);
    for (i, edge) in ["rise", "fall"].iter().enumerate() {
        for (name, col, unit) in [
            (format!("cell_{edge}"), 3, 1e9),
            (format!("{edge}_transition"), 4, 1e9),
            (format!("{edge}_power"), 5, 1e12),
            (format!("receiver_capacitance1_{edge}"), 9, 1e12),
            (format!("receiver_capacitance2_{edge}"), 10, 1e12),
        ] {
            let body = lib.split_once(&format!(" {name} (")).unwrap().1;
            let table = body
                .split_once("values (")
                .unwrap()
                .1
                .split_once(");")
                .unwrap()
                .0;
            let rows: Vec<_> = table.split('"').skip(1).step_by(2).collect();
            assert_eq!(rows.len(), 2);
            // Receiver tables are keyed by input edge. INV reverses polarity.
            let half = if col >= 9 { 1 - i } else { i };
            for (j, row) in rows.iter().enumerate() {
                let values: Vec<_> = row.split(", ").collect();
                assert_eq!(values.len(), 2);
                for (k, value) in values.iter().enumerate() {
                    let raw = &samples[4 * half + 2 * j + k]["raw"];
                    assert_eq!(*value, format!("{:.14e}", raw.at(col) * unit));
                    assert!(value.parse::<f64>().unwrap().is_finite());
                }
            }
        }
    }
}
