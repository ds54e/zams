//! Exercise the real map and benchmark CLIs. Include the benchmark binary's
//! tests to inject exact clock samples (including zero) and fixed provenance
//! into the private report renderer without depending on wall-clock timings.
#![expect(
    clippy::duplicate_mod,
    reason = "The benchmark binary keeps its JSON and executable test helpers private"
)]

#[allow(dead_code)]
#[path = "../src/bin/zams-bench.rs"]
mod benchmark;
#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;
#[path = "support/wave_a.rs"]
mod wave_a;

use std::process::Command;
use wave_a::{json, Bench};
use zams_cli::pdk_install::{hex, sha256_bytes};

fn map(pins: &str) -> String {
    format!(r#"{{"schema_version":3,"structure":{{"ports":{{"acmi":[{pins}]}}}}}}"#)
}

fn inspect(b: &Bench, src: &str, format: &str, code: i32) -> Vec<u8> {
    b.put("pins.json", src);
    let format_args: &[&str] = match format {
        "json" => &["--json"],
        "table" => &["--format", "table"],
        _ => panic!("unexpected format {format}"),
    };
    let out = b.run(
        &[
            &[
                "cosim",
                "--ie-report",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "pins.json",
                "--digital-backend",
                "icarus",
            ][..],
            format_args,
        ]
        .concat(),
        code,
    );
    if code != 0 {
        if format == "json" {
            let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert!(
                matches!(&doc["summary"],json::Json::Object(o) if o.is_empty()),
                "partial report for {src}"
            );
            assert!(doc["runs"].array().is_empty());
        } else {
            assert!(out.stdout.is_empty(), "partial report for {src}");
        }
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!err.is_empty() && !err.contains("panicked"), "{src}: {err}");
        return out.stderr;
    }
    out.stdout
}

const MIXED: &str = "module dut(input logic a, output wire q, en, input real sample,
    output real drive, inout norton_net n, inout wire pad, output wire [1:0] bus);
    endmodule";

#[test]
fn acmi_rejects_bad_electrical_parameters_before_emitting_any_rows() {
    let b = Bench::new();
    b.put("dut.sv", MIXED);
    for field in [
        r#""rhi":0"#,
        r#""rlo":-1"#,
        r#""rz":1e-320"#,
        r#""rz":"NaN""#,
        r#""r_on":NaN"#,
        r#""r_off":1e999"#,
        r#""pull_up_ohm":0"#,
        r#""low_ratio":-0.01"#,
        r#""high_ratio":1.01"#,
        r#""low_ratio":0.5,"high_ratio":0.5"#,
        r#""low_ratio":-1e-500"#,
        r#""min_span_v":-1"#,
        r#""ref_node":"  ","vdiff_low":-1,"vdiff_high":1"#,
        r#""ref_node":"ref","vdiff_low":1,"vdiff_high":0"#,
        r#""ref_node":"ref","vdiff_low":0,"vdiff_high":1e999"#,
        r#""tr_ps":-1"#,
        r#""trise_ps":1e-315"#,
        r#""tfall_ps":-1e-500"#,
        r#""tx_ps":1e999"#,
        r#""tx_x_ps":"inf""#,
        r#""t_rise":-1"#,
        r#""t_fall":-1e999"#,
    ] {
        let pins = format!(r#"{{"port":"q","node":"q"}},{{"port":"a","node":"a",{field}}}"#);
        inspect(&b, &map(&pins), "json", 3);
    }
    for value in ["0", "-2", "1e-320", "1e999", "NaN", r#""inf""#] {
        let pin = format!(r#"{{"port":"drive","node":"q","r_ohm":{value}}}"#);
        inspect(&b, &map(&pin), "table", 3);
    }
}

#[test]
fn acmi_rejects_missing_duplicate_and_misdirected_bindings() {
    let b = Bench::new();
    b.put("dut.sv", MIXED);
    for pin in [
        "",
        r#"{"node":"a"}"#,
        r#"{"port":"a"}"#,
        r#"{"port":"a","node":" "}"#,
        r#"{"port":"bus","nodes":[]}"#,
        r#"{"port":"bus","nodes":["q",""]}"#,
        r#"{"port":"bus","node":"a"}"#,
        r#"{"port":"a","node":"a","nodes":["a"]}"#,
        r#"{"port":"a","port":"q","node":"a"}"#,
        r#"{"port":"missing","node":"a"}"#,
        r#"{"port":"u..a","node":"a"}"#,
        r#"{"port":"a","node":"a"},{"port":"a","node":"q"}"#,
        r#"{"port":"q","node":"q"},{"out":"q","oe":"en","in":"a","node":"p"}"#,
        r#"{"out":"q","oe":"en","node":"q"}"#,
        r#"{"out":"q","oe":"q","in":"a","node":"p"}"#,
        r#"{"out":"a","oe":"en","in":"q","node":"p"}"#,
        r#"{"out":"q","oe":"sample","in":"a","node":"p"}"#,
        r#"{"port":"pad","node":"q","oe_polarity":"low"}"#,
        r#"{"port":"a","node":"a","direction":"output"}"#,
        r#"{"port":"a","node":"a","mode":"real"}"#,
        r#"{"port":"sample","node":"a","r_ohm":10}"#,
        r#"{"port":"drive","node":"q","tr_ps":5}"#,
        r#"{"port":"q","node":"q","r_ohm":50}"#,
    ] {
        inspect(&b, &map(pin), "json", 3);
    }
    let cross = r#"{"schema_version":3,"structure":{"ports":{
        "acmi":[{"port":"q","node":"q"}],"d2a":[{"port":"q","node":"other"}]}}}"#;
    let err = inspect(&b, cross, "json", 3);
    assert!(String::from_utf8_lossy(&err).contains("duplicate SV port"));
}

#[test]
fn norton_rails_cannot_mask_logic_fields_in_either_key_order() {
    let b = Bench::new();
    b.put("dut.sv", MIXED);
    let pin = |fields: &str| {
        map(&format!(r#"{{"port":"n","node":"p",{fields}}}"#)).replace(
            r#""ports":"#,
            r#""bindings":{"open":["a","sample"]},"ports":"#,
        )
    };
    let rails = r#""vdd":"dd","vss":"0""#;
    let valid = inspect(&b, &pin(rails), "json", 0);
    assert_eq!(
        json::parse(std::str::from_utf8(&valid).unwrap())["summary"]["boundaries"].array()[0]
            ["kind"]
            .string(),
        "N2E"
    );
    for extra in [
        r#""tr_ps":3"#,
        r#""rhi":30"#,
        r#""connectmodule":"missing""#,
        r#""c_pad_f":1e-12"#,
    ] {
        let before = inspect(&b, &pin(&format!("{extra},{rails}")), "json", 3);
        let after = inspect(&b, &pin(&format!("{rails},{extra}")), "json", 3);
        assert_eq!(before, after);
        assert!(String::from_utf8_lossy(&before).contains("logic field"));
    }
}

const PINS: &str = r#"{"port":"a","node":"a","tx_ps":0,"low_ratio":0.2,"high_ratio":0.8},
    {"port":"q","node":"q","rz":"inf","r_on":51,"tr_ps":1}"#;

#[test]
fn acmi_preserves_release_bytes_and_direction_order() {
    let b = Bench::new();
    let reordered = r#"{"r_on":51,"rz":"inf","node":"q","tr_ps":1,"port":"q"},
        {"high_ratio":0.8,"port":"a","low_ratio":0.2,"tx_ps":0e-500,"node":"a"}"#;
    // Full stdout digests captured from 405dff43, including the final newline.
    for (format, digest) in [
        (
            "json",
            "6a7807cccd2350fa59460be17bb1584ec0b02cd518675c2c0fe6017ad7681199",
        ),
        (
            "table",
            "df8f74a7aff1e0c9a8368d7c3aee566b095837707c496996c554dd9709053917",
        ),
    ] {
        let expected = inspect(&b, &map(PINS), format, 0);
        assert_eq!(hex(&sha256_bytes(&wave_a::ie_bytes(&expected))), digest);
        assert_eq!(inspect(&b, &map(reordered), format, 0), expected);
    }
}

#[test]
fn acmi_one_and_four_threads_are_byte_identical() {
    let run = |pins: &str, threads| {
        let b = Bench::new();
        b.put(
            "aux.sp",
            "Auxiliary\nVdd vdd 0 1\nR1 q 0 1k\n.tran 1p 20p\n.end\n",
        );
        b.put("pins.json", pins);
        let out = b.run(
            &[
                "cosim",
                "d.sp",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "pins.json",
                "--digital-backend",
                "icarus",
                "--wave-grid",
                "uniform",
                "--threads",
                threads,
            ],
            0,
        );
        let events = b.read("cosim.events");
        let wave = b.read("cosim.zwf");
        assert!(!events.is_empty() && !wave.is_empty());
        (out.stdout, out.stderr, events, wave)
    };
    // The second map sends the receiver's transitions to a separate deck.
    let two_islands = r#"{"schema_version":3,"structure":{
        "islands":{"aux":"aux.sp"},"ports":{"acmi":[
        {"port":"a","node":"a","low_ratio":0.2,"high_ratio":0.8},
        {"port":"q","island":"aux","node":"q","rz":"inf","r_on":51,"tr_ps":1}
    ]}}}"#;
    for pins in [&map(PINS), two_islands] {
        assert_eq!(run(pins, "1"), run(pins, "4"));
    }
}

#[test]
fn bench_rejects_zero_and_nonfinite_repeat_counts_before_creating_output() {
    let b = Bench::new();
    for count in ["0", "NaN", "inf", "1e999"] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams-bench"))
            .current_dir(&b.0)
            .args(["--out", "report", "--repeats", count])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        assert!(out.stdout.is_empty() && !b.0.join("report").exists());
        assert!(String::from_utf8_lossy(&out.stderr).contains("--repeats"));
    }
}

#[cfg(unix)]
#[test]
fn bench_nonfinite_or_empty_engine_output_keeps_reports_parseable_and_ordered() {
    let b = Bench::new();
    let bin = b.0.join("zams-bench");
    assert!(Command::new("cp")
        .arg(env!("CARGO_BIN_EXE_zams-bench"))
        .arg(&bin)
        .status()
        .unwrap()
        .success());
    let run = |args: &[&str]| {
        Command::new(&bin)
            .current_dir(&b.0)
            .env_clear()
            .env("HOME", &b.0)
            .env("PATH", &b.0)
            .env("TMPDIR", &b.0)
            .args(["--out", "report"])
            .args(args)
            .output()
            .unwrap()
    };
    let mut baseline = None;
    for (sample, diagnostic, format) in [
        ("0,NaN", "non-finite measurement", "json"),
        ("0,inf", "non-finite measurement", "markdown"),
        ("", "empty CSV table", "json"),
    ] {
        let script = format!(
            "#!/bin/sh\n[ \"$1\" = dc ] || exit 1\necho 'source_value,v(out)'\n{}\n",
            if sample.is_empty() {
                String::new()
            } else {
                format!("echo '{sample}'")
            }
        );
        executable::write(&b.0.join("zams"), &script).unwrap();
        let out = run(&["--format", format, "--warmup", "1", "--repeats", "2"]);
        assert_eq!(out.status.code(), Some(1), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
        let data = b.read("report/status.json");
        let md = b.read("report/status.md");
        let times = b.read("report/timings.json");
        assert_eq!(&out.stdout, if format == "json" { &data } else { &md });
        let doc = json::parse(std::str::from_utf8(&data).unwrap());
        assert!(matches!(doc["passed"], json::Json::False));
        assert_eq!(doc["cases"].array()[0]["name"].string(), "zams");
        assert_eq!(doc["cases"].array()[0]["state"].string(), "fail");
        assert!(doc["three_way"]["cases"].array().is_empty());
        assert!(json::parse(std::str::from_utf8(&times).unwrap())
            .array()
            .is_empty());
        let text = std::str::from_utf8(&md).unwrap();
        assert!(text.contains("**FAIL**") && !text.contains("NaN") && !text.contains("inf×"));
        assert!(run(&["--verify"]).status.success());
        let bytes = (data, md, times, b.read("report/status.sha256"));
        assert_eq!(&bytes, baseline.get_or_insert_with(|| bytes.clone()));
    }
}
