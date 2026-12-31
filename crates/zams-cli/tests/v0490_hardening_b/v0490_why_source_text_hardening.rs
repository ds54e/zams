//! Physical source locations, input refusals and convergence report parity.

use crate::wave_a::{
    json::{parse, Json},
    Bench,
};
use std::{fs, io::ErrorKind};
use zams_cli::source_text::{
    read_bounded_regular_file, read_input_text, SourceText, MAX_CONFIG_BYTES, MAX_SOURCE_BYTES,
};

fn run(b: &Bench, args: &[&str], code: i32) -> (String, String) {
    let result = b.run(args, code);
    let out = String::from_utf8(result.stdout).unwrap();
    let err = String::from_utf8(result.stderr).unwrap();
    assert!(
        !err.contains("panicked") && !out.contains("\"INTERNAL\""),
        "{err}{out}"
    );
    if args.contains(&"--json") {
        let doc = parse(&out);
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["exit_code"].number(), f64::from(code));
        if code != 0 {
            assert_eq!(doc["status"].string(), "ERROR");
            assert!(!doc["diagnostics"].array().is_empty());
        }
    }
    (out, err)
}

fn convergence(b: &Bench, code: i32) -> Json {
    let solve = |threads, json| {
        let mut args = vec!["why", "convergence", "case.sp", "--threads", threads];
        if json {
            args.push("--json");
        }
        run(b, &args, code)
    };
    assert_eq!(solve("1", false), solve("4", false));
    let one = solve("1", true);
    assert_eq!(one, solve("1", true));
    let four = solve("4", true);
    let doc = parse(&one.0);
    assert_eq!(doc["provenance"]["threads"].number(), 1.);
    assert_eq!(parse(&four.0)["provenance"]["threads"].number(), 4.);
    // The result contract records the requested worker count. Compare all
    // other bytes, including key order, whitespace, and the full stderr.
    assert_eq!(one.0, four.0.replacen("\"threads\":4", "\"threads\":1", 1));
    assert_eq!(one.1, four.1);
    doc
}

#[test]
fn issue_1588_live_uic_skips_initial_dc_but_explicit_initial_dc_checks_clamps() {
    let b = Bench::new();
    let tank = "LC tank\nC1 o 0 1n\nL1 o 0 1u\nR1 o 0 10k\n.ic v(o)=2\n.tran 1n 1u uic\n.end";
    b.put("case.sp", tank);
    let live = ["why", "--live", "case.sp"];
    assert!(run(&b, &live, 0)
        .0
        .contains("Live Transient solve completed."));
    assert!(run(&b, &["why", "convergence", "case.sp"], 0)
        .0
        .contains("Solve converged."));
    let conflict = "ideal constraint conflict (0 = 2)";
    let initial = ["why", "--live", "case.sp", "--analysis", "initial-dc"];
    assert!(run(&b, &initial, 4).1.contains(conflict));
    b.put("case.sp", &tank.replace(" uic", ""));
    assert!(run(&b, &live, 4).1.contains(conflict));
}

#[test]
fn snapshots_and_streams_agree_on_physical_records_and_raw_lengths() {
    let b = Bench::new();
    let path = b.0.join("raw.sp");
    // Put CR and LF on opposite sides of an 8 KiB buffer boundary.
    let first = format!("\u{feff}{}🧪\r\n", "a".repeat(8192 - 8));
    let raw = format!("{first}β\r\r\n\u{feff}Ω\n終");
    fs::write(&path, &raw).unwrap();
    let source = || SourceText::load(&path).unwrap();
    let limit = raw.len() as u64;
    assert_eq!(source().bytes().unwrap(), raw.as_bytes());
    assert_eq!(source().bytes_limited(limit).unwrap(), raw.as_bytes());
    assert!(source().bytes_limited(limit - 1).is_err());
    let mut disk = source();
    let mut memory = SourceText::from_bytes(raw.as_bytes());
    let mut text = String::new();
    let mut line = String::from("stale");
    for (len, expected) in [
        (first.len(), first.strip_prefix('\u{feff}').unwrap()),
        (3, "β\n"),
        (2, "\r\n"),
        (6, "\u{feff}Ω\n"),
        (3, "終"),
        (0, ""),
    ] {
        assert_eq!(disk.read_line(&mut line, len as u64).unwrap(), len);
        assert_eq!(line, expected);
        text.push_str(&line);
        assert_eq!(memory.read_line(&mut line, u64::MAX).unwrap(), len);
        assert_eq!(line, expected);
    }
    assert_eq!(source().text().unwrap(), text);
    for limit in [0, 1, 2, 4, 6, 8] {
        let mut reader = SourceText::from_bytes("\u{feff}🧪\r\n".as_bytes());
        assert!(reader.read_line(&mut line, limit).is_err());
        assert!(line.is_empty());
    }
}

#[test]
fn latin1_comments_decode_in_snapshots_and_streams() {
    let b = Bench::new();
    let path = b.0.join("legacy.inc");
    for (raw, expected) in [
        (
            b"* Mode \xabactiv\xe9\xbb\n".as_slice(),
            "* Mode «activé»\n",
        ),
        (b"* \xfe\xff\n", "* þÿ\n"),
    ] {
        fs::write(&path, raw).unwrap();
        let source = || SourceText::load(&path).unwrap();
        assert_eq!(source().bytes().unwrap(), raw);
        assert_eq!(source().text().unwrap(), expected);
        let mut line = String::new();
        assert_eq!(
            source().read_line(&mut line, raw.len() as u64).unwrap(),
            raw.len()
        );
        assert_eq!(line, expected);
    }
}

#[test]
fn legacy_annotations_leave_utf8_names_intact_and_stream_errors_are_located() {
    let b = Bench::new();
    let path = b.0.join("case.sp");
    let body = "Vµ 网 0 PWL FILE=wave.dat\nRΩ 网 0 1k\n.tran .1n 1n\n.end\n";
    let raw = [
        b"\xef\xbb\xbfcaf\xe9\r* 25\xb0C\r".as_slice(),
        body.as_bytes(),
    ]
    .concat();
    fs::write(&path, &raw).unwrap();
    let source = || SourceText::load(&path).unwrap();
    assert_eq!(source().bytes().unwrap(), raw);
    assert_eq!(source().text().unwrap(), format!("café\n* 25°C\n{body}"));
    let wave = b.0.join("wave.dat");
    fs::write(&wave, b"\xef\xbb\xbf0 0\r1n 1 # 25\xb0C\r").unwrap();
    let args = ["why", "case.sp", "--live", "--json"];
    run(&b, &args, 0);
    for bad in [&b"1n \xff"[..], b"1n 1 # \0"] {
        fs::write(&wave, [b"0 0\r\n\r".as_slice(), bad].concat()).unwrap();
        let (_, err) = run(&b, &args, 3);
        assert!(err.contains("wave.dat:3:"), "{err}");
    }
}

#[test]
fn continued_include_and_unicode_keep_original_sites_for_all_line_endings() {
    let b = Bench::new();
    let mut baseline = None;
    for (bom, eol, tail) in [
        ("", "\n", "\n"),
        ("\u{feff}", "\r\n", ""),
        ("\u{feff}", "\r", "\r"),
    ] {
        let write =
            |path, text: &str| b.put(path, &format!("{bom}{}{tail}", text.replace('\n', eol)));
        write(
            "case.sp",
            "标题 🧪\n* µ comment\nVµ 网 0 1\n.include 故障.inc\n.op\n.end",
        );
        write(
            "故障.inc",
            "* degree °\n\n* 案内\nVfault 网 0\n+ 2 ; Ω\nRΩ 网 0 1k",
        );
        let witness = run(&b, &["why", "case.sp"], 0);
        assert!(witness.0.contains("case.sp:3") && witness.0.contains("故障.inc:4"));
        let live = run(&b, &["why", "case.sp", "--live", "--json"], 4);
        let doc = parse(&live.0);
        let causes = doc["summary"]["causes"].array();
        assert_eq!(causes[0]["node_or_device"].string(), "vµ");
        assert_eq!(causes[1]["location"]["line"].number(), 4.);
        assert_eq!(causes[1]["category"].string(), "voltage_conflict");
        let trace = run(&b, &["why", "convergence", "case.sp", "--json"], 4);
        let reports = (witness, live, trace);
        assert_eq!(baseline.get_or_insert_with(|| reports.clone()), &reports);
    }
    let doc = convergence(&b, 4);
    let rows = doc["summary"]["residuals"].array();
    assert_eq!(rows.len(), 2);
    assert!(rows[0]["ratio"].number() > rows[1]["ratio"].number());
    for (i, (name, file, line)) in [("vfault", "故障.inc", 4.), ("vµ", "case.sp", 3.)]
        .into_iter()
        .enumerate()
    {
        let cause = &doc["summary"]["causes"].array()[i];
        assert_eq!(cause["rank"].number(), (i + 1) as f64);
        assert_eq!(cause["name"].string(), name);
        assert!(cause["file"].string().ends_with(file));
        assert_eq!(cause["line"].number(), line);
        assert_eq!(rows[i]["node"].string(), name);
        assert_eq!(doc["diagnostics"].array()[i]["object"].string(), name);
    }
}

#[test]
fn single_point_diagnostics_keep_analysis_data_sweeps() {
    let b = Bench::new();
    let deck = |card: &str, rows: &str| {
        b.put(
            "case.sp",
            &format!(
                "row-dependent conflict
.param sel=0
V1 in 0 1 ac 1
R1 in out 1k
C1 out 0 1n
.if (sel==1)
V2 in 0 2
.endif
.data cases sel
{rows}
.enddata
{card} sweep data=cases
.end\n"
            ),
        );
    };
    for (card, analysis) in [
        (".tran 10n 1u", "Transient"),
        (".ac dec 1 1 10", "Ac"),
        (".noise v(out) V1 dec 1 1 10", "Noise"),
    ] {
        deck(card, "0\n1");
        for args in [
            &["why", "case.sp", "--live", "--json"][..],
            &["why", "convergence", "case.sp", "--json"],
            &[
                "check",
                "--erc",
                "case.sp",
                "--rules",
                "floating_gate",
                "--json",
            ],
            &[
                "check",
                "--erc",
                "case.sp",
                "--rules",
                "dyn_highz",
                "--json",
            ],
        ] {
            let (out, _) = run(&b, args, 3);
            let doc = parse(&out);
            let diag = &doc["diagnostics"].array()[0];
            assert!(diag["message"].string().contains("single deck point"));
            if args[0] == "why" {
                assert_eq!(diag["object"].string(), ".data");
                assert_eq!(diag["line"].number(), 9.);
            }
        }
        // A single row must bind its parameter and run the actual analysis.
        deck(card, "0");
        let (out, _) = run(&b, &["why", "case.sp", "--live"], 0);
        assert!(out.contains(&format!("Live {analysis} solve completed")));
        deck(card, "1");
        let (_, err) = run(&b, &["why", "case.sp", "--live"], 4);
        assert!(err.contains("ideal constraint conflict"));
    }
    deck(".tran 10n 1u\n.ac dec 1 1 10", "0\n1");
    let (out, _) = run(&b, &["why", "case.sp", "--live", "--analysis", "tran"], 0);
    assert!(out.contains("Live Transient solve completed"));
    let (_, err) = run(
        &b,
        &["check", "--erc", "case.sp", "--rules", "dyn_highz"],
        3,
    );
    assert!(err.contains("single deck point"));
}

#[test]
fn missing_non_regular_and_empty_inputs_cannot_report_success() {
    let b = Bench::new();
    for file in ["missing.sp", "."] {
        let args = ["why", file, "--live", "--json"];
        let first = run(&b, &args, 3);
        assert_eq!(first, run(&b, &args, 3));
        let doc = parse(&first.0);
        assert_eq!(doc["summary"]["status"].string(), "refusal");
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "INPUT");
        let trace = run(&b, &["why", "convergence", file, "--json"], 3);
        assert!(matches!(
            parse(&trace.0)["summary"]["converged"],
            Json::False
        ));
    }
    for text in ["", "\u{feff}", "\r\n", "* only comments\r* 終\r"] {
        b.put("case.sp", text);
        let (_, err) = run(&b, &["why", "case.sp"], 3);
        assert!(err.contains("no circuit elements"));
        let (out, _) = run(&b, &["why", "case.sp", "--live", "--json"], 3);
        assert_eq!(parse(&out)["summary"]["status"].string(), "refusal");
    }
}

#[test]
fn binary_invalid_utf8_and_oversized_sources_are_rejected_before_solving() {
    let b = Bench::new();
    let path = b.0.join("case.sp");
    for raw in [
        &b"\xff\xfet\0"[..],
        b"\xfe\xff\0t",
        b"title\0\nR1 x 0 1k\n",
        b"title\nR1 x 0 1k\n.end\n\x01\x02",
        b"title\nR1 x\xff 0 1k\n",
        b"title\nR1 x\xc3( 0 1k\n",
        b"title\nR1 x 0 1k\n* \x80",
        b"title\nR1 x 0 1k\n* \xe9\x9f\n",
    ] {
        fs::write(&path, raw).unwrap();
        assert_eq!(read_bounded_regular_file(&path, 100).unwrap(), raw);
        assert_eq!(
            read_input_text(&path, 100).unwrap_err().kind(),
            ErrorKind::InvalidData
        );
        let (out, _) = run(&b, &["why", "convergence", "case.sp", "--json"], 3);
        assert!(matches!(parse(&out)["summary"]["converged"], Json::False));
        run(&b, &["why", "case.sp", "--live", "--json"], 3);
    }
    fs::File::create(path)
        .unwrap()
        .set_len(MAX_SOURCE_BYTES + 1)
        .unwrap();
    let (_, error) = run(&b, &["why", "case.sp", "--live", "--json"], 3);
    assert!(error.contains(&format!("exceeds {MAX_SOURCE_BYTES} bytes")));
}

#[test]
fn malformed_kind_reports_a_location_without_panicking_in_convergence() {
    let b = Bench::new();
    for name in ["Ω", "温度", "🧪1"] {
        b.put(
            "case.sp",
            &format!("\u{feff}fixture\r\n* Ω\r{name} x 0 1k\r.end"),
        );
        let (out, err) = run(&b, &["why", "convergence", "case.sp", "--json"], 3);
        assert!(err.contains("case.sp:3:") && err.contains(name), "{err}");
        let doc = parse(&out);
        assert!(matches!(doc["summary"]["converged"], Json::False));
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "INPUT");
    }
    b.put("case.sp", "healthy\nV1 x 0 1\nR1 x 0 1k\n");
    for (key, value) in [
        ("--time", "NaN"),
        ("--time", "1e999"),
        ("--analysis", "bogus"),
        ("--threads", "0"),
    ] {
        let (out, _) = run(
            &b,
            &["why", "convergence", "case.sp", key, value, "--json"],
            2,
        );
        assert_eq!(
            parse(&out)["diagnostics"].array()[0]["code"].string(),
            "USAGE"
        );
    }
    assert!(matches!(
        convergence(&b, 0)["summary"]["converged"],
        Json::True
    ));
}

#[test]
fn tied_newton_residuals_keep_their_order_across_workers() {
    let b = Bench::new();
    b.put(
        "case.sp",
        "equal rows\nBz x 0 V=if(v(x)>0.5,0,1)\nBa y 0 V=if(v(y)>0.5,0,1)\n.op\n.end\n",
    );
    let doc = convergence(&b, 4);
    let s = &doc["summary"];
    let rows = s["residuals"].array();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0]["ratio"].number(), rows[1]["ratio"].number());
    assert!(s["recovery"].array().len() > 1);
    for (i, name) in ["bz", "ba"].into_iter().enumerate() {
        assert_eq!(rows[i]["node"].string(), name);
        assert_eq!(rows[i]["residual"].number(), -0.5);
        assert_eq!(s["causes"].array()[i]["name"].string(), name);
        assert_eq!(s["discontinuities"].array()[i]["kind"].string(), "jump");
    }
}

#[test]
fn overflowing_residuals_are_json_null_in_trace_and_ranked_rows() {
    let b = Bench::new();
    b.put(
        "case.sp",
        "overflow\nI1 0 a 1e308\nI2 0 a 1e308\nR1 a 0 1\n.op\n.end\n",
    );
    let doc = convergence(&b, 4);
    let s = &doc["summary"];
    assert!(matches!(s["converged"], Json::False));
    for row in [
        &s["residuals"].array()[0],
        &s["recovery"].array()[0]["worst"],
    ] {
        assert_eq!(row["node"].string(), "a");
        assert!(matches!(row["residual"], Json::Null));
        assert!(matches!(row["ratio"], Json::Null));
    }
}

#[test]
fn driver_is_bounded_and_reports_physical_lines_and_unreadable_paths() {
    let b = Bench::new();
    b.put("case.sp", "driver\nV1 x 0 0\nR1 x 0 1k\n.end\n");
    let args = [
        "why",
        "case.sp",
        "--driver-vams",
        "driver.vams",
        "--module",
        "drive",
    ];
    let live = [&args[..], &["--live", "--json"]].concat();
    let path = b.0.join("driver.vams");
    let failure = || {
        let (out, err) = run(&b, &live, 3);
        assert!(err.contains("driver.vams"), "{err}");
        let doc = parse(&out);
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "INPUT");
        assert_eq!(doc["summary"]["status"].string(), "refusal");
        let cause = &doc["summary"]["causes"].array()[0];
        assert_eq!(cause["location"]["file"].string(), "driver.vams");
        err
    };
    failure();
    fs::write(&path, b"// \xff\n").unwrap();
    assert!(failure().contains("UTF-8"));
    fs::File::create(&path)
        .unwrap()
        .set_len(MAX_CONFIG_BYTES + 1)
        .unwrap();
    assert!(failure().contains(&format!("exceeds {MAX_CONFIG_BYTES} bytes")));
    let src =
        "// 混合\nmodule drive(output electrical x);\nanalog V(x) <+ transition(1);\nendmodule\n";
    b.put("driver.vams", src);
    let baseline = run(&b, &args, 0);
    assert!(baseline.0.contains("driver.vams:3"));
    b.put(
        "driver.vams",
        &format!("\u{feff}{}", src.replace('\n', "\r")),
    );
    assert_eq!(baseline, run(&b, &args, 0));
}
