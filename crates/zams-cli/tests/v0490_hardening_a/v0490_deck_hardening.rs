//! Exercise both the batch and explicit analysis loaders at the CLI boundary.
#![forbid(unsafe_code)]

use crate::{cold_cli::Bench, json};
use std::fs;

const LOADERS: [&[&str]; 2] = [&["op", "case.sp"], &["case.sp"]];

fn report(b: &Bench, args: &[&str], exit: i32) -> String {
    let run = |threads: &str| {
        let out = b
            .command(args)
            .args(["--threads", threads, "--json"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(exit), "{args:?}: {out:?}");
        let text = String::from_utf8(out.stdout).unwrap();
        let doc = json::parse(&text);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["exit_code"].number(), f64::from(exit));
        assert_eq!(doc["provenance"]["threads"].number().to_string(), threads);
        if exit == 3 {
            assert_eq!(doc["status"].string(), "ERROR");
            assert!(doc["runs"].array().is_empty(), "{text}");
            assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "INPUT");
        }
        // The worker count is the only intentional difference in provenance.
        let text = text.replacen(r#""threads":4}"#, r#""threads":1}"#, 1);
        (text, String::from_utf8(out.stderr).unwrap())
    };
    let serial = run("1");
    assert_eq!(serial, run("4"), "{args:?}");
    serial.0
}

fn reject(b: &Bench, fragments: &[&str]) {
    for args in LOADERS {
        let text = report(b, args, 3);
        let doc = json::parse(&text);
        let message = doc["diagnostics"].array()[0]["message"].string();
        for fragment in fragments {
            assert!(
                message.contains(fragment),
                "missing {fragment:?} in {message}"
            );
        }
    }
}

#[test]
fn element_sweeps_accept_punctuation_without_relaxing_parameter_names() {
    let b = Bench::new();
    for suffix in [
        "<0>", "[3]", "/1", "-6", ":3", "#3", "$3", "!3", "@3", "+3", ".a", "~1", "é1",
    ] {
        let body = format!("V1{suffix} in 0 2\nR1{suffix} in out 1k\nR2 out 0 1k\n.op");
        for (axis, values, expected) in [
            (".step R1", "1k 3k 2k", "1000,1\n3000,0.5\n"),
            (".dc R1", "1k 3k 2k", "1000,1\n3000,0.5\n"),
            (".step V1", "list 2 4", "2,1\n4,2\n"),
        ] {
            b.deck(&format!("{body}\n{axis}{suffix} {values}"));
            let csv = b.ok(&["dc", "case.sp", "--probe", "v(out)"]);
            assert_eq!(csv.split_once('\n').unwrap().1, expected, "{axis}{suffix}");
        }
    }
    b.deck("V1 in 0 1\nC1<0> in 0 1p\n.step C1<0> list 1p 2p\n.op");
    let doc = json::parse(&b.ok(&["case.sp", "--json"]));
    assert_eq!(
        doc["runs"].array()[1]["coordinates"]["c1<0>"].number(),
        2e-12
    );
    for axis in ["param R1<0>", "Rmissing[1]"] {
        b.deck(&format!("R1<0> out 0 1k\n.step {axis} list 1k 2k\n.op"));
        let out = b.run(&["case.sp"], false);
        assert_eq!(out.status.code(), Some(3));
        assert!(String::from_utf8_lossy(&out.stderr).contains("case.sp:3:"));
    }
}

#[test]
fn issue_1579_dotted_branch_labels_reach_control_and_wave_query() {
    let b = Bench::new();
    let circuit = "V1.0 in 0 1\nR1 in a.n1 1k\nR2 a.n1 0 1k";
    b.deck(&format!("{circuit}\n.control\nop\nprint i(v1.0)\nprint v1.0#branch\nlet p=-v(in)*i(v1.0)\nprint p\n.endc"));
    let report = json::parse(&b.ok(&["case.sp", "--json"]));
    assert!(report["diagnostics"].array().is_empty());
    let console = report["summary"]["console"].string();
    let values: Vec<f64> = console
        .lines()
        .map(|line| line.split_once(" = ").unwrap().1.parse().unwrap())
        .collect();
    assert_eq!(values, [-0.0005, -0.0005, 0.0005]);

    b.deck(&format!("{circuit}\n.op\n.tran 1u 2u"));
    let op = b.ok(&["op", "case.sp"]);
    assert!(op.lines().next().unwrap().contains("i(v1.0)"), "{op}");
    b.ok(&["case.sp", "-o", "trace.zwf"]);
    let trace = b.ok(&["wave", "query", "trace.zwf", "--probe", "i(v1.0)"]);
    assert_eq!(trace.lines().nth(1), Some("0,-0.0005"));

    b.deck(&format!("{circuit}\n.option savecurrents\n.tran 1u 2u"));
    b.ok(&[
        "sim",
        "case.sp",
        "--probe",
        "v(in)",
        "--wave-out",
        "sim.zwf",
    ]);
    assert_eq!(
        b.ok(&["wave", "query", "sim.zwf", "--probe", "i(v1.0)"]),
        trace
    );

    // A literal dot cannot create an empty path component.
    b.deck("V1..0 in 0 1\nR1 in 0 1k\n.op");
    assert!(b.ok(&["op", "case.sp"]).contains("i(v1%2e%2e0)"));
}

#[test]
fn special_node_names_survive_probes_measurements_and_raw_output() {
    let b = Bench::new();
    for node in [
        "net@6", "n~1", "n&1", "n|1", "n^1", "n*1", "n?1", r"n\1", "é1",
    ] {
        let body = format!("V1 in 0 1\nR1 in {node} 1k\nR2 {node} 0 1k");
        let label = format!("v({node})");
        b.deck(&format!("{body}\n.op"));
        let doc = json::parse(&b.ok(&["case.sp", "--json"]));
        let table = &doc["runs"].array()[0]["table"];
        let col = table["columns"]
            .array()
            .iter()
            .position(|c| c["name"].string() == label)
            .unwrap();
        assert_eq!(table["rows"].array()[0].at(col), 0.5);
        assert_eq!(
            b.ok(&["dc", "case.sp", "--probe", &label]),
            format!("{label}\n0.5\n")
        );
        b.ok(&["-b", "case.sp"]);
        b.ok(&["op", "case.sp", "--raw-out", "op.raw", "--raw-ascii"]);
        assert!(b.text("op.raw").contains(&label));
        b.deck(&format!("{body}\n.dc V1 1 1 1\n.print dc {label}\n.save {label}\n.meas dc half find v(in,{node}) at=1"));
        let doc = json::parse(&b.ok(&["case.sp", "--json"]));
        let dc = &doc["runs"].array()[0];
        assert_eq!(dc["measurements"]["half"].number(), 0.5);
        assert_eq!(dc["table"]["rows"].array()[0].at(1), 0.5);
    }
}

#[test]
fn issue_1580_behavioral_currents_bind_dotted_sources_and_relative_paths() {
    let b = Bench::new();
    let supply = "V1.0 in 0 1\nR1 in 0 1k";
    for device in [
        "B1 y 0 V=1000*i(V1.0)",
        "E1 y 0 VALUE={1000*i(V1.0)}",
        "E1 y 0 vol='1000*i(V1.0)'",
        "E1 y 0 vol='1000*i(v1%2e0)'",
    ] {
        b.deck(&format!("{supply}\n{device}\nR2 y 0 1k\n.op"));
        assert_eq!(b.ok(&["dc", "case.sp", "--probe", "v(y)"]), "v(y)\n-1\n");
    }
    b.deck(&format!(
        ".subckt cell p\n{supply}\nB1 p 0 V=1000*i(V1.0)\n.ends\nX1 y cell\nB2 z 0 V=1000*i(x1.v1%2e0)\n.op"
    ));
    assert_eq!(
        b.ok(&["dc", "case.sp", "--probe", "v(y),v(z)"]),
        "v(y),v(z)\n-1,-1\n"
    );
}

#[test]
fn behavioral_voltages_bind_literal_dots_and_relative_instance_paths() {
    let b = Bench::new();
    let divider = "V1 in 0 1\nR1 in x.y 1k\nR2 x.y 0 1k";
    for (device, expected) in [
        ("B1 q 0 V=2*v(X.Y)", 1.),
        ("E1 q 0 vol='2*v(x.y)'", 1.),
        ("G1 0 q cur='v(x.y)*1m'", 0.5),
        ("R9 in q R='1k+v(x.y)*1k'", 0.4),
    ] {
        for shunt in ["", ".option rshunt=1e12"] {
            b.deck(&format!("{divider}\n{device}\nR3 q 0 1k\n{shunt}\n.op"));
            let csv = b.ok(&["dc", "case.sp", "--probe", "v(q)"]);
            let value: f64 = csv.lines().nth(1).unwrap().parse().unwrap();
            assert!((value - expected).abs() < 1e-8, "{device}: {csv}");
        }
    }
    b.deck(&format!(
        "{divider}
.subckt cell a
R4 a mid 1k
R5 mid 0 1k
.ends
X1 in cell
B1 q 0 V=v(X1.mid)+v(x%2ey)
.dc V1 1 1 1
.meas dc twice find par('2*v(x.y)') at=1
.meas dc total find v(q) at=1"
    ));
    let doc = json::parse(&b.ok(&["case.sp", "--json"]));
    let measures = &doc["runs"].array()[0]["measurements"];
    assert_eq!(measures["twice"].number(), 1.);
    assert_eq!(measures["total"].number(), 1.);
}

#[test]
fn diode_named_dc_clamps_in_batch_transient_and_dc_sweeps() {
    let b = Bench::new();
    for name in ["D1", "Dc", "DC"] {
        let clamp = format!("R1 in out 1k\nR2 out 0 1k\n{name} out 0 1e-14 0.026");
        b.deck(&format!(
            "Vin in 0 PULSE(0 5 0 1n 1n 1u 2u)\n{clamp}\n.tran 10n 500n\n.meas tran vf find v(out) at=400n"
        ));
        let sim = b.run(&["sim", "--netlist", "case.sp"], true);
        for result in [String::from_utf8(sim.stderr).unwrap(), b.ok(&["case.sp"])] {
            let vf: f64 = result.split_once('=').unwrap().1.trim().parse().unwrap();
            assert!((vf - 0.6919595).abs() < 1e-6, "{name}: {result}");
        }
        b.deck(&format!("Vin in 0 5\n{clamp}\n.dc Vin 5 5 1"));
        let result = b.ok(&["dc", "--netlist", "case.sp", "--probe", "v(out)"]);
        let vf: f64 = result.trim().rsplit_once(',').unwrap().1.parse().unwrap();
        assert!((vf - 0.6919595).abs() < 1e-6, "{name}: {result}");
    }
}

#[test]
fn missing_diode_node_reports_the_instance_line_and_preserves_valid_forms() {
    let b = Bench::new();
    let deck = "V1 in 0 6\nR1 in out 1k\nR2 out 0 1k\nD1 out dm\n.model dm D(is=1e-14)\n.op";
    b.deck(deck);
    reject(&b, &["case.sp:5:", "d1", "missing diode node", "dm"]);
    let report = b.command(&["compat", "case.sp"]).output().unwrap();
    assert_eq!(report.status.code(), Some(3));
    let message = String::from_utf8(report.stdout).unwrap();
    assert!(
        message.contains("case.sp:5 unsupported D1 out dm"),
        "{message}"
    );
    assert!(message.contains("both diode terminals"), "{message}");
    for pins in ["out 0", "out 0 dm"] {
        b.deck(&deck.replace("out dm", pins));
        let result = b.ok(&["dc", "--netlist", "case.sp", "--probe", "v(out)"]);
        let vf: f64 = result.lines().nth(1).unwrap().parse().unwrap();
        assert!((vf - 0.69465).abs() < 1e-5, "{pins}: {result}");
    }
}

#[test]
fn direct_and_indirect_includes_report_the_closing_edge() {
    let b = Bench::new();
    b.deck(".INCLUDE './case.sp'\nV1 a 0 1\n.op");
    reject(
        &b,
        &["case.sp:2: cyclic include or .lib: case.sp -> case.sp"],
    );

    b.deck(".inc a.inc\nV1 a 0 1\n.op");
    fs::write(b.0.join("a.inc"), ".include 'b b.inc'").unwrap();
    fs::write(b.0.join("b b.inc"), "* loop\r\n.inc ./a.inc").unwrap();
    reject(
        &b,
        &["b b.inc:2: cyclic include or .lib: a.inc -> b b.inc -> a.inc"],
    );
}

#[test]
fn section_cycles_use_case_insensitive_names_and_keep_intervening_files() {
    let b = Bench::new();
    b.deck(".lib kit.lib TT\nV1 a 0 1\n.op");
    let kit = b.0.join("kit.lib");
    fs::write(&kit, ".lib tt\n.lib ./kit.lib Tt\n.endl").unwrap();
    reject(
        &b,
        &["kit.lib:2: cyclic include or .lib: kit.lib[tt] -> kit.lib[tt]"],
    );

    fs::write(
        &kit,
        ".lib tt\n.inc link.inc\n.endl\n.lib ff\n.lib kit.lib tt\n.endl",
    )
    .unwrap();
    fs::write(b.0.join("link.inc"), ".lib kit.lib FF").unwrap();
    reject(
        &b,
        &[
            "kit.lib:5: cyclic include or .lib:",
            "kit.lib[tt] -> link.inc -> kit.lib[ff] -> kit.lib[tt]",
        ],
    );
}

#[test]
fn inactive_branches_skip_missing_files_and_cycles() {
    let b = Bench::new();
    fs::write(b.0.join("part.inc"), ".if 1\n.inc part.inc\n.endif").unwrap();
    for enabled in [0, 1] {
        b.deck(&format!(
            ".if {enabled}\n.inc part.inc\n.include absent.inc\n.endif\nV1 a 0 1\n.op"
        ));
        if enabled == 0 {
            for args in LOADERS {
                report(&b, args, 0);
            }
        } else {
            reject(
                &b,
                &["part.inc:2: cyclic include or .lib: part.inc -> part.inc"],
            );
        }
    }
}

#[test]
fn deep_acyclic_library_chain_hits_the_depth_limit() {
    let b = Bench::new();
    b.deck(".lib kit.lib c0\nV1 a 0 1\n.op");
    let mut kit = String::new();
    for i in 0..128 {
        kit.push_str(&format!(".lib c{i}\n.lib kit.lib c{}\n.endl\n", i + 1));
    }
    kit.push_str(".lib c128\n.endl");
    fs::write(b.0.join("kit.lib"), kit).unwrap();
    reject(&b, &["include depth exceeds 128", "kit.lib"]);
}

#[test]
fn missing_targets_and_invalid_paths_point_to_the_request() {
    let b = Bench::new();
    b.deck(".lib 'corner kit.lib' TT\nV1 a 0 1\n.op");
    let kit = b.0.join("corner kit.lib");
    for (line, reason) in [
        (
            ".include 'absent file.inc'",
            "cannot open include absent file.inc",
        ),
        (".lib 'missing.lib' ff", "cannot open include missing.lib"),
        (".include ''", "empty include path"),
        (".include 'open.inc", "unterminated quoted file path"),
        (".include 'a.inc'junk", "expected whitespace after quoted"),
        (".include 'a.inc' extra", "invalid .include"),
    ] {
        fs::write(&kit, format!(".lib tt\r\n* card\r\n{line}\r\n.endl")).unwrap();
        reject(&b, &["corner kit.lib:3:", reason]);
    }
    fs::write(&kit, ".lib tt\n.lib 'inner kit.lib' Fast\n.endl").unwrap();
    fs::write(b.0.join("inner kit.lib"), ".lib slow\n.endl Fast").unwrap();
    reject(
        &b,
        &[
            "corner kit.lib:2: missing .lib section Fast",
            "inner kit.lib",
        ],
    );
    b.deck(".include 'inner kit.lib'\nV1 a 0 1\n.op");
    reject(
        &b,
        &[
            "case.sp:2:",
            "only named .lib sections",
            "inner kit.lib",
            "slow",
        ],
    );
}

#[test]
fn malformed_library_boundaries_keep_physical_line_numbers() {
    let b = Bench::new();
    b.deck(".lib kit.lib tt\nV1 a 0 1\n.op");
    for (body, details) in [
        (
            ".lib tt\n.param x=1",
            &["kit.lib:2: unclosed .lib section tt"][..],
        ),
        (".endl tt", &["kit.lib:2: unmatched .endl"]),
        (
            ".lib tt\n\n.endl ss extra",
            &["kit.lib:4: invalid .lib section", "opened at", "kit.lib:2"],
        ),
        (
            ".lib tt\n.endl\n.lib TT\n.endl",
            &[
                "kit.lib:4: duplicate .lib section",
                "first defined at",
                "kit.lib:2",
            ],
        ),
    ] {
        let text = format!("\u{feff}* corners\n{body}").replace('\n', "\r\n");
        fs::write(b.0.join("kit.lib"), text).unwrap();
        reject(&b, details);
    }
}

#[test]
fn nested_quoted_crlf_and_bom_sources_match_inline_sweep_byte_for_byte() {
    let b = Bench::new();
    let dir = b.0.join("Model kits");
    fs::create_dir(&dir).unwrap();
    // Foundry closing labels may differ. Only the opening name selects a section.
    fs::write(
        dir.join("corners.lib"),
        "\u{feff}.lib slow\r\n.include missing.inc\r\n.endl slow\r\n\
         .LIB 'Tt' $ typical\r\n.lib 'base values.lib' BASE\r\n\
         .include \"passive parts.inc\"\r\n.ENDL alternate\r\n",
    )
    .unwrap();
    fs::write(
        dir.join("base values.lib"),
        "\u{feff}.lib Base\r\n.param top=1k $ load\r\n* comment\r\n+ bottom={3*top}\r\n.endl Base",
    )
    .unwrap();
    fs::write(
        dir.join("passive parts.inc"),
        "\u{feff}Rtop in out {top}\r\nRbottom out 0\r\n + {bottom}",
    )
    .unwrap();
    let sweep = ".step param drive list 1 2\n.temp -10 20\n.options tnom=27 reltol=1e-5\n\
                 V1 in 0 {drive+temper/10}\n.print op v(in) v(out)\n.op";
    b.deck(&format!(
        ".param top=1k bottom={{3*top}}\nRtop in out {{top}}\nRbottom out 0 {{bottom}}\n{sweep}"
    ));
    let expected = LOADERS.map(|args| report(&b, args, 0));
    assert!(expected[0].contains(r#""rows":[[1,-10,0,0],[1,20,3,2.25],[2,-10,1,0.75],[2,20,4,3]]"#));
    let folded = sweep
        .replace("-10 20", "-10\n+ 20")
        .replace("27 reltol", "27\n+ reltol");
    let root =
        format!("\u{feff}.lib \"Model kits/corners.lib\" TT\n{folded}\n.end").replace('\n', "\r\n");
    fs::write(b.0.join("case.sp"), root).unwrap();
    assert_eq!(expected, LOADERS.map(|args| report(&b, args, 0)));
}

#[test]
fn sibling_reuse_and_nested_sections_of_the_same_library_are_legal() {
    let b = Bench::new();
    b.deck(".include a.inc\n.include ./a.inc\nV1 a 0 {vdd}\n.op");
    fs::write(b.0.join("a.inc"), ".lib kit.lib typical").unwrap();
    fs::write(
        b.0.join("kit.lib"),
        ".lib typical\n.lib ./kit.lib BASE\n.endl\n.lib base\n.param vdd=2\n.endl",
    )
    .unwrap();
    assert!(report(&b, LOADERS[0], 0).contains(r#""rows":[[2,0]]"#));
}

#[test]
fn invalid_bindings_in_an_include_fail_at_the_card() {
    let b = Bench::new();
    b.deck(".include options.inc\nV1 a 0 1\n.op");
    for (line, reason) in [
        (".param x=", "missing parameter"),
        (".param x={y} y={x}", ".param dependency cycle"),
        (".temp", "at least one temperature"),
        (".temp 25 -273.15", "absolute zero"),
        (".temp NaN", "finite"),
        (".options reltol=", "missing expression"),
        (".options savecurrents=maybe", "expected a boolean"),
    ] {
        fs::write(b.0.join("options.inc"), format!("* settings\n{line}")).unwrap();
        reject(&b, &["options.inc:2:", reason]);
    }
}

#[test]
fn effective_temperatures_must_be_above_absolute_zero() {
    let b = Bench::new();
    b.deck(".param cold=-273.15\n.include temp.inc\nV1 a 0 1\n.op");
    for (key, value) in [("tnom", "-300"), ("tnom", "{cold}"), ("temp", "-300")] {
        fs::write(
            b.0.join("temp.inc"),
            format!("* temperature\n.options {}={value}", key.to_uppercase()),
        )
        .unwrap();
        reject(&b, &["temp.inc:2:", key, "absolute zero"]);
    }
    fs::write(
        b.0.join("temp.inc"),
        ".option tnom=-300 temp=-300\n.options tnom=27\n.temp 25\n.if 0\n.options tnom=-400\n.endif",
    )
    .unwrap();
    for args in LOADERS {
        report(&b, args, 0);
    }
}

#[test]
fn empty_or_inactive_decks_cannot_report_a_successful_solve() {
    let b = Bench::new();
    for raw in [
        "",
        "\u{feff} \r\n\t",
        "title",
        "* title\n* comments\n.end",
        ".op\n.end",
        "title\n.param x=2\n.tran 1n 2n",
        "title\n.if 0\nV1 a 0 1\n.endif\n.op",
        "title\n.subckt cell p\nR1 p 0 1k\n.ends\n.op",
    ] {
        fs::write(b.0.join("case.sp"), raw).unwrap();
        reject(&b, &["no circuit elements"]);
    }
    b.deck("+ orphan\nV1 a 0 1\n.op");
    reject(&b, &["unexpected continuation"]);
    b.deck("V1 a 0 1\n.dc V1 LIST");
    reject(&b, &["case.sp:3:", "at least one .dc list value"]);
}

#[test]
fn ground_only_and_behavioral_elements_are_real_circuits() {
    let b = Bench::new();
    for card in ["R1 0 0 1k", "B1 a 0 v=1"] {
        b.deck(&format!("{card}\n.op"));
        for args in LOADERS {
            report(&b, args, 0);
        }
    }
    b.deck(".param x=10\n.meas tran test param=x\n.tran 1n 2n");
    let doc = json::parse(&report(&b, LOADERS[1], 0));
    assert_eq!(doc["runs"].array()[0]["measurements"]["test"].number(), 10.);
}

#[test]
fn binary_input_is_rejected_without_breaking_legacy_comments() {
    let b = Bench::new();
    for bytes in [&b"\xff\xfe"[..], b"\xfe\xff"] {
        fs::write(b.0.join("case.sp"), bytes).unwrap();
        reject(&b, &["UTF-16"]);
    }
    fs::write(b.0.join("case.sp"), b"\xff\x80\x00\nV1 a 0 1\n.op").unwrap();
    reject(&b, &["title"]);
    b.deck(".include devices.inc\nV1 a 0 1\n.op");
    for (card, reason) in [
        (&b".param x\0=3"[..], "control character"),
        (b".param x\xff=3", "UTF-8"),
        (b".model bad\xff d", "UTF-8"),
    ] {
        fs::write(b.0.join("devices.inc"), card).unwrap();
        reject(&b, &["devices.inc:1:", reason]);
    }
    fs::write(
        b.0.join("case.sp"),
        b"fixture 10\xb5F\n.include devices.inc\n.op",
    )
    .unwrap();
    fs::write(b.0.join("devices.inc"), b"* 25\xb0C\nV1 out 0 1").unwrap();
    for args in LOADERS {
        report(&b, args, 0);
    }
}

#[test]
fn legacy_comments_do_not_relax_utf8_for_spice_node_names() {
    let b = Bench::new();
    for (name, site) in [("case.sp", "case.sp:3:"), ("part.inc", "part.inc:1:")] {
        let header = if name == "case.sp" {
            &b"caf\xe9\r\n* 25\xb0C\r"[..]
        } else {
            b.deck(".include part.inc\n.op");
            b"\xef\xbb\xbf"
        };
        for &marker in b"#!$" {
            let write = |suffix: &[u8]| {
                let mut data = header.to_vec();
                data.extend_from_slice(b"V1 ");
                data.push(marker);
                data.extend_from_slice(suffix);
                data.extend_from_slice(b" 0 1 ; 25\xb0C\r");
                if name == "case.sp" {
                    data.extend_from_slice(b".op\n");
                }
                fs::write(b.0.join(name), data).unwrap();
            };
            write(b"bad\xff");
            reject(&b, &[site, "UTF-8"]);
            write("okÿ".as_bytes());
            assert!(report(&b, LOADERS[0], 0).contains("okÿ"));
        }
    }
}

#[test]
fn malformed_names_are_rejected_after_eager_and_deferred_selection() {
    let b = Bench::new();
    let part = b.0.join("devices.inc");
    for include in [
        ".include devices.inc",
        ".if 1\n.include devices.inc\n.endif",
        ".subckt cell\n.include devices.inc\n.ends\nX1 cell",
    ] {
        b.deck(&format!("{include}\n.op"));
        for (bytes, line, reason) in [
            (&b"V1 out\0 0 1"[..], "devices.inc:1:", "control character"),
            (b"B1 out\0 0 v=1", "devices.inc:1:", "control character"),
            (b"V1 out\xff 0 1", "devices.inc:1:", "UTF-8"),
            (
                b"R1 a 0 1k\nR2 b\xff 0 1k\nR3 c 0 1k",
                "devices.inc:2:",
                "UTF-8",
            ),
        ] {
            fs::write(&part, bytes).unwrap();
            reject(&b, &[line, reason]);
        }
        // U+00FF in UTF-8 has the same decoded spelling as the invalid byte above.
        fs::write(&part, "V1 outÿ 0 1").unwrap();
        assert!(report(&b, LOADERS[0], 0).contains("outÿ"));
    }
    b.deck(".if 0\n.include devices.inc\n.endif\nV1 a 0 1\n.op");
    fs::write(&part, b"V1 out\xff 0 1").unwrap();
    for args in LOADERS {
        report(&b, args, 0);
    }
}

#[test]
fn consumed_parameters_in_selected_files_cannot_hide_corrupt_bytes() {
    let b = Bench::new();
    let part = b.0.join("bindings.inc");
    for include in [
        ".if 1\n.include bindings.inc\n.endif",
        ".subckt cell\n.include bindings.inc\n.ends\nX1 cell",
    ] {
        b.deck(&format!("{include}\nV1 a 0 1\n.op"));
        for (bytes, line, reason) in [
            (&b".param x\xff=3"[..], "bindings.inc:1:", "UTF-8"),
            (b".param x\0=3", "bindings.inc:1:", "control character"),
            (
                b".param x=3\r\n* comment\r\n+ y\xff=4",
                "bindings.inc:3:",
                "UTF-8",
            ),
        ] {
            fs::write(&part, bytes).unwrap();
            reject(&b, &[line, reason]);
        }
        fs::write(&part, b".param x=3 $ 10\xb5F\n+ y=4").unwrap();
        for args in LOADERS {
            report(&b, args, 0);
        }
    }
}

#[test]
fn malformed_middle_of_a_packed_rc_run_keeps_its_physical_origin() {
    let b = Bench::new();
    b.deck(".include resistors.inc\n.op");
    // Exceed the compact reader's 256-byte threshold on both sides.
    let mut run = Vec::new();
    for i in 1..=64 {
        run.extend_from_slice(format!("R{i} node{i}").as_bytes());
        if i == 33 {
            run.push(0xff);
        }
        run.extend_from_slice(b" 0 1k\r\n");
    }
    fs::write(b.0.join("resistors.inc"), run).unwrap();
    reject(&b, &["resistors.inc:33:", "UTF-8"]);
}
