//! Gemini Neon round 3 regressions for extraction, batch output and CoSim.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("zams-dogfood"));
        case.write("dut.sp", deck);
        case
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn success(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn column(csv: &str, name: &str) -> f64 {
    let mut lines = csv.lines();
    let index = lines
        .next()
        .unwrap()
        .split(',')
        .position(|s| s == name)
        .unwrap_or_else(|| panic!("{name} missing from {csv}"));
    lines
        .next()
        .unwrap()
        .split(',')
        .nth(index)
        .unwrap()
        .parse()
        .unwrap()
}

fn close(value: f64, expected: f64) {
    assert!((value - expected).abs() < 1e-10, "{value} != {expected}");
}

fn spef(net: &str, divider: &str) -> String {
    format!("*SPEF \"IEEE 1481-1998\"\n*DESIGN \"top\"\n*DIVIDER {divider}\n*DELIMITER :\n*BUS_DELIMITER [ ]\n*T_UNIT 1 NS\n*C_UNIT 1 PF\n*R_UNIT 1 KOHM\n*L_UNIT 1 HENRY\n*D_NET {net} 0\n*CONN\n*P {net} I\n*I Rload:1 I\n*CAP\n*RES\n1 {net} Rload:1 1\n*END\n")
}

#[test]
fn dotted_nodes_round_trip_in_op_and_raw_and_match_spef() {
    let c = Case::new("Dot node test\nVsrc a.b 0 1\nRload a.b 0 1k\n.op\n.end\n");
    let op = c.success(&["op", "--netlist", "dut.sp"]);
    close(column(&op, "v(a.b)"), 1.);
    for args in [
        &["op", "--netlist", "dut.sp", "--format", "json"][..],
        &[
            "op",
            "--netlist",
            "dut.sp",
            "--raw-out",
            "op.raw",
            "--raw-ascii",
        ],
        &["-b", "-r", "b.raw", "dut.sp"],
    ] {
        let stdout = c.success(args);
        if args.contains(&"json") {
            assert!(stdout.contains("v(a.b)"), "{stdout}");
        }
    }
    for name in ["op.raw", "b.raw"] {
        let data = fs::read(c.0.join(name)).unwrap();
        let text = String::from_utf8_lossy(&data);
        assert!(text.contains("v(a.b)") && !text.contains("%2e"), "{text}");
    }
    let annotated = spef(r"a\.b", "/");
    let implicit = spef("a.b", "/").replace("*P a.b I\n", "");
    for extraction in [annotated, implicit] {
        c.write("p.spef", &extraction);
        let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.spef"]);
        close(column(&op, "i(vsrc)"), -0.0005);
    }
}

#[test]
fn escaped_spef_dividers_and_backslash_are_literal() {
    for (net, escaped, divider) in [
        ("a/b", r"a\/b", "|"),
        ("a/b", r"a\/b", "/"),
        ("a|b", r"a\|b", "|"),
        (r"a\b", r"a\\b", "/"),
        ("a:b", r"a\:b", "/"),
        ("a[0]", r"a\[0\]", "/"),
    ] {
        let c = Case::new(&format!(
            "Escaped net\nVsrc {net} 0 1\nRload {net} 0 1k\n.dc Vsrc 1 1 1\n.end\n"
        ));
        c.write("p.spef", &spef(escaped, divider));
        let dc = c.success(&[
            "dc",
            "--netlist",
            "dut.sp",
            "--parasitics",
            "p.spef",
            "--probe",
            "i(vsrc)",
        ]);
        close(column(&dc, "i(vsrc)"), -0.0005);
    }
}

#[test]
fn unrelated_spef_escape_preserves_flat_slash_and_hierarchical_probes() {
    let c = Case::new("Slash nets\nVa a/b 0 3\nRa a/b 0 1k\n.op\n.end\n");
    let other = "*D_NET foo\\/bar 0\n*RES\n1 foo\\/bar 0 1\n*END\n";
    let header = "*DIVIDER /\n*R_UNIT 1 KOHM\n";
    for name in [r"foo\/bar", r"a\/b"] {
        let second = other.replace(r"foo\/bar", name);
        c.write(
            "p.spef",
            &format!("{header}*D_NET a/b 0\n*RES\n1 a/b 0 1\n*END\n{second}"),
        );
        let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.spef"]);
        close(column(&op, "i(va)"), -0.006);
    }

    c.write("dut.sp", "Slash pins\nVa a/b 0 3\n.subckt cell p\nR1 0 p 1k\n.ends\nX1 a/b cell\n.dc Va 3 3 1\n.end\n");
    c.write(
        "p.spef",
        &format!("{header}*D_NET a/b 0\n*CONN\n*I X1/R1:2 I\n*RES\n1 a/b X1/R1:2 1\n*END\n{other}"),
    );
    c.success(&[
        "pdk",
        "rc",
        "--netlist",
        "p.spef",
        "--ports",
        "a/b",
        "--reduce",
        "red.dspf",
    ]);
    for path in ["p.spef", "red.dspf"] {
        let dc = c.success(&[
            "dc",
            "--netlist",
            "dut.sp",
            "--parasitics",
            path,
            "--probe",
            "v(X1/R1:2)",
        ]);
        close(column(&dc, "v(x1/r1:2)"), 1.5);
    }
}

#[test]
fn spef_literal_port_and_same_named_child_remain_independent() {
    let c = Case::new("Flat and child\nVflat X1/n 0 3\nRload X1/n 0 1k\n.subckt cell p\nVlocal n 0 0.4\n.ends\nX1 X1/n cell\n.op\n.end\n");
    for divider in ["/", ".", "|"] {
        let mut extraction = spef(r"X1\/n", divider);
        extraction.push_str("*D_NET X1/n 0\n*RES\n1 X1/n 0 1\n*END\n");
        c.write("p.spef", &extraction);
        c.success(&[
            "pdk",
            "rc",
            "--netlist",
            "p.spef",
            "--reduce",
            "red.dspf",
            "--rtol",
            "0",
        ]);
        for path in ["p.spef", "red.dspf"] {
            let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", path]);
            close(column(&op, "v(rload:1)"), 1.5);
            close(column(&op, "i(x1.vlocal)"), -0.0004);
        }
    }
}

#[test]
fn spef_slash_hierarchy_works_with_other_declared_dividers() {
    let c = Case::new("Legacy paths\nVa in 0 3\n.subckt cell p\nR1 p n 1k\nR2 n 0 1k\n.ends\nX1 in cell\n.op\n.end\n");
    for divider in [".", "|"] {
        c.write("p.spef", &format!("*DIVIDER {divider}\n*R_UNIT 1 KOHM\n*D_NET X1/n 0\n*CONN\n*I X1/R1:2 I\n*I X1/R2:1 I\n*RES\n1 X1/R1:2 X1/R2:1 1\n*END\n"));
        let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.spef"]);
        close(column(&op, "i(va)"), -0.001);
    }
}

#[test]
fn dspf_rc_assignments_and_geometry_attributes() {
    let c = Case::new("DSPF attr test\nVsrc in 0 1\nRload in 0 1k\n.op\n.end\n");
    for r in ["r=1k", "1k w=0.1u l=1u", "R=1k w=0.1u $lvl=1"] {
        c.write(
            "p.dspf",
            &format!("*|DSPF 1.0\n*|NET in 0\n*|P (in I 0 0 0)\n*|I (Rload:1 Rload 1 B 0 0 0)\nR1 in Rload:1 {r}\nC1 Rload:1 0 c=1p w=2u l=3u\n.END\n"),
        );
        let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.dspf"]);
        close(column(&op, "i(vsrc)"), -0.0005);
        let summary = c.success(&["pdk", "rc", "--netlist", "p.dspf"]);
        assert!(summary.contains("resistors=1 capacitors=1"), "{summary}");
    }
}

#[test]
fn pdk_rc_accepts_spice_title_and_end_without_dropping_headerless_cards() {
    for title in [
        "Plain RC ladder\n",
        "Inverter chain with parasitics\n",
        "RC low-pass filter deck\n",
        "RC ladder with parasitics\n",
        "RC ladder stage 3\n",
        "R2R DAC ladder\n",
        "RC ladder with 3 sections\n",
        "",
    ] {
        let c = Case::new(&format!(
            "{title}R1 in n1 100\nR2 n1 n2 100\nR3 n2 out 100\nC1 n1 0 1f\nC2 n2 0 1f\n.end\n"
        ));
        let summary = c.success(&["pdk", "rc", "--netlist", "dut.sp"]);
        assert!(summary.contains("resistors=3 capacitors=2"), "{summary}");
        c.success(&[
            "pdk",
            "rc",
            "--netlist",
            "dut.sp",
            "--ports",
            "in,out",
            "--reduce",
            "red.dspf",
        ]);
        let reduced = fs::read_to_string(c.0.join("red.dspf")).unwrap();
        assert!(
            reduced.contains("in") && reduced.contains("out"),
            "{reduced}"
        );
    }
}

#[test]
fn pdk_rc_accepts_prose_before_an_unterminated_rc_fragment() {
    for title in ["Inverter chain with parasitics", "RC low-pass filter deck"] {
        let c = Case::new(&format!("{title}\nR1 in out 100\nC1 out 0 1p\n"));
        let report = c.success(&["pdk", "rc", "--netlist", "dut.sp"]);
        assert!(report.contains("resistors=1 capacitors=1"), "{report}");
    }
}

#[test]
fn partial_extraction_requires_a_conductive_path_to_unmapped_pins() {
    let c = Case::new(
        "Partial extraction test\nV1 in 0 1\nV2 hi 0 2\nR1 in mid 1k\nR2 mid 0 1k\nR3 hi mid 1k\n.op\n.end\n",
    );
    let extractions = [
        (
            "p.spef",
            "*SPEF \"IEEE 1481-1998\"\n*DIVIDER /\n*DELIMITER :\n*R_UNIT 1 KOHM\n*C_UNIT 1 PF\n*D_NET mid 0\n*CONN\n*I R1:2 I\n*I R2:1 I\n",
            "*CAP\n*RES\n1 R1:2 R2:1 1\n",
            "2 mid R1:2 1\n",
            "*END\n",
        ),
        (
            "p.dspf",
            "*|DSPF 1.0\n*|NET mid 0\n*|I (R1:2 R1 2 B)\n*|I (R2:1 R2 1 B)\n",
            "R1 R1:2 R2:1 1k\n",
            "R2 mid R1:2 1k\n",
            ".END\n",
        ),
    ];
    for (file, header, wire, root, end) in extractions {
        let args = ["op", "--netlist", "dut.sp", "--parasitics", file];
        let port = if file.ends_with("spef") {
            "*P mid I\n"
        } else {
            "*|P (mid I)\n"
        };
        for annotation in ["", port] {
            c.write(file, &format!("{header}{annotation}{wire}{end}"));
            let out = c.run(&args);
            let msg = String::from_utf8_lossy(&out.stderr).to_ascii_lowercase();
            assert!(
                !out.status.success() && msg.contains("r3:2") && msg.contains("mid"),
                "{out:?}"
            );
        }
        c.write(file, &format!("{header}{port}{wire}{root}{end}"));
        close(column(&c.success(&args), "i(v2)"), -0.0005);
    }
}

#[test]
fn dspf_ground_preserves_driven_negative_supply() {
    let c = Case::new(
        "Nonzero VSS test\nVdd in 0 1.2\nVss vss 0 -1.2\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n",
    );
    c.write(
        "p.dspf",
        "*|DSPF 1.0\n*|DIVIDER /\n*|DELIMITER :\n*|GROUND_NET Vss\n*|NET out 1p\n*|I (R1:2 R1 2 B 0 0 0)\n*|I (R2:1 R2 1 B 0 0 0)\nRpar R1:2 R2:1 1\nRleak R2:1 vss 1k\n.END\n",
    );
    let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.dspf"]);
    close(column(&op, "v(r2:1)"), -1.2 / 3002.);
    close(column(&op, "i(vss)"), (1.2 - 1.2 / 3002.) / 1000.);
}

#[test]
fn batch_redirect_uses_the_active_control_filetype() {
    for (setting, expected) in [
        ("set filetype=ascii", "Values:"),
        ("set filetype=ascii\nset filetype=binary", "Binary:"),
    ] {
        let c = Case::new(
            &format!("Batch ASCII RAW test\nVin in 0 1\nR1 in out 1k\nR2 out 0 1k\n.op\n.control\n {setting}\n run\n.endc\n.end\n"),
        );
        c.success(&["-b", "-r", "out.raw", "dut.sp"]);
        let raw = fs::read(c.0.join("out.raw")).unwrap();
        let text = String::from_utf8_lossy(&raw);
        assert!(text.lines().any(|s| s == expected), "{text}");
    }
}

#[test]
fn pdk_inspect_limits_structured_errors_to_json_mode() {
    let c = Case::new("");
    c.write("empty.osdi", "");
    for (options, json) in [
        (&[][..], false),
        (&["--format", "csv"], false),
        (&["--format", "json"], true),
        (&["--json"], true),
    ] {
        let mut args = vec!["pdk", "inspect", "--osdi", "empty.osdi"];
        args.extend_from_slice(options);
        let out = c.run(&args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && (out.stdout.is_empty() != options.contains(&"--json"))
                && err.contains("cannot load OSDI library"),
            "{out:?}"
        );
        assert!(err.contains("empty.osdi"), "{err}");
        let model = zams_api::clean_canonicalize(&c.0.join("empty.osdi")).unwrap();
        let receipt = format!(
            "OSDI realpath={} SHA-256={}",
            model.display(),
            zams_cli::pdk_install::sha256_file(&model).unwrap()
        );
        let (first, diagnostic) = err.split_once('\n').unwrap();
        assert!(first.ends_with(&receipt), "{err}");
        assert!(diagnostic.contains("cannot load OSDI library"), "{err}");
        if !json {
            assert_eq!(diagnostic.lines().count(), 1, "{err}");
            assert!(!err.contains("osdi_probe_failed"), "{err}");
        }
        assert_eq!(err.contains("osdi_load_failed"), json, "{err}");
        assert_eq!(err.lines().any(|s| s.starts_with('{')), json, "{err}");
    }
}

fn available(name: &str) -> bool {
    Command::new(name).arg("--version").output().is_ok()
}

fn probe(output: &str, name: &str) -> f64 {
    output
        .lines()
        .find_map(|line| line.strip_prefix(name)?.strip_prefix(" = ")?.parse().ok())
        .unwrap_or_else(|| panic!("{name} missing from {output}"))
}

#[test]
fn connectmodule_drives_its_declared_high_and_low_rails() {
    let c = Case::new("CM test\nVdd vdd 0 1.8\nR1 out 0 1k\n.tran 1p 20p\n.end\n");
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{"auto_connect":false,"connectmodules":["cm.vams"],"ports":{"d2a":[{"port":"out","node":"out","connectmodule":"L2E_c"}]}},"observe":{"probes":["out"]}}"#,
    );
    for (bit, low, expected) in [(1, 0., 1.), (1, -0.3, 1.), (0, -0.3, -0.25)] {
        c.write(
            "cm.vams",
            &format!(
                "connectmodule L2E_c(input logic d, output electrical a);
            parameter real vsup = 1.2;
            parameter real vss = {low};
            parameter real rout = 200.0;
            analog V(a) <+ transition(d ? vsup : vss, 0, 1e-12, 1e-12);
        endconnectmodule\n"
            ),
        );
        let report = c.success(&["cosim", "--ie-report", "--connect", "pins.json"]);
        assert!(
            report.contains("vsup=1.2") && report.contains("rhi=200"),
            "{report}"
        );
        if available("iverilog") {
            c.write(
                "dut.sv",
                &format!("`timescale 1ps/1fs\nmodule d(output logic out); assign out = 1'b{bit}; endmodule\n"),
            );
            let output = c.success(&[
                "cosim",
                "dut.sp",
                "dut.sv",
                "--top",
                "d",
                "--digital-backend",
                "icarus",
                "--connect",
                "pins.json",
                "--probe",
                "v(out)",
                "--no-wave",
            ]);
            close(probe(&output, "v(out)"), expected);
        }
        c.write(
            "dut.sp",
            "CM without vdd\nR1 out 0 1k\n.tran 1p 20p\n.end\n",
        );
    }
}

#[test]
fn initial_norton_check_accepts_roundoff_but_rejects_a_different_bias() {
    if !available("iverilog") {
        return;
    }
    let c = Case::new("Real DC check\nVdd vdd 0 1.2\nR1 pad 0 1k\n.tran 1p 20p\n.end\n");
    c.write(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule u(output real v_o); assign v_o = 0.1 + 0.2; endmodule\n",
    );
    let args = [
        "cosim",
        "dut.sp",
        "dut.sv",
        "--top",
        "u",
        "--digital-backend",
        "icarus",
        "--connect",
        "pins.json",
        "--probe",
        "v(pad)",
        "--no-wave",
    ];
    for dc in [0.3, 0.301] {
        c.write(
            "pins.json",
            &format!(r#"{{"schema_version":3,"structure":{{"sample_ps":5,"ports":{{"d2a_real":[{{"port":"v_o","r_ohm":1000.0,"node":"pad","dc_v":{dc}}}]}}}},"observe":{{"probes":["pad"]}}}}"#),
        );
        if dc == 0.3 {
            close(probe(&c.success(&args), "v(pad)"), 0.15);
        } else {
            let out = c.run(&args);
            assert!(
                !out.status.success()
                    && String::from_utf8_lossy(&out.stderr).contains("COSIM-DC-MISMATCH"),
                "{out:?}"
            );
        }
    }
}

fn runner(backend: &str) -> Option<String> {
    let key = format!("ZAMS_{}_RUNNER", backend.to_ascii_uppercase());
    let default = format!("{backend}-cosim");
    let bin = std::env::var(&key).ok().or_else(|| {
        [format!("zams-{default}"), default]
            .into_iter()
            .find(|name| available(name))
    });
    if bin.is_none() {
        eprintln!("Skipping {backend} live check. Set {key} or put its runner on PATH.");
    }
    bin
}

#[test]
fn celox_and_veryl_resolve_norton_contributions_into_a_loaded_pad() {
    let c = Case::new("UDN test\nVdd vdd 0 1.2\nR1 pad 0 1k\n.tran 1p 20p\n.end\n");
    let sv = "`timescale 1ps/1fs
import zams_norton_pkg::*;
module udn_dut(inout norton_net pad);
    assign pad = norton_thv(1, 1.2, 200.0);
endmodule\n";
    c.write("dut.sv", sv);
    let veryl = "pub module udn_dut (
    pad: input bit<64>, pad_g: output bit<64>, pad_j: output bit<64>,
) {
    assign pad_g = 64'h3f747ae147ae147b;
    assign pad_j = 64'h3f789374bc6a7efa;
}\n";
    let run = |backend: &str, bin: &str, entry: &str| {
        c.write(
            "pins.json",
            &format!(r#"{{"schema_version":3,"structure":{{"sample_ps":5,"ports":{{"io_udn":[{{{entry},"node":"pad"}}]}}}},"observe":{{"probes":["pad"]}}}}"#),
        );
        let (flag, src) = if backend == "veryl" {
            ("--veryl", "dut.veryl")
        } else {
            ("--sv", "dut.sv")
        };
        let out = c.success(&[
            "cosim",
            "dut.sp",
            flag,
            src,
            "--top",
            "udn_dut",
            "--connect",
            "pins.json",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin,
            "--probe",
            "v(pad)",
            "--no-wave",
        ]);
        close(probe(&out, "v(pad)"), 1.);
    };
    if let Some(bin) = runner("celox") {
        run("celox", &bin, r#""port":"pad""#);
        assert_eq!(fs::read_to_string(c.0.join("dut.sv")).unwrap(), sv);
        c.write(
            "dut.sv",
            &sv.replace("endmodule", "assign pad = norton_isrc(1, 0.001); endmodule"),
        );
        let out = c.run(&[
            "cosim",
            "dut.sp",
            "dut.sv",
            "--top",
            "udn_dut",
            "--connect",
            "pins.json",
            "--digital-backend",
            "celox",
            "--digital-bin",
            &bin,
            "--no-wave",
        ]);
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr).contains("COSIM-UDN-BACKEND"),
            "{out:?}"
        );
    }
    if let Some(bin) = runner("veryl") {
        c.write("dut.veryl", veryl);
        run(
            "veryl",
            &bin,
            r#""port":"pad","g_port":"pad_g","j_port":"pad_j""#,
        );
        c.write("dut.veryl", &veryl.replace("pad: input bit<64>, ", ""));
        for fields in [
            r#""g_port":"pad_g","j_port":"pad_j""#,
            r#""port":"pad_g,pad_j""#,
        ] {
            run("veryl", &bin, fields);
        }
    }
}

#[test]
fn celox_acmi_empty_stub_matches_icarus_trajectory() {
    let Some(bin) = runner("celox") else { return };
    let c =
        Case::new("ACMI stub test\nVdd vdd 0 1.2\nR1 in out 1k\nR2 out 0 1k\n.tran 1p 20p\n.end\n");
    c.write(
        "dut.sv",
        "`timescale 1ps/1fs
module rc_stub(input logic vin, output logic vout);
endmodule
module top_acmi(output logic obs);
  logic s_in, s_out;
  assign s_in = 1'b1;
  rc_stub u_rc(.vin(s_in), .vout(s_out));
  assign obs = s_out;
endmodule\n",
    );
    c.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{"sample_ps":5,"ports":{"acmi":[{"port":"u_rc.vin","node":"in"},{"port":"u_rc.vout","node":"out"}]}},"observe":{"probes":["in","out"]}}"#,
    );
    let run = |backend: &str, bin: &str| {
        let out = c.success(&[
            "cosim",
            "dut.sp",
            "dut.sv",
            "--top",
            "top_acmi",
            "--connect",
            "pins.json",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin,
            "--probe",
            "v(in),v(out)",
            "--no-wave",
        ]);
        close(probe(&out, "v(in)"), 1.2 * 2000. / 2050.);
        close(probe(&out, "v(out)"), 1.2 * 1000. / 2050.);
        out.lines()
            .find(|s| s.starts_with("committed_trajectory_hash="))
            .unwrap()
            .to_owned()
    };
    let trajectory = run("celox", &bin);
    if available("iverilog") {
        assert_eq!(trajectory, run("icarus", "iverilog"));
    }
}

#[test]
fn dspf_return_ignores_local_sources_and_preserves_top_level_drives() {
    let c = Case::new("");
    c.write("p.dspf", "*|GROUND_NET vss\n*|NET out 0\n*|I (R2:1 R2 1 B)\n*|I (R1:2 R1 2 B)\nRpar R1:2 R2:1 1\nRleak R2:1 vss 1k\n");
    let run = |supply: &str| {
        c.write(
            "dut.sp",
            &format!(
                "Scoped return\nVdd in 0 1.2\n{supply}\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n"
            ),
        );
        column(
            &c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.dspf"]),
            "v(r2:1)",
        )
    };
    for child in [
        ".subckt unused p\nVlocal vss 0 -1.2\n.ends",
        ".global vss\n.subckt unused p\nVlocal vss 0 -1.2\n.ends",
        ".subckt unused p\n.global vss\n.ends\n.subckt local p\nVlocal vss 0 -1.2\n.ends\nX1 in local",
        ".subckt local p\nVlocal vss 0 -1.2\n.ends\nX1 in local",
        ".global vss\n.subckt cell vss\nVlocal vss 0 -1.2\n.ends\nX1 other cell",
        ".SUBCKT unused vss\nVlocal vss 0 -1.2\n.ENDS\nX1 other unused",
    ] {
        close(run(child), 1200. / 3002.);
    }
    for driver in [
        "Vss vss 0 -1.2",
        "Vss (vss 0) -1.2",
        ".global VSS\n.subckt bias p\nVlocal vss 0 -1.2\n.ends\nXbias in bias",
        ".subckt bias p\n.global vss\nVlocal vss 0 -1.2\n.ends\nXbias in bias",
        ".global vss\n.subckt outer p\n.subckt bias q\nVlocal vss 0 -1.2\n.ends\nXbias p bias\n.ends\nX1 in outer",
        "Ess vss 0 in 0 -1",
        "Bss vss 0 V=-1.2",
        "Vbias rail 0 -1.2\nLfeed rail vss 1n",
        ".subckt bias p\nVlocal p 0 -1.2\n.ends\nXbias vss bias",
    ] {
        close(run(driver), -1.2 / 3002.);
    }
    // The return path now has 1000 + 10 ohms.
    close(
        run("Rfeed vss rail 10\nVbias rail 0 -1.2"),
        (1.2 / 1001. - 1.2 / 1010.) / (1. / 1001. + 1. / 1010. + 1. / 1000.),
    );
}

#[test]
fn dspf_zero_bias_return_follows_dc_tf_and_ac_excitation() {
    let c = Case::new("");
    c.write("p.dspf", "*|GROUND_NET vss\n*|NET out 0\n*|I (R2:1 R2 1 B)\n*|I (R1:2 R1 2 B)\nRpar R1:2 R2:1 1\nRleak R2:1 vss 1k\n");
    let run = |supply: &str, directive: &str, command: &str, extra: &[&str]| {
        c.write("dut.sp", &format!("Excited return\nVdd in 0 1.2\nVss vss 0 {supply}\nR1 in out 1k\nR2 out 0 1k\n{directive}\n.end\n"));
        let mut args = vec![command, "--netlist", "dut.sp", "--parasitics", "p.dspf"];
        args.extend_from_slice(extra);
        c.success(&args)
    };
    let probe = ["--probe", "v(r2:1)"];
    let cli = run(
        "0",
        ".op",
        "dc",
        &[
            "--source", "Vss", "--start", "-1.2", "--stop", "0", "--step", "1.2", "--probe",
            "v(r2:1)",
        ],
    );
    close(column(&cli, "v(r2:1)"), -1.2 / 3002.);
    let dc = run("DC 0", ".dc Vss -1.2 0 1.2", "dc", &probe);
    close(column(&dc, "v(r2:1)"), -1.2 / 3002.);
    let tf = run("0", ".tf v(r2:1) Vss", "dc", &["--tf"]);
    close(column(&tf, "gain"), 1001. / 3002.);
    let ac = run("0 AC 1", ".ac lin 1 1 1", "ac", &probe);
    close(column(&ac, "real(v(r2:1))"), 1001. / 3002.);
    // A zero-biased source inside a cell may itself be the TF input.
    c.write("dut.sp", "Global TF\n.global vss\nVdd in 0 1.2\n.subckt bias p\nVlocal vss 0 0\n.ends\nXbias in bias\nR1 in out 1k\nR2 out 0 1k\n.tf v(r2:1) Xbias.Vlocal\n.end\n");
    let tf = c.success(&[
        "dc",
        "--tf",
        "--netlist",
        "dut.sp",
        "--parasitics",
        "p.dspf",
    ]);
    close(column(&tf, "gain"), 1001. / 3002.);
}

#[test]
fn dspf_zero_volt_tie_accepts_pins_connected_to_ground() {
    let c = Case::new("");
    c.write(
        "p.dspf",
        "*|GROUND_NET vss\n*|NET vss 0\n*|I (tap Rload 2 B)\nRwire tap vss 1k\n",
    );
    for tie in ["Vss vss 0 0", "Vss 0 VSS DC 0", "Vss vss 0 DC 0 AC 0"] {
        c.write(
            "dut.sp",
            &format!("Ground tie\nV1 in 0 1\n{tie}\nRload in 0 1k\n.op\n.end\n"),
        );
        let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", "p.dspf"]);
        close(column(&op, "v(tap)"), 0.5);
    }
}

#[test]
fn spef_escaped_slash_never_selects_a_child_node() {
    for child in ["", ".subckt cell p\nVlocal n 0 0.4\n.ends\nX1 in cell"] {
        let c = Case::new(&format!(
            "Flat slash\nVflat X1/n 0 3\nRload X1/n 0 1k\n{child}\n.op\n.end\n"
        ));
        let direct = spef(r"X1\/n", "/");
        let mapped = spef("*1", "/").replace("*D_NET", "*NAME_MAP\n*1 X1\\/n\n*D_NET");
        for extraction in [direct, mapped] {
            c.write("p.spef", &extraction);
            c.success(&[
                "pdk",
                "rc",
                "--netlist",
                "p.spef",
                "--reduce",
                "reduced.dspf",
                "--rtol",
                "0",
            ]);
            for path in ["p.spef", "reduced.dspf"] {
                let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", path]);
                close(column(&op, "v(rload:1)"), 1.5);
                close(column(&op, "i(vflat)"), -0.0015);
            }
        }
    }
}

#[test]
fn flat_spef_port_can_feed_a_pin_under_the_same_instance_prefix() {
    let c = Case::new("Flat root\nVflat X1/n 0 3\n.subckt cell p\nRload p 0 1k\nVlocal n 0 0.4\n.ends\nX1 X1/n cell\n.op\n.end\n");
    let extraction = spef(r"X1\/n", "/").replace("Rload:1", "X1/Rload:1");
    c.write("p.spef", &extraction);
    c.success(&[
        "pdk",
        "rc",
        "--netlist",
        "p.spef",
        "--ports",
        "X1/n",
        "--reduce",
        "red.dspf",
    ]);
    for path in ["p.spef", "red.dspf"] {
        let op = c.success(&["op", "--netlist", "dut.sp", "--parasitics", path]);
        close(column(&op, "i(vflat)"), -0.0015);
        close(column(&op, "i(x1.vlocal)"), 0.);
    }
}

#[test]
fn spef_flat_and_hierarchical_nets_have_distinct_nodes() {
    let c = Case::new("");
    c.write("p.spef", "*DIVIDER /\n*R_UNIT 1 OHM\n*D_NET a/b 0\n*RES\n1 a/b 0 10\n*END\n*D_NET a\\/b 0\n*RES\n1 a\\/b 0 20\n*END\n");
    let report = c.success(&["pdk", "rc", "--netlist", "p.spef"]);
    assert!(report.contains("nodes=3 resistors=2"), "{report}");
    c.success(&[
        "pdk",
        "rc",
        "--netlist",
        "p.spef",
        "--ports",
        r"a/b,a\/b",
        "--reduce",
        "red.dspf",
    ]);
    let reduced = c.success(&["pdk", "rc", "--netlist", "red.dspf"]);
    assert_eq!(reduced, report);
}

#[test]
fn pdk_rc_reports_unsupported_first_card_expressions() {
    for card in [
        "Rpar in n1 {rv}",
        "Rpar in n1 rv",
        "Rwire in n1 '2*50'",
        "Cpar n1 0 {cv}",
        "Lfeed in n1 {lv}",
    ] {
        let c = Case::new(&format!("{card}\nR2 n1 out 100\nC1 out 0 1p\n.end\n"));
        let out = c.run(&["pdk", "rc", "--netlist", "dut.sp"]);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("dut.sp:1:"),
            "{card}: {out:?}"
        );
    }
}

#[test]
fn connectmodule_high_and_low_defaults_are_independent() {
    let c = Case::new("CM rails\nVdd vdd 0 1.8\nR1 out 0 1k\n.tran 1p 20p\n.end\n");
    for (high, pin, bit, expected) in [
        ("parameter real vsup=1.2;", r#","vss":0"#, 1, 1.),
        ("", "", 1, 1.5),
        ("", "", 0, -0.25),
    ] {
        c.write("pins.json", &format!(r#"{{"schema_version":3,"structure":{{"auto_connect":false,"connectmodules":["cm.vams"],"ports":{{"d2a":[{{"port":"out","node":"out","connectmodule":"L2E_c"{pin}}}]}}}},"observe":{{"probes":["out"]}}}}"#));
        let level = if high.is_empty() { "1.0" } else { "vsup" };
        c.write(
            "cm.vams",
            &format!(
                "connectmodule L2E_c(input logic d, output electrical a);
            {high}
            parameter real vss=-0.3;
            parameter real rout=200.0;
            analog V(a) <+ transition(d ? {level} : vss, 0, 1e-12, 1e-12);
        endconnectmodule\n"
            ),
        );
        let report = c.success(&["cosim", "--ie-report", "--connect", "pins.json"]);
        if high.is_empty() {
            assert!(
                report.contains("vdd=\"vdd\"") && report.contains("vss=-0.3"),
                "{report}"
            );
        } else {
            assert!(
                report.contains("vsup=1.2") && report.contains("vss=\"0\""),
                "{report}"
            );
        }
        if available("iverilog") {
            c.write("dut.sv", &format!("`timescale 1ps/1fs\nmodule d(output logic out); assign out = 1'b{bit}; endmodule\n"));
            let output = c.success(&[
                "cosim",
                "dut.sp",
                "dut.sv",
                "--top",
                "d",
                "--digital-backend",
                "icarus",
                "--connect",
                "pins.json",
                "--probe",
                "v(out)",
                "--no-wave",
            ]);
            close(probe(&output, "v(out)"), expected);
        }
    }
}

#[test]
fn issue_1134_stiff_extracted_wires_at_diode_pins() {
    let source = include_str!("../../../../tests/fixtures/issues/1134/d.sp");
    let case = Case::new(source);
    case.write(
        "sweep.sp",
        &source.replace(".op", ".dc V1 0.5 1 0.25\n.tran 1n 10n"),
    );
    for (name, extraction) in [
        (
            "p.spef",
            include_str!("../../../../tests/fixtures/issues/1134/p.spef"),
        ),
        (
            "p.dspf",
            include_str!("../../../../tests/fixtures/issues/1134/p.dspf"),
        ),
    ] {
        for r in ["1e-6", "1e-7"] {
            case.write(name, &extraction.replace("1e-6", r));
            let op = case.success(&["op", "dut.sp", "--parasitics", name]);
            // R-card reference at the diode pin. Also check the tiny IR
            // drop to distinguish a preserved link from a collapsed short.
            let v = column(&op, "v(d1:1)");
            assert!((v - 0.6603476595).abs() < 1e-9, "{op}");
            let drop = column(&op, "v(r1:2)") - v;
            assert!((drop + column(&op, "i(v1)") * r.parse::<f64>().unwrap()).abs() < 1e-15);
            for mode in ["dc", "sim"] {
                let csv = case.success(&[
                    mode,
                    "--netlist",
                    "sweep.sp",
                    "--parasitics",
                    name,
                    "--probe",
                    "v(d1:1)",
                ]);
                let end = csv
                    .lines()
                    .last()
                    .unwrap()
                    .split(',')
                    .next_back()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap();
                assert!((end - v).abs() < 1e-9, "{csv}");
            }
        }
    }
}
