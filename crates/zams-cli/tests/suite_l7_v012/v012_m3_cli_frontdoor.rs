//! Exercise the public entry points in an empty working directory.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Bench(PathBuf);

impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams front door"))
    }

    fn command(&self) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command
            .current_dir(&self.0)
            .env_remove("ZAMS_NGSPICE_COMPAT");
        command
    }

    fn run(&self, args: &[&str]) -> String {
        success(self.command().args(args).output().unwrap())
    }

    fn deck(&self, cards: &str) {
        fs::write(
            self.0.join("case.sp"),
            format!(
                "RC divider
V1 in 0 2 AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1p
{cards}
.end
"
            ),
        )
        .unwrap();
    }

    fn text(&self, file: &str) -> String {
        String::from_utf8_lossy(&fs::read(self.0.join(file)).unwrap()).into_owned()
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn success(output: Output) -> String {
    assert!(output.status.success(), "{output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn envelope(text: &str) -> json::Json {
    let report = json::parse(text);
    assert_eq!(report["schema"].string(), "zams.result/3");
    assert_eq!(
        report["provenance"]["zams_version"].string(),
        zams_cli::json_envelope::PACKAGE_VERSION
    );
    assert!(matches!(
        report["summary"]["effective"],
        json::Json::Object(_)
    ));
    assert!(report["diagnostics"].array().is_empty());
    assert!(!report["runs"].array().is_empty());
    report
}

#[test]
fn public_help_is_exact_and_works_before_or_after_operands() {
    let b = Bench::new();
    let help = b.run(&["--help"]);
    assert!(help.contains("Usage: zams <deck.sp>"));
    assert!(!help.contains("zams lab"));
    let commands: Vec<_> = help
        .lines()
        .filter_map(|line| line.strip_prefix("  "))
        .filter_map(|line| line.split_whitespace().next())
        .filter(|s| !s.starts_with('-'))
        .collect();
    assert_eq!(
        commands,
        [
            "demo", "sim", "delta", "op", "dc", "ac", "noise", "stb", "eye", "sens", "pmic",
            "aging", "swcap", "char", "emir", "rf", "pss", "osc", "hb", "sp", "cosim", "rpc", "mc",
            "mismatch", "study", "opt", "fom", "check", "cert", "compat", "why", "wave", "pdk"
        ]
    );
    let sim = b.run(&["sim", "--help"]);
    for args in [
        &["sim", "deck.sp", "--help"][..],
        &["sim", "-h", "deck.sp"],
        &["sim", "--netlist", "missing.sp", "-h", "--probe", "v(out)"],
        &["sim", "--netlist", "--help", "missing.sp"],
        &["--help", "sim"],
    ] {
        assert_eq!(b.run(args), sim);
    }
    assert!(b
        .run(&["pdk", "install", "--help"])
        .contains("--from-archive"));
    assert!(b.run(&["wave", "fft", "--help"]).contains("fft"));
    assert_eq!(b.run(&["case.sp", "--help"]), help);
    assert_eq!(b.run(&["-h", "-b", "case.sp"]), help);
}

#[test]
fn grouped_modes_keep_the_existing_analysis_handlers() {
    let b = Bench::new();
    for (group, mode, command) in [
        ("mismatch", "dc", "dcmatch"),
        ("mismatch", "ac", "acmatch"),
        ("mismatch", "tran", "tranmatch"),
        ("mismatch", "stb", "stbmatch"),
        ("mismatch", "hb", "hbmatch"),
        ("pdk", "compile", "compile"),
        ("pdk", "check-bin", "check-bin"),
        ("pdk", "rc", "rc"),
        ("wave", "zoom", "zoom"),
        ("sim", "--soa", "soa"),
        ("dc", "--tf", "tf"),
        ("dc", "--gm-id", "gm-id"),
        ("ac", "--xf", "xf"),
        ("ac", "--pz", "pz"),
    ] {
        assert_eq!(b.run(&[group, mode, "-h"]), b.run(&[group, mode, "--help"]));
        let retired = b.command().args([command, "--help"]).output().unwrap();
        assert_eq!(retired.status.code(), Some(2));
        assert!(String::from_utf8_lossy(&retired.stderr).contains(&format!("{group} {mode}")));
    }
    fs::write(
        b.0.join("draw.sp"),
        "Mismatch\n.param variation=agauss(1,0.1,1)\nI1 0 out {variation*1m}\nR1 out 0 1k\n.end\n",
    )
    .unwrap();
    let table = b.run(&["mismatch", "dc", "draw.sp", "--probe", "v(out)"]);
    assert!(table.contains("variance,sigma") && table.contains("variation"));
    assert_eq!(
        table,
        b.run(&[
            "mismatch",
            "dc",
            "--netlist",
            "draw.sp",
            "--probe",
            "v(out)"
        ])
    );
}

#[test]
fn demo_solves_the_divider_and_rc_in_memory() {
    let b = Bench::new();
    let text = b.run(&["demo"]);
    assert!(text.contains("RC") && text.contains("divider") && text.contains(".meas"));
    let report = envelope(&b.run(&["demo", "--json"]));
    assert_eq!(report["command"].string(), "demo");
    assert!(report["summary"]["inputs"].array().is_empty());
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    assert_eq!(runs[0]["measurements"]["divider_v"].number(), 1.);
    assert!((0.62..0.64).contains(&runs[1]["measurements"]["rc_at_1us_v"].number()));
    assert_eq!(fs::read_dir(&b.0).unwrap().count(), 0);
}

#[test]
fn summary_and_batch_fallback_are_distinct() {
    let b = Bench::new();
    b.deck(".tran 1n 10u\n.meas tran last find v(out) at=10u");
    let text = b.run(&["case.sp"]);
    assert!(text.contains(".meas last = 1.") && text.lines().count() < 5);
    let report = envelope(&b.run(&["case.sp", "--json"]));
    assert_eq!(report["summary"]["inputs"].array()[0].string(), "case.sp");
    let run = &report["runs"].array()[0];
    assert_eq!(run["points"].number(), 10001.);
    assert_eq!(run["measurements"]["last"].number(), 1.);
    assert!(!b.0.join("case.raw").exists());
    b.run(&["-b", "case.sp"]);
    assert!(b.text("case.raw").contains("Plotname: Transient Analysis"));
    b.deck(".op\n.control\nrun\nwrite ignored.raw\n.endc");
    b.run(&["--batch", "-r", "out.raw", "case.sp"]);
    assert!(b.text("out.raw").contains("Plotname: Operating Point"));
    assert!(!b.0.join("ignored.raw").exists());
}

#[test]
fn declared_order_and_control_outputs_are_preserved() {
    let b = Bench::new();
    b.deck(".ac lin 3 1 10\n.op\n.dc V1 0 2 1\n.meas dc middle find v(out) at=1\n.tran 1n 3n");
    let report = envelope(&b.run(&["case.sp", "-o", "all.raw", "--json"]));
    let runs = report["runs"].array();
    assert_eq!(
        runs.iter()
            .map(|r| r["analysis"].string())
            .collect::<Vec<_>>(),
        ["ac", "op", "dc", "tran"]
    );
    assert_eq!(runs[2]["measurements"]["middle"].number(), 0.5);
    let raw = b.text("all.raw");
    assert_eq!(raw.matches("Plotname:").count(), 4);
    let mut rest = raw.as_str();
    for name in [
        "AC Analysis",
        "Operating Point",
        "DC transfer characteristic",
        "Transient Analysis",
    ] {
        rest = rest.split_once(name).unwrap().1;
    }
    for (window, tran) in [("", "tran 1n 3n"), (".tran 1n 3n", "run")] {
        b.deck(&format!("{window}\n.control\nop\nwrite pair.raw v(out)\nset appendwrite\n{tran}\nwrite pair.raw v(out)\nset wr_vecnames wr_singlescale\nwrdata table.txt v(out)\n.endc"));
        b.run(&["case.sp"]);
        let raw = b.text("pair.raw");
        assert_eq!(raw.matches("Plotname:").count(), 2);
        assert!(raw.find("Operating Point").unwrap() < raw.find("Transient Analysis").unwrap());
        assert!(b.text("table.txt").starts_with("time v(out)\n"));
    }
}

#[test]
fn append_preserves_previous_bytes_and_late_failures_leave_them_untouched() {
    let b = Bench::new();
    b.deck(".op");
    b.run(&["case.sp", "-r", "keep.raw"]);
    let file = b.0.join("keep.raw");
    let before = fs::read(&file).unwrap();
    b.deck(".control\nset appendwrite\ntran 1n 2n\nwrite keep.raw\n.endc");
    b.run(&["case.sp"]);
    let pair = fs::read(&file).unwrap();
    assert!(pair.starts_with(&before) && pair.len() > before.len());
    b.deck(".control\nop\nwrite keep.raw\nset appendwrite\ntran 1n 2n\nwrite keep.raw v(missing)\n.endc");
    let out = b.command().args(["case.sp", "--json"]).output().unwrap();
    assert_eq!(out.status.code(), Some(4));
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert!(!report["diagnostics"].array().is_empty());
    // The failed second plot cannot discard the already committed OP.
    assert_eq!(fs::read(file).unwrap(), before);
    assert!(matches!(
        report["artifacts"].array()[0]["complete"],
        json::Json::False
    ));
}

#[test]
fn compatibility_mode_supports_both_launcher_and_direct_batch_arguments() {
    let b = Bench::new();
    b.deck(".tran 1n 2n");
    let run = |args: &[&str]| {
        b.command()
            .env("ZAMS_NGSPICE_COMPAT", "1")
            .args(args)
            .output()
            .unwrap()
    };
    for args in [
        &["case.sp", "-o", "log.raw"][..],
        &["--out", "log.raw", "case.sp"],
        &["-olog.raw", "case.sp"],
    ] {
        assert_eq!(run(args).status.code(), Some(2));
    }
    assert!(!b.0.join("log.raw").exists());
    for args in [
        &["sim", "--netlist", "case.sp"][..],
        &["-b", "-r", "gui.raw", "case.sp"],
    ] {
        assert_eq!(run(args).status.code(), Some(2));
    }
    b.run(&["--ngspice-compat", "-b", "case.sp"]);
    b.run(&["-b", "-r", "gui.raw", "case.sp"]);
    assert_eq!(
        fs::read(b.0.join("case.raw")).unwrap(),
        fs::read(b.0.join("gui.raw")).unwrap()
    );
}

#[test]
fn positional_outputs_use_the_requested_file_formats() {
    let b = Bench::new();
    b.deck(".tran 1n 4n");
    for ext in ["csv", "vcd", "fst", "zwf", "raw", "json"] {
        b.run(&["case.sp", "--out", &format!("out.{ext}")]);
    }
    assert!(b.text("out.csv").starts_with("time_s,v(in),v(out)"));
    assert!(b.text("out.vcd").contains("$enddefinitions $end"));
    let fst = fs::read(b.0.join("out.fst")).unwrap();
    assert_eq!(&fst[..9], &[0, 0, 0, 0, 0, 0, 0, 1, 73]);
    assert!(b.text("out.raw").contains("Binary:"));
    assert!(b
        .run(&["wave", "query", "out.zwf", "--probe", "v(out)"])
        .starts_with("time_s,v(out)"));
    envelope(&b.text("out.json"));
    assert_eq!(
        b.command()
            .args(["case.sp", "-o", "out.bad"])
            .output()
            .unwrap()
            .status
            .code(),
        Some(2)
    );
}

#[test]
fn repeated_control_windows_bind_their_own_measurements() {
    let b = Bench::new();
    b.deck(
        ".control
tran 1n 3n
meas tran early find v(out) at=3n
tran 1n 7n
meas tran late find v(out) at=7n
.endc",
    );
    let report = envelope(&b.run(&["case.sp", "--json"]));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    for (run, points, name) in [(&runs[0], 4., "early"), (&runs[1], 8., "late")] {
        assert_eq!(run["points"].number(), points);
        assert_eq!(run["measurements"][name].number(), 1.);
        assert!(matches!(&run["measurements"], json::Json::Object(map) if map.len()==1));
    }
}

#[test]
fn redirect_preserves_selected_vectors_and_ascii_encoding() {
    let b = Bench::new();
    b.deck(".tran 1n 2n\n.control\nrun\nset filetype=ascii\nwrite default.raw v(out)\n.endc");
    b.run(&["-b", "-r", "chosen.raw", "case.sp"]);
    assert!(!b.0.join("default.raw").exists());
    let text = b.text("chosen.raw");
    assert!(text.contains("Values:") && text.contains("v(out)") && !text.contains("v(in)"));
}

#[test]
fn deck_extensions_and_structured_errors() {
    let b = Bench::new();
    b.deck(".op");
    for name in ["a.spice", "a.cir", "a.net"] {
        fs::copy(b.0.join("case.sp"), b.0.join(name)).unwrap();
        assert!(b.run(&[name]).contains("op"));
    }
    fs::write(b.0.join("a.scs"),"simulator lang=spectre\nv1 (in 0) vsource dc=1\nr1 (in 0) resistor r=1k\ntr tran step=1n stop=3n\n").unwrap();
    assert!(b.run(&["a.scs"]).contains("tran"));
    for (args, code) in [
        (&["missing.sp", "--json"][..], 3),
        (&["case.sp", "--json", "-r", "case.sp"][..], 6),
    ] {
        let out = b.command().args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(code));
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(report["schema"].string(), "zams.result/3");
        assert!(!report["diagnostics"].array().is_empty());
    }
    assert!(b.text("case.sp").contains(".op"));
}

#[cfg(unix)]
#[test]
fn xschem_launcher_forwards_raw_first_arguments() {
    let b = Bench::new();
    b.deck(".op\n.tran 1n 3n");
    let launcher = b.0.join("zams-ngspice");
    std::os::unix::fs::symlink(env!("CARGO_BIN_EXE_zams"), &launcher).unwrap();
    success(
        Command::new(launcher)
            .env("ZAMS_BIN", env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args(["-r", "from gui.raw", "-b", "case.sp"])
            .output()
            .unwrap(),
    );
    assert_eq!(b.text("from gui.raw").matches("Plotname:").count(), 2);
}
