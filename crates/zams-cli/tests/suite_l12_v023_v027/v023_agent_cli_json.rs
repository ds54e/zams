//! Exercise the public JSON contracts through the shipping executable.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
pub(crate) mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{fs, path::PathBuf, process::Command};
use zams_cli::xwf2::Writer;

fn summary(text: &str) -> Json {
    let Json::Object(mut doc) = json::parse(text) else {
        panic!("{text}")
    };
    assert_eq!(doc["schema"].string(), "zams.result/3");
    doc.remove("summary").unwrap()
}
struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        Self(test_dir::create("agent-json"))
    }
    fn run(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        if code == 4 && args[0] == "why" {
            // The seeded corpus includes input refusals and failed live solves.
            assert!(matches!(out.status.code(), Some(3 | 4)), "{args:?} {out:?}");
        } else {
            assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        }
        let text = String::from_utf8(out.stdout).unwrap();
        assert_eq!(text.lines().count(), 1, "{text}");
        let doc = json::parse(&text);
        assert_eq!(
            doc["exit_code"].number(),
            f64::from(out.status.code().unwrap())
        );
        text
    }
    fn writer(&self, labels: &[&str]) -> Writer<fs::File> {
        Writer::new(
            fs::File::create(self.0.join("data.zwf")).unwrap(),
            &labels.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        )
        .unwrap()
    }
    fn wave(&self, extra: &[&str]) -> String {
        self.run(
            &[&["wave", "summary", "data.zwf", "--json"][..], extra].concat(),
            0,
        )
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn summary_windows_and_recorded_axes() {
    let f = Fixture::new();
    for (axis, kind) in [("time_s", "tran"), ("sweep", "dc"), ("frequency_hz", "ac")] {
        let mut w = f.writer(&[axis, "v(x,y)", "i(src)"]);
        for (i, v) in [42., -3., 4., 4., 99.].into_iter().enumerate() {
            w.row(&[i as f64, v, -v]).unwrap();
        }
        w.finish().unwrap();
        let args = [
            "--from",
            "1",
            "--to",
            "3",
            "--signals",
            "v(x,y),i(src)",
            "--max-signals",
            "1",
        ];
        let text = f.wave(&args);
        assert_eq!(text, f.wave(&args));
        let j = summary(&text);
        assert_eq!(j["analysis"].string(), kind);
        assert_eq!(j["points"].number(), 3.);
        assert_eq!(j["t_start"].number(), 1.);
        assert_eq!(j["t_end"].number(), 3.);
        assert_eq!(j["omitted_signals"].number(), 1.);
        assert!(matches!(j["truncated"], Json::True));
        let [s] = j["signals"].array() else {
            panic!("{text}")
        };
        assert_eq!(s["name"].string(), "v(x,y)");
        for (key, n) in [
            ("min", -3.),
            ("max", 4.),
            ("swing", 7.),
            ("final", 4.),
            ("transitions", 1.),
        ] {
            assert_eq!(s[key].number(), n);
        }
        // In time, integrate the -3 to 4 ramp and the 4 V plateau.
        // AC and DC sweeps use the three discrete samples.
        let mean_square: f64 = if kind == "tran" {
            (13. / 3. + 16.) / 2.
        } else {
            41. / 3.
        };
        assert!((s["rms"].number() - mean_square.sqrt()).abs() < 1e-5);
        assert!(matches!(s["clipped_or_nan"], Json::False));
    }
}

#[test]
fn summary_prioritizes_active_voltages_and_caps_bytes() {
    let f = Fixture::new();
    let mut labels = vec!["time_s".to_string(), "v(dc)".into(), "i(src)".into()];
    labels.extend((0..20).map(|i| format!("v(n{i})")));
    let mut w = f.writer(&labels.iter().map(String::as_str).collect::<Vec<_>>());
    for x in 0..4 {
        let mut row = vec![x as f64, 1., x as f64];
        row.extend((0..20).map(|i| f64::from(i + x)));
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    let text = f.wave(&[]);
    assert_eq!(text, f.wave(&[]));
    assert!(text.len() < 1200, "{text}");
    let j = summary(&text);
    let shown = j["signals"].array().len();
    assert!((1..=8).contains(&shown));
    assert_eq!(j["omitted_signals"].number(), (22 - shown) as f64);
    assert!(matches!(j["truncated"], Json::True));
    for (i, s) in j["signals"].array().iter().enumerate() {
        assert_eq!(s["name"].string(), format!("v(n{i})"));
    }
    let bare = summary(&f.wave(&["--signals", "n3,n1"]));
    assert_eq!(bare["signals"].array()[0]["name"].string(), "v(n3)");
    assert_eq!(bare["signals"].array()[1]["name"].string(), "v(n1)");
    let one = summary(&f.wave(&["--signals", "i(src)"]));
    assert_eq!(one["signals"].array()[0]["name"].string(), "i(src)");
    assert!(matches!(one["truncated"], Json::False));
}

#[test]
fn summary_handles_extremes_nonfinite_values_and_run_boundaries() {
    let f = Fixture::new();
    let mut w = f.writer(&["bias", "time_s", "v(x)", "bad\"name", "huge"]);
    w.row(&[1., 0., 42., 42., 42.]).unwrap();
    w.start_run();
    for (i, v) in [2., f64::NAN, -2., f64::INFINITY].into_iter().enumerate() {
        w.row(&[2., i as f64, v, f64::NEG_INFINITY, 1e300]).unwrap();
    }
    w.finish().unwrap();
    let j = summary(&f.wave(&["--run", "1"]));
    let [x, bad, huge] = j["signals"].array() else {
        panic!("{j:?}")
    };
    assert_eq!(x["rms"].number(), 2.);
    assert_eq!(x["transitions"].number(), 0.);
    assert!(matches!(x["final"], Json::Null));
    assert!(matches!(x["clipped_or_nan"], Json::True));
    assert_eq!(bad["name"].string(), "bad\"name");
    assert!(matches!(bad["min"], Json::Null));
    assert!(matches!(bad["rms"], Json::Null));
    assert_eq!(huge["rms"].number(), 1e300);
}

#[test]
fn summary_reports_file_errors_as_json() {
    let f = Fixture::new();
    fs::write(f.0.join("broken.zwf"), b"ZAMSWF2\0short").unwrap();
    for path in ["missing.zwf", "broken.zwf"] {
        let j = summary(&f.run(&["wave", "summary", path, "--json"], 3));
        assert!(!j["error"].string().is_empty());
    }
}

// Oracle = (deck body, fault category, physical line, node or device).
// Each deck has a title on line 1. Unrelated valid cards are deliberate.
const FAULTS: [(&str, &str, usize, &str); 41] = [
    ("Vok ok 0 1\nRisland a b 10k", "floating_node", 3, "a"),
    ("Vfloat x y 1", "floating_node", 2, "x"),
    ("V1 in 0 1\nCgate in gate 1p", "floating_node", 3, "gate"),
    ("Iload 0 out 1m", "floating_node", 2, "out"),
    ("Lopen u v 2m", "floating_node", 2, "u"),
    ("Iin 0 bus 1m\nIout bus 0 2m", "floating_node", 3, "bus"),
    (
        "Vbat p ret 2\nRload p ret 1k\nRref gnd_typo 0 1m",
        "floating_node",
        3,
        "p",
    ),
    (
        "Ileak 0 pad 1u\nCpad pad 0 1n\n.tran 1n 2n",
        "floating_node",
        3,
        "pad",
    ),
    (
        "V1 in 0 3\nR1 a b 2k\nR2 b c 3k\nC1 c in 2u",
        "floating_node",
        4,
        "b",
    ),
    (
        "V1 rail 0 1\nVfight rail 0 2",
        "voltage_conflict",
        3,
        "vfight",
    ),
    ("Vshort 0 0 5", "voltage_conflict", 2, "vshort"),
    (
        "V1 a 0 1\nV2 b a 2\nVbad b 0 5",
        "voltage_conflict",
        4,
        "vbad",
    ),
    (
        "V1 in 0 1\nEbuf out 0 in 0 2\nVref out 0 1",
        "voltage_conflict",
        3,
        "ebuf",
    ),
    (
        "Lshort p 0 1m\nVdrive p 0 5",
        "voltage_conflict",
        2,
        "lshort",
    ),
    ("V1 a 0 2\nVcopy a 0 2", "singular_matrix", 3, "vcopy"),
    ("Vshort x 0 0\nL2 x 0 2u", "voltage_conflict", 3, "l2"),
    ("V1 x 0 0\nVshort x 0 0", "singular_matrix", 3, "vshort"),
    (
        "V1 a 0 1\nV2 b 0 2\nVloop b a 1",
        "singular_matrix",
        4,
        "vloop",
    ),
    ("D1 a 0 unknown_d", "model", 2, "d1"),
    ("V1 gate 0 1\nM1 out gate 0 0 absent", "model", 3, "m1"),
    ("Q1 c b 0 missing_npn", "model", 2, "q1"),
    ("S1 out 0 in 0 missing_switch", "model", 2, "s1"),
    (
        "V1 a 0 1\nD1 a 0 dd\n.model dd d(is=-1)",
        "model",
        4,
        ".model",
    ),
    ("R1 a 0 {undefined_r}", "undefined_parameter", 2, "r1"),
    (
        ".param g={unknown_gain+1}\nR1 a 0 {g}",
        "undefined_parameter",
        2,
        ".param",
    ),
    (
        "R1 a 0 1k\nXload a 0 absent",
        "missing_subcircuit",
        3,
        "xload",
    ),
    ("Rbroken a", "syntax", 2, "rbroken"),
    ("V1 in 0 1\nRbad in 0 {2+}", "syntax", 3, "rbad"),
    ("R1 a 0 1k\nR1 b 0 2k", "syntax", 3, "r1"),
    ("Bdiv x 0 V=1/0", "nonfinite", 2, "bdiv"),
    ("Rok a 0 1k\nBnan a 0 I=sqrt(-1)", "nonfinite", 3, "bnan"),
    ("V1 a 0 1\nBpole b 0 V=1/(v(a)-1)", "nonfinite", 3, "bpole"),
    (
        "V1 a 0 1\n.ic V(a)=2\n.tran 1n 2n",
        "initial_condition",
        3,
        ".ic",
    ),
    ("V1 x 0 3\n.ic V(x)=0\n.op", "initial_condition", 3, ".ic"),
    (
        "R1 a 0 1k\n.ic V(a)=1 V(a)=2\n.tran 1n 1u",
        "initial_condition",
        3,
        ".ic",
    ),
    ("Ractive b 0 -1\nLbad b 0 0", "invalid_passive", 3, "lbad"),
    ("Rzero a 0 0\nI1 0 x 1u\nC1 x 0 1p", "floating_node", 4, "x"),
    ("Lbad a 0 -1m", "invalid_passive", 2, "lbad"),
    ("Lzero a 0 0", "invalid_passive", 2, "lzero"),
    ("R1 a 0 1k\nCbad a 0 -1n", "invalid_passive", 3, "cbad"),
    (
        "Vctrl ctrl 0 1\nVother out 0 1\nRbad out out r='1k*v(ctrl)'\n.dc Vctrl list 1 2 -1",
        "invalid_passive",
        4,
        "rbad",
    ),
];

#[test]
fn forty_seeded_faults_zero_false_pass_and_located_top_three() {
    let f = Fixture::new();
    let mut misses = Vec::new();
    for (body, category, line, name) in FAULTS {
        fs::write(f.0.join("dut.sp"), format!("fault\n{body}\n.end\n")).unwrap();
        let args = ["why", "dut.sp", "--live", "--json"];
        let text = f.run(&args, 4);
        assert_eq!(text, f.run(&args, 4), "{body}");
        let j = summary(&text);
        assert_eq!(j["status"].string(), "fail", "{body}: {text}");
        let causes = j["causes"].array();
        assert!((1..=3).contains(&causes.len()), "{body}: {text}");
        let mut confidence = 1.;
        for (i, c) in causes.iter().enumerate() {
            assert_eq!(c["rank"].number(), (i + 1) as f64);
            assert!((0.0..=confidence).contains(&c["confidence"].number()));
            confidence = c["confidence"].number();
            assert!(!c["summary"].string().is_empty());
            assert!(!c["suggested_fix"].string().is_empty());
            assert!(
                c["location"]["file"].string().ends_with("dut.sp"),
                "{body}: {text}"
            );
            assert!(c["location"]["line"].number() > 0., "{body}: {text}");
            assert!(!c["node_or_device"].string().is_empty(), "{body}: {text}");
        }
        if !causes.iter().any(|c| {
            c["category"].string() == category
                && c["location"]["line"].number() == line as f64
                && c["node_or_device"].string() == name
        }) {
            misses.push((body, text));
        }
    }
    eprintln!(
        "{} / {} located top-three hits, 0 false passes. Misses {misses:?}",
        FAULTS.len() - misses.len(),
        FAULTS.len()
    );
    assert!(misses.is_empty(), "{misses:?}");
}

#[test]
fn live_diagnostics_accept_jumpers_and_active_resistors_and_locate_floating_nodes() {
    let f = Fixture::new();
    for r in ["0", "-100"] {
        for fault in ["", "I1 0 x 1u\nC1 x 0 1p\n"] {
            let deck = format!("divider\nV1 a 0 1\nR1 a b {r}\nR2 b 0 1k\n{fault}.op\n.end\n");
            fs::write(f.0.join("dut.sp"), &deck).unwrap();
            let code = if fault.is_empty() { 0 } else { 4 };
            for mode in ["--live", "convergence"] {
                let check = |threads| {
                    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
                    cmd.current_dir(&f.0)
                        .env("RAYON_NUM_THREADS", threads)
                        .args(["why", mode, "dut.sp"]);
                    if mode == "convergence" {
                        cmd.args(["--threads", threads]);
                    }
                    let out = cmd.output().unwrap();
                    assert_eq!(out.status.code(), Some(code), "{deck} {out:?}");
                    if code == 4 {
                        let error = String::from_utf8_lossy(&out.stderr);
                        assert!(error.contains("no DC path to ground at x"), "{error}");
                    }
                    (out.stdout, out.stderr)
                };
                assert_eq!(check("1"), check("4"), "{deck} {mode}");
            }
        }
    }
}

#[test]
fn why_locates_indefinite_capacitance_alongside_passive_magic_pex() {
    let f = Fixture::new();
    let cards = "Magic PEX\n.subckt cell a VSUBS\nC65 a VSUBS -1.04934f\nC66 a 0 2f\n.ends\nX1 a 0 cell\nR1 a 0 1k\nR2 b 0 1k";
    let args = ["why", "dut.sp", "--live", "--json"];
    fs::write(f.0.join("dut.sp"), format!("{cards}\n.end\n")).unwrap();
    assert_eq!(summary(&f.run(&args, 0))["status"].string(), "pass");
    fs::write(f.0.join("dut.sp"), format!("{cards}\nCbad b 0 -1p\n.end\n")).unwrap();
    let j = summary(&f.run(&args, 4));
    let cause = &j["causes"].array()[0];
    assert_eq!(cause["category"].string(), "invalid_passive");
    assert_eq!(cause["node_or_device"].string(), "cbad");
    assert_eq!(cause["location"]["line"].number(), 9.);
    assert!(cause["summary"].string().contains("net capacitance"));
}

#[test]
fn why_json_requires_a_successful_live_solve() {
    let f = Fixture::new();
    for analysis in [
        "",
        ".tran 1n 3n",
        ".dc V1 0 2 0.5",
        ".dc temp list 25 85",
        // Redundant windings alone have a defined DC current split (#771).
        "L1 x 0 1u\nL2 x 0 2u",
    ] {
        fs::write(
            f.0.join("dut.sp"),
            format!("healthy\nV1 in 0 1\nR1 in 0 1k\n{analysis}\n.end\n"),
        )
        .unwrap();
        let text = f.run(&["why", "--netlist", "dut.sp", "--live", "--json"], 0);
        assert_eq!(text, f.run(&["why", "dut.sp", "--live", "--json"], 0));
        let j = summary(&text);
        assert_eq!(j["status"].string(), "pass");
        assert!(j["causes"].array().is_empty());
    }
    f.run(&["why", "dut.sp", "--json"], 0);
    for args in [
        &["why", "missing.sp", "--live", "--json"][..],
        &["why", "--live", "--json"],
    ] {
        let j = summary(&f.run(args, if args.contains(&"missing.sp") { 3 } else { 2 }));
        assert_eq!(j["status"].string(), "refusal");
    }
}

#[test]
fn included_faults_keep_the_physical_file_and_line() {
    let f = Fixture::new();
    fs::write(
        f.0.join("dut.sp"),
        "deck\nV1 x 0 1\n.include part.inc\n.end\n",
    )
    .unwrap();
    for (card, name, category) in [
        ("V2 x 0 2", "v2", "voltage_conflict"),
        ("R1 x 0 {absent}", "r1", "undefined_parameter"),
        (".ic V(x)=2", ".ic", "initial_condition"),
        (".save v(zz)", ".save", "output"),
        (".meas tran peak max v(zz)", ".meas", "output"),
    ] {
        fs::write(f.0.join("part.inc"), format!("* corner\n{card}\n")).unwrap();
        let text = f.run(&["why", "--live", "dut.sp", "--json"], 4);
        let j = summary(&text);
        assert!(
            j["causes"].array().iter().any(|cause| {
                cause["location"]["file"].string().ends_with("part.inc")
                    && cause["location"]["line"].number() == 2.
                    && cause["node_or_device"].string() == name
                    && cause["category"].string() == category
            }),
            "{text}"
        );
    }
}

#[test]
fn long_signal_names_obey_default_budget_and_explicit_limit() {
    let f = Fixture::new();
    let mut names = vec!["time_s".to_owned()];
    names.extend((0..20).map(|i| format!("v({}.pad{i})", "stage.".repeat(15))));
    let mut w = f.writer(&names.iter().map(String::as_str).collect::<Vec<_>>());
    for x in 0..2 {
        w.row(&vec![f64::from(x); names.len()]).unwrap();
    }
    w.finish().unwrap();
    let text = f.wave(&[]);
    assert!(text.len() < 1200);
    let j = summary(&text);
    let n = j["signals"].array().len();
    assert!((1..8).contains(&n));
    assert_eq!(j["omitted_signals"].number(), (20 - n) as f64);
    let all = summary(&f.wave(&["--max-signals", "20"]));
    assert_eq!(all["signals"].array().len(), 20);
}

#[test]
fn numerical_failure_after_elaboration_cannot_pass() {
    let f = Fixture::new();
    for (body, category) in [
        ("Bfault x 0 V=1+v(x)^2", "convergence"),
        (
            "Bfault y 0 V=1/(v(x)-2)\nV1 x 0 1\n.dc V1 1 3 1",
            "nonfinite",
        ),
        (
            "Bfault out 0 I=if(time>1n,sqrt(-1),0)\nR1 out 0 1k\n.tran 1n 5n",
            "nonfinite",
        ),
    ] {
        fs::write(f.0.join("dut.sp"), format!("failure\n{body}\n.end\n")).unwrap();
        let text = f.run(&["why", "dut.sp", "--live", "--json"], 4);
        let j = summary(&text);
        assert_eq!(j["status"].string(), "fail", "{text}");
        let primary = &j["causes"].array()[0];
        assert_eq!(primary["category"].string(), category, "{text}");
        assert_eq!(primary["location"]["line"].number(), 2.);
        assert_eq!(primary["node_or_device"].string(), "bfault");
    }
}

#[test]
fn summary_rejects_floor_noise_and_small_changes_relative_to_swing() {
    let f = Fixture::new();
    let mut w = f.writer(&["time_s", "v(floor)", "v(edge)"]);
    for i in 0..1000 {
        let polarity = if i % 2 == 0 { 1. } else { -1. };
        let level = if i < 500 { 0. } else { 1. };
        w.row(&[i as f64, polarity * 1e-15, level + polarity * 0.01])
            .unwrap();
    }
    w.finish().unwrap();
    let j = summary(&f.wave(&[]));
    let signals = j["signals"].array();
    assert_eq!(signals[0]["transitions"].number(), 0.);
    assert_eq!(signals[1]["transitions"].number(), 1.);
}

impl Fixture {
    fn failure(&self, body: &str) -> Json {
        fs::write(self.0.join("dut.sp"), format!("test\n{body}\n.end\n")).unwrap();
        let text = self.run(&["why", "dut.sp", "--live", "--json"], 4);
        let j = summary(&text);
        assert_eq!(j["status"].string(), "fail", "{body}: {text}");
        j
    }
}

#[test]
fn empty_circuits_are_refusals() {
    let f = Fixture::new();
    for deck in [
        "",
        "only a title\n",
        "* comment\n* another comment\n",
        "title\n.op\n.end\n",
    ] {
        fs::write(f.0.join("dut.sp"), deck).unwrap();
        let text = f.run(&["why", "dut.sp", "--live", "--json"], 3);
        assert_eq!(
            json::parse(&text)["diagnostics"].array()[0]["code"].string(),
            "INPUT"
        );
        let j = summary(&text);
        assert_eq!(j["status"].string(), "refusal", "{deck:?}: {j:?}");
        assert!(j["causes"].array()[0]["summary"]
            .string()
            .contains("no circuit elements"));
    }
}

#[test]
fn live_refuses_outer_sweeps_as_located_input_errors() {
    let f = Fixture::new();
    for (card, name) in [
        (".step param r 1k 3k 1k", ".step"),
        (".temp 0 27 85", ".temp"),
    ] {
        fs::write(
            f.0.join("dut.sp"),
            format!("divider\n.param r=1k\nV1 a 0 1\nR1 a 0 {{r}}\n{card}\n.op\n.end\n"),
        )
        .unwrap();
        for extra in [&[][..], &["--analysis", "tran"], &["--time", "0"]] {
            let mut args = vec!["why", "dut.sp", "--live", "--json"];
            args.extend_from_slice(extra);
            let doc = json::parse(&f.run(&args, 3));
            let diagnostic = &doc["diagnostics"].array()[0];
            assert_eq!(diagnostic["code"].string(), "INPUT");
            assert_eq!(diagnostic["line"].number(), 5.);
            assert_eq!(diagnostic["object"].string(), name);
            assert_eq!(doc["summary"]["status"].string(), "refusal");
            let cause = &doc["summary"]["causes"].array()[0];
            assert_eq!(cause["node_or_device"].string(), name);
            assert_eq!(cause["location"]["line"].number(), 5.);
        }
    }
}

#[test]
fn every_active_analysis_must_succeed() {
    let f = Fixture::new();
    let healthy = "V1 in 0 DC 1 AC 1\nR1 in 0 1k\n.print tran @r1[p]\n.op\n.dc V1 1 3 1\n.tran 1n 3n\n.ac lin 2 1 2\n.noise v(in) V1 lin 2 1 2";
    fs::write(f.0.join("dut.sp"), format!("mixed\n{healthy}\n.end")).unwrap();
    let j = summary(&f.run(&["why", "dut.sp", "--live", "--json"], 0));
    assert_eq!(j["status"].string(), "pass");
    for (body, detail) in [
        (
            "V1 in 0 1\n.tran 1n 2n\n.dc missing 1 2 1",
            "unknown independent source",
        ),
        (
            "V1 in 0 1\n.tran 1n 2n\n.dc V1 1 3 1\nBpole out 0 V=1/(v(in)-2)",
            "v1=2",
        ),
        ("V1 in 0 1\n.tran 1n 2n\n.ac lin 2 1 2", "AC excitation"),
        (
            "V1 in 0 DC 2 PWL(0 1 1n 1)\nV2 in 0 1\n.op\n.tran 1n 2n",
            "ideal constraint conflict",
        ),
        (
            "V1 in 0 1\n.dc V1 1 2 1\n.tran 1n 2n\nBbad out 0 V=if(time>1n,sqrt(-1),0)",
            "transient",
        ),
        (
            "V1 in 0 1\nR1 out 0 1k\n.tran 1n 2n\n.noise v(out) V1 lin 2 1 2",
            "gain",
        ),
    ] {
        let j = f.failure(body);
        assert!(
            j["causes"].array()[0]["summary"].string().contains(detail),
            "{body}: {j:?}"
        );
    }
}

#[test]
fn output_references_are_checked_at_their_physical_directive() {
    let f = Fixture::new();
    for card in [
        ".save v(zz)",
        ".print tran v(in,zz)",
        ".print ac v(zz)",
        ".print noise v(zz)",
        ".meas tran peak max v(zz)",
        ".meas tran edge find v(in) when v(zz)=1",
        ".meas ac peak max vm(zz)",
        ".noise v(zz) V1 lin 2 1 2",
        ".noise v(in,zz) V1 lin 2 1 2",
        ".save i(zz)",
    ] {
        let j = f.failure(&format!(
            "V1 in 0 DC 1 AC 1\n.tran 1n 2n\n.ac lin 2 1 2\n{card}"
        ));
        let c = &j["causes"].array()[0];
        assert_eq!(c["location"]["line"].number(), 5., "{card}: {j:?}");
        assert_eq!(
            c["node_or_device"].string(),
            card.split_whitespace().next().unwrap(),
            "{card}: {j:?}"
        );
        assert!(c["summary"].string().contains("zz"), "{card}: {j:?}");
    }
}

#[test]
fn floating_gate_outranks_supplies() {
    let f = Fixture::new();
    let deck =
        "V1 a 0 1\nV2 b 0 1\nV3 c 0 1\nV4 d 0 1\nM1 d floating 0 0 nm\n.model nm nmos(level=1)";
    for extra in ["", ".ic V(floating)=1\n.tran 1n 2n"] {
        let j = f.failure(&format!("{deck}\n{extra}"));
        let c = &j["causes"].array()[0];
        assert_eq!(c["category"].string(), "floating_node", "{j:?}");
        assert_eq!(c["node_or_device"].string(), "floating", "{j:?}");
        assert_eq!(c["location"]["line"].number(), 6.);
    }
    let j = f.failure(&format!("{}\nV5 a 0 1", deck.replace("floating", "a")));
    assert_eq!(
        j["causes"].array()[0]["category"].string(),
        "singular_matrix",
        "{j:?}"
    );
}

#[test]
fn failing_behavioral_law_outranks_healthy_sources() {
    let f = Fixture::new();
    for law in [
        "sqrt(-1)",
        "1/(v(a)-2)\n.dc V1 1 3 1",
        "if(time>1n,sqrt(-1),0)\n.tran 1n 3n",
    ] {
        let j = f.failure(&format!(
            "V1 a 0 1\nB1 b 0 V=1\nB2 c 0 V=2\nB3 d 0 V=3\nBbad out 0 V={law}"
        ));
        let c = &j["causes"].array()[0];
        assert_eq!(c["category"].string(), "nonfinite", "{law}: {j:?}");
        assert_eq!(c["node_or_device"].string(), "bbad", "{law}: {j:?}");
        assert_eq!(c["location"]["line"].number(), 6.);
    }
}

#[test]
fn controlled_source_singularities_have_device_and_line() {
    let f = Fixture::new();
    for (body, device) in [
        ("E1 a 0 b 0 1\nE2 b 0 a 0 1", "e1"),
        ("Eamp out 0 p minus 1e5\nV1 p 0 1\nR1 out 0 1k", "eamp"),
        ("G1 a 0 a 0 -1m\nR1 a 0 1k", "g1"),
        ("H1 a 0 H2 1\nH2 b 0 H1 1\nR1 a 0 1\nR2 b 0 1", "h1"),
        ("F1 a 0 V1 -1\nV1 a 0 0", "f1"),
    ] {
        let j = f.failure(body);
        let c = &j["causes"].array()[0];
        assert_eq!(c["category"].string(), "singular_matrix", "{body}: {j:?}");
        assert_eq!(c["location"]["line"].number(), 2., "{body}: {j:?}");
        assert_eq!(c["node_or_device"].string(), device, "{body}: {j:?}");
    }
}

#[test]
fn missing_includes_keep_spelling_and_ic_conflicts_also_fail_in_text() {
    let f = Fixture::new();
    for directive in [
        ".include \"Missing File.inc\"",
        ".lib \"Missing File.inc\" tt",
    ] {
        let j = f.failure(directive);
        let c = &j["causes"].array()[0];
        assert_eq!(c["node_or_device"].string(), "Missing File.inc", "{j:?}");
        assert_eq!(c["location"]["line"].number(), 2.);
    }
    f.failure("V1 a 0 1\n.ic V(a)=2\n.op");
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["why", "dut.sp", "--live"])
        .current_dir(&f.0)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(4));
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("initial condition"));
}
