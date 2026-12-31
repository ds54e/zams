//! Public CLI regressions for the sequential control VM and shared-draw studies.

use crate::{json, test_dir};
use json::Json;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output, Stdio},
    time::{Duration, Instant},
};

struct Case(PathBuf);
impl Case {
    fn new() -> Self {
        Self(test_dir::create("control-study"))
    }
    fn put(&self, file: &str, data: &str) {
        fs::write(self.0.join(file), data).unwrap();
    }
    fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    fn script(&self, script: &str) {
        self.put(
            "test.sp",
            &format!("Test\nV1 x 0 1\nR1 x 0 1k\n.control\n{script}\n.endc\n.end\n"),
        );
    }
    fn command(&self, args: &[&str]) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command.current_dir(&self.0).args(args);
        command
    }
    fn run(&self, args: &[&str], code: i32) -> String {
        check(
            self.command(args).output().unwrap(),
            code,
            args.contains(&"--json"),
        )
    }
    fn study(&self) {
        self.put("bench.sp", DECK);
        self.put("zz.sp", ".param supply=1.2\n");
        self.put("aa.sp", ".param supply=0.8\n");
        self.put("study.json", STUDY);
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn check(output: Output, code: i32, envelope: bool) -> String {
    let text = String::from_utf8(output.stdout).unwrap();
    let err = String::from_utf8(output.stderr).unwrap();
    assert_eq!(output.status.code(), Some(code), "{text}\n{err}");
    assert!(
        !err.contains("panicked") && !text.contains("\"INTERNAL\""),
        "{text}\n{err}"
    );
    if envelope {
        let doc = json::parse(&text);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["exit_code"].number(), f64::from(code));
    }
    text
}

// The result envelope records the requested worker count. All other
// bytes, including artifact paths, lengths and digests, must match.
fn check_threads(one: &str, four: &str) {
    assert_eq!(json::parse(one)["provenance"]["threads"].number(), 1.);
    assert_eq!(json::parse(four)["provenance"]["threads"].number(), 4.);
    assert_eq!(one.replacen(r#""threads":1"#, r#""threads":4"#, 1), four);
}

fn direct_report(case: &Case, deck: &str, batch: bool, code: i32) -> Json {
    case.put("test.sp", deck);
    let run = |threads: &str| {
        let mut command = case.command(&[]);
        if batch {
            case.put("test.raw", "");
            command.arg("-b");
        }
        check(
            command
                .env("RAYON_NUM_THREADS", threads)
                .args(["test.sp", "--threads", threads, "--json"])
                .output()
                .unwrap(),
            code,
            true,
        )
    };
    let one = run("1");
    check_threads(&one, &run("4"));
    json::parse(&one)
}

#[test]
fn control_enforces_transient_limits_once_1839() {
    let case = Case::new();
    let deck = |limit: &str, script: &str| {
        format!(
            "Divider
V1 in 0 DC 1 AC 1 PULSE(0 1 1n 1n 1n 5n 20n)
R1 in out 1k
R2 out 0 1k
C1 out 0 1p
.tran 0.1n 20n
{limit}
.control
{script}
.endc
.end\n"
        )
    };
    for script in [
        "op",
        "dc V1 0 1 0.5",
        "ac lin 2 1 10",
        "noise v(out) V1 lin 2 1 10",
        "tf v(out) V1",
        "op\nrun",
        "op\ntran 0.1n 20n",
    ] {
        for (limit, batch) in [(".assert", false), (".biaschk", true)] {
            let input = deck(&format!("{limit} v(out) max=0.1"), script);
            let report = direct_report(&case, &input, batch, 1);
            assert_eq!(report["status"].string(), "FAIL");
            let checks = report["checks"].array();
            assert_eq!(checks.len(), 1);
            assert_eq!(checks[0]["status"].string(), "FAIL");
            assert!(checks[0]["value"].number() > 0.49);
            let runs = report["runs"].array();
            assert_eq!(runs.len(), 2);
            assert_eq!(runs[1]["analysis"].string(), "tran");
        }
    }
    let edited = deck(".assert v(out) max=0.3", "alter r1=3k\nop");
    let report = direct_report(&case, &edited, false, 0);
    assert_eq!(report["status"].string(), "PASS");
    assert!(report["checks"].array()[0]["value"].number() < 0.26);

    let report = direct_report(&case, &deck("", "op"), false, 0);
    assert_eq!(report["runs"].array().len(), 1);
}

#[test]
fn dc_measurements_fall_back_to_op_per_alter_case_1871() {
    let case = Case::new();
    let deck = "Divider
.param rl=1k
V1 in 0 2
R1 in out 1k
R2 out 0 {rl}
.op
.meas dc vout max v(out)
.meas dc iq max i(V1)
.alter
.param rl=3k
.alter
.dc V1 0 4 2
.alter
.end\n";
    let report = direct_report(&case, deck, false, 0);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 5);
    for (i, run) in runs[..4].iter().enumerate() {
        assert_eq!(run["analysis"].string(), "op");
        assert_eq!(run["coordinates"]["alter"].number(), i as f64);
        let m = &run["measurements"];
        if i == 2 {
            assert!(matches!(m, Json::Object(values) if values.is_empty()));
        } else {
            assert_eq!(m["vout"].number(), if i == 1 { 1.5 } else { 1. });
            assert_eq!(m["iq"].number(), if i == 1 { -0.0005 } else { -0.001 });
        }
    }
    assert_eq!(runs[4]["analysis"].string(), "dc");
    assert_eq!(runs[4]["coordinates"]["alter"].number(), 2.);
    assert_eq!(runs[4]["measurements"]["vout"].number(), 2.);
    assert_eq!(runs[4]["measurements"]["iq"].number(), 0.);
}

#[test]
fn implicit_analyses_apply_control_edits_before_solving_1931() {
    let case = Case::new();
    let divider = |script: &str| {
        format!(
            "Divider
V1 in 0 2
R1 in out 1k tc1=5m
R2 out 0 1k
.dc V1 0 2 1
.print dc v(out)
.meas dc top max v(out)
.control
{script}
.endc
.end\n"
        )
    };
    for (script, expected) in [
        ("alter r1=3k", 0.5),
        ("option temp=127", 0.8),
        ("set temp=127", 0.8),
        ("alter r1=3k\nreset", 1.),
        ("alter r1=3k\nrun", 0.5),
    ] {
        for batch in [false, true] {
            let report = direct_report(&case, &divider(script), batch, 0);
            let runs = report["runs"].array();
            assert_eq!(runs.len(), 1);
            assert_eq!(runs[0]["measurements"]["top"].number(), expected);
        }
    }
    for (analysis, target) in [(".op", "dc"), (".tran 1n 10n", "tran")] {
        let deck = divider("alter r1=3k")
            .replace(".dc V1 0 2 1", "")
            .replace(" dc ", &format!(" {target} "))
            .replace(".endc", &format!(".endc\n{analysis}"));
        let report = direct_report(&case, &deck, false, 0);
        assert_eq!(
            report["runs"].array()[0]["measurements"]["top"].number(),
            0.5
        );
    }
    let script = "foreach r 4k 3k\nalter r1=$r\nend\nmeas dc scriptmax max v(out)";
    let report = direct_report(&case, &divider(script), false, 0);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 1);
    assert_eq!(runs[0]["measurements"]["scriptmax"].number(), 0.5);

    let bad = direct_report(&case, &divider("alter nosuch=3k"), false, 3);
    assert!(bad["diagnostics"].array()[0]["message"]
        .string()
        .contains("unknown alter target nosuch"));
}

#[test]
fn control_rejects_bad_bindings_vectors_and_unbalanced_blocks() {
    let case = Case::new();
    for (script, reason) in [
        ("let x", "expected let"),
        ("let = 1", "invalid let name"),
        ("let 12=42", "invalid let name"),
        ("let x={1+1", "unclosed expression"),
        ("let x='1+1", "unclosed expression"),
        ("if {0\nop\nend", "unclosed expression"),
        ("let x=2+", "expected expression"),
        ("let x=x+1", "unknown vector"),
        ("let x=vector(0)", "positive integer"),
        ("let x=vector(1000001)", "point limit"),
        ("let x=vector(2)\nlet x[2]=4", "invalid vector index"),
        ("let x=vector(2)\nlet x[-1]=4", "invalid vector index"),
        ("let x=vector(2)\nlet x[0.5]=4", "invalid vector index"),
        ("let x=vector(2)\nlet x[1]=x", "expected scalar"),
        ("let x=vector(2)+unitvec(3)", "incompatible vector"),
        ("print 1,,2 > bad", "expected vector list"),
        ("op\nwrdata bad v(missing)", "unknown vector"),
        ("op\necho $&missing > bad", "unknown vector"),
        ("echo $& > bad", "expected vector name"),
        (
            "set foo=$curplot\nunset FOO\necho $foo > bad",
            "unknown vector",
        ),
        ("destroy nosuch", "unknown plot"),
        ("unlet", "requires a vector"),
        ("unknown_cmd arg", "unsupported .control command"),
        ("if 1\nelse\nelse\nend", "unexpected .control"),
        ("while 1\nop", "missing end"),
        ("foreach index\nend", "requires values"),
    ] {
        case.script(script);
        let text = case.run(&["-b", "test.sp", "--json"], 3);
        assert!(
            text.contains(reason) && text.contains("test.sp"),
            "{script}\n{text}"
        );
        assert!(!case.0.join("bad").exists());
    }
}

#[test]
fn control_loops_and_expression_recursion_are_bounded() {
    let case = Case::new();
    case.script(&format!("let x={}1{}", "(".repeat(80), ")".repeat(80)));
    assert!(case
        .run(&["-b", "test.sp", "--json"], 3)
        .contains("expression too deep"));
    for script in ["while 1\nend", "dowhile 1\nend"] {
        case.script(script);
        let mut child = case
            .command(&["-b", "test.sp", "--json"])
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let start = Instant::now();
        while child.try_wait().unwrap().is_none() {
            if start.elapsed() > Duration::from_secs(30) {
                let _ = child.kill();
                let _ = child.wait();
                panic!("unbounded script {script}");
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        let text = check(child.wait_with_output().unwrap(), 3, true);
        assert!(
            text.contains("control commands") && text.contains("test.sp"),
            "{text}"
        );
    }
}

#[test]
fn nonfinite_control_results_do_not_reach_bindings_or_files() {
    let case = Case::new();
    for script in [
        "let x=1/0",
        "let x=0/0",
        "let x=1%0",
        "let x=j/0",
        "let x=exp(1000)",
        "let x=1/(vector(4)-2)",
        "let x=vector(2)\nlet x[1]=0/0",
        "op\nif 1/0\nend",
        "op\nwrdata bad v(x)/0",
        "print 1/0 > bad",
        "print v(missing) 1/0",
    ] {
        case.script(script);
        case.put("bad", "unchanged");
        let text = case.run(&["-b", "test.sp", "--json"], 3);
        assert!(
            text.contains("finite") && text.contains("test.sp"),
            "{script}\n{text}"
        );
        assert_eq!(case.bytes("bad"), b"unchanged");
    }
}

const USER_PLOT: &str = "setplot new\nlet axis=vector(3)\nlet y=axis*2\nsetscale axis";

#[test]
fn user_plot_never_indexes_an_absent_or_unrelated_run() {
    let case = Case::new();
    for prefix in ["", "op\n"] {
        case.script(&format!("{prefix}{USER_PLOT}\nmeas dc pk max y"));
        let text = case.run(&["-b", "test.sp", "--json"], 3);
        assert!(
            text.contains("meas must follow") && !text.contains(r#""pk":"#),
            "{text}"
        );
        case.script(&format!(
            "set filetype=ascii\n{prefix}{USER_PLOT}\nwrite unused/original.raw y"
        ));
        case.run(&["-b", "-r", "result.raw", "test.sp", "--json"], 0);
        let raw = String::from_utf8(case.bytes("result.raw")).unwrap();
        assert_eq!(
            raw.matches("Plotname:").count(),
            1 + usize::from(!prefix.is_empty())
        );
        assert!(raw.contains("Plotname: Unknown") && raw.contains("4.0000000000000000e0"));
        assert!(!case.0.join("unused").exists());
    }
}

#[test]
fn raw_selection_preserves_the_csv_destination_in_both_flag_orders() {
    let case = Case::new();
    case.script("set filetype=ascii\nop\nlet gain=2*v(x)\nwrite unused.raw gain");
    for flags in [
        ["-o", "op.csv", "-r", "op.raw"],
        ["-r", "op.raw", "-o", "op.csv"],
    ] {
        case.put("op.raw", "old contents");
        case.put("op.csv", "old contents");
        let mut args = vec!["-b", "test.sp", "--json"];
        args.extend(flags);
        case.run(&args, 0);
        assert_eq!(case.bytes("op.csv"), b"v(x),i(v1)\n1,-0.001\n");
        let raw = String::from_utf8(case.bytes("op.raw")).unwrap();
        assert!(raw.starts_with("Title: ") && raw.contains("\tgain\tnotype\n"));
        assert!(!raw.contains("v(x)") && !case.0.join("unused.raw").exists());
    }
}

#[test]
fn unresolved_measurement_cannot_export_a_stale_binding() {
    let case = Case::new();
    for prefix in ["dc V1 0 2 1\nlet a=2", "let a=2\ndc V1 0 2 1"] {
        case.script(&format!(
            "{prefix}\nmeas dc a when v(x)=10\necho $&a > stale"
        ));
        let text = case.run(&["-b", "test.sp", "--json"], 3);
        assert!(
            text.contains("did not resolve") && text.contains("unknown vector a"),
            "{text}"
        );
        assert!(!case.0.join("stale").exists());
    }
}

#[test]
fn control_preserves_loop_values_lazy_branches_and_exact_output_bytes() {
    let case = Case::new();
    case.script(
        r#"let k=0
let samples=vector(3)
while k < 3
let samples[k] = samples[k]+1
let k=k+1
end
dc V1 0 2 1
let twice=if(1,2*v(x),1/0)
meas dc peak max twice
echo $&samples[2] $&peak > values.txt
print (peak > 0) >> values.txt
set wr_vecnames wr_singlescale
wrdata curve.dat v(x) twice
set filetype=ascii
write curve.raw v(x) twice"#,
    );
    let plain = |n| case.run(&["-b", "test.sp", "--threads", n], 0);
    let one = plain("1");
    assert_eq!(one, "dc  3 points\n  .meas peak = 4.00000000e0\n");
    assert_eq!(one, plain("4"));
    let run = |n| {
        let text = case.run(&["-b", "test.sp", "--json", "--threads", n], 0);
        let files = ["values.txt", "curve.dat", "curve.raw"].map(|file| case.bytes(file));
        (text, files)
    };
    let (one, files) = run("1");
    let (four, parallel) = run("4");
    assert_eq!(files, parallel);
    assert_eq!(files[0], b"3 4\n(peak > 0) = 1.0000000000000000e0\n");
    assert!(files[1].starts_with(b"v-sweep v(x) twice\n"));
    assert!(files[2].starts_with(b"Title: Zams run 0\n"));
    check_threads(&one, &four);
}

const DECK: &str = r#"Divider
.subckt cell in out
Ra in out {agauss(1000,10,1)}
Rb out 0 1k
.ends
Vin in 0 DC {supply} AC 1
Xdut in out cell
.tran 1n 3n
.ac lin 2 100 200
.end
"#;
const STUDY: &str = r#"{"schema":"zams.study/1","seed":77,"runs":17,"dut":"xdut",
 "corners":["z=zz.sp",{"name":"a","file":"aa.sp"}],"temps":[45,5],
 "tests":[{"name":"bias","netlist":"bench.sp","analysis":"dc","capture":["v(out)"]}],
 "specs":[{"name":"window","test":"bias","calc":"v(out)","min":0.2,"max":0.9},
          {"name":"floor","test":"bias","calc":"v(out)","min":0.1}]}"#;
const RUN: &[&str] = &["study", "run", "study.json", "--out", "out", "--json"];

#[test]
fn study_rejects_bad_corners_limits_and_budgets_before_opening_a_campaign() {
    let case = Case::new();
    case.study();
    for (from, to, reason) in [
        ("z=zz.sp", "", "NAME=FILE"),
        ("z=zz.sp", "z=", "empty study corner file"),
        ("z=zz.sp", "=zz.sp", "invalid or duplicate corner"),
        (
            r#""file":"aa.sp""#,
            r#""file":"   ""#,
            "empty study corner file",
        ),
        ("z=zz.sp", "a=zz.sp", "duplicate corner"),
        (r#""runs":17"#, r#""runs":0"#, "invalid zams.study"),
        (r#""runs":17"#, r#""runs":500001"#, "point limit"),
        (r#""max":0.9"#, r#""max":0.2"#, "invalid spec limits"),
        (r#""max":0.9"#, r#""max":0.1"#, "invalid spec limits"),
        (r#""max":0.9"#, r#""max":1e999"#, "finite"),
        (r#""min":0.2"#, r#""min":"NaN""#, "finite"),
        (r#""min":0.2"#, r#""min":"Inf""#, "finite"),
        (r#""floor""#, r#""window""#, "duplicate spec"),
        (
            "[45,5]",
            "[45,45]",
            "duplicate or mismatched study coordinates",
        ),
        (r#""seed":77"#, r#""seed":0,"seed":1"#, "duplicate"),
    ] {
        case.put("study.json", &STUDY.replace(from, to));
        let text = case.run(RUN, 3);
        assert!(text.contains(reason), "{to}\n{text}");
        assert!(!case.0.join("out").exists(), "{to}");
    }
}

fn transient(capture: &str) -> String {
    STUDY
        .replace(r#""analysis":"dc""#, r#""analysis":"tran""#)
        .replace(r#"["v(out)"]"#, &format!("[{capture}]"))
}

#[test]
fn study_validates_settling_band_windows_and_indices() {
    let case = Case::new();
    case.study();
    for (fields, reason) in [
        (r#""initial":-1e308,"final":1e308"#, "settling band"),
        (r#""initial":0,"final":1e-323"#, "settling band"),
        (r#""initial":1,"final":1"#, "invalid or duplicate capture"),
        (r#""initial":0,"final":"NaN""#, "finite"),
        (r#""initial":0,"final":1e999"#, "finite"),
        (r#""initial":0,"final":1,"t0":"4n""#, "settling window"),
    ] {
        let c = format!(r#"{{"kind":"settling","probe":"v(out)","bits":8,{fields}}}"#);
        case.put("study.json", &transient(&c));
        let text = case.run(RUN, 3);
        assert!(text.contains(reason), "{fields}\n{text}");
        assert!(!case.0.join("out").exists());
    }
    let samples = transient(r#"{"kind":"samples","probe":"v(out)","n":2}"#);
    for (src, reason) in [
        (
            samples.replace(r#""n":2"#, r#""n":5"#),
            "invalid strobe times",
        ),
        (
            samples.replace(
                r#""capture":"#,
                r#""calc":[{"name":"bad","op":"value","index":2}],"capture":"#,
            ),
            "invalid sample index",
        ),
        (samples, "spec requires a scalar calculator"),
    ] {
        case.put("study.json", &src);
        let text = case.run(RUN, 3);
        assert!(text.contains(reason), "{text}");
        assert!(!case.0.join("out").exists());
    }
}

#[test]
fn bad_rescore_and_resume_leave_reports_and_lock_unchanged() {
    let case = Case::new();
    case.study();
    let samples = transient(r#"{"kind":"samples","probe":"v(out)","n":2}"#);
    let valid = samples
        .replace(
            r#""capture":"#,
            r#""calc":[{"name":"sample","op":"value","index":1}],"capture":"#,
        )
        .replace(r#""calc":"v(out)""#, r#""calc":"sample""#);
    case.put("study.json", &valid);
    case.run(RUN, 0);
    let saved = || {
        ["study.lock.json", "report.json", "tests/bias/trials.zlg"]
            .map(|file| case.bytes(&format!("out/{file}")))
    };
    let original = saved();
    for spec in [
        r#"[{"name":"bad","test":"bias","calc":"sample","min":1,"max":1}]"#,
        r#"{"specs":[{"name":"bad","test":"bias","calc":"v(out)","min":0}]}"#,
    ] {
        case.put("spec.json", spec);
        case.run(
            &["study", "report", "out", "--specs", "spec.json", "--json"],
            3,
        );
        assert_eq!(original, saved());
    }
    case.put(
        "study.json",
        &valid.replace(r#""calc":"sample""#, r#""calc":"v(out)""#),
    );
    let text = case.run(
        &[
            "study",
            "run",
            "study.json",
            "--out",
            "out",
            "--resume",
            "--json",
        ],
        3,
    );
    assert!(text.contains("spec requires a scalar calculator"));
    assert_eq!(original, saved());
}

#[test]
fn study_thread_counts_preserve_manifest_order_and_report_bytes() {
    let case = Case::new();
    case.study();
    let solve = |threads, json: bool| {
        let mut args = vec![
            "study",
            "run",
            "study.json",
            "--out",
            "out",
            "--threads",
            threads,
        ];
        if json {
            args.push("--json");
        }
        let text = case.run(&args, 0);
        fs::rename(
            case.0.join("out"),
            case.0.join(format!("results-{threads}-{json}")),
        )
        .unwrap();
        text
    };
    let one = solve("1", false);
    assert_eq!(one, solve("4", false));
    let report = json::parse(&one);
    assert_eq!(report["overall"]["trials"].number(), 68.);
    let points = report["points"].array();
    assert_eq!(points.len(), 4);
    for (point, expected) in points
        .iter()
        .zip([("z", 45.), ("z", 5.), ("a", 45.), ("a", 5.)])
    {
        let c = &point["coordinate"];
        assert_eq!((c["corner"].string(), c["temp"].number()), expected);
        let specs = point["specs"].array();
        assert_eq!(specs[0]["name"].string(), "window");
        assert_eq!(specs[1]["name"].string(), "floor");
    }
    let json_one = solve("1", true);
    let json_four = solve("4", true);
    check_threads(&json_one, &json_four);
    for file in [
        "report.json",
        "report.csv",
        "spec_matrix.csv",
        "study.lock.json",
        "tests/bias/campaign.json",
    ] {
        assert_eq!(
            case.bytes(&format!("results-1-true/{file}")),
            case.bytes(&format!("results-4-true/{file}")),
            "{file}"
        );
    }
    assert_eq!(
        case.bytes("results-4-true/report.json"),
        one.trim_end().as_bytes()
    );
}

#[test]
fn empty_study_corner_list_uses_base_deck_and_replay_checks_coordinates() {
    let case = Case::new();
    case.study();
    case.put("bench.sp", &DECK.replace("{supply}", "1"));
    case.put(
        "study.json",
        &STUDY.replace(r#""z=zz.sp",{"name":"a","file":"aa.sp"}"#, ""),
    );
    let report = json::parse(&case.run(RUN, 0));
    let points = report["summary"]["points"].array();
    assert_eq!(points.len(), 2);
    assert_eq!(points[0]["coordinate"]["corner"].string(), "default");
    for (point, run, code) in [("1", "16", 0), ("2", "0", 3), ("0", "17", 3)] {
        let text = case.run(
            &[
                "study", "replay", "out", "--test", "bias", "--point", point, "--run", run,
                "--json",
            ],
            code,
        );
        if code != 0 {
            assert!(text.contains("invalid replay coordinates"), "{text}");
        }
    }
}

fn named<'a>(items: &'a Json, name: &str) -> &'a Json {
    items
        .array()
        .iter()
        .find(|item| item["name"].string() == name)
        .unwrap_or_else(|| panic!("missing {name} in {items:?}"))
}

#[test]
fn issue_1279_pmic_binds_only_declared_limits_across_tests() {
    let case = Case::new();
    case.put(
        "divider.sp",
        "Output stays below the 1 V target
V1 in 0 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1p
.tran 1n 20n
.end",
    );
    case.put(
        "pmic.json",
        r#"{"schema":"zams.pmic/1","tests":[
          {"name":"step","kind":"load_step","netlist":"divider.sp","probe":"v(out)",
           "target":1,"band":0.01,"limits":{"max_undershoot_v":0.6}},
          {"name":"start","kind":"soft_start","netlist":"divider.sp","probe":"v(out)",
           "target":1,"band":0.01,"current":"i(V1)","limits":{"max_inrush_a":0.01}},
          {"name":"fault","kind":"short_circuit","netlist":"divider.sp","probe":"v(out)",
           "target":1,"band":0.01,"current":"i(V1)","start":"1n","release":"5n",
           "limits":{"max_peak_a":0.01}},
          {"name":"bias","kind":"psrr","netlist":"divider.sp","probe":"v(out)",
           "source":"V1","frequencies":[1000]}]}"#,
    );
    let run = |n| case.run(&["study", "pmic", "pmic.json", "--threads", n, "--json"], 0);
    let one = run("1");
    check_threads(&one, &run("4"));
    let doc = json::parse(&one);
    assert_eq!(doc["status"].string(), "PASS");
    let checks = &doc["checks"];
    assert_eq!(checks.array().len(), 10);
    for (limit, reported, time) in [
        (
            "step.max_undershoot_v",
            "step.max_overshoot_v",
            "step.max_settling_s",
        ),
        (
            "start.max_inrush_a",
            "start.max_drop_v",
            "start.max_regulation_s",
        ),
        (
            "fault.max_peak_a",
            "fault.max_foldback_a",
            "fault.max_recovery_s",
        ),
    ] {
        assert!(matches!(named(checks, limit)["binding"], Json::True));
        assert!(matches!(named(checks, reported)["binding"], Json::False));
        let c = named(checks, time);
        assert_eq!(c["status"].string(), "INCONCLUSIVE");
        assert!(matches!(c["value"], Json::Null));
        assert!(matches!(c["binding"], Json::False));
    }
    let psrr = named(checks, "bias.min_db@1000Hz");
    assert!(psrr["value"].number().is_finite());
    assert!(matches!(psrr["binding"], Json::False));
}

#[test]
fn issue_1280_study_branches_keep_distinct_measurements_checks_and_recordings() {
    let case = crate::wave_a::Bench::new();
    case.put(
        "d.sp",
        "Host-driven output
R1 q 0 10k
.tran 1p 20p
.meas tran vpk max v(q)
.meas tran tedge when v(q)=0.5 rise=1
.end",
    );
    case.put(
        "dut.sv",
        "module dut(input wire en, output wire q); assign q = en; endmodule\n",
    );
    case.cosim(
        r#"{"schema_version":3,"structure":{"settings":{"vdd":1},"ports":{
          "host":[{"port":"en","width":1,"init":"0"}],"d2a":[{"port":"q","node":"q","tr_ps":2}]}},
          "checks":{"pulse":[{"name":"width","signal":"q","high_ps":10,"report_only":true}]}}"#,
        "icarus",
        &[
            "--threads",
            "1",
            "--save-at",
            "0ps",
            "--save-state",
            "parent.ckp",
        ],
        5,
    );
    case.put("pulse.dtl", "#zams.dtl/1 tick_fs=1000\n5 en 1\n11 en 0\n");
    case.put("idle.dtl", "#zams.dtl/1 tick_fs=1000\n");
    case.put(
        "study.json",
        r#"{"schema":"zams.branches/1","checkpoint":"parent.ckp",
          "cosim":{"--netlist":"d.sp","--sv":"dut.sv","--top":"dut",
                   "--connect":"map.json","--digital-backend":"icarus"},
          "branches":[{"name":"pulse","stim":"pulse.dtl"},{"name":"idle","stim":"idle.dtl"}]}"#,
    );
    let run = |n| {
        let study = ["study", "branches", "study.json", "--out", "out"];
        let args = [&study[..], &["--threads", n, "--json"]].concat();
        String::from_utf8(case.run(&args, 5).stdout).unwrap()
    };
    // Branch directories must be new, but the reported paths should match.
    let out = case.0.join("out");
    let one = run("1");
    fs::rename(&out, case.0.join("serial")).unwrap();
    let four = run("4");
    check_threads(&one, &four);
    let doc = json::parse(&four);
    assert_eq!(doc["status"].string(), "INCONCLUSIVE");
    assert_eq!(doc["exit_code"].number(), 5.);
    let runs = doc["runs"].array();
    assert_eq!(runs.len(), 2);
    assert_eq!(runs[0]["name"].string(), "pulse");
    assert_eq!(runs[0]["status"].string(), "COMPLETED");
    assert_eq!(runs[1]["name"].string(), "idle");
    assert_eq!(runs[1]["status"].string(), "INCONCLUSIVE");
    let child = json::parse(&fs::read_to_string(out.join("pulse/result.json")).unwrap());
    let original = &child["runs"].array()[0]["metrics"];
    for key in ["vpk", "tedge"] {
        let value = named(&runs[0]["metrics"], key)["value"].number();
        let expected = named(original, key)["value"].number();
        assert!(value > 0.);
        assert_eq!(value.to_bits(), expected.to_bits(), "{key}");
    }
    let idle = &runs[1]["metrics"];
    assert_eq!(named(idle, "vpk")["value"].number(), 0.);
    assert!(matches!(named(idle, "tedge")["value"], Json::Null));

    let edge = named(&doc["checks"], "tedge");
    assert_eq!(edge["branch"].string(), "idle");
    assert_eq!(edge["point"].number(), 1.);
    assert_eq!(edge["status"].string(), "INCONCLUSIVE");
    assert!(matches!(edge["binding"], Json::True));
    assert!(matches!(edge["value"], Json::Null));
    let pulse = doc["checks"]
        .array()
        .iter()
        .find(|c| c["name"].string() == "width_wire_high" && c["branch"].string() == "pulse")
        .unwrap();
    assert_eq!(pulse["point"].number(), 0.);
    assert_eq!(pulse["status"].string(), "FAIL");
    assert!(matches!(pulse["binding"], Json::False));
    assert!(pulse["margin"].number() < 0.);

    let files = doc["artifacts"].array();
    assert_eq!(files.len(), 6);
    let out = zams_api::clean_canonicalize(&out).unwrap();
    for name in ["pulse", "idle"] {
        for ext in ["events", "xwf2", "fst"] {
            let path = out.join(name).join(format!("cosim.{ext}"));
            let file = files
                .iter()
                .find(|f| {
                    zams_api::clean_canonicalize(&case.0.join(f["path"].string())).unwrap() == path
                })
                .unwrap();
            let hash = zams_cli::pdk_install::sha256_file(&path).unwrap();
            assert_eq!(file["sha256"].string(), hash);
        }
    }
}

#[test]
fn center_rejects_bad_design_coordinates_and_exhausted_budgets() {
    let case = Case::new();
    let plan = r#"{"schema":"zams.center/1","design_axes":["x"],"initial":[1],
        "bounds":[[0,2]],"grid_step":[0],"max_steps":64,"max_evals":64,
        "surfaces":[{"spec_name":"gain","surface_id":0,"beta":0,"gradient":[1]}]}"#;
    for (from, to, code, reason) in [
        ("[0,2]", "[2,0]", 3, "BOUNDS_VIOLATION"),
        ("[0,2]", "[1,1]", 3, "BOUNDS_VIOLATION"),
        ("[0,2]", "[-1e308,1e308]", 3, "BOUNDS_VIOLATION"),
        ("[1]", "[3]", 3, "BOUNDS_VIOLATION"),
        (r#""max_steps":64"#, r#""max_steps":0"#, 5, "LOW_BUDGET"),
        (r#""max_evals":64"#, r#""max_evals":0"#, 5, "LOW_BUDGET"),
        (r#""beta":0"#, r#""beta":1e999"#, 3, "finite"),
    ] {
        case.put("plan.json", &plan.replacen(from, to, 1));
        let text = case.run(
            &[
                "study",
                "center",
                "plan.json",
                "--json",
                "--out",
                "answer.json",
            ],
            code,
        );
        assert!(text.contains(reason), "{text}");
        assert!(!case.0.join("answer.json").exists());
    }
}
