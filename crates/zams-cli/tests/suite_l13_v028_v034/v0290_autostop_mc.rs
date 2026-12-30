#[path = "../support/variation.rs"]
mod support;
use support::{json::parse, Fixture};

const NORMAL: &str = "normal\nV1 out 0 {agauss(0,1,1)}\nR1 out 0 1k\n.end";
fn study(
    f: &Fixture,
    dir: &str,
    threads: &str,
    runs: &str,
    spec: &str,
    extra: &[&str],
    code: i32,
) -> String {
    let mut args = vec![
        "study",
        "mc",
        "--analysis",
        "dc",
        "--netlist",
        "test.sp",
        "--campaign",
        dir,
        "--runs",
        runs,
        "--threads",
        threads,
        "--seed",
        "34",
        "--probe",
        "v(out)",
        "--spec",
        spec,
        "--auto-stop",
        "--min-yield",
        "0.99",
        "--json",
    ];
    args.extend(extra);
    f.run(&args, code)
}
fn frames(bytes: &[u8]) -> Vec<&[u8]> {
    let mut rest = &bytes[40..];
    let mut rows = vec![];
    while !rest.is_empty() {
        let n = u32::from_le_bytes(rest[..4].try_into().unwrap()) as usize;
        rows.push(&rest[..n]);
        rest = &rest[n..];
    }
    rows.sort();
    rows
}
#[test]
fn no_speculative_chunks_or_thread_drift() {
    let f = Fixture::new(NORMAL);
    let spec = "v(out) < 6";
    for t in ["1", "4", "8", "12", "20"] {
        let text = study(&f, t, t, "8192", spec, &[], 0);
        let doc = parse(&text);
        let decision = &doc["summary"]["auto_stop"]["points"].array()[0];
        assert_eq!(decision["n"].number(), 2048.);
        assert!((decision["ci_lo"].number() - 0.9951168746441541).abs() < 1e-13);
        assert!(text.contains("after_stopping"));
        let data = f.bytes(&format!("{t}/trials.zlg"));
        assert_eq!(frames(&data).len(), 128);
        assert_eq!(frames(&data), frames(&f.bytes("1/trials.zlg")));
        assert_eq!(
            f.bytes(&format!("{t}/report.json")),
            f.bytes("1/report.json")
        );
    }
    study(&f, "1", "12", "8192", spec, &["--resume"], 0);
    study(&f, "1", "12", "4096", spec, &["--resume"], 3);
    study(
        &f,
        "1",
        "12",
        "8192",
        spec,
        &["--resume", "--alpha", "0.01"],
        3,
    );
    study(&f, "1", "12", "8192", "v(out) < 3", &["--resume"], 3);
}
#[test]
fn refusal_failure_and_indeterminate_final_look() {
    let f = Fixture::new(NORMAL);
    for flag in ["--scaled-sigma", "--high-sigma"] {
        study(&f, "bad", "1", "64", "v(out) < 6", &[flag], 2);
    }
    assert!(!f.0.join("bad").exists());
    study(&f, "fail", "1", "64", "v(out) < 0", &[], 1);
    let s = study(
        &f,
        "short",
        "1",
        "79",
        "v(out) < 6",
        &["--temp", "25,50"],
        5,
    );
    let doc = parse(&s);
    let rows = doc["summary"]["auto_stop"]["points"].array();
    assert_eq!(rows.len(), 2);
    for r in rows {
        assert_eq!(r["n"].number(), 79.);
        assert!(r["alpha"].number() < 0.025);
        assert!(r["ci_lo"].number() < 0.99)
    }
}

#[test]
fn matrix_is_a_preview_of_the_full_artifact() {
    let f=Fixture::new("study\n.subckt cell in out\nRa in out {agauss(1000,10,1)}\nRb out 0 1k\n.ends\nVin in 0 1\nXdut in out cell\n.end");
    let specs = (0..23)
        .map(|i| {
            format!(
                r#"{{"name":"s{i}","test":"a","calc":"xdut.ra","min":{}}}"#,
                if i == 22 { 2000 } else { 0 }
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let manifest = format!(
        r#"{{"schema":"zams.study/1","seed":7,"runs":5,"variation":"all","dut":"xdut","corners":[],"temps":[],"sets":{{}},"tests":[{{"name":"a","analysis":"dc","netlist":"test.sp","capture":[{{"kind":"device","probe":"xdut.ra"}}],"calc":[]}}],"specs":[{specs}]}}"#
    );
    std::fs::write(f.0.join("s.json"), manifest).unwrap();
    let doc = parse(&f.run(&["study", "run", "s.json", "--out", "results", "--json"], 1));
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(table["total_rows"].number(), 23.);
    assert_eq!(table["rows"].array().len(), 20);
    let first = table["rows"].array()[0].array();
    assert_eq!(first[3].string(), "s22");
    assert_eq!(first[18].string(), "not_checked");
    assert_eq!(first[20].string(), "FAIL");
    assert_eq!(
        String::from_utf8(f.bytes("results/spec_matrix.csv"))
            .unwrap()
            .lines()
            .count(),
        24
    );
}

#[test]
fn existing_matrix_tracks_resume_and_regrade_without_json() {
    let deck = "divider\n.subckt cell in out\nR1 in out 1k\n.ends\nVin in 0 1\nXdut in out cell\nR2 out 0 1k\n.op\n.end";
    let f = Fixture::new(deck);
    let manifest = r#"{"schema":"zams.study/1","seed":1,"runs":1,"dut":"xdut",
        "tests":[{"name":"t","netlist":"test.sp","analysis":"dc","capture":["v(out)"]}],
        "specs":[{"name":"vout","test":"t","calc":"v(out)","min":0.4}]}"#;
    std::fs::write(f.0.join("s.json"), manifest).unwrap();
    std::fs::write(f.0.join("loose.json"), manifest.replace("0.4", "0.05")).unwrap();
    let matrix = || String::from_utf8(f.bytes("out/spec_matrix.csv")).unwrap();
    f.run(&["study", "run", "s.json", "--out", "out", "--json"], 0);
    assert!(matrix().contains("PASS"));

    std::fs::write(f.0.join("test.sp"), deck.replace("out 0 1k", "out 0 100")).unwrap();
    f.run(&["study", "run", "s.json", "--out", "out", "--resume"], 1);
    let failed = matrix();
    assert!(failed.contains("FAIL"));
    f.run(&["study", "report", "out", "--json"], 1);
    assert_eq!(failed, matrix());

    f.run(&["study", "report", "out", "--specs", "loose.json"], 0);
    let passed = matrix();
    assert!(passed.contains("PASS"));
    f.run(
        &["study", "report", "out", "--specs", "loose.json", "--json"],
        0,
    );
    assert_eq!(passed, matrix());
}

#[test]
fn sequential_yield_counts_violated_assertions_as_known_failures() {
    let f = Fixture::new("limits\nV1 out 0 2\nR1 out 0 1k\n.tran 1n 2n\n.assert v(out) 1\n.end");
    let doc = parse(&study(&f, "assert", "4", "64", "v(out) < 3", &[], 1));
    let row = &doc["summary"]["auto_stop"]["points"].array()[0];
    assert_eq!(row["failed"].number(), 64.);
    assert_eq!(row["unresolved"].number(), 0.);
    assert_eq!(row["verdict"].string(), "FAIL");
    let upper = 1. - 0.025_f64.powf(1. / 64.);
    assert!((row["ci_hi"].number() - upper).abs() < 1e-14);
}

#[test]
fn unknown_assertion_cannot_hide_a_known_spec_failure() {
    let f = Fixture::new(
        "limits
V1 in 0 PWL(0 0 1n 1)
R1 in out 1k
C1 out 0 1p
.tran 100p 1n
.assert v(out) 1.1
Bopaque x 0 v=exp(-1e24*(time-0.345n)^2)
.end",
    );
    let spec = "v(out) > 3";
    let doc = parse(&f.run(
        &[
            "study",
            "mc",
            "--analysis",
            "dc",
            "--netlist",
            "test.sp",
            "--probe",
            "v(out)",
            "--high-sigma",
            "--spec",
            spec,
            "--runs",
            "16",
            "--seed",
            "34",
            "--campaign",
            "rare",
            "--json",
        ],
        5,
    ));
    let row = &doc["summary"]["points"].array()[0];
    assert_eq!(row["assertion_unknown"].number(), 16.);
    assert_eq!(row["p_all_pass"].number(), 1.);
    assert_eq!(row["p_all_fail"].number(), 1.);

    let doc = parse(&study(&f, "seq", "4", "8", spec, &[], 1));
    let row = &doc["summary"]["auto_stop"]["points"].array()[0];
    assert_eq!(row["failed"].number(), 8.);
    assert_eq!(row["unresolved"].number(), 0.);
    assert_eq!(row["verdict"].string(), "FAIL");
}

#[test]
fn unresolved_crossings_cannot_decide_either_bound() {
    let f=Fixture::new("trial\nV1 in 0 0\nR1 in out 1k\nC1 out 0 1p\n.tran 1n 5n\n.meas tran arrival WHEN v(out)=0.5\n.end");
    let doc = parse(&f.run(
        &[
            "study",
            "mc",
            "--auto-stop",
            "--analysis",
            "tran",
            "--netlist",
            "test.sp",
            "--runs",
            "64",
            "--seed",
            "0",
            "--campaign",
            "missing",
            "--spec",
            "arrival < 3n",
            "--min-yield",
            "0.9",
            "--json",
        ],
        5,
    ));
    let row = &doc["summary"]["auto_stop"]["points"].array()[0];
    assert_eq!(row["unresolved"].number(), 64.);
    assert_eq!(row["ci_lo"].number(), 0.);
    assert_eq!(row["ci_hi"].number(), 1.);
}
