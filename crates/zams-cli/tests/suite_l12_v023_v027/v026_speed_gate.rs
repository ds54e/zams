#![cfg(target_os = "linux")]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::Path, process::Command};

#[test]
fn deck_identity_cannot_select_a_fast_path() {
    let dir = test_dir::create("m58");
    let run = |name: &str, title: &str| {
        let path = dir.join(name);
        fs::write(&path, format!("* {title}\nV1 in 0 PWL(0 0 1n 1)\n* comment {name}\nR1 in out 1k\nC1 out 0 1p\n.tran 10p 2n\n.end\n")).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["sim", "--netlist"])
            .arg(path)
            .args(["--probe", "v(out)", "--phase-counters"])
            .output()
            .unwrap();
        assert!(out.status.success(), "{:?}", out.stderr);
        let counters = String::from_utf8(out.stderr)
            .unwrap()
            .lines()
            .find(|line| line.starts_with("phase_counters="))
            .unwrap()
            .to_string();
        (out.stdout, counters)
    };
    assert_eq!(
        run("chain1.sp", "M58 transient"),
        run("another.sp", "unrelated")
    );
    fs::remove_dir_all(dir).unwrap();
}

fn script() -> Command {
    let mut cmd = Command::new("python3");
    cmd.current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts"));
    cmd
}

#[test]
fn small_deck_accuracy_floor() {
    if std::env::var_os("ZAMS_OSDI_DIR").is_none() {
        eprintln!("inconclusive without the staged SKY130 kit, run verify_v6_baseline.sh --bench");
        return;
    }
    let dir = test_dir::create("m58-accuracy");
    let status = script()
        .args([
            "m58.py",
            "--zams",
            env!("CARGO_BIN_EXE_zams"),
            "--accuracy-only",
            "--out",
        ])
        .arg(dir.join("results"))
        .status()
        .unwrap();
    assert!(status.success(), "{status}");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn small_deck_rejects_bad_receipts() {
    let dir = test_dir::create("m58-receipts");
    let status = script()
        .args([
            "-B",
            "-c",
            r#"
from m58 import *
out = Path(sys.argv[1])
rows = {k:dict(ns=dict(after=[1000]*5, ng=[1000]*5), ng_peak=0., tight_peak=0.)
        for k in (*CASES[:-1], 'sky130-cold', 'sky130-warm')}
assert qualify(rows)==0
rows['ring']['ns']['ng']=[999]*5
assert qualify(rows)==1
del rows['ring']
assert qualify(rows)==5
a, b = out/'m56', out/'m57'
b.write_text(json.dumps(dict(source='abc', ns_6t=180, ns_16t=100)))
receipt = dict(source='abc', preset='ax', threads=1,
    macros=[dict(name=str(i), mos=10000, ng_ns=500, zams_ns=100,
                 klu_log='Using KLU as Direct Linear Solver') for i in range(6)])
a.write_text(json.dumps(receipt))
assert inherited('abc', a, b)==0
assert inherited('stale', a, b)==5
receipt['macros'][2]['klu_log']='Sparse'
a.write_text(json.dumps(receipt))
assert inherited('abc', a, b)==5
"#,
        ])
        .arg(&dir)
        .status()
        .unwrap();
    assert!(status.success());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
#[ignore = "release host with staged SKY130 and ngspice-47 KLU"]
fn small_deck_speed_floor() {
    if cfg!(debug_assertions) {
        panic!("use cargo test --release");
    }
    let dir = test_dir::create("m58-speed");
    let status = Command::new(env!("CARGO_BIN_EXE_zams-bench"))
        .args(["--small-decks", "--out"])
        .arg(&dir)
        .status()
        .unwrap();
    assert!(status.success(), "see {}", dir.display());
    fs::remove_dir_all(dir).unwrap();
}
