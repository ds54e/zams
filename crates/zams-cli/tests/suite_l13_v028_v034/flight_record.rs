//! `zams sim --flight-record` and `scripts/flight_diff.py` end to end.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

const DECK: &str = "* rc
.param r=1k
V1 in 0 PULSE(0 1 0 100p 100p 1n 3n)
R1 in out {r}
C1 out 0 1p
.tran 50p 6n
.print tran v(out)
.end
";

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("zams-flight"));
        fs::write(case.0.join("dut.sp"), deck).unwrap();
        case
    }

    fn sim(&self, args: &[&str]) -> Output {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(["sim", "dut.sp"])
            .args(args)
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        out
    }

    fn records(&self, name: &str) -> Vec<[u8; 48]> {
        let data = fs::read(self.0.join(name)).unwrap();
        let (records, tail) = data.as_chunks();
        assert!(!records.is_empty() && tail.is_empty(), "{name}");
        records.to_vec()
    }

    fn end(&self, name: &str) -> f64 {
        let last = self.records(name).pop().unwrap();
        f64::from_bits(u64::from_le_bytes(last[..8].try_into().unwrap()))
    }

    fn diff(&self, a: &str, b: &str) -> Option<i32> {
        let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/flight_diff.py");
        let out = Command::new("python3")
            .current_dir(&self.0)
            .arg(script)
            .args([a, b])
            .output()
            .unwrap();
        out.status.code()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn recording_hashes_states_without_changing_the_waveform() {
    let c = Case::new(DECK);
    let plain = c.sim(&[]);
    let traced = c.sim(&["--flight-record", "a.zfr"]);
    assert_eq!(plain.stdout, traced.stdout);
    c.sim(&["--flight-record", "b.zfr", "--threads", "4"]);
    assert_eq!(c.diff("a.zfr", "b.zfr"), Some(0));
    assert_eq!(c.end("a.zfr"), 6e-9);
    let mut hashes: Vec<_> = c
        .records("a.zfr")
        .iter()
        .map(|r| r[40..].to_vec())
        .collect();
    let steps = hashes.len();
    hashes.sort();
    hashes.dedup();
    assert_eq!(hashes.len(), steps);
}

#[test]
fn every_sweep_point_keeps_its_own_trace() {
    let c = Case::new(&DECK.replace(".tran", ".step param r list 1k 2k 4k\n.tran"));
    c.sim(&["--flight-record", "run.zfr"]);
    assert!(!c.0.join("run.zfr").exists());
    for (point, r) in ["1k", "2k", "4k"].into_iter().enumerate() {
        let single = Case::new(&DECK.replace("r=1k", &format!("r={r}")));
        single.sim(&["--flight-record", "run.zfr"]);
        assert_eq!(
            c.records(&format!("run.p{point}.zfr")),
            single.records("run.zfr"),
            "point {point}"
        );
    }
    assert!(!c.0.join("run.p3.zfr").exists());
    assert_eq!(c.diff("run.p0.zfr", "run.p1.zfr"), Some(1));
}

#[test]
fn cold_verification_does_not_replace_the_main_trace() {
    let c = Case::new(DECK);
    c.sim(&["--flight-record", "plain.zfr"]);
    let cache = ["--incremental", "--cache-dir", "cache"];
    c.sim(&[&cache[..], &["--flight-record", "first.zfr"]].concat());
    assert_eq!(c.diff("plain.zfr", "first.zfr"), Some(0));
    // The second run resumes and records its suffix. The cold replay that
    // checks it covers the whole interval and would leave a longer trace.
    c.sim(
        &[
            &cache[..],
            &["--verify-cold", "--flight-record", "warm.zfr"],
        ]
        .concat(),
    );
    let (plain, warm) = (c.records("plain.zfr"), c.records("warm.zfr"));
    assert!(warm.len() < plain.len());
    assert_eq!(warm, plain[plain.len() - warm.len()..]);
}

#[test]
fn restarted_runs_record_the_remaining_steps() {
    let c = Case::new(DECK);
    c.sim(&[
        "--flight-record",
        "full.zfr",
        "--save-state",
        "mid.chk",
        "--save-at",
        "3n",
    ]);
    c.sim(&["--restart", "mid.chk", "--flight-record", "tail.zfr"]);
    let (full, tail) = (c.records("full.zfr"), c.records("tail.zfr"));
    assert!(tail.len() < full.len());
    assert_eq!(tail, full[full.len() - tail.len()..]);
}

#[test]
fn flight_diff_self_test_passes() {
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/flight_diff.py");
    let out = Command::new("python3")
        .args([script.as_os_str(), "--self-test".as_ref()])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
}
