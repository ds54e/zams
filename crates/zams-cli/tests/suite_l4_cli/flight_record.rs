use super::{
    json::{self, Json},
    scratch,
};
use std::{fs, process::Command};

fn record(stop: &str, limit_kib: Option<u32>, threads: &str) -> (Json, String, Vec<u8>) {
    let dir = scratch("flight record");
    fs::write(
        dir.join("rc.sp"),
        format!(
            "* rc
V1 in 0 PULSE(0 1 0 1n 1n 5u 10u)
R1 in out 1k
C1 out 0 1n
.tran 1n {stop}
.end
"
        ),
    )
    .unwrap();
    let zams = env!("CARGO_BIN_EXE_zams");
    let mut cmd = if let Some(limit) = limit_kib {
        // Restrict only the child. Both report streams go to pipes.
        let mut shell = Command::new("bash");
        shell.args([
            "-c",
            r#"trap '' XFSZ; ulimit -f "$1" || exit 1; shift; exec "$@""#,
            "flight",
            &limit.to_string(),
            zams,
        ]);
        shell
    } else {
        Command::new(zams)
    };
    let out = cmd
        .current_dir(&dir)
        .args([
            "sim",
            "rc.sp",
            "--probe",
            "v(out)",
            "--flight-record",
            "trace.zfr",
            "--threads",
            threads,
            "--json",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["status"].string(), "COMPLETED");
    let trace = fs::read(dir.join("trace.zfr")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    let artifact = &report["artifacts"].array()[0];
    assert_eq!(artifact["format"].string(), "zfr");
    assert_eq!(artifact["bytes"].number(), trace.len() as f64);
    (report, String::from_utf8(out.stderr).unwrap(), trace)
}

#[test]
fn complete_trace_is_identical_across_threads() {
    let (report, _, trace) = record("10u", None, "1");
    assert!(matches!(
        report["artifacts"].array()[0]["complete"],
        Json::True
    ));
    assert!(report["diagnostics"].array().is_empty());
    assert!(trace.len() > 8192);
    assert_eq!(trace.len() % 48, 0);
    assert!(trace == record("10u", None, "4").2);
}

#[cfg(target_os = "linux")]
fn check_truncation(stop: &str, limit: u32, stage: &str) {
    let (report, stderr, trace) = record(stop, Some(limit), "1");
    assert_eq!(trace.len(), limit as usize * 1024);
    assert!(matches!(
        report["artifacts"].array()[0]["complete"],
        Json::False
    ));
    let diagnostics = report["diagnostics"].array();
    assert_eq!(diagnostics.len(), 1);
    let warning = &diagnostics[0];
    assert_eq!(warning["code"].string(), "FLIGHT_RECORD_INCOMPLETE");
    assert_eq!(warning["severity"].string(), "warning");
    assert!(warning["file"].string().ends_with("trace.zfr"));
    let message = warning["message"].string();
    assert!(
        message.contains(stage) && message.contains("incomplete"),
        "{message}"
    );
    assert_eq!(stderr.matches(message).count(), 1);
}

#[test]
#[cfg(target_os = "linux")]
fn write_error_marks_trace_incomplete() {
    check_truncation("10u", 8, "flight record write");
}

#[test]
#[cfg(target_os = "linux")]
fn whole_record_boundary_still_marks_trace_incomplete() {
    check_truncation("10u", 6, "flight record write");
}

#[test]
#[cfg(target_os = "linux")]
fn final_flush_error_marks_trace_incomplete() {
    check_truncation("60n", 1, "flight record flush");
}
