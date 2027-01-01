//! Faults on the public cmd transport, including the replay of a real CKP4 cut.
#![cfg(unix)]

#[path = "../support/executable.rs"]
mod executable;

use crate::wave_a::{self, json, Bench};
use std::{
    fs::File,
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const PEER: &str = r#"#!/usr/bin/env python3
import hashlib, os, signal, struct, sys, time
from pathlib import Path

signal.alarm(20)
with open("pids", "a") as f:
    print(os.getpid(), file=f)
fault = Path("fault").read_text()
v = "ZAMS_COSIM_RUNNER_V4"
def emit(line):
    print(line, flush=True)

if sys.argv[1:] == ["--protocol"]:
    if fault == "probe_stall":
        print(v, end="", flush=True)
        time.sleep(18)
    if fault == "probe_large":
        emit("?" * 8192)
    emit(v[:-1] + "3" if fault == "v3" else v)
    sys.exit(42 if fault == "probe_exit" else 0)

offer = v + " 07 1000 0 a:I:L:1:0000000000000000 q:O:L:1:0000000000000000"
if fault == "blocked_sense":
    offer = offer.replace(" q:O", " host:I:L:262144:0000000000000000 q:O")
if fault == "bad_header":
    emit("garbage")
    sys.exit()
emit(offer)
digest = input()
assert digest == hashlib.sha256(offer.encode()).hexdigest()
if "--stdio" not in sys.argv:
    # Generated SV harness path, which also carries ordinary DUT bytes.
    emit(v + " " + digest)
    if fault.startswith("sv_inc"):
        for tick in range(6):
            emit(f"ZAMS_COSIM {tick}")
            input()
            if tick == 2 and fault != "sv_inc":
                # A cold retry would see a healthy peer and hide the fault.
                Path("fault").write_text("sv_inc")
                emit("ZAMS_COSIM " + fault.removeprefix("sv_inc_"))
                sys.exit()
            emit(f"ZAMS_COSIM {tick} {tick%2}")
            input()
        sys.exit()
    emit("ZAMS_COSIM 0")
    input()
    if fault == "sv_large":
        emit("ZAMS_COSIM 0 " + "1" * 9000)
    else:
        emit("ZAMS_COSIM 0 0")
        input()
        emit("ZAMS_COSIM?")
    sys.exit()

if fault == "broken_pipe":
    os.close(0)
emit("0"*64 if fault == "digest" else digest)
if fault in ("broken_pipe", "blocked_sense"):
    time.sleep(18)
for tick in range(6):
    request = sys.stdin.readline()
    if not request:
        sys.exit()  # The host rejected the preceding frame.
    sense = bytes.fromhex(request.split(" ")[1])
    assert sense[:13] == struct.pack(">cQI", b"S", tick, 1)
    bit = (tick % 2) ^ (fault == "diverge" and tick == 2)
    drive = struct.pack(">cQIcIQQ", b"D", tick, 1, b"L", 1, bit, 0)
    line = v + " " + drive.hex()
    if tick == 2:
        Path("at_two").touch()
        if fault == "eof":
            sys.exit()
        if fault == "crash_once":
            Path("fault").write_text("ok")
            os._exit(42)
        if fault in ("42", "137"):
            os._exit(int(fault))
        if fault == "kill":
            os.kill(os.getpid(), signal.SIGKILL)
        if fault == "partial":
            print(line, end="", flush=True)
            sys.exit()
        if fault == "short":
            line = line[:-2]
        if fault == "hex":
            line = line[:-2] + "gg"
        if fault == "odd":
            line = line[:-1]
        if fault == "large":
            print(line + "0"*4096, end="", flush=True)
            time.sleep(18)
        if fault in ("w", "x"):
            line = v + " " + struct.pack(">cQ", fault.encode(), tick).hex()
    emit(line)
assert not sys.stdin.buffer.read()
if fault == "tail":
    emit(v + " 00")
if fault == "late_exit":
    sys.exit(42)
if fault == "late_stall":
    while True:
        print("still running", file=sys.stderr, flush=True)
        time.sleep(0.25)
"#;

fn bench() -> Bench {
    let b = Bench::new();
    b.put("map.json", wave_a::MAP);
    b.put(
        "d.sp",
        "peer\nVdd vdd 0 1\nV1 a 0 0\nR1 q 0 1k\n.tran 1p 5p\n.end\n",
    );
    executable::write(&b.0.join("peer"), PEER).unwrap();
    b
}

fn run(b: &Bench, fault: &str, extra: &[&str], reason: &str) -> json::Json {
    b.put("fault", fault);
    b.put("pids", "");
    let backend = if fault.starts_with("sv_") {
        ["--digital-backend", "sv-cmd", "--digital-bin"]
    } else {
        ["--digital-backend", "cmd", "--digital-bin"]
    };
    // Keep diagnostics off pipes so even a leaked descriptor cannot hang the test.
    let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .args([
            "cosim",
            "d.sp",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--mode",
            "sampled",
            "--json",
        ])
        .args(backend)
        .arg("./peer")
        .args(extra)
        .stdout(File::create(b.0.join("out")).unwrap())
        .stderr(File::create(b.0.join("err")).unwrap())
        .spawn()
        .unwrap();
    let start = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break status;
        }
        if start.elapsed() > Duration::from_secs(12) {
            let _ = child.kill();
            let _ = child.wait();
            panic!("hung cosim during {fault}");
        }
        thread::sleep(Duration::from_millis(10));
    };
    let stdout = String::from_utf8(b.read("out")).unwrap();
    let stderr = String::from_utf8_lossy(&b.read("err")).into_owned();
    let context = format!("{fault} {status} {stdout} {stderr}");
    if reason.starts_with("timed out") {
        assert!(start.elapsed() >= Duration::from_secs(5), "{context}");
    }
    assert!(
        !context.contains("panicked") && !context.contains("Traceback"),
        "{context}"
    );
    let doc = json::parse(&stdout);
    assert_eq!(doc["schema"].string(), "zams.result/3", "{context}");
    assert_eq!(
        doc["exit_code"].number(),
        f64::from(status.code().unwrap()),
        "{context}"
    );
    if reason.is_empty() {
        assert!(status.success(), "{context}");
    } else {
        assert!(matches!(status.code(), Some(3 | 4)), "{context}");
        assert_eq!(doc["status"].string(), "ERROR", "{context}");
        assert!(
            doc["diagnostics"].array().iter().any(
                |d| d["severity"].string() == "error" && d["message"].string().contains(reason)
            ),
            "{context}"
        );
        for artifact in doc["artifacts"].array() {
            assert!(
                matches!(artifact["complete"], json::Json::False),
                "{context}"
            );
        }
    }
    let pids = String::from_utf8(b.read("pids")).unwrap();
    assert!(!pids.is_empty(), "{context}");
    for pid in pids.lines() {
        let alive = Command::new("/bin/kill")
            .args(["-0", pid])
            .stderr(Stdio::null())
            .status()
            .unwrap();
        assert!(!alive.success(), "{fault} left peer {pid} behind");
    }
    doc
}

#[test]
fn mid_step_truncation_eof_and_closed_stdin() {
    for (fault, reason) in [
        ("partial", "missing LF"),
        ("short", "truncated"),
        ("eof", "EOF awaiting Drive"),
        ("broken_pipe", "V4 Sense"),
    ] {
        run(&bench(), fault, &[], reason);
    }
}

#[test]
fn crashed_peer_is_reaped_and_prefix_is_incomplete() {
    for (fault, reason) in [
        ("42", "exit status: 42"),
        ("137", "exit status: 137"),
        ("kill", "signal: 9"),
    ] {
        let b = bench();
        let result = run(&b, fault, &[], reason);
        assert!(b.0.join("at_two").exists());
        assert_eq!(result["artifacts"].array().len(), 2);
    }
}

#[test]
fn handshake_and_frame_errors_are_fatal() {
    for (fault, reason) in [
        ("v3", "COSIM-RUNNER-UPGRADE"),
        ("probe_exit", "protocol mismatch"),
        ("probe_large", "oversized"),
        ("bad_header", "protocol mismatch"),
        ("digest", "protocol mismatch"),
        ("hex", "lowercase hex"),
        ("odd", "truncated V4 hex"),
        ("large", "oversized"),
        ("sv_large", "frame size limit"),
        ("sv_header", "protocol frame header"),
        ("tail", "after final Drive"),
        ("late_exit", "exit status: 42"),
    ] {
        run(&bench(), fault, &[], reason);
    }
}

#[test]
fn deadlines_cover_probe_partial_frames_and_final_eof() {
    // Slow simulation frames and layout stalls use short injected budgets in pipe.rs.
    run(
        &bench(),
        "probe_stall",
        &[],
        "timed out waiting for runner stdout",
    );
    let b = bench();
    run(
        &b,
        "late_stall",
        &[],
        "timed out waiting for EOF after final Drive",
    );
    assert!(String::from_utf8_lossy(&b.read("err")).contains("still running"));
}

#[test]
fn peer_that_never_reads_a_large_sense_cannot_block_a_write() {
    let b = bench();
    let host = format!(
        r#""host":[{{"port":"host","width":262144,"init":"{}"}}],"a2d""#,
        "0".repeat(262144)
    );
    b.put(
        "dut.sv",
        "module dut(input logic a, input logic [262143:0] host, output logic q); assign q = a; endmodule\n",
    );
    b.put("map.json", &wave_a::MAP.replace("\"a2d\"", &host));
    run(
        &b,
        "blocked_sense",
        &["--no-wave"],
        "timed out waiting for digital peer to read",
    );
}

#[test]
fn incremental_replay_does_not_retry_a_crash_as_a_cache_miss() {
    let b = bench();
    run(&b, "ok", &["--incremental"], "");
    run(&b, "crash_once", &["--incremental"], "exit status: 42");
    run(&b, "ok", &["--incremental"], "");
}

#[test]
fn malformed_sv_replay_is_not_a_cache_miss() {
    let b = bench();
    let args = ["--incremental"];
    run(&b, "sv_inc", &args, "");
    for (fault, reason) in [
        ("sv_inc_+2 0", "invalid SV protocol tick"),
        ("sv_inc_2 ?", "invalid V4 controller vector"),
        ("sv_inc_2 0 xyz", "invalid replay frame layout"),
    ] {
        run(&b, fault, &args, reason);
    }
    run(&b, "sv_inc", &args, "");
}

#[test]
fn checkpoint_replay_rejects_truncation_corruption_and_unsolicited_snapshots() {
    let b = bench();
    run(
        &b,
        "w",
        &["--save-at", "2ps", "--save-state", "cut"],
        "expected V4 Drive tag",
    );
    assert!(!b.0.join("cut").exists());
    run(&b, "ok", &["--save-at", "3ps", "--save-state", "cut"], "");
    let saved = b.read("cut");
    let recordings = || [b.read("cosim.zwf"), b.read("cosim.events")];
    let original = recordings();
    let restore = ["--restart", "cut"];
    // CKP4 replays Sense/Drive. A native W or X reply cannot replace a Drive.
    for (fault, detail) in [
        ("partial", "missing LF"),
        ("diverge", "expected drives"),
        ("eof", "EOF awaiting Drive"),
        ("w", "expected V4 Drive tag"),
        ("x", "expected V4 Drive tag"),
    ] {
        let error = run(&b, fault, &restore, "COSIM-RESTORE-DIVERGED");
        assert!(
            error["diagnostics"]
                .array()
                .iter()
                .any(|d| d["message"].string().contains(detail)),
            "{error:?}"
        );
        assert_eq!(saved, b.read("cut"));
        assert_eq!(original, recordings());
    }
    run(&b, "ok", &restore, "");
    assert_eq!(original, recordings());
}
