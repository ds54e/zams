use super::{executable, inverter, rnm::mixed_fixture, success, xezim, Bench};
use std::path::PathBuf;

pub(super) fn peers() -> Vec<(&'static str, PathBuf)> {
    let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
    peers.extend(xezim::binary().map(|exe| ("xezim", exe)));
    peers
}

#[test]
fn sampled_split_real_matches_sv_and_restores_across_backends() {
    split_real("sampled");
}

#[test]
fn event_split_real_matches_sv_and_restores_across_backends() {
    split_real("event");
}

fn split_real(mode: &str) {
    let peers = peers();
    for tick in ["1ps", "100fs", "10fs"] {
        let b = mixed_fixture();
        let options = ["--mode", mode, "--tick", tick];
        for (writer, bin) in &peers {
            let backend = [
                "--digital-backend",
                writer,
                "--digital-bin",
                bin.to_str().unwrap(),
            ];
            for sync in ["sv", "vpi"] {
                let id = format!("{writer}-{sync}");
                let flags = ["--sync", sync, "--save-at", "6ps", "--save-state", &id];
                b.recording(
                    "mixed.sp",
                    "sar",
                    &id,
                    &[&options[..], &backend, &flags].concat(),
                );
                if sync == "vpi" {
                    assert!(b.bytes(&id).starts_with(b"ZAMSCOSIMCKP5"));
                }
                let other = if sync == "sv" { "vpi" } else { "sv" };
                let restore = ["--sync", other, "--restart", &id];
                let restored = format!("{id}-on-{other}");
                b.recording(
                    "mixed.sp",
                    "sar",
                    &restored,
                    &[&options[..], &backend, &restore].concat(),
                );
                for ext in ["events", "zwf"] {
                    assert_eq!(
                        b.bytes(&format!("{id}.{ext}")),
                        b.bytes(&format!("{restored}.{ext}"))
                    );
                }
            }
        }
        for (reader, bin) in &peers {
            let writer = reader;
            let flags = [
                "--sync",
                "auto",
                "--digital-backend",
                reader,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--restart",
                &format!("{writer}-vpi"),
            ];
            b.recording("mixed.sp", "sar", reader, &[&options[..], &flags].concat());
            for ext in ["zwf", "events"] {
                let expected = b.bytes(&format!("icarus-sv.{ext}"));
                for suffix in ["", "-sv", "-vpi"] {
                    assert!(
                        expected == b.bytes(&format!("{reader}{suffix}.{ext}")),
                        "{tick} {reader}{suffix} {ext}"
                    );
                }
            }
        }
    }
}

#[test]
fn sampled_change_limit_and_stdout_isolation() {
    change_limit("sampled");
}

#[test]
fn event_change_limit_and_stdout_isolation() {
    change_limit("event");
}

fn change_limit(mode: &str) {
    for (backend, bin) in peers() {
        let b = Bench::new();
        inverter(&b);
        for count in [63, 64] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output logic drv=0);
    integer changes=0;
    initial $display(\"ZAMS_COSIM 0 UNSETTLED\");
    always @(posedge cmp or drv) if (cmp && changes < {count}) begin
        changes = changes + 1;
        drv <= ~drv;
    end
endmodule"
                ),
            );
            let out = b.cosim(
                "inverter.cir",
                &[
                    "--mode",
                    mode,
                    "--sync",
                    "vpi",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--wave-out",
                    &format!("w{count}"),
                    "--event-log",
                    &format!("e{count}"),
                ],
            );
            if count == 63 {
                assert!(success(out).contains("ZAMS_COSIM 0 UNSETTLED"));
            } else {
                assert!(!out.status.success());
                assert!(
                    String::from_utf8_lossy(&out.stderr).contains("COSIM-OSC"),
                    "{out:?}"
                );
                assert_eq!(out.status.code(), Some(4));
                assert_eq!(b.0.join("w64").exists(), b.0.join("e64").exists());
                if b.0.join("w64").exists() {
                    assert!(b.wave("w64").rows() > 0);
                }
            }
        }
    }
}

#[test]
fn high_time_word_four_states_and_negative_zero() {
    let b = Bench::new();
    b.put(
        "pad.sp",
        "high time\nVdd vdd 0 1\nRp p 0 1k\nRn n 0 1k\n.tran 1u 11u\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":5000000,"ports":{"d2a":[{"node":"p","port":"q"}],
        "d2a_real":[{"node":"n","port":"drive","r_ohm":1}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1us/1fs
module sar(output reg q = 0, output reg [63:0] drive = 64'h0000000000000001);
    initial begin #5 q <= 1'bx; drive <= 64'h8000000000000000; #5 q <= 1'bz; end
endmodule"#,
    );
    let args = ["--mode", "sampled", "--tick", "10fs"];
    b.recording(
        "pad.sp",
        "sar",
        "sv",
        &[&args[..], &["--sync", "sv"]].concat(),
    );
    let expected = String::from_utf8(b.bytes("sv.events")).unwrap();
    assert!(
        expected.contains("8000000000000000")
            && expected.contains("\tq\tx")
            && expected.contains("\tq\tz"),
        "{expected}"
    );
    for (backend, bin) in peers() {
        let flags = [
            "--sync",
            "vpi",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin.to_str().unwrap(),
        ];
        b.recording("pad.sp", "sar", backend, &[&args[..], &flags].concat());
        assert_eq!(b.bytes(&format!("{backend}.events")), expected.as_bytes());
        assert!(b.bytes(&format!("{backend}.zwf")) == b.bytes("sv.zwf"));
    }
}

#[test]
fn unsupported_sync_and_missing_or_broken_compiler_fail_closed() {
    use std::{fs, os::unix::fs::PermissionsExt, process::Command};
    let b = Bench::new();
    inverter(&b);
    for (args, why) in [
        (&["--sync", "bad"][..], "--sync"),
        (
            &[
                "--mode",
                "sampled",
                "--sync",
                "vpi",
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "/bin/true",
            ],
            "cmd",
        ),
    ] {
        let out = b.cosim("inverter.cir", args);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(why),
            "{out:?}"
        );
    }
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&b.0)
        .args(
            "cosim --netlist inverter.cir --sv dut.sv --top sar --connect map.json"
                .split_whitespace(),
        )
        .args(["--mode", "sampled", "--sync", "vpi"])
        .args(["--digital-backend", "icarus", "--digital-bin", "iverilog"]);
    let out = cmd.env("PATH", &b.0).output().unwrap();
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("cc"),
        "{out:?}"
    );
    b.put(
        "cc",
        "#!/bin/sh\nwhile [ \"$1\" != -o ]; do shift; done\necho broken > \"$2\"\n",
    );
    fs::set_permissions(b.0.join("cc"), fs::Permissions::from_mode(0o700)).unwrap();
    let out = cmd
        .env(
            "PATH",
            format!("{}:{}", b.0.display(), std::env::var("PATH").unwrap()),
        )
        .output()
        .unwrap();
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("VPI startup failed"),
        "{out:?}"
    );
    assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
}

#[test]
fn event_glitches_and_64_bit_timer_carry() {
    let b = Bench::new();
    b.put(
        "pad.sp",
        "timer carry\nVdd vdd 0 1\nRp p 0 1k\nRn n 0 1k\n.tran 1u 14u\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"node":"p","port":"q"}],
        "d2a_real":[{"node":"n","port":"drive","r_ohm":1}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1fs/1fs
module sar(output reg q = 0, output reg [63:0] drive = 64'h0000000000000001);
    // Both pulses return to zero before sampling but must each cause an OPEN.
    initial begin #1 q <= 1; #2 q <= 0; #997 q <= 1; end
    always @(posedge q) if ($time == 1000) q <= 0;
    initial begin
        #(64'd4294967295) drive <= 64'h8000000000000000;
        #2 q <= 1'bx;
        #(64'd4294967296) q <= 1'bz;
    end
endmodule"#,
    );
    let mut baseline = None;
    for (backend, bin) in peers() {
        let options = [
            "--mode",
            "event",
            "--sync",
            "vpi",
            "--tick",
            "10fs",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin.to_str().unwrap(),
        ];
        let report = b.recording("pad.sp", "sar", backend, &options);
        assert!(report.contains("ipc_exchanges=6\n"), "{report}");
        let log = String::from_utf8(b.bytes(&format!("{backend}.events"))).unwrap();
        for edge in [
            "429496730.0000000000000000\td2a_real\tdrive\t8000000000000000",
            "429496730.0000000000000000\td2a\tq\tx",
            "858993460.0000000000000000\td2a\tq\tz",
        ] {
            assert!(log.contains(edge), "{log}");
        }
        let trace = (log, b.bytes(&format!("{backend}.zwf")));
        assert!(baseline.get_or_insert_with(|| trace.clone()) == &trace);
    }
}

#[test]
fn event_oscillation_before_open_and_split_feedback_fail_closed() {
    for (backend, bin) in peers() {
        let options = [
            "--sync",
            "vpi",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin.to_str().unwrap(),
        ];
        let b = Bench::new();
        inverter(&b);
        b.put(
            "dut.sv",
            r#"`timescale 1fs/1fs
module sar(input cmp,rail,zero, output reg drv=0);
    initial #1 drv <= 1;
    always @(drv) if ($time != 0) drv <= ~drv;
endmodule"#,
        );
        let check = |path, message: &str| {
            let out = b.cosim(path, &options);
            assert!(
                !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(message),
                "{out:?}"
            );
            assert_eq!(out.status.code(), Some(4));
            if path == "inverter.cir" {
                // No committed interval before the peer oscillated.
                assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
            } else {
                assert!(b.0.join("cosim.events").exists() && b.wave("cosim.zwf").rows() > 0);
            }
        };
        check(
            "inverter.cir",
            "COSIM-OSC: cosim drives did not settle at 1 ps",
        );
        b.put(
            "pad.sp",
            "pad\nVdd vdd 0 1\nRpull vdd p 2k\n.tran 1p 100p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"io":[{"out":"o","oe":"e","in":"i","node":"p"}]}}}"#,
        );
        b.put(
            "dut.sv",
            "module sar(output o,e,input i); assign e=1; assign o=~i; endmodule",
        );
        check("pad.sp", "COSIM-OSC: i at 32 ps");
    }
}

#[test]
fn restore_mutes_through_cut_ack_and_resumes_immediately() {
    for (backend, bin) in peers() {
        for mode in ["event", "sampled"] {
            let b = Bench::new();
            inverter(&b);
            b.put(
                "dut.sv",
                r#"`timescale 1fs/1fs
module sar(input cmp,rail,zero, output reg drv=0);
    initial begin
        $display("prefix");
        #1000 drv <= 1;
        $write("cut-text");
        #1 $display("suffix");
    end
endmodule"#,
            );
            let args = [
                "--mode",
                mode,
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
            ];
            let save = ["--sync", "vpi", "--save-at", "1ps", "--save-state", "image"];
            let cold = b.recording("inverter.cir", "sar", "cold", &[&args[..], &save].concat());
            assert!(
                cold.contains("prefix") && cold.contains("cut-text") && cold.contains("suffix"),
                "{cold}"
            );
            let restore = ["--sync", "vpi", "--restart", "image"];
            let hot = b.recording(
                "inverter.cir",
                "sar",
                "hot",
                &[&args[..], &restore].concat(),
            );
            assert!(
                !hot.contains("prefix") && !hot.contains("cut-text"),
                "{backend} {mode}: {hot}"
            );
            assert_eq!(hot.matches("suffix").count(), 1, "{backend} {mode}: {hot}");
        }
    }
}

#[test]
fn sampled_sv_unsettled_before_open_is_an_oscillation() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    b.put(
        "peer",
        &super::handshaking_peer("#!/bin/sh\necho 'ZAMS_COSIM 0 UNSETTLED'\n"),
    );
    std::fs::set_permissions(b.0.join("peer"), std::fs::Permissions::from_mode(0o700)).unwrap();
    let out = b.cosim(
        "inverter.cir",
        &[
            "--mode",
            "sampled",
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "./peer",
        ],
    );
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("COSIM-OSC"),
        "{out:?}"
    );
}

// Substitute a controlled peer for vvp after compiling the real Icarus image.
// This exercises CLI negotiation, framing and publication through the Unix socket.
fn socket_bench() -> Bench {
    let b = Bench::new();
    b.put(
        "pad.sp",
        "pad\nVdd vdd 0 1\nR1 p 0 1k\n.tran 1p 128p\n.end\n",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(output wire d); assign d = 0; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"p"}]}}}"#,
    );
    executable::write(&b.0.join("compiler"), "#!/bin/sh\nexec iverilog \"$@\"\n").unwrap();
    b
}

fn socket_run(b: &Bench, script: &str, id: &str, observe: bool) -> std::process::Output {
    let (mask, paths) = if observe {
        ("27", " #0:64")
    } else {
        ("07", "")
    };
    let peer = format!(
        r#"#!/usr/bin/env python3
import os, socket
path = os.environ["ZAMS_VPI_SOCK"]
if path == "inherited":
    fd = 0
else:
    sock = socket.socket(socket.AF_UNIX)
    sock.connect(path)
    fd = sock.fileno()
reader = os.fdopen(fd, "rb", closefd=False)
def check(ok):
    if not ok:
        raise AssertionError("unexpected VPI exchange")
def send(data):
    check(os.write(fd, data) == len(data))
def handshake():
    import hashlib
    offer=b"ZAMS_COSIM_RUNNER_V4 {mask} 1000 0 d:O:L:1:0000000000000000{paths}"
    send(b"ZAMS_COSIM_RUNNER_")
    send(b"V4\n"+offer+b"\n")
    digest=reader.readline()
    check(digest.strip()==hashlib.sha256(offer).hexdigest().encode())
    send(b"ZAMS_COSIM_RUNNER_V4 "+digest)
def reply():
    line = reader.readline()
    check(line.endswith(b"\n"))
    return int(line)
{script}
"#
    );
    executable::write(&b.0.join("vvp"), &peer).unwrap();
    let wave = format!("{id}.zwf");
    let events = format!("{id}.events");
    let mut args = vec![
        "--mode",
        "event",
        "--sync",
        "vpi",
        "--digital-backend",
        "icarus",
        "--digital-bin",
        "./compiler",
        "--max-step",
        "1p",
        "--wave-out",
        &wave,
        "--event-log",
        &events,
    ];
    if observe {
        args.extend(["--observe", "d"]);
    }
    b.cosim("pad.sp", &args)
}

#[test]
fn v060_unix_socket_vpi_v1_private_renewals_preserve_public_events_and_wave() {
    let b = socket_bench();
    for (id, advertise) in [("legacy", "False"), ("renew", "True")] {
        let script = format!(
            r#"
renew = {advertise}
handshake()
ad = b"ZAMS_COSIM_RENEW_V4\n" if renew else b""
send(ad + b"ZAMS_COSIM 0\nZAMS_COSIM 0 0\n")
check(reply() == 0)
check(reply() > 2)
# Preempt the initial reservation and force shorter, renewable slices.
send(b"ZAMS_COSIM 2\nZAMS_COSIM 2 1\n")
check(reply() == 0)
grant = reply()
check((grant < 0) == renew)
tick = 2
while grant < 0:
    check(tick < -grant < 128)
    tick = -grant
    send(f"ZAMS_COSIM {{tick}} REN".encode())
    send(b"EW\n")
    grant = reply()
check(grant == 128)
send(b"ZAMS_COSIM 128\nZAMS_COSIM 128 0\n")
check(reply() == 0)
check(reply() == 128)
"#
        );
        let report = success(socket_run(&b, &script, id, false));
        assert!(report.contains("ipc_exchanges=3\n"), "{report}");
        let renewals = report
            .lines()
            .find_map(|s| s.strip_prefix("private_renewals="))
            .unwrap()
            .parse::<u64>()
            .unwrap();
        assert_eq!(renewals > 0, id == "renew", "{report}");
    }
    let log = b.bytes("renew.events");
    assert!(std::str::from_utf8(&log)
        .unwrap()
        .contains("2.0000000000000000\td2a\td\t1"));
    assert_eq!(log, b.bytes("legacy.events"));
    assert_eq!(b.bytes("renew.zwf"), b.bytes("legacy.zwf"));
}

#[test]
fn v060_unix_socket_vpi_v1_rejects_bad_banner_renewals_and_truncated_drive() {
    let b = socket_bench();
    for (script, why) in [
        (
            r#"send(b"ZAMS_COSIM_VPI_V2\n")
reader.read()"#,
            "invalid ZAMS_COSIM_RUNNER_V4 banner",
        ),
        (
            r#"handshake()
send(b"ZAMS_COSIM_RENEW_V4\nZAMS_COSIM_RENEW_V4\n")
reader.read()"#,
            "unexpected cosim renewal advertisement",
        ),
        (
            r#"handshake()
send(b"ZAMS_COSIM_RENEW_V4\nZAMS_COSIM 0\nZAMS_COSIM 0 0\n")
check(reply() == 0 and reply() > 2)
send(b"ZAMS_COSIM 2\nZAMS_COSIM 2 1\n")
check(reply() == 0)
grant = reply()
check(grant < -2)
send(f"ZAMS_COSIM {-grant - 1} RENEW\n".encode())"#,
            "unexpected private renewal",
        ),
        (
            r#"handshake()
send(b"ZAMS_COSIM 0\n")
check(reply() == 0)
send(b"ZAMS_COSIM 0 1")"#,
            "missing LF",
        ),
    ] {
        let out = socket_run(&b, script, "bad", false);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(why),
            "{out:?}"
        );
        assert_eq!(
            b.0.join("bad.zwf").exists(),
            b.0.join("bad.events").exists()
        );
        if b.0.join("bad.zwf").exists() {
            assert!(b.wave("bad.zwf").rows() > 0, "empty prefix after {why}");
            for path in ["bad.zwf", "bad.events"] {
                std::fs::remove_file(b.0.join(path)).unwrap();
            }
        }
    }
}

fn delta_case(dut: &str, expected: Option<&str>) {
    let b = Bench::new();
    b.put("delta.sp", "delta\nVdd vdd 0 1\nVen en 0 PWL(0 0 2p 0 3p 1)\nR1 q 0 1k\nR2 qb 0 1k\n.tran 1p 8p\n.end\n");
    b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"en","node":"en"}],"d2a":[{"port":"qb","node":"qb"},{"port":"q","node":"q"}]}}}"#);
    b.put("dut.sv", dut);
    for sync in ["sv", "vpi"] {
        let out = b.cosim("delta.sp", &["--sync", sync, "--digital-backend", "icarus"]);
        let err = String::from_utf8_lossy(&out.stderr);
        if let Some(pins) = expected {
            assert_eq!(out.status.code(), Some(4), "{out:?}");
            let diagnostic = err.split_once("COSIM-OSC: ").unwrap().1;
            let (line, detail) = diagnostic.split_once('\n').unwrap();
            let time = line
                .strip_prefix("cosim drives did not settle at ")
                .unwrap();
            assert!(
                detail.starts_with(&format!(
                    "time={time} delta_iterations=64 oscillating_pins=[{pins}]"
                )),
                "{err}"
            );
            assert!(
                detail.contains("q=0101") || detail.contains("q=1010"),
                "{err}"
            );
            assert!(detail.contains("x_toggle=false"), "{err}");
        } else {
            assert!(
                out.status.success() && !err.contains("COSIM-OSC"),
                "{out:?}"
            );
        }
    }
}

#[test]
fn delta_missing_last_vpi_sample_still_reports_unsettled() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        r#"`timescale 1fs/1fs
module sar(input cmp,rail,zero, output reg drv=0);
    initial #1 drv <= 1;
    always @(drv) if ($time != 0) drv <= ~drv;
endmodule"#,
    );
    // Hide only the fourth register from VPI to catch partial sample frames.
    executable::write(
        &b.0.join("compiler"),
        r#"#!/bin/sh
set -e
for src do
    case "$src" in
        */cosim.sv)
            sed 's/osc_3/hidden_sample/g' "$src" > "$src.tmp"
            mv "$src.tmp" "$src"
            ;;
    esac
done
exec iverilog "$@"
"#,
    )
    .unwrap();
    let out = b.cosim(
        "inverter.cir",
        &[
            "--sync",
            "vpi",
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "./compiler",
        ],
    );
    let log = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(4), "{log}");
    assert!(
        log.contains("COSIM-OSC: cosim drives did not settle at 1 ps"),
        "{log}"
    );
    assert!(log.contains("oscillating_pins=[] recent=[]"), "{log}");
}

#[test]
fn delta_nand_feedback_after_enable() {
    // At en=0 the unconditional primitive establishes q=1. The other
    // output remains X throughout the oscillation.
    delta_case(
        "module sar(input en, output q, qb); nand(q,en,q); assign qb=1'bx; endmodule",
        Some("q"),
    );
}

#[test]
fn delta_latch_simultaneous_release() {
    // Compute from the same old pair, then publish both updates together.
    delta_case(
        "module sar(input en, output reg q=1, qb=1);
        always @(en or q or qb) begin
            q <= ~(en & qb);
            qb <= ~(en & q);
        end
    endmodule",
        Some("q,qb"),
    );
}

#[test]
fn delta_fixed_unknown_is_quiescent() {
    delta_case(
        "module sar(input en, output q, qb); assign q=1'bx; assign qb=en; endmodule",
        None,
    );
}

#[test]
fn issue_1373_vpi_runs_delays_started_by_a_receiver_edge() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "One receiver edge\nVdd vdd 0 1\nVa a 0 PWL(0 0 100p 0 101p 1)\nRq q 0 1k\n.tran 10p 1n\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    for (backend, bin) in peers() {
        let sources = [
            "dut.sv",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin.to_str().unwrap(),
        ];
        for (process, delay, count) in [
            ("always @(posedge a) #3 q = 1;", 3, 1),
            (
                "initial begin @(posedge a); forever #100 q = ~q; end",
                100,
                8,
            ),
        ] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1fs
module sar(input logic a, output logic q);
  initial q = 0;
  {process}
endmodule"
                ),
            );
            for (flags, start, scale) in [
                (["--sync", "vpi"], 101, 1),
                (["--tick", "1fs"], 100667, 1000),
            ] {
                b.compare_recordings(&sources, &flags, &["4", "8"]);
                let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
                let edges: Vec<_> = log
                    .lines()
                    .filter(|s| s.contains("\td2a\tq\t") && !s.starts_with("0."))
                    .collect();
                let expected: Vec<_> = (1..=count)
                    .map(|i| {
                        let tick = start + i * delay * scale;
                        format!("{tick}.0000000000000000\td2a\tq\t{}", i % 2)
                    })
                    .collect();
                assert_eq!(edges, expected, "{backend} {flags:?} {process}\n{log}");
            }
        }
    }
}

fn observe_fixture() -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "Observe\nVdd vdd 0 1\nV1 a 0 0\nR1 q 0 1k\n.tran 1p 10p\n.end\n",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"q","node":"q"}]}}}"#);
    b.put(
        "dut.sv",
        "`timescale 1fs/1fs
module leaf;
    reg clk;
    initial begin clk = 0; forever #2500 clk = ~clk; end
    reg stage = 0, mirror = 0, glitch = 0;
    always @(posedge clk) begin
        glitch = 1; glitch = 0;
        stage <= ~stage;
    end
    always @(stage) mirror <= stage;
endmodule
module sar(input wire a, output wire q, inout wire pad);
    assign q = a;
    leaf u();
    reg [71:0] wide = {18{4'b10xz}};
    real r;
    initial begin r = 1.5; #3123 r = 0.25; end
endmodule",
    );
    b
}

#[test]
fn observe_is_read_only_settled_and_independent_of_selection_order() {
    let expected = format!(
        "#zams.observe/1\n0\ta\t0\n0\tpad\tz\n0\tq\t0\n0\tr\tr3ff8000000000000\n\
         0\tu.clk\t0\n0\tu.glitch\t0\n0\tcopy\t0\n0\twide\t{}\n\
         2500\tu.clk\t1\n2500\tcopy\t1\n3123\tr\tr3fd0000000000000\n5000\tu.clk\t0\n\
         7500\tu.clk\t1\n7500\tcopy\t0\n10000\tu.clk\t0\n",
        "10xz".repeat(18)
    );
    for (backend, bin) in peers() {
        for (mode, tick) in [("event", "1ps"), ("sampled", "1fs")] {
            let b = observe_fixture();
            let args = [
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--mode",
                mode,
                "--tick",
                tick,
                "--json",
            ];
            let run = |extra: &[&str]| {
                let text = success(b.cosim("dut.sp", &[&args[..], extra].concat()));
                super::json::parse(&text)
            };
            let baseline = run(&["--sync", "vpi"]);
            assert!(!b.0.join("cosim.observe").exists());
            let wave = b.bytes("cosim.zwf");
            let events = b.bytes("cosim.events");
            let mut hashes = None;
            for options in [
                &[
                    "--observe",
                    "wide,u.glitch,q,r",
                    "--observe",
                    "pad,a,u.clk,copy=u.mirror",
                ][..],
                &[
                    "--sync",
                    "vpi",
                    "--observe",
                    "copy=u.mirror,u.clk,a,pad,r,q,u.glitch,wide",
                ],
            ] {
                let observed = run(options);
                assert_eq!(b.bytes("cosim.zwf"), wave);
                assert_eq!(b.bytes("cosim.events"), events);
                for key in [
                    "committed_trajectory_hash",
                    "event_log_hash",
                    "structure_sha256",
                ] {
                    assert_eq!(
                        observed["summary"][key].string(),
                        baseline["summary"][key].string()
                    );
                }
                let digest = ["observe_log_hash", "observe_sha256"]
                    .map(|k| observed["summary"][k].string().to_owned());
                assert_eq!(&digest, hashes.get_or_insert_with(|| digest.clone()));
                assert_eq!(
                    String::from_utf8(b.bytes("cosim.observe")).unwrap(),
                    expected,
                    "{backend} {mode}"
                );
            }
            success(b.run(&[
                "wave",
                "query",
                "--events",
                "cosim.events",
                "--observe",
                "cosim.observe",
                "--signal",
                "u.clk",
                "--json",
            ]));
        }
    }
}

#[test]
fn observe_rejects_bad_selections_and_silent_vpi_startup_failure() {
    let b = observe_fixture();
    for selection in [
        "a,a",
        "a,other=a",
        "same=a,same=q",
        "u..clk",
        "u.missing",
        "a[0]",
        "a,",
    ] {
        let out = b.cosim(
            "dut.sp",
            &["--digital-backend", "icarus", "--observe", selection],
        );
        assert!(!out.status.success(), "{selection}");
    }
    b.put(
        "dut.sv",
        "module sar(input a,output q); wire [7:0] arr[0:2]; assign q=a; endmodule",
    );
    let out = b.cosim(
        "dut.sp",
        &["--digital-backend", "icarus", "--observe", "arr"],
    );
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("array"),
        "{out:?}"
    );

    let b = socket_bench();
    executable::write(
        &b.0.join("vvp"),
        "#!/bin/sh\necho '[VPI] failed to load' >&2\nexit 0\n",
    )
    .unwrap();
    let out = b.cosim(
        "pad.sp",
        &[
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "./compiler",
            "--observe",
            "d",
        ],
    );
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("before VPI handshake"),
        "{out:?}"
    );
}

#[test]
fn observe_reports_abandoned_read_only_slot_on_xezim() {
    let Some(bin) = xezim::binary() else { return };
    let b = observe_fixture();
    b.put(
        "dut.sv",
        "`timescale 1fs/1fs
module sar(input a, output q);
    assign q = a;
    reg clk;
    initial begin clk = 0; forever #2500 clk = ~clk; end
    initial begin @(posedge clk); $finish; end
endmodule",
    );
    let out = b.cosim(
        "dut.sp",
        &[
            "--digital-backend",
            "xezim",
            "--digital-bin",
            bin.to_str().unwrap(),
            "--observe",
            "clk",
        ],
    );
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("incomplete final VPI observation"),
        "{out:?}"
    );
    if let Ok(log) = std::fs::read_to_string(b.0.join("cosim.observe")) {
        assert!(!log.contains("2500\t"));
    }
}

#[test]
fn observe_verilator_uses_the_two_state_dpi_harness() {
    let b = observe_fixture();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input a,output q);
    reg state=0;
    initial begin #3 state=1; #4 state=0; end
    assign q=a;
endmodule",
    );
    let observe = [
        "--observe",
        "state,a",
        "--observe-out",
        "rtl.observe",
        "--digital-backend",
    ];
    super::retired::check(&b.cosim("dut.sp", &[&observe[..], &["verilator"]].concat()));
    assert!(!b.0.join("rtl.observe").exists());
    // A four-state backend records the same two-state design.
    success(b.cosim("dut.sp", &[&observe[..], &["icarus"]].concat()));
    assert_eq!(
        b.bytes("rtl.observe"),
        b"#zams.observe/1\n0\ta\t0\n0\tstate\t0\n3000\tstate\t1\n7000\tstate\t0\n"
    );
}

#[test]
fn observe_requires_a_matching_schema_before_open() {
    for (record, reason) in [
        ("ZAMS_COSIM 0", "missing VPI observation startup schema"),
        (
            "ZAMS_COSIM_OBS SCHEMA zams.port-schema/1 1 d:input:logic:1",
            "port schema mismatch",
        ),
        (
            "ZAMS_COSIM_OBS SCHEMA zams.port-schema/1 1 d:output:logic:2",
            "port schema mismatch",
        ),
        (
            "ZAMS_COSIM_OBS SCHEMA zams.port-schema/1 1 d:output:real:64",
            "port schema mismatch",
        ),
        (
            "ZAMS_COSIM_OBS SCHEMA zams.port-schema/1 1 x:output:logic:1",
            "port schema mismatch",
        ),
    ] {
        let b = socket_bench();
        let script = format!("handshake()\nsend(b'{record}\\n')\nreader.read()");
        let out = socket_run(&b, &script, "invalid", true);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(reason),
            "{record}: {out:?}"
        );
        assert!(!b.0.join("cosim.observe").exists());
    }
}
