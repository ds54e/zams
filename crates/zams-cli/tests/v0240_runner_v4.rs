// Compile the actual runner codec against the host layout without a workspace dependency.
#![allow(dead_code)]
#[path = "../../../tools/zams-cosim-runner-core/src/bridge.rs"]
mod bridge;
#[path = "../src/cosim/layout.rs"]
mod layout;
#[path = "../src/portable_sha.rs"]
mod portable_sha;
// Load the codecs from their source directory so Rust finds wire_v4_batch's submodules.
#[path = "../../../tools/zams-cosim-runner-core/src"]
mod runner {
    use super::Result;
    pub mod wire_v4;
    pub mod wire_v4_batch;
}
#[path = "support/wave_a.rs"]
mod wave_a;
#[path = "../../../tools/zams-cosim-runner-core/src/transport.rs"]
mod wire;
pub use runner::{wire_v4, wire_v4_batch};
use wire_v4::*;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[test]
fn golden_and_all_truncations() -> Result<()> {
    let state = Snapshot {
        tick: 7,
        kind: 1,
        engine_id: [1; 32],
        part: 0,
        parts: 1,
        bytes: b"abc".to_vec(),
    };
    let body=format!("000000000000000701{}000000000000000100000003616263ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad","01".repeat(32));
    for (frame, hex) in [
        (FrameV4::Save(7), "570000000000000007".into()),
        (FrameV4::Saved(state.clone()), format!("77{body}")),
        (FrameV4::Restore(state), format!("58{body}")),
        (
            FrameV4::Restored { tick: 7, status: 0 },
            "78000000000000000700".into(),
        ),
        (
            FrameV4::Resolve(vec![Resolution {
                status: 0,
                kind: b'L',
                width: 1,
            }]),
            "500000000100000000004c00000001".into(),
        ),
        (
            FrameV4::ObservedDrive {
                tick: 7,
                values: vec![],
                overflow: true,
                records: vec![Observation {
                    fs: 5000,
                    idx: 0,
                    value: PortValue::Real(1.),
                }],
            },
            "440000000000000007000000004f0100000001000000000000138800000000523ff0000000000000"
                .into(),
        ),
    ] {
        let mut bytes = wire::decode_hex(&hex)?;
        assert_eq!(frame.encode()?, bytes);
        assert_eq!(FrameV4::decode(&bytes)?, frame);
        for i in 0..bytes.len() {
            // A bare Drive is valid only without the negotiated O section.
            if bytes[0] == b'D' && i == 13 {
                let offer = "ZAMS_COSIM_RUNNER_V4 27 1000 0 #0:61";
                let input = format!("{}\n", bridge::digest(offer));
                let mut b = bridge::BridgeV4::accept(input.as_bytes(), Vec::new(), offer)?;
                assert!(b.send(&FrameV4::decode(&bytes[..i])?).is_err());
            } else {
                assert!(FrameV4::decode(&bytes[..i]).is_err(), "prefix {i} of {hex}");
            }
        }
        bytes.push(0);
        assert!(FrameV4::decode(&bytes).is_err());
        bytes.pop();
        if matches!(bytes[0], b'w' | b'X') {
            bytes[54] ^= 1;
            assert!(FrameV4::decode(&bytes).is_err());
        }
    }
    Ok(())
}

#[test]
fn capability_mask_and_reverse_upgrade() {
    for mask in [0x87, 0x0f, 0x06, 0x27] {
        let offer = format!("{PROTOCOL_V4} {mask:02x} 1000 0");
        let mut out = vec![];
        assert!(bridge::BridgeV4::accept(&b""[..], &mut out, &offer).is_err());
        assert!(out.is_empty());
    }
    let err = bridge::BridgeV4::accept(
        &b"ZAMS_COSIM_RUNNER_V3\n"[..],
        Vec::new(),
        "ZAMS_COSIM_RUNNER_V4 07 1000 0",
    )
    .err()
    .unwrap();
    assert!(err.to_string().contains("COSIM-RUNNER-UPGRADE"));
}

#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;
#[cfg(unix)]
#[test]
fn old_runner_is_input_error_before_sense() {
    let b = wave_a::Bench::new();
    executable::write(&b.0.join("old"), "#!/bin/sh\necho ZAMS_COSIM_RUNNER_V3\n").unwrap();
    b.put("map.json", wave_a::MAP);
    let out = b.run(
        &[
            "cosim",
            "d.sp",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--digital-backend",
            "celox",
            "--digital-bin",
            "./old",
        ],
        3,
    );
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("COSIM-RUNNER-UPGRADE"),
        "{out:?}"
    );
}

#[test]
fn native_and_replay_restore_at_a_sealed_tick() -> Result<()> {
    use std::{
        io::BufReader,
        process::{Command, Stdio},
    };
    let b = wave_a::Bench::new();
    for (env, kind, src) in [
        ("ZAMS_CELOX_RUNNER", 1, "dut.sv"),
        ("ZAMS_VERYL_RUNNER", 2, "dut.veryl"),
    ] {
        let Some(bin) = std::env::var_os(env) else {
            continue;
        };
        let open = || -> Result<_> {
            let mut child = Command::new(&bin)
                .current_dir(&b.0)
                .args([
                    "-s",
                    "dut",
                    "--stdio",
                    "--a2d",
                    "a:1",
                    "--d2a",
                    "q:1",
                    "--snapshot",
                    "--observe",
                    "state",
                    src,
                ])
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .spawn()?;
            let offer="ZAMS_COSIM_RUNNER_V4 67 1000 0 a:I:L:1:0000000000000000 q:O:L:1:0000000000000000 #0:7374617465";
            let mut peer = bridge::BridgeV4::connect(
                BufReader::new(child.stdout.take().unwrap()),
                child.stdin.take().unwrap(),
                offer,
            )?;
            assert_eq!(
                peer.receive()?,
                Some(FrameV4::Resolve(vec![Resolution {
                    status: 0,
                    kind: b'L',
                    width: 1
                }]))
            );
            Ok((child, peer))
        };
        let sense = |tick, v| FrameV4::Sense {
            tick,
            values: vec![PortValue::Logic(
                LogicVector::new(1, vec![v], vec![0]).unwrap(),
            )],
        };
        let (mut child, mut peer) = open()?;
        for tick in 0..=1 {
            peer.send(&sense(tick, tick))?;
            assert!(matches!(
                peer.receive()?,
                Some(FrameV4::ObservedDrive { .. })
            ));
        }
        peer.send(&FrameV4::Save(1))?;
        let Some(FrameV4::Saved(state)) = peer.receive()? else {
            panic!("missing state")
        };
        assert_eq!(state.kind, kind);
        peer.send(&sense(2, 1))?;
        let same = peer.receive()?;
        assert!(matches!(&same,Some(FrameV4::ObservedDrive{records,..}) if records.is_empty()));
        peer.send(&sense(3, 0))?;
        let changed = peer.receive()?;
        drop(peer);
        assert!(child.wait()?.success());
        let (mut child, mut peer) = open()?;
        peer.send(&FrameV4::Restore(state))?;
        assert_eq!(
            peer.receive()?,
            Some(FrameV4::Restored { tick: 1, status: 0 })
        );
        peer.send(&sense(2, 1))?;
        assert_eq!(peer.receive()?, same);
        peer.send(&sense(3, 0))?;
        assert_eq!(peer.receive()?, changed);
        drop(peer);
        assert!(child.wait()?.success());
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn all_resolution_failures_precede_first_sense() {
    let b = wave_a::Bench::new();
    let program = r#"#!/usr/bin/env python3
import sys, hashlib, struct
from pathlib import Path
v="ZAMS_COSIM_RUNNER_V4"
if sys.argv[1:] == ["--protocol"]:
    print(v)
    sys.exit()
offer=v+" 27 1000 0 a:I:L:1:0000000000000000 q:O:L:1:0000000000000000 #0:7374617465"
print(offer,flush=True)
digest=input()
assert hashlib.sha256(offer.encode()).hexdigest()==digest
print(digest)
status=int(Path("status").read_text())
print(v,struct.pack(">cIIbcI",b"P",1,0,status,b"L",0).hex(),flush=True)
if sys.stdin.buffer.readline():
    Path("unexpected").touch()
"#;
    executable::write(&b.0.join("peer"), program).unwrap();
    for (i, reason) in ["missing", "ambiguous", "array", "unsupported type"]
        .iter()
        .enumerate()
    {
        b.put("status", &(i + 1).to_string());
        let result = b.cosim(
            &wave_a::extended(wave_a::OBS),
            "cmd",
            &["--digital-bin", "./peer"],
            3,
        );
        assert!(
            result["diagnostics"].array()[0]["message"]
                .string()
                .contains(reason),
            "{result:?}"
        );
        assert!(!b.0.join("unexpected").exists());
    }
}
