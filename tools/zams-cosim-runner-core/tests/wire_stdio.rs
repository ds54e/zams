#[path = "support/wire_stdio.rs"]
pub mod support;

use std::io::Write;
use std::process::{Command, Output, Stdio};
use support::{logic, register};
use zams_cosim_runner_core::{
    digest, layout, wire_v4_batch::BinaryFrameCodec, BridgeV4, CheckpointV4, FrameV4, Result,
    WireFormat,
};

const RUNNER: &str = env!("CARGO_BIN_EXE_zams-cosim-runner-core");

#[test]
fn binary_batch_matches_hex_through_checkpoint_and_rollback() -> Result<()> {
    register(
        RUNNER,
        "-s Dff",
        &["clk:1", "rst_n:1", "d:8"],
        "q:8",
        |tick, clk, d, q| CheckpointV4 {
            tick,
            sense: vec![logic(1, clk, 0), logic(1, 1, 0), logic(8, d, 0)],
            drive: vec![logic(8, q, 0)],
        },
    )
}

fn invoke(args: &[&str], wire: &[u8]) -> Output {
    let mut child = Command::new(RUNNER)
        .args(["-s", "Dff"])
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(wire).unwrap();
    child.wait_with_output().unwrap()
}

fn offer() -> String {
    layout::offer(
        1000,
        false,
        &["clk:1".into(), "rst_n:1".into(), "d:8".into()],
        &["q:8".into()],
    )
}

fn sense(tick: u64, clk: u64, d: u64) -> FrameV4 {
    FrameV4::Sense {
        tick,
        values: vec![logic(1, clk, 0), logic(1, 1, 0), logic(8, d, 0)],
    }
}

fn drive(tick: u64, q: u64) -> FrameV4 {
    FrameV4::Drive {
        tick,
        values: vec![logic(8, q, 0)],
    }
}

#[test]
fn exact_pipe_bytes_match_single_and_batch_boundaries_after_rollback() -> Result<()> {
    let offer = offer();
    let request = format!("{}\n", digest(&offer));
    let reply = format!("{offer}\n{request}");
    let senses = [
        sense(0, 1, 42),
        sense(2, 1, 1),
        sense(8, 0, 6),
        sense(9, 1, 7),
    ];
    let drives = [drive(0, 42), drive(2, 42), drive(8, 42), drive(9, 7)];
    let mut hex = request.as_bytes().to_vec();
    let mut expected = reply.as_bytes().to_vec();
    for (s, d) in senses.iter().zip(&drives) {
        s.write_line(&mut hex)?;
        d.write_line(&mut expected)?;
    }
    for args in [&[][..], &["--wire-format", "hex"]] {
        let out = invoke(args, &hex);
        assert!(out.status.success(), "{out:?}");
        assert_eq!(out.stdout, expected);
    }

    let mut codec = BinaryFrameCodec::default();
    let mut binary = request.into_bytes();
    codec.encode_into(&senses[0], &mut binary)?;
    codec.push(&sense(99, 0, 0xff))?;
    codec.rollback();
    codec.encode_batch_into(&senses[1..3], &mut binary)?;
    codec.encode_batch_into(&senses[3..], &mut binary)?;
    let out = invoke(&["--stdio", "--wire-format", "binary-batch"], &binary);
    assert!(out.status.success(), "{out:?}");
    let mut expected = reply.into_bytes();
    codec.encode_into(&drives[0], &mut expected)?;
    codec.encode_batch_into(&drives[1..3], &mut expected)?;
    codec.encode_batch_into(&drives[3..], &mut expected)?;
    assert_eq!(out.stdout, expected);

    let mut host = BridgeV4::connect_with_format(
        out.stdout.as_slice(),
        Vec::new(),
        &offer,
        WireFormat::BinaryBatch,
    )?;
    for d in drives {
        assert_eq!(host.receive()?, Some(d));
    }
    assert_eq!(host.receive()?, None);
    Ok(())
}

#[test]
fn bad_binary_batch_never_emits_a_partial_drive_or_skips_to_a_good_frame() -> Result<()> {
    let offer = offer();
    let request = format!("{}\n", digest(&offer));
    let mut codec = BinaryFrameCodec::default();
    let mut corrupt = vec![];
    codec.encode_batch_into(&[sense(0, 0, 0), sense(1, 1, 5)], &mut corrupt)?;
    *corrupt.last_mut().unwrap() ^= 1;
    codec.encode_into(&sense(2, 1, 3), &mut corrupt)?;
    let mut invalid_port = vec![];
    codec.encode_batch_into(
        &[
            sense(0, 0, 0),
            FrameV4::Sense {
                tick: 1,
                values: vec![],
            },
        ],
        &mut invalid_port,
    )?;
    let args = ["--wire-format", "binary-batch"];
    for data in [
        &corrupt[..1],
        &corrupt[..9],
        &corrupt[..12],
        &corrupt,
        &invalid_port,
    ] {
        let out = invoke(&args, &[request.as_bytes(), data].concat());
        assert!(!out.status.success());
        assert_eq!(out.stdout, format!("{offer}\n{request}").as_bytes());
        assert!(!out.stderr.is_empty());
    }
    Ok(())
}

#[test]
fn wire_format_is_an_explicit_stdio_only_option() {
    let help = Command::new(RUNNER).arg("--help").output().unwrap();
    assert!(String::from_utf8(help.stdout)
        .unwrap()
        .contains("--wire-format hex|binary-batch"));
    for args in [
        &["--wire-format"][..],
        &["--wire-format", "binary"],
        &["--wire-format", "hex", "--wire-format", "binary-batch"],
        &["--standalone", "--wire-format", "binary-batch"],
        &["--emit-ports", "--wire-format", "hex"],
    ] {
        let out = invoke(args, &[]);
        assert!(!out.status.success() && out.stdout.is_empty(), "{args:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("--wire-format"));
    }
}

#[test]
fn failed_flush_and_unnegotiated_checkpoint_end_the_binary_session() -> Result<()> {
    // The host handshake flush succeeds. The first buffered data flush fails.
    #[derive(Default)]
    struct Buffered {
        bytes: Vec<u8>,
        flushed: bool,
    }

    impl Write for Buffered {
        fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
            self.bytes.write(data)
        }
        fn flush(&mut self) -> std::io::Result<()> {
            if self.flushed {
                return Err(std::io::ErrorKind::BrokenPipe.into());
            }
            self.flushed = true;
            Ok(())
        }
    }

    let offer = offer();
    let mut replies = format!("{offer}\n{}\n", digest(&offer)).into_bytes();
    let mut codec = BinaryFrameCodec::default();
    let checkpoint = FrameV4::Checkpoint(CheckpointV4 {
        tick: 0,
        sense: vec![],
        drive: vec![],
    });
    codec.encode_into(&checkpoint, &mut replies)?;
    codec.encode_into(&drive(1, 5), &mut replies)?;
    let format = WireFormat::BinaryBatch;
    let mut host =
        BridgeV4::connect_with_format(replies.as_slice(), Buffered::default(), &offer, format)?;
    assert!(host.send(&sense(0, 1, 5)).is_err());
    assert!(host.receive().unwrap_err().to_string().contains("poisoned"));
    assert!(host
        .send_batch(&[sense(1, 0, 0)])
        .unwrap_err()
        .to_string()
        .contains("poisoned"));

    let mut host = BridgeV4::connect_with_format(replies.as_slice(), Vec::new(), &offer, format)?;
    assert!(host
        .receive()
        .unwrap_err()
        .to_string()
        .contains("not negotiated"));
    assert!(host.receive().unwrap_err().to_string().contains("poisoned"));
    Ok(())
}
