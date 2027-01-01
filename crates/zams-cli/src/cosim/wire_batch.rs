//! V4 stdio after the ASCII layout handshake. Only one public Sense can be
//! outstanding. The next grant depends on its Drive, so no speculative ticks
//! are buffered across a checkpoint or replay.
use super::{
    io::{frame_size, Binding, RunnerV4, MAX_BINARY},
    Result,
};
use std::io::{BufRead, Write};

const MAGIC: &[u8; 5] = b"ZCV4\x01";
const HEADER: usize = 10;
const BATCH_SENSE: u8 = 3;
const BATCH_DRIVE: u8 = 4;
const EXTENSION: u8 = 0x80;

fn crc32(bytes: &[u8]) -> u32 {
    const TABLE: [u32; 256] = {
        let mut table = [0; 256];
        let mut i = 0;
        while i < 256 {
            let mut crc = i as u32;
            let mut n = 0;
            while n < 8 {
                crc = (crc >> 1) ^ if crc & 1 == 0 { 0 } else { 0xedb88320 };
                n += 1;
            }
            table[i] = crc;
            i += 1;
        }
        table
    };
    !bytes.iter().fold(!0u32, |crc, &b| {
        (crc >> 8) ^ TABLE[(crc as u8 ^ b) as usize]
    })
}

// A validated V4 layout fits in 24 bits even with the shortest (real) values.
fn prefix(buf: &mut [u8; 13], tick: u64, ports: u32) -> &[u8] {
    buf[0] = 1;
    buf[1..9].copy_from_slice(&tick.to_be_bytes());
    buf[9] = ports.min(255) as u8;
    if ports < 255 {
        &buf[..10]
    } else {
        buf[10..].copy_from_slice(&ports.to_be_bytes()[1..]);
        buf
    }
}

pub(super) struct Wire<'a> {
    layout: &'a RunnerV4,
    binary: bool,
    poisoned: bool,
    buf: Vec<u8>,
}

impl<'a> Wire<'a> {
    pub(super) fn new(layout: &'a RunnerV4, binary: bool) -> Self {
        Self {
            layout,
            binary,
            poisoned: false,
            buf: Vec::new(),
        }
    }

    // A failed operation ends both directions. Only a fresh pipe gets a new Wire.
    fn begin(&mut self) -> Result<()> {
        if self.poisoned {
            return Err("binary stream poisoned".into());
        }
        self.poisoned = true;
        self.buf.clear();
        Ok(())
    }

    pub(super) fn sense(&mut self, out: &mut impl Write, tick: u64, reply: &str) -> Result<()> {
        if !self.binary {
            return self.layout.sense(out, tick, reply);
        }
        self.begin()?;
        frame_size(&self.layout.inputs)?;
        let ports = u32::try_from(self.layout.inputs.len())?;
        self.buf.extend(MAGIC);
        self.buf.push(BATCH_SENSE);
        self.buf.resize(HEADER, 0);
        self.buf.extend(prefix(&mut [0; 13], tick, ports));
        self.layout.sense_values(&mut self.buf, reply)?;
        let len = self.buf.len() - HEADER;
        if len > MAX_BINARY {
            return Err("invalid binary payload length".into());
        }
        self.buf[6..HEADER].copy_from_slice(&u32::try_from(len)?.to_be_bytes());
        self.buf.extend(crc32(&self.buf).to_be_bytes());
        out.write_all(&self.buf)?;
        out.flush()?;
        self.poisoned = false;
        Ok(())
    }

    fn receive<T>(
        &mut self,
        input: &mut impl BufRead,
        kind: u8,
        lengths: std::ops::RangeInclusive<usize>,
        parse: impl FnOnce(&[u8]) -> Result<T>,
    ) -> Result<T> {
        let mut read = |buf: &mut [u8]| {
            input.read_exact(buf).map_err(|e| match e.kind() {
                std::io::ErrorKind::UnexpectedEof => {
                    std::io::Error::new(e.kind(), "truncated binary frame")
                }
                _ => e,
            })
        };
        self.buf.resize(HEADER, 0);
        read(&mut self.buf)?;
        if &self.buf[..5] != MAGIC {
            return Err("invalid binary magic or version".into());
        }
        if self.buf[5] != kind {
            return Err("unexpected binary frame kind".into());
        }
        let len = u32::from_be_bytes(self.buf[6..].try_into()?) as usize;
        if len > MAX_BINARY || !lengths.contains(&len) {
            return Err("invalid binary payload length".into());
        }
        self.buf.resize(HEADER + len + 4, 0);
        for chunk in self.buf[HEADER..].chunks_mut(64 * 1024) {
            read(chunk)?;
        }
        let (body, crc) = self.buf.split_at(HEADER + len);
        if crc32(body).to_be_bytes() != crc {
            return Err("binary CRC mismatch".into());
        }
        let result = parse(&body[HEADER..])?;
        self.poisoned = false;
        Ok(result)
    }

    pub(super) fn resolve(&mut self, input: &mut impl BufRead) -> Result<Vec<Binding>> {
        if !self.binary {
            return self.layout.resolve(input);
        }
        let n = self.layout.observe_count();
        if n == 0 {
            return Ok(vec![]);
        }
        self.begin()?;
        let len = 5 + 10 * n;
        self.receive(input, EXTENSION, len..=len, |data| {
            RunnerV4::parse_resolve(data, n)
        })
    }

    pub(super) fn drive_frame(
        &mut self,
        input: &mut impl BufRead,
        tick: u64,
        resolved: &[Binding],
    ) -> Result<String> {
        let layout = self.layout;
        if !self.binary {
            return layout.drive_frame(input, tick, resolved);
        }
        self.begin()?;
        let size = frame_size(&layout.outputs)?;
        if !resolved.is_empty() {
            // ObservedDrive carries the original V4 bytes, including the OBS section.
            return self.receive(input, EXTENSION, size + 6..=MAX_BINARY, |data| {
                layout.parse_drive(data, tick, resolved)
            });
        }
        let mut buf = [0; 13];
        let expected = prefix(&mut buf, tick, u32::try_from(layout.outputs.len())?);
        let len = size - 13 + expected.len();
        self.receive(input, BATCH_DRIVE, len..=len, |data| {
            let values = data
                .strip_prefix(expected)
                .ok_or("binary Drive batch count, tick or port count mismatch")?;
            layout.drive_values(values, tick, resolved)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cosim::{layout, run, SV_TAG};

    // Captured from runner-core's BinaryFrameCodec and BridgeV4::send.
    const VALUES: &str = "4c00000004000000000000000a000000000000000c528000000000000000\
        4e000000000000000000000000000000003fd0000000000000bff40000000000000000000000000000";
    const SAMPLE: &str = "xz10 8000000000000000 3fd0000000000000 bff4000000000000";

    fn bytes(hex: &str) -> Vec<u8> {
        (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect()
    }

    fn drive() -> Vec<u8> {
        let frame = format!("5a43563401040000005101000000000000002a03{VALUES}940275a8");
        bytes(&frame)
    }

    fn host() -> RunnerV4 {
        let ports = vec![Binding::Logic(4), Binding::Real, Binding::Norton];
        RunnerV4 {
            ties: Vec::new(),
            inputs: ports.clone(),
            outputs: ports,
            offer: layout::offer(1000, false, &[], &[]),
            mapped_bits: 4,
            capture_bits: 4,
            logic_width: 4,
            adc_indices: None,
            period: None,
            stop: 42,
            udn: false,
        }
    }

    #[test]
    fn runner_vectors_and_negotiated_observations() -> Result<()> {
        let mut host = host();
        let mut wire = Wire::new(&host, true);
        let mut sent = vec![];
        wire.sense(&mut sent, 42, SAMPLE)?;
        let sense = format!("5a43563401030000005101000000000000002a03{VALUES}e7ece63c");
        assert_eq!(sent, bytes(&sense));
        let line = format!("{SV_TAG} 42 {SAMPLE}\n");
        assert_eq!(wire.drive_frame(&mut drive().as_slice(), 42, &[])?, line);
        let resolve = bytes("5a43563401800000000f500000000100000000004c00000004f3591cc0");
        let observed = bytes(&format!(
            "5a43563401800000007b44000000000000002a00000003{VALUES}\
            4f0000000001000000000000a410000000004c00000004000000000000000a000000000000000c95b56bd8"
        ));
        assert!(wire.drive_frame(&mut observed.as_slice(), 42, &[]).is_err());
        host.offer = layout::extensions(host.offer, &["mirror".into()], false);
        let mut wire = Wire::new(&host, true);
        let resolved = wire.resolve(&mut resolve.as_slice())?;
        assert_eq!(
            wire.drive_frame(&mut observed.as_slice(), 42, &resolved)?,
            format!("{SV_TAG}_OBS 42 0 1 42000:0:xz10\n{line}")
        );
        assert!(wire
            .drive_frame(&mut drive().as_slice(), 42, &resolved)
            .is_err());
        Ok(())
    }

    fn reseal(buf: &mut [u8]) {
        let (body, crc) = buf.split_at_mut(buf.len() - 4);
        crc.copy_from_slice(&crc32(body).to_be_bytes());
    }

    #[test]
    fn compact_counts_at_escape_boundary() -> Result<()> {
        for n in [0, 254, 255, 256] {
            let mut host = host();
            host.inputs = vec![Binding::Real; n];
            host.outputs.clone_from(&host.inputs);
            let mut wire = Wire::new(&host, true);
            let sample = format!("0{}", " 8000000000000000".repeat(n));
            let mut frame = vec![];
            wire.sense(&mut frame, u64::MAX, &sample)?;
            if n < 255 {
                assert_eq!(frame[19], n as u8);
            } else {
                assert_eq!(&frame[19..23], &[255, 0, (n >> 8) as u8, n as u8]);
            }
            frame[5] = 4;
            reseal(&mut frame);
            assert_eq!(
                wire.drive_frame(&mut frame.as_slice(), u64::MAX, &[])?,
                format!("{SV_TAG} {} {sample}\n", u64::MAX)
            );
        }
        Ok(())
    }

    #[test]
    fn oversized_frames_poison_before_io() {
        let mut host = host();
        host.outputs[0] = Binding::Logic(u32::try_from(4 * MAX_BINARY).unwrap());
        let mut wire = Wire::new(&host, true);
        let err = wire.drive_frame(&mut &[][..], 42, &[]).unwrap_err();
        assert_eq!(err.to_string(), "V4 frame too large");
        let mut sent = vec![];
        let err = wire.sense(&mut sent, 42, SAMPLE).unwrap_err();
        assert_eq!(err.to_string(), "binary stream poisoned");
        host.inputs[0] = host.outputs[0];
        let mut wire = Wire::new(&host, true);
        let err = wire.sense(&mut sent, 42, SAMPLE).unwrap_err();
        assert_eq!(err.to_string(), "V4 frame too large");
        assert!(sent.is_empty());
    }

    #[test]
    fn binary_errors_poison_both_directions_before_any_retry() {
        let layout = host();
        let good = drive();
        let reject = |mut bad: &[u8]| {
            let mut wire = Wire::new(&layout, true);
            assert!(wire.drive_frame(&mut bad, 42, &[]).is_err());
            let mut next = good.as_slice();
            let err = wire.drive_frame(&mut next, 42, &[]).unwrap_err();
            assert!(err.to_string().contains("poisoned"));
            assert_eq!(next, good);
            let mut sent = vec![];
            assert!(wire.sense(&mut sent, 42, SAMPLE).is_err());
            assert!(sent.is_empty());
        };
        for end in 1..good.len() {
            reject(&good[..end]);
        }
        let mut bad = good.clone();
        bad[32] ^= 1; // still a valid logic value, but stale CRC
        reject(&bad);
        // Reseal corrupt magic, version, kind, lengths, batch, tick, count,
        // value tag, logic padding and Norton conductance.
        for i in [0, 4, 5, 6, 9, 10, 18, 19, 20, 25, 67] {
            let mut bad = good.clone();
            bad[i] ^= 0x80;
            reseal(&mut bad);
            reject(&bad);
        }
        let mut bad = good.clone();
        bad[42..50].copy_from_slice(&f64::NAN.to_be_bytes());
        reseal(&mut bad);
        reject(&bad);
        let mut wire = Wire::new(&layout, true);
        assert!(wire.sense(&mut &mut [0u8; 8][..], 42, SAMPLE).is_err());
        assert!(wire.drive_frame(&mut good.as_slice(), 42, &[]).is_err());
    }

    #[test]
    fn rejects_unknown_format_and_non_controller_transports() {
        let error = |args: &str| {
            run(args.split_whitespace().map(String::from).collect())
                .unwrap_err()
                .to_string()
        };
        for bad in ["binary", "json", "HEX"] {
            assert!(error(&format!("--wire-format {bad}")).contains("hex|binary-batch"));
        }
        for args in [
            "--digital-backend icarus",
            "--digital-backend xezim",
            "--digital-backend verilator",
            "--digital-backend auto",
            "--digital-backend sv-cmd",
            "--digital-backend cmd --sync vpi",
            "",
        ] {
            let msg = error(&format!("--wire-format binary-batch dut.sv {args}"));
            assert!(msg.contains("V4 stdio"), "{msg}");
        }
    }
}

#[cfg(all(test, unix))]
#[test]
fn stdio_checkpoint_rollback_and_waveform_parity() -> Result<()> {
    use super::{io::PROTOCOL_V4, layout, run, Scratch};
    use std::fs;
    mod executable {
        include!("../../tests/support/executable.rs");
    }
    let dir = Scratch::new()?;
    let path = |name| dir.0.join(name).display().to_string();
    fs::write(
        path("deck.sp"),
        "loopback\nVdd vdd 0 1\nR1 pad 0 1k\n.tran 1p 3p\n.end\n",
    )?;
    fs::write(path("dut.sv"), "module dut(input d, output q); endmodule")?;
    fs::write(
        path("map.json"),
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{
        "a2d":[{"port":"d","node":"vdd"}],"d2a":[{"port":"q","node":"pad"}]}}}"#,
    )?;
    let offer = layout::offer(1000, false, &["d:1".into()], &["q:1".into()]);
    let peer = format!(
        r#"#!/usr/bin/env python3
from sys import argv, stdin, stdout, exit
from struct import pack
from zlib import crc32
from hashlib import sha256
if argv[1:] == ["--protocol"]:
    print("{PROTOCOL_V4}")
    exit()
assert "--stdio" in argv
binary = "--wire-format" in argv
if binary:
    assert argv[argv.index("--wire-format")+1] == "binary-batch"
with open(__file__+".log","a") as log:
    print(int(binary),file=log)
print("{offer}", flush=True)
digest = sha256(b"{offer}").hexdigest()
assert stdin.buffer.readline() == (digest+"\n").encode()
print(digest, flush=True)
def frame(t, drive, bit):
    value = b"L"+pack(">IQQ",1,bit,0)
    if binary:
        body = b"ZCV4"+pack(">BBIBQB",1,3+drive,31,1,t,1)+value
        return body+pack(">I",crc32(body))
    body = (b"D" if drive else b"S")+pack(">QI",t,1)+value
    return ("{PROTOCOL_V4} "+body.hex()+"\n").encode()
for t in range(4):
    request = frame(t,False,1)
    assert stdin.buffer.read(len(request)) == request
    stdout.buffer.write(frame(t,True,t%2))
    stdout.buffer.flush()
assert not stdin.buffer.read()
"#
    );
    executable::write(&dir.0.join("peer"), &peer)?;
    let simulate = |format: &str, extra: &[&str]| -> Result<_> {
        let mut args = vec![path("deck.sp"), path("dut.sv")];
        for (flag, name) in [
            ("--connect", "map.json"),
            ("--digital-bin", "peer"),
            ("--wave-out", "wave.zwf"),
            ("--event-log", "log.events"),
        ] {
            args.extend([flag.into(), path(name)]);
        }
        let options = "--digital-backend cmd --top dut --mode sampled";
        args.extend(options.split_whitespace().map(String::from));
        if !format.is_empty() {
            args.extend(["--wire-format".into(), format.into()]);
        }
        args.extend(extra.iter().map(|s| s.to_string()));
        run(args)?;
        Ok((fs::read(path("wave.zwf"))?, fs::read(path("log.events"))?))
    };
    let (a, b) = (path("a.ckpt"), path("b.ckpt"));
    let reference = simulate("", &["--save-at", "1ps", "--save-state", &a])?;
    let binary = simulate("binary-batch", &["--save-at", "1ps", "--save-state", &b])?;
    assert_eq!(binary, reference);
    assert_eq!(fs::read(&a)?, fs::read(&b)?);
    assert_eq!(simulate("hex", &["--restart", &b])?, reference);
    assert_eq!(simulate("binary-batch", &["--restart", &a])?, reference);
    assert_eq!(fs::read_to_string(path("peer.log"))?, "0\n1\n0\n1\n");
    Ok(())
}
