use std::io::{self, Cursor, Read, Write};
use std::time::{Duration, Instant};
use zams_cosim_runner_core::{
    wire_v4::CHECKPOINT_VERSION,
    wire_v4_batch::{BinaryFrameCodec, FrameKind, ValueRef, MAX_BATCH, MAX_BINARY},
    CheckpointV4, FrameV4, LogicVector, NortonNet, PortValue, Result,
};
use FrameKind::*;
use PortValue::{Logic, Norton, Real};

fn logic(width: u32, a: u64, b: u64) -> PortValue {
    Logic(LogicVector::new(width, vec![a], vec![b]).unwrap())
}

fn edge_values() -> Vec<PortValue> {
    vec![
        logic(1, 0, 1),
        logic(4, 0b1010, 0b1100), // 0, 1, Z, X
        logic(63, i64::MAX as u64, 1),
        logic(64, u64::MAX, 1 << 63),
        Logic(LogicVector::new(65, vec![1, 1], vec![2, 1]).unwrap()),
        Logic(LogicVector::new(129, vec![5, 6, 0], vec![7, 8, 1]).unwrap()),
        Real(0.0),
        Real(-0.0),
        Real(f64::from_bits(1)),
        Real(f64::MIN),
        Real(f64::MAX),
        Norton(NortonNet::OPEN),
        Norton(NortonNet {
            up: -0.0,
            down: f64::MAX,
            g_eq: f64::MIN_POSITIVE,
            i_eq: -1.25,
            cap: f64::from_bits(1),
        }),
    ]
}

fn sense(tick: u64) -> FrameV4 {
    FrameV4::Sense {
        tick,
        values: vec![],
    }
}

fn drive(tick: u64) -> FrameV4 {
    FrameV4::Drive {
        tick,
        values: edge_values(),
    }
}

fn checkpoint() -> FrameV4 {
    FrameV4::Checkpoint(CheckpointV4 {
        tick: 7,
        sense: edge_values(),
        drive: edge_values().into_iter().rev().collect(),
    })
}

fn single(frame: &FrameV4) -> Vec<u8> {
    let mut bytes = vec![];
    BinaryFrameCodec::default()
        .encode_into(frame, &mut bytes)
        .unwrap();
    bytes
}

fn batch(frames: &[FrameV4]) -> Vec<u8> {
    let mut bytes = vec![];
    BinaryFrameCodec::default()
        .encode_batch_into(frames, &mut bytes)
        .unwrap();
    bytes
}

fn parity(kind: FrameKind, originals: &[FrameV4]) -> Result<()> {
    let bytes = match kind {
        BatchSense | BatchDrive => batch(originals),
        _ => single(&originals[0]),
    };
    let mut codec = BinaryFrameCodec::default();
    let decoded = codec.decode_exact(&bytes)?;
    assert_eq!(decoded.kind(), kind);
    assert_eq!(decoded.frames().len(), originals.len());
    for (got, original) in decoded.frames().zip(originals) {
        let mut line = Vec::new();
        original.write_line(&mut line)?;
        let legacy = FrameV4::read_line(&mut line.as_slice())?.unwrap();
        assert_eq!(got, legacy);
        assert_eq!(got.encode()?, original.encode()?);
        let mut replay = Vec::new();
        got.write_line(&mut replay)?;
        assert_eq!(replay, line);
    }
    Ok(())
}

#[test]
fn golden_frame_and_bit_exact_hex_parity() -> Result<()> {
    let frame = FrameV4::Drive {
        tick: 42,
        values: vec![Real(-0.0)],
    };
    assert_eq!(
        single(&frame),
        b"ZCV4\x01\x02\0\0\0\x12\0\0\0\0\0\0\0\x2a\x01R\x80\0\0\0\0\0\0\0\x24\x5a\x6c\xac"
    );
    let full = FrameV4::Sense {
        tick: u64::MAX,
        values: edge_values(),
    };
    parity(SingleSense, std::slice::from_ref(&full))?;
    parity(SingleDrive, &[drive(0)])?;
    parity(Checkpoint, &[checkpoint()])?;
    parity(BatchSense, &[sense(0), full])?;
    parity(BatchDrive, &[drive(0), drive(1), drive(u64::MAX)])?;
    parity(BatchDrive, &[drive(99)])?;
    parity(
        BatchSense,
        &(0..MAX_BATCH as u64).map(sense).collect::<Vec<_>>(),
    )?;
    for count in [0, 1, 254, 255, 256, 65_536] {
        parity(
            SingleSense,
            &[FrameV4::Sense {
                tick: 1,
                values: vec![Real(-0.0); count],
            }],
        )?;
    }
    Ok(())
}

// Independently seal malformed payloads so checks after the CRC are exercised.
fn seal(mut bytes: Vec<u8>) -> Vec<u8> {
    let length = (bytes.len() - 10) as u32;
    bytes[6..10].copy_from_slice(&length.to_be_bytes());
    let mut crc = u32::MAX;
    for &byte in &bytes {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = if crc & 1 == 1 {
                (crc >> 1) ^ 0xedb88320
            } else {
                crc >> 1
            };
        }
    }
    bytes.extend((!crc).to_be_bytes());
    bytes
}

fn malformed(kind: FrameKind, payload: &[u8]) -> Vec<u8> {
    let mut bytes = b"ZCV4\x01".to_vec();
    bytes.push(kind as u8);
    bytes.extend([0; 4]);
    bytes.extend(payload);
    seal(bytes)
}

fn reject(bytes: &[u8]) {
    let mut codec = BinaryFrameCodec::default();
    assert!(
        codec.decode_exact(bytes).is_err(),
        "slice accepted {bytes:?}"
    );
    codec.reset();
    assert!(
        codec.decode_batch_from(&mut &*bytes).is_err(),
        "stream accepted {bytes:?}"
    );
}

#[test]
fn every_truncation_and_single_bit_error_fails_closed() {
    for wire in [
        single(&sense(0)),
        single(&drive(1)),
        batch(&[sense(1), sense(3)]),
        batch(&[drive(1), drive(3)]),
        single(&checkpoint()),
    ] {
        for end in 0..wire.len() {
            reject(&wire[..end]);
        }
        let body = &wire[..wire.len() - 4];
        assert_eq!(seal(body.to_vec()), wire);
        for end in 10..body.len() {
            reject(&seal(body[..end].to_vec()));
        }
        for index in 0..wire.len() {
            for bit in 0..8 {
                let mut corrupt = wire.clone();
                corrupt[index] ^= 1 << bit;
                reject(&corrupt);
            }
        }
        let mut trailing = body.to_vec();
        trailing.push(0);
        reject(&seal(trailing));
        let mut outside = wire;
        outside.push(0);
        assert!(BinaryFrameCodec::default().decode_exact(&outside).is_err());
    }
}

#[test]
fn invalid_headers_and_declared_lengths_fail_before_body_read() {
    let good = single(&drive(2));
    for (offset, bad) in [(0, 0), (4, 2), (5, 0), (5, 6)] {
        let mut bytes = good[..good.len() - 4].to_vec();
        bytes[offset] = bad;
        reject(&seal(bytes));
    }
    for huge in [MAX_BINARY as u32 + 1, u32::MAX] {
        let mut bytes = good.clone();
        bytes[6..10].copy_from_slice(&huge.to_be_bytes());
        let mut input = Cursor::new(bytes);
        assert!(BinaryFrameCodec::default()
            .decode_batch_from(&mut input)
            .is_err());
        assert_eq!(input.position(), 10);
    }
    let mut state = single(&checkpoint());
    state.truncate(state.len() - 4);
    state[10] = CHECKPOINT_VERSION - 1;
    reject(&seal(state));
}

#[test]
fn invalid_ports_and_counts_with_valid_crc() {
    // Sense body starts with a u64 tick, followed by the list.
    for bad in [
        &[1, b'?'][..],
        &[1, b'L', 0, 0, 0, 0],
        &[1, b'L', 255, 255, 255, 255],
        &[255, 0, 0, 0],
        &[255, 255, 255, 255],
    ] {
        reject(&malformed(SingleSense, &[&[0; 8], bad].concat()));
    }
    for width in [1u32, 63, 65, 127, 129] {
        let words = width.div_ceil(64) as usize;
        for plane in 0..2 {
            let mut body = vec![0; 8];
            body.extend([1, b'L']);
            body.extend(width.to_be_bytes());
            for word in 0..2 * words {
                let invalid = word == (plane + 1) * words - 1;
                body.extend((u64::from(invalid) << (width % 64)).to_be_bytes());
            }
            reject(&malformed(SingleSense, &body));
        }
    }
    let words = MAX_BINARY / 16 + 1;
    let huge = LogicVector::new((words * 64) as u32, vec![0; words], vec![0; words]).unwrap();
    let frame = FrameV4::Sense {
        tick: 1,
        values: vec![Logic(huge)],
    };
    let mut out = vec![];
    assert!(BinaryFrameCodec::default()
        .encode_into(&frame, &mut out)
        .is_err());
    assert!(out.is_empty());
}

#[test]
fn analog_validation_matches_legacy_in_both_directions() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.5] {
        // Field 0 is Real, fields 1..=5 are the Norton words in wire order.
        for field in 0..6 {
            if bad.is_finite() && matches!(field, 0 | 4) {
                continue;
            }
            let mut readings = [0.0; 6];
            readings[field] = bad;
            let [real, up, down, g_eq, i_eq, cap] = readings;
            let frame = FrameV4::Drive {
                tick: 9,
                values: vec![
                    Real(real),
                    Norton(NortonNet {
                        up,
                        down,
                        g_eq,
                        i_eq,
                        cap,
                    }),
                ],
            };
            assert!(frame.encode().is_err());
            let mut out = vec![];
            assert!(BinaryFrameCodec::default()
                .encode_batch_into(&[drive(1), frame], &mut out)
                .is_err());
            assert!(out.is_empty());
            let mut body = 9u64.to_be_bytes().to_vec();
            body.extend([2, b'R']);
            body.extend(real.to_be_bytes());
            body.push(b'N');
            for value in &readings[1..] {
                body.extend(value.to_be_bytes());
            }
            reject(&malformed(SingleDrive, &body));
        }
    }
}

#[test]
fn batches_require_one_direction_and_strictly_increasing_time() {
    let mut codec = BinaryFrameCodec::default();
    let mut out = vec![];
    for frames in [
        vec![],
        vec![sense(5), sense(5)],
        vec![drive(5), drive(4)],
        vec![sense(1), drive(2)],
        vec![drive(1), checkpoint()],
        vec![FrameV4::Save(1)],
        (0..=MAX_BATCH as u64).map(sense).collect(),
    ] {
        assert!(codec.encode_batch_into(&frames, &mut out).is_err());
        assert!(codec.flush_batch(&mut out).is_err());
        assert!(out.is_empty());
        codec.reset();
    }
    assert!(codec.encode_into(&FrameV4::Save(0), &mut out).is_err());
    assert!(out.is_empty());
    for times in [
        vec![],
        vec![7, 7],
        vec![7, 1],
        (0..=MAX_BATCH as u64).collect(),
    ] {
        let mut payload = vec![times.len() as u8];
        for time in times {
            payload.extend(time.to_be_bytes());
            payload.push(0);
        }
        let wire = malformed(BatchDrive, &payload);
        reject(&wire);
        codec.reset();
        assert!(codec.decode_from(&mut wire.as_slice()).is_err());
        assert!(codec.is_poisoned());
    }
}

#[test]
fn rollback_and_checkpoint_never_leak_speculative_ticks() -> Result<()> {
    let mut codec = BinaryFrameCodec::default();
    let mut out = vec![];
    for action in 0..3 {
        codec.push(&drive(100))?;
        codec.push(&drive(200))?;
        assert!(codec.encode_into(&sense(201), &mut out).is_err());
        assert!(codec.encode_batch_into(&[drive(201)], &mut out).is_err());
        let saved = checkpoint();
        match action {
            0 => codec.rollback(),
            1 => {
                codec.encode_into(&saved, &mut out)?;
                assert_eq!(out, single(&saved));
                out.clear();
            }
            _ => {
                let wire = single(&saved);
                let restored = codec.decode_batch_from(&mut wire.as_slice())?;
                assert_eq!(restored.frames().next().unwrap(), saved);
            }
        }
        assert!(codec.flush_batch(&mut out).is_err());
        assert!(out.is_empty());
        codec.push(&drive(8))?;
        codec.push(&drive(12))?;
        codec.flush_batch(&mut out)?;
        assert_eq!(out, batch(&[drive(8), drive(12)]));
        out.clear();
    }
    codec.push(&sense(20))?;
    assert!(codec.flush_batch(&mut &mut [0u8; 3][..]).is_err());
    assert!(codec.flush_batch(&mut out).is_err());
    assert!(out.is_empty());
    Ok(())
}

#[test]
fn pipe_handles_short_reads_and_stops_at_each_frame_boundary() -> Result<()> {
    struct ShortReads<'a>(&'a [u8], bool);
    impl Read for ShortReads<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if std::mem::take(&mut self.1) {
                return Err(io::ErrorKind::Interrupted.into());
            }
            let n = 3.min(buf.len());
            self.0.read(&mut buf[..n])
        }
    }
    let bytes = [single(&sense(7)), batch(&[drive(7), drive(8)]), vec![0x42]].concat();
    let mut input = ShortReads(&bytes, true);
    let mut codec = BinaryFrameCodec::default();
    assert!(codec.decode_exact(&bytes).is_err());
    codec.reset();
    let first = codec.decode_batch_from(&mut input)?;
    assert!(first.frames().eq([sense(7)]));
    let second = codec.decode_batch_from(&mut input)?;
    assert!(second.frames().eq([drive(7), drive(8)]));
    assert_eq!(input.0, &[0x42]);
    assert!(codec.decode_batch_from(&mut input).is_err());
    assert!(codec.decode_batch_from(&mut input).is_err());
    Ok(())
}

#[test]
fn warmed_scratch_is_reused_and_slice_decode_borrows_the_input() -> Result<()> {
    #[derive(Default)]
    struct Capture {
        bytes: Vec<u8>,
        tx: Option<*const u8>,
        calls: usize,
    }
    impl Write for Capture {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            assert_eq!(*self.tx.get_or_insert(buf.as_ptr()), buf.as_ptr());
            self.calls += 1;
            self.bytes.clear();
            self.bytes.extend(buf);
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            panic!("unexpected writer flush")
        }
    }

    let mut out = Capture::default();
    let mut codec = BinaryFrameCodec::default();
    let ticks: Vec<_> = (0..MAX_BATCH as u64).map(drive).collect();
    let mut rx = None;
    for _ in 0..16 {
        codec.encode_batch_into(&ticks, &mut out)?;
        let decoded = codec.decode_batch_from(&mut out.bytes.as_slice())?;
        assert_eq!(decoded.ticks().len(), MAX_BATCH);
        let (_, _, mut values) = decoded.ticks().next().unwrap();
        let Some(ValueRef::Logic { aval, .. }) = values.next() else {
            panic!()
        };
        assert_eq!(*rx.get_or_insert(aval.as_ptr()), aval.as_ptr());
    }
    assert_eq!(out.calls, 16);
    let decoded = codec.decode_exact(&out.bytes)?;
    let (_, _, mut values) = decoded.ticks().next().unwrap();
    let Some(ValueRef::Logic { aval, bval, .. }) = values.next() else {
        panic!()
    };
    for plane in [aval, bval] {
        assert!(out.bytes.as_ptr_range().contains(&plane.as_ptr().cast()));
    }
    Ok(())
}

// A twelve-bit SAR conversion has a sample phase, twelve comparisons and a
// hold phase. Each code trial spans both edges of the conversion clock.
fn sar(tick: u64) -> FrameV4 {
    let phase = (tick / 2) % 14;
    let sample = ((tick / 28) * 317 + 1811) & 4095;
    let bit = 1 << (12 - phase.clamp(1, 12));
    let trial = match phase {
        0 => 0,
        13 => sample,
        _ => (sample & !(2 * bit - 1)) | bit,
    };
    let vin = sample as f64 * 1.2 / 4096.0;
    let vdac = trial as f64 * 1.2 / 4096.0;
    let leg = |v: f64| {
        Norton(NortonNet {
            up: 1e-4,
            down: 2e-5,
            g_eq: 1.2e-4,
            i_eq: (v - 0.6) * 1.2e-4,
            cap: 2.5e-12,
        })
    };
    FrameV4::Sense {
        tick,
        values: vec![
            logic(1, tick & 1, 0),              // clock
            logic(1, u64::from(tick != 0), 0),  // reset_n
            logic(1, u64::from(phase == 0), 0), // sample enable
            logic(
                1,
                u64::from(vin >= vdac),
                u64::from(phase == 0 || phase == 13),
            ),
            logic(12, trial, 0),
            logic(4, phase, 0),
            Real(vin),
            Real(vdac),
            Real(1.2),
            Real(-0.0),
            leg(vin),
            leg(vdac),
        ],
    }
}

fn check_ports<'a>(mut got: impl Iterator<Item = ValueRef<'a>>, expected: &[PortValue]) {
    assert_eq!(expected.len(), 12);
    for port in expected {
        match (got.next().unwrap(), port) {
            (ValueRef::Logic { width, aval, bval }, Logic(bits)) => {
                assert_eq!(width, bits.width());
                let (a, b) = bits.planes();
                for (bytes, words) in [(aval, a), (bval, b)] {
                    assert!(bytes
                        .iter()
                        .copied()
                        .map(u64::from_be_bytes)
                        .eq(words.iter().copied()));
                }
            }
            (ValueRef::Real(x), Real(y)) => assert_eq!(x.to_bits(), y.to_bits()),
            (ValueRef::Norton(x), Norton(y)) => assert_eq!(x, *y),
            pair => panic!("port mismatch {pair:?}"),
        }
    }
    assert!(got.next().is_none());
}

#[derive(Clone, Copy, Debug)]
enum Mode {
    Hex,
    Single,
    Batch(usize),
}

// Time full encode + in-memory transport + decode + exact comparison in all
// modes. Exclude fixture generation and setup. Bytes include every header,
// count, checksum, line prefix and LF. There is no wall-clock threshold.
fn measure(mode: Mode, frames: &[FrameV4]) -> Result<(usize, Duration)> {
    let mut pipe = Cursor::new(Vec::with_capacity(600 * frames.len()));
    let mut codec = BinaryFrameCodec::default();
    let k = match mode {
        Mode::Batch(k) => k,
        _ => 1,
    };
    let start = Instant::now();
    for group in frames.chunks(k) {
        match mode {
            Mode::Hex => group[0].write_line(&mut pipe)?,
            Mode::Single => codec.encode_into(&group[0], &mut pipe)?,
            Mode::Batch(_) => codec.encode_batch_into(group, &mut pipe)?,
        }
    }
    let bytes = pipe.get_ref().len();
    pipe.set_position(0);
    for group in frames.chunks(k) {
        if matches!(mode, Mode::Hex) {
            assert_eq!(FrameV4::read_line(&mut pipe)?.unwrap(), group[0]);
            continue;
        }
        let decoded = codec.decode_batch_from(&mut pipe)?;
        let kind = if matches!(mode, Mode::Single) {
            SingleSense
        } else {
            BatchSense
        };
        assert_eq!(decoded.kind(), kind);
        assert_eq!(decoded.ticks().len(), group.len());
        for ((time, sense, mut drive), frame) in decoded.ticks().zip(group) {
            let FrameV4::Sense { tick, values } = frame else {
                unreachable!()
            };
            assert_eq!(time, *tick);
            assert!(drive.next().is_none());
            check_ports(sense, values);
        }
    }
    let elapsed = start.elapsed();
    assert_eq!(pipe.position(), bytes as u64);
    Ok((bytes, elapsed))
}

#[test]
fn sar_20_000_ticks_report_throughput_and_require_half_the_bytes() -> Result<()> {
    let frames: Vec<_> = (0..20_000).map(sar).collect();
    let baseline = measure(Mode::Hex, &frames)?;
    for mode in [Mode::Hex, Mode::Single, Mode::Batch(1), Mode::Batch(64)] {
        let (bytes, elapsed) = match mode {
            Mode::Hex => baseline,
            _ => measure(mode, &frames)?,
        };
        let seconds = elapsed.as_secs_f64();
        eprintln!(
            "{mode:?} {} ticks, {bytes} bytes, {} ns, {:.2} ticks/s, {:.2} bytes/s, {:.3}x speedup, {:.5}x size reduction",
            frames.len(), elapsed.as_nanos(), frames.len() as f64 / seconds, bytes as f64 / seconds,
            baseline.1.as_secs_f64() / seconds, baseline.0 as f64 / bytes as f64,
        );
        if !matches!(mode, Mode::Hex) {
            assert!(bytes * 2 <= baseline.0);
        }
    }
    Ok(())
}

fn require_reset(codec: &mut BinaryFrameCodec) -> Result<()> {
    assert!(codec.is_poisoned());
    let good = single(&sense(7));
    let mut input = good.as_slice();
    let mut output = vec![];
    // Neither a checkpoint nor a rollback is a stream reset.
    assert!(codec.flush_batch(&mut output).is_err());
    codec.rollback();
    assert!(codec.encode_into(&checkpoint(), &mut output).is_err());
    assert!(codec.encode_batch_into(&[sense(8)], &mut output).is_err());
    assert!(codec
        .push(&sense(9))
        .unwrap_err()
        .to_string()
        .contains("poisoned"));
    assert!(codec.decode_next(&mut input).is_err());
    assert!(codec.decode_from(&mut input).is_err());
    assert!(codec.decode_batch_from(&mut input).is_err());
    assert!(codec.decode_exact(&good).is_err());
    assert_eq!(input, good);
    assert!(output.is_empty());

    codec.reset();
    assert!(!codec.is_poisoned());
    assert_eq!(codec.decode_from(&mut good.as_slice())?, Some(sense(7)));
    codec.encode_into(&sense(7), &mut output)?;
    assert_eq!(output, good);
    Ok(())
}

#[test]
fn corrupt_frame_and_partial_write_poison_both_directions() -> Result<()> {
    let mut codec = BinaryFrameCodec::default();
    let mut bad = batch(&[sense(1), sense(3)]);
    *bad.last_mut().unwrap() ^= 1;
    let good = single(&sense(4));
    let wire = [bad.as_slice(), &good].concat();
    let mut input = wire.as_slice();
    codec.push(&drive(42))?;
    assert!(codec.decode_from(&mut input).is_err());
    assert!(codec.decode_from(&mut input).is_err());
    assert_eq!(input, good);
    require_reset(&mut codec)?;

    assert!(codec
        .decode_exact(&malformed(SingleDrive, &[0; 8]))
        .is_err());
    require_reset(&mut codec)?;
    for batch in [false, true] {
        let mut prefix = [0; 6];
        let mut writer = &mut prefix[..];
        let failed = if batch {
            codec.encode_batch_into(&[sense(1), sense(2)], &mut writer)
        } else {
            codec.encode_into(&sense(1), &mut writer)
        };
        assert!(failed.is_err());
        assert_eq!(&prefix[..4], b"ZCV4");
        require_reset(&mut codec)?;
    }
    Ok(())
}

#[test]
fn clean_eof_is_only_between_complete_envelopes() -> Result<()> {
    let mut codec = BinaryFrameCodec::default();
    let bytes = batch(&[sense(2), sense(7)]);
    let mut input = bytes.as_slice();
    assert!(codec.decode_next(&mut io::empty())?.is_none());
    assert_eq!(codec.decode_from(&mut input)?, Some(sense(2)));
    assert!(input.is_empty());
    assert_eq!(codec.decode_from(&mut input)?, Some(sense(7)));
    assert_eq!(codec.decode_from(&mut input)?, None);
    assert!(codec.decode_next(&mut input)?.is_none());
    assert!(codec
        .decode_next(&mut bytes.as_slice())?
        .unwrap()
        .frames()
        .eq([sense(2), sense(7)]));

    for cut in 1..bytes.len() {
        assert!(codec.decode_next(&mut &bytes[..cut]).is_err());
        assert!(codec.decode_from(&mut bytes.as_slice()).is_err());
        codec.reset();
        assert!(codec.decode_from(&mut &bytes[..cut]).is_err());
        assert!(codec.decode_next(&mut bytes.as_slice()).is_err());
        codec.reset();
    }
    Ok(())
}
