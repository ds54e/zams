//! Opt-in binary V4. Both peers must select this transport before exchanging data.
//! A big-endian frame carries ZCV4, version 1, kind, u32 payload length, payload and
//! IEEE CRC-32 of header and payload. Batches prefix their ticks with a u8 count.
//! Each tick has a u64 time and one V4 value list. Checkpoints prefix the time
//! with the V4 checkpoint version and carry both lists (sense then drive).
//! Counts below 255 use one byte. Larger lists use 0xff and a 24-bit count.
//! Value tags, planes and IEEE words are identical to the line codec.
use crate::wire_v4::{CHECKPOINT_VERSION, PROTOCOL_V4};
use crate::{FrameV4, LogicVector, NortonNet, PortValue, ProtocolCapabilities, Result};
use std::io::{Read, Write};
use std::ops::Range;

pub const MAX_BINARY: usize = (64 * 1024 * 1024 - PROTOCOL_V4.len() - 1) / 2;
pub const MAX_BATCH: usize = 128;
const HEADER: usize = 10;
const MAGIC_VERSION: &[u8; 5] = b"ZCV4\x01";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum FrameKind {
    SingleSense = 1,
    SingleDrive = 2,
    BatchSense = 3,
    BatchDrive = 4,
    Checkpoint = 5,
}

use FrameKind::*;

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

// Every tick must also fit its legacy tag, time, u32 counts and checkpoint version.
fn check_legacy_size(kind: FrameKind, values: usize) -> Result<()> {
    let overhead = if kind == Checkpoint { 18 } else { 13 };
    if values + overhead > MAX_BINARY {
        return Err("oversize V4 frame".into());
    }
    Ok(())
}

fn put_values(out: &mut Vec<u8>, values: &[PortValue]) -> Result<usize> {
    // At least nine bytes per value, so every legal count fits in 24 bits.
    if out.len() >= HEADER + MAX_BINARY || values.len() > MAX_BINARY / 9 {
        return Err("oversize binary payload".into());
    }
    out.push(values.len().min(255) as u8);
    if values.len() >= 255 {
        out.extend(&(values.len() as u32).to_be_bytes()[1..]);
    }
    let start = out.len();
    for value in values {
        match value {
            PortValue::Logic(bits) => {
                let (a, b) = bits.planes();
                if out.len() + 5 + 16 * a.len() > HEADER + MAX_BINARY {
                    return Err("oversize logic planes".into());
                }
                out.push(b'L');
                out.extend(bits.width().to_be_bytes());
                for word in a.iter().chain(b) {
                    out.extend(word.to_be_bytes());
                }
            }
            PortValue::Real(x) => {
                out.push(b'R');
                out.extend(x.to_be_bytes());
            }
            PortValue::Norton(n) => {
                out.push(b'N');
                for x in [n.up, n.down, n.g_eq, n.i_eq, n.cap] {
                    out.extend(x.to_be_bytes());
                }
            }
        }
        if out.len() > HEADER + MAX_BINARY {
            return Err("oversize binary payload".into());
        }
    }
    Ok(out.len() - start)
}

struct Tick {
    time: u64,
    sense: Range<usize>,
    drive: Range<usize>,
}

/// Scratch grows to the largest frame seen. The transmit buffer doubles as
/// the pending batch. There is no implicit flush of the underlying writer.
pub struct BinaryFrameCodec {
    tx: Vec<u8>,
    rx: Vec<u8>,
    ticks: Vec<Tick>,
    last: Option<u64>,
}

impl Default for BinaryFrameCodec {
    fn default() -> Self {
        Self {
            tx: Vec::with_capacity(32 * 1024),
            rx: vec![0; 32 * 1024],
            ticks: Vec::with_capacity(MAX_BATCH),
            last: None,
        }
    }
}

impl BinaryFrameCodec {
    /// Discard all uncommitted ticks, including their ordering constraint.
    pub fn rollback(&mut self) {
        self.tx.clear();
        self.last = None;
    }

    fn append(&mut self, frame: &FrameV4, batch: bool) -> Result<()> {
        frame.validate(ProtocolCapabilities::FULL)?;
        let (kind, time, values) = match frame {
            FrameV4::Sense { tick, values } => {
                (if batch { BatchSense } else { SingleSense }, *tick, values)
            }
            FrameV4::Drive { tick, values } => {
                (if batch { BatchDrive } else { SingleDrive }, *tick, values)
            }
            FrameV4::Checkpoint(c) if !batch => (Checkpoint, c.tick, &c.sense),
            _ => return Err("unsupported binary frame or batch member".into()),
        };
        if self.tx.is_empty() {
            self.tx.extend(MAGIC_VERSION);
            self.tx.push(kind as u8);
            self.tx.resize(HEADER + usize::from(batch), 0);
        }
        if batch {
            if self.tx[5] != kind as u8 || self.tx[HEADER] as usize >= MAX_BATCH {
                return Err("mixed or oversize batch".into());
            }
            if self.last.is_some_and(|last| time <= last) {
                return Err("batch ticks must increase".into());
            }
            self.last = Some(time);
            self.tx[HEADER] += 1;
        } else if kind == Checkpoint {
            self.tx.push(CHECKPOINT_VERSION);
        }
        self.tx.extend(time.to_be_bytes());
        let mut size = put_values(&mut self.tx, values)?;
        if let FrameV4::Checkpoint(c) = frame {
            size += put_values(&mut self.tx, &c.drive)?;
        }
        check_legacy_size(kind, size)
    }

    /// Stage one Sense or Drive. An invalid tick cancels the entire batch.
    pub fn push(&mut self, frame: &FrameV4) -> Result<()> {
        self.append(frame, true).inspect_err(|_| self.rollback())
    }

    /// Emit all pending ticks in one frame. A write failure ends the stream.
    pub fn flush_batch(&mut self, out: &mut impl Write) -> Result<()> {
        if self.tx.is_empty() {
            return Err("empty batch".into());
        }
        let len = self.tx.len() - HEADER;
        self.tx[6..HEADER].copy_from_slice(&(len as u32).to_be_bytes());
        self.tx.extend(crc32(&self.tx).to_be_bytes());
        let result = out.write_all(&self.tx);
        self.rollback();
        result.map_err(Into::into)
    }

    /// Encode a single tick or checkpoint. A checkpoint cancels pending ticks.
    pub fn encode_into(&mut self, frame: &FrameV4, out: &mut impl Write) -> Result<()> {
        if matches!(frame, FrameV4::Checkpoint(_)) {
            self.rollback();
        } else if !self.tx.is_empty() {
            return Err("batch pending".into());
        }
        self.append(frame, false).inspect_err(|_| self.rollback())?;
        self.flush_batch(out)
    }

    /// Emit 1..=MAX_BATCH strictly increasing ticks of one direction.
    pub fn encode_batch_into(&mut self, frames: &[FrameV4], out: &mut impl Write) -> Result<()> {
        if !self.tx.is_empty() {
            return Err("batch pending".into());
        }
        for frame in frames {
            self.push(frame)?;
        }
        self.flush_batch(out)
    }

    /// Borrow exactly one complete frame, with no trailing bytes.
    pub fn decode_exact<'a>(&'a mut self, bytes: &'a [u8]) -> Result<BatchTickFrame<'a>> {
        let (kind, size) = header(bytes)?;
        if bytes.len() != size {
            return Err("incorrect binary frame length".into());
        }
        self.decode(kind, Some(bytes))
    }

    /// Read exactly one frame from a live pipe, leaving the next header unread.
    /// EOF, including an empty read, is an error when a frame is expected.
    pub fn decode_batch_from(&mut self, input: &mut impl Read) -> Result<BatchTickFrame<'_>> {
        input.read_exact(&mut self.rx[..HEADER])?;
        let (kind, size) = header(&self.rx)?;
        self.rx.resize(size, 0);
        input.read_exact(&mut self.rx[HEADER..])?;
        self.decode(kind, None)
    }

    fn decode<'a>(
        &'a mut self,
        kind: FrameKind,
        external: Option<&'a [u8]>,
    ) -> Result<BatchTickFrame<'a>> {
        let wire = external.unwrap_or(&self.rx);
        let (body, crc) = wire.split_at(wire.len() - 4);
        if crc32(body).to_be_bytes() != crc {
            return Err("binary CRC mismatch".into());
        }
        self.ticks.clear();
        let data = &body[HEADER..];
        let len = data.len();
        let mut src = data;
        let count = match kind {
            BatchSense | BatchDrive => take::<1>(&mut src)?[0] as usize,
            Checkpoint if take::<1>(&mut src)?[0] != CHECKPOINT_VERSION => {
                return Err("bad checkpoint version".into())
            }
            _ => 1,
        };
        if !(1..=MAX_BATCH).contains(&count) {
            return Err("invalid batch count".into());
        }
        for _ in 0..count {
            let time = u64::from_be_bytes(take(&mut src)?);
            if self.ticks.last().is_some_and(|t| time <= t.time) {
                return Err("batch ticks must increase".into());
            }
            let first = list(&mut src, len)?;
            let (sense, drive) = match kind {
                SingleSense | BatchSense => (first, 0..0),
                SingleDrive | BatchDrive => (0..0, first),
                Checkpoint => (first, list(&mut src, len)?),
            };
            check_legacy_size(kind, sense.len() + drive.len())?;
            self.ticks.push(Tick { time, sense, drive });
        }
        if !src.is_empty() {
            return Err("trailing binary payload".into());
        }
        if kind == Checkpoint {
            self.rollback();
        }
        Ok(BatchTickFrame {
            kind,
            data: &external.unwrap_or(&self.rx)[HEADER..HEADER + len],
            ticks: &self.ticks,
        })
    }
}

fn header(bytes: &[u8]) -> Result<(FrameKind, usize)> {
    if bytes.len() < HEADER || &bytes[..5] != MAGIC_VERSION {
        return Err("invalid binary magic or version".into());
    }
    let kind = match bytes[5] {
        1 => SingleSense,
        2 => SingleDrive,
        3 => BatchSense,
        4 => BatchDrive,
        5 => Checkpoint,
        _ => return Err("unknown binary frame kind".into()),
    };
    let len = u32::from_be_bytes(bytes[6..HEADER].try_into()?) as usize;
    if len > MAX_BINARY {
        return Err("oversize binary payload".into());
    }
    Ok((kind, HEADER + len + 4))
}

/// Fully validated view of one frame. Borrowed values stay valid until the
/// next operation on the codec. Use frames() only when ownership is needed.
pub struct BatchTickFrame<'a> {
    kind: FrameKind,
    data: &'a [u8],
    ticks: &'a [Tick],
}

impl<'a> BatchTickFrame<'a> {
    pub fn kind(&self) -> FrameKind {
        self.kind
    }

    /// Each item contains time, sense values and drive values, in that order.
    pub fn ticks(&self) -> impl ExactSizeIterator<Item = (u64, Values<'a>, Values<'a>)> + '_ {
        self.ticks.iter().map(|t| {
            (
                t.time,
                Values(&self.data[t.sense.clone()]),
                Values(&self.data[t.drive.clone()]),
            )
        })
    }

    /// Materialize legacy frames, allocating their owned lists and logic planes.
    pub fn frames(&self) -> impl ExactSizeIterator<Item = FrameV4> + '_ {
        self.ticks().map(|(tick, sense, drive)| match self.kind {
            SingleSense | BatchSense => FrameV4::Sense {
                tick,
                values: sense.owned(),
            },
            SingleDrive | BatchDrive => FrameV4::Drive {
                tick,
                values: drive.owned(),
            },
            Checkpoint => FrameV4::Checkpoint(crate::CheckpointV4 {
                tick,
                sense: sense.owned(),
                drive: drive.owned(),
            }),
        })
    }
}

/// Logic words are big-endian and ordered least significant word first.
#[derive(Clone, Copy, Debug)]
pub enum ValueRef<'a> {
    Logic {
        width: u32,
        aval: &'a [[u8; 8]],
        bval: &'a [[u8; 8]],
    },
    Real(f64),
    Norton(NortonNet),
}

#[derive(Clone)]
pub struct Values<'a>(&'a [u8]);

impl<'a> Iterator for Values<'a> {
    type Item = ValueRef<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        (!self.0.is_empty()).then(|| value(&mut self.0).expect("validated value"))
    }
}

impl Values<'_> {
    fn owned(self) -> Vec<PortValue> {
        let words = |plane: &[[u8; 8]]| plane.iter().copied().map(u64::from_be_bytes).collect();
        self.map(|v| match v {
            ValueRef::Logic { width, aval, bval } => PortValue::Logic(
                LogicVector::new(width, words(aval), words(bval)).expect("validated logic"),
            ),
            ValueRef::Real(x) => PortValue::Real(x),
            ValueRef::Norton(n) => PortValue::Norton(n),
        })
        .collect()
    }
}

fn take<const N: usize>(src: &mut &[u8]) -> Result<[u8; N]> {
    let (field, rest) = src.split_first_chunk().ok_or("short binary field")?;
    *src = rest;
    Ok(*field)
}

fn list(src: &mut &[u8], len: usize) -> Result<Range<usize>> {
    let mut count = take::<1>(src)?[0] as u32;
    if count == 255 {
        let [a, b, c] = take(src)?;
        count = u32::from_be_bytes([0, a, b, c]);
        if count < 255 {
            return Err("noncanonical list length".into());
        }
    }
    let start = len - src.len();
    for _ in 0..count {
        value(src)?;
    }
    Ok(start..len - src.len())
}

fn value<'a>(src: &mut &'a [u8]) -> Result<ValueRef<'a>> {
    match take::<1>(src)?[0] {
        b'L' => {
            let width = u32::from_be_bytes(take(src)?);
            let words = width.div_ceil(64) as usize;
            if words == 0 {
                return Err("invalid logic width".into());
            }
            let planes = src.split_off(..16 * words).ok_or("short planes")?;
            let (aval, bval) = planes.as_chunks::<8>().0.split_at(words);
            let high = |p: &[[u8; 8]]| u64::from_be_bytes(p[words - 1]);
            let used = width % 64;
            if used != 0 && (high(aval) | high(bval)) >> used != 0 {
                return Err("nonzero logic padding".into());
            }
            Ok(ValueRef::Logic { width, aval, bval })
        }
        b'R' => {
            let x = f64::from_be_bytes(take(src)?);
            if !x.is_finite() {
                return Err("nonfinite real".into());
            }
            Ok(ValueRef::Real(x))
        }
        b'N' => {
            let mut read = || -> Result<f64> { Ok(f64::from_be_bytes(take(src)?)) };
            let n = NortonNet {
                up: read()?,
                down: read()?,
                g_eq: read()?,
                i_eq: read()?,
                cap: read()?,
            };
            if [n.up, n.down, n.g_eq, n.cap]
                .iter()
                .any(|&x| !x.is_finite() || x < 0.)
                || !n.i_eq.is_finite()
            {
                return Err("invalid Norton net".into());
            }
            Ok(ValueRef::Norton(n))
        }
        _ => Err("unknown binary value tag".into()),
    }
}
