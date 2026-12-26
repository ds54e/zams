//! Opt-in binary V4. Both peers must select this transport before exchanging data.
//! A big-endian frame carries ZCV4, version 1, kind, u32 payload length, payload and
//! IEEE CRC-32 of header and payload. Batches prefix their ticks with a u8 count.
//! Each tick has a u64 time and one V4 value list. Checkpoints prefix the time
//! with the V4 checkpoint version and carry both lists (sense then drive).
//! Counts below 255 use one byte. Larger lists use 0xff and a 24-bit count.
//! Value tags, planes and IEEE words are identical to the line codec.
//! With observation or snapshots negotiated, kind 0x80 carries one unhexed
//! V4 extension frame. It never substitutes for a tick or a checkpoint.
mod framing;
mod values;

use crate::wire_v4::{CHECKPOINT_VERSION, PROTOCOL_V4};
use crate::{FrameV4, ProtocolCapabilities, Result};
use framing::{crc32, header, is_extension, payload, Packet};
use std::io::{Read, Write};
use std::ops::Range;
use values::{list, put_values, take};
pub use values::{ValueRef, Values};

pub const MAX_BINARY: usize = (64 * 1024 * 1024 - PROTOCOL_V4.len() - 1) / 2;
pub const MAX_BATCH: usize = 128;
const HEADER: usize = 10;
const EXTENSION: u8 = 0x80;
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

// Every tick must also fit its legacy tag, time, u32 counts and checkpoint version.
fn check_legacy_size(kind: FrameKind, values: usize) -> Result<()> {
    let overhead = if kind == Checkpoint { 18 } else { 13 };
    if values + overhead > MAX_BINARY {
        return Err("oversize V4 frame".into());
    }
    Ok(())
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
    poisoned: bool,
    // Received kind and index of the next owned tick. Retain the kind
    // through the last reply, including a one-tick batch.
    cursor: Option<(FrameKind, usize)>,
    extensions: bool,
}

impl Default for BinaryFrameCodec {
    fn default() -> Self {
        Self {
            tx: Vec::with_capacity(32 * 1024),
            rx: vec![0; 32 * 1024],
            ticks: Vec::with_capacity(MAX_BATCH),
            last: None,
            poisoned: false,
            cursor: None,
            extensions: false,
        }
    }
}

impl BinaryFrameCodec {
    pub(crate) fn for_bridge(caps: ProtocolCapabilities) -> Self {
        Self {
            extensions: caps.observe || caps.snapshot,
            ..Self::default()
        }
    }

    /// Reuse scratch on a fresh stream only. Never try to resynchronize in place.
    pub fn reset(&mut self) {
        self.rollback();
        self.ticks.clear();
        self.cursor = None;
        self.poisoned = false;
    }

    pub fn is_poisoned(&self) -> bool {
        self.poisoned
    }

    pub(crate) fn poison(&mut self) {
        self.poisoned = true;
    }

    fn ready(&self) -> Result<()> {
        if self.poisoned {
            return Err("binary stream poisoned, reset on a fresh stream".into());
        }
        Ok(())
    }

    /// Discard staged sends without clearing a stream error.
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
        self.ready()?;
        self.append(frame, true).inspect_err(|_| self.rollback())
    }

    /// Emit all pending ticks in one frame. A write failure ends the stream.
    pub fn flush_batch(&mut self, out: &mut impl Write) -> Result<()> {
        self.ready()?;
        if self.tx.is_empty() {
            return Err("empty batch".into());
        }
        let len = self.tx.len() - HEADER;
        self.tx[6..HEADER].copy_from_slice(&(len as u32).to_be_bytes());
        self.tx.extend(crc32(&self.tx).to_be_bytes());
        let result = out.write_all(&self.tx);
        self.rollback();
        self.poisoned = result.is_err();
        result.map_err(Into::into)
    }

    /// Encode a single tick or checkpoint. A checkpoint cancels pending ticks.
    pub fn encode_into(&mut self, frame: &FrameV4, out: &mut impl Write) -> Result<()> {
        self.ready()?;
        if matches!(frame, FrameV4::Checkpoint(_)) {
            self.rollback();
        } else if !self.tx.is_empty() {
            return Err("batch pending".into());
        }
        if self.extensions && is_extension(frame) {
            let bytes = frame.encode()?;
            self.tx.extend(MAGIC_VERSION);
            self.tx.push(EXTENSION);
            self.tx.resize(HEADER, 0);
            self.tx.extend(bytes);
        } else {
            self.append(frame, false).inspect_err(|_| self.rollback())?;
        }
        self.flush_batch(out)
    }

    // A synchronous runner must answer exactly the batch just received.
    pub(crate) fn send(&mut self, frame: &FrameV4, out: &mut impl Write) -> Result<()> {
        if matches!(
            (frame, self.cursor),
            (FrameV4::Drive { .. }, Some((BatchSense, _)))
        ) {
            self.push(frame)?;
            if self.pending().is_some() {
                return Ok(());
            }
            self.flush_batch(out)?;
            self.cursor = None;
        } else {
            self.encode_into(frame, out)?;
        }
        self.flush_writer(out)
    }

    pub(crate) fn flush_writer(&mut self, out: &mut impl Write) -> Result<()> {
        self.ready()?;
        out.flush().inspect_err(|_| self.poison())?;
        Ok(())
    }

    /// Emit 1..=MAX_BATCH strictly increasing ticks of one direction.
    pub fn encode_batch_into(&mut self, frames: &[FrameV4], out: &mut impl Write) -> Result<()> {
        self.ready()?;
        if !self.tx.is_empty() {
            return Err("batch pending".into());
        }
        for frame in frames {
            self.push(frame)?;
        }
        self.flush_batch(out)
    }

    fn pending(&self) -> Option<(FrameKind, usize)> {
        self.cursor.filter(|&(_, idx)| idx < self.ticks.len())
    }

    // Arm before the first fallible operation. Only a fully validated frame
    // or EOF between frames can release the stream again.
    fn begin_read(&mut self) -> Result<()> {
        self.ready()?;
        if self.pending().is_some() {
            return Err("finish reading the current batch with decode_from".into());
        }
        self.cursor = None;
        self.poison();
        Ok(())
    }

    /// Borrow exactly one complete frame, with no trailing bytes.
    pub fn decode_exact<'a>(&'a mut self, bytes: &'a [u8]) -> Result<BatchTickFrame<'a>> {
        self.begin_read()?;
        let (kind, size) = header(bytes, false)?;
        if bytes.len() != size {
            return Err("incorrect binary frame length".into());
        }
        self.decode(kind.ticks()?, Some(bytes))
    }

    /// Borrow one tick envelope. EOF is clean only before the first header byte.
    pub fn decode_next(&mut self, input: &mut impl Read) -> Result<Option<BatchTickFrame<'_>>> {
        self.read_wire(input)?
            .map(|packet| self.decode(packet.ticks()?, None))
            .transpose()
    }

    /// Require a tick envelope, including when the peer has closed its pipe.
    pub fn decode_batch_from(&mut self, input: &mut impl Read) -> Result<BatchTickFrame<'_>> {
        self.decode_next(input)?
            .ok_or_else(|| "expected binary frame".into())
    }

    /// Deliver one owned frame at a time from fully validated batches.
    pub fn decode_from(&mut self, input: &mut impl Read) -> Result<Option<FrameV4>> {
        self.ready()?;
        let (kind, idx) = if let Some(pending) = self.pending() {
            pending
        } else {
            match self.read_wire(input)? {
                None => return Ok(None),
                Some(Packet::Extension) => {
                    let frame = FrameV4::decode(payload(&self.rx)?)?;
                    if !is_extension(&frame) {
                        return Err("unexpected tick in binary extension".into());
                    }
                    self.poisoned = false;
                    return Ok(Some(frame));
                }
                Some(Packet::Ticks(kind)) => {
                    self.decode(kind, None)?;
                    (kind, 0)
                }
            }
        };
        self.cursor = Some((kind, idx + 1));
        let view = BatchTickFrame {
            kind,
            data: &self.rx[HEADER..],
            ticks: &self.ticks[idx..=idx],
        };
        let frame = view.frames().next();
        Ok(frame)
    }

    fn decode<'a>(
        &'a mut self,
        kind: FrameKind,
        external: Option<&'a [u8]>,
    ) -> Result<BatchTickFrame<'a>> {
        let data = payload(external.unwrap_or(&self.rx))?;
        self.ticks.clear();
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
        self.poisoned = false;
        Ok(BatchTickFrame {
            kind,
            data: &external.unwrap_or(&self.rx)[HEADER..HEADER + len],
            ticks: &self.ticks,
        })
    }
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
