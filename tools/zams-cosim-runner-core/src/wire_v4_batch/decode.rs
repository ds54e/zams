//! Read and validate a complete envelope before exposing its first tick.
use super::Result;
use super::{
    check_legacy_size,
    framing::{header, is_extension, payload, Packet},
    values::{list, take},
    BinaryFrameCodec, FrameKind, Tick, Values, HEADER, MAX_BATCH,
};
use crate::{wire_v4::CHECKPOINT_VERSION, FrameV4};
use std::io::Read;
use FrameKind::*;

impl BinaryFrameCodec {
    pub(super) fn pending(&self) -> Option<(FrameKind, usize)> {
        self.cursor.filter(|&(_, idx)| idx < self.ticks.len())
    }

    // Arm before the first fallible operation. Only a fully validated frame
    // or EOF between frames can release the stream again.
    pub(super) fn begin_read(&mut self) -> Result<()> {
        self.ready()?;
        if self.pending().is_some() {
            return Err("finish reading the current batch with decode_from".into());
        }
        self.cursor = None;
        self.poisoned = true;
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
        let view = BatchTickFrame {
            kind,
            data: &self.rx[HEADER..],
            ticks: &self.ticks[idx..],
        };
        let frame = view.frames().next().ok_or("empty binary batch");
        let frame = frame.inspect_err(|_| self.poison())?;
        self.cursor = Some((kind, idx + 1));
        Ok(Some(frame))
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
