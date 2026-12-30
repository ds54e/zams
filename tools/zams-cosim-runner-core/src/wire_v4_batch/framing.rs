//! Size bounds and CRC checks common to tick and negotiated extension frames.
use super::Result;
use super::{BinaryFrameCodec, FrameKind, EXTENSION, HEADER, MAGIC_VERSION, MAX_BINARY};
use crate::FrameV4;
use std::io::{ErrorKind, Read};
use FrameKind::*;

pub(super) fn crc32(bytes: &[u8]) -> u32 {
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

pub(super) enum Packet {
    Ticks(FrameKind),
    Extension,
}

impl Packet {
    pub(super) fn ticks(self) -> Result<FrameKind> {
        match self {
            Self::Ticks(kind) => Ok(kind),
            Self::Extension => Err("expected binary tick frame".into()),
        }
    }
}

pub(super) fn is_extension(frame: &FrameV4) -> bool {
    !matches!(
        frame,
        FrameV4::Sense { .. } | FrameV4::Drive { .. } | FrameV4::Checkpoint(_)
    )
}

pub(super) fn payload(wire: &[u8]) -> Result<&[u8]> {
    let (body, crc) = wire.split_at(wire.len() - 4);
    if crc32(body).to_be_bytes() != crc {
        return Err("binary CRC mismatch".into());
    }
    Ok(&body[HEADER..])
}

pub(super) fn header(bytes: &[u8], extensions: bool) -> Result<(Packet, usize)> {
    if bytes.len() < HEADER || &bytes[..5] != MAGIC_VERSION {
        return Err("invalid binary magic or version".into());
    }
    let kind = match bytes[5] {
        EXTENSION if extensions => Packet::Extension,
        1 => Packet::Ticks(SingleSense),
        2 => Packet::Ticks(SingleDrive),
        3 => Packet::Ticks(BatchSense),
        4 => Packet::Ticks(BatchDrive),
        5 => Packet::Ticks(Checkpoint),
        _ => return Err("unknown binary frame kind".into()),
    };
    let len = u32::from_be_bytes(bytes[6..HEADER].try_into()?) as usize;
    if len > MAX_BINARY {
        return Err("oversize binary payload".into());
    }
    Ok((kind, HEADER + len + 4))
}

impl BinaryFrameCodec {
    pub(super) fn read_wire(&mut self, input: &mut impl Read) -> Result<Option<Packet>> {
        self.begin_read()?;
        let n = loop {
            match input.read(&mut self.rx[..HEADER]) {
                Err(e) if e.kind() == ErrorKind::Interrupted => continue,
                result => break result?,
            }
        };
        if n == 0 {
            self.poisoned = false;
            return Ok(None);
        }
        input.read_exact(&mut self.rx[n..HEADER])?;
        let (kind, size) = header(&self.rx, self.extensions)?;
        self.rx.resize(size, 0);
        input.read_exact(&mut self.rx[HEADER..])?;
        Ok(Some(kind))
    }
}
