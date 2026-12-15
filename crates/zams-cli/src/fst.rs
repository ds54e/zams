//! Streaming GTKWave FST with a single module and a 1 fs time base.
//! Fixed-width integers are big endian. Doubles use the header probe's endian.
use crate::xwf2::lz4;
use std::io::{Error, Result, Seek, SeekFrom, Write};

const CHUNK: usize = 8 << 20;
const HEADER: usize = 330;

#[derive(Clone, Copy, PartialEq)]
pub enum Kind {
    Real,
    Wire,
}

fn varint(out: &mut Vec<u8>, mut n: u64) {
    while n >= 128 {
        out.push(n as u8 | 128);
        n >>= 7;
    }
    out.push(n as u8);
}

fn block(out: &mut impl Write, tag: u8, body: &[u8]) -> Result<()> {
    out.write_all(&[tag])?;
    out.write_all(&(8 + body.len() as u64).to_be_bytes())?;
    out.write_all(body)
}

struct Signal {
    kind: Kind,
    held: u64,
    frame: u64,
    index: u64,
    chain: Vec<u8>,
}

impl Signal {
    fn change(&mut self, index: u64, value: u64, initial: bool) -> usize {
        if initial && self.chain.is_empty() {
            self.frame = value;
        }
        let before = self.chain.len();
        let delta = index - self.index;
        self.index = index;
        self.held = value;
        match self.kind {
            Kind::Real => {
                varint(&mut self.chain, delta << 1 | 1);
                self.chain.extend(value.to_le_bytes());
            }
            Kind::Wire => {
                let code = match value {
                    0 | 1 => delta << 2 | value << 1,
                    2 => delta << 4 | 1,
                    _ => delta << 4 | 3,
                };
                varint(&mut self.chain, code);
            }
        }
        self.chain.len() - before
    }
}

pub struct Writer<W> {
    out: W,
    signals: Vec<Signal>,
    pending: Vec<f64>,
    tick: u64,
    first: u64,
    start: u64,
    end: u64,
    sections: u64,
    times: Vec<u8>,
    count: u64,
    chain_bytes: usize,
    compressor: lz4::Scratch,
    packed: Vec<u8>,
}

impl<W: Write + Seek> Writer<W> {
    /// Start a new trace on an empty stream. Handles follow declaration order.
    pub fn new(mut out: W, vars: &[(&str, Kind)]) -> Result<Self> {
        if vars.is_empty() {
            return Err(Error::other("FST requires at least one signal"));
        }
        let mut hierarchy = b"\xfe\0zams\0\0".to_vec();
        let n = vars.len() as u64;
        let mut geometry = n.to_be_bytes().repeat(2); // raw length, max handle
        let mut signals = Vec::with_capacity(vars.len());
        for &(name, kind) in vars {
            if name.is_empty() || name.contains('\0') || name.len() > 512 {
                return Err(Error::other("invalid FST signal name"));
            }
            let wire = kind == Kind::Wire;
            geometry.push(u8::from(wire));
            hierarchy.extend([if wire { 16 } else { 3 }, 0]); // VCD type, implicit direction
            hierarchy.extend(name.as_bytes());
            hierarchy.extend([0, if wire { 1 } else { 8 }, 0]); // terminator, width, no alias
            signals.push(Signal {
                kind,
                held: 0,
                frame: 0,
                index: 0,
                chain: Vec::new(),
            });
        }
        hierarchy.push(255);
        let mut packed = (hierarchy.len() as u64).to_be_bytes().to_vec();
        let mut compressor = lz4::Scratch::default();
        compressor.compress_into(&hierarchy, &mut packed);
        out.write_all(&[0; HEADER])?;
        block(&mut out, 6, &packed)?; // FST_BL_HIER_LZ4
        block(&mut out, 3, &geometry)?; // FST_BL_GEOM
        Ok(Self {
            out,
            signals,
            pending: Vec::new(),
            tick: 0,
            first: 0,
            start: 0,
            end: 0,
            sections: 0,
            times: Vec::new(),
            count: 0,
            chain_bytes: 0,
            compressor,
            packed,
        })
    }

    /// Append a sample in femtoseconds. Wire values 0, 1, 2, 3 denote 0, 1, x, z.
    pub fn row(&mut self, tick: u64, values: &[f64]) -> Result<()> {
        if values.len() != self.signals.len() || tick < self.tick {
            return Err(Error::other("invalid FST row width or decreasing time"));
        }
        if self
            .signals
            .iter()
            .zip(values)
            .any(|(s, &v)| s.kind == Kind::Wire && !matches!(v, 0. | 1. | 2. | 3.))
        {
            return Err(Error::other("invalid FST wire value"));
        }
        if self.pending.is_empty() {
            if self.count != 0 {
                return Err(Error::other("cannot mix sparse changes and FST rows"));
            }
        } else {
            self.commit(Some(values))?;
        }
        self.tick = tick;
        self.pending.clear();
        self.pending.extend_from_slice(values);
        Ok(())
    }

    /// Advance a sparse trace, preserving the order of changes at the same fs.
    /// Sparse traces supply their own real anchors and cannot mix with row().
    pub fn time(&mut self, tick: u64) -> Result<()> {
        if !self.pending.is_empty() || tick < self.end {
            return Err(Error::other("invalid sparse FST time"));
        }
        if self.count == 0 || tick != self.end || self.chain_bytes >= CHUNK {
            self.push_time(tick)?;
        }
        Ok(())
    }

    /// Emit a change on a zero-based handle, even at a repeated timestamp.
    pub fn change_at(&mut self, tick: u64, handle: usize, value: f64) -> Result<()> {
        let s = self
            .signals
            .get(handle)
            .ok_or_else(|| Error::other("invalid FST handle"))?;
        let v = match s.kind {
            Kind::Real => value.to_bits(),
            Kind::Wire if matches!(value, 0. | 1. | 2. | 3.) => value as u64,
            Kind::Wire => return Err(Error::other("invalid FST wire value")),
        };
        self.time(tick)?;
        self.chain_bytes += self.signals[handle].change(self.count - 1, v, self.sections == 0);
        Ok(())
    }

    fn push_time(&mut self, tick: u64) -> Result<()> {
        if self.chain_bytes + self.times.len() >= CHUNK {
            self.flush_section()?;
        }
        if self.sections == 0 && self.count == 0 {
            self.first = tick;
            self.start = tick;
        }
        // The first entry is absolute, including nonzero T0.
        let base = if self.count == 0 { 0 } else { self.end };
        varint(&mut self.times, tick - base);
        self.end = tick;
        self.count += 1;
        Ok(())
    }

    // Delay one row so the final flat sample before a slope is retained even
    // across a section boundary. Wires are step functions and need no anchor.
    fn commit(&mut self, next: Option<&[f64]>) -> Result<()> {
        self.push_time(self.tick)?;
        let initial = self.sections == 0 && self.count == 1;
        for (i, (s, &sample)) in self.signals.iter_mut().zip(&self.pending).enumerate() {
            let v = match s.kind {
                Kind::Real => sample.to_bits(),
                Kind::Wire => sample as u64,
            };
            let anchor = s.kind == Kind::Real && next.is_some_and(|row| row[i].to_bits() != v);
            if initial || s.held != v || anchor {
                self.chain_bytes += s.change(self.count - 1, v, initial);
            }
        }
        Ok(())
    }

    fn flush_section(&mut self) -> Result<()> {
        let n = self.signals.len() as u64;
        let mut body = Vec::new();
        for word in [self.start, self.end, self.chain_bytes as u64] {
            body.extend(word.to_be_bytes());
        }
        let len = self
            .signals
            .iter()
            .map(|s| if s.kind == Kind::Wire { 1 } else { 8 })
            .sum();
        for word in [len, len, n] {
            varint(&mut body, word);
        }
        for s in &mut self.signals {
            match s.kind {
                Kind::Real => body.extend(s.frame.to_le_bytes()),
                Kind::Wire => body.push(b"01xz"[s.frame as usize]),
            }
            s.frame = s.held;
        }
        varint(&mut body, n);
        let mut previous = body.len();
        body.push(b'4');
        let mut index = Vec::new();
        let mut skipped = 0;
        for s in &mut self.signals {
            if s.chain.is_empty() {
                skipped += 1;
                continue;
            }
            if skipped != 0 {
                varint(&mut index, skipped << 1);
                skipped = 0;
            }
            // ALIAS2 uses signed LEB128 for positive offset deltas.
            let delta = body.len() - previous;
            previous = body.len();
            varint(&mut index, (delta as u64) << 1 | 1);
            let last = index.last_mut().unwrap();
            if *last & 64 != 0 {
                *last |= 128;
                index.push(0);
            }
            // Raw LZ4 cannot start a match in the final twelve bytes.
            self.packed.clear();
            if s.chain.len() > 12 {
                self.compressor.compress_into(&s.chain, &mut self.packed);
            }
            if !self.packed.is_empty() && self.packed.len() < s.chain.len() {
                varint(&mut body, s.chain.len() as u64);
                body.extend_from_slice(&self.packed);
            } else {
                body.push(0);
                body.extend(&s.chain);
            }
            s.chain.clear();
            s.index = 0;
        }
        if skipped != 0 {
            varint(&mut index, skipped << 1);
        }
        body.extend(&index);
        body.extend((index.len() as u64).to_be_bytes());
        let len = self.times.len() as u64;
        body.append(&mut self.times);
        for word in [len, len, self.count] {
            body.extend(word.to_be_bytes());
        }
        block(&mut self.out, 8, &body)?; // FST_BL_VCDATA_DYN_ALIAS2
        self.sections += 1;
        self.start = self.end;
        self.chain_bytes = 0;
        self.count = 0;
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        if !self.pending.is_empty() {
            self.commit(None)?;
        } else if self.count == 0 {
            return Err(Error::other("empty FST trace"));
        }
        self.flush_section()?;
        let n = self.signals.len() as u64;
        let mut header = self.first.to_be_bytes().to_vec();
        header.extend(self.end.to_be_bytes());
        header.extend(std::f64::consts::E.to_le_bytes());
        for word in [CHUNK as u64, 1, n, n, self.sections] {
            header.extend(word.to_be_bytes());
        }
        header.push(-15i8 as u8);
        header.extend(b"zams");
        header.resize(HEADER - 9, 0); // version padding, empty date, Verilog, timezero
        self.out.rewind()?;
        block(&mut self.out, 0, &header)?; // FST_BL_HDR
        self.out.seek(SeekFrom::End(0))?;
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn equal_size_lz4_is_raw_and_long_offsets_stay_positive() {
        let mut out = Cursor::new(Vec::new());
        let mut w = Writer::new(
            &mut out,
            &[("a", Kind::Real), ("b", Kind::Real), ("c", Kind::Wire)],
        )
        .unwrap();
        let mut raw = vec![0];
        let mut dense = 0x8f20134578376912u64;
        // Exactly one four-byte match saves just the LZ4 framing overhead.
        for (i, bits) in [
            0x3ff123456789abcd,
            0x400987656789abcd,
            0x7ff8112233445566u64,
            0x7ff8112233445566,
        ]
        .into_iter()
        .enumerate()
        {
            let value = f64::from_bits(bits);
            assert!(w.row(i as u64, &[value, value, 4.]).is_err());
            dense = dense.wrapping_mul(2654435761);
            w.row(i as u64, &[f64::from_bits(dense), value, 0.])
                .unwrap();
            if i < 3 {
                // final row holds the same NaN payload
                raw.push(if i == 0 { 1 } else { 3 });
                raw.extend(bits.to_le_bytes());
            }
        }
        assert_eq!(lz4::compress(&raw[1..]).len(), raw.len() - 1);
        w.finish().unwrap();
        let b = out.into_inner();
        let index = b.len() - 24 - 4 - 8 - 4;
        // The first chain spans 37 bytes, requiring a sign extension byte.
        assert_eq!(&b[index..index + 4], &[3, 0xcb, 0, 57]);
        assert_eq!(&b[index - 2 - raw.len()..index - 2], &raw);
    }
}
