//! Streaming GTKWave FST with nested modules and a 1 fs time base.
//! Fixed-width integers are big endian. Doubles use the header probe's endian.
use crate::xwf2::lz4;
use std::io::{Error, Result, Seek, SeekFrom, Write};

const CHUNK: usize = 8 << 20;
const HEADER: usize = 330;

#[derive(Clone, Copy, PartialEq)]
pub enum Kind {
    Real,
    Wire,
    /// Fixed-width four-state wire. Width one uses FST scalar encoding.
    /// For wider buses, supply MSB-first bits with [`Writer::change_vector_at`].
    Vector(u32),
}

/// Hierarchy entries in declaration order. Each scope is a VCD module.
#[derive(Clone, Copy)]
pub enum Decl<'a> {
    Scope(&'a str),
    Upscope,
    Var(&'a str, Kind),
}

fn write_name(hierarchy: &mut Vec<u8>, name: &str) -> Result<()> {
    if name.is_empty() || name.contains('\0') || name.len() > 512 {
        return Err(Error::other("invalid FST name"));
    }
    hierarchy.extend_from_slice(name.as_bytes());
    hierarchy.push(0);
    Ok(())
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
    offset: usize,
    index: u64,
    chain: Vec<u8>,
}

impl Signal {
    fn validate_scalar(&self, value: f64) -> Result<()> {
        match self.kind {
            Kind::Wire if !matches!(value, 0. | 1. | 2. | 3.) => {
                Err(Error::other("invalid FST wire value"))
            }
            Kind::Vector(_) => Err(Error::other("use change_vector_at for FST buses")),
            _ => Ok(()),
        }
    }
}

pub struct Writer<W> {
    out: W,
    write_failed: bool,
    scopes: u64,
    signals: Vec<Signal>,
    // Both buffers use the on-disk frame layout, indexed by Signal::offset.
    frame: Vec<u8>,
    held: Vec<u8>,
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
    /// Start a flat trace on an empty stream under the default `zams` module.
    /// Handles follow declaration order.
    pub fn new(out: W, vars: &[(&str, Kind)]) -> Result<Self> {
        Self::new_scoped(
            out,
            std::iter::once(Decl::Scope("zams"))
                .chain(vars.iter().map(|&(name, kind)| Decl::Var(name, kind)))
                .chain([Decl::Upscope]),
        )
    }

    /// Start a trace on an empty stream. Scopes must balance. Only variables
    /// consume handles, starting at zero in declaration order.
    pub fn new_scoped<'a>(
        mut out: W,
        declarations: impl IntoIterator<Item = Decl<'a>>,
    ) -> Result<Self> {
        // finish rewrites byte zero. A prefix or stale trailing blocks would
        // make the directory and the actual value sections disagree.
        let position = out.stream_position()?;
        if position != 0 || out.seek(SeekFrom::End(0))? != 0 {
            out.seek(SeekFrom::Start(position))?;
            return Err(Error::other(
                "FST requires an empty output stream at offset zero",
            ));
        }
        let mut hierarchy = Vec::new();
        let mut geometry = vec![0; 16]; // raw byte length and max handle
        let mut signals = Vec::new();
        let mut frame = Vec::new();
        let mut scopes = 0;
        let mut depth = 0usize;
        for decl in declarations {
            let (name, kind) = match decl {
                Decl::Scope(name) => {
                    hierarchy.extend([254, 0]); // FST_ST_VCD_SCOPE, FST_ST_VCD_MODULE
                    write_name(&mut hierarchy, name)?;
                    hierarchy.push(0); // empty component
                    scopes += 1;
                    depth += 1;
                    continue;
                }
                Decl::Upscope => {
                    depth = depth
                        .checked_sub(1)
                        .ok_or_else(|| Error::other("unmatched FST upscope"))?;
                    hierarchy.push(255);
                    continue;
                }
                Decl::Var(_, _) if depth == 0 => {
                    return Err(Error::other("FST variable outside scope"))
                }
                Decl::Var(name, kind) => (name, kind),
            };
            // Geometry reserves zero for real and u32::MAX for variable length.
            let (kind, width, fill) = match kind {
                Kind::Real => (Kind::Real, 8, 0),
                Kind::Wire | Kind::Vector(1) => (Kind::Wire, 1, b'0'),
                // Even a single literal needs a prefix byte. The GTKWave
                // reader uses signed 32-bit lengths for raw and LZ4 chains.
                Kind::Vector(width) if width == 0 || width >= i32::MAX as u32 => {
                    return Err(Error::other("invalid FST vector width"))
                }
                Kind::Vector(width) => (kind, width, b'x'),
            };
            let real = kind == Kind::Real;
            varint(&mut geometry, if real { 0 } else { u64::from(width) });
            hierarchy.extend([if real { 3 } else { 16 }, 0]); // VCD type, implicit direction
            write_name(&mut hierarchy, name)?;
            varint(&mut hierarchy, u64::from(width));
            hierarchy.push(0); // no alias
            signals.push(Signal {
                kind,
                offset: frame.len(),
                index: 0,
                chain: Vec::new(),
            });
            frame.try_reserve(width as usize).map_err(Error::other)?;
            frame.resize(frame.len() + width as usize, fill);
        }
        if depth != 0 {
            return Err(Error::other("unclosed FST scope"));
        }
        if signals.is_empty() {
            return Err(Error::other("FST requires at least one signal"));
        }
        let raw_len = (geometry.len() - 16) as u64;
        geometry[..8].copy_from_slice(&raw_len.to_be_bytes());
        geometry[8..16].copy_from_slice(&(signals.len() as u64).to_be_bytes());
        let mut packed = (hierarchy.len() as u64).to_be_bytes().to_vec();
        let mut compressor = lz4::Scratch::default();
        compressor.compress_into(&hierarchy, &mut packed);
        out.write_all(&[0; HEADER])?;
        block(&mut out, 6, &packed)?; // FST_BL_HIER_LZ4
        block(&mut out, 3, &geometry)?; // FST_BL_GEOM
        Ok(Self {
            out,
            write_failed: false,
            scopes,
            signals,
            held: frame.clone(),
            frame,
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

    fn check_write(&self) -> Result<()> {
        if self.write_failed {
            return Err(Error::other("previous FST block write failed"));
        }
        Ok(())
    }

    /// Append a scalar-only sample in femtoseconds. Wire values 0, 1, 2, 3
    /// denote 0, 1, x, z. Use sparse changes for traces containing buses.
    pub fn row(&mut self, tick: u64, values: &[f64]) -> Result<()> {
        self.check_write()?;
        if values.len() != self.signals.len() || tick < self.tick {
            return Err(Error::other("invalid FST row width or decreasing time"));
        }
        for (signal, &value) in self.signals.iter().zip(values) {
            signal.validate_scalar(value)?;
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
        self.check_write()?;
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
        self.signal(handle)?.validate_scalar(value)?;
        self.time(tick)?;
        self.scalar(handle, value, true);
        Ok(())
    }

    /// Emit exactly one ASCII byte per bit, MSB first, including leading zeros.
    /// Accepts 0, 1, x and z on any wire, including one-bit wires.
    pub fn change_vector_at(&mut self, tick: u64, handle: usize, bits: &[u8]) -> Result<()> {
        let width = match self.signal(handle)?.kind {
            Kind::Wire => 1,
            Kind::Vector(width) => width as usize,
            Kind::Real => return Err(Error::other("FST real cannot carry bits")),
        };
        if bits.len() != width || !bits.iter().all(|b| matches!(b, b'0' | b'1' | b'x' | b'z')) {
            return Err(Error::other("invalid FST vector width or value"));
        }
        self.time(tick)?;
        self.record(handle, bits, true);
        Ok(())
    }

    fn signal(&self, handle: usize) -> Result<&Signal> {
        self.signals
            .get(handle)
            .ok_or_else(|| Error::other("invalid FST handle"))
    }

    fn scalar(&mut self, handle: usize, value: f64, force: bool) {
        match self.signals[handle].kind {
            Kind::Real => self.record(handle, &value.to_le_bytes(), force),
            Kind::Wire => self.record(handle, &[b"01xz"[value as usize]], force),
            Kind::Vector(_) => unreachable!("validated scalar"),
        }
    }

    fn record(&mut self, handle: usize, value: &[u8], force: bool) {
        let s = &mut self.signals[handle];
        let range = s.offset..s.offset + value.len();
        if !force && &self.held[range.clone()] == value {
            return;
        }
        // The first change seeds the initial frame. Later sections always
        // start with the previous section's held values, even at equal ticks.
        if self.sections == 0 && s.chain.is_empty() {
            self.frame[range.clone()].copy_from_slice(value);
        }
        self.held[range].copy_from_slice(value);
        let before = s.chain.len();
        let index = self.count - 1;
        let delta = index - s.index;
        s.index = index;
        if s.kind == Kind::Wire {
            let code = match value[0] {
                b'0' => delta << 2,
                b'1' => delta << 2 | 2,
                b'x' => delta << 4 | 1,
                b'z' => delta << 4 | 3,
                _ => unreachable!("validated wire"),
            };
            varint(&mut s.chain, code);
        } else {
            // Low bit one selects literal bytes for both reals and vectors.
            varint(&mut s.chain, delta << 1 | 1);
            s.chain.extend_from_slice(value);
        }
        self.chain_bytes += s.chain.len() - before;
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
        for i in 0..self.pending.len() {
            let sample = self.pending[i];
            let anchor = self.signals[i].kind == Kind::Real
                && next.is_some_and(|row| row[i].to_bits() != sample.to_bits());
            self.scalar(i, sample, initial || anchor);
        }
        Ok(())
    }

    fn flush_section(&mut self) -> Result<()> {
        let n = self.signals.len() as u64;
        let mut body = Vec::new();
        for word in [self.start, self.end, self.chain_bytes as u64] {
            body.extend(word.to_be_bytes());
        }
        let len = self.frame.len() as u64;
        for word in [len, len, n] {
            varint(&mut body, word);
        }
        body.extend_from_slice(&self.frame);
        self.frame.copy_from_slice(&self.held);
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
        // Chains and times have been drained. Retrying after a short write
        // would put a valid-looking header on an incomplete section.
        self.write_failed = true;
        block(&mut self.out, 8, &body)?; // FST_BL_VCDATA_DYN_ALIAS2
        self.write_failed = false;
        self.sections += 1;
        self.start = self.end;
        self.chain_bytes = 0;
        self.count = 0;
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        self.check_write()?;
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
        for word in [CHUNK as u64, self.scopes, n, n, self.sections] {
            header.extend(word.to_be_bytes());
        }
        header.push(-15i8 as u8);
        header.extend(b"zams");
        header.resize(HEADER - 9, 0); // version padding, empty date, Verilog, timezero
        self.out.rewind()?;
        block(&mut self.out, 0, &header)?; // FST_BL_HDR

        // Append-only files can accept the seek yet append the header at EOF.
        if self.out.stream_position()? != HEADER as u64 {
            return Err(Error::other("FST header rewrite failed"));
        }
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
