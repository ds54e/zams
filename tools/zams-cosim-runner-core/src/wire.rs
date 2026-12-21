use crate::{DigitalBackend, Layout, Machine, Result};
use std::fmt::Write;
use std::io::{BufRead, Read};

// Bound each read before buffering. EOF is clean only between standalone
// commands. In particular an unterminated final ACK is not a complete frame.
pub(crate) fn line<'a>(
    input: &mut impl BufRead,
    limit: usize,
    bytes: &'a mut Vec<u8>,
) -> Result<Option<&'a str>> {
    bytes.clear();
    if input.take(limit as u64 + 1).read_until(b'\n', bytes)? == 0 {
        return Ok(None);
    }
    if bytes.pop() != Some(b'\n') || !bytes.iter().all(|b| matches!(b, b' '..=b'~')) {
        return Err("expected a bounded printable ASCII frame ending in LF".into());
    }
    Ok(Some(std::str::from_utf8(bytes)?))
}

pub(crate) fn decimal(value: &str) -> Result<u64> {
    if !value.bytes().all(|b| b.is_ascii_digit()) {
        return Err("expected unsigned decimal integer".into());
    }
    Ok(value.parse()?)
}

impl Layout {
    pub(crate) fn width(&self, ids: &[usize]) -> usize {
        ids.iter().map(|&id| self.ports[id].width as usize).sum()
    }

    // The first binding occupies the least significant bits. Each word
    // is MSB first, and the only valid empty bus representation is "0".
    // Append a bus to an existing frame or checkpoint record.
    pub(crate) fn pack(
        &self,
        ids: &[usize],
        bits: &mut String,
        value: impl Fn(usize) -> Result<u64>,
    ) -> Result<()> {
        if ids.is_empty() {
            bits.push('0');
        }
        for &id in ids.iter().rev() {
            let width = self.ports[id].width as usize;
            write!(bits, "{:0width$b}", value(id)?)?;
        }
        Ok(())
    }

    pub(crate) fn unpack(&self, ids: &[usize], bits: &str, values: &mut [u64]) -> Result<()> {
        let mut end = self.width(ids);
        if bits.len() != end.max(1)
            || !bits.bytes().all(|b| matches!(b, b'0' | b'1'))
            || (end == 0 && bits != "0")
        {
            return Err("invalid two-state sense frame".into());
        }
        for &id in ids {
            let start = end - self.ports[id].width as usize;
            values[id] = u64::from_str_radix(&bits[start..end], 2)?;
            end = start;
        }
        Ok(())
    }
}

impl<B: DigitalBackend> Machine<B> {
    pub(crate) fn drives(&self, ids: &[usize], frame: &mut String) -> Result<()> {
        self.layout.pack(ids, frame, |id| self.output(id))
    }
}
