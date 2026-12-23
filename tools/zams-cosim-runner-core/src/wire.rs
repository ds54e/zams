#[cfg(test)]
use crate::Sample;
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

    #[cfg(test)]
    pub(crate) fn unpack_sense(
        &self,
        ids: &[usize],
        bits: &str,
        values: &mut [u64],
        tick: u64,
    ) -> Result<()> {
        let Err(error) = self.unpack(ids, bits, values) else {
            return Ok(());
        };
        // Only an exact-width frame can be mapped to individual ports.
        if bits.len() == self.width(ids) {
            let mut end = bits.len();
            for &id in ids {
                let port = &self.ports[id];
                let start = end - port.width as usize;
                for (bit, byte) in bits.as_bytes()[start..end].iter().rev().enumerate() {
                    let value = match byte {
                        b'x' | b'X' => "X",
                        b'z' | b'Z' => "Z",
                        b'?' => "unknown",
                        _ => continue,
                    };
                    return Err(port.unknown_logic(Sample::Sense { tick, bit }, value));
                }
                end = start;
            }
        }
        Err(format!("{error} at tick {tick}").into())
    }
}

impl<B: DigitalBackend> Machine<B> {
    pub(crate) fn drives(&self, ids: &[usize], frame: &mut String) -> Result<()> {
        self.layout.pack(ids, frame, |id| self.output(id))
    }
}

// V3 carries binary frames over the same printable, LF-terminated transport.
// Require one canonical spelling for each byte, including leading zeroes.
pub(crate) fn decode_hex(hex: &str) -> Result<Vec<u8>> {
    fn nibble(byte: u8) -> Result<u8> {
        match byte {
            b'0'..=b'9' => Ok(byte - b'0'),
            b'a'..=b'f' => Ok(byte - b'a' + 10),
            _ => Err("invalid lowercase hex digit".into()),
        }
    }

    let (pairs, tail) = hex.as_bytes().as_chunks::<2>();
    if !tail.is_empty() {
        return Err("incomplete hex byte".into());
    }
    pairs
        .iter()
        .map(|&[hi, lo]| Ok(nibble(hi)? << 4 | nibble(lo)?))
        .collect()
}
