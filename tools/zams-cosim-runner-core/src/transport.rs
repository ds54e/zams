use crate::Result;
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

// V4 carries binary frames over the same printable, LF-terminated transport.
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
