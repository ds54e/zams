//! Independent raw LZ4 blocks. Leave five final literals and start the last
//! match at least twelve bytes before the end, as required by the block format.
use super::{invalid, Result};

fn length(out: &mut Vec<u8>, n: usize) {
    if n >= 15 {
        let mut extra = n - 15;
        while extra >= 255 {
            out.push(255);
            extra -= 255;
        }
        out.push(extra as u8);
    }
}

pub(crate) fn compress(src: &[u8]) -> Vec<u8> {
    let mut table = [usize::MAX; 4096];
    let mut out = Vec::new();
    let (mut start, mut i) = (0, 0);
    while i + 12 <= src.len() {
        let word = u32::from_le_bytes(src[i..i + 4].try_into().unwrap());
        let hash = (word.wrapping_mul(2654435761) >> 20) as usize;
        let prior = std::mem::replace(&mut table[hash], i);
        if prior == usize::MAX || i - prior > 65535 || src[prior..prior + 4] != src[i..i + 4] {
            i += 1;
            continue;
        }
        let mut matched = 4;
        while i + matched < src.len() - 5 && src[prior + matched] == src[i + matched] {
            matched += 1;
        }
        let literals = i - start;
        out.push(((literals.min(15) << 4) | (matched - 4).min(15)) as u8);
        length(&mut out, literals);
        out.extend_from_slice(&src[start..i]);
        out.extend_from_slice(&((i - prior) as u16).to_le_bytes());
        length(&mut out, matched - 4);
        i += matched;
        start = i;
    }
    let literals = src.len() - start;
    out.push((literals.min(15) << 4) as u8);
    length(&mut out, literals);
    out.extend_from_slice(&src[start..]);
    out
}

fn read_length(src: &mut &[u8], nibble: u8) -> Result<usize> {
    let mut n = nibble as usize;
    if n == 15 {
        loop {
            let (&v, tail) = src.split_first().ok_or_else(invalid)?;
            *src = tail;
            n += v as usize;
            if v != 255 {
                break;
            }
        }
    }
    Ok(n)
}

pub(super) fn decompress(mut src: &[u8], size: usize) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(size);
    loop {
        let (&token, tail) = src.split_first().ok_or_else(invalid)?;
        src = tail;
        let literals = read_length(&mut src, token >> 4)?;
        if literals > src.len() || literals > size - out.len() {
            return Err(invalid());
        }
        out.extend_from_slice(&src[..literals]);
        src = &src[literals..];
        if src.is_empty() {
            return (out.len() == size).then_some(out).ok_or_else(invalid);
        }
        let offset =
            u16::from_le_bytes(src.get(..2).ok_or_else(invalid)?.try_into().unwrap()) as usize;
        src = &src[2..];
        let count = 4 + read_length(&mut src, token & 15)?;
        if offset == 0 || offset > out.len() || count > size - out.len() {
            return Err(invalid());
        }
        for _ in 0..count {
            out.push(out[out.len() - offset]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn overlapping_match_and_literal_tail() {
        // Two literals, a ten-byte overlapping match at distance two, five final literals.
        let block = b"\x26ab\x02\x00\x5012345";
        assert_eq!(decompress(block, 17).unwrap(), b"abababababab12345");
        for bad in [&block[..4], &b"\x00\x00\x00"[..], &b"\xf0\xff"[..]] {
            assert!(decompress(bad, 17).is_err());
        }
        assert!(decompress(block, 16).is_err());
        for n in [0, 4, 5, 12, 14, 15, 16, 255, 270, 8200] {
            let input: Vec<_> = (0..n).map(|i| (i % 3) as u8).collect();
            assert_eq!(decompress(&compress(&input), n).unwrap(), input);
        }
    }
}
