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
        out.push(u8::try_from(extra).unwrap());
    }
}

// The first four bytes already match. Compare only up to the start of the
// required literal tail, including when the two input windows overlap.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    let (words, tail) = b.as_chunks::<8>();
    let mut matched = 0;
    for (&x, &y) in a.as_chunks::<8>().0.iter().zip(words) {
        let diff = u64::from_le_bytes(x) ^ u64::from_le_bytes(y);
        if diff != 0 {
            return matched + usize::try_from(diff.trailing_zeros() / 8).unwrap();
        }
        matched += 8;
    }
    matched
        + a[matched..]
            .iter()
            .zip(tail)
            .take_while(|(x, y)| x == y)
            .count()
}

#[derive(Default)]
pub(crate) struct Scratch {
    table: Vec<u32>,
}

impl Scratch {
    /// Append one independent block after any existing framing bytes.
    pub(crate) fn compress_into(&mut self, src: &[u8], out: &mut Vec<u8>) {
        if u32::try_from(src.len()).is_ok() {
            self.table.clear();
            self.table.resize(4096, u32::MAX);
            compress_with(src, out, |hash, i| {
                let prior = std::mem::replace(&mut self.table[hash], u32::try_from(i).unwrap());
                usize::try_from(prior).unwrap_or(usize::MAX)
            });
        } else {
            // FST hierarchies have no 32-bit size limit. Preserve positions
            // and hash replacement order even for an exceptionally large one.
            let mut wide = vec![usize::MAX; 4096];
            compress_with(src, out, |hash, i| std::mem::replace(&mut wide[hash], i));
        }
    }
}

fn compress_with(src: &[u8], out: &mut Vec<u8>, mut replace: impl FnMut(usize, usize) -> usize) {
    let (mut start, mut i) = (0, 0);
    while src.len() - i >= 12 {
        let word = u32::from_le_bytes(src[i..i + 4].try_into().unwrap());
        let hash = usize::try_from(word.wrapping_mul(2654435761) >> 20).unwrap();
        let prior = replace(hash, i);
        // Empty slots are larger than every valid position.
        let Some(offset) = i.checked_sub(prior).and_then(|d| u16::try_from(d).ok()) else {
            i += 1;
            continue;
        };
        if src[prior..prior + 4] != src[i..i + 4] {
            i += 1;
            continue;
        }
        let extra = common_prefix(&src[prior + 4..], &src[i + 4..src.len() - 5]);
        let literals = i - start;
        out.push(u8::try_from((literals.min(15) << 4) | extra.min(15)).unwrap());
        length(out, literals);
        out.extend_from_slice(&src[start..i]);
        out.extend_from_slice(&offset.to_le_bytes());
        length(out, extra);
        i += 4 + extra;
        start = i;
    }
    let literals = src.len() - start;
    out.push(u8::try_from(literals.min(15) << 4).unwrap());
    length(out, literals);
    out.extend_from_slice(&src[start..]);
}

#[cfg(test)]
pub(crate) fn compress(src: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    Scratch::default().compress_into(src, &mut out);
    out
}

fn read_length(src: &mut &[u8], nibble: u8) -> Result<usize> {
    let mut n = usize::from(nibble);
    if n == 15 {
        loop {
            let (&v, tail) = src.split_first().ok_or_else(invalid)?;
            *src = tail;
            n = n.checked_add(usize::from(v)).ok_or_else(invalid)?;
            if v != 255 {
                break;
            }
        }
    }
    Ok(n)
}

pub(super) fn decompress_into(mut src: &[u8], size: usize, out: &mut Vec<u8>) -> Result<()> {
    out.clear();
    out.try_reserve(size).map_err(|_| invalid())?;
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
            return (out.len() == size).then_some(()).ok_or_else(invalid);
        }
        let offset = usize::from(u16::from_le_bytes(
            src.get(..2).ok_or_else(invalid)?.try_into().unwrap(),
        ));
        src = &src[2..];
        let count = read_length(&mut src, token & 15)?
            .checked_add(4)
            .ok_or_else(invalid)?;
        if offset == 0 || offset > out.len() || count > size - out.len() {
            return Err(invalid());
        }
        // The checks above bound the entire copy, including all repeats.
        let start = out.len() - offset;
        if offset == 1 {
            out.resize(out.len() + count, out[start]);
        } else {
            // Each copy doubles the available periodic prefix until the
            // last (possibly partial) repeat. Non-overlap takes one copy.
            let mut remaining = count;
            while remaining != 0 {
                let n = remaining.min(out.len() - start);
                out.extend_from_within(start..start + n);
                remaining -= n;
            }
        }
    }
}

#[cfg(test)]
pub(super) fn decompress(src: &[u8], size: usize) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    decompress_into(src, size, &mut out)?;
    Ok(out)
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
