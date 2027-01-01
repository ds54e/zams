//! Each column block chooses the shortest representation. Integer scaling is
//! admitted only after verifying the inverse transform against every input bit.
use super::{invalid, lz4, Result};

const RAW: u8 = 0;
pub(super) const CONSTANT: u8 = 1;
const XOR: u8 = 2;
const DECIMAL: u8 = 3;
const SCALES: [f64; 10] = [1., 10., 100., 1000., 1e4, 1e5, 1e6, 1e7, 1e8, 1e9];

fn integer(bits: u64, scale: f64) -> Option<i64> {
    let q = (f64::from_bits(bits) * scale).round();
    if q.abs() > (1u64 << 53) as f64 {
        return None;
    }
    let i = q as i64;
    ((i as f64 / scale).to_bits() == bits).then_some(i)
}

#[derive(Default)]
pub(super) struct Scratch {
    planes: Vec<u8>,
    candidate: Vec<u8>,
    compressor: lz4::Scratch,
}

// Transpose little-endian deltas into byte planes. The backing slice is
// exactly the byte size of the input words, so every plane has rows bytes.
#[inline]
fn put_delta(bytes: &mut [u8], rows: usize, i: usize, delta: u64) {
    for (p, b) in delta.to_le_bytes().into_iter().enumerate() {
        bytes[p * rows + i] = b;
    }
}

pub(super) fn encode_into(words: &[u64], out: &mut Vec<u8>, scratch: &mut Scratch) {
    out.clear();
    if words.iter().all(|&w| w == words[0]) {
        out.push(CONSTANT);
        out.extend_from_slice(&words[0].to_le_bytes());
        return;
    }
    let Scratch {
        planes,
        candidate,
        compressor,
    } = scratch;
    let rows = words.len();
    planes.resize(std::mem::size_of_val(words), 0);
    let mut prev = 0;
    for (i, &word) in words.iter().enumerate() {
        put_delta(planes, rows, i, word ^ prev);
        prev = word;
    }
    out.push(XOR);
    compressor.compress_into(planes, out);

    if let Some((e, &scale)) = SCALES.iter().enumerate().find(|&(_, &s)| {
        words
            .iter()
            .step_by((rows / 32).max(1))
            .all(|&w| integer(w, s).is_some())
    }) {
        // Sampling only nominates a scale. Require an exact inverse for
        // every row before the candidate can compete with XOR.
        let mut prev = 0;
        let exact = words.iter().enumerate().all(|(i, &word)| {
            let Some(v) = integer(word, scale) else {
                return false;
            };
            put_delta(planes, rows, i, v.wrapping_sub(prev) as u64);
            prev = v;
            true
        });
        if exact {
            candidate.clear();
            candidate.extend([DECIMAL, u8::try_from(e).unwrap()]);
            compressor.compress_into(planes, candidate);
            if candidate.len() < out.len() {
                std::mem::swap(out, candidate);
            }
        }
    }
    if out.len() > 1 + planes.len() {
        out.clear();
        out.push(RAW);
        out.extend(words.iter().flat_map(|w| w.to_le_bytes()));
    }
}

/// Append the requested rows only. Validate the complete block, including
/// compressed bytes beyond the requested interval, before publishing samples.
pub(super) fn decode_range_into(
    block: &[u8],
    rows: usize,
    range: std::ops::Range<usize>,
    out: &mut Vec<f64>,
    planes: &mut Vec<u8>,
) -> Result<()> {
    if range.start > range.end || range.end > rows || rows > super::MAX_ROWS {
        return Err(invalid());
    }
    let size = rows.checked_mul(8).ok_or_else(invalid)?;
    let (&mode, mut src) = block.split_first().ok_or_else(invalid)?;
    match mode {
        CONSTANT if src.len() == 8 => {
            let v = f64::from_le_bytes(src.try_into().unwrap());
            out.extend(std::iter::repeat_n(v, range.len()));
        }
        RAW if src.len() == size => {
            out.extend(
                src.as_chunks::<8>().0[range]
                    .iter()
                    .copied()
                    .map(f64::from_le_bytes),
            );
        }
        XOR | DECIMAL => {
            let scale = if mode == DECIMAL {
                let (&e, tail) = src.split_first().ok_or_else(invalid)?;
                src = tail;
                Some(*SCALES.get(usize::from(e)).ok_or_else(invalid)?)
            } else {
                None
            };
            lz4::decompress_into(src, size, planes)?;
            // Both transforms depend on the prefix. Fold it without
            // materializing or converting any unrequested samples.
            let delta =
                |i: usize| u64::from_le_bytes(std::array::from_fn(|p| planes[p * rows + i]));
            let prefix = (0..range.start).map(delta);
            let requested = range.map(delta);
            if let Some(scale) = scale {
                let mut prev = prefix.fold(0, u64::wrapping_add);
                out.extend(requested.map(|w| {
                    prev = prev.wrapping_add(w);
                    prev as i64 as f64 / scale
                }));
            } else {
                let mut prev = prefix.fold(0, |v, w| v ^ w);
                out.extend(requested.map(|w| {
                    prev ^= w;
                    f64::from_bits(prev)
                }));
            }
        }
        _ => return Err(invalid()),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimal_sampling_never_overrides_unsampled_bits() {
        let mut scratch = Scratch::default();
        let mut block = Vec::new();
        let mut planes = Vec::new();
        let mut words: Vec<_> = (0..8192).map(|i| (f64::from(i) / 100.).to_bits()).collect();
        encode_into(&words, &mut block, &mut scratch);
        assert_eq!(block[0], DECIMAL);
        for bits in [
            (-0.0f64).to_bits(),
            0x7ff0000000001234,
            0xfff8000000005678,
            f64::INFINITY.to_bits(),
            f64::NEG_INFINITY.to_bits(),
            1,
        ] {
            words[8191] = bits;
            encode_into(&words, &mut block, &mut scratch);
            assert_ne!(block[0], DECIMAL);
            let mut out = vec![-0.0];
            decode_range_into(&block, words.len(), 8190..8192, &mut out, &mut planes).unwrap();
            assert_eq!(out.len(), 3);
            assert_eq!(out[0].to_bits(), (-0.0f64).to_bits());
            assert_eq!(out[1].to_bits(), words[8190]);
            assert_eq!(out[2].to_bits(), bits);
        }
    }

    #[test]
    fn partial_decode_rejects_invalid_suffix_and_preserves_output() {
        let mut planes = Vec::new();
        let mut out = vec![42.];
        let mut block = vec![XOR];
        block.extend(lz4::compress(&[0; 256]));
        // The first sample is fully represented before the truncated tail.
        block.pop();
        for bad in [
            block.as_slice(),
            &[CONSTANT; 8],
            &[RAW; 9],
            &[DECIMAL, 10],
            &[XOR, 0x10, 0, 2, 0],
            &[XOR, 0x1f, 0, 1, 0, 255],
            &[XOR, 0x1f, 0, 1, 0, 254, 0],
            &[4],
            &[],
        ] {
            for range in [0..1, 1..1] {
                assert!(decode_range_into(bad, 32, range, &mut out, &mut planes).is_err());
            }
        }
        let constant = [CONSTANT; 9];
        for (rows, range) in [(32, 0..33), (usize::MAX, 0..1)] {
            assert!(decode_range_into(&constant, rows, range, &mut out, &mut planes).is_err());
        }
        assert_eq!(out, [42.]);
        decode_range_into(&constant, 32, 31..32, &mut out, &mut planes).unwrap();
        assert_eq!(out[1].to_bits(), u64::from_le_bytes([1; 8]));
    }
}
