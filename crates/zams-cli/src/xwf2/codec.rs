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

// Transpose little-endian delta words into byte planes before LZ4. Runs
// of zero high bytes then compress even when adjacent low bytes vary.
fn planes(words: impl Iterator<Item = u64>, rows: usize) -> Vec<u8> {
    let mut bytes = vec![0; rows * 8];
    for (i, w) in words.enumerate() {
        for (plane, b) in w.to_le_bytes().into_iter().enumerate() {
            bytes[plane * rows + i] = b;
        }
    }
    bytes
}

pub(super) fn encode(words: &[u64]) -> Vec<u8> {
    if words.iter().all(|&w| w == words[0]) {
        let mut out = vec![CONSTANT];
        out.extend(words[0].to_le_bytes());
        return out;
    }
    let mut prev = 0;
    let deltas = words.iter().map(|&w| w ^ std::mem::replace(&mut prev, w));
    let mut best = vec![XOR];
    best.extend(lz4::compress(&planes(deltas, words.len())));
    if let Some((e, &scale)) = SCALES.iter().enumerate().find(|&(_, &s)| {
        words
            .iter()
            .step_by((words.len() / 32).max(1))
            .all(|&w| integer(w, s).is_some())
    }) {
        if let Some(ints) = words
            .iter()
            .map(|&w| integer(w, scale))
            .collect::<Option<Vec<_>>>()
        {
            let mut prev = 0;
            let deltas = ints
                .into_iter()
                .map(|v| v.wrapping_sub(std::mem::replace(&mut prev, v)) as u64);
            let packed = lz4::compress(&planes(deltas, words.len()));
            if packed.len() + 2 < best.len() {
                best.clear();
                best.extend([DECIMAL, e as u8]);
                best.extend(packed);
            }
        }
    }
    if best.len() > 1 + words.len() * 8 {
        best.clear();
        best.push(RAW);
        best.extend(words.iter().flat_map(|w| w.to_le_bytes()));
    }
    best
}

pub(super) fn decode(block: &[u8], rows: usize) -> Result<Vec<f64>> {
    let (&mode, mut src) = block.split_first().ok_or_else(invalid)?;
    match mode {
        CONSTANT if src.len() == 8 => Ok(vec![f64::from_le_bytes(src.try_into().unwrap()); rows]),
        RAW if src.len() == rows * 8 => Ok(src
            .as_chunks::<8>()
            .0
            .iter()
            .copied()
            .map(f64::from_le_bytes)
            .collect()),
        XOR | DECIMAL => {
            let scale = if mode == DECIMAL {
                let (&e, tail) = src.split_first().ok_or_else(invalid)?;
                src = tail;
                Some(*SCALES.get(e as usize).ok_or_else(invalid)?)
            } else {
                None
            };
            let bytes = lz4::decompress(src, rows * 8)?;
            let mut prev = 0u64;
            Ok((0..rows)
                .map(|i| {
                    let w = u64::from_le_bytes(std::array::from_fn(|p| bytes[p * rows + i]));
                    if let Some(scale) = scale {
                        prev = prev.wrapping_add(w);
                        prev as i64 as f64 / scale
                    } else {
                        prev ^= w;
                        f64::from_bits(prev)
                    }
                })
                .collect())
        }
        _ => Err(invalid()),
    }
}
