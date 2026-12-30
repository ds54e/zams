use super::Result;
use super::{HEADER, MAX_BINARY};
use crate::{LogicVector, NortonNet, PortValue};
use std::ops::Range;

pub(super) fn put_values(out: &mut Vec<u8>, values: &[PortValue]) -> Result<usize> {
    // At least nine bytes per value, so every legal count fits in 24 bits.
    if out.len() >= HEADER + MAX_BINARY || values.len() > MAX_BINARY / 9 {
        return Err("oversize binary payload".into());
    }
    out.push(values.len().min(255) as u8);
    if values.len() >= 255 {
        out.extend(&(values.len() as u32).to_be_bytes()[1..]);
    }
    let start = out.len();
    for value in values {
        match value {
            PortValue::Logic(bits) => {
                let (a, b) = bits.planes();
                if out.len() + 5 + 16 * a.len() > HEADER + MAX_BINARY {
                    return Err("oversize logic planes".into());
                }
                out.push(b'L');
                out.extend(bits.width().to_be_bytes());
                for word in a.iter().chain(b) {
                    out.extend(word.to_be_bytes());
                }
            }
            PortValue::Real(x) => {
                out.push(b'R');
                out.extend(x.to_be_bytes());
            }
            PortValue::Norton(n) => {
                out.push(b'N');
                for x in [n.up, n.down, n.g_eq, n.i_eq, n.cap] {
                    out.extend(x.to_be_bytes());
                }
            }
        }
        if out.len() > HEADER + MAX_BINARY {
            return Err("oversize binary payload".into());
        }
    }
    Ok(out.len() - start)
}

/// Logic words are big-endian and ordered least significant word first.
#[derive(Clone, Copy, Debug)]
pub enum ValueRef<'a> {
    Logic {
        width: u32,
        aval: &'a [[u8; 8]],
        bval: &'a [[u8; 8]],
    },
    Real(f64),
    Norton(NortonNet),
}

#[derive(Clone)]
pub struct Values<'a>(pub(super) &'a [u8]);

impl<'a> Iterator for Values<'a> {
    type Item = ValueRef<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        (!self.0.is_empty()).then(|| value(&mut self.0).expect("validated value"))
    }
}

impl Values<'_> {
    pub(super) fn owned(self) -> Vec<PortValue> {
        let words = |plane: &[[u8; 8]]| plane.iter().copied().map(u64::from_be_bytes).collect();
        self.map(|v| match v {
            ValueRef::Logic { width, aval, bval } => PortValue::Logic(
                LogicVector::new(width, words(aval), words(bval)).expect("validated logic"),
            ),
            ValueRef::Real(x) => PortValue::Real(x),
            ValueRef::Norton(n) => PortValue::Norton(n),
        })
        .collect()
    }
}

pub(super) fn take<const N: usize>(src: &mut &[u8]) -> Result<[u8; N]> {
    let (field, rest) = src.split_first_chunk().ok_or("short binary field")?;
    *src = rest;
    Ok(*field)
}

pub(super) fn list(src: &mut &[u8], len: usize) -> Result<Range<usize>> {
    let mut count = take::<1>(src)?[0] as u32;
    if count == 255 {
        let [a, b, c] = take(src)?;
        count = u32::from_be_bytes([0, a, b, c]);
        if count < 255 {
            return Err("noncanonical list length".into());
        }
    }
    let start = len - src.len();
    for _ in 0..count {
        value(src)?;
    }
    Ok(start..len - src.len())
}

fn value<'a>(src: &mut &'a [u8]) -> Result<ValueRef<'a>> {
    match take::<1>(src)?[0] {
        b'L' => {
            let width = u32::from_be_bytes(take(src)?);
            let words = width.div_ceil(64) as usize;
            if words == 0 {
                return Err("invalid logic width".into());
            }
            let planes = src.split_off(..16 * words).ok_or("short planes")?;
            let (aval, bval) = planes.as_chunks::<8>().0.split_at(words);
            let high = |p: &[[u8; 8]]| u64::from_be_bytes(p[words - 1]);
            let used = width % 64;
            if used != 0 && (high(aval) | high(bval)) >> used != 0 {
                return Err("nonzero logic padding".into());
            }
            Ok(ValueRef::Logic { width, aval, bval })
        }
        b'R' => {
            let x = f64::from_be_bytes(take(src)?);
            if !x.is_finite() {
                return Err("nonfinite real".into());
            }
            Ok(ValueRef::Real(x))
        }
        b'N' => {
            let mut read = || -> Result<f64> { Ok(f64::from_be_bytes(take(src)?)) };
            let n = NortonNet {
                up: read()?,
                down: read()?,
                g_eq: read()?,
                i_eq: read()?,
                cap: read()?,
            };
            if [n.up, n.down, n.g_eq, n.cap]
                .iter()
                .any(|&x| !x.is_finite() || x < 0.)
                || !n.i_eq.is_finite()
            {
                return Err("invalid Norton net".into());
            }
            Ok(ValueRef::Norton(n))
        }
        _ => Err("unknown binary value tag".into()),
    }
}
