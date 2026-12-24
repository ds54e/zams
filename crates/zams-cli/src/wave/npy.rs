//! NumPy v1 structured arrays. All fields after the real prefix are complex.
use crate::Result;
use std::{collections::BTreeSet, fmt::Write as _, io::Write};

pub fn header(out: &mut impl Write, names: &[String], real: usize, rows: u64) -> Result<()> {
    let mut seen = BTreeSet::new();
    let mut dict = String::from("{'descr': [");
    for (i, name) in names.iter().enumerate() {
        if name.is_empty() || !seen.insert(name) {
            return Err(format!("empty or duplicate NPY field {name:?}").into());
        }
        if i != 0 {
            dict.push_str(", ");
        }
        dict.push_str("('");
        for c in name.chars() {
            match c {
                '\'' | '\\' => {
                    dict.push('\\');
                    dict.push(c);
                }
                ' '..='~' => dict.push(c),
                _ if c as u32 <= 0xffff => write!(dict, "\\u{:04x}", c as u32)?,
                _ => write!(dict, "\\U{:08x}", c as u32)?,
            }
        }
        dict.push_str(if i < real { "', '<f8')" } else { "', '<c16')" });
    }
    write!(dict, "], 'fortran_order': False, 'shape': ({rows},), }}")?;
    let len = (dict.len() + 11).next_multiple_of(64) - 10;
    if len > 10_000 {
        return Err("NPY header exceeds 10000 bytes, select fewer probes".into());
    }
    let width = names.len() as u64 + names.len().saturating_sub(real) as u64;
    rows.checked_mul(width)
        .and_then(|n| n.checked_mul(8))
        .ok_or("NPY payload too large")?;
    out.write_all(b"\x93NUMPY\x01\x00")?;
    out.write_all(&(len as u16).to_le_bytes())?;
    writeln!(out, "{dict:<width$}", width = len - 1)?;
    Ok(())
}

pub fn row(out: &mut impl Write, values: impl IntoIterator<Item = f64>) -> Result<()> {
    for value in values {
        out.write_all(&value.to_le_bytes())?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fields_and_boundaries() {
        let mut bytes = vec![];
        header(&mut bytes, &["A".into(), "a".into(), "µ'\\\n".into()], 3, 0).unwrap();
        let dict = std::str::from_utf8(&bytes[10..]).unwrap();
        assert!(dict.contains(r"\u00b5\'\\\u000a"));
        assert!(dict.contains("'shape': (0,)"));
        for names in [vec![String::new()], vec!["x".into(), "x".into()]] {
            assert!(header(&mut vec![], &names, 1, 0).is_err());
        }
        for n in [1, 49, 50, 51, 52, 53, 54, 55, 56, 57, 9800, 10000] {
            bytes.clear();
            let result = header(&mut bytes, &["x".repeat(n)], 1, 1);
            if n == 10000 {
                assert!(result.is_err() && bytes.is_empty());
            } else {
                result.unwrap();
                assert_eq!(bytes.len() % 64, 0);
                assert_eq!(
                    bytes.len(),
                    10 + u16::from_le_bytes([bytes[8], bytes[9]]) as usize
                );
            }
        }
        assert!(header(&mut vec![], &["x".into()], 0, u64::MAX).is_err());
    }

    #[test]
    fn golden() {
        for (real, dtype) in [(1, "f8"), (0, "c16")] {
            let mut out = vec![];
            header(&mut out, &["x".into()], real, 1).unwrap();
            let mut expected = b"\x93NUMPY\x01\x00\x76\x00".to_vec();
            expected.extend(
                format!(
                    "{{'descr': [('x', '<{dtype}')], 'fortran_order': False, 'shape': (1,), }}"
                )
                .bytes(),
            );
            expected.resize(127, b' ');
            expected.push(10);
            let values = [-0., f64::from_bits(0x7ff8000000000032)];
            row(&mut out, values[..2 - real].iter().copied()).unwrap();
            expected.extend([0, 0, 0, 0, 0, 0, 0, 128]);
            if real == 0 {
                expected.extend([50, 0, 0, 0, 0, 0, 248, 127]);
            }
            assert_eq!(out, expected);
        }
    }
}
