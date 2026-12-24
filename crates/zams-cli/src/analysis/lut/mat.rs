//! Little-endian, uncompressed Level 5 matrices. Every regular element
//! includes its unpadded byte count and ends on an eight-byte boundary.
use super::*;

fn word(out: &mut Vec<u8>, n: usize) {
    out.extend((n as u32).to_le_bytes())
}
fn element(out: &mut Vec<u8>, kind: usize, write: impl FnOnce(&mut Vec<u8>)) {
    word(out, kind);
    let at = out.len();
    word(out, 0);
    write(out);
    let bytes = (out.len() - at - 4) as u32;
    out[at..at + 4].copy_from_slice(&bytes.to_le_bytes());
    out.resize(out.len().next_multiple_of(8), 0);
}
fn header(out: &mut Vec<u8>, class: usize, dims: &[usize], name: &str) {
    element(out, 6, |o| {
        word(o, class);
        word(o, 0)
    });
    element(out, 5, |o| {
        for &d in dims {
            word(o, d)
        }
    });
    element(out, 1, |o| o.extend(name.as_bytes()));
}
fn text(out: &mut Vec<u8>, s: &str) {
    element(out, 14, |o| {
        header(o, 4, &[1, s.encode_utf16().count()], "");
        element(o, 4, |o| {
            for c in s.encode_utf16() {
                o.extend(c.to_le_bytes())
            }
        });
    })
}
fn numeric(out: &mut Vec<u8>, dims: &[usize], values: impl IntoIterator<Item = f64>) {
    element(out, 14, |o| {
        header(o, 6, dims, "");
        element(o, 9, |o| {
            for v in values {
                o.extend(v.to_le_bytes())
            }
        });
    })
}

fn variable_name(stem: &str) -> String {
    const KEYWORDS: &[&str] = &[
        "break",
        "case",
        "catch",
        "classdef",
        "continue",
        "else",
        "elseif",
        "end",
        "for",
        "function",
        "global",
        "if",
        "otherwise",
        "parfor",
        "persistent",
        "return",
        "spmd",
        "switch",
        "try",
        "while",
    ];
    let mut name: String = stem
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    if KEYWORDS.contains(&name.as_str()) || !name.starts_with(|c: char| c.is_ascii_alphabetic()) {
        name.insert(0, 'x');
    }
    name.truncate(63);
    name
}

pub(super) fn encode(l: &Lut, stem: &str) -> Vec<u8> {
    let mut out = b"MATLAB 5.0 MAT-file, Zams gm/Id lookup table".to_vec();
    out.resize(116, b' ');
    out.resize(124, 0);
    out.extend([0, 1, b'I', b'M']);
    element(&mut out, 14, |o| {
        header(o, 2, &[1, 1], &variable_name(stem));
        word(o, 0x40005);
        word(o, 32);
        element(o, 1, |o| {
            for key in ["INFO", "CORNER", "TEMP", "NFING", "W"]
                .into_iter()
                .chain(AXES)
                .chain(FIELDS)
            {
                let end = o.len() + 32;
                o.extend(key.as_bytes());
                o.resize(end, 0)
            }
        });
        text(o, &l.info);
        text(o, &l.corner);
        for v in [l.temp, l.nf, l.width] {
            numeric(o, &[1, 1], [v])
        }
        for a in &l.axes {
            numeric(o, &[1, a.len()], a.iter().copied())
        }
        let dims = l.axes.each_ref().map(Vec::len);
        for i in 0..FIELDS.len() {
            numeric(o, &dims, l.data.iter().map(|r| r[i]))
        }
    });
    out
}

pub(super) fn numpy(l: &Lut) -> (Vec<u8>, String) {
    let shape = std::iter::once(FIELDS.len())
        .chain(l.axes.iter().map(Vec::len))
        .map(|d| d.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    let mut dict = format!("{{'descr': '<f8', 'fortran_order': True, 'shape': ({shape}), }}");
    while !(dict.len() + 11).is_multiple_of(64) {
        dict.push(' ')
    }
    dict.push('\n');
    let mut out = b"\x93NUMPY\x01\x00".to_vec();
    out.extend((dict.len() as u16).to_le_bytes());
    out.extend(dict.as_bytes());
    for r in &l.data {
        for v in r {
            out.extend(v.to_le_bytes())
        }
    }
    let axes = AXES
        .iter()
        .zip(&l.axes)
        .map(|(k, a)| format!(r#""{k}":{a:?}"#))
        .collect::<Vec<_>>()
        .join(",");
    let json = format!(
        r#"{{"fields":[{}],{axes},"W":{},"TEMP":{},"NFING":{},"CORNER":{},"INFO":{}}}"#,
        crate::quoted_list(FIELDS),
        l.width,
        l.temp,
        l.nf,
        quoted(&l.corner),
        quoted(&l.info)
    );
    (out, json)
}
