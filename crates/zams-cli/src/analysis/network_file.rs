//! Touchstone v1 output shared by DC and periodic scattering analyses.
use super::{Flags, LoadedDeck, Result};
use crate::touchstone::Encoding;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};
use zams_solve::Complex64;

pub(super) struct NetworkFile<'a> {
    path: &'a Path,
    encoding: Encoding,
    z0: f64,
}

impl<'a> NetworkFile<'a> {
    pub(super) fn from_flags(
        deck: &LoadedDeck,
        flags: &'a Flags,
        n: usize,
    ) -> Result<Option<Self>> {
        let Some(path) = flags.get("--touchstone").map(Path::new) else {
            if flags.contains_key("--touchstone-format") {
                return Err("--touchstone-format requires --touchstone FILE.sNp".into());
            }
            return Ok(None);
        };
        let ports = deck.rf.analyzed_ports();
        let z0 = ports
            .first()
            .ok_or("Touchstone requires at least one RF port")?
            .z0;
        let encoding = Encoding::parse(
            flags
                .get("--touchstone-format")
                .map(String::as_str)
                .unwrap_or("RI"),
        )?;
        let ext = format!("s{n}p");
        if !path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case(&ext))
        {
            return Err(format!("expected .{ext} output for {n} ports").into());
        }
        if ports.iter().any(|p| p.z0 != z0) {
            return Err("Touchstone v1 requires a common reference impedance".into());
        }
        if path.canonicalize().is_ok_and(|p| deck.inputs.contains(&p)) {
            return Err("Touchstone output is also a deck input".into());
        }
        Ok(Some(Self { path, encoding, z0 }))
    }

    pub(super) fn write<'p>(
        &self,
        header: impl FnOnce(&mut BufWriter<File>) -> std::io::Result<()>,
        points: impl IntoIterator<Item = (f64, &'p [Vec<Complex64>])>,
    ) -> Result<()> {
        let path = self.path;
        let stage = crate::Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let tmp = stage.0.join("network");
        let mut out = BufWriter::new(File::create(&tmp)?);
        header(&mut out)?;
        let encoding = self.encoding;
        writeln!(out, "# HZ S {} R {}", encoding.name(), self.z0)?;
        for (hz, matrix) in points {
            write!(out, "{hz:e}")?;
            if matrix.len() == 2 {
                // The legacy two-port exception is S11 S21 S12 S22.
                for z in [matrix[0][0], matrix[1][0], matrix[0][1], matrix[1][1]] {
                    let (a, b) = encoding.pair(z);
                    write!(out, " {a:e} {b:e}")?;
                }
                writeln!(out)?;
            } else {
                for row in matrix {
                    for chunk in row.chunks(4) {
                        for &z in chunk {
                            let (a, b) = encoding.pair(z);
                            write!(out, " {a:e} {b:e}")?;
                        }
                        writeln!(out)?;
                    }
                }
            }
        }
        out.flush()?;
        drop(out);
        Ok(std::fs::rename(tmp, path)?)
    }
}
