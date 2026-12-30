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
        zams_cli::publish::regular_output_path(path).map_err(crate::outcome::output)?;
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
        if zams_api::clean_canonicalize(path).is_ok_and(|p| deck.inputs.contains(&p)) {
            return Err("Touchstone output is also a deck input".into());
        }
        Ok(Some(Self { path, encoding, z0 }))
    }

    pub(super) fn write<'p>(
        &self,
        header: impl FnOnce(&mut BufWriter<File>) -> std::io::Result<()>,
        points: impl IntoIterator<Item = (f64, &'p [Vec<Complex64>])>,
    ) -> Result<()> {
        let path =
            zams_cli::publish::regular_output_path(self.path).map_err(crate::outcome::output)?;
        let stage = crate::Scratch::in_dir(path.parent().ok_or("missing output directory")?)
            .map_err(crate::outcome::output)?;
        let tmp = stage.0.join("network");
        let mut out = BufWriter::with_capacity(
            64 * 1024,
            File::create(&tmp).map_err(crate::outcome::output)?,
        );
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
        std::fs::rename(tmp, &path).map_err(crate::outcome::output)?;
        crate::outcome::artifact(&path, &path, true).map_err(crate::outcome::output)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn baseline_two_port_bytes_across_buffer_flushes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("out.s2p");
        let file = NetworkFile {
            path: &path,
            encoding: Encoding::Ri,
            z0: 50.,
        };
        let matrix = [
            vec![Complex64::new(-0., 1.), Complex64::new(2., 3.)],
            vec![Complex64::new(4., 5.), Complex64::new(6., -7.)],
        ];
        let points = (1..=2048).map(|hz| (f64::from(hz), matrix.as_slice()));
        file.write(
            |out| {
                assert_eq!(out.capacity(), 64 * 1024);
                writeln!(out, "! header")
            },
            points,
        )?;
        let mut baseline = String::from("! header\n# HZ S RI R 50\n");
        for hz in 1..=2048 {
            baseline.push_str(&format!("{hz:e} -0e0 1e0 4e0 5e0 2e0 3e0 6e0 -7e0\n"));
        }
        assert_eq!(std::fs::read_to_string(path)?, baseline);
        Ok(())
    }
}
