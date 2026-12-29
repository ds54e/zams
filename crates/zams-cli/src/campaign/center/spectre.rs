//! Spectre rejects SPICE --set and --temp. Include the unchanged source
//! by absolute path so nested includes retain their original base, then
//! supply the effective top-level parameters and simulation temperature.
use crate::source_text;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

pub(super) fn detect(path: &Path) -> io::Result<bool> {
    let file = source_text::open_input_file(path)?;
    for line in BufReader::new(file.take(65536)).lines() {
        let line = line?;
        let line = line.trim_start_matches('\u{feff}').trim_start();
        if line.is_empty() || line.starts_with(['*', '/']) {
            continue;
        }
        let header = line
            .split_whitespace()
            .collect::<String>()
            .to_ascii_lowercase();
        return Ok(header.starts_with("simulatorlang=spectre"));
    }
    Ok(false)
}

pub(super) struct Overlay(pub PathBuf);

impl Drop for Overlay {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

impl Overlay {
    pub fn new<'a>(
        path: &Path,
        params: impl Iterator<Item = (&'a String, &'a f64)>,
        temp_c: Option<f64>,
    ) -> io::Result<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let path = source_text::canonicalize_input(path)?;
        let name = path
            .to_str()
            .filter(|s| !s.contains(['"', '\r', '\n']))
            .ok_or_else(|| io::Error::other("invalid Spectre include path"))?;
        let (overlay, mut out) = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let dest = std::env::temp_dir().join(format!("center-{}-{id}.scs", std::process::id()));
            match File::create_new(&dest) {
                Ok(file) => break (Self(dest), file),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        };
        writeln!(out, "simulator lang=spectre\ninclude \"{name}\"")?;
        for (k, v) in params {
            writeln!(out, "parameters {k}={v:e}")?;
        }
        if let Some(t) = temp_c {
            writeln!(out, "simulator lang=spice\n.temp {t:e}")?;
        }
        Ok(overlay)
    }
}
