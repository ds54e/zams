//! Passive RTL observation. The only output is a separate, canonical log.
use super::{fnv1a, Map, Result, FNV_OFFSET};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufWriter, Write},
    path::PathBuf,
};

impl Map {
    pub(super) fn observe_paths(&self) -> Vec<String> {
        self.rtl.iter().map(|(_, p)| p.clone()).collect()
    }
    pub(super) fn observer(&self, real: &std::collections::BTreeSet<String>) -> String {
        use std::fmt::Write;
        if self.rtl.is_empty() {
            return String::new();
        }
        let mut callbacks = String::new();
        let mut widths = String::new();
        for (i, (_, p)) in self.rtl.iter().enumerate() {
            // Keep reals in the same binary64 form as V4 runner records.
            // Passing a real directly to the vector task would round it.
            let value = if real.contains(p) {
                writeln!(widths, "{i}: width = -1;").unwrap();
                format!("$realtobits(dut.{p})")
            } else {
                writeln!(callbacks, "initial if ($bits(dut.{p}) > 1024 || $bits(dut.{p}) == 0) $fatal(1, \"invalid observation width\");").unwrap();
                writeln!(widths, "{i}: width = $bits(dut.{p});").unwrap();
                format!("dut.{p}")
            };
            writeln!(callbacks, "initial obs_push({i},{value});").unwrap();
            writeln!(callbacks, "always @(dut.{p}) obs_push({i},{value});").unwrap();
        }
        include_str!("observe.sv.in")
            .replace("@CALLBACKS@", &callbacks)
            .replace("@WIDTHS@", &widths)
    }
}
pub(super) struct Log<'a> {
    pins: &'a [(String, String)],
    previous: Vec<String>,
    out: Option<BufWriter<File>>,
    until: Option<u64>,
    open: Option<u64>,
    pub overflow: bool,
    pub hash: u64,
}
impl<'a> Log<'a> {
    pub fn new(map: &'a Map, file: Option<PathBuf>) -> Result<Self> {
        let mut out = file.map(File::create).transpose()?.map(BufWriter::new);
        if let Some(out) = &mut out {
            writeln!(out, "#zams.observe/1")?;
        }
        Ok(Self {
            pins: &map.rtl,
            previous: vec![String::new(); map.rtl.len()],
            out,
            until: None,
            open: None,
            overflow: false,
            hash: FNV_OFFSET,
        })
    }
    pub fn open(&mut self, tick: u64) -> Result<()> {
        if !self.pins.is_empty() && self.open.replace(tick).is_some() {
            return Err("missing OBS frame".into());
        }
        Ok(())
    }
    pub fn pending(&self) -> bool {
        self.open.is_some()
    }
    pub fn frame(&mut self, line: &str, quantum: u64) -> Result<()> {
        let mut fields = line.split(' ');
        let tick = fields
            .next()
            .ok_or("missing OBS timestamp")?
            .parse::<u64>()?;
        if self.open.take() != Some(tick) {
            return Err("unexpected OBS frame".into());
        }
        let until = tick.checked_mul(quantum).ok_or("OBS time overflow")?;
        self.overflow |= match fields.next() {
            Some("0") => false,
            Some("1") => true,
            _ => return Err("invalid OBS flags".into()),
        };
        let count: usize = fields.next().ok_or("missing OBS count")?.parse()?;
        if count > 65536 {
            return Err("oversized OBS frame".into());
        }
        let mut values = BTreeMap::new();
        for _ in 0..count {
            let mut item = fields.next().ok_or("short OBS frame")?.split(':');
            let fs: u64 = item.next().ok_or("missing OBS time")?.parse()?;
            let idx: usize = item.next().ok_or("missing OBS index")?.parse()?;
            let value = item.next().ok_or("missing OBS value")?;
            if self.until.is_some_and(|t| fs <= t)
                || fs > until
                || idx >= self.pins.len()
                || item.next().is_some()
                || value.is_empty()
                || !(value.bytes().all(|b| b"01xXzZ".contains(&b))
                    || value
                        .strip_prefix('r')
                        .is_some_and(|v| v.len() == 16 && v.bytes().all(|c| c.is_ascii_hexdigit())))
            {
                return Err("invalid OBS record".into());
            }
            values.insert((fs, idx), value.to_ascii_lowercase());
        }
        if fields.next().is_some() {
            return Err("trailing OBS fields".into());
        }
        for ((fs, idx), value) in values {
            let old = &mut self.previous[idx];
            if *old == value {
                continue;
            }
            if !old.is_empty() && old.len() != value.len() {
                return Err("observation width changed".into());
            }
            let row = format!("{fs}\t{}\t{value}\n", self.pins[idx].0);
            self.hash = fnv1a(self.hash, row.as_bytes());
            if let Some(out) = &mut self.out {
                out.write_all(row.as_bytes())
                    .map_err(crate::outcome::output)?
            }
            *old = value;
        }
        if tick == 0 && !self.overflow && self.previous.iter().any(String::is_empty) {
            return Err("missing t=0 observation".into());
        }
        self.until = Some(until);
        Ok(())
    }
    pub fn finish(&mut self) -> Result<()> {
        if let Some(out) = &mut self.out {
            out.flush().map_err(crate::outcome::output)?
        }
        if self.open.is_some() {
            return Err("missing final OBS frame".into());
        }
        Ok(())
    }
}
