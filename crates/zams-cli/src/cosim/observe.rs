//! Passive RTL observation. The only output is a separate, canonical log.
use super::{
    fnv1a, map,
    port_schema::{Direction, Discipline, Port, PortSchema},
    ports, Map, Result, FNV_OFFSET,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufWriter, Write},
    path::PathBuf,
};

impl Map {
    // Keep map-only logs in the user-specified order. A CLI selection assigns
    // indices by relative path, including any selections already in the map.
    pub(super) fn add_observers(&mut self, paths: &str) -> Result<()> {
        for item in paths.split(',') {
            let (name, path) = match item.split_once('=') {
                Some((name, path)) => {
                    map::identifier(name)?;
                    (name, path)
                }
                None => (item, item),
            };
            map::port_path(path)?;
            self.rtl.push((name.into(), path.into()));
        }
        self.rtl.sort_unstable_by(|a, b| a.1.cmp(&b.1));
        let mut names = BTreeSet::new();
        let mut previous = None;
        let mut identity = self.observe_sha256.clone();
        for (name, path) in &self.rtl {
            if previous == Some(path) {
                return Err(format!("duplicate observe path {path}").into());
            }
            if !names.insert(name) {
                return Err(format!("duplicate observe name {name}").into());
            }
            previous = Some(path);
            identity.push_str(&format!("\0{name}={path}"));
        }
        self.observe_sha256 = super::layout_digest(&identity);
        Ok(())
    }

    #[cfg(unix)]
    pub(super) fn write_observer(&self, dir: &std::path::Path) -> Result<()> {
        let mut signals = BufWriter::new(File::create(dir.join("signals.inc"))?);
        for (_, path) in &self.rtl {
            // Only simple SV identifiers enter the generated string literals.
            map::port_path(path)?;
            let full = format!("zams_cosim_harness.dut.{path}");
            let (scope, name) = full.rsplit_once('.').unwrap();
            writeln!(
                signals,
                r#"{{.path="{full}", .scope="{scope}", .name="{name}"}},"#
            )?;
        }
        signals.flush()?;
        std::fs::write(dir.join("observe.h"), include_bytes!("vpi/observe.h"))?;
        Ok(())
    }

    // The elaborated object supplies internal widths, including instance
    // parameter overrides. Mapped terminals must also match the connection
    // contract. A leaf stub faces the opposite direction from the DUT.
    pub(super) fn resolve_observer(&self, line: &str) -> Result<PortSchema> {
        let actual: PortSchema = line.parse()?;
        if actual.ports().len() != self.rtl.len() {
            return Err("VPI observation count mismatch".into());
        }
        let real = &self.design.get().ok_or("missing SV design")?.ports.real;
        let mapped = ports::mappings(self);
        let mut expected = Vec::new();
        for ((_, path), signal) in self.rtl.iter().zip(actual.ports()) {
            let (direction, width) = if let Some(&(_, direction, width)) = mapped.get(path.as_str())
            {
                let direction = match (direction, path.contains('.')) {
                    ("input", false) | ("output", true) => Direction::Input,
                    ("output", false) | ("input", true) => Direction::Output,
                    ("inout", _) => Direction::Inout,
                    _ => return Err(format!("invalid mapped direction on {path}").into()),
                };
                (direction, width)
            } else {
                (signal.direction, signal.width)
            };
            expected.push(Port {
                path: path.clone(),
                direction,
                width,
                discipline: if real.contains(path) {
                    Discipline::Real
                } else {
                    Discipline::Logic
                },
            });
        }
        PortSchema::new(expected)?.verify(&actual)?;
        Ok(actual)
    }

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
    pub schema: Option<PortSchema>,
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
            schema: None,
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
            if let Some(schema) = &self.schema {
                let port = &schema.ports()[idx];
                if match port.discipline {
                    Discipline::Real => !value.starts_with('r'),
                    Discipline::Logic => value.starts_with('r') || value.len() != port.width,
                } {
                    return Err(format!("VPI observation schema mismatch on {}", port.path).into());
                }
                if values
                    .last_key_value()
                    .is_some_and(|(key, _)| *key >= (fs, idx))
                {
                    return Err("duplicate or unordered settled VPI observation".into());
                }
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

#[cfg(test)]
mod tests {
    use super::*;

    const MAP: &str =
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#;

    #[test]
    fn vpi_frames_must_match_schema_and_settled_order() -> Result<()> {
        let mut map = Map::parse(MAP)?;
        map.add_observers("r,q")?;
        for bad in [
            "0 0 1 0:0:1",
            "0 0 2 0:0:01 0:1:r0000000000000000",
            "0 0 2 0:0:0 0:1:00000000000000000",
            "0 0 2 0:1:r0000000000000000 0:0:1",
            "0 0 3 0:0:1 0:0:0 0:1:r0000000000000000",
        ] {
            let mut log = Log::new(&map, None)?;
            log.schema = Some("zams.port-schema/1 2 q:output:logic:1 r:internal:real:64".parse()?);
            log.open(0)?;
            assert!(log.frame(bad, 1).is_err(), "{bad}");
        }
        Ok(())
    }

    #[test]
    fn cli_selection_merges_map_paths_without_changing_structure() -> Result<()> {
        let map_text = format!(
            r#"{}, "observe":{{"rtl":[{{"name":"out","path":"q"}}]}}}}"#,
            MAP.strip_suffix('}').unwrap()
        );
        let mut map = Map::parse(&map_text)?;
        let mut other = Map::parse(&map_text)?;
        let original = map.observe_sha256.clone();
        map.add_observers("u.ready,a=clk")?;
        other.add_observers("a=clk,u.ready")?;
        assert_eq!(map.rtl, other.rtl);
        assert_eq!(map.observe_paths(), ["clk", "q", "u.ready"]);
        assert_eq!(map.observe_sha256, other.observe_sha256);
        assert_ne!(map.observe_sha256, original);
        assert!(Map::parse(&map_text)?.add_observers("out=clk").is_err());
        assert!(Map::parse(&map_text)?.add_observers("duplicate=q").is_err());
        Ok(())
    }
}
