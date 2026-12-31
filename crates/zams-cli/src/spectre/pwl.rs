//! File-backed waveforms. One numeric buffer per selected file and dialect
//! lives for the entire plan. The solver owns its copy at circuit build time.
use crate::{cards::split, expr::scalar, front::comma_fields, source_text::SourceText, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    path::{Path, PathBuf},
    sync::{Arc, RwLock},
};
use zams_solve::{SourceLine, SpiceLine};

pub(crate) const RELATIVE_TIME: &str =
    "LTspice PWL times starting with + are relative. Use absolute times";

pub(crate) type Points = Arc<[(f64, f64)]>;

pub(crate) fn scaled(mut points: Points, m: f64) -> Result<Points> {
    if m != 1. {
        for (_, value) in Arc::make_mut(&mut points) {
            *value *= m;
            if !value.is_finite() {
                return Err("non-finite multiplied PWL current".into());
            }
        }
    }
    Ok(points)
}

fn file_path(origin: &SourceLine, file: &str) -> PathBuf {
    crate::cards::deck_path(
        origin.file.parent().unwrap(),
        file.trim_matches(['"', '\'']),
    )
}

#[derive(Default)]
pub(crate) struct Files {
    pub(crate) ltspice: bool,
    pub(crate) campaign: Option<Arc<crate::cards::CampaignSources>>,
    data: RwLock<BTreeMap<(PathBuf, bool), Points>>,
    // Prebound cards can read immutable waveform data directly on every die.
    sources: BTreeMap<(Arc<Path>, usize), (String, Points)>,
}
impl Files {
    pub fn load(
        &mut self,
        file: &str,
        origin: &SourceLine,
        inputs: &mut BTreeSet<PathBuf>,
        spectre: bool,
    ) -> Result<Points> {
        let path = file_path(origin, file);
        let path = crate::source_text::canonicalize_input(&path)
            .map_err(|e| format!("{origin}: {}: {e}", path.display()))?;
        inputs.insert(path.clone());
        self.read(&path, spectre)
    }

    fn read(&self, path: &Path, spectre: bool) -> Result<Points> {
        crate::machine::protect_reports(|output| output == path)?;
        let key = (path.to_owned(), spectre);
        if let Some(points) = self.data.read().unwrap().get(&key) {
            return Ok(points.clone());
        }
        // Only a first encounter with a deferred file needs exclusive access.
        let mut data = self.data.write().unwrap();
        if let Some(points) = data.get(&key) {
            return Ok(points.clone());
        }
        let reader = SourceText::load(path)?;
        let points = if let Some(campaign) = &self.campaign {
            // Hash exactly what we parse, before BOM removal and line decoding.
            let bytes = reader.bytes()?;
            campaign.record(path, &bytes)?;
            self.parse(path, spectre, SourceText::from_bytes(&bytes))?
        } else {
            self.parse(path, spectre, reader)?
        };
        data.insert(key, points.clone());
        Ok(points)
    }

    fn parse(
        &self,
        path: &Path,
        spectre: bool,
        mut reader: SourceText<impl std::io::BufRead>,
    ) -> Result<Points> {
        let mut points = Vec::new();
        let mut row = String::new();
        let mut line = 0;
        loop {
            row.clear();
            if reader
                .read_line(&mut row, u64::MAX)
                .map_err(|e| format!("{}:{}: {e}", path.display(), line + 1))?
                == 0
            {
                break;
            }
            line += 1;
            let record = row
                .split("//")
                .next()
                .unwrap()
                .split(['#', ';'])
                .next()
                .unwrap()
                .trim();
            if record.is_empty() || record.starts_with('*') {
                continue;
            }
            let diagnostic = || {
                format!(
                    "{}:{line}: expected a finite time/value pair with nondecreasing nonnegative time",
                    path.display()
                )
            };
            let pair = if let Some((t, v)) = record.split_once(',') {
                (t.trim(), v.trim())
            } else {
                record
                    .split_once(char::is_whitespace)
                    .map(|(a, b)| (a, b.trim()))
                    .ok_or_else(diagnostic)?
            };
            let number = |s: &str| -> Result<f64> {
                if spectre { super::number(s) } else { scalar(s) }.map_err(|_| diagnostic().into())
            };
            if self.ltspice && !spectre && pair.0.starts_with('+') {
                return Err(format!("{}:{line}: {RELATIVE_TIME}", path.display()).into());
            }
            let t = number(pair.0)?;
            let v = number(pair.1)?;
            if t < 0. || points.last().is_some_and(|&(prev, _)| t < prev) {
                return Err(diagnostic().into());
            }
            points.push((t, v));
        }
        if points.is_empty() {
            return Err(format!("{}: empty PWL file", path.display()).into());
        }
        Ok(points.into())
    }

    pub fn is_empty(&self) -> bool {
        self.sources.is_empty()
    }
    fn points(&self, line: &SpiceLine) -> Option<&Points> {
        // Generated passives retain the physical location of their source.
        if line.text.starts_with(['R', 'r', 'C', 'c', 'L', 'l']) {
            return None;
        }
        let loc = line.source.as_ref()?;
        // Generated parasitics share the physical line with their source.
        // Only the original device owns the waveform.
        let (owner, points) = self.sources.get(&(loc.file.clone(), loc.line))?;
        owner
            .eq_ignore_ascii_case(split(&line.text).0)
            .then_some(points)
    }
    pub fn source(
        &self,
        line: &SpiceLine,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Option<(SpiceLine, Points)>> {
        if let Some(points) = self.points(line) {
            return Ok(Some((line.clone(), points.clone())));
        }
        let Some((path, text)) = Self::file_card(line)? else {
            return Ok(None);
        };
        let path = crate::source_text::canonicalize_input(&path)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let points = self.read(&path, false)?;
        inputs.insert(path);
        Ok(Some((
            SpiceLine {
                text,
                source: line.source.clone(),
            },
            points,
        )))
    }
    /// Keep the source name, terminals and DC/AC fields available for hierarchy
    /// and parasitic pin binding. Associate the samples with the physical card.
    pub fn bind(&mut self, line: &mut SpiceLine, inputs: &mut BTreeSet<PathBuf>) -> Result<()> {
        let Some((path, text)) = Self::file_card(line)? else {
            return Ok(());
        };
        let loc = line.source.as_ref().ok_or("missing PWL origin")?;
        let key = (loc.file.clone(), loc.line);
        let path = crate::source_text::canonicalize_input(&path)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let points = self.read(&path, false)?;
        inputs.insert(path);
        self.sources
            .insert(key, (split(&text).0.to_owned(), points));
        line.text = text;
        Ok(())
    }

    pub(crate) fn file_card(line: &SpiceLine) -> Result<Option<(PathBuf, String)>> {
        let (name, args) = split(&line.text);
        if !name.starts_with(['V', 'v', 'I', 'i'])
            || !args
                .as_bytes()
                .windows(4)
                .any(|s| s.eq_ignore_ascii_case(b"file"))
        {
            return Ok(None);
        }
        let mut fields = comma_fields(args)?;
        // Only the terminal pair may be unpacked. Keep grouped DC/AC
        // expressions and the PWL argument list intact.
        if let Some(&pins) = fields.first().filter(|s| s.starts_with('(')) {
            fields.splice(..1, crate::front::terminal_fields(pins));
        }
        let Some(i) = fields.iter().position(|s| {
            s.eq_ignore_ascii_case("pwl")
                || s.get(..4).is_some_and(|p| p.eq_ignore_ascii_case("pwl("))
        }) else {
            return Ok(None);
        };
        let attached = fields[i].get(3..).filter(|s| !s.is_empty());
        let separate = fields.get(i + 1).copied().filter(|s| s.starts_with('('));
        let grouped = attached.or(separate);
        let group;
        let rest = if let Some(s) = grouped {
            group = comma_fields(
                s.strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .ok_or("invalid PWL group")?,
            )?;
            group.as_slice()
        } else {
            &fields[i + 1..]
        };
        let Some((&key, tail)) = rest.split_first() else {
            return Ok(None);
        };
        if !key.eq_ignore_ascii_case("file") {
            return Ok(None);
        }
        let tail = tail.strip_prefix(&["="]).unwrap_or(tail);
        let (file, remaining) = tail.split_first().ok_or("missing PWL FILE path")?;
        let mut suffix = remaining.to_vec();
        if grouped.is_some() {
            suffix.extend_from_slice(&fields[i + 1 + usize::from(attached.is_none())..]);
        }
        let loc = line.source.as_ref().ok_or("missing PWL origin")?;
        Ok(Some((
            file_path(loc, file),
            format!("{name} {} {}", fields[..i].join(" "), suffix.join(" ")),
        )))
    }
    pub fn render_reference(&self, line: &SpiceLine) -> Result<String> {
        if let Some(points) = self.points(line) {
            Self::inline(&line.text, points)
        } else {
            Ok(line.text.clone())
        }
    }
    pub(crate) fn inline(text: &str, points: &Points) -> Result<String> {
        let mut s = format!("{text} PWL(");
        for &(t, v) in points.iter() {
            write!(s, " {t:e} {v:e}")?;
        }
        s.push(')');
        Ok(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prebound_pwl_points_follow_ports_but_skip_passives_at_the_same_site() {
        let origin = SourceLine {
            file: Path::new("source.inc").into(),
            line: 1,
        };
        let mut files = Files::default();
        files.sources.insert(
            (origin.file.clone(), origin.line),
            ("P1".into(), Arc::from([(0., 1.)])),
        );
        for name in ["P1", "p1", "R1", "r1", "C1", "c1", "L1", "l1"] {
            let line = SpiceLine {
                text: format!("{name} p 0"),
                source: Some(origin.clone()),
            };
            assert_eq!(files.points(&line).is_some(), name.starts_with(['P', 'p']));
        }
    }

    #[test]
    fn both_dialects_read_crlf_samples_relative_to_the_source() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let data = dir.0.join("wave data");
        std::fs::create_dir(&data)?;
        let path = data.join("ramp.csv");
        std::fs::write(&path, "# ramp\r\n0,0\r\n1,2\r\n")?;
        let origin = SourceLine {
            file: dir.0.join("source.inc").into(),
            line: 1,
        };
        let mut files = Files::default();
        let mut inputs = BTreeSet::new();
        let file = r#""wave data\ramp.csv""#;
        let spectre = files.load(file, &origin, &mut inputs, true)?;
        let line = SpiceLine {
            text: format!("V1 p 0 PWL(FILE={file})"),
            source: Some(origin),
        };
        let (_, spice) = files.source(&line, &mut inputs)?.unwrap();
        assert_eq!(&*spectre, &[(0., 0.), (1., 2.)]);
        assert_eq!(spice, spectre);
        assert_eq!(
            inputs,
            BTreeSet::from([zams_api::clean_canonicalize(&path)?])
        );
        Ok(())
    }
}
