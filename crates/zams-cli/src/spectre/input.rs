//! File-relative includes and section selection, before declaration lookup.
use super::{error, fields, located};
use crate::Result;
use std::{
    collections::BTreeSet,
    path::{Path, PathBuf},
    sync::Arc,
};
use zams_solve::SourceLine;

#[derive(Clone)]
pub(super) struct Line {
    pub spice: bool,
    pub text: String,
    pub origin: SourceLine,
    pub outer: Option<Box<(String, SourceLine)>>,
}

fn uncomment(raw: &str) -> &str {
    let mut quote = None;
    for (i, c) in raw.char_indices() {
        if quote == Some(c) {
            quote = None;
        } else if quote.is_none() {
            if matches!(c, '"' | '\'') {
                quote = Some(c);
            } else if raw[i..].starts_with("//") {
                return raw[..i].trim();
            }
        }
    }
    raw.trim()
}

pub(super) fn detected(src: &str, path: &Path) -> bool {
    path.extension()
        .is_some_and(|s| s.eq_ignore_ascii_case("scs"))
        || src
            .trim_start_matches('\u{feff}')
            .lines()
            .map(uncomment)
            .find(|s| !s.is_empty() && !s.starts_with('*'))
            .is_some_and(|s| {
                s.split_once(char::is_whitespace)
                    .is_some_and(|(cmd, args)| {
                        cmd == "simulator" && args.trim_start().starts_with("lang")
                    })
            })
}

#[derive(Default)]
struct Selection<'a> {
    wanted: Option<&'a str>,
    section: Option<(String, SourceLine)>,
    library: Option<(String, SourceLine)>,
    found: bool,
}

impl Selection<'_> {
    fn active(&self) -> bool {
        self.section.as_ref().map(|(s, _)| s.as_str()) == self.wanted
    }

    fn boundary(&mut self, cmd: &str, args: &str, origin: &SourceLine) -> Result<bool> {
        match cmd {
            "library" | "section" => {
                if args.split_whitespace().count() != 1 || self.section.is_some() {
                    return Err(error(format!("invalid {cmd} {args}")));
                }
                if cmd == "section" {
                    if Some(args) == self.wanted {
                        if self.found {
                            return Err(error(format!("duplicate section {args}")));
                        }
                        self.found = true;
                    }
                    self.section = Some((args.into(), origin.clone()));
                } else if self
                    .library
                    .replace((args.into(), origin.clone()))
                    .is_some()
                {
                    return Err(error("nested library"));
                }
            }
            "endlibrary" | "endsection" => {
                let opened = if cmd == "endlibrary" {
                    if self.section.is_some() {
                        return Err(error("endlibrary inside section"));
                    }
                    self.library.take()
                } else {
                    self.section.take()
                };
                if opened.is_none_or(|(name, _)| !args.is_empty() && name != args) {
                    return Err(error(format!("unmatched {cmd} {args}")));
                }
            }
            _ => return Ok(false),
        }
        Ok(true)
    }
}

struct Reader<'a> {
    inputs: &'a mut BTreeSet<PathBuf>,
    stack: Vec<(PathBuf, Option<String>)>,
    lines: Vec<Line>,
    translated: bool,
}

impl Reader<'_> {
    fn read(
        &mut self,
        src: &str,
        path: &Path,
        dir: &Path,
        section: Option<&str>,
        mut spice: bool,
    ) -> Result<()> {
        let mut previous = None::<usize>;
        let mut control = false;
        let file: Arc<Path> = path.into();
        let mut selection = Selection {
            wanted: section,
            ..Default::default()
        };
        let mut conditions = zams_solve::SpiceConditions::default();
        let mut pending = None::<Line>;
        for (i, raw) in src.trim_start_matches('\u{feff}').lines().enumerate() {
            let text = if spice {
                raw.split(';').next().unwrap().trim()
            } else {
                uncomment(raw)
            };
            if text.is_empty() || text.starts_with('*') {
                continue;
            }
            let line = pending.get_or_insert_with(|| Line {
                spice,
                text: String::new(),
                outer: None,
                origin: SourceLine {
                    file: file.clone(),
                    line: i + 1,
                },
            });
            if !line.text.is_empty() {
                line.text.push(' ');
            }
            if let Some(part) = text.strip_suffix('\\') {
                line.text.push_str(part);
                continue;
            }
            line.text.push_str(text);
            let line = pending.take().unwrap();
            let (cmd, args) = line
                .text
                .split_once(char::is_whitespace)
                .unwrap_or((&line.text, ""));
            let args = args.trim();
            let at = |e| located(Some(&line.origin), e);
            if selection.boundary(cmd, args, &line.origin).map_err(at)? {
                previous = None;
                continue;
            }
            let language_header = cmd == "simulator" && selection.section.is_none();
            if !language_header && !selection.active() {
                continue;
            }
            let directive = cmd.to_ascii_lowercase();
            if !conditions
                .select(if spice { &directive } else { "" }, || {
                    let expr = crate::expr::Expr::parse(args)?;
                    expr.constant_value()
                })
                .map_err(at)?
            {
                self.translated = true;
                previous = None;
                continue;
            }
            match cmd {
                "simulator" => {
                    spice = match fields(args).map_err(at)?.as_slice() {
                        ["lang", "=", "spectre"] => false,
                        ["lang", "=", "spice"] => true,
                        _ => return Err(at(error(format!("unsupported simulator {args}")))),
                    };
                    previous = None;
                }
                _ if cmd.starts_with('+') => {
                    self.translated |= !spice;
                    let index =
                        previous.ok_or_else(|| at(error("unexpected netlist continuation")))?;
                    self.lines[index].text.push(' ');
                    self.lines[index].text.push_str(line.text[1..].trim());
                }
                _ if spice && cmd.eq_ignore_ascii_case(".end") => break,
                _ if spice && cmd.eq_ignore_ascii_case(".control") => {
                    control = true;
                    previous = None;
                }
                _ if spice && cmd.eq_ignore_ascii_case(".endc") => {
                    control = false;
                    previous = None;
                }
                _ if spice
                    && control
                    && (cmd.eq_ignore_ascii_case("tf")
                        || cmd.eq_ignore_ascii_case("xf")
                        || cmd.eq_ignore_ascii_case("hb")) =>
                {
                    self.translated = true;
                    previous = Some(self.lines.len());
                    self.lines.push(Line {
                        text: format!(".{cmd} {args}"),
                        ..line
                    });
                }
                _ if spice
                    && control
                    && !matches!(
                        cmd.to_ascii_lowercase().as_str(),
                        "op" | "tran"
                            | "dc"
                            | "ac"
                            | "noise"
                            | "sens"
                            | "stb"
                            | "fourier"
                            | "pre_osdi"
                    ) =>
                {
                    previous = None;
                }
                _ if (!spice && cmd == "include")
                    || (spice
                        && (cmd.eq_ignore_ascii_case(".include")
                            || cmd.eq_ignore_ascii_case(".inc"))) =>
                {
                    self.include(args, dir, spice).map_err(at)?;
                    previous = None;
                }
                _ if spice && cmd.eq_ignore_ascii_case("pre_osdi") => {
                    let path = dir.join(args.trim_matches(['\'', '"']));
                    self.lines.push(Line {
                        text: format!("pre_osdi {}", path.display()),
                        ..line
                    });
                    previous = None;
                }
                _ => {
                    previous = Some(self.lines.len());
                    self.lines.push(line);
                }
            }
        }
        conditions
            .finish()
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        if let Some(line) = pending {
            return Err(error(format!("{}: dangling continuation", line.origin)));
        }
        if let Some((name, origin)) = selection.section.or(selection.library) {
            return Err(error(format!("{origin}: unclosed {name}")));
        }
        if let Some(name) = section {
            if !selection.found {
                return Err(error(format!(
                    "missing section {name} in {}",
                    path.display()
                )));
            }
        }
        Ok(())
    }

    fn include(&mut self, args: &str, dir: &Path, spice: bool) -> Result<()> {
        let words = fields(args)?;
        let (file, section) = match words.as_slice() {
            [file] => (file, None),
            [file, "section", "=", name] => (file, Some(*name)),
            _ => return Err(error("expected include \"file\" [section=name]")),
        };
        let name = file
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .unwrap_or(file)
            .trim_matches('\'');
        let path = dir.join(name);
        let path = path
            .canonicalize()
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        let key = (path.clone(), section.map(str::to_owned));
        if self.stack.contains(&key) {
            return Err(error(format!("cyclic include {}", path.display())));
        }
        let src = std::fs::read_to_string(&path)
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        self.inputs.insert(path.clone());
        self.stack.push(key);
        self.read(&src, &path, path.parent().unwrap(), section, spice)?;
        self.stack.pop();
        Ok(())
    }
}

pub(super) fn read(
    src: &str,
    path: &Path,
    dir: &Path,
    inputs: &mut BTreeSet<PathBuf>,
) -> Result<(Vec<Line>, bool)> {
    let mut reader = Reader {
        inputs,
        stack: vec![(path.canonicalize().unwrap_or_else(|_| path.into()), None)],
        lines: Vec::new(),
        translated: false,
    };
    reader.read(src, path, dir, None, false)?;
    if !reader
        .lines
        .iter()
        .any(|line| !line.spice && line.text.ends_with('{'))
    {
        return Ok((reader.lines, reader.translated));
    }
    // A Spectre sweep block supplies the slow axis of its enclosed DC card.
    let mut cards = Vec::with_capacity(reader.lines.len());
    let mut lines = reader.lines.into_iter();
    while let Some(line) = lines.next() {
        let (_, args) = super::split(&line.text);
        let (kind, args) = super::split(args);
        if let Some(header) = args
            .strip_suffix('{')
            .filter(|_| !line.spice && kind == "sweep")
        {
            let mut dc = lines
                .next()
                .ok_or_else(|| error(format!("{}: missing dc in sweep block", line.origin)))?;
            if dc.spice || super::split(&dc.text).1.split_whitespace().next() != Some("dc") {
                return Err(error(format!(
                    "{}: expected a dc analysis in sweep block",
                    dc.origin
                )));
            }
            if !lines
                .next()
                .is_some_and(|end| !end.spice && end.text == "}")
            {
                return Err(error(format!(
                    "{}: expected a single dc analysis and closing brace",
                    line.origin
                )));
            }
            dc.outer = Some(Box::new((header.trim().to_owned(), line.origin)));
            cards.push(dc);
        } else {
            cards.push(line);
        }
    }
    Ok((cards, reader.translated))
}
