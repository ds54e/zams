//! File-relative includes and section selection, before declaration lookup.
use super::{error, fields, located};
use crate::Result;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    sync::Arc,
};
use zams_solve::SourceLine;

#[derive(Clone)]
pub(super) struct Line {
    pub spice: bool,
    pub inline: Option<String>,
    pub primary: bool,
    pub text: String,
    pub origin: SourceLine,
    pub outer: Option<Box<(String, SourceLine)>>,
}

impl Line {
    pub(super) fn directive(text: String, origin: SourceLine) -> Self {
        Self {
            text,
            origin,
            spice: true,
            primary: false,
            inline: None,
            outer: None,
        }
    }
}

fn uncomment(raw: &str) -> &str {
    let mut quote = None;
    let mut chars = raw.char_indices();
    while let Some((i, c)) = chars.next() {
        if quote.is_some() && c == '\\' {
            chars.next();
        } else if quote == Some(c) {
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

// A SPICE-only deck can use the language header in place of its title.
// Leave .alter guards and includes to the per-case SPICE expander. A later
// language switch still needs the mixed-language reader.
pub(crate) fn spice_alter_header(src: &str) -> Option<usize> {
    let mut lines = src.trim_start_matches('\u{feff}').lines().enumerate();
    let (index, header) = lines
        .by_ref()
        .map(|(i, line)| (i, uncomment(line)))
        .find(|(_, line)| !line.is_empty() && !line.starts_with('*'))?;
    let ("simulator", args) = super::split(header) else {
        return None;
    };
    if fields(args).ok()?.as_slice() != ["lang", "=", "spice"] {
        return None;
    }
    let mut alter = false;
    for (_, line) in lines {
        let cmd = super::split(line).0;
        if cmd == "simulator" {
            return None;
        }
        if cmd.eq_ignore_ascii_case(".end") {
            break;
        }
        alter |= cmd.eq_ignore_ascii_case(".alter");
    }
    alter.then_some(index)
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

pub(super) struct Section {
    pub path: PathBuf,
    pub origin: SourceLine,
    pub span: std::ops::Range<usize>,
}

#[derive(Default)]
pub(super) struct Flat {
    pub lines: Vec<Line>,
    pub control_blocks: Vec<std::ops::Range<usize>>,
    pub sections: Vec<Section>,
    pub translated: bool,
    pub conditions: super::structural::Conditions,
}

struct Reader<'a> {
    inputs: &'a mut BTreeSet<PathBuf>,
    stack: Vec<(PathBuf, Option<String>)>,
    flat: Flat,
    in_section_include: bool,
    cells: usize,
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
        let mut control = None;
        let file: Arc<Path> = path.into();
        let mut selection = Selection {
            wanted: section,
            ..Default::default()
        };
        let mut conditions = zams_solve::SpiceConditions::default();
        let mut branches = super::structural::Branches::default();
        let mut pending = None::<Line>;
        for (i, raw) in src.trim_start_matches('\u{feff}').lines().enumerate() {
            let text = if spice {
                let text = raw.split(';').next().unwrap().trim();
                let clean = crate::cards::global_line(
                    text,
                    previous.map(|i| self.flat.lines[i].text.as_str()),
                );
                self.flat.translated |= clean.len() != text.len();
                clean
            } else {
                uncomment(raw)
            };
            // After a Spectre backslash, a leading '*' is multiplication.
            if text.is_empty() || (text.starts_with('*') && (spice || pending.is_none())) {
                continue;
            }
            let line = pending.get_or_insert_with(|| Line {
                spice,
                text: String::new(),
                inline: None,
                primary: false,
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
                self.flat.translated |= !spice;
                line.text.push_str(part);
                continue;
            }
            line.text.push_str(text);
            let mut line = pending.take().unwrap();
            let (cmd, args) = line
                .text
                .split_once(char::is_whitespace)
                .unwrap_or((&line.text, ""));
            let args = args.trim();
            let at = |e| located(Some(&line.origin), e);
            let directive = cmd.to_ascii_lowercase();
            if let Some((_, start)) = control.as_ref().filter(|_| !cmd.starts_with('+')) {
                previous = None;
                if directive == ".endc" && args.is_empty() {
                    self.flat.control_blocks.push(*start..self.flat.lines.len());
                    control = None;
                } else if let Some(text) =
                    crate::cards::control_card(&directive, args, dir).map_err(at)?
                {
                    previous = Some(self.flat.lines.len());
                    self.flat.lines.push(Line { text, ..line });
                }
                continue;
            }
            if selection.boundary(cmd, args, &line.origin).map_err(at)? {
                previous = None;
                continue;
            }
            let language_header = cmd == "simulator" && selection.section.is_none();
            if !language_header && !selection.active() {
                continue;
            }
            if !conditions
                .select(if spice { &directive } else { "" }, || {
                    let expr = crate::expr::Expr::parse(args)?;
                    expr.constant_value()
                })
                .map_err(at)?
            {
                self.flat.translated = true;
                previous = None;
                continue;
            }
            if !spice {
                match branches
                    .select(
                        &line.text,
                        &line.origin,
                        &mut self.flat.conditions,
                        self.cells != 0,
                        &mut self.flat.lines,
                    )
                    .map_err(at)?
                {
                    None => {
                        self.flat.translated = true;
                        previous = None;
                        continue;
                    }
                    Some(text) if text != line.text => {
                        self.flat.translated = true;
                        line.text = text.to_owned();
                    }
                    _ => (),
                }
            }
            // Normalize the SPICE alias before caching structural defaults
            // or forwarding declarations to hierarchy and sweep processing.
            if spice && directive == ".params" {
                line.text.replace_range(..directive.len(), ".param");
                self.flat.translated = true;
            }
            let (cmd, args) = super::split(&line.text);
            if !spice && cmd == "inline" && super::split(args).0 == "subckt" {
                let words = fields(args).map_err(at)?;
                let name = words
                    .get(1)
                    .ok_or_else(|| at(error("missing inline subckt name")))?;
                line.inline = Some(name.to_string());
                line.text = args.into();
                self.flat.translated = true;
            }
            let (cmd, args) = super::split(&line.text);
            match cmd.to_ascii_lowercase().as_str() {
                "subckt" | ".subckt" => self.cells += 1,
                "ends" | ".ends" => self.cells = self.cells.saturating_sub(1),
                keyword
                    if self.cells == 0
                        && (super::is_parameters(&line.text)
                            || matches!(keyword, ".param" | ".temp" | ".option" | ".options")
                            || (!spice && super::split(args).0 == "options")
                            || cmd.starts_with('+')) =>
                {
                    self.flat.conditions.defaults = None
                }
                _ => (),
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
                    self.flat.translated |= !spice;
                    let index =
                        previous.ok_or_else(|| at(error("unexpected netlist continuation")))?;
                    self.flat.lines[index].text.push(' ');
                    self.flat.lines[index].text.push_str(line.text[1..].trim());
                }
                _ if spice && cmd.eq_ignore_ascii_case(".end") => break,
                _ if spice && directive == ".control" && args.is_empty() => {
                    self.flat.translated = true;
                    control = Some((line.origin, self.flat.lines.len()));
                    previous = None;
                }
                _ if spice && matches!(directive.as_str(), ".control" | ".endc") => {
                    return Err(at(error(format!("invalid {}", line.text))));
                }
                _ if (!spice && cmd == "include")
                    || (spice
                        && (cmd.eq_ignore_ascii_case(".include")
                            || cmd.eq_ignore_ascii_case(".inc"))) =>
                {
                    self.include(args, dir, spice, &line.origin).map_err(at)?;
                    previous = None;
                }
                _ if spice && cmd.eq_ignore_ascii_case("pre_osdi") => {
                    let path = dir.join(args.trim_matches(['\'', '"']));
                    self.flat.lines.push(Line {
                        text: format!("pre_osdi {}", path.display()),
                        ..line
                    });
                    previous = None;
                }
                _ => {
                    previous = Some(self.flat.lines.len());
                    self.flat.lines.push(line);
                }
            }
        }
        branches.finish(&mut self.flat.lines)?;
        if let Some((origin, _)) = control {
            return Err(error(format!("{origin}: unclosed .control")));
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

    fn include(&mut self, args: &str, dir: &Path, spice: bool, origin: &SourceLine) -> Result<()> {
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
        let owner = !self.in_section_include && !spice && section.is_some();
        let start = self.flat.lines.len();
        self.in_section_include |= owner;
        self.stack.push(key);
        self.read(&src, &path, path.parent().unwrap(), section, spice)?;
        self.stack.pop();
        if owner {
            self.in_section_include = false;
            self.flat.sections.push(Section {
                path,
                origin: origin.clone(),
                span: start..self.flat.lines.len(),
            });
        }
        Ok(())
    }
}

pub(super) fn read(
    src: &str,
    path: &Path,
    dir: &Path,
    inputs: &mut BTreeSet<PathBuf>,
) -> Result<Flat> {
    read_bound(src, path, dir, inputs, BTreeMap::new())
}

pub(super) fn read_bound(
    src: &str,
    path: &Path,
    dir: &Path,
    inputs: &mut BTreeSet<PathBuf>,
    bindings: BTreeMap<String, String>,
) -> Result<Flat> {
    let mut reader = Reader {
        inputs,
        stack: vec![(path.canonicalize().unwrap_or_else(|_| path.into()), None)],
        flat: Flat::default(),
        in_section_include: false,
        cells: 0,
    };
    reader.flat.conditions.bindings = bindings;
    reader.read(src, path, dir, None, false)?;
    Ok(reader.flat)
}

// Keep the ordinary hierarchy for pin binding, local parameters and mismatch
// draws. Only the device named after its inline master sheds a path component.
pub(super) fn inline_cells(lines: &mut [Line]) -> Result<()> {
    // Check each specialized body after branch selection. Mutually exclusive
    // primaries can share a name, but two active ones are still an error.
    if !lines.iter().any(|l| l.inline.is_some()) {
        return Ok(());
    }
    let mut scopes = Vec::new();
    for line in lines {
        let (cmd, _) = super::split(&line.text);
        match cmd.to_ascii_lowercase().as_str() {
            "subckt" | ".subckt" => scopes.push(
                line.inline
                    .as_ref()
                    .map(|name| (name.clone(), line.origin.clone(), false)),
            ),
            "ends" | ".ends" => {
                if let Some(Some((name, origin, false))) = scopes.pop() {
                    return Err(format!(
                        "{origin}: inline subckt {name} requires a primary instance named {name}"
                    )
                    .into());
                }
            }
            _ => {
                if let Some(Some((name, _, found))) = scopes.last_mut() {
                    if cmd.split('(').next() == Some(name.as_str()) {
                        if *found {
                            return Err(format!(
                                "{}: duplicate inline primary {name}",
                                line.origin
                            )
                            .into());
                        }
                        *found = true;
                        line.primary = true;
                    }
                }
            }
        }
    }
    Ok(())
}
