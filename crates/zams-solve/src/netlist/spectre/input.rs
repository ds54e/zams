//! File-relative includes and section selection, before declaration lookup.
use super::{error, fields, located, Result, SourceLine};
use std::{
    borrow::Cow,
    collections::BTreeSet,
    path::{Path, PathBuf},
    sync::Arc,
};

pub(super) struct Line {
    pub spice: bool,
    pub text: String,
    pub origin: SourceLine,
}

impl super::SpiceTemplate {
    /// Decode a complete statement after folding real '+' continuations.
    /// Check the leading sign while the original spelling is still available.
    pub fn decode_spectre_statement(line: &mut String, origin: &SourceLine) -> Result<bool> {
        if line.starts_with('-') {
            if let Some((name, rest)) = line.split_once(char::is_whitespace) {
                if rest.trim_start().starts_with('(') {
                    return Err(error(format!(
                        "{origin}: unsupported Spectre instance name {name}"
                    )));
                }
            }
        }
        Ok(Self::unescape_spectre_names(line))
    }

    /// Decode name escapes and numeric micro scales on a joined Spectre card.
    /// Preserve literal dots in terminal names until the hierarchy distinguishes
    /// ports from local paths.
    pub fn unescape_spectre_names(line: &mut String) -> bool {
        // Both readers may lower source and analysis expressions before
        // elaboration. Leave malformed values for their located diagnostics.
        let mut changed = false;
        if !line.is_ascii() {
            if let Some((head, values)) = line.split_once('=') {
                if let Ok(Cow::Owned(text)) = Self::normalize_micro_suffixes(values) {
                    line.replace_range(head.len() + 1.., &text);
                    changed = true;
                }
            }
        }
        if !line.contains('\\') {
            return changed;
        }
        let command = line.split_whitespace().next().unwrap_or_default();
        let save = command == "save";
        let instance_end = line.len() - line.trim_start().len() + command.len();
        let mut chars = line.char_indices();
        let mut out = String::new();
        let mut start = 0;
        while let Some((i, c)) = chars.next() {
            match c {
                '=' | '"' | '\'' => break,
                '\\' => {
                    let Some((j, escaped)) = chars.next() else {
                        break;
                    };
                    if "<>[]+-".contains(escaped) || (escaped == '.' && (save || i < instance_end))
                    {
                        out.push_str(&line[start..i]);
                        if save && escaped == '.' {
                            out.push_str("%2e");
                        } else {
                            out.push(escaped);
                        }
                        start = j + 1;
                    }
                }
                _ => {}
            }
        }
        if start == 0 {
            return changed;
        }
        out.push_str(&line[start..]);
        *line = out;
        true
    }

    /// Strip Spectre comments on a physical line. Both readers keep the
    /// opening line of a block comment separately for each included file.
    pub fn spectre_line<'a>(raw: &'a str, block: &mut Option<usize>, line: usize) -> Cow<'a, str> {
        let mut text = raw.trim();
        let mut joined = String::new();
        loop {
            if block.is_some() {
                let Some((_, tail)) = text.split_once("*/") else {
                    text = "";
                    break;
                };
                *block = None;
                text = tail.trim_start();
            }
            let mut quote = None;
            let mut chars = text.char_indices();
            while let Some((i, c)) = chars.next() {
                if quote.is_some() && c == '\\' {
                    chars.next();
                } else if quote == Some(c) {
                    quote = None;
                } else if quote.is_none() {
                    if matches!(c, '"' | '\'') {
                        quote = Some(c);
                    } else if text[i..].starts_with("//") {
                        text = text[..i].trim_end();
                        break;
                    } else if text[i..].starts_with("/*") {
                        *block = Some(line);
                        let prefix = text[..i].trim_end();
                        if !prefix.is_empty() {
                            if !joined.is_empty() {
                                joined.push(' ');
                            }
                            joined.push_str(prefix);
                        }
                        text = &text[i + 2..];
                        break;
                    }
                }
            }
            if block.is_none() {
                break;
            }
        }
        if joined.is_empty() {
            Cow::Borrowed(text)
        } else {
            if !text.is_empty() {
                joined.push(' ');
                joined.push_str(text);
            }
            Cow::Owned(joined)
        }
    }

    /// Return the first non-comment line and its zero-based physical index.
    pub fn spectre_header(src: &str) -> Option<(usize, Cow<'_, str>)> {
        let mut block = None;
        src.trim_start_matches('\u{feff}')
            .lines()
            .enumerate()
            .find_map(|(i, raw)| {
                if block.is_none() && raw.trim_start().starts_with('*') {
                    return None;
                }
                let text = Self::spectre_line(raw, &mut block, i + 1);
                (!text.is_empty() && !text.starts_with('*')).then_some((i, text))
            })
    }
}

// A front end adding an AC clause may have wrapped each whitespace
// fragment of the vector in braces, including commas and operators.
// Reassemble those fragments before checking balanced parentheses.
fn fold_pwl_fragments(text: &mut String) {
    if !text.starts_with(['v', 'V', 'i', 'I']) {
        return;
    }
    let Some(start) = text
        .as_bytes()
        .windows(5)
        .position(|s| s.eq_ignore_ascii_case(b"pwl({"))
        .map(|i| i + 4)
    else {
        return;
    };
    let Some(end) = text[start..].find("})").map(|i| start + i + 1) else {
        return;
    };
    let vector = &text[start..end];
    let Some(parts) = vector
        .split_whitespace()
        .map(|s| s.strip_prefix('{')?.strip_suffix('}'))
        .collect::<Option<Vec<_>>>()
    else {
        return;
    };
    if parts
        .iter()
        .any(|s| s.contains(',') || s.ends_with(['+', '-', '*', '/']))
    {
        text.replace_range(start..end, &parts.join(" "));
    }
}

pub(super) fn detected(src: &str, path: &Path) -> bool {
    path.extension()
        .is_some_and(|s| s.eq_ignore_ascii_case("scs"))
        || super::SpiceTemplate::spectre_header(src).is_some_and(|(_, s)| {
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
    first_section: Option<String>,
    spice_section: bool,
    library: Option<(String, SourceLine)>,
    found: bool,
}

impl Selection<'_> {
    fn active(&self) -> bool {
        match (&self.section, self.wanted) {
            (Some((name, _)), Some(wanted)) if self.spice_section => {
                name.eq_ignore_ascii_case(wanted)
            }
            (section, wanted) => section.as_ref().map(|(s, _)| s.as_str()) == wanted,
        }
    }

    fn boundary(
        &mut self,
        cmd: &str,
        args: &str,
        origin: &SourceLine,
        spice: bool,
    ) -> Result<bool> {
        match cmd {
            _ if spice && cmd.eq_ignore_ascii_case(".lib") => {
                let words = fields(args)?;
                let [name] = words.as_slice() else {
                    // A second operand requests a section from another file.
                    return Ok(false);
                };
                if self.section.is_some() {
                    return Err(error("nested .lib section"));
                }
                self.spice_section = true;
                self.section = Some((name.trim_matches(['\'', '"']).into(), origin.clone()));
                if self.active() && std::mem::replace(&mut self.found, true) {
                    return Err(error(format!("duplicate .lib section {name}")));
                }
            }
            _ if cmd.eq_ignore_ascii_case(".endl") => {
                let Some((name, opening)) = self.section.take().filter(|_| self.spice_section)
                else {
                    return Err(error("unmatched .endl"));
                };
                if !args.is_empty() {
                    let label = args.trim_matches(['\'', '"']);
                    if !label.eq_ignore_ascii_case(&name) || fields(args)?.len() != 1 {
                        return Err(error(format!(
                            ".endl {args} does not match .lib {name} opened at {opening}"
                        )));
                    }
                }
                self.spice_section = false;
            }
            "library" | "section" => {
                if args.split_whitespace().count() != 1 || self.section.is_some() {
                    return Err(error(format!("invalid {cmd} {args}")));
                }
                if cmd == "section" {
                    self.first_section.get_or_insert_with(|| args.into());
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

fn missing_selector(path: &Path, name: &str) -> crate::api::AmsError {
    error(format!(
        "{} contains only named sections, select a section with section={name}",
        path.display()
    ))
}

impl super::SpiceTemplate {
    /// Check a plain SPICE .include of a Spectre corner file. Leave other
    /// syntax and nested includes to the calling SPICE reader.
    pub fn check_spectre_include(src: &str, path: &Path) -> Result<()> {
        if src.contains("section") {
            let dir = path.parent().unwrap_or(Path::new("."));
            if let Ok(Some(name)) = Reader::default().read(src, path, dir, None, true) {
                return Err(missing_selector(path, &name));
            }
        }
        Ok(())
    }
}

#[derive(Default)]
struct Reader<'a> {
    inputs: Option<&'a mut BTreeSet<PathBuf>>,
    stack: Vec<(PathBuf, Option<String>)>,
    lines: Vec<Line>,
}

impl Reader<'_> {
    // Return the first unselected section only when the file contains
    // nothing else. The caller knows whether this file is an include.
    fn read(
        &mut self,
        src: &str,
        path: &Path,
        dir: &Path,
        section: Option<&str>,
        mut spice: bool,
    ) -> Result<Option<String>> {
        let mut previous = None::<usize>;
        let mut control = None;
        let file: Arc<Path> = path.into();
        let mut selection = Selection {
            wanted: section,
            ..Default::default()
        };
        let mut has_content = false;
        let mut conditions = crate::SpiceConditions::default();
        let mut pending = None::<Line>;
        let mut comments = crate::SpiceComments::default();
        let mut block = None;
        let mut lines = src
            .trim_start_matches('\u{feff}')
            .lines()
            .enumerate()
            .peekable();
        while let Some((i, raw)) = lines.next() {
            if block.is_none() && pending.is_none() && raw.trim_start().starts_with('*') {
                continue;
            }
            let native;
            let text = if spice && block.is_none() {
                let raw = comments.card(raw, pending.is_some());
                if raw.split_whitespace().next() == Some("simulator") {
                    native = super::SpiceTemplate::spectre_line(raw, &mut block, i + 1);
                    native.as_ref()
                } else {
                    raw
                }
            } else {
                native = super::SpiceTemplate::spectre_line(raw, &mut block, i + 1);
                native.as_ref()
            };
            // After a Spectre backslash, '*' can multiply the preceding term.
            if text.is_empty() || (text.starts_with('*') && (spice || pending.is_none())) {
                continue;
            }
            let line = pending.get_or_insert_with(|| Line {
                spice,
                text: String::new(),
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
            // Includes are executed immediately, before a normal leading '+'
            // could attach the section selector to the preceding statement.
            let cmd = line.text.split_whitespace().next().unwrap_or_default();
            if spice
                && (super::SpiceTemplate::is_include(cmd, "")
                    || cmd.eq_ignore_ascii_case("include")
                    || cmd.eq_ignore_ascii_case("pre_osdi"))
            {
                while let Some(&(_, raw)) = lines.peek() {
                    let mut next = comments;
                    let part = next.card(raw, false);
                    if let Some(rest) = part.strip_prefix('+') {
                        line.text.push(' ');
                        line.text.push_str(rest.trim());
                    } else if !part.is_empty() && !part.starts_with('*') {
                        break;
                    }
                    comments = next;
                    lines.next();
                    if line.text.ends_with('\\') {
                        break;
                    }
                }
                if line.text.ends_with('\\') {
                    line.text.pop();
                    continue;
                }
                line.text
                    .truncate(crate::SpiceComments::finish(&line.text).len());
            } else if !spice && cmd == "include" {
                while let Some((j, raw)) =
                    lines.next_if(|(_, s)| block.is_none() && s.trim_start().starts_with('+'))
                {
                    let part = super::SpiceTemplate::spectre_line(raw, &mut block, j + 1);
                    line.text.push(' ');
                    line.text.push_str(part[1..].trim());
                }
                if line.text.ends_with('\\') {
                    line.text.pop();
                    continue;
                }
            }
            let line = pending.take().unwrap();
            let (cmd, args) = line
                .text
                .split_once(char::is_whitespace)
                .unwrap_or((&line.text, ""));
            let args = args.trim();
            let at = |e| located(Some(&line.origin), e);
            if selection
                .boundary(cmd, args, &line.origin, spice)
                .map_err(at)?
            {
                previous = None;
                continue;
            }
            let language_header = cmd == "simulator" && selection.section.is_none();
            if !language_header && !selection.active() {
                continue;
            }
            // Includes and control blocks count even if they emit no lines.
            has_content |= !(language_header || spice && cmd.eq_ignore_ascii_case(".end"));
            let directive = cmd.to_ascii_lowercase();
            if !conditions
                .select(if spice { &directive } else { "" }, || {
                    super::super::expr::value(args, &Default::default())
                })
                .map_err(at)?
            {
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
                    let index =
                        previous.ok_or_else(|| at(error("unexpected netlist continuation")))?;
                    self.lines[index].text.push(' ');
                    self.lines[index].text.push_str(line.text[1..].trim());
                }
                _ if spice && cmd.eq_ignore_ascii_case(".end") => break,
                _ if spice && cmd.eq_ignore_ascii_case(".control") => {
                    if control.replace(line.origin.clone()).is_some() {
                        return Err(at(error("nested .control")));
                    }
                    previous = None;
                }
                _ if spice && super::SpiceTemplate::is_control_end(cmd) => {
                    if control.take().is_none() {
                        return Err(at(error(format!("unmatched {cmd}"))));
                    }
                    previous = None;
                }
                _ if spice && control.is_some() && directive != "pre_osdi" => {
                    if let Some(name) = super::super::hierarchy::control_analysis(&directive) {
                        previous = Some(self.lines.len());
                        self.lines.push(Line {
                            text: format!("{name} {args}"),
                            ..line
                        });
                    } else {
                        previous = None;
                    }
                }
                _ if (!spice && cmd == "include")
                    || (spice && super::SpiceTemplate::is_include(cmd, args)) =>
                {
                    self.include(cmd, args, dir, spice).map_err(at)?;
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
        if let Some(start) = block {
            return Err(error(format!(
                "{}:{start}: unclosed block comment",
                path.display()
            )));
        }
        conditions
            .finish()
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        if let Some(line) = pending {
            return Err(error(format!("{}: dangling continuation", line.origin)));
        }
        if let Some(origin) = control {
            return Err(error(format!("{origin}: unclosed .control")));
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
        } else if !has_content {
            return Ok(selection.first_section);
        }
        Ok(None)
    }

    fn include(&mut self, cmd: &str, args: &str, dir: &Path, spice: bool) -> Result<()> {
        let inputs = self
            .inputs
            .as_mut()
            .ok_or_else(|| error("includes are not allowed in an inline deck"))?;
        let words = fields(args)?;
        let (file, section) = match words.as_slice() {
            [file, name] if cmd.eq_ignore_ascii_case(".lib") => (file, Some(*name)),
            _ if cmd.eq_ignore_ascii_case(".lib") => {
                return Err(error("expected .lib file section"))
            }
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
        let path = zams_api::clean_canonicalize(&path)
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        let section = section.map(|s| {
            if cmd.eq_ignore_ascii_case(".lib") {
                s.to_ascii_lowercase()
            } else {
                s.to_owned()
            }
        });
        let key = (path.clone(), section.clone());
        if self.stack.contains(&key) {
            return Err(error(format!("cyclic include {}", path.display())));
        }
        if self.stack.len() >= 128 {
            return Err(error(format!(
                "include depth exceeds 128 at {}",
                path.display()
            )));
        }
        let src = std::fs::read_to_string(&path)
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        inputs.insert(path.clone());
        self.stack.push(key);
        let unselected = self.read(
            &src,
            &path,
            path.parent().unwrap(),
            section.as_deref(),
            spice,
        )?;
        self.stack.pop();
        if let Some(name) = unselected {
            return Err(missing_selector(&path, &name));
        }
        Ok(())
    }
}

pub(super) fn read(
    src: &str,
    path: &Path,
    dir: &Path,
    inputs: Option<&mut BTreeSet<PathBuf>>,
) -> Result<Vec<Line>> {
    let mut reader = Reader {
        stack: if inputs.is_some() {
            vec![(
                zams_api::clean_canonicalize(path).unwrap_or_else(|_| path.into()),
                None,
            )]
        } else {
            Vec::new()
        },
        inputs,
        lines: Vec::new(),
    };
    reader.read(src, path, dir, None, false)?;
    for line in &mut reader.lines {
        if line.spice {
            fold_pwl_fragments(&mut line.text);
        } else {
            super::SpiceTemplate::decode_spectre_statement(&mut line.text, &line.origin)?;
        }
    }
    Ok(reader.lines)
}

#[test]
fn section_only_includes_require_a_selector() -> Result<()> {
    use super::SpiceTemplate;
    use std::fs;

    let dir = std::env::temp_dir().join(format!("zams-sections-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let corners = dir.join("corners.scs");
    let load = |header: &str, include: &str| {
        let deck = dir.join("deck.sp");
        fs::write(&deck, format!("{header}\n{include}")).unwrap();
        SpiceTemplate::from_file(deck)
    };
    let section = "section tt\nparameters rr=1k\nendsection tt";
    let bare = r#"include "corners.scs""#;
    let selected = r#"include "corners.scs" section=tt"#;
    for text in [
        section.to_owned(),
        format!("simulator lang=spectre\nlibrary l\n{section}\nendlibrary l"),
    ] {
        fs::write(&corners, text).unwrap();
        SpiceTemplate::from_file(&corners)?;
        for (header, include) in [
            ("simulator lang=spectre", bare),
            ("simulator lang=spice", r#".include "corners.scs""#),
            ("SPICE", r#".include "corners.scs""#),
        ] {
            let err = load(header, include).err().unwrap().to_string();
            assert!(
                err.contains("deck.sp:2") && err.contains("corners.scs"),
                "{err}"
            );
            assert!(
                err.contains("contains only named sections") && err.contains("section=tt"),
                "{err}"
            );
        }
        let deck = load("simulator lang=spectre", selected)?.point(0)?;
        assert_eq!(deck.parameters["rr"], 1000.);
    }
    fs::write(&corners, format!("parameters rr=3k\n{section}")).unwrap();
    let deck = load("simulator lang=spectre", bare)?.point(0)?;
    assert_eq!(deck.parameters["rr"], 3000.);
    fs::write(&corners, "// no sections").unwrap();
    load("simulator lang=spectre", bare)?;
    fs::remove_dir_all(dir).unwrap();
    Ok(())
}

#[test]
fn spice_section_boundaries_check_the_opening_label_and_location() -> Result<()> {
    let select = |src: &str| {
        Reader {
            inputs: None,
            stack: Vec::new(),
            lines: Vec::new(),
        }
        .read(
            src,
            Path::new("corners.lib"),
            Path::new(""),
            Some("tt"),
            true,
        )
    };
    for label in ["", "TT", "'tt'", "\"Tt\""] {
        select(&format!(".lib 'Tt'\n.endl {label} $ end"))?;
    }
    for (src, diagnostic) in [
        (
            ".lib tt\n.endl ff",
            "2: .endl ff does not match .lib tt opened at corners.lib:1",
        ),
        (
            ".lib tt\n.endl tt extra",
            "2: .endl tt extra does not match .lib tt",
        ),
        (".lib tt\n.lib ff", "2: nested .lib section"),
        (".lib tt\n.endl\n.lib TT", "3: duplicate .lib section TT"),
        (".endl tt", "1: unmatched .endl"),
        (".lib tt", "1: unclosed tt"),
    ] {
        let err = select(src).unwrap_err().to_string();
        assert!(err.contains(&format!("corners.lib:{diagnostic}")), "{err}");
    }
    Ok(())
}
