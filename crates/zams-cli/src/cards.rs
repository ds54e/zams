//! Expand file-relative SPICE includes and selected library sections.
use crate::Result;
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
};
use zams_solve::{SourceLine, SpiceLine};

#[derive(Default)]
pub struct Cards {
    pub rows: Option<crate::rows::RowAxis>,
    pub analysis: Option<String>,
    pub periodic_stb: bool,
    pub mismatch: crate::spectre::MatchCard,
    pub meter_native_lines: bool,
    pub waves: crate::spectre::pwl::Files,
    pub title: String,
    pub statistics: Option<std::sync::Arc<crate::spectre::statistics::Statistics>>,
    pub spectre: Vec<crate::spectre::Template>,
    pub lines: Vec<SpiceLine>,
    pub(crate) control_blocks: Vec<std::ops::Range<usize>>,
    pub control_runs: Vec<Vec<SpiceLine>>,
    pub has_control_output: bool,
    pub inputs: BTreeSet<PathBuf>,
}

// A control measurement reads the most recent transient plot. Keep ordinary
// dot cards and non-transient commands common to every run.
pub(crate) fn take_control_runs<T>(
    lines: &mut Vec<T>,
    blocks: &[std::ops::Range<usize>],
    text: impl Fn(&T) -> &str,
) -> Vec<Vec<T>> {
    let count = blocks
        .iter()
        .flat_map(|range| &lines[range.clone()])
        .filter(|l| split(text(l)).0 == ".tran")
        .count();
    if count < 2 {
        return Vec::new();
    }
    let mut runs = Vec::with_capacity(count);
    // Count across the whole deck, including separate control blocks.
    // Leave single-plot decks in their original lexical order.
    let mut indices = blocks.iter().cloned().flatten().peekable();
    for (i, line) in std::mem::take(lines).into_iter().enumerate() {
        if indices.next_if_eq(&i).is_none() {
            lines.push(line);
            continue;
        }
        let (cmd, args) = split(text(&line));
        if cmd == ".tran" {
            runs.push(vec![line]);
        } else if let Some(run) = runs.last_mut().filter(|_| {
            cmd == ".four"
                || matches!(cmd, ".meas" | ".measure") && split(args).0.eq_ignore_ascii_case("tran")
        }) {
            run.push(line);
        } else {
            lines.push(line);
        }
    }
    runs
}

fn file_arg(s: &str) -> Result<(&str, &str)> {
    let s = s.trim();
    if let Some(q @ ('\'' | '"')) = s.chars().next() {
        let (file, tail) = s[1..]
            .split_once(q)
            .ok_or("unterminated quoted file path")?;
        if !tail.is_empty() && !tail.starts_with(char::is_whitespace) {
            return Err("expected whitespace after quoted file argument".into());
        }
        Ok((file, tail.trim()))
    } else {
        Ok(split(s))
    }
}

// Foundry decks often annotate the corner selector and its .endl. Strip
// comments before classifying a .lib as a definition or an inclusion.
fn physical_card(raw: &str) -> &str {
    let raw = raw.trim();
    if !raw.contains([';', '$']) {
        return raw;
    }
    let cmd = split(raw).0;
    let file_card = is_include(cmd) || cmd.eq_ignore_ascii_case(".endl");
    let mut quote = None;
    for (i, c) in raw.char_indices() {
        if let Some(q) = quote {
            if c == q {
                quote = None;
            }
        } else if matches!(c, '\'' | '"') {
            quote = Some(c);
        } else if c == ';'
            || c == '$'
                && (i == 0 || raw[..i].ends_with(char::is_whitespace))
                // Preserve device parameters such as $mfactor and node names.
                && (file_card || raw[i + 1..].starts_with(char::is_whitespace) || i + 1 == raw.len())
        {
            return raw[..i].trim_end();
        }
    }
    raw
}

fn section_name(s: &str) -> Result<&str> {
    let (name, rest) = file_arg(s)?;
    if name.is_empty() || !rest.is_empty() {
        return Err(format!("invalid .lib section {s}").into());
    }
    Ok(name)
}
pub fn split(s: &str) -> (&str, &str) {
    let s = s.trim();
    s.split_once(char::is_whitespace)
        .map(|(a, b)| (a, b.trim_start()))
        .unwrap_or((s, ""))
}

// Strip comments on each physical .global line before folding continuations.
// A dollar within a node identifier is literal.
pub(crate) fn global_line<'a>(text: &'a str, previous: Option<&str>) -> &'a str {
    let card = if text.starts_with('+') {
        previous.unwrap_or("")
    } else {
        text
    };
    if !card
        .split_whitespace()
        .next()
        .is_some_and(|cmd| cmd.eq_ignore_ascii_case(".global"))
    {
        return text;
    }
    let end = text
        .char_indices()
        .find(|&(i, c)| c == ';' || c == '$' && text[..i].ends_with(char::is_whitespace));
    end.map_or(text, |(i, _)| text[..i].trim_end())
}

/// Translate analyses to ordinary cards. Output commands belong
/// to ngspice's UI. Never execute them or silently discard simulation edits.
pub(crate) fn control_card(cmd: &str, args: &str, dir: &Path) -> Result<Option<String>> {
    let text = match cmd {
        "op" | "dc" | "tf" | "xf" | "pz" | "tran" | "ac" | "sens" | "noise" | "stb" | "sp"
        | "hb" | "four" | "meas" | "measure" => format!(".{cmd} {args}"),
        "fourier" => format!(".four {args}"),
        "pre_osdi" => format!(
            "pre_osdi {}",
            dir.join(args.trim_matches(['\'', '"'])).display()
        ),
        "save" | "write" | "wrdata" | "plot" | "print" | "quit" | "run" | "echo" | "display"
        | "remzerovec" | "linearize" | "rusage" => return Ok(None),
        "set" if output_setting(args) => return Ok(None),
        _ => return Err(format!("unsupported .control command: {cmd} {args}").into()),
    };
    Ok(Some(text))
}

fn output_setting(args: &str) -> bool {
    let (key, value) = args.split_once('=').unwrap_or((args, ""));
    match key.trim().to_ascii_lowercase().as_str() {
        "numdgt" | "measdgt" => value.trim().parse::<u32>().is_ok(),
        "filetype" => matches!(
            value.trim().to_ascii_lowercase().as_str(),
            "ascii" | "binary"
        ),
        "wr_singlescale" | "wr_vecnames" | "noaskquit" | "appendwrite" => value.is_empty(),
        _ => false,
    }
}

/// Find a top-level scalar option and remove just its assignment from the card.
pub(crate) fn take_scalar_option<'a>(
    text: &'a str,
    key: &str,
) -> Result<(std::borrow::Cow<'a, str>, Option<&'a str>)> {
    let Some((before, value, after)) = scalar_option(text, key)? else {
        return Ok((text.into(), None));
    };
    let remaining = match (before.trim_end(), after.trim_start()) {
        ("", rest) | (rest, "") => rest.into(),
        (left, right) => format!("{left} {right}").into(),
    };
    Ok((remaining, Some(value)))
}

/// Return the original slices before, inside and after the scalar assignment.
pub(crate) fn scalar_option<'a>(
    text: &'a str,
    key: &str,
) -> Result<Option<(&'a str, &'a str, &'a str)>> {
    if !text.contains('=') {
        return Ok(None);
    }
    let fields = crate::front::tokens(text)?;
    let mut assignments = fields
        .windows(2)
        .enumerate()
        .filter(|(_, pair)| pair[0].eq_ignore_ascii_case(key) && pair[1] == "=");
    let Some((i, pair)) = assignments.next() else {
        return Ok(None);
    };
    if assignments.next().is_some() {
        return Err(format!("duplicate {key} assignment").into());
    }
    let value = *fields
        .get(i + 2)
        .ok_or_else(|| format!("missing {key} value"))?;
    let start = pair[0].as_ptr() as usize - text.as_ptr() as usize;
    let end = value.as_ptr() as usize - text.as_ptr() as usize + value.len();
    let after = &text[end..];
    // Splicing a dangling operator back into the law could silently change
    // its gain. Multi-field option expressions must be grouped.
    if let Some(next) = fields.get(i + 3) {
        // A signed positional gain can also follow an option: E/G have two
        // control pins before the gain, while M is parsed from the gain alone.
        let gain_started = if key.eq_ignore_ascii_case("TD") {
            i > 2
        } else {
            i > 0
        };
        if next.starts_with(['*', '/', '^', '=', '!', '<', '>', '&', '|', '?', ':'])
            || matches!(*next, "+" | "-")
            || (gain_started && next.starts_with(['+', '-']))
        {
            return Err(format!("group the {key} expression with braces").into());
        }
    }
    Ok(Some((&text[..start], value, after)))
}
pub fn is_include(cmd: &str) -> bool {
    [".include", ".inc", ".lib"]
        .iter()
        .any(|name| cmd.eq_ignore_ascii_case(name))
}
fn include_args(raw: &str) -> Result<(&str, Option<&str>)> {
    let (cmd, args) = split(raw);
    let cmd = cmd.to_ascii_lowercase();
    let (file, tail) = if cmd == ".lib" || args.starts_with(['\'', '"']) {
        file_arg(args)?
    } else {
        (args, "")
    };
    if file.is_empty() {
        return Err("empty include path".into());
    }
    let section = if cmd == ".lib" {
        Some(section_name(tail)?)
    } else if tail.is_empty() {
        None
    } else {
        return Err(format!("invalid {raw}").into());
    };
    Ok((file, section))
}
// Native SPICE source cards accept engineering scales such as 0m. Keep the
// scale and remove an explicit volt unit from a literal DC voltage.
pub(super) fn normalize_dc_voltage_unit(card: &mut String) -> bool {
    let text = card.trim_end();
    if !text.starts_with(['V', 'v']) || !text.ends_with(['V', 'v']) {
        return false;
    }
    let mut fields = text.split_whitespace().skip(3);
    let bias = fields.next().and_then(|v| {
        if v.eq_ignore_ascii_case("dc") {
            fields.next()
        } else {
            Some(v)
        }
    });
    let value = bias.and_then(|v| v.strip_suffix(['V', 'v']));
    if fields.next().is_none() && value.is_some_and(|v| crate::expr::scalar(v).is_ok()) {
        card.truncate(text.len() - 1);
        return true;
    }
    false
}

impl Cards {
    // Periodic STB selects the same cards and sweep rows as ordinary STB,
    // but shooting needs the transient drive rather than the DC bias.
    pub fn use_waveform(&self) -> bool {
        self.periodic_stb
            || matches!(
                self.analysis.as_deref(),
                None | Some("tran" | "hb" | "hbmatch" | "envlp")
            )
    }

    pub fn row_analysis(analysis: Option<&str>) -> Option<&str> {
        analysis.filter(|k| {
            matches!(
                *k,
                "hbmatch"
                    | "acmatch"
                    | "dc"
                    | "dcmatch"
                    | "tran"
                    | "ac"
                    | "stb"
                    | "sp"
                    | "noise"
                    | "xf"
            )
        })
    }

    /// Read a selected include in the directory of the physical card.
    pub fn included(line: &SpiceLine) -> Result<Self> {
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let mut cards = Self::default();
        let mut stack = vec![(origin.file.to_path_buf(), None)];
        cards.read_include(&line.text, origin, &mut stack)?;
        for line in &mut cards.lines {
            normalize_dc_voltage_unit(&mut line.text);
        }
        Ok(cards)
    }

    pub fn spice_lines(&self) -> Result<&[SpiceLine]> {
        if !self.spectre.is_empty() {
            return Err("this operation requires SPICE source cards".into());
        }
        Ok(&self.lines)
    }
    pub fn load(path: &Path) -> Result<Self> {
        Self::load_with_line_meters(path, false, None, false)
    }
    pub fn load_with_line_meters(
        path: &Path,
        meter_native_lines: bool,
        analysis: Option<&str>,
        periodic_stb: bool,
    ) -> Result<Self> {
        let mut cards = Self {
            analysis: analysis.map(str::to_owned),
            periodic_stb,
            meter_native_lines,
            ..Self::default()
        };
        let path = path
            .canonicalize()
            .map_err(|e| format!("{}: {e}", path.display()))?;
        cards.read(&path, None, &mut vec![])?;
        if analysis == Some("tran") && !cards.control_blocks.is_empty() {
            cards.control_runs =
                take_control_runs(&mut cards.lines, &cards.control_blocks, |l| &l.text);
            cards.has_control_output = cards.control_runs.iter().any(|run| run.len() > 1);
        }
        for line in &mut cards.lines {
            normalize_dc_voltage_unit(&mut line.text);
        }
        if cards.spectre.is_empty() && cards.rows.is_none() {
            let spice_analysis = analysis.map(|k| match k {
                "dcmatch" => "dc",
                "acmatch" => "ac",
                "hbmatch" => "hb",
                _ => k,
            });
            cards.rows = crate::rows::hspice(&mut cards.lines, Self::row_analysis(spice_analysis))?;
        }
        // A conditional can disable the instance that owns a source, even if
        // the file card itself is outside the lexical .if block.
        if !cards.has_deferred_cards() {
            for line in &mut cards.lines {
                cards.waves.bind(line, &mut cards.inputs)?;
            }
        }
        Ok(cards)
    }
    pub fn has_spice_draws(&self) -> bool {
        self.lines.iter().any(|line| {
            let (cmd, args) = split(&line.text);
            is_include(cmd) || crate::front::statistical_expression(args)
        })
    }
    pub fn has_deferred_cards(&self) -> bool {
        // The native parser collects globals from every definition and
        // replaces earlier definitions. Select the hierarchy first whenever
        // either would change the deck, including for reference runs.
        let mut scopes = vec![BTreeSet::new()];
        for line in &self.lines {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".if")
                || is_include(cmd)
                || (scopes.len() > 1 && cmd.eq_ignore_ascii_case(".global"))
            {
                return true;
            }
            if cmd.eq_ignore_ascii_case(".subckt") {
                if !scopes
                    .last_mut()
                    .unwrap()
                    .insert(split(args).0.to_ascii_lowercase())
                {
                    return true;
                }
                scopes.push(BTreeSet::new());
            } else if cmd.eq_ignore_ascii_case(".ends") && scopes.len() > 1 {
                scopes.pop();
            }
        }
        false
    }

    fn read_include(
        &mut self,
        raw: &str,
        origin: &SourceLine,
        stack: &mut Vec<(PathBuf, Option<String>)>,
    ) -> Result<()> {
        let (file, section) = include_args(raw).map_err(|e| format!("{origin}: {e}"))?;
        let mut path = origin.file.parent().unwrap().join(file);
        if section.is_some() && !path.try_exists()? {
            if let Some(installed) = crate::pdk::library(file)? {
                path = installed;
            }
        }
        let path = path
            .canonicalize()
            .map_err(|e| format!("{origin}: cannot open include {file}: {e}"))?;
        self.read(&path, section, stack)
    }

    fn read(
        &mut self,
        path: &Path,
        section: Option<&str>,
        stack: &mut Vec<(PathBuf, Option<String>)>,
    ) -> Result<()> {
        let key = (path.to_owned(), section.map(str::to_ascii_lowercase));
        if stack.contains(&key) {
            return Err(format!("cyclic include or .lib at {}", path.display()).into());
        }
        if stack.len() >= 128 {
            return Err(format!("include depth exceeds 128 at {}", path.display()).into());
        }
        let root = stack.is_empty();
        self.inputs.insert(path.to_owned());
        stack.push(key);
        // Some foundry libraries use Latin-1 in their comments.
        let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(&bytes);
        let src = match std::str::from_utf8(bytes) {
            Ok(utf8) => std::borrow::Cow::Borrowed(utf8),
            Err(_) => std::borrow::Cow::Owned(bytes.iter().copied().map(char::from).collect()),
        };
        let mut lines = src.lines().enumerate();
        if root {
            let header = crate::spectre::spice_alter_header(&src);
            if header.is_none()
                && crate::spectre::Template::read(&src, path, path.parent().unwrap(), self)?
            {
                stack.pop();
                return Ok(());
            }
            self.title = lines.nth(header.unwrap_or(0)).map_or("", |(_, s)| s).into();
        }
        let file: std::sync::Arc<Path> = path.into();
        let mut active = None::<String>;
        let mut found = false;
        let dir = path.parent().unwrap();
        let mut conditional_depth = 0usize;
        let mut subckt_depth = 0usize;
        let mut control = None;
        let mut previous = None::<usize>;
        let mut data = false;
        for (i, raw) in lines {
            let card = |text| SpiceLine {
                text,
                source: Some(SourceLine {
                    file: file.clone(),
                    line: i + 1,
                }),
            };
            let raw = physical_card(raw);
            if raw.is_empty() || raw.starts_with('*') {
                continue;
            }
            // The preceding card already belongs to the selected section.
            // Fold its continuations before allocating another command name.
            if !data && raw.starts_with('+') {
                if let Some(index) = previous {
                    let line = &mut self.lines[index].text;
                    let rest = global_line(raw, Some(line))[1..].trim();
                    line.push(' ');
                    line.push_str(rest);
                    continue;
                }
            }
            let raw = if data || split(raw).0.eq_ignore_ascii_case(".data") {
                raw.split('$').next().unwrap().trim_end()
            } else {
                raw
            };
            if raw.is_empty() {
                continue;
            }
            let raw = global_line(raw, previous.map(|i| self.lines[i].text.as_str()));
            let (command, args) = split(raw);
            let cmd = command.to_ascii_lowercase();
            if let Some((_, start)) = control {
                previous = None;
                if cmd == ".endc" && args.is_empty() {
                    if self.analysis.as_deref() == Some("tran") {
                        self.control_blocks.push(start..self.lines.len());
                    }
                    control = None;
                } else if let Some(text) = control_card(&cmd, args, dir)
                    .map_err(|e| format!("{}:{}: {e}", path.display(), i + 1))?
                {
                    previous = Some(self.lines.len());
                    self.lines.push(card(text));
                }
                continue;
            }
            if cmd == ".lib" && conditional_depth == 0 {
                let (file, tail) =
                    file_arg(args).map_err(|e| format!("{}:{}: {e}", path.display(), i + 1))?;
                if tail.is_empty() {
                    if active.is_some() || file.is_empty() {
                        return Err(
                            format!("{}:{}: invalid .lib section", path.display(), i + 1).into(),
                        );
                    }
                    active = Some(file.into());
                    if section.is_some_and(|s| s.eq_ignore_ascii_case(file)) {
                        if found {
                            return Err(format!(
                                "{}:{}: duplicate .lib section {file}",
                                path.display(),
                                i + 1
                            )
                            .into());
                        }
                        found = true;
                    }
                    previous = None;
                    continue;
                }
            }
            if cmd == ".endl" {
                let origin = format!("{}:{}", path.display(), i + 1);
                let name = active
                    .take()
                    .ok_or_else(|| format!("{origin}: unmatched .endl"))?;
                if !args.is_empty()
                    && !section_name(args)
                        .map_err(|e| format!("{origin}: {e}"))?
                        .eq_ignore_ascii_case(&name)
                {
                    return Err(format!("{origin}: .endl {args} does not match {name}").into());
                }
                previous = None;
                continue;
            }
            if !match (&active, section) {
                (None, None) => true,
                (Some(a), Some(b)) => a.eq_ignore_ascii_case(b),
                _ => false,
            } {
                continue;
            }
            if data && cmd != ".enddata" {
                self.lines
                    .push(card(raw.strip_prefix('+').unwrap_or(raw).trim().into()));
                continue;
            }
            data = cmd == ".data";
            if let Some(rest) = raw.strip_prefix('+') {
                let index: usize = previous.ok_or("unexpected continuation")?;
                self.lines[index].text.push(' ');
                self.lines[index].text.push_str(rest.trim());
                continue;
            }
            previous = None;
            match cmd.as_str() {
                ".subckt" => subckt_depth += 1,
                ".ends" => subckt_depth = subckt_depth.saturating_sub(1),
                ".if" => conditional_depth += 1,
                ".endif" => conditional_depth = conditional_depth.saturating_sub(1),
                _ => (),
            }
            match cmd.as_str() {
                ".control" if args.is_empty() => control = Some((i + 1, self.lines.len())),
                ".control" | ".endc" => {
                    return Err(format!("{}:{}: invalid {raw}", path.display(), i + 1).into())
                }
                "pre_osdi" => self.lines.push(card(format!(
                    "pre_osdi {}",
                    dir.join(args.trim_matches(['\'', '"'])).display()
                ))),
                ".end" => break,
                ".include" | ".inc" | ".lib" => {
                    if conditional_depth > 0 || subckt_depth > 0 {
                        previous = Some(self.lines.len());
                        self.lines.push(card(raw.into()));
                        continue;
                    }
                    let origin = SourceLine {
                        file: file.clone(),
                        line: i + 1,
                    };
                    self.read_include(raw, &origin, stack)?;
                }
                _ => {
                    previous = Some(self.lines.len());
                    // Foundry files use both spellings for parameter declarations.
                    self.lines.push(card(if cmd == ".params" {
                        format!(".param {args}")
                    } else {
                        raw.into()
                    }));
                }
            }
        }
        if let Some((line, _)) = control {
            return Err(format!("{}:{line}: unclosed .control", path.display()).into());
        }
        if active.is_some() {
            return Err(format!("unclosed .lib section in {}", path.display()).into());
        }
        if let Some(name) = section {
            if !found {
                return Err(format!("missing .lib section {name} in {}", path.display()).into());
            }
        }
        stack.pop();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::take_scalar_option;

    #[test]
    fn scalar_options_keep_grouped_values_and_neighboring_assignments() {
        let law = "TABLE {v(td)} = (0,0) (1,2)";
        let tail = format!("{law} tD = {{lag + 3p}} interp=pchip");
        let (rest, td) = take_scalar_option(&tail, "TD").unwrap();
        assert_eq!(td, Some("{lag + 3p}"));
        assert!(rest
            .split_whitespace()
            .eq(format!("{law} interp=pchip").split_whitespace()));
        let (gain, _) = take_scalar_option("a b TD=1p -2", "TD").unwrap();
        assert_eq!(gain, "a b -2");
        assert!(take_scalar_option("a b 2 TD=1p m=2 td=3p", "TD").is_err());
        assert!(take_scalar_option("a b 2 TD=", "TD").is_err());
    }
}
