//! Read logical cards before expanding instances, so declarations may follow use.
use super::expr::{resolve, value, Definitions, ScopedValues};
use super::{
    ac_phasor, ac_polar, error, split_ac, AcScale, AcSweep, BTreeMap, DcSweep, ModelCard, Path,
    PathBuf, Result, SourceLine, SpiceComments, SpiceDeck, SpiceElement, SpiceLine,
};
use crate::circuit::SourceMultiplier;
use crate::expr::{references_name, references_parameter};
use std::collections::{BTreeSet, HashMap};
use std::rc::Rc;
use std::sync::Arc;

mod bins;
pub(super) use bins::base_name as bin_base;
mod expansion;
mod model_pool;
use bins::{Bin, BinFamily};
use expansion::{Compiler, Paths};
pub(super) use expansion::{ElementView, Expansion};
pub(super) use model_pool::compact_model;
use model_pool::ModelPool;

// Reading and dropping nested definitions uses the worker stack. Instance
// expansion uses a heap stack and can accommodate longer chains of flat cells.
// Neither limit counts the top-level deck.
const MAX_INCLUDE_DEPTH: usize = 128;
// Tiny cells benefit from a single heterogeneous template.
const PACK_THRESHOLD: usize = 256;
const MAX_DEFINITION_DEPTH: usize = 64;
const MAX_EXPANSION_DEPTH: usize = 256;
// Depth alone does not bound a flattened deck: a few hundred bytes of
// binary fanout reach 2^30 leaves. Budget the total work instead. The
// element cap sits well above flat multi-million element PEX decks, and the
// call cap above transistor-level designs with wrapped PDK devices.
const MAX_SUBCIRCUIT_CALLS: usize = 1 << 20;
const MAX_FLAT_ELEMENTS: usize = 1 << 26;

#[derive(Default)]
struct Block {
    instances: BTreeMap<Arc<str>, usize>,
    reusable: bool,
    nominal_only: bool,
    globals: Vec<String>,
    // A selected operating card, unlike a local .param temper, also
    // supplies the physical temperature of devices in this instance.
    temperature: Option<(String, Option<SourceLine>)>,
    scalar_temperature: bool,
    local_tnom: Option<(String, Option<SourceLine>)>,
    geometry_scale: Option<(String, Option<SourceLine>)>,
    wnflag: Option<(String, Option<SourceLine>)>,
    ports: Arc<BTreeMap<String, usize>>,
    params: Definitions,
    origins: BTreeMap<String, SourceLine>,
    children: BTreeMap<String, Block>,
    models: Vec<model_pool::Declaration>,
    cards: Vec<Card>,
}

impl Block {
    // Propagate private state through X calls, including forward references
    // and calls to lexical siblings. Do not validate unused definitions here.
    // The block tree is stationary during this pass. The work list follows
    // call edges without recursion, even for cyclic or very deep input.
    fn exclude_private_callees(&mut self) {
        let mut callers = HashMap::<_, Vec<_>>::new();
        let mut private = Vec::new();
        let mut nominal = Vec::new();
        let mut pending = vec![vec![&*self]];
        while let Some(lexical) = pending.pop() {
            for body in lexical.last().unwrap().children.values() {
                let id = std::ptr::from_ref(body);
                let mut path = lexical.clone();
                path.push(body);
                if body.nominal_only {
                    nominal.push(id);
                }
                if !body.reusable {
                    private.push(id);
                } else if !body.instances.is_empty() {
                    for card in &body.cards {
                        if card.kind.unwrap_or(card.cmd.as_bytes()[0]) != b'x' {
                            continue;
                        }
                        let target = reusable_callee(&card.args)
                            .and_then(|sub| find_subcircuit(path.iter().copied(), &sub));
                        if let Some((_, child)) = target {
                            callers
                                .entry(std::ptr::from_ref(child))
                                .or_default()
                                .push(id);
                        } else {
                            private.push(id);
                            break;
                        }
                    }
                }
                if !body.children.is_empty() {
                    pending.push(path);
                }
            }
        }
        let propagate = |mut pending: Vec<_>| {
            let mut seen = BTreeSet::new();
            while let Some(id) = pending.pop() {
                if seen.insert(id) {
                    if let Some(parents) = callers.get(&id) {
                        pending.extend(parents);
                    }
                }
            }
            seen
        };
        let excluded = propagate(private);
        let conditional = propagate(nominal);
        let mut blocks = vec![self];
        while let Some(body) = blocks.pop() {
            let id = std::ptr::from_ref(body);
            body.nominal_only = conditional.contains(&id);
            if excluded.contains(&id) {
                body.reusable = false;
            }
            blocks.extend(body.children.values_mut());
        }
    }

    // A later instance can declare a global used by an earlier sibling.
    // Follow lexical bindings before flattening, visiting each definition
    // once even when many instances share it or the hierarchy has a cycle.
    fn collect_globals(&self, globals: &mut BTreeSet<String>) -> Result<()> {
        let mut seen = BTreeSet::new();
        let mut pending = vec![vec![self]];
        while let Some(lexical) = pending.pop() {
            let body = lexical.last().unwrap();
            globals.extend(body.globals.iter().cloned());
            for card in &body.cards {
                if card.kind.unwrap_or(card.cmd.as_bytes()[0]) != b'x' {
                    continue;
                }
                let at = |e| super::located(card.source.as_ref(), e);
                let words = fields_with_pins(&card.args, 0..usize::MAX).map_err(at)?;
                let (names, _) = header(&words).map_err(at)?;
                let sub = names
                    .last()
                    .ok_or_else(|| at(error("missing subcircuit name")))?;
                if let Some((frame, child)) = find_subcircuit(lexical.iter().copied(), sub) {
                    if seen.insert(std::ptr::from_ref(child)) {
                        let mut scope = lexical[..=frame].to_vec();
                        scope.push(child);
                        pending.push(scope);
                    }
                }
            }
        }
        Ok(())
    }

    fn reads_free_parameter(&self, name: &str) -> bool {
        !self.params.contains_key(name)
            && (self.reads_argument(name)
                || self
                    .children
                    .values()
                    .any(|child| child.reads_free_parameter(name)))
    }

    fn step_element(&self, name: &str) -> Result<bool> {
        if !name.starts_with(['r', 'c', 'l', 'v', 'i']) {
            return Ok(false);
        }
        for card in &self.cards {
            if !card
                .rc
                .as_ref()
                .map_or_else(|| card.cmd == name, |rc| rc.contains(name))
            {
                continue;
            }
            let kind = card.kind.unwrap_or(card.cmd.as_bytes()[0]);
            if matches!(kind, b'v' | b'i') {
                return Ok(true);
            }
            if matches!(kind, b'r' | b'c' | b'l') {
                if !self.params.contains_key(name) {
                    return Ok(true);
                }
                // Packed passives have literal values. For other passives,
                // CL out 0 {ceff} with ceff={cl/2} still sweeps cl.
                if card.rc.is_none() {
                    let fields = fields_with_pins(&card.args, 0..2)?;
                    let (args, _) = instance_fields(kind, &fields)?;
                    if args
                        .get(2..)
                        .is_some_and(|rhs| references_parameter(&rhs.join(" "), name, &self.params))
                    {
                        return Ok(false);
                    }
                }
                // A reference elsewhere (including another .param) makes
                // choosing the literal element silently freeze that use.
                if self.reads_argument(name) {
                    return Err(error(format!(
                        "ambiguous .step target {name}: both a passive and a parameter used elsewhere. Use .step param {name} to sweep the parameter"
                    )));
                }
                return Ok(true);
            }
        }
        Ok(false)
    }

    // Check this body only. A free argument is inherited by instantiated
    // descendants, never by an unused subcircuit definition.
    fn reads_argument(&self, name: &str) -> bool {
        self.params.values().any(|rhs| references_name(rhs, name))
            || self.models.iter().any(|model| model.reads_argument(name))
            || self.cards.iter().any(|card| {
                if card.rc.is_some() {
                    return false; // packed runs contain literals only
                }
                let mut args = card.args.as_str();
                match card.kind.unwrap_or(card.cmd.as_bytes()[0]) {
                    b'x' => args = args.split_once('=').map_or("", |(_, rhs)| rhs),
                    b'r' | b'l' | b'c' | b'i' | b'v' => {
                        for _ in 0..2 {
                            args = args
                                .trim_start()
                                .split_once(char::is_whitespace)
                                .map_or("", |(_, rest)| rest);
                        }
                    }
                    _ => (),
                }
                references_name(args, name)
            })
    }
}

#[derive(Default)]
pub(super) struct Card {
    pub(super) rc: Option<Arc<expansion::RcColumns>>,
    // Spectre selects device kind by master, independently of the instance name.
    pub(super) kind: Option<u8>,
    pub(super) cmd: String,
    pub(super) args: String,
    pub(super) source: Option<SourceLine>,
}

// Whole-line comments and blank lines do not break a '+' continuation.
pub(super) fn ignored(line: &str) -> bool {
    line.is_empty() || line.starts_with(['*', ';', '$']) || line.starts_with("//")
}

// A source snapshot can lend every single-line card to the hierarchy
// reader. Only continuations need a scratch string. Cloning the cursor for
// .lib selection retains neither the skipped nor the selected card texts.
fn logical_lines<'a>(
    src: &'a str,
    path: &Path,
    title: bool,
) -> Result<impl Iterator<Item = (std::borrow::Cow<'a, str>, Option<SourceLine>)> + Clone> {
    let file: Arc<Path> = path.into();
    let mut comments = SpiceComments::default();
    let mut lines = src
        .lines()
        .enumerate()
        .skip(usize::from(title))
        .filter_map(move |(i, raw)| {
            let line = comments.card(raw, false);
            (!line.is_empty() && !line.starts_with('*')).then_some((i + 1, line))
        })
        .peekable();
    if lines.peek().is_some_and(|(_, line)| line.starts_with('+')) {
        return Err(error("unexpected continuation"));
    }
    Ok(std::iter::from_fn(move || {
        let (line, raw) = lines.next()?;
        let mut text = std::borrow::Cow::Borrowed(raw);
        while let Some((_, rest)) = lines.next_if(|(_, next)| next.starts_with('+')) {
            let buffer = text.to_mut();
            buffer.push(' ');
            buffer.push_str(&rest[1..]);
        }
        let end = SpiceComments::finish(&text).len();
        if end < text.len() {
            text.to_mut().truncate(end);
        }
        Some((
            text,
            Some(SourceLine {
                file: file.clone(),
                line,
            }),
        ))
    }))
}

// Direct includes also accept continuations across comment and blank lines.
fn include_lines(
    path: &Path,
) -> Result<impl Iterator<Item = Result<(String, Option<SourceLine>)>>> {
    use std::io::BufRead;
    let input = std::fs::File::open(path).map_err(|e| error(format!("{}: {e}", path.display())))?;
    let file: Arc<Path> = path.into();
    let mut lines = std::io::BufReader::new(input).lines().enumerate();
    let mut pending = None::<SpiceLine>;
    let mut comments = SpiceComments::default();
    Ok(std::iter::from_fn(move || {
        for (i, line) in lines.by_ref() {
            let mut text = match line {
                Ok(s) => s,
                Err(e) => return Some(Err(error(format!("{}: {e}", file.display())))),
            };
            let trimmed = comments.card(&text, false);
            if trimmed.is_empty() || trimmed.starts_with('*') {
                continue;
            }
            if let Some(rest) = trimmed.strip_prefix('+') {
                let Some(last) = &mut pending else {
                    return Some(Err(error("unexpected continuation")));
                };
                last.text.push(' ');
                last.text.push_str(rest);
                continue;
            }
            text.truncate(text.len() - text.trim_start().len() + trimmed.len());
            let next = SpiceLine {
                text,
                source: Some(SourceLine {
                    file: file.clone(),
                    line: i + 1,
                }),
            };
            if let Some(last) = pending.replace(next) {
                return Some(Ok(owned_line(last)));
            }
        }
        pending.take().map(owned_line).map(Ok)
    }))
}

fn owned_line(line: SpiceLine) -> (String, Option<SourceLine>) {
    (line.text, line.source)
}

// Translate analysis commands while the .control context is still known.
// Outside the block, names such as Dc, Tran and Stb belong to elements.
pub(super) fn control_analysis(cmd: &str) -> Option<&'static str> {
    Some(match cmd {
        "op" => ".op",
        "tran" => ".tran",
        "dc" => ".dc",
        "tf" => ".tf",
        "ac" => ".ac",
        "noise" => ".noise",
        "stb" => ".stb",
        "sens" => ".sens",
        "fourier" => ".four",
        _ => return None,
    })
}

fn read<T: AsRef<str>>(
    lines: impl Iterator<Item = Result<(T, Option<SourceLine>)>>,
    pack: bool,
    dir: &Path,
    stack: &mut Vec<(PathBuf, Option<String>)>,
    cards: &mut Vec<Card>,
) -> Result<()> {
    let mut control = false;
    let mut folded = String::new();
    cards.reserve(lines.size_hint().0.min(4096));
    for line in lines {
        let (text, source) = line?;
        // The source reader already stripped physical comments. Front ends
        // can also supply DSPF names with literal doubled separators.
        let line = text.as_ref().trim();
        if line.is_empty() || line.starts_with('*') {
            continue;
        }
        let (cmd, args) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
        let args = args.trim();
        if pack
            && !control
            && cmd.starts_with(['r', 'R', 'c', 'C'])
            && expansion::RcColumns::consume(cards, cmd, args, source.as_ref(), &mut folded)
                .map_err(|e| super::located(source.as_ref(), e))?
        {
            continue;
        }
        if SpiceTemplate::is_control_end(cmd) {
            control = false;
            continue;
        }
        let cmd = if control {
            let cmd = cmd.to_ascii_lowercase();
            match cmd.as_str() {
                ".control" | "pre_osdi" => cmd,
                _ => match control_analysis(&cmd) {
                    Some(name) => name.into(),
                    None => continue,
                },
            }
        } else {
            SpiceTemplate::spice_card_name(cmd, args).to_ascii_lowercase()
        };
        match cmd.as_str() {
            ".control" => control = true,
            ".end" => break,
            _ if SpiceTemplate::is_include(&cmd, args) || cmd == "pre_osdi" => {
                let (file, section) = if cmd == ".lib" {
                    let words = fields(args)?;
                    let [file, section] = words.as_slice() else {
                        return Err(super::located(
                            source.as_ref(),
                            error("expected .lib file section"),
                        ));
                    };
                    (*file, Some(section.to_ascii_lowercase()))
                } else {
                    (args, None)
                };
                let path = dir.join(file.trim_matches(['"', '\'']));
                if cmd == "pre_osdi" {
                    cards.push(Card {
                        rc: None,
                        kind: None,
                        cmd,
                        args: path.to_string_lossy().into_owned(),
                        source,
                    });
                    continue;
                }
                let path = zams_api::clean_canonicalize(&path)
                    .map_err(|e| error(format!("{}: {e}", path.display())))?;
                // Foundry corners commonly include other sections of the same file.
                let key = (path.clone(), section);
                if stack.contains(&key) {
                    return Err(error(format!("cyclic include {}", path.display())));
                }
                if stack.len() >= MAX_INCLUDE_DEPTH {
                    return Err(super::located(
                        source.as_ref(),
                        error(format!(
                            "include nesting exceeds maximum depth {MAX_INCLUDE_DEPTH}"
                        )),
                    ));
                }
                let Some(section) = key.1.as_deref() else {
                    stack.push(key);
                    let dir = path.parent().unwrap_or(dir);
                    if path
                        .extension()
                        .is_some_and(|s| s.eq_ignore_ascii_case("scs"))
                    {
                        let src = std::fs::read_to_string(&path)
                            .map_err(|e| error(format!("{}: {e}", path.display())))?;
                        SpiceTemplate::check_spectre_include(&src, &path)
                            .map_err(|e| super::located(source.as_ref(), e))?;
                        read(
                            logical_lines(&src, &path, false)?.map(Ok),
                            true,
                            dir,
                            stack,
                            cards,
                        )?;
                    } else {
                        read(include_lines(&path)?, true, dir, stack, cards)?;
                    }
                    stack.pop();
                    continue;
                };
                let src = std::fs::read_to_string(&path)
                    .map_err(|e| error(format!("{}: {e}", path.display())))?;
                let mut lines = logical_lines(&src, &path, false)?;
                lines
                    .find(|(line, _)| {
                        let mut words = line.split_whitespace();
                        words.next().is_some_and(|w| w.eq_ignore_ascii_case(".lib"))
                            && words
                                .next()
                                .is_some_and(|w| w.eq_ignore_ascii_case(section))
                            && words.next().is_none()
                    })
                    .ok_or_else(|| {
                        error(format!(
                            "{}: missing .lib section {section}",
                            path.display()
                        ))
                    })?;
                let count = lines
                    .clone()
                    .position(|(line, _)| {
                        line.split_whitespace()
                            .next()
                            .is_some_and(|w| w.eq_ignore_ascii_case(".endl"))
                    })
                    .ok_or_else(|| {
                        error(format!("{}: missing .endl for {section}", path.display()))
                    })?;
                stack.push(key);
                read(
                    lines.take(count).map(Ok),
                    count >= PACK_THRESHOLD,
                    path.parent().unwrap_or(dir),
                    stack,
                    cards,
                )?;
                stack.pop();
            }
            _ => {
                cards.push(Card {
                    rc: None,
                    kind: None,
                    cmd,
                    args: args.into(),
                    source,
                });
            }
        }
    }
    Ok(())
}

/// Split positional fields without splitting grouped expressions. Parenthesized
/// argument lists on PULSE, .model and V(node) are opened by their card readers.
pub(super) fn fields(s: &str) -> Result<Vec<&str>> {
    fields_with_pins(s, 0..0)
}

pub(super) fn fields_with_pins(s: &str, pins: std::ops::Range<usize>) -> Result<Vec<&str>> {
    let mut out = vec![];
    split_fields(s, &mut out, pins)?;
    Ok(out)
}

// The model determines the number of terminals on X and native devices.
// Keep indexed names intact until model lookup can resolve those positions.
pub(super) fn pin_limit(kind: u8) -> usize {
    match kind {
        b'.' => 0,
        b'x' | b'm' | b'n' | b'o' => usize::MAX,
        b's' | b't' | b'e' | b'g' | b'q' => 4,
        b'j' => 3,
        _ => 2,
    }
}

// A numeric bit index may be followed by an extraction suffix, as in data(3):1.
pub(super) fn bit_index(name: &str, s: &str) -> bool {
    if name.eq_ignore_ascii_case("poly")
        || super::SOURCE_KEYWORDS
            .iter()
            .any(|k| name.eq_ignore_ascii_case(k))
    {
        return false;
    }
    let rest = s.trim_start_matches(|c: char| c.is_ascii_digit());
    rest.len() < s.len() && rest.starts_with(')')
}

pub(super) fn positional_separator(c: char) -> bool {
    c.is_whitespace() || c == ','
}

fn split_fields<'a>(
    s: &'a str,
    out: &mut Vec<&'a str>,
    pins: std::ops::Range<usize>,
) -> Result<()> {
    out.clear();
    let mut start = 0;
    let mut closes = vec![];
    let mut assignment = false;
    for (i, c) in s.char_indices() {
        if closes.last() == Some(&c) {
            closes.pop();
        } else if matches!(closes.last(), Some('\'' | '"')) {
            continue;
        } else if c == '[' && i == start && out.last() == Some(&"=") && closes.is_empty() {
            // Preserve separators inside Spectre vector assignments.
            closes.push(']');
        } else if matches!(c, '{' | '(' | '\'' | '"') {
            if c == '('
                && closes.is_empty()
                && out.last() != Some(&"=")
                && !(pins.contains(&out.len()) && bit_index(&s[start..i], &s[i + 1..]))
                && s[start..i].starts_with(char::is_alphabetic)
                && s[start..i]
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_')
            {
                out.push(&s[start..i]);
                start = i;
            }
            closes.push(match c {
                '{' => '}',
                '(' => ')',
                c => c,
            });
        } else if matches!(c, '}' | ')') {
            return Err(error(format!("expression syntax: unexpected {c}")));
        } else if closes.is_empty() && (positional_separator(c) || c == '=') {
            // Keep comparison operators inside an ungrouped assignment RHS.
            // The first '=' still separates the key, even for a missing value.
            if c == '='
                && assignment
                && (s[start..i].ends_with(['!', '<', '>', '=']) || s[i..].starts_with("=="))
            {
                continue;
            }
            if start < i {
                out.push(&s[start..i]);
            }
            if c == '=' {
                out.push("=");
                assignment = true;
            }
            start = i + c.len_utf8();
        }
    }
    if !closes.is_empty() {
        return Err(error("expression syntax: unclosed group"));
    }
    if start < s.len() {
        out.push(&s[start..]);
    }
    Ok(())
}
fn terminals<'a>(w: &[&'a str]) -> Result<Vec<&'a str>> {
    let mut nodes = Vec::new();
    for &word in w {
        if let Some(inner) = word.strip_prefix('(').and_then(|v| v.strip_suffix(')')) {
            nodes.extend(fields_with_pins(inner, 0..usize::MAX)?);
        } else {
            nodes.push(word);
        }
    }
    Ok(nodes)
}
pub(super) fn arglist<'a>(w: &[&'a str]) -> Result<Vec<&'a str>> {
    if let [list] = w {
        if let Some(inner) = list.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
            return fields(inner);
        }
    }
    Ok(w.to_vec())
}
pub(super) fn assignments(mut w: &[&str]) -> Result<Vec<(String, String)>> {
    let mut out = vec![];
    while let [name, "=", rest @ ..] = w {
        let n = rest
            .windows(2)
            .position(|p| p[1] == "=")
            .unwrap_or(rest.len());
        if n == 0 || *name == "=" {
            return Err(error("missing parameter name or expression"));
        }
        out.push((name.to_ascii_lowercase(), rest[..n].join(" ")));
        w = &rest[n..];
    }
    if !w.is_empty() {
        return Err(error("expected parameter assignment"));
    }
    Ok(out)
}
pub(super) fn parameter_card(args: &str) -> Result<Vec<(String, String)>> {
    let params = assignments(&fields(args)?)?;
    if params.is_empty() {
        return Err(error("expected parameter assignment"));
    }
    Ok(params)
}

type Assignments = Vec<(String, String)>;

fn header_assignments(w: &[&str]) -> Result<(Vec<String>, Assignments)> {
    let n = w
        .iter()
        .enumerate()
        .position(|(i, k)| k.eq_ignore_ascii_case("params:") || w.get(i + 1) == Some(&"="))
        .unwrap_or(w.len());
    let names = terminals(&w[..n])?;
    if names.contains(&"=") {
        return Err(error("unexpected assignment in subcircuit pin list"));
    }
    let args = &w[n..];
    let args = if args
        .first()
        .is_some_and(|s| s.eq_ignore_ascii_case("params:"))
    {
        &args[1..]
    } else {
        args
    };
    Ok((
        names.iter().map(|s| s.to_ascii_lowercase()).collect(),
        assignments(args)?,
    ))
}

fn header(w: &[&str]) -> Result<(Vec<String>, Definitions)> {
    let (names, params) = header_assignments(w)?;
    Ok((names, params.into_iter().collect()))
}

fn mismatch_switch(key: &str) -> bool {
    matches!(
        key,
        "mc_mm_switch" | "mc_pr_switch" | "sw_stat_mismatch" | "sw_stat_global"
    )
}

// A nested binding can enable mismatch even when its caller sees zero.
fn private_binding(key: &str, rhs: &str) -> bool {
    if mismatch_switch(key) {
        !matches!(rhs, "0" | "0.0")
    } else {
        instance_dependent(rhs)
    }
}

fn reusable_callee(args: &str) -> Option<String> {
    let words = fields_with_pins(args, 0..usize::MAX).ok()?;
    // Inspect every override before Definitions keeps only the last one.
    // The general token scan treats even a literal-zero mc_* key as a draw.
    let (mut names, params) = header_assignments(&words).ok()?;
    if names.iter().any(|name| instance_dependent(name))
        || params.iter().any(|(key, rhs)| {
            private_binding(key, rhs) || (!mismatch_switch(key) && instance_dependent(key))
        })
    {
        return None;
    }
    names.pop()
}

// Inspect the whole expression, including inactive branches and overridden
// defaults. A nominal random draw may have exactly the bits of a literal.
fn instance_dependent(text: &str) -> bool {
    text.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
        .filter(|s| !s.is_empty())
        .any(|token| {
            let lower;
            let name = if token.bytes().any(|c| c.is_ascii_uppercase()) {
                lower = token.to_ascii_lowercase();
                lower.as_str()
            } else {
                token
            };
            super::expr::instance_dependent(name)
                || matches!(name, "ic" | "temp" | "dtemp" | "initial_step")
        })
}

fn block(
    cards: &mut impl Iterator<Item = Card>,
    syntax: &mut model_pool::SyntaxPool,
    name: Option<&str>,
    scoped_globals: &mut bool,
    depth: usize,
    spectre: bool,
) -> Result<Block> {
    let mut body = Block::default();
    let mut unknown = super::UnknownOptions::default();

    while let Some(card) = cards.next() {
        let Card { cmd, args, .. } = &card;
        match cmd.as_str() {
            ".subckt" => {
                if depth >= MAX_DEFINITION_DEPTH {
                    return Err(super::located(
                        card.source.as_ref(),
                        error(format!(
                            "subcircuit definition nesting exceeds maximum depth {MAX_DEFINITION_DEPTH}"
                        )),
                    ));
                }
                let at = |e| super::located(card.source.as_ref(), e);
                let words = fields_with_pins(args, 1..usize::MAX).map_err(at)?;
                let (mut names, mut params) = header(&words).map_err(at)?;
                if names.is_empty() || args.starts_with('(') {
                    return Err(at(error("missing subcircuit name")));
                }
                let child = names.remove(0);
                if body.children.contains_key(&child) {
                    return Err(at(error(format!("duplicate .subckt {child}"))));
                }
                let mut ports = BTreeMap::new();
                for (i, port) in names.into_iter().enumerate() {
                    if ports.contains_key(&port) {
                        return Err(at(error(format!(
                            "duplicate formal pin {port} in .subckt {child}"
                        ))));
                    }
                    ports.insert(port, i);
                }
                let mut inner = block(
                    cards,
                    syntax,
                    Some(&child),
                    scoped_globals,
                    depth + 1,
                    spectre,
                )?;
                if let Some(loc) = &card.source {
                    for key in params.keys() {
                        inner
                            .origins
                            .entry(key.clone())
                            .or_insert_with(|| loc.clone());
                    }
                }
                params.append_locals(&mut inner.params);
                inner.params = params;
                inner.ports = Arc::new(ports);
                if let Some((expr, source)) = &inner.temperature {
                    if SpiceTemplate::bind_spice_temperature(&mut inner.params, expr.clone(), false)
                    {
                        if let Some(source) = source {
                            inner.origins.insert("temper".into(), source.clone());
                        }
                    }
                }
                // Only wrappers made entirely of MOS cards can relocate model names.
                // Everything else with local declarations or directives must
                // retain the instance's lexical state.
                inner.reusable = !inner
                    .params
                    .iter()
                    .any(|(key, rhs)| private_binding(key, rhs))
                    && !inner
                        .models
                        .iter()
                        .any(|model| model.instance_dependent(&mut inner.nominal_only))
                    && inner.cards.iter().all(|card| {
                        let kind = card.kind.unwrap_or(card.cmd.as_bytes()[0]);
                        // Check X arguments once when building the call graph.
                        (inner.models.is_empty() || matches!(kind, b'm' | b'n'))
                            && (kind == b'x'
                                || (primitive_card(card) || card.rc.is_some())
                                    && !instance_dependent(&card.args))
                    });
                body.children.insert(child, inner);
            }
            ".ends" => {
                if name.is_none_or(|n| !args.is_empty() && !n.eq_ignore_ascii_case(args)) {
                    return Err(error(format!("unmatched .ends {args}")));
                }
                unknown.check()?;
                return Ok(body);
            }
            // SPICE analyses belong to the deck. Spectre also lowers its
            // instance-local sweeps to these directives for parameter binding.
            ".tran" | ".ac" | ".dc" if name.is_some() && !spectre => continue,
            ".param" | ".params" => {
                let at = |e| super::located(card.source.as_ref(), e);
                for (key, value) in parameter_card(args).map_err(at)? {
                    if let Some(loc) = &card.source {
                        body.origins.insert(key.clone(), loc.clone());
                    }
                    body.params.insert(key, value);
                }
            }
            // Validate each declaration once, including in unused cells.
            // Bind expressions only when entering the declaring scope.
            ".model" => body
                .models
                .push(model_pool::Declaration::parse(card, syntax)?),
            ".global" => {
                let names = fields_with_pins(args, 0..usize::MAX)
                    .map_err(|e| super::located(card.source.as_ref(), e))?;
                if names.is_empty() || names.contains(&"=") {
                    return Err(super::located(
                        card.source.as_ref(),
                        error("expected .global node names"),
                    ));
                }
                *scoped_globals |= name.is_some();
                body.globals
                    .extend(names.into_iter().map(str::to_ascii_lowercase));
            }
            ".temp" => {
                let at = |e| super::located(card.source.as_ref(), e);
                if super::SweepGrid::scalar_temperature(&fields(args).map_err(at)?) {
                    body.scalar_temperature = true;
                    body.temperature = Some((args.clone(), card.source.clone()));
                } else if name.is_some() {
                    return Err(at(error(
                        "a .temp sweep requires the top level of the deck",
                    )));
                }
                body.cards.push(card);
            }
            ".option" | ".options" => {
                // Temperature and binning options also apply to
                // models and bin selections preceding the option card.
                let at = |e| super::located(card.source.as_ref(), e);
                let fields = fields(args).map_err(at)?;
                let mut rest = fields.as_slice();
                while let Some((key, value)) = next_option(&mut rest).map_err(at)? {
                    unknown.record(&key, card.source.as_ref());
                    let slot = match key.as_str() {
                        "temp" if spectre || !body.scalar_temperature => &mut body.temperature,
                        "tnom" if name.is_some() || spectre => &mut body.local_tnom,
                        "scale" => &mut body.geometry_scale,
                        "wnflag" => &mut body.wnflag,
                        _ => continue,
                    };
                    let expr = value.ok_or_else(|| at(error(format!("missing {key} value"))))?;
                    *slot = Some((expr, card.source.clone()));
                }
                body.cards.push(card);
            }
            _ => {
                if card.kind.unwrap_or(cmd.as_bytes()[0]) == b'x' {
                    if let Some(first) = body
                        .instances
                        .insert(Arc::from(cmd.as_str()), body.cards.len())
                    {
                        return Err(super::duplicate_name(
                            "subcircuit instance",
                            cmd,
                            body.cards[first].source.as_ref(),
                            card.source.as_ref(),
                        ));
                    }
                }
                body.cards.push(card);
            }
        }
    }
    if let Some(name) = name {
        return Err(error(format!("missing .ends for {name}")));
    }
    unknown.check()?;
    Ok(body)
}

struct Declarations<'a> {
    local_tnom: Option<(f64, bool)>,
    geometry_scale: f64,
    wnflag: bool,
    families: BTreeMap<String, BinFamily>,
    block: &'a Block,
    models: BTreeMap<String, ModelBinding>,
    numeric_models: bool,
}

struct ModelBinding {
    name: String,
    scaled: bool,
}
// Foundry schematic symbols and the corresponding sm141064 model names.
// Resolve these aliases only after trying the spelling declared in the deck.
fn gf180_model(name: &str) -> Option<std::borrow::Cow<'static, str>> {
    // Preserve the explicit bin suffix (including leading zeroes). Such a
    // reference bypasses geometry selection just like its canonical spelling.
    let base = bins::base_name(name).unwrap_or(name);
    let canonical = match base.strip_prefix("gf180mcu_fd_pr__").unwrap_or(base) {
        "nfet_03v3" | "nmos_3p3" => "nmos_3p3",
        "pfet_03v3" | "pmos_3p3" => "pmos_3p3",
        "nfet_06v0" | "nmos_6p0" => "nmos_6p0",
        "pfet_06v0" | "pmos_6p0" => "pmos_6p0",
        "nfet_06v0_nvt" | "nmos_6p0_nat" => "nmos_6p0_nat",
        _ => return None,
    };
    Some(if base.len() == name.len() {
        canonical.into()
    } else {
        format!("{canonical}{}", &name[base.len()..]).into()
    })
}

fn find_subcircuit<'a>(
    lexical: impl DoubleEndedIterator<Item = &'a Block> + ExactSizeIterator + Clone,
    sub: &str,
) -> Option<(usize, &'a Block)> {
    let find = |key: &str| {
        lexical
            .clone()
            .enumerate()
            .rev()
            .find_map(|(i, block)| block.children.get(key).map(|child| (i, child)))
    };
    find(sub).or_else(|| gf180_model(sub).as_deref().and_then(find))
}

enum MosModel<'a> {
    Exact(&'a ModelBinding),
    Family(&'a BinFamily),
}

// Resolve SPICE's alias while the card language is known. In Spectre a
// terminal called gnd can be a port bound to an arbitrary actual node.
fn terminal_name(name: &str, spectre: bool) -> &str {
    if !spectre && name.eq_ignore_ascii_case("gnd") {
        "0"
    } else {
        name
    }
}

// The evaluated scope is immutable. Paths, actual pins and qualified
// declarations belong to a single invocation, even on a prototype hit.
#[derive(Default)]
struct Scope {
    element_steps: Definitions,
    spectre: bool,
    multiplier: f64,
    values: ScopedValues,
    ports: Arc<BTreeMap<String, usize>>,
    prototype: Option<u32>,
}

#[derive(Default)]
struct Instance<'a> {
    scope: Arc<Scope>,
    local_temp: Option<f64>,
    prefix: u32,
    actuals: Vec<(u32, String)>,
    lexical: Vec<Arc<Declarations<'a>>>,
}

impl std::ops::Deref for Instance<'_> {
    type Target = Scope;
    fn deref(&self) -> &Scope {
        &self.scope
    }
}

impl Instance<'_> {
    fn qualify(&self, name: &str, paths: &Paths) -> String {
        if self.prefix == 0 {
            let mut local = super::escape_spice_name(name).into_owned();
            local.make_ascii_lowercase();
            return local;
        }
        let lower = name.to_ascii_lowercase();
        paths.qualify(self.prefix, &lower)
    }
    // A formal shadows a declared global only in this scope. Its actual may
    // refer to a local node several levels up, so retain the defining path.
    fn terminal<'a>(
        &'a self,
        name: &'a str,
        globals: &BTreeSet<String>,
    ) -> (u32, std::borrow::Cow<'a, str>) {
        if name == "0" {
            (0, "0".into())
        } else if let Some(&slot) = self.ports.get(name) {
            let (path, label) = &self.actuals[slot];
            (*path, label.as_str().into())
        } else if self.spectre && name.contains("\\.") {
            // A literal dot stays inside the component even when the name
            // before it is also a subcircuit instance in this scope.
            let path = if globals.contains(name) {
                0
            } else {
                self.prefix
            };
            (path, name.replace("\\.", "%2e").into())
        } else if globals.contains(name) {
            (0, super::escape_spice_name(name))
        } else {
            (self.prefix, self.local_terminal(name))
        }
    }
    // Ports already carry their caller's encoding.
    fn local_terminal<'b>(&self, name: &'b str) -> std::borrow::Cow<'b, str> {
        let Some((head, tail)) = name.split_once('.') else {
            return super::escape_spice_name(name);
        };
        let Some(frame) = self
            .lexical
            .last()
            .filter(|f| !tail.is_empty() && f.block.instances.contains_key(head))
        else {
            return super::escape_spice_name(name);
        };
        if !tail.contains('.') {
            return name.into();
        }
        // Follow declared calls only. Once a component is a net, any
        // remaining dots belong to its local name, even on forward uses.
        let mut blocks: Vec<_> = self.lexical.iter().map(|f| f.block).collect();
        let mut block = frame.block;
        let mut local = name;
        while let Some((instance, rest)) = local.split_once('.') {
            let Some(&slot) = block.instances.get(instance) else {
                break;
            };
            local = rest;
            if !local.contains('.') {
                break;
            }
            let Some(master) = fields_with_pins(&block.cards[slot].args, 0..pin_limit(b'x'))
                .and_then(|w| header(&w))
                .ok()
                .and_then(|(mut names, _)| names.pop())
            else {
                break;
            };
            let Some((i, child)) = blocks
                .iter()
                .enumerate()
                .rev()
                .find_map(|(i, b)| b.children.get(&master).map(|child| (i, child)))
            else {
                break;
            };
            blocks.truncate(i + 1);
            blocks.push(child);
            block = child;
        }
        if local.contains('.') {
            format!(
                "{}{}",
                &name[..name.len() - local.len()],
                local.replace('.', "%2e")
            )
            .into()
        } else {
            name.into()
        }
    }
    fn node(&self, name: &str, globals: &BTreeSet<String>, paths: &Paths) -> String {
        if self.prefix == 0 && self.ports.is_empty() && !name.contains('.') {
            return self.qualify(name, paths);
        }
        let lower = name.to_ascii_lowercase();
        let (path, label) = self.terminal(&lower, globals);
        paths.terminal(path, &label)
    }

    // Analysis cards can probe a qualified path relative to the current scope.
    fn probe(&self, name: &str, paths: &Paths) -> String {
        format!(
            "{}{}",
            paths.qualify(self.prefix, ""),
            name.to_ascii_lowercase()
        )
    }
    fn control_branch(&self, name: &str, paths: &Paths) -> String {
        let local = SpiceTemplate::branch_reference(name, |head| {
            self.lexical
                .last()
                .is_some_and(|f| f.block.instances.contains_key(head))
        });
        paths.terminal(self.prefix, &local)
    }
    fn probe_node(&self, name: &str, globals: &BTreeSet<String>, paths: &Paths) -> String {
        let lower = name.to_ascii_lowercase();
        if lower.contains(['.', '%'])
            && !globals.contains(&lower)
            && !self.ports.contains_key(&lower)
        {
            self.probe(&lower, paths)
        } else {
            self.node(terminal_name(name, false), globals, paths)
        }
    }
    fn num(&self, s: &str) -> Result<f64> {
        value(s, &self.values)
    }
    fn has_parameter(&self, name: &str) -> bool {
        let key = name.to_ascii_lowercase();
        // Implicit expression constants alone must not shadow a model.
        if ScopedValues::default().contains_key(&key) {
            return self
                .lexical
                .iter()
                .any(|f| f.block.params.contains_key(&key));
        }
        self.values.contains_key(&key)
    }
    fn geometry_scale(&self) -> f64 {
        self.lexical.last().map_or(1., |frame| frame.geometry_scale)
    }
    // Device setup applies the root scale to the whole deck. Express local
    // geometry in those units so the same physical dimensions reach setup.
    fn local_geometry_factor(&self) -> f64 {
        self.geometry_factor(self.geometry_scale())
    }
    fn geometry_factor(&self, scale: f64) -> f64 {
        let root = self
            .lexical
            .first()
            .map_or(1., |frame| frame.geometry_scale);
        scale / root
    }
    fn wnflag(&self) -> bool {
        // BSIM4 bins use finger width unless a lexical option requests total width.
        self.lexical.last().is_none_or(|frame| frame.wnflag)
    }
    fn mos_model(&self, name: &str) -> Option<MosModel<'_>> {
        let key = name.to_ascii_lowercase();
        let find = |key: &str| {
            self.lexical.iter().rev().find_map(|frame| {
                frame
                    .models
                    .get(key)
                    .map(MosModel::Exact)
                    .or_else(|| frame.families.get(key).map(MosModel::Family))
            })
        };
        find(&key).or_else(|| gf180_model(&key).as_deref().and_then(find))
    }
    fn lookup_model(&self, name: &str) -> Option<&str> {
        let key = name.to_ascii_lowercase();
        self.lexical
            .iter()
            .rev()
            .find_map(|frame| frame.models.get(&key))
            .map(|model| model.name.as_str())
    }
    fn model(&self, name: &str) -> Result<&str> {
        self.lookup_model(name)
            .ok_or_else(|| error(format!("unknown model {name}")))
    }
}
pub(super) fn parse(src: std::borrow::Cow<'_, str>, path: &Path, dir: &Path) -> Result<SpiceDeck> {
    if let Some(template) = SpiceTemplate::spectre(&src, path, dir, &mut BTreeSet::new())? {
        drop(src);
        return template.point(0);
    }
    // Embedded decks can identify their circuit with a short title in
    // lieu of a file name. Keep that context in the rename diagnostic.
    let label = src
        .lines()
        .next()
        .filter(|_| path == Path::new("<input>"))
        .map(|s| s.trim_start_matches('*').trim())
        .filter(|s| (1..=64).contains(&s.len()) && s.bytes().all(|b| b.is_ascii_alphanumeric()))
        .map(str::to_owned);
    let template = SpiceTemplate::from_text(src, path, dir, true)?;
    single_point(template, &[], label.as_deref())
}

pub(super) fn parse_untitled(src: &str) -> Result<SpiceDeck> {
    single_point(
        SpiceTemplate::from_text(src.into(), Path::new("<input>"), Path::new("."), false)?,
        &[],
        None,
    )
}

pub(super) fn single_point(
    mut template: SpiceTemplate,
    ports: &[String],
    label: Option<&str>,
) -> Result<SpiceDeck> {
    if !ports.is_empty() {
        let slots = Arc::make_mut(&mut template.root.ports);
        slots.extend(ports.iter().map(|name| (name.to_ascii_lowercase(), 0)));
        for (i, slot) in slots.values_mut().enumerate() {
            *slot = i;
        }
    }
    if template.grid.point_count() != 1 {
        return Err(error(
            "multiple deck points; use SpiceTemplate to elaborate each sweep point",
        ));
    }
    let deck = template.elaborate(template.grid(), 0, true, &[], Some(ModelPool::default()))?;
    // The duplicate walk builds its own index. Release the single-use
    // input cards and declarations before allocating that index.
    drop(template);
    check_duplicates(&deck, label)?;
    Ok(deck)
}

fn check_duplicates(deck: &SpiceDeck, label: Option<&str>) -> Result<()> {
    if let Some((name, first, second)) = deck.first_duplicate_element() {
        let conflict = super::duplicate_element(&name, first, second);
        return Err(match label {
            Some(label) => error(format!("{conflict}. Rename the duplicate {label} element.")),
            None => conflict,
        });
    }
    Ok(())
}

type SweepPoint = (BTreeMap<String, f64>, SpiceDeck);

/// A parsed hierarchy shared by independent parameter and temperature runs.
pub struct SpiceTemplate {
    initial: ScopedValues,
    meyer_mos1: bool,
    root: Block,
    spectre: bool,
    globals: BTreeSet<String>,
    grid: super::SweepGrid,
    // One original directive per materialized axis, in declaration order.
    sweep_cards: Vec<Card>,
    // Element paths are independent of sweep coordinates. Check the first
    // active expansion once, including packed RC runs and escaped names.
    unique_elements: std::sync::OnceLock<()>,
    // A SPICE .param temp shadows the expression alias, not the device setting.
    declared_temp: bool,
    // Only a root SPICE declaration can supply an otherwise absent option.
    declared_temper: bool,
}
impl SpiceTemplate {
    /// Recognize SPICE control block terminators as complete, case-insensitive words.
    pub fn is_control_end(cmd: &str) -> bool {
        [".endc", ".endctl", ".endcontrol"]
            .iter()
            .any(|end| cmd.eq_ignore_ascii_case(end))
    }

    /// SPICE3 interpolation and timestep flags have no effect on the
    /// fitted line model. Only bare keys in LTRA declarations are flags.
    pub fn is_ltra_flag(kind: &str, key: &str) -> bool {
        kind.eq_ignore_ascii_case("ltra")
            && [
                "steplimit",
                "nosteplimit",
                "nocontrol",
                "lininterp",
                "quadinterp",
                "mixedinterp",
                "truncnr",
                "truncdontcut",
            ]
            .iter()
            .any(|flag| key.eq_ignore_ascii_case(flag))
    }

    /// A dotless include can also name a current source. Only a single
    /// quoted file or an explicit path disambiguates that spelling.
    pub fn is_include(cmd: &str, args: &str) -> bool {
        if cmd.eq_ignore_ascii_case("include") {
            if let Some(q @ ('\'' | '"')) = args.chars().next() {
                return args[1..]
                    .split_once(q)
                    .is_some_and(|(path, rest)| !path.is_empty() && rest.trim().is_empty());
            }
            return args.contains('/') && !args.contains(char::is_whitespace);
        }
        [".include", ".inc", ".lib"]
            .iter()
            .any(|k| cmd.eq_ignore_ascii_case(k))
    }

    /// Return the single positional R/C value after the pins, allowing
    /// scalar modifiers. An explicit nominal or geometry still names a model.
    pub fn spice_passive_value<'a>(args: &[&'a str]) -> Option<&'a str> {
        let [name, rest @ ..] = args else {
            return None;
        };
        if !rest.is_empty() && rest.get(1) != Some(&"=") {
            return None;
        }
        for pair in rest.windows(2).filter(|pair| pair[1] == "=") {
            if !["m", "tc1", "tc2", "ic", "temp", "dtemp", "tnom", "noisy"]
                .iter()
                .any(|k| pair[0].eq_ignore_ascii_case(k))
            {
                return None;
            }
        }
        Some(name)
    }

    /// Identify the two legacy analysis forms accepted outside .control.
    /// Require a voltage probe for noise or a trailing UIC without line
    /// parameters for tran. Otherwise a dotless name denotes an element.
    pub fn spice_card_name<'a>(cmd: &'a str, args: &str) -> &'a str {
        if cmd.eq_ignore_ascii_case("noise")
            && args
                .trim_start()
                .strip_prefix(['v', 'V'])
                .is_some_and(|s| s.trim_start().starts_with('('))
        {
            ".noise"
        } else if cmd.eq_ignore_ascii_case("tran")
            && !args.contains('=')
            && args
                .rsplit(|c: char| c.is_whitespace() || c == ',')
                .find(|s| !s.is_empty())
                .is_some_and(|s| s.eq_ignore_ascii_case("uic"))
        {
            ".tran"
        } else {
            cmd
        }
    }

    /// Split the text after the first DC source into inner values, outer
    /// source and outer values. Use the sweep reader's expression boundaries
    /// so ungrouped arithmetic cannot shift the second source into a value.
    pub fn split_dc_values(values: &str) -> Option<(&str, &str, &str)> {
        let fields = fields(values).ok()?;
        if fields.len() < 7 || fields[0].eq_ignore_ascii_case("list") || fields.contains(&"=") {
            return None;
        }
        let mut rest = fields.as_slice();
        for _ in 0..3 {
            next_expression(&mut rest).ok()?;
        }
        let source = *rest.first()?;
        let (inner, tail) = values.split_at(source.as_ptr() as usize - values.as_ptr() as usize);
        Some((inner, source, &tail[source.len()..]))
    }

    /// Bind a controlling source or coupled winding relative to this scope.
    /// Strip ngspice's type prefix only for a matching leaf under a known
    /// instance. Ordinary dotted names remain one escaped component.
    pub fn branch_reference(name: &str, is_instance: impl FnOnce(&str) -> bool) -> String {
        let name = name.to_ascii_lowercase();
        let path = name
            .split_once('.')
            .filter(|&(kind, path)| {
                matches!(kind, "v" | "l")
                    && path.starts_with('x')
                    && path
                        .rsplit_once('.')
                        .is_some_and(|(_, leaf)| leaf.starts_with(kind))
            })
            .map_or(name.as_str(), |(_, path)| path);
        if super::spice_terminal_instance(path).is_some_and(is_instance) {
            path.to_owned()
        } else {
            super::escape_spice_name(&name).into_owned()
        }
    }

    /// Read a titled deck, resolving includes relative to the input file.
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let src =
            std::fs::read_to_string(path).map_err(|e| error(format!("{}: {e}", path.display())))?;
        let dir = path.parent().unwrap_or(Path::new("."));
        if let Some(template) = Self::spectre(&src, path, dir, &mut BTreeSet::new())? {
            return Ok(template);
        }
        Self::from_text(src.into(), path, dir, true)
    }

    fn from_text(
        src: std::borrow::Cow<'_, str>,
        path: &Path,
        dir: &Path,
        title: bool,
    ) -> Result<Self> {
        let lines = logical_lines(&src, path, title)?;
        let pack = lines.clone().nth(PACK_THRESHOLD - 1).is_some();
        let cards = Self::read(lines, dir, pack)?;
        // File-backed decks own the snapshot. No card borrows it after
        // continuation folding, so release it before building the hierarchy.
        drop(src);
        Self::from_cards(cards, None, ScopedValues::default())
    }

    /// Read title-free, continuation-folded cards supplied by a front end.
    pub fn from_lines(lines: Vec<SpiceLine>) -> Result<Self> {
        let pack = lines.len() >= PACK_THRESHOLD;
        let cards = Self::read(lines.into_iter().map(owned_line), Path::new("."), pack)?;
        Self::from_cards(cards, None, ScopedValues::default())
    }

    /// Consume title-free, continuation-folded SPICE cards directly from
    /// source spans. Only ordinary cards need owned argument strings.
    pub fn from_stream<T: AsRef<str>>(
        lines: impl Iterator<Item = (T, Option<SourceLine>)>,
    ) -> Result<Self> {
        Self::read_stream(lines, ScopedValues::default())
    }

    /// Keep Gaussian means symbolic for nominal optimization and delta runs.
    /// Sampled analyses must bind their draws before using the ordinary reader.
    pub fn from_nominal_stream<T: AsRef<str>>(
        lines: impl Iterator<Item = (T, Option<SourceLine>)>,
    ) -> Result<Self> {
        Self::read_stream(lines, ScopedValues::nominal_study())
    }

    fn read_stream<T: AsRef<str>>(
        lines: impl Iterator<Item = (T, Option<SourceLine>)>,
        initial: ScopedValues,
    ) -> Result<Self> {
        let pack = lines.size_hint().1.is_none_or(|n| n >= PACK_THRESHOLD);
        // Some callers retain only the folded, title-free deck. Number
        // those cards after the title and distinguish them from file spans.
        let file: Arc<Path> = Path::new("<folded deck>").into();
        let lines = lines.enumerate().map(|(i, (text, source))| {
            (
                text,
                source.or_else(|| {
                    Some(SourceLine {
                        file: file.clone(),
                        line: i + 2,
                    })
                }),
            )
        });
        Self::from_cards(Self::read(lines, Path::new("."), pack)?, None, initial)
    }

    fn read<T: AsRef<str>>(
        lines: impl Iterator<Item = (T, Option<SourceLine>)>,
        dir: &Path,
        pack: bool,
    ) -> Result<Vec<Card>> {
        let mut cards = Vec::new();
        read(lines.map(Ok), pack, dir, &mut vec![], &mut cards)?;
        Ok(cards)
    }

    /// Bind an explicit SPICE temperature before resolving parameters. A
    /// scalar .temp also exposes temp unless the deck declared its own.
    /// An .options temp assignment only supplies the built-in temper.
    /// Return whether the directive supplied a new definition for temper.
    pub fn bind_spice_temperature(
        defaults: &mut BTreeMap<String, String>,
        expression: String,
        expose_temp: bool,
    ) -> bool {
        if expose_temp {
            defaults
                .entry("temp".into())
                .or_insert_with(|| "temper".into());
        }
        // A direct reference reads the existing declaration (or the implicit
        // default). Leave actual expressions to the dependency cycle checker.
        let mut operand = expression.trim();
        while let Some(inner) = [('{', '}'), ('(', ')'), ('\'', '\'')]
            .into_iter()
            .find_map(|(open, close)| operand.strip_prefix(open)?.strip_suffix(close))
        {
            operand = inner.trim();
        }
        if operand.eq_ignore_ascii_case("temper") {
            return false;
        }
        defaults.insert("temper".into(), expression);
        true
    }

    pub(super) fn from_cards(
        cards: Vec<Card>,
        spectre_params: Option<&BTreeMap<String, &str>>,
        initial: ScopedValues,
    ) -> Result<Self> {
        let spectre = spectre_params.is_some();
        let mut scoped_globals = false;
        let mut root = block(
            &mut cards.into_iter(),
            &mut model_pool::SyntaxPool::default(),
            None,
            &mut scoped_globals,
            0,
            spectre,
        )?;
        root.exclude_private_callees();
        let mut globals = std::mem::take(&mut root.globals).into_iter().collect();
        if scoped_globals {
            root.collect_globals(&mut globals)?;
        }
        // Native parameters and embedded .param cards have both been lowered
        // to .param. Only the SPICE declaration shadows a temperature sweep.
        let declared_temp = root.params.contains_key("temp")
            && !spectre_params.is_some_and(|params| params.contains_key("temp"));
        let declared_temper = root.params.contains_key("temper");
        let mut grid = if spectre && declared_temper {
            super::SweepGrid::with_independent_temper()
        } else {
            super::SweepGrid::default()
        };
        // Hoist the selected expression before evaluating grid operands.
        // Its dependencies can still change with each point or override.
        // In SPICE the last scalar .temp beats all options, in either order.
        // Spectre uses the last setting in source order.
        let temperature = root.temperature.take();
        if spectre {
            // Bind the option to temper directly. Only an unclaimed temp
            // follows that binding. A declared temper is independent.
            let ambient = if declared_temper { "temp" } else { "temper" };
            let nominal = root.local_tnom.take();
            for (name, setting) in [(ambient, temperature), ("tnom", nominal)] {
                root.params.entry(name.into()).or_insert_with(|| {
                    let Some((expr, source)) = setting else {
                        return "27".into();
                    };
                    if let Some(source) = source {
                        root.origins.insert(name.into(), source);
                    }
                    expr
                });
            }
            root.params
                .entry("temp".into())
                .or_insert_with(|| "temper".into());
        } else if let Some((expr, source)) = temperature {
            if Self::bind_spice_temperature(&mut root.params, expr, root.scalar_temperature) {
                if let Some(source) = source {
                    root.origins.insert("temper".into(), source);
                }
            }
        }
        let mut temperatures = Vec::new();
        let mut sweep_cards = Vec::new();
        // An explicit Spectre temp axis also overrides a parameter named
        // temp. A temper axis leaves that parameter alone.
        let mut reads_temp = None;
        let mut reads_temper = None;
        // Compact ordinary cards into the input vector in source order.
        let mut kept = 0;
        for i in 0..root.cards.len() {
            let card = &mut root.cards[i];
            let at = |e| super::located(card.source.as_ref(), e);
            let mut reads = super::expr::TemperatureReads::default();
            if grid
                .take_card_with_taint(&card.cmd, &card.args, declared_temp, |s, tainted| {
                    super::expr::definition_value(&initial, s, &root.params, tainted, &mut reads)
                })
                .map_err(at)?
            {
                if card.cmd == ".step" {
                    if reads.temp && spectre {
                        reads_temp.get_or_insert_with(|| card.source.clone());
                    }
                    if reads.temper {
                        reads_temper.get_or_insert_with(|| card.source.clone());
                    }
                }
                sweep_cards.push(std::mem::take(card));
            } else if !spectre && card.cmd == ".temp" {
                temperatures.push(std::mem::take(card));
            } else {
                if kept != i {
                    // Dotted terminal lookup follows instance slots after sweep extraction.
                    if card.kind.unwrap_or(card.cmd.as_bytes()[0]) == b'x' {
                        *root.instances.get_mut(card.cmd.as_str()).unwrap() = kept;
                    }
                    root.cards.swap(kept, i);
                }
                kept += 1;
            }
        }
        root.cards.truncate(kept);
        // Grid operands are evaluated once, before any point coordinates
        // exist. Check after reading all axes so card order cannot matter.
        for (name, source, swept) in [
            (
                "temper",
                reads_temper,
                grid.is_temperature("temper") && grid.sweeps("temper"),
            ),
            (
                "temp",
                reads_temp,
                grid.axes().iter().any(|(axis, _)| axis == "temp"),
            ),
        ] {
            if let Some(source) = source.filter(|_| swept) {
                return Err(super::located(
                    source.as_ref(),
                    error(format!(
                        ".step operands cannot depend on {name} during a temperature sweep"
                    )),
                ));
            }
        }
        // Apply the same precedence to device options as to expression bindings.
        root.cards.extend(temperatures);
        for name in std::mem::take(&mut grid.element_steps) {
            if root.step_element(&name)? {
                grid.element_steps.push(name);
            } else if !root.params.contains_key(&name) && !root.reads_free_parameter(&name) {
                return Err(error(format!("unknown .step target {name}")));
            }
        }
        Ok(Self {
            initial,
            root,
            spectre,
            globals,
            grid,
            sweep_cards,
            unique_elements: Default::default(),
            meyer_mos1: false,
            declared_temp,
            declared_temper: !spectre && declared_temper,
        })
    }

    /// Use the SPICE Meyer gate law for level-one TOX cards at every
    /// elaborated point, including parameter edits and cold rebuilds.
    pub fn with_meyer_mos1(mut self) -> Self {
        self.meyer_mos1 = true;
        self
    }

    pub fn grid(&self) -> &super::SweepGrid {
        &self.grid
    }

    fn edited_grid(&self, values: &[(&str, f64)]) -> Result<super::SweepGrid> {
        let mut defs = self.root.params.clone();
        let mut replaced = BTreeSet::new();
        let aliases_temper = self.grid.is_temperature("temper");
        for &(name, value) in values {
            let name = name.to_ascii_lowercase();
            // A declared .step param temp can coexist with an ambient
            // temper axis. Only collapse both names when they are aliases.
            if aliases_temper && self.grid.is_temperature("temp") && self.grid.is_temperature(&name)
            {
                replaced.extend(["temp".to_owned(), "temper".to_owned()]);
                defs.insert("temper".into(), value.to_string());
                if !self.declared_temp {
                    defs.insert("temp".into(), value.to_string());
                }
            } else {
                replaced.insert(name.clone());
                defs.insert(name, value.to_string());
            }
        }
        let mut grid = if aliases_temper {
            super::SweepGrid::default()
        } else {
            super::SweepGrid::with_independent_temper()
        };
        let sweeps_temper =
            aliases_temper && self.grid.sweeps("temper") && !replaced.contains("temper");
        let sweeps_temp = self.spectre
            && self.grid.axes().iter().any(|(axis, _)| axis == "temp")
            && !replaced.contains("temp");
        for (card, (name, _)) in self.sweep_cards.iter().zip(self.grid.axes()) {
            if replaced.contains(name) {
                continue;
            }
            let mut reads = super::expr::TemperatureReads::default();
            grid.take_card_with_taint(&card.cmd, &card.args, self.declared_temp, |s, tainted| {
                super::expr::definition_value(&self.initial, s, &defs, tainted, &mut reads)
            })
            .map_err(|e| super::located(card.source.as_ref(), e))?;
            // An edit can activate a previously unused conditional operand.
            if card.cmd == ".step" {
                for (key, read) in [
                    ("temper", reads.temper && sweeps_temper),
                    ("temp", reads.temp && sweeps_temp),
                ] {
                    if read {
                        return Err(super::located(
                            card.source.as_ref(),
                            error(format!(
                                ".step operands cannot depend on {key} during a temperature sweep"
                            )),
                        ));
                    }
                }
            }
        }
        Ok(grid)
    }

    /// Apply scalar overrides before evaluating sweep expressions. Each item
    /// pairs the remaining coordinates with the deck elaborated at that point.
    pub fn sweep_with_parameters<'a>(
        &'a self,
        params: &'a BTreeMap<String, f64>,
    ) -> Result<impl ExactSizeIterator<Item = Result<SweepPoint>> + 'a> {
        let values: Vec<_> = params.iter().map(|(k, &v)| (k.as_str(), v)).collect();
        let edited = if values.is_empty() || self.sweep_cards.is_empty() {
            None
        } else {
            Some(self.edited_grid(&values)?)
        };
        let count = edited.as_ref().unwrap_or(&self.grid).point_count();
        Ok((0..count).map(move |index| {
            let grid = edited.as_ref().unwrap_or(&self.grid);
            let deck = self.checked_point(grid, index, true, &values)?;
            Ok((grid.coordinates(index)?, deck))
        }))
    }

    /// Elaborate fresh elements, options and initial conditions for a Cartesian grid point.
    pub fn point(&self, index: usize) -> Result<SpiceDeck> {
        self.checked_point(&self.grid, index, true, &[])
    }

    /// Eager flat elaboration in the same primitive and unknown order as `point`.
    pub fn point_flat(&self, index: usize) -> Result<SpiceDeck> {
        self.checked_point(&self.grid, index, false, &[])
    }

    /// Override root parameters or temperature (degrees Celsius) before
    /// resolving dependent expressions, local models and device geometry.
    /// Each point starts at the template defaults and grid coordinates.
    pub fn point_with_parameters(&self, index: usize, values: &[(&str, f64)]) -> Result<SpiceDeck> {
        self.checked_point(&self.grid, index, true, values)
    }

    fn checked_point(
        &self,
        grid: &super::SweepGrid,
        index: usize,
        compact: bool,
        values: &[(&str, f64)],
    ) -> Result<SpiceDeck> {
        let deck = self.elaborate(grid, index, compact, values, Some(ModelPool::default()))?;
        if self.unique_elements.get().is_none() {
            check_duplicates(&deck, None)?;
            let _ = self.unique_elements.set(());
        }
        Ok(deck)
    }

    fn elaborate(
        &self,
        grid: &super::SweepGrid,
        index: usize,
        compact: bool,
        values: &[(&str, f64)],
        models: Option<ModelPool>,
    ) -> Result<SpiceDeck> {
        let (mut coordinates, mut tainted) = grid.coordinates_with_taint(index)?;
        let aliases_temper = self.grid.is_temperature("temper");
        let ambient_temp = self.grid.is_temperature("temp");
        let expose_temp = self.grid.axes().iter().any(|(name, _)| name == "temp");
        for &(name, value) in values {
            let name = name.to_ascii_lowercase();
            let temperature = self.grid.is_temperature(&name);
            if !value.is_finite() || (temperature && value <= -273.15) {
                return Err(error(format!("invalid value for {name}")));
            }
            if !temperature && !self.root.params.contains_key(&name) && !self.grid.sweeps(&name) {
                return Err(error(format!("unknown sweep parameter {name}")));
            }
            // An explicit override replaces the entire axis, including its
            // provenance, even when the grid used the other spelling.
            if temperature && aliases_temper && ambient_temp {
                let other = if name == "temp" { "temper" } else { "temp" };
                coordinates.remove(other);
                tainted.remove(other);
            }
            tainted.remove(&name);
            coordinates.insert(name, value);
        }
        // Defaults already resolve an implicit temp through temper. Only
        // restore a missing temp if an override replaced that grid label.
        if aliases_temper && ambient_temp {
            if let Some(&t) = coordinates.get("temp") {
                coordinates.insert("temper".into(), t);
                if tainted.contains("temp") {
                    tainted.insert("temper".into());
                }
            } else if let Some(&t) = coordinates.get("temper").filter(|_| expose_temp) {
                coordinates.insert("temp".into(), t);
                if tainted.contains("temper") {
                    tainted.insert("temp".into());
                }
            }
        }
        let (element_steps, mut overrides) =
            super::expr::sweep_bindings(&coordinates, &self.grid.element_steps);
        if self.declared_temp && ambient_temp {
            overrides.remove("temp");
        }
        // Sweep values become decimal literals here. Preserve provenance for
        // parameter bindings only, since an element step cannot shadow a parameter.
        tainted.retain(|name| overrides.contains_key(name));
        let scope = Instance {
            actuals: self
                .root
                .ports
                .keys()
                .map(|name| (0, super::escape_spice_name(name).into_owned()))
                .collect(),
            scope: Arc::new(Scope {
                element_steps,
                spectre: self.spectre,
                ports: self.root.ports.clone(),
                multiplier: 1.,
                values: super::expr::resolve_with_taint(
                    &self.initial,
                    &self.root.params,
                    &overrides,
                    &self.root.origins,
                    tainted,
                    if aliases_temper { "temper" } else { "temp" },
                )?,
                prototype: None,
            }),
            ..Default::default()
        };
        let mut deck = SpiceDeck {
            meyer_mos1: self.meyer_mos1,
            parameters: scope.values.root_parameters(),
            elements: Vec::with_capacity(
                self.root.cards.iter().filter(|c| primitive_card(c)).count(),
            ),
            ..Default::default()
        };
        let mut expansion = Elaborator {
            compact,
            implicit_temp: !self.spectre
                && self.root.scalar_temperature
                && !self.declared_temp
                && !overrides.contains_key("temp"),
            globals: &self.globals,
            compiler: Compiler::default(),
            scopes: HashMap::new(),
            models,
            calls: 0,
            elements: 0,
            subcircuit_temperatures: Vec::new(),
        };
        expansion.expand(&mut deck, &self.root, scope)?;
        if deck.expansion.is_empty() {
            deck.expansion = Default::default();
        }
        if let Some(v) = coordinates
            .get("temp")
            .filter(|_| ambient_temp)
            .or_else(|| coordinates.get("temper").filter(|_| aliases_temper))
        {
            deck.options.insert("temp".into(), v.to_string());
        } else if self.declared_temper && !deck.options.contains_key("temp") {
            let temp = deck.parameters["temper"];
            super::check_temperature(temp, "temperature")?;
            deck.options.insert("temp".into(), temp.to_string());
        } else if let [temp] = expansion.subcircuit_temperatures.as_slice() {
            // A lone instantiated .temp historically supplies the circuit
            // default. Rebind once with an explicit point override so root
            // expressions and stamps agree. Multiple settings stay local.
            if !deck.options.contains_key("temp") && !self.root.params.contains_key("temper") {
                let mut point = values.to_vec();
                point.push(("temper", *temp));
                let pool = expansion.models.is_some();
                drop(expansion);
                drop(deck);
                return self.elaborate(grid, index, compact, &point, pool.then(ModelPool::default));
            }
        }
        Ok(deck)
    }
}

struct Elaborator<'a> {
    compact: bool,
    implicit_temp: bool,
    globals: &'a BTreeSet<String>,
    compiler: Compiler,
    // Block addresses are stable for one point. ScopedValues hashes the
    // whole caller chain and checks each floating-point binding by bits.
    scopes: HashMap<(*const Block, u64, ScopedValues), Arc<Scope>>,
    models: Option<ModelPool>,
    calls: usize,
    elements: usize,
    subcircuit_temperatures: Vec<f64>,
}

struct Call<'a> {
    body: &'a Block,
    scope: Instance<'a>,
    remaining: &'a [Card],
    // Adjacent fingers and unit capacitors often have identical geometry.
    // Keep at most one resolution per caller. Pins and paths remain per call.
    previous: Option<(&'a Block, Definitions, ScopedValues)>,
    free: Vec<Rc<FreeArgument<'a>>>,
}

struct FreeArgument<'a> {
    depth: usize,
    card: &'a Card,
    cell: String,
    name: String,
    used: std::cell::Cell<bool>,
}

impl<'a> Elaborator<'a> {
    fn charge(&mut self, n: usize) -> Result<()> {
        self.elements = self.elements.saturating_add(n);
        if self.elements > MAX_FLAT_ELEMENTS {
            return Err(error(format!(
                "subcircuit expansion exceeds maximum of {MAX_FLAT_ELEMENTS} flattened elements"
            )));
        }
        Ok(())
    }

    fn enter(
        &mut self,
        deck: &mut SpiceDeck,
        body: &'a Block,
        mut scope: Instance<'a>,
    ) -> Result<Call<'a>> {
        if let Some((_, source)) = &body.temperature {
            let temp = scope.num("temper")?;
            super::check_temperature(temp, "subcircuit temperature")
                .map_err(|e| super::located(source.as_ref(), e))?;
            scope.local_temp = Some(temp);
            if body.scalar_temperature {
                self.subcircuit_temperatures.push(temp);
            }
        }
        if let Some(temp) = scope.local_temp {
            deck.scope_temp
                .insert(deck.expansion.paths.qualify(scope.prefix, ""), temp);
        }
        // A library subcircuit inherits the nominal temperature where it
        // was declared. A caller's local option applies only in its own scope.
        let local_tnom = match &body.local_tnom {
            Some((expr, source)) => {
                let mut tainted = false;
                let tnom = super::expr::model_value(expr, &scope.values, &mut tainted)
                    .map_err(|e| super::located(source.as_ref(), e))?;
                Some((tnom, tainted))
            }
            None => scope.lexical.last().and_then(|frame| frame.local_tnom),
        };
        if let Some((tnom, _)) = local_tnom {
            // Preserve the lexical default even for primitives without a
            // model. The trailing dot separates a path from the local name.
            deck.scope_tnom
                .insert(deck.expansion.paths.qualify(scope.prefix, ""), tnom);
        }
        let geometry_scale = match &body.geometry_scale {
            Some((expr, source)) => {
                let at = |e| super::located(source.as_ref(), e);
                let scale = scope.num(expr).map_err(at)?;
                crate::device::positive_parameter(".options", "scale", scale).map_err(at)?;
                scale
            }
            None => scope.geometry_scale(),
        };
        let wnflag = match &body.wnflag {
            Some((expr, source)) => scope
                .num(expr)
                .and_then(parse_wnflag)
                .map_err(|e| super::located(source.as_ref(), e))?,
            None => scope.wnflag(),
        };
        let declarations = model_pool::declare(
            self.models.as_mut().filter(|_| scope.prefix != 0),
            deck,
            &body.models,
            &scope,
            local_tnom,
        )?;
        // A child declaration can shadow an inherited bin.
        let mut families = BTreeMap::<String, BinFamily>::new();
        let mut models = BTreeMap::new();
        for (name, (binding, bin)) in declarations {
            if let Some(base) = bins::base_name(&name) {
                // Materialize only families touched by this scope. An ordinary
                // dotted declaration also shadows the inherited member of that name.
                let parent = match scope.mos_model(base) {
                    Some(MosModel::Family(family)) => Some(family),
                    _ => None,
                };
                if bin.is_some() || parent.is_some() {
                    let family = families
                        .entry(base.to_owned())
                        .or_insert_with(|| parent.cloned().unwrap_or_default());
                    family.replace(&name, bin, scope.lexical.len());
                }
            }
            models.insert(name, binding);
        }
        scope.lexical.push(Arc::new(Declarations {
            local_tnom,
            geometry_scale,
            wnflag,
            families,
            block: body,
            // A finite literal starts with a digit, sign or decimal point.
            // Only such a model can shadow a value in a packed R/C run.
            numeric_models: models.keys().any(|key| {
                matches!(
                    key.as_bytes().first(),
                    Some(b'0'..=b'9' | b'+' | b'-' | b'.')
                )
            }),
            models,
        }));
        Ok(Call {
            body,
            scope,
            remaining: &body.cards,
            previous: None,
            free: Vec::new(),
        })
    }

    fn expand(&mut self, deck: &mut SpiceDeck, body: &'a Block, scope: Instance<'a>) -> Result<()> {
        let globals = self.globals;
        let mut active = vec![self.enter(deck, body, scope)?];
        let mut diode_nodes = BTreeMap::new();
        let mut w = Vec::new();
        while let Some((current, parents)) = active.split_last_mut() {
            let scope = &current.scope;
            let remaining = current.remaining;
            let Some((first, rest)) = remaining.split_first() else {
                if let Some(arg) = current
                    .free
                    .iter()
                    .find(|arg| arg.depth == parents.len() && !arg.used.get())
                {
                    return Err(super::located(
                        arg.card.source.as_ref(),
                        error(format!(
                            "unknown parameter {} on {} (instance {})",
                            arg.name, arg.cell, arg.card.cmd
                        )),
                    ));
                }
                active.pop();
                continue;
            };
            if let Some(rc) = &first.rc {
                deck.named_ground |= scope.prefix == 0 && rc.named_ground;
                current.remaining = rest;
                self.charge(rc.len())?;
                if self.compact
                    && scope.multiplier == 1.
                    && !rc.models(scope)
                    && !scope.element_steps.keys().any(|name| rc.contains(name))
                {
                    self.compiler.emit_rc(deck, scope, first, rc, globals)?;
                } else {
                    for i in 0..rc.len() {
                        let (cmd, w, loc) = rc.card(i);
                        card(deck, scope, cmd, &w, globals, loc.as_ref())
                            .map_err(|e| super::located(loc.as_ref(), e))?;
                    }
                }
                continue;
            }
            // Keep directives and instance calls at their exact position. Every
            // contiguous primitive run has one ordered template per parameter point.
            // Keep ambiguous diodes as individual elements until all other
            // terminal connections (including later calls) are known.
            let pack = |c: &Card| {
                primitive_card(c)
                    && !(c.kind.is_none()
                        && c.cmd.starts_with('d')
                        && !deck.models.is_empty()
                        && fields_with_pins(&c.args, 0..2)
                            .is_ok_and(|w| ambiguous_diode(&w, scope, deck)))
            };
            if self.compact && scope.prefix != 0 && pack(first) {
                let n = 1 + rest.iter().take_while(|c| pack(c)).count();
                self.charge(n)?;
                self.compiler.emit(deck, scope, &remaining[..n], globals)?;
                current.remaining = &remaining[n..];
                continue;
            }
            current.remaining = rest;
            let Card {
                cmd,
                args,
                source,
                kind,
                ..
            } = first;
            if kind.is_none() && cmd == "pre_osdi" {
                let p = PathBuf::from(args);
                if !deck.libraries.contains(&p) {
                    deck.libraries.push(p);
                }
                continue;
            }
            let at = |e| super::located(source.as_ref(), e);
            let device = kind.unwrap_or(cmd.as_bytes()[0]);
            split_fields(args, &mut w, 0..pin_limit(device)).map_err(at)?;
            let explicit = kind.is_some();
            if device == b'x' {
                // Definitions keeps the last expression and its position for
                // each folded name, including both formal and implicit M.
                let (mut names, mut params) = header(&w).map_err(at)?;
                let sub = names
                    .pop()
                    .ok_or_else(|| at(error("missing subcircuit name")))?;
                deck.named_ground |= !explicit
                    && scope.prefix == 0
                    && names.iter().any(|n| n.eq_ignore_ascii_case("gnd"));
                let definition =
                    find_subcircuit(scope.lexical.iter().map(|frame| frame.block), &sub);
                if !explicit
                    && definition.is_none()
                    && names.len() == 4
                    && gf180_model(&sub).is_some()
                    && scope.mos_model(&sub).is_some()
                {
                    // A flattened PDK can supply only .model bins for an X symbol.
                    element(deck, scope, cmd, None, &w, globals, source.as_ref()).map_err(at)?;
                    continue;
                }
                let (frame, inner) = definition.ok_or_else(|| {
                    if let Some(name) = names.iter().find(|n| {
                        scope
                            .lexical
                            .iter()
                            .any(|f| f.block.children.contains_key(*n))
                    }) {
                        error(format!(
                            "{cmd}: port count mismatch or extra positional argument after {name}"
                        ))
                    } else {
                        error(format!("{cmd}: unknown subcircuit {sub}"))
                    }
                })?;
                if std::ptr::eq(current.body, inner)
                    || parents.iter().any(|call| std::ptr::eq(call.body, inner))
                {
                    return Err(at(error(format!(
                        "recursive subcircuit cycle at {cmd} ({sub})"
                    ))));
                }
                self.calls += 1;
                if self.calls > MAX_SUBCIRCUIT_CALLS {
                    return Err(at(error(format!(
                        "subcircuit expansion exceeds maximum of {MAX_SUBCIRCUIT_CALLS} instance calls at {cmd} ({sub})"
                    ))));
                }
                if parents.len() >= MAX_EXPANSION_DEPTH {
                    return Err(at(error(format!(
                        "subcircuit expansion at {cmd} ({sub}) exceeds maximum depth {MAX_EXPANSION_DEPTH}"
                    ))));
                }
                if names.len() != inner.ports.len() {
                    return Err(at(error(format!(
                        "{cmd}: port count mismatch for {sub}: expected {}, got {}",
                        inner.ports.len(),
                        names.len()
                    ))));
                }
                // Only an m absent from both header and body replicates the instance.
                let mut multiplier = scope.multiplier;
                let implicit_m = if inner.params.contains_key("m") {
                    None
                } else {
                    params.remove("m")
                };
                if explicit {
                    params.spectre_call = true;
                    if let Some(key) = params.keys().find(|k| !inner.params.contains_key(*k)) {
                        return Err(at(error(format!("unknown parameter {key} on {sub}"))));
                    }
                }
                let reusable = self.compact
                    && inner.reusable
                    && (scope.prefix == 0 || scope.prototype.is_some())
                    && !scope.values.has_tainted_locals(self.implicit_temp)
                    && !scope.lexical[1..=frame]
                        .iter()
                        .any(|f| !f.models.is_empty())
                    && !params.values().any(|expr| instance_dependent(expr))
                    && !implicit_m.as_deref().is_some_and(instance_dependent);
                // Equality includes the call language and assignment positions.
                let values = match &current.previous {
                    Some((block, args, values))
                        if reusable
                            && std::ptr::eq(*block, inner)
                            && *args == params
                            && !values.has_tainted_locals(self.implicit_temp) =>
                    {
                        values.clone()
                    }
                    _ => resolve(&scope.values, &inner.params, &params, &inner.origins)
                        .map_err(at)?,
                };
                if let Some(ref expr) = implicit_m {
                    let local = params
                        .multiplier(expr, &scope.values, &values)
                        .map_err(|e| at(super::parameter_error("m", expr, e)))?;
                    multiplier = combined_multiplier(multiplier, local).map_err(at)?;
                }
                // Preserve sibling helpers and free parameters read through
                // a nested call, including calls to a top-level sibling.
                let mut free = Vec::new();
                for arg in &current.free {
                    if !arg.used.get()
                        && !params.contains_key(&arg.name)
                        && !inner.params.contains_key(&arg.name)
                    {
                        if inner.reads_argument(&arg.name) {
                            arg.used.set(true);
                        } else {
                            free.push(arg.clone());
                        }
                    }
                }
                for name in params
                    .keys()
                    .filter(|name| !inner.params.contains_key(*name))
                {
                    if !inner.reads_argument(name)
                        && !params
                            .iter()
                            .any(|(key, rhs)| key != name && references_name(rhs, name))
                        && !implicit_m
                            .as_ref()
                            .is_some_and(|rhs| references_name(rhs, name))
                    {
                        free.push(Rc::new(FreeArgument {
                            depth: parents.len() + 1,
                            card: first,
                            cell: sub.clone(),
                            name: name.clone(),
                            used: std::cell::Cell::new(false),
                        }));
                    }
                }
                // Check the resolved child frame, including overrides and
                // shadowed switches. Never publish a private resolution to
                // the adjacent-call cache or any of the prototype tables.
                let reusable = reusable && (!inner.nominal_only || values.nominal_mismatch());
                current.previous = reusable.then(|| (inner, params, values.clone()));
                deck.instance_cells
                    .insert(scope.qualify(cmd, &deck.expansion.paths), sub.clone());
                let make_scope = |prototype| {
                    Arc::new(Scope {
                        values: values.clone(),
                        multiplier,
                        spectre: scope.spectre,
                        ports: inner.ports.clone(),
                        prototype,
                        ..Default::default()
                    })
                };
                let shared = if reusable && !values.has_tainted_locals(self.implicit_temp) {
                    let id = self.scopes.len() as u32;
                    let key = (
                        std::ptr::from_ref(inner),
                        multiplier.to_bits(),
                        values.clone(),
                    );
                    self.scopes
                        .entry(key)
                        .or_insert_with(|| make_scope(Some(id)))
                        .clone()
                } else {
                    make_scope(None)
                };
                let child = Instance {
                    scope: shared,
                    local_temp: scope.local_temp,
                    prefix: deck.expansion.paths.child(
                        scope.prefix,
                        current
                            .body
                            .instances
                            .get_key_value(cmd.as_str())
                            .unwrap()
                            .0,
                    )?,
                    actuals: names
                        .iter()
                        .map(|n| {
                            let (path, label) = scope.terminal(terminal_name(n, explicit), globals);
                            (path, label.into())
                        })
                        .collect(),
                    lexical: scope.lexical[..=frame].to_vec(),
                };
                let mut call = self.enter(deck, inner, child)?;
                call.free = free;
                active.push(call);
            } else if explicit {
                self.charge(1).map_err(at)?;
                element(deck, scope, cmd, *kind, &w, globals, source.as_ref()).map_err(at)?;
            } else {
                self.charge(1).map_err(at)?;
                card(deck, scope, cmd, &w, globals, source.as_ref())
                    .map_err(|e| at(error(format!("{cmd} {args}: {e}"))))?;
                if cmd.starts_with('d')
                    && !deck.models.is_empty()
                    && ambiguous_diode(&w, scope, deck)
                {
                    let i = deck.elements.len() - 1;
                    diode_nodes
                        .entry(deck.elements[i].nodes[1].clone())
                        .or_insert((i, 0));
                }
            }
        }
        // Each candidate accounts for one visit. A second visit, even from
        // a packed run, establishes that the spelling is also used as a net.
        if !diode_nodes.is_empty() {
            deck.visit_paths(|branch, name| {
                if !branch {
                    if let Some((_, count)) = diode_nodes.get_mut(name) {
                        *count += 1;
                    }
                }
            });
            if let Some((i, _)) = diode_nodes.values().filter(|(_, n)| *n == 1).min() {
                let e = &deck.elements[*i];
                return Err(super::located(e.location.as_ref(), error(format!(
                    "{}: possible missing diode node before model {} (expected anode cathode [model])",
                    e.name, e.nodes[1]
                ))));
            }
        }
        Ok(())
    }
}

// A two-terminal diode without a model is valid. Only suspect a missing
// cathode when the second token names a diode model in this lexical scope.
fn ambiguous_diode(words: &[&str], scope: &Instance, deck: &SpiceDeck) -> bool {
    let Ok((pins, _)) = instance_fields(b'd', words) else {
        return false;
    };
    let Some(node) = bare_diode_node(&pins) else {
        return false;
    };
    !scope.ports.contains_key(&node.to_ascii_lowercase())
        && scope
            .lookup_model(node)
            .and_then(|model| deck.models.get(model))
            .is_some_and(|model| model.model_type == "d")
}

pub(super) fn bare_diode_node<'a>(w: &[&'a str]) -> Option<&'a str> {
    let node = match w {
        [_, node] => *node,
        [_, node, m, "=", _] if m.eq_ignore_ascii_case("m") => *node,
        _ => return None,
    };
    (terminal_name(node, false) != "0").then_some(node)
}

fn primitive_card(card: &Card) -> bool {
    if card.rc.is_some() {
        return false;
    }
    matches!(
        card.kind.unwrap_or(card.cmd.as_bytes()[0]),
        b'r' | b'c'
            | b'l'
            | b'v'
            | b'i'
            | b'e'
            | b'g'
            | b'd'
            | b'q'
            | b'j'
            | b's'
            | b'n'
            | b'm'
            | b't'
            | b'o'
    )
}

// An opaque native model can declare string-valued fields. Preserve literal
// identifiers and quoted filenames while allowing parameter expressions there.
fn model_string(value: &str) -> bool {
    if value.starts_with('"') {
        return true;
    }
    let text = value.trim_matches('\'');
    if text.parse::<f64>().is_ok() {
        return false;
    }
    let identifier = text.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        && text
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.'));
    let filename =
        value.starts_with('\'') && text.contains('/') && Path::new(text).extension().is_some();
    identifier || filename
}

// Check the folded keys before extracting bin bounds or evaluating any
// values. MOS instance fields share the tokenizer but have their own rules.
pub(super) fn model_assignments(
    name: &str,
    kind: &str,
    w: &[&str],
) -> Result<Vec<(String, String)>> {
    let mut params = device_params(w, |key| SpiceTemplate::is_ltra_flag(kind, key))?;
    if (kind.eq_ignore_ascii_case("r") || kind.eq_ignore_ascii_case("res"))
        && super::ResistorGeometry::select(&mut params)
    {
        eprintln!(
            "warning: .model {name}: {}",
            super::ResistorGeometry::DL_WARNING
        );
    }
    let mut seen = BTreeSet::new();
    for (key, _) in &params {
        if !seen.insert(key) {
            return Err(error(format!(
                ".model {name}: duplicate model parameter {key}"
            )));
        }
    }
    Ok(params)
}

fn device_params(w: &[&str], is_flag: impl Fn(&str) -> bool) -> Result<Vec<(String, String)>> {
    let mut params = Vec::with_capacity(w.len() / 3);
    let mut words: Vec<_> = w.iter().copied().rev().collect();
    while let Some(name) = words.pop() {
        // Open parameter groups only at a key boundary. A parenthesized
        // value, such as len=(base + delta), is a single expression.
        if let Some(group) = name.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
            words.extend(fields(group)?.into_iter().rev());
            continue;
        }
        // Preserve flag names as operands in alternating pairs such as W off.
        if is_flag(name) && words.last() != Some(&"=") {
            continue;
        }
        if words.last() == Some(&"=") {
            words.pop();
        }
        let first = words
            .pop()
            .ok_or_else(|| error("missing model parameter value"))?;
        if name == "=" || first == "=" {
            return Err(error("missing model parameter name or value"));
        }
        let mut value = first.to_owned();
        // A sign following a value continues its expression. The next
        // parameter always starts with a name, even when '=' is omitted.
        let ops = ['+', '-', '*', '/', '^'];
        while let Some(&next) = words.last() {
            if !value.ends_with(ops) && !next.starts_with(ops) {
                break;
            }
            value.push(' ');
            value.push_str(next);
            words.pop();
        }
        params.push((name.to_ascii_lowercase(), value));
    }
    Ok(params)
}
/// Collect one positional expression. A signed literal can start the next
/// positional value (e.g. PWL(0 -1)), whereas a standalone operator joins fields.
pub(super) fn next_expression(fields: &mut &[&str]) -> Result<String> {
    let Some(first) = fields.first() else {
        return Err(error("missing expression"));
    };
    let mut len = 1;
    while let Some(next) = fields.get(len) {
        if fields[len - 1].ends_with(['+', '-', '/', '*', '%', '^', '!'])
            || matches!(*next, "+" | "-" | "*" | "/" | "%" | "^" | "**")
            || next.starts_with(['*', '/', '%', '^'])
        {
            len += 1;
        } else {
            break;
        }
    }
    let text = if len == 1 {
        (*first).to_owned()
    } else {
        fields[..len].join(" ")
    };
    *fields = &fields[len..];
    Ok(text)
}

pub(super) fn nodeset(
    mut fields: &[&str],
    hints: &mut BTreeMap<String, f64>,
    qualify: impl Fn(&str) -> String,
    number: impl Fn(&str) -> Result<f64>,
) -> Result<()> {
    let syntax = || error("expected .nodeset V(node)=value");
    if fields.is_empty() {
        return Err(syntax());
    }
    while let [kind, probe, "=", rest @ ..] = fields {
        let name = probe
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.contains(',') && kind.eq_ignore_ascii_case("v"))
            .ok_or_else(syntax)?;
        fields = rest;
        let name = qualify(name);
        let expression = next_expression(&mut fields)?;
        let value = number(&expression).map_err(|e| match e {
            crate::api::AmsError::ProtocolViolation(msg) => error(format!(
                "invalid .nodeset voltage for {name}: value={expression} ({msg})"
            )),
            e => e,
        })?;
        if !value.is_finite() {
            return Err(error(format!(
                "non-finite .nodeset voltage for {name}: value={value}"
            )));
        }
        // Like the CLI front end, take the last hint for each node.
        hints.insert(name, value);
    }
    if !fields.is_empty() {
        return Err(syntax());
    }
    Ok(())
}

// Keep option discovery and point-by-point evaluation on the same grammar.
// A bare flag has no assigned expression.
pub(super) fn next_option(w: &mut &[&str]) -> Result<Option<(String, Option<String>)>> {
    let Some((key, rest)) = w.split_first() else {
        return Ok(None);
    };
    if *key == "=" {
        return Err(error("missing option name"));
    }
    let key = key.to_ascii_lowercase();
    // Also accept the compact reader's whitespace-separated numeric options.
    let assigned = rest.first() == Some(&"=");
    *w = if assigned { &rest[1..] } else { rest };
    let required = matches!(
        key.as_str(),
        "switch"
            | "temp"
            | "tnom"
            | "scale"
            | "gmin"
            | "rshunt"
            | "cshunt"
            | "defw"
            | "res2dw"
            | "itl1"
            | "abstol"
            | "reltol"
            | "vntol"
            | "epsmin"
            | "inilim"
    );
    let value = (assigned || required)
        .then(|| next_expression(w))
        .transpose()?;
    Ok(Some((key, value)))
}

fn positional_values(mut fields: &[&str], scope: &Instance) -> Result<Vec<f64>> {
    let mut values = vec![];
    while !fields.is_empty() {
        values.push(scope.num(&next_expression(&mut fields)?)?);
    }
    Ok(values)
}

pub(super) fn tline_ic(text: &str, eval: impl Fn(&str) -> Result<f64>) -> Result<[f64; 4]> {
    let tokens = fields(text)?;
    let mut rest = tokens.as_slice();
    let mut values = [0.; 4];
    let syntax = || error("Tline IC requires four values (v1,i1,v2,i2)");
    for value in &mut values {
        let expr = next_expression(&mut rest).map_err(|_| syntax())?;
        *value = eval(&expr).map_err(|e| super::parameter_error("ic", &expr, e))?;
        if !value.is_finite() {
            return Err(error("Tline IC values must be finite"));
        }
    }
    if !rest.is_empty() {
        return Err(syntax());
    }
    Ok(values)
}

// Only the two bounds are frequencies. Strip units after splitting complete
// expressions so identifiers, source names and the summary interval survive.
fn frequency_bound(mut rest: &str, noise: bool) -> String {
    use crate::expr;
    let mut normalized = String::with_capacity(rest.len());
    while let Some(c) = rest.chars().next() {
        let len = if c.is_ascii_digit() || c == '.' {
            expr::numeric_token_len(rest)
        } else if c.is_ascii_alphabetic() || c == '_' {
            expr::identifier_len(rest)
        } else {
            c.len_utf8()
        };
        let (mut token, tail) = rest.split_at(len);
        // Noise accepts trailing letters after a SPICE scale, as in 5Gig.
        // Keep explicit Hz units strict so 1MegHzX still reports a typo.
        if let Some((number, power, 1)) = expr::scale(token) {
            let (scaled, unit) = token.split_at(number.len() + expr::scale_len(power));
            let hertz = unit.get(..2).is_some_and(|s| s.eq_ignore_ascii_case("hz"));
            if unit.eq_ignore_ascii_case("hz") || (noise && power != 0 && !hertz) {
                token = scaled;
            }
        }
        normalized.push_str(token);
        rest = tail;
    }
    normalized
}

fn frequency_sweep(
    scale: &str,
    mut fields: &[&str],
    scope: &Instance,
    noise: bool,
) -> Result<AcSweep> {
    let scale = match scale.to_ascii_lowercase().as_str() {
        "lin" => AcScale::Lin,
        "dec" => AcScale::Dec,
        "oct" => AcScale::Oct,
        _ => return Err(error("expected LIN, DEC or OCT for AC sweep")),
    };
    let mut read = |field: &str, bound: bool| {
        let expr = next_expression(&mut fields)
            .map_err(|_| error("expected AC count, start and stop frequencies"))?;
        let value = if bound && expr.bytes().any(|b| b.is_ascii_alphabetic()) {
            scope.num(&frequency_bound(&expr, noise))
        } else {
            scope.num(&expr)
        };
        value.map_err(|e| match e {
            crate::api::AmsError::ProtocolViolation(msg) => error(format!(
                "invalid AC frequency sweep: {field}={expr} (scale={}): {msg}",
                scale.name()
            )),
            e => e,
        })
    };
    let points = read("point count", false)?;
    let start = read("start", true)?;
    let stop = read("stop", true)?;
    // The optional ngspice summary interval affects only the per-source listing.
    // Check it after consuming all three expressions, which may span fields.
    match fields {
        [] => (),
        [interval] if noise && interval.parse::<usize>().is_ok() => (),
        _ if noise => return Err(error("expected one nonnegative integer summary interval")),
        _ => return Err(error("expected AC count, start and stop frequencies")),
    }
    if points < 1. || points.fract() != 0. || points >= usize::MAX as f64 {
        return Err(error(format!(
            "invalid AC point count: expected a positive integer (scale={}, points={points})",
            scale.name()
        )));
    }
    let sweep = AcSweep {
        scale,
        points: points as usize,
        start,
        stop,
    };
    sweep.validate()?;
    Ok(sweep)
}
fn card(
    deck: &mut SpiceDeck,
    scope: &Instance,
    cmd: &str,
    w: &[&str],
    globals: &BTreeSet<String>,
    source: Option<&SourceLine>,
) -> Result<()> {
    let number = |s: &str| scope.num(s);
    let readout = |kind: &str, probe: &str| {
        use super::SensOutput;
        let inner = probe
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .ok_or_else(|| error("expected parenthesized probe terminals"))?;
        // fields() normally drops empty comma-delimited fields. In a probe,
        // V(out,) must not silently become the ground-referenced V(out).
        if inner.split(',').any(|pin| pin.trim().is_empty()) {
            return Err(error("missing output or reference node in probe"));
        }
        let paths = &deck.expansion.paths;
        let node = |name| scope.probe_node(name, globals, paths);
        let pins = fields_with_pins(inner, 0..usize::MAX)?;
        match (kind.to_ascii_lowercase().as_str(), pins.as_slice()) {
            ("v", [p]) => Ok(SensOutput::Voltage(node(p), "0".into())),
            ("v", [p, n]) => Ok(SensOutput::Voltage(node(p), node(n))),
            ("i", [name]) => Ok(SensOutput::Current(scope.probe(name, paths))),
            _ => Err(error("expected V(out[,ref]) or I(branch)")),
        }
    };
    match (cmd, w) {
        (".op", []) => deck.op = true,
        (".temp", _) if scope.prefix != 0 => (),
        (".temp", fields) => {
            deck.options
                .insert("temp".into(), numeric_text(&fields.join(" "), scope)?);
        }
        (".option" | ".options", mut w) => {
            while let Some((key, value)) = next_option(&mut w)? {
                if matches!(key.as_str(), "temp" | "tnom" | "scale" | "wnflag") && scope.prefix != 0
                {
                    continue;
                }
                let v = if let Some(v) = value {
                    let numeric = matches!(
                        key.as_str(),
                        "temp"
                            | "tnom"
                            | "abstol"
                            | "vntol"
                            | "gmin"
                            | "rshunt"
                            | "cshunt"
                            | "defw"
                            | "res2dw"
                            | "itl1"
                            | "reltol"
                            | "epsmin"
                            | "inilim"
                            | "trtol"
                            | "chgtol"
                    );
                    if key == "trannoise_fmax" && v.eq_ignore_ascii_case("auto") {
                        if scope.values.contains_key("auto") {
                            return Err(error(
                                "noise fmax auto is ambiguous with parameter auto. Use {auto} for its value or rename the parameter",
                            ));
                        }
                        v
                    } else if matches!(key.as_str(), "method" | "errpreset" | "switch") {
                        v
                    } else {
                        match numeric_text(&v, scope) {
                            Ok(n) => n,
                            Err(_) if !numeric && model_string(&v) => v,
                            Err(e) => return Err(super::located(source, e)),
                        }
                    }
                } else {
                    "true".into()
                };
                if let Some(origin) = source {
                    deck.option_origins.insert(key.clone(), origin.clone());
                }
                deck.options.insert(key, v);
            }
        }
        (".nodeset", w) => nodeset(
            w,
            &mut deck.nodeset,
            |node| scope.probe_node(node, globals, &deck.expansion.paths),
            number,
        )?,
        (".ic", mut w) => {
            while let [kind, node, rest @ ..] = w {
                if !kind.eq_ignore_ascii_case("v") {
                    break;
                }
                let node = node
                    .strip_prefix('(')
                    .and_then(|n| n.strip_suffix(')'))
                    .unwrap_or(node);
                w = rest.strip_prefix(&["="]).unwrap_or(rest);
                let qualified = scope.probe_node(node.trim(), globals, &deck.expansion.paths);
                if let Some(loc) = source {
                    deck.ic_lines.insert(qualified.clone(), loc.clone());
                } else {
                    deck.ic_lines.remove(&qualified);
                }
                let value = number(&next_expression(&mut w)?).map_err(|e| match e {
                    crate::api::AmsError::ProtocolViolation(msg) => {
                        error(format!("invalid initial condition for {qualified}: {msg}"))
                    }
                    e => e,
                })?;
                if deck
                    .ic
                    .insert(qualified.clone(), value)
                    .is_some_and(|old| old != value)
                {
                    return Err(error(format!(
                        "conflicting initial conditions for {qualified}"
                    )));
                }
            }
            if !w.is_empty() {
                return Err(error("expected .ic v(node)=value"));
            }
        }
        (".tran", fields) => {
            deck.tran_uic = fields.last().is_some_and(|s| s.eq_ignore_ascii_case("uic"));
            let fields = &fields[..fields.len() - usize::from(deck.tran_uic)];
            let values = positional_values(fields, scope)?;
            let [h, t, extra @ ..] = values.as_slice() else {
                return Err(error("missing transient window"));
            };
            let start = extra.first().copied().unwrap_or(0.);
            let max = extra.get(1).copied();
            if extra.len() > 2 {
                return Err(error("invalid transient window"));
            }
            super::validate_tran_window(*h, *t, start, max)?;
            // Preserve the integrator's historical startup mesh for a bare
            // step literal, independently of the decimal output coordinates.
            deck.tran_seed = super::stamp_number(&next_expression(&mut &fields[..])?)
                .ok()
                .filter(|step| step != h)
                .map(|step| (*h, step * 0.01));
            deck.tran = Some((*h, *t));
            deck.tran_start = start;
            deck.tran_max_step = max;
        }
        (".ac", [scale, fields @ ..]) => {
            deck.ac = Some(frequency_sweep(scale, fields, scope, false)?);
        }
        (".four", fields) => {
            let mut fields = fields;
            let hz = number(&next_expression(&mut fields)?)?;
            if fields.is_empty() {
                return Err(error("missing .four probe"));
            }
            while let [kind, probe, tail @ ..] = fields {
                deck.four.push((hz, readout(kind, probe)?));
                fields = tail;
            }
            if !fields.is_empty() {
                return Err(error("invalid .four probe"));
            }
        }
        (".sens", [kind, probe, rest @ ..]) if probe.starts_with('(') => {
            use super::SensAnalysis;
            let output = readout(kind, probe)?;
            let sweep = match rest {
                [] => None,
                [dc] if dc.eq_ignore_ascii_case("dc") => None,
                [ac, scale, fields @ ..] if ac.eq_ignore_ascii_case("ac") => {
                    Some(frequency_sweep(scale, fields, scope, false)?)
                }
                _ => {
                    return Err(error(
                        "expected DC or AC LIN|DEC|OCT count start stop after .sens probe",
                    ))
                }
            };
            if deck.sens.replace(SensAnalysis { output, sweep }).is_some() {
                return Err(error("duplicate .sens analysis"));
            }
        }
        (".noise", [v, output, input, scale, fields @ ..]) => {
            let super::SensOutput::Voltage(p, n) = readout(v, output)? else {
                return Err(error("expected .noise v(out[,ref])"));
            };
            let sweep = frequency_sweep(scale, fields, scope, true).map_err(|e| match e {
                crate::api::AmsError::ProtocolViolation(msg) => {
                    error(format!(".noise sweep: {msg}"))
                }
                e => e,
            })?;
            if sweep.start <= 0. {
                return Err(error("noise requires positive frequencies"));
            }
            deck.noise = Some(super::NoiseSweep {
                output: (p, n),
                input: scope.probe(input, &deck.expansion.paths),
                sweep,
            });
        }
        (".stb", [positive, negative, scale, fields @ ..]) if negative.starts_with(['v', 'V']) => {
            deck.stb = Some(super::StbSweep {
                probe: format!(
                    "{},{}",
                    scope.probe(positive, &deck.expansion.paths),
                    scope.probe(negative, &deck.expansion.paths)
                ),
                sweep: frequency_sweep(scale, fields, scope, false)?,
            });
        }
        (".stb", [probe, scale, fields @ ..]) => {
            deck.stb = Some(super::StbSweep {
                probe: scope.probe(probe, &deck.expansion.paths),
                sweep: frequency_sweep(scale, fields, scope, false)?,
            });
        }
        (".tf", [kind, probe, input]) => {
            let tf = super::TfAnalysis {
                output: readout(kind, probe)?,
                input: scope.probe(input, &deck.expansion.paths),
            };
            if deck.tf.replace(tf).is_some() {
                return Err(error("duplicate .tf analysis"));
            }
        }
        (".dc", [name, "list", values @ ..]) if !values.is_empty() => {
            let name = scope.probe(name, &deck.expansion.paths);
            let values = values
                .iter()
                .map(|s| number(s))
                .collect::<Result<Vec<_>>>()?;
            // Keep existing DC consumers on the regular continuation path
            // only if it reproduces every declared bias bit for bit.
            let axis = DcSweep {
                source: name.clone(),
                start: values[0],
                stop: values[values.len() - 1],
                step: values.get(1).map_or(1., |v| v - values[0]),
            };
            let regular = axis.intervals().is_ok_and(|(n, _)| n == values.len() - 1)
                && axis.values().is_ok_and(|grid| {
                    grid.iter()
                        .zip(&values)
                        .all(|(a, b)| a.to_bits() == b.to_bits())
                });
            deck.dc_origin = source.cloned();
            deck.dc = regular.then_some(axis);
            deck.dc_list = (!regular).then_some((name, values));
            deck.dc2 = None;
        }
        (".dc", fields) => {
            deck.dc_list = None;
            let mut fields = fields;
            let axis = |fields: &mut &[&str]| {
                let Some((&name, tail)) = fields.split_first() else {
                    return Err(error("missing DC sweep source"));
                };
                *fields = tail;
                let sweep = DcSweep {
                    source: scope.probe(name, &deck.expansion.paths),
                    start: number(&next_expression(fields)?)?,
                    stop: number(&next_expression(fields)?)?,
                    step: number(&next_expression(fields)?)?,
                };
                sweep.intervals()?;
                Ok(sweep)
            };
            let inner = axis(&mut fields)?;
            deck.dc2 = if fields.is_empty() {
                None
            } else {
                let outer = axis(&mut fields)?;
                if !fields.is_empty() || inner.source == outer.source {
                    return Err(error("expected at most two distinct DC sweep sources"));
                }
                Some(outer)
            };
            deck.dc_origin = source.cloned();
            deck.dc = Some(inner);
        }
        _ if cmd.starts_with('.') => return Err(error("invalid SPICE statement")),
        _ => element(deck, scope, cmd, None, w, globals, source)?,
    }
    Ok(())
}
fn numeric_text(s: &str, scope: &Instance) -> Result<String> {
    let s = super::expr::micro_suffixes(s, false)?;
    if crate::expr::number(&s).is_ok_and(f64::is_finite) {
        Ok(s.into_owned())
    } else {
        Ok(scope.num(&s)?.to_string())
    }
}
// PWL accepts both a single coordinate list and parenthesized pairs.
// R and TD may follow the group or appear at the end of the list.
fn pwl_args(
    rest: &[&str],
    scope: &Instance,
    level: impl Fn(&str) -> Result<String>,
) -> std::result::Result<Vec<String>, String> {
    fn split_options<'a, 'b>(fields: &'a [&'b str]) -> (&'a [&'b str], &'a [&'b str]) {
        let i = fields
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(fields.len());
        fields.split_at(i)
    }
    let (coords, outside) = split_options(rest);
    let list = arglist(coords).map_err(|e| e.to_string())?;
    let (mut coords, inside) = split_options(&list);
    let flat;
    if coords.iter().all(|s| {
        s.starts_with('(')
            && arglist(&[s])
                .and_then(|w| positional_values(&w, scope))
                .is_ok_and(|values| values.len() == 2)
    }) {
        flat = terminals(coords).map_err(|e| e.to_string())?;
        coords = &flat;
    }
    let mut args = Vec::with_capacity(coords.len());
    while !coords.is_empty() {
        let expr = next_expression(&mut coords).map_err(|e| e.to_string())?;
        let pair = args.len() / 2 + 1;
        let v = if args.len().is_multiple_of(2) {
            numeric_text(&expr, scope).map_err(|e| {
                format!("PWL time at pair {pair} must be finite and nonnegative ({expr}): {e}")
            })?
        } else {
            level(&expr)
                .map_err(|e| format!("PWL value at pair {pair} must be finite ({expr}): {e}"))?
        };
        args.push(v);
    }
    for mut options in [inside, outside] {
        while let [key, "=", tail @ ..] = options {
            let name = key.to_ascii_lowercase();
            if !matches!(name.as_str(), "r" | "td") {
                return Err(format!("unknown PWL option {key}"));
            }
            options = tail;
            let expr =
                next_expression(&mut options).map_err(|_| format!("missing PWL {name} value"))?;
            let value = numeric_text(&expr, scope)
                .map_err(|e| format!("PWL {name} must be finite and nonnegative ({expr}): {e}"))?;
            args.extend([name, value]);
        }
        if !options.is_empty() {
            return Err(format!("unexpected PWL field {}", options[0]));
        }
    }
    super::pwl_source(&args)?;
    Ok(args)
}

fn element(
    deck: &mut SpiceDeck,
    scope: &Instance,
    cmd: &str,
    kind: Option<u8>,
    w: &[&str],
    globals: &BTreeSet<String>,
    source: Option<&SourceLine>,
) -> Result<()> {
    let (element, polar) = primitive(
        scope,
        (&deck.models, &deck.model_scopes),
        cmd,
        kind,
        w,
        source,
        Some((&deck.expansion.paths, globals, &mut deck.named_ground)),
    )?;
    if matches!(element.kind, 'v' | 'i')
        && scope.element_steps.contains_key(cmd)
        && element.args.iter().any(|arg| super::is_waveform(arg))
    {
        deck.stepped_waveform.get_or_insert_with(|| cmd.to_owned());
    }
    if let Some(polar) = polar {
        deck.ac_sources
            .insert(deck.elements.len() + deck.expansion.element_count(), polar);
    }
    deck.elements.push(element);
    Ok(())
}

type ParsedPrimitive = (SpiceElement, Option<(f64, f64)>);

// A grouped pin list and the remaining positional arguments share one layout.
pub(super) fn instance_fields<'a, 's>(
    kind: u8,
    w: &'a [&'s str],
) -> Result<(std::borrow::Cow<'a, [&'s str]>, Option<usize>)> {
    // Count expanded pins, not words. Leave grouped values, POLY dimensions
    // and expressions on the right of assignments to their own readers.
    // Scan the first two fields before model lookup. On a one-pin N card
    // the second field is already the model name.
    let limit = match kind {
        b'm' | b'n' => 2,
        _ => pin_limit(kind),
    };
    let mut words = std::borrow::Cow::Borrowed(w);
    let mut count = None;
    let mut i = 0;
    while i < limit && i < words.len() {
        let word = words[i];
        if word == "="
            || (i == 2 && matches!(kind, b'e' | b'g') && word.eq_ignore_ascii_case("poly"))
        {
            break;
        }
        if word.starts_with('(') {
            let pins = terminals(&[word])?;
            if pins.contains(&"=") {
                return Err(error("unexpected assignment in terminal list"));
            }
            if pins.is_empty() {
                return Err(error("empty terminal group"));
            }
            let end = i + pins.len();
            words.to_mut().splice(i..=i, pins);
            i = end;
            count = Some(i);
        } else {
            i += 1;
        }
    }
    // Keep only the last instance M before extracting a trailing scalar
    // multiplier. Inherited X copies still multiply that single value.
    // T lines have their own strict parameter grammar.
    if kind != b't' {
        let mut seen = false;
        for i in (0..words.len().saturating_sub(1)).rev() {
            if words[i + 1] == "=" && words[i].eq_ignore_ascii_case("m") {
                if seen {
                    let mut rest = &words[i + 2..];
                    next_expression(&mut rest)?;
                    let end = words.len() - rest.len();
                    words.to_mut().drain(i..end);
                }
                seen = true;
            }
        }
    }
    Ok((words, count))
}

// The native E/G stamps are linear. Accept the constant and first-order
// POLY terms here, leaving higher degrees to the CLI behavioral evaluator.
pub(super) struct LinearPoly<'a> {
    pub pins: Vec<&'a str>,
    pub coefficients: Vec<&'a str>,
}

pub(super) fn linear_poly<'a>(w: &[&'a str]) -> Result<LinearPoly<'a>> {
    let [p, n, _, dimension, tail @ ..] = w else {
        return Err(error("missing POLY dimension"));
    };
    let count = dimension
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|&n| n > 0 && n <= tail.len())
        .ok_or_else(|| error("invalid POLY dimension or missing controls"))?;
    let mut pins = vec![*p, *n];
    let mut rest = tail;
    for _ in 0..count {
        match rest {
            [pair, fields @ ..] if pair.starts_with('(') => {
                let nodes = terminals(&[*pair])?;
                if nodes.len() != 2 {
                    return Err(error("expected POLY control pair"));
                }
                pins.extend(nodes);
                rest = fields;
            }
            [a, b, fields @ ..] => {
                pins.extend([*a, *b]);
                rest = fields;
            }
            _ => return Err(error("missing POLY control pair")),
        }
    }
    let coefficients = arglist(rest)?;
    if !(2..=count + 1).contains(&coefficients.len()) {
        return Err(error("expected constant and linear POLY coefficients"));
    }
    Ok(LinearPoly { pins, coefficients })
}

// Keep one positional value or model followed by evaluated instance pairs.
// A fixed value may precede or follow the model and overrides its RES.
pub(super) fn resistor_args<'a>(
    args: &[&str],
    lookup: impl Fn(&str) -> Option<&'a str>,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<Vec<String>> {
    let end = args
        .windows(2)
        .position(|w| w[1] == "=")
        .unwrap_or(args.len());
    let (pos, fields) = args.split_at(end);
    let mut out = Vec::new();
    let model = match pos {
        [key] => lookup(key).map(|name| (name, None)),
        [a, b] => lookup(a)
            .map(|name| (name, Some(b)))
            .or_else(|| lookup(b).map(|name| (name, Some(a)))),
        _ => None,
    };
    if let Some((model, value)) = model {
        out.push(model.into());
        if let Some(value) = value {
            out.extend(["r".into(), eval(value)?.to_string()]);
        }
    } else if !pos.is_empty() {
        out.push(eval(&pos.join(" "))?.to_string());
    }
    model_instance_args(b'r', fields, &mut out, eval)?;
    Ok(out)
}

/// Normalize model-instance fields once, in the caller's parameter scope.
pub(super) fn model_instance_args(
    kind: u8,
    mut args: &[&str],
    out: &mut Vec<String>,
    eval: impl Fn(&str) -> Result<f64>,
) -> Result<()> {
    while let [key, tail @ ..] = args {
        if let ["=", rest @ ..] = tail {
            args = rest;
            let expr = next_expression(&mut args)?;
            let value = eval(&expr).map_err(|e| super::parameter_error(key, &expr, e))?;
            out.extend([key.to_ascii_lowercase(), value.to_string()]);
        } else if kind == b'd' && key.eq_ignore_ascii_case("off") {
            // OFF selects the zero-voltage Newton start, already the default.
            out.extend(["off".into(), "1".into()]);
            args = tail;
        } else if kind == b'd' && out.len() == 1 {
            let expr = next_expression(&mut args)?;
            let area = eval(&expr).map_err(|e| super::parameter_error("diode area", &expr, e))?;
            out.extend(["area".into(), area.to_string()]);
        } else {
            return Err(error(format!("expected parameter assignment at {key}")));
        }
    }
    Ok(())
}

pub(super) fn combined_multiplier(inherited: f64, local: f64) -> Result<f64> {
    let m = inherited * local;
    crate::device::positive_parameter("instance multiplier", "m", m)?;
    Ok(m)
}

fn parse_wnflag(value: f64) -> Result<bool> {
    match value {
        0. => Ok(false),
        1. => Ok(true),
        _ => Err(error(format!("wnflag must be 0 or 1, got {value}"))),
    }
}

/// Split at the IC assignment, since both values can span multiple fields.
pub(super) fn inductor_args(args: &[&str]) -> (String, Option<String>) {
    if let Some(i) = args
        .windows(2)
        .position(|w| w[0].eq_ignore_ascii_case("ic") && w[1] == "=")
    {
        return (args[..i].join(" "), Some(args[i + 2..].join(" ")));
    }
    // The compact netlist syntax also accepts "IC current".
    match args {
        [l, key, ic] if key.eq_ignore_ascii_case("ic") => ((*l).into(), Some((*ic).into())),
        _ => (args.join(" "), None),
    }
}

fn scale_geometry(params: &mut [String], scale: f64) -> Result<()> {
    if scale != 1. {
        for [key, value] in params.as_chunks_mut::<2>().0 {
            let factor = super::mos_geometry_factor(key, scale);
            if factor != 1. {
                *value = (super::number(value)? * factor).to_string();
            }
        }
    }
    Ok(())
}

// Spectre scale overrides the local geometry scale, even when an explicit
// capacitance makes the dimensions irrelevant. SPICE scale multiplies C.
fn capacitor_geometry(
    scope: &Instance,
    name: &str,
    args: &mut Vec<String>,
    spectre: bool,
) -> Result<()> {
    let start = args.len() % 2;
    let mut scale = scope.geometry_scale();
    if spectre {
        if let Some(i) = args[start..]
            .as_chunks::<2>()
            .0
            .iter()
            .position(|[key, _]| key == "scale")
        {
            let i = start + 2 * i;
            scale = super::number(&args[i + 1])?;
            crate::device::positive_parameter(name, "scale", scale)?;
            args.drain(i..i + 2);
        }
    }
    scale_geometry(&mut args[start..], scope.geometry_factor(scale))
}

// Model-backed devices take an instance parameter. Merge it with a local
// multiplier, leaving model parameters (e.g. diode grading coefficient M) alone.
fn model_multiplier(
    args: &mut Vec<String>,
    m: f64,
    kind: u8,
    defaults: Option<(&ModelCard, Option<&ScopedValues>)>,
) -> Result<()> {
    if m != 1. {
        // Scalar R= has only pairs, a positional value or model adds one field.
        let start = args.len() % 2;
        let (params, _) = args[start..].as_chunks_mut::<2>();
        // OSDI applies instance setters in order. A later alias (or an M
        // inside a parameter group) supersedes an earlier multiplier.
        if let Some([_, value]) = params
            .iter_mut()
            .rfind(|[k, _]| k == "m" || k == "$mfactor")
        {
            let local = super::number(value)?;
            // Semiconductor capacitors explicitly allow zero copies.
            if kind != b'c' || local != 0. {
                *value = combined_multiplier(m, local)?.to_string();
            }
        } else {
            let key = if matches!(kind, b'm' | b'n') {
                "$mfactor"
            } else {
                "m"
            };
            // An OSDI card supplies instance defaults. An explicit local
            // setter above overrides them, but an enclosing X replicates
            // the entire instance, including its default copy count.
            let mut copies = m;
            if let Some((card, declaration)) = defaults {
                let multiplier = |key: &str| matches!(key, "m" | "$mfactor");
                // Descriptor inputs may still be deferred text. Evaluate in
                // the declaration scope, never in the caller's environment.
                if let Some((_, expr)) = card.strings.iter().rev().find(|(k, _)| multiplier(k)) {
                    let empty = ScopedValues::default();
                    copies = combined_multiplier(m, value(expr, declaration.unwrap_or(&empty))?)?;
                } else if let Some((_, local)) =
                    card.numeric.iter().rev().find(|(k, _)| multiplier(k))
                {
                    copies = combined_multiplier(m, *local)?;
                }
            }
            args.extend([key.into(), copies.to_string()]);
        }
    }
    Ok(())
}

// The circuit-only reader has already tokenized the source and resolved
// its multiplier. Reuse the waveform and AC amplitude rules below.
pub(super) fn multiplied_current(w: &[&str], multiplier: f64) -> Result<ParsedPrimitive> {
    let scope = Instance {
        scope: Arc::new(Scope {
            multiplier,
            ..Default::default()
        }),
        ..Default::default()
    };
    primitive(
        &scope,
        (&Default::default(), &Default::default()),
        w[0],
        None,
        &w[1..],
        None,
        None,
    )
}

// Replace only a scalar nominal, keeping modifiers and initial conditions.
// A model alone, a table or a charge/flux law has no scalar to sweep.
fn stepped_passive<'a>(
    cmd: &str,
    kind: u8,
    args: &[&'a str],
    value: &'a str,
    model: impl Fn(&str) -> bool,
) -> Result<Vec<&'a str>> {
    let invalid = || error(format!("cannot .step {cmd} without a scalar nominal value"));
    let mut keys = args
        .windows(2)
        .enumerate()
        .filter(|(_, w)| w[1] == "=")
        .peekable();
    let positional = keys.peek().map_or(args.len(), |(i, _)| *i);
    let mut nominal = None;
    while let Some((i, pair)) = keys.next() {
        let key = pair[0].to_ascii_lowercase();
        if key == "q" || key == "flux" {
            return Err(invalid());
        }
        if key.as_bytes() == [kind] || (kind == b'c' && key == "cap") {
            let end = keys.peek().map_or(args.len(), |(j, _)| *j);
            if i + 2 >= end || nominal.replace(i + 2..end).is_some() {
                return Err(invalid());
            }
        }
    }
    let range = match (&args[..positional], nominal) {
        ([], Some(range)) => range,
        ([name], Some(range)) if model(name) => range,
        ([name], None) if model(name) => return Err(invalid()),
        ([a, _], None) if kind == b'r' && model(a) => 1..2,
        ([_, b], None) if kind == b'r' && model(b) => 0..1,
        ([first, ..], None) if !first.eq_ignore_ascii_case("table") => 0..positional,
        _ => return Err(invalid()),
    };
    super::expr::check_syntax(&args[range.clone()].join(" "))?;
    let mut stepped = args.to_vec();
    stepped.splice(range, [value]);
    Ok(stepped)
}

fn primitive(
    scope: &Instance,
    (models, scopes): (&super::models::ModelTable, &BTreeMap<String, ScopedValues>),
    cmd: &str,
    explicit_kind: Option<u8>,
    w: &[&str],
    source: Option<&SourceLine>,
    flat: Option<(&Paths, &BTreeSet<String>, &mut bool)>,
) -> Result<ParsedPrimitive> {
    // Only four-pin GF180 X symbols resolved to a model reach this reader.
    let kind = explicit_kind.unwrap_or_else(|| match cmd.as_bytes()[0].to_ascii_lowercase() {
        b'x' => b'm',
        other => other,
    });
    let (expanded, grouped) = instance_fields(kind, w)?;
    let mut w = expanded.as_ref();
    let mut m = scope.multiplier;
    if kind == b'f' {
        // The controlling branch already sums the inherited parallel copies.
        // Only a multiplier on the F instance itself scales its gain.
        m = 1.;
    }
    // Decide before stripping M so a scalar capacitor follows the same
    // multiplier and IC paths as its braced equivalent.
    let lookup_model = |name: &str| {
        let model = scope.lookup_model(name)?;
        if explicit_kind.is_none()
            && matches!(kind, b'r' | b'c')
            && SpiceTemplate::spice_passive_value(&expanded[2..]) == Some(name)
            && scope.has_parameter(name)
        {
            return None;
        }
        Some(model)
    };
    let trailing_multiplier = match kind {
        b'r' | b'l' | b'i' | b'g' | b'f' | b'h' => true,
        // Keep all inline diode assignments together, including the last M.
        b'c' | b'd' if w.get(3) == Some(&"=") => kind == b'c',
        b'c' | b'd' => w.get(2).is_some_and(|v| lookup_model(v).is_none()),
        _ => false,
    };
    if trailing_multiplier {
        if let [rest @ .., key, "=", value] = w {
            if key.eq_ignore_ascii_case("m") {
                let local = scope
                    .num(value)
                    .map_err(|e| super::parameter_error("m", value, e))?;
                if kind == b'h' {
                    // Parallel voltage outputs share a voltage. Only the
                    // inherited probe current needs dividing by its copies.
                    crate::device::positive_parameter("instance multiplier", "m", local)?;
                } else {
                    m = combined_multiplier(m, local)?;
                }
                w = rest;
            }
        }
    }
    let mos = if matches!(kind, b'm' | b'n') {
        let positional = w.windows(2).position(|p| p[1] == "=").unwrap_or(w.len());
        // An OSDI N card can have a single terminal referenced to ground.
        let min_pins = if kind == b'n' { 1 } else { 2 };
        Some(
            (min_pins..positional)
                .rev()
                .find_map(|i| scope.mos_model(w[i]).map(|model| (i, model)))
                .ok_or_else(|| error(format!("missing model in {cmd}")))?,
        )
    } else {
        None
    };
    let poly = if matches!(kind, b'e' | b'g')
        && matches!(w, [_, _, key, dim, ..] if key.eq_ignore_ascii_case("poly") && dim.starts_with('('))
    {
        Some(linear_poly(w)?)
    } else {
        None
    };
    let count = match kind {
        b'e' | b'g' if poly.is_some() => 2,
        b's' | b't' | b'e' | b'g' => 4,
        b'o' => w.len().saturating_sub(1),
        b'j' if grouped.is_none_or(|n| n == 3) && w.len() >= 4 => 3,
        b'j' => return Err(error("JFET requires D G S model")),
        b'q' => super::bjt_pin_count(
            w,
            grouped,
            |s| scope.model(s).is_ok(),
            |s| scope.num(s).is_ok(),
        )?,
        _ => mos.as_ref().map_or(2, |(i, _)| *i),
    };
    if kind == b'o' && (!matches!(count, 4 | 8 | 12 | 16) || grouped.is_some_and(|n| n != count)) {
        return Err(error("O line requires four terminals per conductor"));
    }
    if w.len() < count {
        return Err(error("missing terminals"));
    }
    let pins = poly.as_ref().map_or(&w[..count], |poly| &poly.pins);
    // The model position now separates any remaining terminal groups from
    // parenthesized instance expressions, including fields without '='.
    let expanded_pins;
    let pins = if mos.is_some() && pins.iter().skip(2).any(|pin| pin.starts_with('(')) {
        expanded_pins = terminals(pins)?;
        if expanded_pins.contains(&"=") {
            return Err(error("unexpected assignment in terminal list"));
        }
        &expanded_pins
    } else {
        pins
    };
    // Preserve the spelling for port discovery, but keep one electrical
    // ground row. A model, parameter or subcircuit-local name cannot opt in.
    let flat = flat.map(|(paths, globals, named_ground)| {
        *named_ground |= explicit_kind.is_none()
            && scope.prefix == 0
            && pins.iter().any(|n| n.eq_ignore_ascii_case("gnd"));
        (paths, globals)
    });
    let mut nodes: Vec<_> = pins
        .iter()
        .map(|n| terminal_name(n, explicit_kind.is_some()))
        .map(|n| match flat {
            Some((paths, globals)) => scope.node(n, globals, paths),
            None => n.to_ascii_lowercase(),
        })
        .collect();
    if kind == b'q' && count == 3 {
        nodes.push("0".into());
    }
    let scaled = |value: f64| {
        if matches!(kind, b'r' | b'l' | b'h') {
            value / m
        } else {
            value * m
        }
    };
    let scaled_text = |expr: &str| {
        if m == 1. {
            numeric_text(expr, scope)
        } else {
            Ok(scaled(scope.num(expr)?).to_string())
        }
    };
    let copies = if kind == b'i' {
        SourceMultiplier::new(m)?
    } else {
        SourceMultiplier::ONE
    };
    let amplitude_text = |expr: &str| {
        if copies == SourceMultiplier::ONE {
            numeric_text(expr, scope)
        } else {
            Ok(copies.apply(scope.num(expr)?)?.to_string())
        }
    };
    let mut e = Vec::new();
    let mut args = poly.as_ref().map_or(&w[count..], |poly| &poly.coefficients);
    let mut bias;
    let mut excitation = None;
    let stepped;
    if matches!(kind, b'r' | b'c' | b'l') {
        if let Some(value) = scope.element_steps.get(cmd) {
            stepped = stepped_passive(cmd, kind, args, value, |key| lookup_model(key).is_some())?;
            args = &stepped;
        }
    }

    if matches!(kind, b'v' | b'i') {
        let (source, fields) = split_ac(args);
        bias = source;
        // Use the sweep coordinate as the DC expression before applying
        // current multiplicity. Leave AC and transient clauses intact.
        if let Some(dc) = scope.element_steps.get(cmd) {
            let end = bias
                .iter()
                .position(|v| super::is_waveform(v))
                .unwrap_or(bias.len());
            if end > 0 {
                let first = usize::from(bias[0].eq_ignore_ascii_case("dc"));
                super::expr::check_syntax(&bias[first..end].join(" "))?;
            }
            bias.splice(..end, [dc.as_str()]);
        }
        args = &bias;
        // Evaluate the bias separately so waveform positions (and current
        // amplitude scaling) remain relative to the waveform keyword.
        if let Some(i) = args
            .iter()
            .position(|s| super::is_waveform(s))
            .filter(|&i| i > 0)
        {
            let first = usize::from(args[0].eq_ignore_ascii_case("dc"));
            let value = args[first..i].join(" ");
            e.extend(["dc".into(), amplitude_text(&value)?]);
            args = &args[i..];
        }
        if let Some(fields) = fields {
            let (mag, phase) = ac_polar(&positional_values(fields, scope)?)?;
            excitation = Some((copies.apply(mag)?, phase));
        }
    }
    match (kind, args) {
        (b'e' | b'g', _) if poly.is_some() => {
            e.push("poly".into());
            for coefficient in args {
                e.push(if kind == b'g' {
                    scaled_text(coefficient)?
                } else {
                    numeric_text(coefficient, scope)?
                });
            }
        }
        (b'r' | b'c', [keyword, axes @ ..]) if keyword.eq_ignore_ascii_case("table") => {
            if axes.len() != 3 {
                return Err(error("expected TABLE (voltages) (kelvins) (values)"));
            }
            e.push("table".into());
            for (index, axis) in axes.iter().enumerate() {
                let group = axis
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .ok_or_else(|| error("expected parenthesized table vector"))?;
                let mut values = positional_values(&fields(group)?, scope)?;
                if index == 2 && m != 1. {
                    for value in &mut values {
                        *value = scaled(*value);
                    }
                }
                let text = values
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(" ");
                e.push(format!("({text})"));
            }
        }
        // Spectre scalar expressions are braced. A bare master names a
        // nominal already evaluated in the declaring instance's scope.
        (b'r' | b'l', [master]) if explicit_kind.is_some() && !master.starts_with('{') => {
            let model = &models[scope.model(master)?];
            let nominal = if kind == b'r' {
                model.value("res")
            } else {
                model.value("l").or_else(|| model.value("ind"))
            }
            .ok_or_else(|| error(format!("missing nominal value on {master}")))?;
            e.push(scaled(nominal).to_string());
        }
        (b'r', args) if args.contains(&"=") || args.iter().any(|v| lookup_model(v).is_some()) => {
            e = resistor_args(args, lookup_model, |v| scope.num(v))?;
            let start = e.len() % 2;
            scale_geometry(&mut e[start..], scope.local_geometry_factor())?;
            model_multiplier(&mut e, m, kind, None)?;
        }
        (b'f' | b'h', [control, gain @ ..]) => {
            // Like W, the branch name is local to this instance and cannot be
            // shared by compact runs. H divides its transresistance by m.
            let (paths, _) = flat.ok_or_else(|| error("missing controlling branch path"))?;
            e.push(scope.control_branch(control, paths));
            let gain = gain.join(" ");
            e.push(scaled_text(&gain)?);
        }
        (b'f' | b'h', []) => return Err(error("expected controlling branch and gain")),
        (b'w', [control, model, state @ ..]) => {
            // W stays outside compact primitive runs because the branch
            // reference belongs to this particular instance path.
            let (paths, _) = flat.ok_or_else(|| error("missing W instance path"))?;
            e.extend([
                scope.model(model)?.into(),
                scope.control_branch(control, paths),
            ]);
            e.extend(state.iter().map(|s| s.to_ascii_lowercase()));
        }
        (b't', params) => {
            for (key, value) in assignments(params)? {
                let text = if key == "ic" {
                    let [v1, i1, v2, i2] = tline_ic(&value, |v| scope.num(v))?;
                    format!("{v1},{i1},{v2},{i2}")
                } else {
                    numeric_text(&value, scope)
                        .map_err(|e| super::parameter_error(&key, &value, e))?
                };
                e.extend([key, text]);
            }
        }
        (b'm' | b'n', [model, rest @ ..]) => {
            let allow_off = kind == b'm' && explicit_kind.is_none();
            let mut params =
                device_params(rest, |key| allow_off && key.eq_ignore_ascii_case("off"))?;
            let mut wnflag = scope.wnflag();
            for (key, v) in &mut params {
                // Preserve string literals, including case and numeric-looking
                // contents, until the OSDI setter can check scope and type.
                if kind == b'n' && key != "wnflag" && v.starts_with('"') {
                    continue;
                }
                if !crate::expr::number(v).is_ok_and(f64::is_finite) {
                    // As on .model, a bare identifier can be a string if
                    // it does not resolve in the numeric parameter scope.
                    *v = match scope.num(v) {
                        Ok(x) => x.to_string(),
                        Err(_) if kind == b'n' && model_string(v) => {
                            format!("\"{}\"", v.trim_matches('\''))
                        }
                        Err(e) => return Err(super::parameter_error(key, v, e)),
                    };
                }
                if key == "wnflag" {
                    wnflag = parse_wnflag(super::number(v)?)?;
                }
            }
            let (selected, factor) = match mos.unwrap().1 {
                MosModel::Exact(binding) => {
                    let factor = if binding.scaled {
                        scope.local_geometry_factor()
                    } else {
                        1.
                    };
                    (binding.name.as_str(), factor)
                }
                MosModel::Family(family) => family.select(model, &params, wnflag, scope)?,
            };
            e.reserve_exact(1 + 2 * params.len());
            e.push(selected.into());
            for (k, v) in params {
                // WNFLAG controls model selection, not the native device law.
                if k != "wnflag" {
                    e.extend([k, v]);
                }
            }
            scale_geometry(&mut e[1..], factor)?;
            let defaults = models
                .get(selected)
                .filter(|card| !card.is_mos1())
                .map(|card| (card, scopes.get(selected)));
            model_multiplier(&mut e, m, kind, defaults)?;
        }
        (b'c' | b'd', [model, rest @ ..])
            if lookup_model(model).is_some() && rest.first() != Some(&"=") =>
        {
            e.push(scope.model(model)?.into());
            model_instance_args(kind, rest, &mut e, |s| scope.num(s))?;
            if kind == b'c' {
                capacitor_geometry(scope, cmd, &mut e, explicit_kind.is_some())?;
            }
            model_multiplier(&mut e, m, kind, None)?;
        }
        (b'c', [value, key, "=", ic]) if key.eq_ignore_ascii_case("ic") => {
            // Copies add capacitance but share the same initial voltage.
            e.extend([scaled_text(value)?, "ic".into(), numeric_text(ic, scope)?]);
        }
        (b'c' | b'l', args)
            if args
                .windows(2)
                .any(|w| w[1] == "=" && (kind == b'c' || !w[0].eq_ignore_ascii_case("ic"))) =>
        {
            // Keep the nominal and temperature coefficients together until
            // the operating temperature is known. A lone IC uses the folded
            // C/L paths, including the original current convention for L.
            let end = args.windows(2).position(|w| w[1] == "=").unwrap_or(0);
            let (pos, fields) = args.split_at(end);
            if !pos.is_empty() {
                e.push(numeric_text(&pos.join(" "), scope)?);
            }
            model_instance_args(kind, fields, &mut e, |s| scope.num(s))?;
            if explicit_kind == Some(b'c') {
                capacitor_geometry(scope, cmd, &mut e, true)?;
            }
            model_multiplier(&mut e, m, kind, None)?;
        }
        (b's' | b'd', params) if params.contains(&"=") => {
            let mut params: BTreeMap<_, _> = assignments(params)?.into_iter().collect();
            let defaults: &[(&str, f64)] = if kind == b's' {
                &[("ron", 1.), ("roff", 1e12), ("vt", 0.), ("vh", 0.)]
            } else {
                if let Some(local) = params.remove("m") {
                    let copies = scope
                        .num(&local)
                        .map_err(|e| super::parameter_error("m", &local, e))?;
                    m = combined_multiplier(scope.multiplier, copies)?;
                }
                if params.is_empty() {
                    // M alone leaves the bare diode's thermal voltage implicit.
                    &[]
                } else {
                    &[("is", 1e-14), ("vt", 0.02585)]
                }
            };
            for &(name, default) in defaults {
                if name == "roff" && !params.contains_key(name) {
                    // Resolve the default once all .options have been read.
                    e.push(String::new());
                    continue;
                }
                let value = params.remove(name).unwrap_or_else(|| default.to_string());
                e.push(numeric_text(&value, scope)?);
            }
            if let Some(k) = params.keys().next() {
                return Err(error(format!("unknown inline parameter {k}")));
            }
        }
        (b'j', [model, rest @ ..]) => {
            e.push(
                scope
                    .model(model)
                    .map_err(|_| error(format!("unknown JFET model {model}")))?
                    .into(),
            );
            let (params, copies) = super::jfet_args(rest, m, |v| scope.num(v))?;
            e.extend(params);
            m = copies;
        }
        (b'q', [model, rest @ ..]) => {
            e.push(scope.model(model)?.into());
            let (params, copies) = super::bjt_args(rest, m, |v| scope.num(v))?;
            e.extend(params);
            m = copies;
        }
        (b's', [model, state])
            if state.eq_ignore_ascii_case("on") || state.eq_ignore_ascii_case("off") =>
        {
            e.extend([scope.model(model)?.into(), state.to_ascii_lowercase()]);
        }
        (b's' | b'd' | b'o', [model]) => {
            e.push(scope.model(model)?.into());
        }
        (b'v' | b'i', [wave, rest @ ..]) if wave.eq_ignore_ascii_case("pat") => {
            let list = arglist(rest)?;
            let [high, low, delay, rise, fall, period, bits] = list.as_slice() else {
                return Err(error("expected PAT high low delay rise fall period bBITS"));
            };
            let levels = [
                copies.apply(scope.num(low)?)?,
                copies.apply(scope.num(high)?)?,
            ];
            let points = crate::Source::pat_points(
                bits.trim_start_matches(['b', 'B']).as_bytes(),
                levels,
                scope.num(delay)?,
                scope.num(period)?,
                scope.num(rise)?,
                scope.num(fall)?,
            )?;
            e.push("pwl".into());
            for (time, value) in points {
                e.extend([time.to_string(), value.to_string()]);
            }
        }
        (b'v' | b'i', [wave, rest @ ..]) if wave.eq_ignore_ascii_case("pwl") => {
            e.push("pwl".into());
            let args = pwl_args(rest, scope, |s| {
                if kind == b'i' {
                    scaled_text(s)
                } else {
                    numeric_text(s, scope)
                }
            })
            .map_err(|reason| error(format!("invalid independent source {cmd}: {reason}")))?;
            e.extend(args);
        }
        (b'v' | b'i', [wave, rest @ ..])
            if super::SOURCE_KEYWORDS.contains(&wave.to_ascii_lowercase().as_str()) =>
        {
            let start = e.len();
            e.push(wave.to_ascii_lowercase());
            let list = arglist(rest)?;
            let mut args = list.as_slice();
            while !args.is_empty() {
                let value = next_expression(&mut args)?;
                // Only current amplitudes scale. Keep all time, frequency
                // and phase arguments unchanged.
                let position = e.len() - start;
                let amplitude = match e[start].as_str() {
                    "am" => position <= 3,
                    _ => position <= 2,
                };
                e.push(if amplitude {
                    amplitude_text(&value)?
                } else {
                    numeric_text(&value, scope)?
                });
            }
            if copies != SourceMultiplier::ONE && e[start] == "am" && e.len() == start + 3 {
                e.push(copies.apply(1.)?.to_string()); // implicit unit modulation amplitude
            }
        }
        (b'l', _) => {
            let (l, ic) = inductor_args(args);
            e.push(scaled_text(&l)?);
            if let Some(ic) = ic {
                // Parallel copies share voltage and add their initial currents.
                let current = scope.num(&ic)? * m;
                e.extend(["ic".into(), current.to_string()]);
            }
        }
        (b'v' | b'i', [v]) => e.push(amplitude_text(v)?),
        (b'v' | b'i', _) => e.push(amplitude_text(&args.join(" "))?),
        (b'e', [v]) => e.push(numeric_text(v, scope)?),
        (b'e', _) => e.push(numeric_text(&args.join(" "), scope)?),
        (b'r' | b'c' | b'g', [v]) => e.push(scaled_text(v)?),
        (b'r' | b'c' | b'g', _) => e.push(scaled_text(&args.join(" "))?),
        _ => {
            let mut fields = args;
            while !fields.is_empty() {
                let value = next_expression(&mut fields)?;
                e.push(numeric_text(&value, scope)?);
            }
        }
    }
    // Keep M alongside folded scalar values for derivatives in card units.
    // Bare and inline diodes instead pass copies to the junction stamp,
    // which differentiates the per-copy IS. Named diodes carry M in args.
    let multiplier = if matches!(
        kind,
        b'i' | b'j' | b'q' | b's' | b'w' | b't' | b'o' | b'l' | b'g' | b'f' | b'h'
    ) || (matches!(kind, b'r' | b'c') && e.len() == 1)
        || (kind == b'c' && matches!(e.as_slice(), [_, key, _] if key == "ic"))
        || (kind == b'd' && matches!(e.len(), 0 | 2))
    {
        m
    } else {
        1.
    };
    Ok((
        SpiceElement {
            location: source.cloned(),
            name: match flat {
                Some((paths, _)) => scope.qualify(cmd, paths),
                None => cmd.to_ascii_lowercase(),
            },
            kind: char::from(kind),
            multiplier,
            nodes,
            args: e,
            ac: excitation.map(ac_phasor),
        },
        excitation,
    ))
}

#[cfg(test)]
mod tests {
    use super::{Path, SpiceTemplate, MAX_DEFINITION_DEPTH, MAX_EXPANSION_DEPTH};
    use crate::{linear::Backend, parse_spice_str, Result};
    use std::fmt::Write;

    #[test]
    fn noise_mil_bounds_keep_their_nondecimal_multiplier() -> Result<()> {
        let parse = |start: &str| {
            parse_spice_str(&format!("noise\n.noise v(out) Vin lin 2 {start} 1"), None)
        };
        let mil = parse("5mil")?.noise.unwrap().sweep.start;
        assert_ne!(mil, parse("5m")?.noise.unwrap().sweep.start);
        assert_eq!(mil, 5e-5 * 2.54);
        assert!(parse("5milHz").is_err());
        Ok(())
    }

    #[test]
    fn noise_frequency_scales_apply_only_to_bound_literals() -> Result<()> {
        let parse = |range: &str| {
            parse_spice_str(
                &format!("noise\n.param gain1gig=2\n.noise v(out) Vin lin {range}"),
                None,
            )
        };
        let expected = parse("2 1g 5g")?.noise.unwrap();
        for range in ["2 1gig * 1 5Gig", "2 500MegHz * gain1gig 5000000kohm 1"] {
            assert_eq!(parse(range)?.noise.unwrap(), expected);
        }
        for range in ["2Hz 1gig 5Gig", "2 1gig 5Gig 1Hz", "2 1gig 5Gig2"] {
            assert!(parse(range).is_err(), "{range}");
        }
        Ok(())
    }

    #[test]
    fn noise_summary_interval_leaves_the_sweep_unchanged() -> Result<()> {
        let parse = |tail: &str| {
            parse_spice_str(&format!("noise\n.noise v(out) Vin dec 1 1k 1k{tail}"), None)
        };
        let reference = parse("")?.noise.unwrap();
        for tail in [" 1", " 0", " * 1 10"] {
            assert_eq!(parse(tail)?.noise.unwrap(), reference);
        }
        for tail in [" -1", " 0.5", " junk", " 1 2"] {
            assert!(parse(tail).is_err(), "{tail}");
        }
        for card in [".ac", ".sens v(out) ac", ".stb Vin"] {
            assert!(parse_spice_str(&format!("bad grid\n{card} dec 1 1k 1k 1"), None).is_err());
        }
        Ok(())
    }

    // The nested leaf sees the wrapper's replacement for nch.1 and inherits nch.2.
    // Equal-width siblings must bind distinct local models even when the compact
    // expansion reuses a template. Mtop must still see the original nch.1.
    // Match the two dialects' channel modulation and capacitances for DC and AC.
    const SPICE_ARRAY: &str = ".param offset=-0.0
Va a 0 1
Vb b 0 1
Vc c 0 1
Vd d 0 1
Ve e 0 1
Xleft a wrapper width=1u
Xedge b wrapper
Xright c wrapper width=3u
Xrepeat e wrapper width=1u
Mtop d d 0 0 nch l=1u w=1u
.subckt wrapper p width=2u
Xinner p leaf size={width}
.subckt leaf q size=4u
Mfet q q 0 0 nch l=1u w={size}
.ends leaf
.model nch.1 nmos level=1 lmin=0 lmax=1u wmin=0 wmax=2u vto={offset} kp=100u lambda=0 cgso=1u
.ends wrapper
.model nch.1 nmos level=1 lmin=0 lmax=1u wmin=0 wmax=2u vto=0.5 kp=100u lambda=0
.model nch.2 nmos level=1 lmin=0 lmax=1u wmin=2u wmax=3u vto=0.25 kp=100u lambda=0";

    const SPECTRE_ARRAY: &str = "simulator lang=spectre
parameters offset=-0.0
Va (a 0) vsource dc=1
Vb (b 0) vsource dc=1
Vc (c 0) vsource dc=1
Vd (d 0) vsource dc=1
Ve (e 0) vsource dc=1
Xleft (a) wrapper width=1u
Xedge (b) wrapper
Xright (c) wrapper width=3u
Xrepeat (e) wrapper width=1u
Mtop (d d 0 0) nch l=1u w=1u
subckt wrapper (p) width=2u
Xinner (p) leaf size=width
subckt leaf (q) size=4u
Mfet (q q 0 0) nch l=1u w=size
ends leaf
model nch.1 mos1 lmin=0 lmax=1u wmin=0 wmax=2u vto=offset kp=100u lambda=0 cox=0 cgso=1u cgdo=0 cgbo=0 cj=0
ends wrapper
model nch.1 mos1 lmin=0 lmax=1u wmin=0 wmax=2u vto=0.5 kp=100u lambda=0 cox=0 cgso=0 cgdo=0 cgbo=0 cj=0
model nch.2 mos1 lmin=0 lmax=1u wmin=2u wmax=3u vto=0.25 kp=100u lambda=0 cox=0 cgso=0 cgdo=0 cgbo=0 cj=0";

    fn hierarchy_templates(spice: &str, spectre: &str) -> Result<[SpiceTemplate; 2]> {
        let lines = super::logical_lines(spice, Path::new("bins.sp"), false)?;
        let spectre = SpiceTemplate::spectre(
            spectre,
            Path::new("bins.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .expect("Spectre language header");
        Ok([SpiceTemplate::from_stream(lines)?, spectre])
    }

    #[test]
    fn issue_947_inherited_nominals_follow_each_declaring_instance() -> Result<()> {
        let template = SpiceTemplate::spectre(
            "simulator lang=spectre
subckt outer (p) scale=2
simulator lang=spice
.model rm res res={scale*1k}
.model lm l l={scale}
simulator lang=spectre
subckt inner (q) scale=10
load (q 0) rm m=2
coil (q 0) lm
override (q 0) rm r=scale
ends inner
x1 (p) inner
ends outer
xa (a) outer
xb (b) outer scale=4",
            Path::new("nominals.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .unwrap();
        for deck in [template.point(0)?, template.point_flat(0)?] {
            let values = deck
                .elements()
                .iter()
                .map(|e| e.args[0].parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(values, [1000., 2., 10., 2000., 4., 10.]);
        }
        Ok(())
    }

    #[test]
    fn sweep_compaction_preserves_forward_nested_terminal_paths() -> Result<()> {
        let lines = super::logical_lines(
            ".param r=1k
.step param r list 1k 2k
Rtop x1.x2.net.a 0 {r}
X1 in parent
.subckt parent p
X2 p leaf
.ends
.subckt leaf q
Rleaf q net.a 1k
.ends",
            Path::new("paths.sp"),
            false,
        )?;
        let template = SpiceTemplate::from_stream(lines)?;
        for deck in [template.point(0)?, template.point_flat(1)?] {
            let devices = deck.elements();
            assert_eq!(devices[0].nodes[0], "x1.x2.net%2ea");
            assert_eq!(devices[0].nodes[0], devices[1].nodes[1]);
        }
        Ok(())
    }

    #[test]
    fn issue_976_relative_controls_distinguish_paths_and_literal_names() -> Result<()> {
        let deck = super::parse_untitled(
            "Xtop in parent
.subckt parent a
F1 out 0 v.x1.vs 1
H1 b 0 x1.vs 1k
W1 a out V.X1.VS wm
.model wm csw ron=1
F2 out 0 v.local 1
V.local a b 0
X1 a child
.ends
.subckt child p
Vs p m 0
R1 m 0 1k
.ends",
        )?;
        let devices = deck.elements();
        assert_eq!(devices[0].args[0], "xtop.x1.vs");
        assert_eq!(devices[1].args[0], "xtop.x1.vs");
        assert_eq!(devices[2].args[1], "xtop.x1.vs");
        assert_eq!(devices[3].args[0], "xtop.v%2elocal");
        Ok(())
    }

    #[test]
    fn individually_grouped_terminals_match_plain_pins() -> Result<()> {
        let deck = parse_spice_str(
            "separate pin groups
             V1 (in) (0) (1)
             R1 in (out) 1k
             R2 (out) (0) (500+500)
             L2 (out) (0) 1m
             D2 (out) (0) dm
             G1 (out 0) (in 0) 2m
             M1 (out) (in) (0) (0) nch (w=2u l=1u)
             M2 (out in) (0 0) nch w (1u + 1u) * 2 l 1u
             .model nch nmos level=1
             .model dm d",
            None,
        )?;
        let elements = deck.elements();
        assert_eq!(elements[0].nodes, ["in", "0"]);
        assert_eq!(elements[1].nodes, ["in", "out"]);
        for element in &elements[2..5] {
            assert_eq!(element.nodes, ["out", "0"]);
        }
        assert_eq!(elements[2].args, ["1000"]);
        assert_eq!(elements[5].nodes, ["out", "0", "in", "0"]);
        assert_eq!(elements[6].nodes, ["out", "in", "0", "0"]);
        assert_eq!(elements[7].nodes, elements[6].nodes);
        assert_eq!(elements[7].args[2].parse::<f64>().unwrap(), 4e-6);
        Ok(())
    }

    #[test]
    fn malformed_headers_and_grouped_pins_return_errors() {
        for source in [
            ".param",
            ".subckt (a b)\n.ends",
            ".subckt cell (a=b)\n.ends",
            ".subckt cell a\nR1 (m=2)\n.ends\nX1 p cell",
            ".subckt cell a A\n.ends",
            ".subckt cell a\n.ends\n.subckt CELL b\n.ends",
            ".subckt cell p params: x=\n.ends",
            ".subckt cell p\n.ends\nX1 p cell m=",
            ".subckt cell p\nQ1 (m=2)\n.ends\nX1 a cell",
            ".global",
        ] {
            assert!(
                parse_spice_str(&format!("invalid\n{source}"), None).is_err(),
                "{source}"
            );
        }
        assert!(crate::parse_netlist("Q1 (m=2)").is_err());
    }

    #[test]
    fn ungrouped_comparisons_and_function_assignments() -> Result<()> {
        let deck = parse_spice_str(
            "comparisons
             .param a=2 b=a==2?3:4 c=a != b ? 5 : 0 d=b<=c?6:7
             .model plate c cap=max(a,b)
             C1 out 0 plate m=int(1.5)
             R1 out 0 {c+d}",
            None,
        )?;
        assert_eq!(deck.models["plate"].value("cap"), Some(3.));
        assert_eq!(deck.elements()[0].args, ["plate", "m", "1"]);
        assert_eq!(deck.elements()[1].args, ["11"]);
        Ok(())
    }

    #[test]
    fn issue_407_local_scale_applies_to_inherited_bins_without_leaking_to_siblings() -> Result<()> {
        let text = ".options scale=1u
.model nch.1 nmos level=1 lmin=0 lmax=1u wmin=0 wmax=2u
.model nch.2 nmos level=1 lmin=0 lmax=1u wmin=2u wmax=4u
.model plate c cj=1
.subckt cell d unit=1u
M1 d d 0 0 nch l=1 w=3 ad=4
M2 d d 0 0 nch.1 l=1 w=3 ad=4
C1 d 0 plate l=1 w=3
.options scale={unit}
.ends
Xnormal a cell
Xsmall b cell unit=0.5u
Mtop c c 0 0 nch l=1 w=3";
        let lines = super::logical_lines(text, Path::new("scale.sp"), false)?;
        let template = SpiceTemplate::from_stream(lines)?;
        for deck in [template.point(0)?, template.point_flat(0)?] {
            let elements = deck.elements();
            assert_eq!(elements[0].args[0], "nch%2e2");
            assert_eq!(
                elements[3].args,
                ["nch%2e1", "l", "0.5", "w", "1.5", "ad", "1"]
            );
            assert_eq!(elements[4].args, elements[3].args);
            assert_eq!(elements[5].args, ["plate", "l", "0.5", "w", "1.5"]);
            assert_eq!(elements[6].args[0], "nch%2e2");
            assert_eq!(deck.options["scale"], "1u");
        }
        Ok(())
    }

    #[test]
    fn nested_mos1_bins_resolve_in_the_declaring_scope() -> Result<()> {
        for t in hierarchy_templates(SPICE_ARRAY, SPECTRE_ARRAY)? {
            for deck in [t.point(0)?, t.point_flat(0)?] {
                let devices = &deck.elements()[5..];
                let expected = [
                    ("xleft.xinner.mfet", "a", "xleft.nch%2e1"),
                    ("xedge.xinner.mfet", "b", "nch%2e2"),
                    ("xright.xinner.mfet", "c", "nch%2e2"),
                    ("xrepeat.xinner.mfet", "e", "xrepeat.nch%2e1"),
                    ("mtop", "d", "nch%2e1"),
                ];
                assert_eq!(devices.len(), expected.len());
                for (device, (name, node, model)) in devices.iter().zip(expected) {
                    assert_eq!(device.name, name);
                    assert_eq!(device.nodes, [node, node, "0", "0"]);
                    assert_eq!(device.args[0], model);
                }
                let local = &deck.models["xleft.nch%2e1"];
                let vto = local.value("vto").unwrap();
                assert_eq!(vto.to_bits(), (-0.0_f64).to_bits());
            }
        }
        Ok(())
    }

    fn assert_expansion_error(template: &SpiceTemplate, location: &str, message: &str) {
        for result in [template.point(0), template.point_flat(0)] {
            let err = result.unwrap_err().to_string();
            assert!(err.contains(location) && err.contains(message), "{err}");
        }
    }

    #[test]
    fn nested_mos1_gap_cannot_fall_back_to_a_shadowed_member() -> Result<()> {
        // Narrow only the wrapper's nch.1. The global nch.1 would fit W=1u.
        let [spice, spectre] = hierarchy_templates(
            &SPICE_ARRAY.replacen("wmax=2u", "wmax=0.5u", 1),
            &SPECTRE_ARRAY.replacen("wmax=2u", "wmax=0.5u", 1),
        )?;
        assert_expansion_error(&spice, "bins.sp:15:", "bin gap for nch");
        assert_expansion_error(&spectre, "bins.scs:16:", "bin gap for nch");
        Ok(())
    }

    #[test]
    fn nested_mos1_dc_and_ac_are_bit_identical_across_dialects_and_workers() -> Result<()> {
        let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e6).collect();
        let run = |input, workers| -> Result<_> {
            let circuit = crate::parse_netlist(input)?;
            circuit.set_osdi_workers(workers);
            let x = circuit.dc(0., &Backend::Auto)?;
            let current = |name| x[circuit.branch(name).unwrap().0];
            assert_eq!(current("va").to_bits(), current("ve").to_bits());
            assert!(current("vc") < current("vb") && current("vb") < current("va"));
            assert!(current("va") < current("vd") && current("vd") < 0.);
            let dc = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
            let drive = circuit.branch("va").unwrap().0;
            let ac = circuit.map_ac_frequencies_ref(
                &grid,
                Some("va"),
                workers,
                &Backend::Auto,
                |p| {
                    // The local bin adds gate overlap capacitance at the driven node.
                    assert!(p.x[drive].im < 0.);
                    p.x.iter()
                        .map(|z| [z.re.to_bits(), z.im.to_bits()])
                        .collect::<Vec<_>>()
                },
            )?;
            Ok((dc, ac))
        };
        let reference = run(SPICE_ARRAY, 1)?;
        assert_eq!(run(SPICE_ARRAY, 20)?, reference);
        for workers in [1, 20] {
            assert_eq!(run(SPECTRE_ARRAY, workers)?, reference);
        }
        Ok(())
    }

    #[test]
    fn nested_call_uses_the_local_forward_declaration_even_on_arity_error() -> Result<()> {
        let [spice, spectre] = hierarchy_templates(
            "Xtop a wrapper
             .subckt wrapper p
             Xbad p leaf
             .subckt leaf a b
             .ends leaf
             .ends wrapper
             .subckt leaf a
             .ends leaf",
            "simulator lang=spectre
             Xtop (a) wrapper
             subckt wrapper (p)
             Xbad (p) leaf
             subckt leaf (a b)
             ends leaf
             ends wrapper
             subckt leaf (a)
             ends leaf",
        )?;
        let message = "xbad: port count mismatch for leaf: expected 2, got 1";
        assert_expansion_error(&spice, "bins.sp:3:", message);
        assert_expansion_error(&spectre, "bins.scs:4:", message);
        Ok(())
    }

    #[test]
    fn gf180mcu_scaled_finger_width_rebinds_aliases_at_bin_edge() -> Result<()> {
        for (alias, family, kind) in [
            ("NFET_03V3", "nmos_3p3", "nmos"),
            ("PFET_03V3", "pmos_3p3", "pmos"),
            ("NFET_06V0", "nmos_6p0", "nmos"),
            ("PFET_06V0", "pmos_6p0", "pmos"),
            ("NFET_06V0_NVT", "nmos_6p0_nat", "nmos"),
        ] {
            let cards = format!(
                ".option scale=1u
.step param width list 1.5 2
.model {family}.01 {kind} level=54 lmin=1u lmax=3u wmin=.5u wmax=1u
.model {family}.02 {kind} level=54 lmin=1u lmax=3u wmin=1u wmax=2u
Xauto d g GND 0 GF180MCU_FD_PR__{alias} l=2 w={{width}} nf=2
Mfixed d g GND 0 GF180MCU_FD_PR__{alias}.01 l=2 w={{width}} nf=2"
            );
            let template = super::SpiceTemplate::from_lines(
                cards
                    .lines()
                    .map(|text| super::SpiceLine {
                        text: text.into(),
                        source: None,
                    })
                    .collect(),
            )?;
            for (point, bin) in [(0, "01"), (1, "02"), (0, "01")] {
                for deck in [template.point(point)?, template.point_flat(point)?] {
                    let elements = deck.elements();
                    assert_eq!(elements.len(), 2);
                    assert_eq!(elements[0].nodes, ["d", "g", "0", "0"]);
                    assert_eq!(elements[0].args[0], format!("{family}%2e{bin}"));
                    assert_eq!(elements[1].args[0], format!("{family}%2e01"));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn deeply_nested_definitions_report_the_opening_card() {
        let mut text = String::from("definitions\n");
        for i in 0..1000 {
            writeln!(text, ".subckt c{i} p").unwrap();
        }
        text.push_str(&".ends\n".repeat(1000));
        let err = parse_spice_str(&text, None).unwrap_err().to_string();
        let line = MAX_DEFINITION_DEPTH + 2;
        assert!(
            err.contains(&format!(
                "<input>:{line}: subcircuit definition nesting exceeds maximum depth"
            )),
            "{err}"
        );
    }

    #[test]
    fn forward_calls_resume_in_card_order_after_129_levels() -> Result<()> {
        let mut text = String::from("chain\nXtop n c0\nRafter n 0 2\n");
        for i in 0..128 {
            writeln!(text, ".subckt c{i} p\nXnext p c{}\n.ends", i + 1).unwrap();
        }
        text.push_str(".subckt c128 p\nR1 p 0 1\n.ends");
        let deck = parse_spice_str(&text, None)?;
        let elements = deck.elements();
        assert_eq!(elements.len(), 2);
        assert_eq!(elements[0].name, format!("xtop.{}r1", "xnext.".repeat(128)));
        assert_eq!(elements[1].name, "rafter");
        Ok(())
    }

    #[test]
    fn expansion_checks_cycles_before_the_depth_limit() -> Result<()> {
        // Sibling definitions keep the definition depth at one.
        let mut text = String::from("instances\nXroot p c0\n");
        for i in 0..MAX_EXPANSION_DEPTH - 1 {
            writeln!(text, ".subckt c{i} p\nXnext p c{}\n.ends", i + 1).unwrap();
        }
        writeln!(text, ".subckt c{} p", MAX_EXPANSION_DEPTH - 1).unwrap();
        let line = text.lines().count() + 1;
        let depth = super::super::expr::MAX_EXPRESSION_DEPTH;
        let expr = format!("{}1{}", "(".repeat(depth), ")".repeat(depth));
        let deck = parse_spice_str(&format!("{text}R1 p 0 {expr}\n.ends"), None)?;
        assert_eq!(deck.elements().len(), 1);
        for (target, reason) in [
            ("c0", "recursive subcircuit cycle at xlast (c0)"),
            (
                "leaf",
                "subcircuit expansion at xlast (leaf) exceeds maximum depth",
            ),
        ] {
            let deck = format!("{text}Xlast p {target}\n.ends\n.subckt leaf p\n.ends");
            let err = parse_spice_str(&deck, None).unwrap_err().to_string();
            assert!(err.contains(&format!("<input>:{line}: {reason}")), "{err}");
        }
        Ok(())
    }

    #[test]
    fn binary_subcircuit_fanout_is_bounded_by_total_calls() -> Result<()> {
        // 30 levels of two calls each stays far below the depth limit but
        // would flatten to 2^30 leaves without a total-call budget.
        let mut text = String::from("bomb\nV1 a 0 1\nXtop a 0 c0\n");
        for i in 0..30 {
            writeln!(
                text,
                ".subckt c{i} p n\nXa p n c{}\nXb p n c{}\n.ends",
                i + 1,
                i + 1
            )
            .unwrap();
        }
        text.push_str(".subckt c30 p n\nR1 p n 1k\n.ends\n");
        let err = parse_spice_str(&text, None).unwrap_err().to_string();
        assert!(
            err.contains("subcircuit expansion exceeds maximum of"),
            "{err}"
        );
        // A modest legitimate fanout (2^10 leaves) still flattens.
        let mut ok = String::from("fanout\nV1 a 0 1\nXtop a 0 c0\n");
        for i in 0..10 {
            writeln!(
                ok,
                ".subckt c{i} p n\nXa p n c{}\nXb p n c{}\n.ends",
                i + 1,
                i + 1
            )
            .unwrap();
        }
        ok.push_str(".subckt c10 p n\nR1 p n 1k\n.ends\n");
        let deck = parse_spice_str(&ok, None)?;
        assert_eq!(deck.elements().len(), 1 + (1 << 10));
        Ok(())
    }

    #[test]
    fn unresolved_shadow_and_override_errors_preserve_source_lines() {
        for (instance, expected) in [
            (
                "X1 p cell",
                "<input>:6: <input>:4: circular .param dependency at a",
            ),
            (
                "X1 p cell a=missing",
                "<input>:6: undefined parameter missing",
            ),
        ] {
            let text = format!(
                "shadow\n.param a=1\n.subckt cell p a=2\n.param a={{a+1}}\n.ends\n{instance}"
            );
            let err = parse_spice_str(&text, None).unwrap_err();
            let crate::api::AmsError::ProtocolViolation(msg) = err else {
                panic!("unexpected error: {err}");
            };
            assert_eq!(msg, expected);
        }
    }

    #[test]
    fn transient_window_reports_the_invalid_bound() {
        for (args, rule, values) in [
            ("1n 0", "tstop must be positive", "tstop=0e0"),
            ("1n -2n", "tstop must be positive", "tstop=-2e-9"),
            (
                "1n 2n {1n+1n}",
                "tstart must be less than tstop",
                "tstart=2e-9 tstop=2e-9",
            ),
            (
                "1n 2n 3n",
                "tstart must be less than tstop",
                "tstart=3e-9 tstop=2e-9",
            ),
            ("0 2n", "tstep must be positive", "tstep=0e0"),
            ("-1n 2n", "tstep must be positive", "tstep=-1e-9"),
            ("1n 2n -1n", "tstart must be nonnegative", "tstart=-1e-9"),
            ("1n 2n 0 0", "tmax must be positive", "tmax=0e0"),
        ] {
            let err = parse_spice_str(&format!("time bounds\n.tran {args}"), None).unwrap_err();
            let crate::api::AmsError::ProtocolViolation(msg) = err else {
                panic!("unexpected error for .tran {args}: {err}");
            };
            assert!(
                msg.contains("<input>:2") && msg.contains(rule) && msg.contains(values),
                "{msg}"
            );
        }
    }

    #[test]
    fn transient_window_accepts_start_just_before_stop() -> Result<()> {
        let deck = parse_spice_str("time bounds\n.tran 1 1 0.9999999999999999 0.5", None)?;
        assert_eq!(deck.tran, Some((1., 1.)));
        assert_eq!(deck.tran_start, 1_f64.next_down());
        assert_eq!(deck.transient_config()?.max_step, 0.5);
        Ok(())
    }

    #[test]
    fn transient_window_is_rechecked_after_deck_edits() -> Result<()> {
        let mut deck = parse_spice_str("time bounds\n.tran 1 2", None)?;
        assert_eq!(deck.tran_start, 0.);
        assert_eq!(deck.transient_config()?.max_step, 1.);
        for (step, stop, start, field) in [
            (1., 0., 0., "tstop"),
            (1., 2., 2., "tstart"),
            (0., 2., 0., "tstep"),
            (1., f64::INFINITY, 0., "tstop"),
            (f64::NAN, 2., 0., "tstep"),
        ] {
            deck.tran = Some((step, stop));
            deck.tran_start = start;
            let err = deck.transient_config().unwrap_err();
            assert!(err.to_string().contains(field), "{err}");
        }
        Ok(())
    }

    #[test]
    fn passive_model_names_do_not_shadow_bare_parameter_values() -> Result<()> {
        let path =
            crate::native::temp_dir().join(format!("zams-passives-{}.sp", std::process::id()));
        std::fs::write(
            &path,
            "passive parameter scope
.param rm=2k
.model rm R(r=1k)
.model cl C(cap=5n)
.subckt load a b rm=2k cl=2n
R1 a b RM
C1 b 0 cl
C2 b 0 cl c=4n
R3 a b rm m=2
C3 b 0 CL m=2
R4 a b rm tc1=0.01
R5 a b rm r=4k m=2
.ends
X1 in out load rm=3k cl=1n
R2 in 0 rm
.step param rm list 1k 3k 9k
.end",
        )
        .unwrap();
        let template = SpiceTemplate::from_file(&path);
        std::fs::remove_file(path).unwrap();
        let template = template?;
        for (index, stepped) in ["1000", "3000", "9000"].into_iter().enumerate() {
            for deck in [template.point(index)?, template.point_flat(index)?] {
                let elements = deck.elements();
                assert_eq!(elements[0].args, ["3000"]);
                assert_eq!(elements[3].args, ["1500"]);
                assert_eq!(elements[5].args, ["3000", "tc1", "0.01"]);
                assert_eq!(elements[6].args, ["rm", "r", "4000", "m", "2"]);
                assert_eq!(elements[7].args, [stepped]);
                let circuit = deck.builtin_builder()?.build()?;
                let caps: Vec<_> = circuit.fixed_capacitors().iter().map(|c| c.2).collect();
                assert_eq!(caps, [1e-9, 4e-9, 2e-9]);
            }
        }
        Ok(())
    }

    #[test]
    fn flat_passive_parameters_preserve_explicit_model_values() -> Result<()> {
        let cards = ".param rm=3k cl=1n
.model rm R(r=1k)
.model cl C(cap=5n)
.model pi R(r=2k)
I1 0 a 1m
R1 a 0 RM
I2 0 b 1m
R2 b 0 rm m=2
I3 0 c 1m
R3 c 0 rm 4k
I4 0 d 1m
R4 d 0 pi
C1 a 0 CL
C2 b 0 cl m=2
C3 c 0 cl cap=4n";
        let deck = parse_spice_str(&format!("flat passives\n{cards}"), None)?;
        for circuit in [
            crate::parse_netlist(cards)?,
            deck.builtin_builder()?.build()?,
        ] {
            let x = circuit.dc(0., &Backend::Auto)?;
            for (name, expected) in [("a", 3.), ("b", 1.5), ("c", 4.), ("d", 2.)] {
                assert!((x[circuit.node(name).unwrap().0] - expected).abs() < 1e-12);
            }
            let caps: Vec<_> = circuit.fixed_capacitors().iter().map(|c| c.2).collect();
            assert_eq!(caps, [1e-9, 2e-9, 4e-9]);
        }
        Ok(())
    }

    #[test]
    fn source_step_leaves_same_named_parameter_in_scope() -> Result<()> {
        let text = ".param V2=1000 copy={V2}
V2 out 0 9
R1 aux 0 {V2}
.step V2 list 1 2";
        let template = super::SpiceTemplate::from_lines(
            text.lines()
                .map(|line| super::SpiceLine {
                    text: line.into(),
                    source: None,
                })
                .collect(),
        )?;
        for (index, value) in ["1", "2"].into_iter().enumerate() {
            for deck in [template.point(index)?, template.point_flat(index)?] {
                assert_eq!(deck.parameters["v2"], 1000.);
                assert_eq!(deck.parameters["copy"], 1000.);
                assert_eq!(deck.elements()[0].args, [value]);
                assert_eq!(deck.elements()[1].args, ["1000"]);
            }
        }
        Ok(())
    }

    #[test]
    fn control_end_aliases_resume_circuit_parsing() -> Result<()> {
        for end in [".endc", ".EndCtl", ".ENDCONTROL"] {
            let cards = format!("V1 a 0 1\n.control\nop\n{end} $done\nR1 a 0 1k\n.end");
            let deck = parse_spice_str(&format!("title\n{cards}"), None)?;
            let mixed = parse_spice_str(&format!("simulator lang=spice\n{cards}"), None)?;
            for circuit in [
                crate::parse_netlist(&cards)?,
                deck.builtin_builder()?.build()?,
                mixed.builtin_builder()?.build()?,
            ] {
                let x = circuit.dc(0., &Backend::Auto)?;
                assert!((x[circuit.branch("v1").unwrap().0] + 1e-3).abs() < 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn wrdata_binds_a_later_control_in_both_readers() -> Result<()> {
        let text = "* current-controlled switch
.options switch=branch
.param trip=0.5m
.model wm csw(ron=100 roff=1g it={trip} ih=0.1m)
Wrdata out 0 Vsense wm OFF
.control
wrdata results.dat v(out)
quit
.endc
Rusage in out 900
V1 in 0 1
Vsense src 0 0
I1 0 src 1m";
        let deck = parse_spice_str(text, None)?;
        let run = |mut c: crate::Circuit| -> Result<_> {
            let branch = c.branch("wrdata").unwrap().0;
            let x = c.operating_point(None, None, &Backend::Auto)?;
            assert!((x[branch] - 1e-3).abs() < 1e-15);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(
            run(crate::parse_netlist(text)?)?,
            run(unsafe { deck.build_circuit()? })?
        );
        Ok(())
    }

    #[test]
    fn analysis_names_are_elements_outside_control_in_both_languages() -> Result<()> {
        for header in ["analysis names", "simulator lang=spice"] {
            let text = format!(
                "{header}
Vin in 0 5
.control
DC Vin 5 5 1
tran 10n 500n
stb Vin lin 1 1 1
.endc
Dc out 0 dm
Tran in 0 out 0 z0=50 td=1n
Stb in out in 0 sw
.model dm d(is=1e-14)
.model sw sw(ron=1 roff=1g)"
            );
            let deck = parse_spice_str(&text, None)?;
            assert_eq!(deck.dc.as_ref().unwrap().source, "vin");
            assert_eq!(deck.dc_origin.as_ref().unwrap().line, 4);
            assert_eq!(deck.tran, Some((1e-8, 5e-7)));
            assert_eq!(deck.stb.as_ref().unwrap().probe, "vin");
            let kinds: Vec<_> = deck
                .elements()
                .iter()
                .map(|e| (e.name.as_str(), e.kind))
                .collect();
            assert_eq!(
                kinds,
                [("vin", 'v'), ("dc", 'd'), ("tran", 't'), ("stb", 's')]
            );
        }
        Ok(())
    }

    #[test]
    fn short_diode_checks_model_scope_and_other_terminal_uses() -> Result<()> {
        for tail in ["Dm", "Dm m=2"] {
            let src = format!("* junction\nV1 a 0 1\nD1 a {tail}\n.model dm D");
            for err in [
                parse_spice_str(&src, None).unwrap_err(),
                crate::parse_netlist(&src).unwrap_err(),
            ] {
                let message = err.to_string();
                assert!(
                    message.contains(":3:") && message.contains("missing diode node"),
                    "{message}"
                );
            }
            let connected = format!("{src}\nR1 DM 0 1k");
            crate::parse_netlist(&connected)?;
            parse_spice_str(&connected, None)?;
        }
        let text = ".model dm d
.subckt cell a
DC a DM
.ends
X1 out cell";
        for (extra, valid) in [
            ("", false),
            ("R1 dm 0 1k", true),
            (".model dm npn", true),
            ("D2 a 0 dm", false),
        ] {
            let src = text.replace(".ends", &format!("{extra}\n.ends"));
            let template = SpiceTemplate::from_stream(src.lines().map(|s| (s, None)))?;
            for result in [template.point(0), template.point_flat(0)] {
                assert_eq!(result.is_ok(), valid, "{extra}: {result:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn control_words_are_element_names_outside_control() -> Result<()> {
        let deck = parse_spice_str(
            "* command names
V1 in 0 1
Rusage in mid 1k
Set mid 0 in 0 sm
Quit in 0 0 qm
Wrdata out 0 Vsense wm
R2 in out 1k
Vsense src 0 0
I1 0 src 1m
.model sm sw(ron=1k roff=1g vt=0.5)
.model wm csw(ron=1k roff=1g it=0.5m)
.model qm npn
.control
set numdgt=17
op
wrdata wave.dat v(mid)
rusage
quit
.endc
.end",
            None,
        )?;
        assert!(deck.op);
        let names: Vec<_> = deck.elements().iter().map(|e| e.name.as_str()).collect();
        assert_eq!(
            names,
            ["v1", "rusage", "set", "quit", "wrdata", "r2", "vsense", "i1"]
        );
        let run = |workers| -> Result<_> {
            let mut c = unsafe { deck.build_circuit()? };
            c.set_osdi_workers(workers);
            let x = c.operating_point(None, None, &Backend::Auto)?;
            for node in ["mid", "out"] {
                assert!((x[c.node(node).unwrap().0] - 0.5).abs() < 1e-12);
            }
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }
}
