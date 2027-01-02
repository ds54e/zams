//! Expand file-relative SPICE includes and selected library sections.
pub(crate) mod commercial;
mod control;
pub(crate) mod vocabulary;
pub(crate) use vocabulary::Analysis;
pub(crate) mod disk;
pub(crate) mod parasitics;
mod pdk_path;
mod spiceinit;
use crate::{
    front::{bins, parameters, psp},
    Result,
};
pub(crate) use control::{
    ControlBlock, ControlState, Directive, Output as ControlOutput, PhaseUnits, WritePlot,
};
pub(crate) use spiceinit::{configure_startup, startup_args};
use std::io::Write as _;
use std::{
    borrow::Cow,
    collections::{btree_map::Entry, BTreeMap, BTreeSet, HashSet},
    fs,
    path::{Component, Path, PathBuf},
    sync::{Arc, Mutex, OnceLock},
};
use zams_solve::{SourceLine, SpiceComments, SpiceLine};

pub(crate) type IncludeTarget = (PathBuf, Option<String>);
pub(crate) type IncludeSite = (Arc<Path>, usize);
pub(crate) type IncludePaths = BTreeMap<IncludeSite, Vec<IncludeTarget>>;

// Yield and optimization supply their own objectives to the symbolic solver.
// Drop only reporting directives, keeping analysis cards and assertions.
pub(crate) fn study_output(line: &SpiceLine) -> bool {
    use vocabulary::{spice, Disposition, Scope};
    let Some(name) = split(&line.text).0.strip_prefix('.') else {
        return false;
    };
    let name = lowercase(name);
    matches!(name.as_ref(), "meas" | "measure")
        || spice(&name, Scope::Card) == Some(Disposition::Advisory)
}

/// Charge a repeated include for its lines and its own overhead. A short
/// chain of files that each include the next one twice grows exponentially.
pub(crate) fn replay_budget(used: usize, lines: usize) -> Result<usize> {
    check_replay(
        used.saturating_add(lines)
            .saturating_add(crate::spectre::REPLAY_OVERHEAD),
    )
}

fn check_replay(used: usize) -> Result<usize> {
    use crate::spectre::MAX_REPLAYED_LINES;
    if used > MAX_REPLAYED_LINES {
        return Err(format!(
            "repeated includes exceed the expansion limit of {MAX_REPLAYED_LINES} lines"
        )
        .into());
    }
    Ok(used)
}

// A tree's first visit to each target is free locally, but may be a
// repeat in the enclosing expansion. Keep those costs for cache hits.
#[derive(Clone, Default)]
pub(crate) struct IncludeReplay {
    targets: Arc<BTreeMap<IncludeTarget, usize>>,
    pub(crate) used: usize,
    pub(crate) exceeded: bool,
}

impl IncludeReplay {
    fn visit(&mut self, target: &IncludeTarget, lines: usize) -> Result<()> {
        if Arc::make_mut(&mut self.targets)
            .insert(target.clone(), lines)
            .is_some()
        {
            self.charge(lines)?;
        }
        Ok(())
    }

    pub(crate) fn charge(&mut self, lines: usize) -> Result<()> {
        self.used = replay_budget(self.used, lines).inspect_err(|_| self.exceeded = true)?;
        Ok(())
    }

    pub(crate) fn merge(&mut self, tree: &Self) -> Result<()> {
        self.used = check_replay(self.used.saturating_add(tree.used))
            .inspect_err(|_| self.exceeded = true)?;
        for (target, &lines) in tree.targets.iter() {
            self.visit(target, lines)?;
        }
        Ok(())
    }
}

// Only the active suffix starting at the repeated target forms the cycle.
// Keep enough of each path to distinguish identically named files.
pub(crate) fn include_cycle(stack: &[IncludeTarget], next: &IncludeTarget) -> Option<String> {
    let start = stack.iter().position(|key| key == next)?;
    let cycle = &stack[start..];
    let base = next
        .0
        .ancestors()
        .skip(1)
        .find(|dir| cycle.iter().all(|(path, _)| path.starts_with(dir)));
    let trace = cycle
        .iter()
        .chain([next])
        .map(|(path, section)| {
            let name = base
                .and_then(|dir| path.strip_prefix(dir).ok())
                .unwrap_or(path)
                .display();
            match section {
                Some(section) => format!("{name}[{section}]"),
                None => name.to_string(),
            }
        })
        .collect::<Vec<_>>()
        .join(" -> ");
    Some(format!("cyclic include or .lib: {trace}"))
}

// Keep CLI assignments separate until the active deck has established
// which names are parameters and which bare steps belong to sources.
#[derive(Clone)]
pub(crate) struct ParameterOverride {
    pub name: String,
    pub initial: f64,
    pub card: SpiceLine,
    /// Yield to the deck's own declaration of this name at every point.
    pub fallback: bool,
}

/// Reader decisions shared by deck parsing, control replay and sweep selection.
#[derive(Clone, Copy, Default)]
pub(crate) struct Invocation {
    pub(crate) sequential: bool,
    pub(crate) command: Option<&'static str>,
}

/// Which clauses to retain when an independent source specifies both.
/// The AC phasor is independent of this choice.
#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum SourceMode {
    #[default]
    Bias,
    Waveform,
    Both,
}

impl SourceMode {
    pub(crate) fn with_assertions(self, assertions: bool) -> Self {
        if assertions && self == Self::Bias {
            Self::Both
        } else {
            self
        }
    }
}

#[derive(Default)]
pub struct Cards {
    #[cfg(test)]
    pub(crate) snapshot: bool,
    pub(crate) stitched: crate::rc::stitch::Origins,
    pub(crate) stitches: Vec<crate::rc::stitch::Request>,
    pub(crate) invocation: Invocation,
    pub(crate) sets: Vec<ParameterOverride>,
    pub(crate) scalar_temp_override: Option<f64>,
    pub(crate) cli_dc: Option<crate::analysis::DcOverride>,
    pub(crate) pending_overrides: Option<Box<crate::deck::Overrides>>,
    pub(crate) sens_rc: Option<Arc<crate::deck::SensRc>>,
    /// Instance selections and IE defaults, kept separate from analog cards.
    pub(crate) view_errors: Vec<String>,
    pub(crate) cosim_config: Option<crate::front::views::Config>,
    /// Stable local draw namespace for a named analog island.
    pub(crate) draw_island: String,
    pub(crate) rows: Option<crate::rows::RowAxis>,
    pub(crate) pending_tables: Option<Box<crate::rows::Tables>>,
    pub analysis: Option<String>,
    // Bind sources for the initial solve without filtering Spectre sweeps.
    pub(crate) inventory_sweeps: bool,
    // A batch analysis absent from the base runs only where declared.
    pub(crate) alter_analysis: Option<Analysis>,
    // A case-local .control program selects one original .alter ordinal.
    pub(crate) alter_case: Option<usize>,
    // On an OP step, these cases measure their own DC sweep instead.
    pub(crate) op_sweep_cases: BTreeSet<usize>,
    // A lowered sweep already supplies the selected top-level DC analysis.
    pub dc_replaced: bool,
    // MC reduces an entire DC curve to one set of metrics per draw.
    pub(crate) scalar_dc: bool,
    // Preserve the element namespace when a batch .dc becomes a grid axis.
    pub(crate) dc_resistor: Option<String>,
    pub(crate) source_override: Option<SourceMode>,
    pub(crate) check_ie_invariance: bool,
    // Candidate local names of the one MC source. An island prefix can
    // also be an instance name until the deck has been elaborated.
    pub sampled_sources: Vec<String>,
    pub hb_spectrum: bool,
    pub(crate) mismatch: crate::spectre::MatchCard,
    pub meter_native_lines: bool,
    pub(crate) waves: crate::spectre::pwl::Files,
    pub title: String,
    pub(crate) original_cards: Vec<crate::compat::Card>,
    pub(crate) statistics: Option<Arc<crate::spectre::statistics::Statistics>>,
    pub(crate) spectre: Vec<crate::spectre::Template>,
    pub(crate) spectre_batch: Vec<crate::spectre::BatchAnalysis>,
    pub(crate) spectre_templates: Vec<Cards>,
    pub(crate) batch_source: Option<Arc<crate::spectre::BatchSource>>,
    // Native elaboration keeps the first card of each literal run here.
    // Its source location identifies the remaining borrowed physical lines.
    pub lines: Vec<SpiceLine>,
    pub(crate) replay: IncludeReplay,
    pub(crate) stream_rc: bool,
    pub(crate) rc_runs: BTreeMap<IncludeSite, (Arc<String>, std::ops::Range<usize>)>,
    pub(crate) full_lines: OnceLock<Vec<SpiceLine>>,
    pub(crate) mixed_functions: bool,
    pub(crate) mixed_option_origins: BTreeMap<String, SourceLine>,
    pub(crate) option_warnings: Arc<std::sync::Mutex<BTreeSet<String>>>,
    pub(crate) control: ControlState,
    pub(crate) batch_schedule: crate::batch_plan::Schedule,
    pub(crate) device_edits: BTreeMap<String, crate::batch_plan::DeviceEdits>,
    pub(crate) model_edits: BTreeMap<String, crate::batch_plan::DeviceEdits>,
    pub(crate) control_blocks: Vec<(usize, SourceLine)>,
    pub(crate) defer_controls: bool,
    pub(crate) control_sites: BTreeSet<IncludeSite>,
    pub has_control_output: bool,
    pub(crate) saves: BTreeMap<String, SaveSet>,
    pub inputs: BTreeSet<PathBuf>,
    // Retain include order and parser digests only for campaign identity.
    pub(crate) campaign_includes: Option<Vec<PathBuf>>,
    // A deferred directive may select a file already loaded at the top level.
    pub(crate) preloaded: CardCache,
    // Only cached includes need the path to each nested, deferred directive.
    pub(crate) include_paths: Option<IncludePaths>,
}

pub(crate) const RUN: &str = ".control run";

pub(crate) struct ControlRun {
    deck_analysis: bool,
    pub indices: Vec<usize>,
}

impl ControlRun {
    pub fn has_output(&self) -> bool {
        self.indices.len() > 1
    }

    // Group commands before dropping a bare run. Its measurements and
    // Fourier requests must not migrate to a neighboring transient.
    pub fn skip_deck_runs(runs: &mut Vec<Self>, skipped: &mut Vec<usize>) {
        runs.retain_mut(|run| {
            if run.deck_analysis {
                skipped.append(&mut run.indices);
            }
            !run.deck_analysis
        });
    }
}

// Index occurrences within a lexical section. Even a single plot stays at
// its original position, and a repeated include can contribute several plots.
pub(crate) fn take_control_runs<'a>(
    commands: impl Iterator<Item = (usize, &'a str)>,
) -> Vec<ControlRun> {
    let mut runs = Vec::new();
    for (index, text) in commands {
        let (cmd, args) = split(text);
        if cmd == ".tran" || text == RUN {
            runs.push(ControlRun {
                deck_analysis: text == RUN,
                indices: vec![index],
            });
        } else if let Some(run) = runs.last_mut().filter(|_| {
            cmd == ".four"
                || matches!(cmd, ".meas" | ".measure") && split(args).0.eq_ignore_ascii_case("tran")
        }) {
            run.indices.push(index);
        }
    }
    runs
}

// A bare run uses the deck's transient window. An explicit tran supplies
// its own, including its own startup mode. Ordinary output cards are shared.
pub(crate) fn control_mask<'a>(
    lines: impl Iterator<Item = &'a str>,
    runs: &[ControlRun],
    plot: usize,
) -> Vec<bool> {
    let explicit = runs.get(plot).is_some_and(|run| !run.deck_analysis);
    let mut keep: Vec<_> = lines
        .map(|line| line != RUN && (!explicit || !split(line).0.eq_ignore_ascii_case(".tran")))
        .collect();
    for (i, run) in runs.iter().enumerate() {
        for &index in &run.indices {
            keep[index] = i == plot;
        }
        if run.deck_analysis {
            keep[run.indices[0]] = false;
        }
    }
    keep
}

// Callers normalize backslashes first. Unix treats Windows drive prefixes
// as ordinary names, so reject those explicitly even on a Unix host.
fn below_root(path: &Path) -> bool {
    path.components().all(|part| match part {
        Component::CurDir => true,
        Component::Normal(name) => {
            !matches!(name.as_encoded_bytes(), [drive, b':', ..] if drive.is_ascii_alphabetic())
        }
        _ => false,
    })
}

/// Resolve data files relative to the declaring deck. On Unix a backslash
/// can be literal, so prefer an existing native name. Only reinterpret
/// relative paths, never drive-qualified, rooted or UNC paths.
pub(crate) fn deck_name<'a>(dir: &Path, name: &'a str) -> Cow<'a, str> {
    if cfg!(unix)
        && name.contains('\\')
        && !name.starts_with(['/', '\\'])
        && name.as_bytes().get(1) != Some(&b':')
        && matches!(dir.join(name).try_exists(), Ok(false))
    {
        return Cow::Owned(name.replace('\\', "/"));
    }
    Cow::Borrowed(name)
}

pub(crate) fn deck_path(dir: &Path, name: &str) -> PathBuf {
    match pdk_path::expand(dir, name) {
        Ok(Some(path)) => path,
        Ok(None) => dir.join(deck_name(dir, name).as_ref()),
        // The mixed reader reports canonicalization errors at the include
        // site. Never retry a rejected expansion as a literal filename.
        Err(_) => PathBuf::new(),
    }
}

// Lower each operand to one opaque path before include confinement and
// model loading. The declaring directory can itself contain whitespace.
pub(crate) fn pre_osdi(dir: &Path, args: &str) -> Result<Vec<String>> {
    let mut cards = Vec::new();
    let mut chars = args.chars().peekable();
    while let Some(first) = chars.peek() {
        if first.is_whitespace() {
            chars.next();
            continue;
        }
        let mut name = String::new();
        let mut quote = None;
        while let Some(c) = chars.next() {
            match c {
                // Preserve Windows separators and ordinary literal backslashes.
                '\\' => {
                    let escaped = chars.next_if(|&next| match quote {
                        Some(q) => next == q,
                        None => next.is_whitespace() || matches!(next, '\'' | '"'),
                    });
                    name.push(escaped.unwrap_or(c));
                }
                c if quote == Some(c) => quote = None,
                '\'' | '"' if quote.is_none() => quote = Some(c),
                c if quote.is_none() && c.is_whitespace() => break,
                _ => name.push(c),
            }
        }
        if quote.is_some() {
            return Err("pre_osdi: unterminated quoted file path".into());
        }
        if name.is_empty() {
            return Err("pre_osdi: empty file path".into());
        }
        cards.push(format!("pre_osdi {}", dir.join(name).display()));
    }
    if cards.is_empty() {
        return Err("pre_osdi requires at least one library path".into());
    }
    Ok(cards)
}

pub(crate) fn nport_path(token: &str, origin: &SourceLine) -> Result<PathBuf> {
    let dir = origin.file.parent().unwrap_or(Path::new("."));
    let name = deck_name(dir, token.trim_matches(['"', '\'']));
    crate::touchstone::filename(&name, origin)
}

pub(crate) fn file_arg(s: &str) -> Result<(&str, &str)> {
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

// Standalone cards have no pending continuation or section selector.
pub(crate) fn physical_card<'a>(raw: &'a str, state: Option<&mut PhysicalCards>) -> &'a str {
    match state {
        Some(state) => state.line(raw),
        None => SpiceComments::finish(PhysicalCards::default().line(raw)),
    }
}

#[derive(Default, Clone, Copy)]
pub(crate) struct PhysicalCards {
    comments: SpiceComments,
}

impl PhysicalCards {
    fn line<'a>(&mut self, raw: &'a str) -> &'a str {
        self.spice_line(raw, false)
    }

    pub(crate) fn spice_line<'a>(&mut self, raw: &'a str, continued: bool) -> &'a str {
        let raw = raw.trim();
        if !continued {
            let cmd = split(raw).0;
            // Discard the trailer before a backslash can continue .end.
            if cmd.eq_ignore_ascii_case(".end") {
                return cmd;
            }
            if cmd.eq_ignore_ascii_case("include") {
                return self.comments.line(raw, false, |i, comment| {
                    comment
                        || (raw[..i].ends_with(char::is_whitespace)
                            && is_bare_include(cmd, split(&raw[..i]).1))
                });
            }
        }
        self.comments.card(raw, continued)
    }
}

// Readers that act on a card immediately (includes and cell headers)
// need the full logical line before parsing its operands.
pub(super) fn fold_continuations<'a>(
    head: &'a str,
    lines: &mut std::iter::Peekable<impl Iterator<Item = (usize, &'a str)>>,
    state: &mut PhysicalCards,
) -> Cow<'a, str> {
    let mut text = Cow::Borrowed(head);
    while let Some(&(_, raw)) = lines.peek() {
        let mut next = *state;
        // The SPICE header shortcut also reads mixed-language includes.
        // Keep a pending file operand across comments after a backslash.
        let continued = text.ends_with('\\');
        let part = next.spice_line(raw, continued);
        if continued && !part.is_empty() && !part.starts_with('*') {
            text.to_mut().pop();
            append_continuation(text.to_mut(), part);
        } else if let Some(rest) = part.strip_prefix('+') {
            append_continuation(text.to_mut(), rest);
        } else if !part.is_empty() && !part.starts_with('*') {
            break;
        }
        *state = next;
        lines.next();
    }
    text
}

// In a DSPF device card, a separate $X=... token is a comment. A dollar
// inside a name and doubled hierarchy separators still belong to the name.
pub(crate) fn dspf_device_text<'a>(raw: &'a str, comments: &mut SpiceComments) -> &'a str {
    comments.trim_spice_comment(raw, raw.len(), |i| {
        i == 0 || raw[..i].ends_with(char::is_whitespace)
    })
}

pub(crate) fn section_name(s: &str) -> Result<&str> {
    let (name, rest) = file_arg(s)?;
    if name.is_empty() || !rest.is_empty() {
        return Err(format!("invalid .lib section {s}").into());
    }
    Ok(name)
}
pub(crate) fn top_level() -> impl FnMut(&str) -> bool {
    let mut depth = 0usize;
    move |cmd| {
        if cmd.eq_ignore_ascii_case(".subckt") {
            depth += 1;
        } else if cmd.eq_ignore_ascii_case(".ends") {
            depth = depth.saturating_sub(1);
        }
        depth == 0
    }
}

pub fn split(s: &str) -> (&str, &str) {
    let s = s.trim();
    let (head, rest) = s
        .split_once(char::is_whitespace)
        .map(|(a, b)| (a, b.trim_start()))
        .unwrap_or((s, ""));
    // Keep the entire predicate, including its opening delimiter. Parentheses
    // in device names, file arguments and other directives stay significant.
    if head.starts_with('.') {
        if let Some((cmd, _)) = head.split_once('(') {
            if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".elseif") {
                return s.split_at(cmd.len());
            }
        }
    }
    (head, rest)
}

// Consume one positional operand. Only separators at the boundary belong
// to the prefix, so commas in the remaining expression stay intact.
pub(crate) fn positional(s: &str) -> (&str, &str) {
    let separator = |c: char| c.is_whitespace() || c == ',';
    let s = s.trim_start_matches(separator);
    let (field, rest) = s.split_at(s.find(separator).unwrap_or(s.len()));
    (field, rest.trim_start_matches(separator))
}

pub(crate) fn positional_pair(s: &str) -> (&str, &str, &str) {
    let (p, rest) = positional(s);
    let (n, tail) = positional(rest);
    (p, n, tail)
}

pub(crate) fn lowercase(s: &str) -> Cow<'_, str> {
    if s.bytes().any(|b| b.is_ascii_uppercase()) {
        Cow::Owned(s.to_ascii_lowercase())
    } else {
        Cow::Borrowed(s)
    }
}

pub(crate) fn append_continuation(line: &mut String, rest: &str) {
    let rest = rest.trim();
    line.reserve(1 + rest.len());
    line.push(' ');
    line.push_str(rest);
}

// Both the ordinary and mixed-language SPICE readers check boundaries
// before binding parameters or expanding any X calls.
fn subckt_alias(cmd: &str) -> Option<&'static str> {
    if cmd.eq_ignore_ascii_case(".macro") {
        Some(".subckt")
    } else if cmd.eq_ignore_ascii_case(".eom") {
        Some(".ends")
    } else {
        None
    }
}

fn normalize_subckt_alias(card: &mut String) -> bool {
    if !card.starts_with('.') {
        return false;
    }
    let cmd = split(card).0;
    if let Some(canonical) = subckt_alias(cmd) {
        card.replace_range(..cmd.len(), canonical);
        return true;
    }
    false
}

#[derive(Default)]
pub(crate) struct Subckts {
    openings: Vec<(String, SourceLine)>,
    pending: Option<usize>,
}

impl Subckts {
    // The SPICE reader folds '+' lines in place. Wait for the whole
    // logical card before reading the header or the optional .ends name.
    fn flush(&mut self, lines: &mut [SpiceLine]) -> Result<()> {
        if let Some(index) = self.pending.take() {
            let line = &mut lines[index];
            normalize_subckt_alias(&mut line.text);
            let (cmd, args) = split(&line.text);
            let mislabeled = cmd.eq_ignore_ascii_case(".ends")
                && !args.is_empty()
                && self
                    .openings
                    .last()
                    .is_some_and(|(name, _)| !name.eq_ignore_ascii_case(args));
            self.boundary(cmd, args, line.source.as_ref().unwrap())?;
            // The solver checks named closers too. A validated boundary
            // always closes the innermost definition.
            if mislabeled {
                line.text.truncate(cmd.len());
            }
        }
        Ok(())
    }

    pub(crate) fn boundary(&mut self, cmd: &str, args: &str, origin: &SourceLine) -> Result<()> {
        let cmd = subckt_alias(cmd).unwrap_or(cmd);
        if cmd.eq_ignore_ascii_case(".subckt") {
            let name = crate::front::subckt_name(args);
            if name.is_empty() {
                return Err(format!("{origin}: missing subcircuit name").into());
            }
            crate::front::check_definition_depth(self.openings.len())
                .map_err(|e| format!("{origin}: {e}"))?;
            self.openings.push((name.into(), origin.clone()));
        } else if cmd.eq_ignore_ascii_case(".ends") {
            let (name, opening) = self
                .openings
                .pop()
                .ok_or_else(|| format!("{origin}: unmatched .ends"))?;
            if !args.is_empty() && !args.eq_ignore_ascii_case(&name) {
                let message = format!(
                    "{origin}: .ends {args} does not match .subckt {name} (opened at {opening})"
                );
                if !self.openings.is_empty() || args.split_whitespace().count() != 1 {
                    return Err(message.into());
                }
                let _ = writeln!(std::io::stderr(), "warning: {message}, closing {name}");
            }
        }
        Ok(())
    }

    pub(crate) fn finish(&self) -> Result<()> {
        if let Some((name, opening)) = self.openings.last() {
            return Err(format!("{opening}: unterminated .subckt {name} (missing .ends)").into());
        }
        Ok(())
    }
}

// Keep column order independent of the hash seed. Resolve names only after
// the selected circuit has been built.
#[derive(Default, Clone, PartialEq, Eq)]
pub(crate) struct SaveSet {
    pub labels: Vec<String>,
    all_voltages: bool,
    all_currents: bool,
    no_sub: bool,
    pub origins: BTreeMap<String, String>,
    pub control_labels: HashSet<String>,
    // Resolve terminal selectors after device binding and alias expansion.
    pub(crate) port_currents: BTreeMap<String, Vec<(String, usize)>>,
    ac_terminals: bool,
    spectre_terminals: BTreeMap<String, (String, Option<String>)>,
}

impl SaveSet {
    pub fn requested(&self) -> bool {
        self.has_wildcards() || !self.labels.is_empty()
    }

    pub fn has_wildcards(&self) -> bool {
        self.all_voltages || self.all_currents || (self.no_sub && self.labels.is_empty())
    }

    fn collect(
        lines: &[SpiceLine],
        warnings: &Mutex<BTreeSet<String>>,
    ) -> Result<BTreeMap<String, Self>> {
        let mut sets = BTreeMap::<String, Self>::new();
        for line in lines.iter().filter(|l| l.text.starts_with(OUTPUT)) {
            let (directive, args) = split(&line.text[OUTPUT.len()..]);
            Self::add_output(&mut sets, directive, args, line.source.as_ref(), warnings)?;
        }
        Ok(sets)
    }

    pub(super) fn add_output(
        sets: &mut BTreeMap<String, Self>,
        directive: &str,
        args: &str,
        source: Option<&SourceLine>,
        warnings: &Mutex<BTreeSet<String>>,
    ) -> Result<()> {
        let (analysis, operands) = output_operands(directive, args);
        let mut voltages = operands.is_empty();
        let mut currents = operands.is_empty();
        let mut labels = Vec::new();
        let mut warn = |label: &str| {
            crate::front::record_warning(
                warnings,
                crate::front::located_at(
                    source,
                    format!("ignoring unsupported {directive} signal {label}"),
                ),
            );
        };
        parse_signals(directive, args, Some(&mut warn), |label| {
            match lowercase(label).as_ref() {
                "all" => (voltages, currents) = (true, true),
                "allv" => voltages = true,
                "alli" => currents = true,
                _ if label.starts_with('@') || label.contains('(') => {
                    labels.push(label.to_ascii_lowercase())
                }
                _ => {}
            }
        })?;
        for key in ["tran", "dc", "ac", "op", "noise", "hb", "pss"] {
            if !analysis.is_empty() && !analysis.eq_ignore_ascii_case(key) {
                continue;
            }
            let set = sets.entry(key.into()).or_default();
            set.all_voltages |= voltages;
            set.all_currents |= currents;
            for label in &labels {
                set.insert(label.clone(), crate::front::located_at(source, directive));
            }
        }
        Ok(())
    }

    pub(super) fn insert(&mut self, label: String, origin: String) {
        if let Entry::Vacant(entry) = self.origins.entry(label.clone()) {
            entry.insert(origin);
            self.labels.push(label);
        }
    }

    pub(crate) fn save_command(&mut self, args: &str, site: &SourceLine) -> Result<()> {
        for vector in control::save_vectors(args)? {
            self.control_save(&vector, site);
        }
        Ok(())
    }

    pub(crate) fn extend_control(&mut self, saves: &Self) {
        self.all_voltages |= saves.all_voltages;
        self.all_currents |= saves.all_currents;
        self.no_sub |= saves.no_sub;
        for label in &saves.labels {
            self.insert_control(label.clone(), saves.origins[label].clone());
        }
    }

    fn insert_control(&mut self, label: String, origin: String) {
        if !self.origins.contains_key(&label) {
            self.control_labels.insert(label.clone());
        }
        self.insert(label, origin);
    }

    pub(super) fn control_save(&mut self, vector: &str, site: &SourceLine) {
        let label = vector.to_ascii_lowercase();
        match label.as_str() {
            "all" => {
                self.all_voltages = true;
                self.all_currents = true;
            }
            "allv" => self.all_voltages = true,
            "alli" => self.all_currents = true,
            "nosub" => self.no_sub = true,
            _ => {
                // Only control save accepts bare nodes and branch vectors.
                let label = if let Some(branch) = label.strip_suffix("#branch") {
                    format!("i({branch})")
                } else if label.starts_with('@') || label.contains('(') {
                    label
                } else {
                    format!("v({label})")
                };
                self.insert_control(label, format!("{site}: save"));
            }
        }
    }

    pub(super) fn spectre_terminal(
        &mut self,
        device: &str,
        pin: &str,
        site: &SourceLine,
        analysis: &str,
    ) {
        self.ac_terminals = analysis == "ac";
        let device = device.to_ascii_lowercase();
        let (label, param) = if matches!(pin, "1" | "p") {
            (format!("i({device})"), None)
        } else if self.ac_terminals {
            (format!("i({device}:{pin})"), Some(format!("i{pin}")))
        } else {
            (format!("@{device}[i{pin}]"), Some(format!("i{pin}")))
        };
        self.control_save(&label, site);
        self.spectre_terminals.insert(label, (device, param));
    }

    pub(crate) fn terminal(&self, label: &str) -> Option<(&str, Option<&str>)> {
        let (device, pin) = self.spectre_terminals.get(label)?;
        Some((device, pin.as_deref()))
    }

    pub(crate) fn first_terminal(&self, label: &str) -> Option<&str> {
        let (device, pin) = self.terminal(label)?;
        pin.is_none().then_some(device)
    }

    pub fn selected(&self, deck: &crate::deck::LoadedDeck, c: &zams_solve::Circuit) -> Vec<String> {
        self.select(deck, c, true)
    }

    // HB projects node and branch unknowns. Leave explicit device requests
    // in the list for validation, but omit implicit MOS operating currents.
    pub(crate) fn hb_probes(
        &self,
        deck: &crate::deck::LoadedDeck,
        c: &zams_solve::Circuit,
    ) -> Vec<String> {
        self.select(deck, c, false)
    }

    fn select(
        &self,
        deck: &crate::deck::LoadedDeck,
        c: &zams_solve::Circuit,
        device_currents: bool,
    ) -> Vec<String> {
        use crate::deck::Probe;
        let mut labels = Vec::new();
        let mut seen = HashSet::new();
        let mut add = |label: String| {
            if seen.insert(label.clone()) {
                labels.push(label)
            }
        };
        if self.has_wildcards() || self.labels.is_empty() {
            let defaults = !self.all_voltages && !self.all_currents;
            for probe in deck.default_probes(c) {
                let (name, selected) = match &probe {
                    Probe::Voltage(name) => (name, self.all_voltages),
                    Probe::Current(name) => (name, self.all_currents),
                    Probe::Device(_) => continue,
                };
                if (defaults || selected) && !(self.no_sub && name.contains('.')) {
                    add(probe.to_string());
                }
            }
        }
        for label in &self.labels {
            let current = self
                .spectre_terminals
                .get(label)
                .and_then(|(device, param)| {
                    let name = deck.element_name(device).ok()?;
                    let (kind, param) = match param {
                        Some(pin) => ('m', pin.as_str()),
                        None => crate::probe_core::first_current(deck, c, name)?,
                    };
                    // Only a resistor's device current is also a linear AC
                    // signal. Keep other pins distinct from explicit bias saves.
                    if self.ac_terminals && kind != 'r' {
                        return None;
                    }
                    let name = crate::analysis::op::raw_device_name(deck, name, kind);
                    Some(format!("@{name}[{param}]"))
                });
            add(current.unwrap_or_else(|| label.clone()));
        }
        for (probe, _) in deck.saved_currents(c) {
            if device_currents || !matches!(probe, Probe::Device(_)) {
                add(probe.to_string());
            }
        }
        labels
    }
    pub fn error(&self, label: &str, reason: impl std::fmt::Display) -> String {
        let original = label
            .strip_prefix("i(@")
            .or_else(|| label.strip_prefix("v(@"))
            .and_then(|v| v.strip_suffix(')'))
            .map(|v| format!("@{v}"));
        match self.origins.get(original.as_deref().unwrap_or(label)) {
            Some(at) => format!("{at} {label}: {reason}"),
            None => format!("{label}: {reason}"),
        }
    }
}

impl Cards {
    pub(super) fn saves_for(&self, analysis: &str) -> SaveSet {
        let mut set = self.saves.get(analysis).cloned().unwrap_or_default();
        for (_, site, output) in &self.control.outputs {
            if let control::Output::Save(vectors) = output {
                for v in vectors {
                    set.control_save(v, site);
                }
            }
        }
        set
    }
}

// Temporary logical cards survive cached include replay and guard selection.
// They are removed before supplying solver lines.
const OUTPUT: &str = ".output_card ";
const SPECTRE_HEADER: &str = "simulator lang=spectre";
const SPECTRE_SWITCH: &str = ".spectre_switch";

#[derive(Default)]
pub(crate) struct OutputCard {
    pending: Option<(SourceLine, &'static str)>,
    local_probe: bool,
    args: String,
    depth: usize,
    quote: Option<char>,
}

impl OutputCard {
    // A dollar comment may start immediately before its text. Inside a
    // probe it can be part of a node name, even on a continuation line.
    fn append(&mut self, mut text: &str) {
        for (i, c) in text.char_indices() {
            if let Some(quote) = self.quote {
                if c == quote {
                    self.quote = None;
                }
                continue;
            }
            match c {
                '\'' | '"' => self.quote = Some(c),
                '(' | '{' => self.depth += 1,
                ')' | '}' => self.depth = self.depth.saturating_sub(1),
                '$' if self.depth == 0 && (i == 0 || text[..i].ends_with(char::is_whitespace)) => {
                    text = text[..i].trim_end();
                    break;
                }
                _ => {}
            }
        }
        if self.args.is_empty() {
            self.args.push_str(text.trim_start());
        } else if !text.trim().is_empty() {
            append_continuation(&mut self.args, text);
        }
    }

    pub(crate) fn logical(&self, prefix: &str) -> Option<(String, SourceLine)> {
        let (source, directive) = self.pending.as_ref()?;
        Some((format!("{prefix}{directive} {}", self.args), source.clone()))
    }

    fn record(&self, lines: &mut Vec<SpiceLine>) {
        if let Some((text, source)) = self.logical(OUTPUT) {
            lines.push(SpiceLine {
                text,
                source: Some(source),
            });
        }
    }

    pub(crate) fn start(
        &mut self,
        command: &str,
        args: &str,
        subckt_depth: usize,
        source: impl FnOnce() -> SourceLine,
    ) -> bool {
        let directive = match command {
            ".probe" => ".probe",
            ".print" if subckt_depth == 0 => ".print",
            ".save" if subckt_depth == 0 => ".save",
            _ => return false,
        };
        self.local_probe = subckt_depth != 0;
        self.pending = Some((source(), directive));
        self.args.clear();
        self.depth = 0;
        self.quote = None;
        self.append(args);
        true
    }

    pub(crate) fn continuation(&mut self, text: &str) -> Result<bool> {
        if self.pending.is_some() {
            if let Some(rest) = text.strip_prefix('+') {
                self.append(rest);
                return Ok(true);
            }
            self.finish()?;
        }
        Ok(false)
    }

    pub(crate) fn finish(&mut self) -> Result<()> {
        if let Some((source, directive)) = self.pending.take() {
            let args = &self.args;
            parse_output_card(directive, args)
                .map_err(|e| format!("{source}: invalid {directive} {args:?}: {e}"))?;
            if self.local_probe {
                let _ = writeln!(
                    std::io::stderr(),
                    "warning: {source}: ignoring .probe {args} inside .subckt"
                );
            }
        }
        Ok(())
    }
}

fn output_operands<'a>(directive: &str, args: &'a str) -> (&'a str, &'a str) {
    // A selector may share the first comma with the signal list. Leave
    // a trailing comma in place so the empty operand is diagnosed.
    let (first, rest) = match args.split_once(',') {
        Some((head, tail))
            if directive != "save"
                && !head.trim().contains(char::is_whitespace)
                && !tail.trim().is_empty() =>
        {
            (head.trim(), tail.trim())
        }
        _ => split(args),
    };
    let keyword = lowercase(first);
    match keyword.as_ref() {
        // A lone control vector can itself be named after an analysis.
        _ if directive == "save" && rest.is_empty() => ("", args),
        "tran" | "ac" | "dc" | "op" | "noise" => (first, rest),
        _ => ("", args),
    }
}

fn probe_identifier(name: &str) -> bool {
    name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
        && zams_solve::expr::identifier_len(name) == name.len()
}

fn advisory_probe(label: &str) -> bool {
    let Some((name, args)) = label.strip_suffix(')').and_then(|s| s.split_once('(')) else {
        return false;
    };
    probe_identifier(name) && check_comma_fields(args).is_ok()
}

fn parse_output_card(directive: &str, args: &str) -> Result<Vec<crate::probe_core::Signal>> {
    parse_signals(directive, args, Some(&mut |_| {}), |_| {})
}

pub(crate) fn parse_signals(
    directive: &str,
    args: &str,
    mut ignored: Option<&mut dyn FnMut(&str)>,
    mut emit: impl FnMut(&str),
) -> Result<Vec<crate::probe_core::Signal>> {
    use crate::probe_core::Signal;
    let (analysis, probes) = output_operands(directive, args);
    let analysis = lowercase(analysis);
    let analysis = analysis.as_ref();
    let mut signals = Vec::new();
    let mut seen = HashSet::new();
    // A bare .probe or .probe TRAN requests all outputs.
    if probes.is_empty() {
        if directive == ".probe" {
            return Ok(signals);
        }
        return Err("expected at least one signal".into());
    }
    for group in crate::deck::probe::list(probes) {
        if group.is_empty() {
            return Err("empty probe between separators".into());
        }
        let mut labels = crate::front::tokens(group)?.into_iter().peekable();
        while let Some(mut label) = labels.next() {
            // HSPICE .probe aliases leave the underlying signal selection unchanged.
            if directive == ".probe" && labels.next_if_eq(&"=").is_some() {
                if !probe_identifier(label) {
                    return Err(format!("invalid probe alias {label:?}").into());
                }
                label = labels
                    .next()
                    .ok_or_else(|| format!("missing signal for probe alias {label:?}"))?;
            }
            // Validate device selectors even when a CLI probe overrides this
            // card. Include the commercial LX/LV shorthand in the same check.
            let mos = commercial::mos_signal(label)?;
            let label = mos.as_deref().unwrap_or(label);
            if label.starts_with('@') {
                crate::wave::raw::Observable::parse(label)?;
                emit(label);
                continue;
            }
            // ngspice also accepts built-in vectors.
            if label.eq_ignore_ascii_case("all")
                || (directive == ".probe" && matches!(lowercase(label).as_ref(), "allv" | "alli"))
                || [
                    "onoise_spectrum",
                    "inoise_spectrum",
                    "onoise_total",
                    "inoise_total",
                ]
                .iter()
                .any(|name| label.eq_ignore_ascii_case(name))
            {
                emit(label);
                continue;
            }
            if !Signal::supports(label, analysis) {
                // Compatibility checks reject vendor calls. A run keeps the
                // other signals and reports each omitted call at its source.
                if directive == ".probe" && advisory_probe(label) {
                    if let Some(ignore) = &mut ignored {
                        ignore(label);
                        continue;
                    }
                }
                // Only control save accepts arbitrary bare vector names.
                if directive == "save" && crate::deck::probe::validate_name(label, "vector").is_ok()
                {
                    continue;
                }
                return Err(format!(
                    "unknown signal expression {label:?}, expected v(node), v(node,ref) or i(branch)"
                )
                .into());
            }
            let signal = Signal::parse(
                label,
                analysis,
                &str::to_ascii_lowercase,
                &str::to_ascii_lowercase,
            )?;
            if seen.insert(signal.clone()) {
                emit(&signal.label());
                signals.push(signal);
            }
        }
    }
    Ok(signals)
}

/// Find a top-level scalar option and remove just its assignment from the card.
pub(crate) fn take_scalar_option<'a>(
    text: &'a str,
    key: &str,
) -> Result<(std::borrow::Cow<'a, str>, Option<&'a str>)> {
    let Some((before, value, after)) = scalar_option(text, key)? else {
        return Ok((text.into(), None));
    };
    let separator = |c: char| c.is_whitespace() || c == ',';
    let remaining = match (
        before.trim_end_matches(separator),
        after.trim_start_matches(separator),
    ) {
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
    let fields = crate::front::comma_fields(text)?;
    let Some(range) =
        parameters::unique_assignment(&fields, &[key], || format!("duplicate {key} assignment"))?
    else {
        return Ok(None);
    };
    let i = range.start;
    // Never consume the next assignment's key as this option's value.
    let value = *fields[range]
        .get(2)
        .ok_or_else(|| format!("missing {key} value"))?;
    let start = fields[i].as_ptr() as usize - text.as_ptr() as usize;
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

// Comma tokenization normally discards empty entries. On a sweep this
// silently changes the grid, and on .tran it can move TMAX into TSTART.
// Check the complete logical card before extracting any scalar options.
fn check_comma_fields(args: &str) -> Result<()> {
    // comma_list retains whitespace and grouped commas but omits
    // zero-length fields. Each missing byte is a top-level separator.
    let groups = crate::front::comma_list(args)?;
    let separators = args.len() - groups.iter().map(|g| g.len()).sum::<usize>();
    if groups.len() != separators + 1 || groups.iter().any(|g| g.trim().is_empty()) {
        return Err("empty field in comma-separated arguments".into());
    }
    for pair in groups.windows(2) {
        if pair[0].trim_end().ends_with('=') || pair[1].trim_start().starts_with('=') {
            return Err(format!("incomplete assignment around comma in {args:?}").into());
        }
    }
    Ok(())
}

fn check_card_fields(cmd: &str, args: &str) -> Result<()> {
    let options = matches!(cmd, ".option" | ".options");
    if options && args.is_empty() {
        return Err("expected at least one option".into());
    }
    if args.contains(',') {
        check_comma_fields(args)?;
    }
    if args.contains('=') {
        if options {
            let fields = crate::front::comma_fields(args)?;
            for (i, key) in parameters::assignment_keys(&fields) {
                if fields.get(i + 2).is_none_or(|value| *value == "=")
                    || fields.get(i + 3) == Some(&"=")
                {
                    return Err(format!("missing expression for {key} option value").into());
                }
            }
        } else if !matches!(cmd, ".step" | ".temp") {
            // Report malformed analysis modifiers at their source before
            // batch planning removes them or lowers .pss to .hb.
            if cmd == ".pss" {
                scalar_option(args, "harms")?;
            }
            scalar_option(args, "monte")?;
            crate::rows::data_reference(cmd, args)?;
        }
    }
    Ok(())
}

fn normalize_spice_cards(cards: &mut Cards) -> Result<()> {
    // A forward declaration or a selected include can supply .func sine.
    let defer_sine = cards
        .lines
        .iter()
        .any(|l| crate::front::possible_sine_function(&l.text))
        && (cards.include_paths.is_some() || cards.has_deferred_cards());
    let mut depth = SpiceDepth::default();
    let mut conditions = crate::front::MixedConditions::default();
    let mut deferred = BTreeMap::new();
    for line in &mut cards.lines {
        if line.text.starts_with('.') {
            let (cmd, args) = split(&line.text);
            let cmd = lowercase(cmd);
            // Fold only constant guards. Instance parameters and functions
            // can still change which cards are visible during elaboration.
            if depth.at_root(&cmd)
                && matches!(
                    conditions
                        .select(&cmd, args)
                        .map_err(|e| crate::front::located(line, e))?,
                    crate::front::MixedCard::Keep
                )
                && matches!(
                    cmd.as_ref(),
                    ".tran"
                        | ".dc"
                        | ".ac"
                        | ".noise"
                        | ".op"
                        | ".sens"
                        | ".sp"
                        | ".pz"
                        | ".hb"
                        | ".pss"
                        | ".pnoise"
                        | ".option"
                        | ".options"
                        | ".temp"
                        | ".step"
                )
            {
                if let Err(e) = check_card_fields(&cmd, args) {
                    let message = crate::front::located(line, format!("{cmd}: {e}"));
                    if !conditions.deferred() {
                        return Err(message.into());
                    }
                    // A separately loaded include can reference parameters
                    // from its caller. Only the root has the entire scope.
                    if cards.include_paths.is_none() {
                        if let Some(at) = &line.source {
                            deferred.insert((at.file.clone(), at.line), message);
                        }
                    }
                }
            }
            if cmd == ".model" && args.ends_with('\\') {
                // IP62 leaves a continuation marker before commented-out
                // fields. Only this empty continuation denotes a default D.
                // A plain "diode" can be an explicit OSDI descriptor.
                let (name, body) = split(args);
                let (kind, fields) = split(body);
                if kind.eq_ignore_ascii_case("diode") && fields == "\\" {
                    let _ = writeln!(
                        std::io::stderr(),
                        "warning: {}",
                        crate::front::located(
                            line,
                            format!("placeholder diode {name} uses default D parameters")
                        )
                    );
                    line.text = format!(".model {name} d");
                }
            }
        }
        crate::front::analysis_cards::compat_options(line)?;
        if !defer_sine || !crate::front::possible_sine_function(&line.text) {
            normalize_spice_header(&mut line.text);
        }
        normalize_dc_voltage_unit(&mut line.text);
    }
    if !deferred.is_empty() {
        cards.check_guarded_fields(&deferred)?;
    }
    Ok(())
}

// Lightweight scans only need the depth after the current SPICE card.
// Leave unmatched boundary diagnostics to the full hierarchy reader.
#[derive(Default)]
pub(crate) struct SpiceDepth(usize);

impl SpiceDepth {
    pub(crate) fn at_root(&mut self, cmd: &str) -> bool {
        if cmd.eq_ignore_ascii_case(".subckt") {
            self.0 += 1;
        } else if cmd.eq_ignore_ascii_case(".ends") {
            self.0 = self.0.saturating_sub(1);
        }
        self.0 == 0
    }
}

pub fn is_include(cmd: &str) -> bool {
    zams_solve::SpiceTemplate::is_include(cmd, "")
}

fn is_protection_marker(cmd: &str) -> bool {
    matches!(cmd, ".protect" | ".unprotect" | ".prot" | ".unprot")
}

pub(crate) fn is_root_directive(cmd: &str) -> bool {
    let cmd = lowercase(cmd);
    is_include(&cmd) || cmd == ".title" || is_protection_marker(&cmd)
}

pub(crate) fn is_bare_include(cmd: &str, args: &str) -> bool {
    cmd.eq_ignore_ascii_case("include") && zams_solve::SpiceTemplate::is_include(cmd, args)
}

pub(crate) fn include_file(args: &str, split_tail: bool) -> Result<(&str, &str)> {
    let (file, tail) = if split_tail || args.starts_with(['\'', '"']) {
        file_arg(args)?
    } else {
        (args, "")
    };
    if file.is_empty() {
        return Err("empty include path".into());
    }
    Ok((file, tail))
}

fn include_args(raw: &str) -> Result<(&str, Option<&str>)> {
    let (cmd, args) = split(raw);
    let library = cmd.eq_ignore_ascii_case(".lib");
    // A plain unquoted SPICE include consumes the entire remaining path.
    let (file, tail) = include_file(args, library)?;
    let section = if library {
        Some(section_name(tail)?)
    } else if tail.is_empty() {
        None
    } else {
        return Err(format!("invalid {raw}").into());
    };
    Ok((file, section))
}
// Normalize after continuations, before either hierarchy reader binds pins.
pub(super) fn normalize_spice_header(card: &mut String) -> bool {
    if card.starts_with(['v', 'V', 'i', 'I']) && card.contains('(') {
        return crate::front::normalize_sine_source(card);
    }
    let renamed = normalize_subckt_alias(card);
    normalize_terminals(card) || renamed
}

fn normalize_terminals(card: &mut String) -> bool {
    let (cmd, args) = split(card);
    if cmd.starts_with(['r', 'R', 'c', 'C', 'l', 'L', 'd', 'D', 's', 'S']) && args.contains('(') {
        // The native reader opens only the first group. Consume exactly the
        // terminals, leaving bit names, models and grouped values untouched.
        let Ok(fields) = crate::front::comma_fields(args) else {
            return false;
        };
        let count = if cmd.starts_with(['s', 'S']) { 4 } else { 2 };
        let mut pins = Vec::with_capacity(count);
        let mut grouped = false;
        for field in fields {
            grouped |= field.starts_with('(');
            let before = pins.len();
            pins.extend(crate::front::terminal_fields(field));
            if pins.len() == before || pins.len() > count {
                return false;
            }
            if pins.len() == count {
                if !grouped {
                    return false;
                }
                let start = args.as_ptr() as usize - card.as_ptr() as usize;
                let end = field.as_ptr() as usize - card.as_ptr() as usize + field.len();
                card.replace_range(start..end, &pins.join(" "));
                return true;
            }
        }
        return false;
    }
    // Both hierarchy readers expect PARAMS: as a separate field. Only split
    // the first assignment name, leaving pin names and expressions untouched.
    if !(cmd.starts_with(['x', 'X']) || cmd.eq_ignore_ascii_case(".subckt")) || !args.contains(':')
    {
        return false;
    }
    let Ok(fields) = crate::front::comma_fields(args) else {
        return false;
    };
    let Some((_, name)) = parameters::assignment_keys(&fields).next() else {
        return false;
    };
    let Some((prefix, key)) = name.split_once(':') else {
        return false;
    };
    if !prefix.eq_ignore_ascii_case("params") || key.is_empty() {
        return false;
    }
    let offset = key.as_ptr() as usize - card.as_ptr() as usize;
    card.insert(offset, ' ');
    true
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

// Distinguish an actual language switch from an ordinary SPICE read error.
// The latter belongs to the selected reader, with the original include site.
#[derive(Debug)]
struct SpectreSwitch(SourceLine);

impl std::fmt::Display for SpectreSwitch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}: simulator lang=spectre requires a mixed-language deck",
            self.0
        )
    }
}

impl std::error::Error for SpectreSwitch {}

// Both SPICE shortcuts must follow the same selected include tree. Let the
// normal control selector resolve guards, including forward parameter binds.
fn spice_includes(
    invocation: Invocation,
    path: &Path,
    src: &Arc<String>,
    skip: usize,
    cache: &mut CardCache,
) -> Result<Cards> {
    let mut parsed = ParsedCards::default();
    parsed.parse(
        invocation,
        path,
        src,
        src.lines().enumerate().skip(skip),
        None,
    )?;
    let mut cards = Cards {
        invocation,
        ..Default::default()
    };
    cards.append(&parsed, &mut vec![(path.to_owned(), None)], cache, None)?;
    if cards
        .lines
        .iter()
        .any(|line| is_include(split(&line.text).0) || line.text == SPECTRE_HEADER)
    {
        cards.select_deferred_outputs(cache)?;
    }
    Ok(cards)
}

// A SPICE language header can replace the title. Function declarations
// need the per-instance SPICE selector, just like SPICE .alter cases.
fn spice_function_header(
    invocation: Invocation,
    path: &Path,
    src: &Arc<String>,
    cache: &mut CardCache,
) -> Option<usize> {
    let mut lines = src
        .lines()
        .enumerate()
        .map(|(i, raw)| (i, physical_card(raw, None)))
        .filter(|(_, line)| !line.is_empty() && !line.starts_with('*'));
    // An otherwise empty Spectre preamble may precede the SPICE header.
    let index = loop {
        let (index, line) = lines.next()?;
        let ("simulator", args) = split(line) else {
            return None;
        };
        match crate::front::comma_fields(args).ok()?.as_slice() {
            ["lang", "=", "spice"] => break index,
            ["lang", "=", "spectre"] => continue,
            _ => return None,
        }
    };
    let mut needs_spice = false;
    let mut includes = false;
    for (_, line) in lines {
        let (cmd, args) = split(line);
        if cmd == "simulator" {
            return None;
        }
        if cmd.eq_ignore_ascii_case(".end") {
            break;
        }
        needs_spice |= cmd.eq_ignore_ascii_case(".func")
            || cmd.eq_ignore_ascii_case(".lib")
            || cmd.eq_ignore_ascii_case(".control")
            || matches!(lowercase(cmd).as_ref(), ".print" | ".save" | ".probe")
            || (matches!(lowercase(cmd).as_ref(), ".option" | ".options")
                && args.split_whitespace().any(|a| {
                    vocabulary::spice(&a.to_ascii_lowercase(), vocabulary::Scope::Option)
                        == Some(vocabulary::Disposition::BareFlag)
                }));
        if is_include(cmd) || is_bare_include(cmd, args) {
            includes = true;
            needs_spice |= !cache.sourcepath.is_empty() || pdk_path::has_variable(args);
        }
    }
    if includes {
        let cards = match spice_includes(invocation, path, src, index + 1, cache) {
            Ok(cards) => cards,
            // Replay ordinary errors through the SPICE reader for their original diagnostics.
            Err(e) => return (!e.is::<SpectreSwitch>()).then_some(index),
        };
        // Nested libraries and PDK paths need the same section-aware reader
        // as direct ones. Otherwise a solver re-read loses the resolved edges.
        needs_spice |= cache.sections.iter().any(|((_, section), parsed)| {
            section.is_some() || parsed.actions.iter().any(|(_, action)| {
                matches!(action, Action::Include(edge) if pdk_path::has_variable(&edge.raw))
            })
        });
        needs_spice |= cards.control.present;
        for line in &cards.lines {
            let cmd = split(&line.text).0;
            // A guarded include can select a wrapper whose first PDK
            // reference is a .lib several files down. Keep it deferred
            // in the section-aware reader until its guard is selected.
            needs_spice |= cmd.eq_ignore_ascii_case(".func")
                || is_include(cmd)
                || line.text.starts_with(OUTPUT);
        }
    }
    needs_spice.then_some(index)
}

// A case collision must go back to the Spectre reader for a located error.
#[derive(Default)]
struct BatchSpellings<'a>(BTreeMap<String, &'a str>);

impl<'a> BatchSpellings<'a> {
    fn check(&mut self, name: &'a str) -> Option<()> {
        let prior = self.0.entry(name.to_ascii_lowercase()).or_insert(name);
        (*prior == name).then_some(())
    }
}

// Use the batch reader when the native statements have a direct SPICE
// spelling. Keep the physical line map for command replay and diagnostics.
fn spice_batch_source(
    invocation: Invocation,
    src: &str,
    path: &Path,
    cache: &mut CardCache,
) -> Option<Arc<String>> {
    if !src.contains("simulator")
        || !src
            .lines()
            .any(|l| split(l).0.eq_ignore_ascii_case(".control"))
    {
        return None;
    }
    let mut lines: Vec<_> = src.lines().map(Cow::Borrowed).collect();
    let mut spice = false;
    let mut batch = false;
    let mut includes = false;
    let mut header = false;
    let mut parameters = BatchSpellings::default();
    let mut nets = BatchSpellings::default();
    let mut input = src.lines().enumerate();
    while let Some((i, raw)) = input.next() {
        let (cmd, args) = split(physical_card(raw, None));
        if cmd == "simulator" {
            spice = match crate::front::comma_fields(args).ok()?.as_slice() {
                ["lang", "=", "spice"] => true,
                ["lang", "=", "spectre"] => false,
                _ => return None,
            };
            header = true;
            lines[i] = Cow::Borrowed("");
        } else if spice {
            includes |= is_include(cmd) || is_bare_include(cmd, args);
            batch |= matches!(lowercase(cmd).as_ref(), ".print" | ".save" | ".probe");
            if cmd.eq_ignore_ascii_case(".end") {
                break;
            }
            if cmd.eq_ignore_ascii_case(".control") {
                let origin = SourceLine {
                    file: path.into(),
                    line: i + 1,
                };
                ControlBlock::commands(invocation, &mut input, origin, args, |_, text| {
                    batch |= matches!(
                        lowercase(split(&text).0).as_ref(),
                        "save" | "write" | "wrdata" | "let"
                    );
                    Ok(())
                })
                .ok()?;
            }
        } else if cmd.is_empty()
            || cmd.starts_with('*')
            || (header && cmd == "global" && args == "0")
        {
            lines[i] = Cow::Borrowed("");
        } else if header {
            lines[i] = Cow::Owned(spice_batch_card(cmd, args, &mut parameters, &mut nets)?);
        } else {
            return None;
        }
    }
    let source = batch.then(|| Arc::new(lines.join("\n")))?;
    if includes
        && spice_includes(invocation, path, &source, 0, cache)
            .is_err_and(|e| e.is::<SpectreSwitch>())
    {
        return None;
    }
    Some(source)
}

// Preserve device names (including branch probes) and Spectre's case-sensitive
// scales. Leave other masters, waveforms and expressions to the native reader.
fn spice_batch_card<'a>(
    name: &str,
    args: &'a str,
    parameters: &mut BatchSpellings<'a>,
    nets: &mut BatchSpellings<'a>,
) -> Option<String> {
    let fields = crate::front::grouped_fields(args, true).ok()?;
    let (mut card, master, assignments) = match fields.as_slice() {
        fields if name == "parameters" => (String::from(".param"), "", fields),
        [pins, master, tail @ ..] if pins.starts_with('(') => {
            let mut nodes = crate::front::terminal_fields(pins);
            let (p, n) = (nodes.next()?, nodes.next()?);
            if nodes.next().is_some() || [p, n].iter().any(|s| s.eq_ignore_ascii_case("gnd")) {
                return None;
            }
            nets.check(p)?;
            nets.check(n)?;
            (format!("{name} {p} {n}"), *master, tail)
        }
        _ => return None,
    };
    let mut values = BTreeMap::new();
    for field in assignments.chunks(3) {
        let &[key, "=", value] = field else {
            return None;
        };
        let value = if let Ok(number) = crate::spectre::number(value) {
            format!("{number:e}")
        } else if value.starts_with(|c: char| c.is_ascii_alphabetic())
            && value.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
        {
            format!("{{{value}}}")
        } else {
            return None;
        };
        if values.insert(key, value).is_some() {
            return None;
        }
    }
    if master.is_empty() {
        for (key, value) in values {
            parameters.check(key)?;
            card.push_str(&format!(" {key}={value}"));
        }
        return Some(card);
    }
    let kind = name.chars().next()?.to_ascii_lowercase();
    let key = match (kind, master) {
        ('r', "resistor") => "r",
        ('c', "capacitor") => "c",
        ('l', "inductor") => "l",
        ('v', "vsource") | ('i', "isource") => "dc",
        _ => return None,
    };
    if key == "dc" {
        if values.remove("type").is_some_and(|ty| ty != "{dc}") {
            return None;
        }
        let dc = values.remove("dc").unwrap_or_else(|| "0".into());
        card.push_str(&format!(" {dc}"));
        if values.contains_key("mag") || values.contains_key("phase") {
            let mag = values.remove("mag").unwrap_or_else(|| "0".into());
            let phase = values.remove("phase").unwrap_or_else(|| "0".into());
            card.push_str(&format!(" ac {mag} {phase}"));
        }
    } else {
        card.push_str(&format!(" {}", values.remove(key)?));
    }
    values.is_empty().then_some(card)
}

// Use the same SPICE card for an up-front analysis and a metric selected
// after reading the deck. Source bias is a separate choice.
pub(crate) fn table_analysis(analysis: &str) -> &str {
    match analysis {
        "sens" | "dcmatch" => "dc",
        "acmatch" | "ac-sens" => "ac",
        "hbmatch" => "hb",
        "settling" | "oscillator" => "tran",
        _ => analysis,
    }
}

impl Cards {
    pub(crate) fn select_table(&mut self, analysis: &str) -> Result<()> {
        if let Some(tables) = self.pending_tables.take() {
            self.full_lines.take();
            self.rows = tables.select(&mut self.lines, Some(table_analysis(analysis)))?;
            self.override_data_columns();
        }
        Ok(())
    }

    pub(crate) fn source_mode(&self) -> SourceMode {
        if let Some(mode) = self.source_override {
            return mode;
        }
        // Unselected decks provide the waveform view, including draw
        // discovery in check scope. Consumers needing both opt in at load.
        match self.analysis.as_deref() {
            None
            | Some(
                "tran" | "four" | "hb" | "pss" | "hbxf" | "pnoise" | "hbnoise" | "hbmatch"
                | "envlp",
            ) => SourceMode::Waveform,
            _ => SourceMode::Bias,
        }
    }

    /// Read a selected include in the directory of the physical card.
    pub(crate) fn included(
        include: &Include<'_>,
        cache: &mut CardCache,
        replay: &mut IncludeReplay,
    ) -> Result<Self> {
        Self::included_with_ports(include, cache, replay, Default::default())
    }

    pub(crate) fn included_with_ports(
        include: &Include<'_>,
        cache: &mut CardCache,
        replay: &mut IncludeReplay,
        ports: commercial::GroundPorts,
    ) -> Result<Self> {
        let origin = include.origin;
        let mut cards = Self {
            invocation: cache.invocation,
            include_paths: Some(IncludePaths::new()),
            ..Self::default()
        };
        let mut stack = vec![(origin.file.to_path_buf(), None)];
        cards.read_include(include, &mut stack, cache, Some(replay))?;
        commercial::lower(&mut cards, cache.dialect, ports)?;
        if let Some(sources) = &cache.control_sources {
            cards.lines = cards.control_declarations(sources, &BTreeMap::new());
        } else {
            let mut depth = SpiceDepth::default();
            cards.lines.retain(|line| {
                !line.text.starts_with(OUTPUT)
                    && !(cache.batch_scheduled
                        && depth.at_root(split(&line.text).0)
                        && Directive::line(&line.text).scheduled())
            });
        }
        for line in &cards.lines {
            // Only the top-level deck may declare cases and explicit steps.
            // The grid planner checks selected .temp lists separately.
            let cmd = split(&line.text).0;
            if cmd.eq_ignore_ascii_case(".alter") || cmd.eq_ignore_ascii_case(".step") {
                return Err(crate::front::located(
                    line,
                    format!("{} requires the top level of the deck", lowercase(cmd)),
                )
                .into());
            }
        }
        normalize_spice_cards(&mut cards)?;
        if let Some(temp) = cache.dc_temp_override {
            let mut depth = SpiceDepth::default();
            for line in &mut cards.lines {
                let cmd = split(&line.text).0;
                if depth.at_root(cmd) && cmd.eq_ignore_ascii_case(".dc") {
                    Self::override_dc_temperature(&mut line.text, &temp.to_string())?;
                }
            }
        }
        Ok(cards)
    }

    pub fn spice_lines(&self) -> Result<&[SpiceLine]> {
        if !self.spectre.is_empty() {
            return Err("this operation requires SPICE source cards".into());
        }
        if self.rc_runs.is_empty() {
            return Ok(&self.lines);
        }
        Ok(self.full_lines.get_or_init(|| self.expand_runs(&mut [])))
    }

    // Studies pass symbolic cards straight to the solver. Apply the same
    // value-only unit conversion as sim before building any text or template.
    pub(crate) fn prepare_spice_study(&mut self, command: &str) -> Result<()> {
        self.materialize_runs();
        self.spice_lines()?;
        if self.has_deferred_cards() {
            let lines = std::mem::take(&mut self.lines);
            self.resolve_study_includes(command, lines, &mut Vec::new())?;
        }
        // Stitch while subcircuit definitions and their source locations
        // are still available, before any study serializes its netlist.
        crate::rc::stitch::substitute(self, &BTreeMap::new())?;
        // The study readers receive only SPICE cards. Restore the symbolic
        // model tails and waveform samples held separately by the CLI.
        for line in &mut self.lines {
            let cmd = split(&line.text).0;
            if cmd.eq_ignore_ascii_case(".model") {
                if let Some(bin) = line
                    .source
                    .as_ref()
                    .and_then(|loc| self.preloaded.bins.get(&(loc.line, loc.file.clone())))
                {
                    line.text.clone_from(&bin.selected().text);
                }
            } else if cmd.starts_with(['V', 'v', 'I', 'i']) {
                if let Some((source, points)) = self.waves.source(line, &mut self.inputs)? {
                    line.text = crate::front::inline_file_waveform(&source.text, &points)
                        .map_err(|e| crate::front::located(line, e))?;
                }
            }
        }
        // Keep calls symbolic through optimization and parameter overrides.
        // Definitions in selected includes and model tails are now visible.
        self.expand_functions()?;
        for line in &mut self.lines {
            crate::front::normalize_spice_units(line)?;
        }
        Ok(())
    }

    pub(crate) fn expand_functions(&mut self) -> Result<()> {
        if self
            .lines
            .iter()
            .any(|line| split(&line.text).0.eq_ignore_ascii_case(".func"))
        {
            self.materialize_runs();
            crate::front::expand_card_functions(&mut self.lines, None)?;
            self.lines.retain(|line| !line.text.is_empty());
        }
        Ok(())
    }

    // Includes inside guards and subcircuits still need their physical
    // origins here. Resolve them before the text APIs discard those origins,
    // keeping .param expressions symbolic for subsequent study points.
    fn resolve_study_includes(
        &mut self,
        command: &str,
        lines: Vec<SpiceLine>,
        active: &mut Vec<IncludeTarget>,
    ) -> Result<()> {
        use crate::front::{located, MixedCard, MixedConditions};
        let mut conditions = MixedConditions::default();
        for line in lines {
            let (cmd, args) = split(&line.text);
            match conditions.select(&lowercase(cmd), args)? {
                MixedCard::Skip => continue,
                MixedCard::StartGuard => {
                    return Err(located(
                        &line,
                        format!("{command} requires constant .if conditions"),
                    )
                    .into());
                }
                MixedCard::Keep => {}
            }
            if !is_include(cmd) {
                self.lines.push(line);
                continue;
            }
            let origin = line.source.as_ref().ok_or("missing include origin")?;
            let include = Include::search(&line.text, origin, &self.preloaded.sourcepath)?;
            if let Some(message) = include_cycle(active, &include.target) {
                return Err(located(&line, message).into());
            }
            if active.len() >= 128 {
                return Err(located(&line, "include depth exceeds 128").into());
            }
            let selected = Self::included(&include, &mut self.preloaded, &mut self.replay)?;
            self.control.present |= selected.control.present;
            self.stitches.extend(selected.stitches);
            active.push(include.target);
            self.resolve_study_includes(command, selected.lines, active)?;
            active.pop();
        }
        conditions.finish()
    }

    // Call before editing individual cards or replaying a mutable deck.
    pub(crate) fn materialize_runs(&mut self) {
        if self.rc_runs.is_empty() {
            return;
        }
        let mut blocks = std::mem::take(&mut self.control_blocks);
        self.lines = self.expand_runs(&mut blocks);
        self.control_blocks = blocks;
        self.rc_runs.clear();
        self.full_lines.take();
    }

    fn expand_runs(&self, blocks: &mut [(usize, SourceLine)]) -> Vec<SpiceLine> {
        let mut lines = Vec::new();
        let mut blocks = blocks.iter_mut().peekable();
        for (index, line) in self.lines.iter().enumerate() {
            while let Some((at, _)) = blocks.next_if(|(at, _)| *at == index) {
                *at = lines.len();
            }
            lines.extend(self.stream_line(line).map(|(text, source)| SpiceLine {
                text: text.into(),
                source,
            }));
        }
        for (at, _) in blocks {
            *at = lines.len();
        }
        lines
    }

    pub(crate) fn stream_line<'a>(
        &'a self,
        line: &'a SpiceLine,
    ) -> impl Iterator<Item = (&'a str, Option<SourceLine>)> {
        let tail = line.source.as_ref().and_then(|first| {
            let (src, range) = self.rc_runs.get(&(first.file.clone(), first.line))?;
            Some(
                src[range.clone()]
                    .lines()
                    .enumerate()
                    .skip(1)
                    .map(move |(i, raw)| {
                        (
                            physical_card(raw, None),
                            Some(SourceLine {
                                file: first.file.clone(),
                                line: first.line + i,
                            }),
                        )
                    }),
            )
        });
        std::iter::once((line.text.as_str(), line.source.clone())).chain(tail.into_iter().flatten())
    }

    pub fn load(path: &Path) -> Result<Self> {
        Self::load_with_line_meters(path, false, None, false)
    }
    pub fn load_with_line_meters(
        path: &Path,
        meter_native_lines: bool,
        analysis: Option<&str>,
        force_waveform: bool,
    ) -> Result<Self> {
        Self::load_for_analysis(path, meter_native_lines, analysis, force_waveform, None)
    }
    pub fn load_for_analysis(
        path: &Path,
        meter_native_lines: bool,
        analysis: Option<&str>,
        force_waveform: bool,
        sampled_source: Option<&str>,
    ) -> Result<Self> {
        Self::default().load_with_options(
            path,
            meter_native_lines,
            analysis,
            force_waveform.then_some(SourceMode::Waveform),
            sampled_source.as_slice(),
            false,
        )
    }
    pub(crate) fn load_with_options(
        self,
        path: &Path,
        meter_native_lines: bool,
        analysis: Option<&str>,
        source_override: Option<SourceMode>,
        sampled_sources: &[&str],
        check_ie_invariance: bool,
    ) -> Result<Self> {
        let mut cards = Self {
            stream_rc: !meter_native_lines && !check_ie_invariance && self.sens_rc.is_none(),
            sampled_sources: sampled_sources
                .iter()
                .map(|s| s.to_ascii_lowercase())
                .collect(),
            // RF selects no particular carrier card. Keep its waveform and
            // Spectre bindings while scoping SPICE data rows in finish_root.
            analysis: analysis.filter(|&k| k != "rf").map(str::to_owned),
            source_override,
            meter_native_lines,
            check_ie_invariance,
            ..self
        };
        let loaded = Self::load_root(&mut cards, path, analysis, None);
        // Protect already-read inputs even if a later card was malformed.
        crate::machine::protect_reports(|path| cards.inputs.contains(path))?;
        loaded?;
        // The frequency override selects AC rows and Spectre epochs. Once
        // selected, keep the ordinary sensitivity elaboration and axes.
        if analysis == Some("ac-sens") {
            cards.analysis = Some("sens".into());
        }
        Ok(cards)
    }

    pub(crate) fn load_campaign(
        path: &Path,
        analysis: Option<&str>,
        corner: Option<&Path>,
        source_override: Option<SourceMode>,
    ) -> Result<Self> {
        let mut cards = Self {
            analysis: analysis.map(str::to_owned),
            source_override,
            campaign_includes: Some(Vec::new()),
            ..Self::default()
        };
        cards.preloaded.campaign = Some(Arc::default());
        Self::load_root(&mut cards, path, analysis, corner)?;
        Ok(cards)
    }

    pub(crate) fn load_root(
        cards: &mut Self,
        path: &Path,
        analysis: Option<&str>,
        corner: Option<&Path>,
    ) -> Result<()> {
        let (path, target) = crate::source_text::input_paths(path)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let init = spiceinit::Startup::read(&path)?;
        cards.inputs.extend(init.file);
        let mut cache = CardCache {
            sourcepath: init.paths,
            ..Default::default()
        };
        // A campaign corner is a SPICE include before the root's first card.
        // Preserve both files' original locations for relative includes and draws.
        if let Some(file) = corner {
            let include = Include {
                confined: false,
                target: (
                    crate::source_text::canonicalize_input(file)
                        .map_err(|e| format!("{}: {e}", file.display()))?,
                    None,
                ),
                section: None,
                origin: &SourceLine {
                    file: path.as_path().into(),
                    line: 1,
                },
            };
            cards.read_include(
                &include,
                &mut vec![(target.clone(), None)],
                &mut cache,
                None,
            )?;
        }
        let read = cards.read_root(&path, &target, &mut cache);
        // Keep the decision visible to compat even if lowering fails.
        cards.preloaded.dialect = cache.dialect;
        if corner.is_some() && !cards.spectre.is_empty() {
            return Err("--corner requires a SPICE root deck".into());
        }
        cards.lines.splice(..0, init.cards);
        if cards.invocation.command == Some("compat") && cards.original_cards.is_empty() {
            cards
                .original_cards
                .extend(cards.lines.iter().cloned().map(|mut line| {
                    if line.text.starts_with(OUTPUT) {
                        line.text.drain(..OUTPUT.len());
                    }
                    crate::compat::Card { line, spice: true }
                }));
        } else {
            // Mixed-language inventories are captured before header normalization.
            for card in &mut cards.original_cards {
                if card.spice {
                    normalize_subckt_alias(&mut card.line.text);
                }
            }
        }
        read?;
        Self::finish_root(cards, cache, analysis)
    }

    /// Feed the ordinary SPICE reader a caller-owned root. No startup files
    /// or on-disk syntax cache are consulted for a snapshot test.
    #[cfg(test)]
    pub(crate) fn snapshot(path: &Path, text: String) -> Result<Self> {
        let mut cards = Self {
            snapshot: true,
            invocation: Invocation {
                sequential: true,
                command: None,
            },
            stream_rc: true,
            analysis: Some("tran".into()),
            ..Default::default()
        };
        let mut cache = CardCache {
            sources: BTreeMap::from([(path.to_owned(), Arc::new(text))]),
            campaign: Some(Arc::default()),
            ..Default::default()
        };
        cards.read_root(path, path, &mut cache)?;
        for line in &cards.lines {
            if crate::spectre::pwl::Files::file_card(line)?.is_some() {
                return Err(crate::batch_plan::snapshot::Error::Unsupported(
                    "external PWL file".into(),
                )
                .into());
            }
        }
        Self::finish_root(&mut cards, cache, Some("tran"))?;
        Ok(cards)
    }

    fn finish_root(cards: &mut Self, mut cache: CardCache, analysis: Option<&str>) -> Result<()> {
        cards.lines.retain(|line| !line.text.starts_with(OUTPUT));
        if cards.control.present && !cards.invocation.sequential && cards.spectre.is_empty() {
            // A deferred command may replace the deck sweep at only some
            // points. Replay its marker with the selected top-level cards.
            if !cards.defer_controls {
                cards
                    .control
                    .select_sweeps(std::slice::from_mut(&mut cards.lines));
            }
            if cards.control.resets_options() {
                let mut top = top_level();
                cards.control.check_temperature_reset(
                    cards
                        .lines
                        .iter()
                        .filter(|l| top(split(&l.text).0))
                        .map(|l| l.text.as_str()),
                )?;
                if cards
                    .lines
                    .iter()
                    .any(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
                {
                    cards.control.reject_conditional_reset()?;
                }
                // A guard may change the deck analyses at each grid point.
                // In that case select the options with the plot during elaboration.
                if !cards.has_deferred_cards() {
                    let (kind, deck) = cards.control.spice_sweep(analysis, cards.lines.iter());
                    let discarded = cards.control.discarded_options(kind, deck, 0)?;
                    if !discarded.is_empty() {
                        cards.lines.retain(|l| {
                            l.source
                                .as_ref()
                                .is_none_or(|s| !discarded.contains(&(s.file.clone(), s.line)))
                        });
                    }
                }
            }
        }
        commercial::lower(cards, cache.dialect, Default::default())?;
        cards.control.finish()?;
        if !cards.lines.iter().any(|l| is_include(split(&l.text).0)) {
            let mut trimmed = CardCache {
                dialect: cache.dialect,
                bins: cache.bins,
                psp: cache.psp,
                literals: cache.literals,
                ..Default::default()
            };
            if cards.campaign_includes.is_some() {
                trimmed.disk.hashes = cache.disk.hashes;
            }
            cache = trimmed;
        }
        cache.campaign = cards.preloaded.campaign.take();
        cards.waves.campaign = cache.campaign.clone();
        cards.preloaded = cache;
        // Guarded commands must stay inside their branches until selection.
        if !cards.defer_controls {
            cards.control.apply_spice_overrides(&mut cards.lines);
        }
        // Even one explicit control tran overrides ordinary windows. Keep
        // its markers until guards, includes and .alter sections are known.
        if cards.control.present
            && cards.analysis.as_deref() != Some("tran")
            && !cards.has_deferred_cards()
        {
            cards.lines.retain(|l| split(&l.text).0 != ".control");
        }
        normalize_spice_cards(cards)?;
        // Batch selects rows after isolating each analysis. The initial
        // transient reader must retain data references on other analyses.
        let defer_tables = cards.pending_tables.take().is_some();
        if !cards.invocation.sequential && cards.spectre.is_empty() && cards.rows.is_none() {
            // None selects all references. Keep the requested analysis even
            // when it cannot own a .data sweep, so it inherits no other rows.
            if defer_tables {
                let tables = crate::rows::read_hspice(&mut cards.lines, None, Default::default())?;
                cards.pending_tables = (!tables.is_empty()).then(|| Box::new(tables));
            } else {
                let single = crate::front::analysis_cards::Single::requested(cards);
                cards.rows =
                    crate::rows::hspice(&mut cards.lines, analysis.map(table_analysis), single)?;
            }
        }
        // A conditional can disable the instance that owns a source, even if
        // the file card itself is outside the lexical .if block.
        if !cards.has_deferred_cards() {
            for line in &mut cards.lines {
                cards.waves.bind(line, &mut cards.inputs)?;
            }
        }
        Ok(())
    }
    // Detect edits between parsing the source and hashing the point.
    pub(crate) fn verify_campaign_sources(
        &self,
        point: &zams_cli::campaign::PointFingerprint,
    ) -> Result<()> {
        let campaign = self
            .preloaded
            .campaign
            .as_ref()
            .ok_or("missing campaign source snapshots")?;
        let sources = campaign.files.lock().unwrap();
        let parsed = campaign.parsed.lock().unwrap();
        for (path, hash) in point.input_hashes() {
            let path = crate::source_text::canonicalize_input(path)?;
            let eager = self.preloaded.disk.hashes.get(&path);
            let deferred = sources.get(&path).map(|snapshot| &snapshot.hash);
            if [eager, deferred, parsed.get(&path)]
                .into_iter()
                .flatten()
                .any(|digest| digest != hash)
            {
                return Err(zams_cli::campaign::CampaignError::InputChanged(path).into());
            }
        }
        Ok(())
    }

    pub fn has_spice_draws(&self) -> bool {
        self.has_spice_draws_in(self.lines.iter())
    }

    pub(crate) fn has_spice_draws_in<'a>(
        &self,
        mut lines: impl Iterator<Item = &'a SpiceLine>,
    ) -> bool {
        self.preloaded.bins.values().any(|b| b.random)
            || self.spectre.iter().any(|t| t.has_spice_draws())
            || lines.any(|line| {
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
                || cmd.eq_ignore_ascii_case(".func")
                || is_include(cmd)
                || (scopes.len() > 1 && cmd.eq_ignore_ascii_case(".global"))
            {
                return true;
            }
            if cmd.eq_ignore_ascii_case(".subckt") {
                if !scopes
                    .last_mut()
                    .unwrap()
                    .insert(crate::front::subckt_name(args).to_ascii_lowercase())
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
        include: &Include<'_>,
        stack: &mut Vec<IncludeTarget>,
        cache: &mut CardCache,
        mut expansion: Option<&mut IncludeReplay>,
    ) -> Result<()> {
        let (path, _) = &include.target;
        let origin = include.origin;
        if let Some(message) = include_cycle(stack, &include.target) {
            return Err(format!("{origin}: {message}").into());
        }
        if stack.len() >= 128 {
            return Err(format!("include depth exceeds 128 at {}", path.display()).into());
        }
        stack.push(include.target.clone());
        if let Some(paths) = &mut self.campaign_includes {
            paths.push(path.clone());
        }
        self.inputs.insert(path.clone());
        // A cached SPICE tree can predate Spectre section validation.
        if include.section.is_none()
            && path
                .extension()
                .is_some_and(|s| s.eq_ignore_ascii_case("scs"))
        {
            zams_solve::SpiceTemplate::check_spectre_include(cache.source(path)?, path)
                .map_err(|e| format!("{origin}: {e}"))?;
        }
        // Cache each selected tree once, including nested eager sections.
        // Always re-read and hash its source before consulting disk.
        let publish = cache.campaign.is_none()
            && cache.sourcepath.is_empty()
            && stack.len() == 2
            && !cache.sections.contains_key(&include.target)
            && {
                cache.source(path)?;
                cache.restore(&include.target, self.invocation).is_none()
            };
        let parsed = if let Some(parsed) = cache.sections.get(&include.target) {
            parsed.clone()
        } else {
            let src = cache.source(path)?;
            #[cfg(test)]
            if self.snapshot {
                crate::batch_plan::snapshot::check_source(src, true)?;
            }
            let mut parsed = ParsedCards::default();
            if let Err(error) = parsed.parse(
                self.invocation,
                path,
                src,
                src.lines().enumerate(),
                Some(include),
            ) {
                // An earlier include can fail before this file's syntax error.
                self.append(&parsed, stack, cache, expansion)?;
                return Err(error);
            }
            let parsed = Arc::new(parsed);
            cache
                .sections
                .insert(include.target.clone(), parsed.clone());
            parsed
        };
        if include.section.is_none() && !parsed.has_content() {
            if let Some(name) = &parsed.first_section {
                return Err(format!(
                    "{origin}: {} contains only named .lib sections, select a section with .lib \"{}\" {name}",
                    path.display(), path.display()
                ).into());
            }
        }
        let lines = parsed.line_count();
        for replay in expansion
            .as_deref_mut()
            .into_iter()
            .chain([&mut self.replay])
        {
            replay
                .visit(&include.target, lines)
                .map_err(|e| format!("{origin}: {e} at {}", path.display()))?;
        }
        let start = self.lines.len();
        self.append(&parsed, stack, cache, expansion)?;
        if include.confined {
            // This range includes eager descendants and .control commands.
            // Deferred directives must carry the same policy into later passes.
            for line in &mut self.lines[start..] {
                let (cmd, args) = split(&line.text);
                if cmd.eq_ignore_ascii_case("pre_osdi") {
                    line.text = cache
                        .sourcepath
                        .confined_osdi(args)
                        .map_err(|e| crate::front::located(line, e))?;
                } else if is_include(cmd) {
                    let origin = line.source.as_ref().ok_or("missing include origin")?;
                    cache.sourcepath.confine(origin);
                }
            }
        }
        if publish {
            cache.publish(&include.target, self.invocation);
        }
        stack.pop();
        Ok(())
    }

    fn append(
        &mut self,
        parsed: &ParsedCards,
        stack: &mut Vec<IncludeTarget>,
        cache: &mut CardCache,
        mut expansion: Option<&mut IncludeReplay>,
    ) -> Result<()> {
        if !parsed.literals.is_empty() {
            Arc::make_mut(&mut cache.literals)
                .extend(parsed.literals.iter().map(|(k, v)| (k.clone(), v.clone())));
        }
        if !parsed.psp.is_empty() {
            Arc::make_mut(&mut cache.psp)
                .extend(parsed.psp.iter().map(|(k, v)| (k.clone(), v.clone())));
        }
        if !parsed.bins.is_empty() {
            Arc::make_mut(&mut cache.bins)
                .extend(parsed.bins.iter().map(|(k, v)| (k.clone(), v.clone())));
        }
        let mut start = 0;
        for (i, (end, action)) in parsed.actions.iter().enumerate() {
            self.lines.extend_from_slice(&parsed.lines[start..*end]);
            start = *end;
            match action {
                Action::RcRun {
                    first,
                    src,
                    start,
                    end,
                } => {
                    let mut lines =
                        src[*start..*end]
                            .lines()
                            .enumerate()
                            .map(|(i, raw)| SpiceLine {
                                text: physical_card(raw, None).into(),
                                source: Some(SourceLine {
                                    file: first.file.clone(),
                                    line: first.line + i,
                                }),
                            });
                    // Keep each card visible when a terminal needs dialect lowering.
                    if self.stream_rc
                        && end - start >= 256
                        && !(matches!(cache.dialect, "" | "hspice")
                            && src[*start..*end]
                                .split_whitespace()
                                .any(commercial::hspice_ground))
                    {
                        self.rc_runs.insert(
                            (first.file.clone(), first.line),
                            (src.clone(), *start..*end),
                        );
                        self.lines.extend(lines.next());
                    } else {
                        self.lines.extend(lines);
                    }
                }
                Action::Stitch(request) => self.stitches.push(request.clone()),
                Action::Include(edge) => {
                    let loaded = edge.resolve(&mut cache.sourcepath).and_then(|include| {
                        self.read_include(&include, stack, cache, expansion.as_deref_mut())
                    });
                    if loaded.is_err() && crate::outcome::json() {
                        // Failure reports still need the paths of later siblings.
                        // Resolve only their names and keep the original error.
                        for (_, action) in &parsed.actions[i + 1..] {
                            if let Action::Include(edge) = action {
                                if let Ok(include) = edge.resolve(&mut cache.sourcepath) {
                                    self.inputs.insert(include.target.0);
                                }
                            }
                        }
                    }
                    loaded?;
                }
                Action::Deferred(site) => {
                    #[cfg(test)]
                    if self.snapshot {
                        return Err(crate::batch_plan::snapshot::Error::Unsupported(
                            "deferred SPICE include".into(),
                        )
                        .into());
                    }
                    self.defer_controls = true;
                    if let Some(paths) = &mut self.include_paths {
                        // Exclude the caller of the selected include.
                        paths.insert(site.clone(), stack[1..].to_vec());
                    }
                }
                Action::Control(block, guarded) => {
                    // Keep the opening in expansion order, including blocks
                    // made entirely of output directives with no solver card.
                    let origin = SourceLine {
                        file: stack.last().unwrap().0.as_path().into(),
                        line: block.opening,
                    };
                    if self.invocation.sequential && !self.defer_controls {
                        // Count boundaries in expanded include order, including
                        // cases without a block and blocks without solver cards.
                        let from = self.control_blocks.last().map_or(0, |(at, _)| *at);
                        for line in &self.lines[from..] {
                            if split(&line.text).0.eq_ignore_ascii_case(".alter") {
                                self.control.alter_starts.push(self.control.program.len());
                            }
                        }
                    }
                    self.control_blocks.push((self.lines.len(), origin));
                    self.control.present = true;
                    // A selected guard or deferred include can clear a let
                    // before a later, unconditional write. Replay the suffix
                    // only after all intervening blocks are known.
                    self.defer_controls |= *guarded;
                    if !self.defer_controls {
                        self.control.accept(block)?;
                    }
                    block.append(&mut self.lines, &mut self.control_sites);
                }
            }
        }
        self.lines.extend_from_slice(&parsed.lines[start..]);
        Ok(())
    }

    // Let the normal SPICE selector resolve forward parameters, functions,
    // nested guards and selected includes. Only declarations and block
    // openings participate here. The solver still gets the original cards.
    fn control_declarations(
        &self,
        sources: &crate::front::Sources,
        errors: &BTreeMap<IncludeSite, String>,
    ) -> Vec<SpiceLine> {
        let mut lines = Vec::new();
        let mut blocks = self.control_blocks.iter().peekable();
        let mut depth = SpiceDepth::default();
        for i in 0..=self.lines.len() {
            while let Some((_, source)) = blocks.next_if(|(at, ..)| *at == i) {
                if depth.0 == 0 {
                    lines.push(SpiceLine {
                        text: ".control_block".into(),
                        source: Some(source.clone()),
                    });
                }
            }
            let Some(line) = self.lines.get(i) else { break };
            let cmd = lowercase(split(&line.text).0);
            if !depth.at_root(&cmd) {
                continue;
            }
            if !errors.is_empty()
                && line
                    .source
                    .as_ref()
                    .is_some_and(|at| errors.contains_key(&(at.file.clone(), at.line)))
            {
                // Project just the site, without trying to bind bad options.
                lines.push(SpiceLine {
                    text: ".field_check".into(),
                    source: line.source.clone(),
                });
                continue;
            }
            match cmd.as_ref() {
                ".output_card" | ".if" | ".elseif" | ".else" | ".endif" | ".param" | ".func"
                | ".step" | ".temp" | ".option" | ".options" | ".alter" => lines.push(line.clone()),
                _ if is_include(&cmd) => lines.push(line.clone()),
                // Project guarded language switches as directives, so a
                // surviving header cannot be mistaken for an S device.
                "simulator" if line.text == SPECTRE_HEADER => lines.push(SpiceLine {
                    text: SPECTRE_SWITCH.into(),
                    source: line.source.clone(),
                }),
                // A later source can claim a bare step, even in an include.
                // Only its name affects binding. Do not evaluate its waveform.
                _ if sources.is_stepped(&cmd) => lines.push(SpiceLine {
                    text: format!("{cmd} 1 0 0"),
                    source: line.source.clone(),
                }),
                _ => (),
            }
        }
        lines
    }

    // Only malformed cards behind parameter-dependent guards require this
    // extra selection. Use the same declarations and grid as control outputs.
    fn check_guarded_fields(&self, errors: &BTreeMap<IncludeSite, String>) -> Result<()> {
        let sources = crate::front::Sources::from_steps(self.lines.iter().map(|l| l.text.as_str()));
        let scope = Cards {
            invocation: self.invocation,
            lines: self.control_declarations(&sources, errors),
            preloaded: CardCache {
                control_sources: Some(sources),
                ..self.preloaded.clone()
            },
            ..Default::default()
        };
        let plan = crate::front::Template::new(&scope, 0)?;
        for point in 0..plan.point_count() {
            let lines = plan.reference_lines(point, &scope, &mut BTreeSet::new())?;
            for line in lines.iter().filter(|l| l.text == ".field_check") {
                if let Some(at) = &line.source {
                    if let Some(message) = errors.get(&(at.file.clone(), at.line)) {
                        return Err(message.clone().into());
                    }
                }
            }
        }
        Ok(())
    }

    fn select_control_outputs(&mut self, cache: &mut CardCache) -> Result<()> {
        // These analyses consume output selections, including OP saves. During
        // an ordinary load, leave include-only decks to the caller's grid
        // and point passes, including any diagnostics at those stages.
        if !self.control.present
            && !matches!(self.analysis.as_deref(), Some("op" | "dc" | "ac" | "tran"))
        {
            return Ok(());
        }
        let outputs = self.lines.iter().any(|line| line.text.starts_with(OUTPUT));
        let deferred = self.defer_controls
            || (outputs
                && self
                    .lines
                    .iter()
                    .any(|l| split(&l.text).0.eq_ignore_ascii_case(".if")));
        if !deferred {
            self.control.check_sweep(self.analysis.as_deref())?;
            if outputs {
                self.saves = SaveSet::collect(&self.lines, &self.option_warnings)?;
            }
            return Ok(());
        }
        self.select_deferred_outputs(cache)
    }

    fn select_deferred_outputs(&mut self, cache: &mut CardCache) -> Result<()> {
        let sources = crate::front::Sources::from_steps(self.lines.iter().map(|l| l.text.as_str()));
        let lines = self.control_declarations(&sources, &BTreeMap::new());
        if !lines.iter().any(|l| {
            matches!(l.text.as_str(), ".control_block" | SPECTRE_SWITCH)
                || l.text.starts_with(OUTPUT)
                || is_include(split(&l.text).0)
        }) {
            return Ok(());
        }
        let mut scope = Cards {
            invocation: self.invocation,
            lines,
            // Select the same guarded includes as the full deck, even when
            // a scalar --temp or --set changes which file is reachable.
            pending_overrides: self.pending_overrides.clone(),
            preloaded: CardCache {
                control_sources: Some(sources),
                ..cache.clone()
            },
            ..Default::default()
        };
        scope.finish_overrides()?;
        let plan = crate::front::Template::new(&scope, 0)?;
        let mut active_sites = BTreeSet::new();
        let mut blocks = BTreeMap::new();
        let mut run_blocks = Vec::new();
        let mut varying_runs = false;
        // An include may supply only devices or analyses. A reset is safe
        // when all selected controls are unconditional root blocks.
        let mut depth = 0usize;
        let unconditional: Vec<_> = scope
            .lines
            .iter()
            .filter_map(|line| {
                match lowercase(split(&line.text).0).as_ref() {
                    ".if" => depth += 1,
                    ".endif" => depth = depth.saturating_sub(1),
                    ".control_block" if depth == 0 => return line.source.as_ref(),
                    _ => {}
                }
                None
            })
            .collect();
        for point in 0..plan.point_count() {
            let mut selected = ControlState::default();
            let mut runs = Vec::new();
            let lines = plan.reference_lines(point, &scope, &mut BTreeSet::new())?;
            if let Some(line) = lines.iter().find(|line| line.text == SPECTRE_SWITCH) {
                return Err(SpectreSwitch(line.source.clone().unwrap()).into());
            }
            {
                let outputs = SaveSet::collect(&lines, &self.option_warnings)?;
                if point > 0 && outputs != self.saves {
                    return Err("conditional output cards change across sweep points".into());
                }
                self.saves = outputs;
            }
            for line in lines.iter().filter(|l| l.text == ".control_block") {
                let origin = line.source.as_ref().unwrap();
                let site = (origin.file.clone(), origin.line);
                let block = match blocks.entry(site) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => {
                        let block = cache.control_at(self.invocation, origin)?;
                        for (_, source) in &block.cards {
                            active_sites.insert((source.file.clone(), source.line));
                        }
                        e.insert(block)
                    }
                };
                // Each cached block has a fixed sequence of runs. Its opening
                // identifies all of them, including in the sequential reader.
                if block.first_run.is_some() {
                    runs.push(origin.clone());
                }
                selected.accept(block)?;
            }
            selected.finish()?;
            selected.check_sweep(self.analysis.as_deref())?;
            if self.invocation.sequential {
                self.batch_schedule.record(&selected.program);
            }
            if lines
                .iter()
                .filter(|l| l.text == ".control_block")
                .filter_map(|l| l.source.as_ref())
                .ne(unconditional.iter().copied())
            {
                selected.reject_conditional_reset()?;
                self.control.reject_conditional_reset()?;
            }
            // The writer opens one set of destinations for the entire sweep.
            if point == 0 {
                self.control = selected;
                run_blocks = runs;
            } else if !self
                .control
                .outputs
                .iter()
                .filter(|(_, _, o)| !matches!(o, control::Output::Quit))
                .map(|(_, s, o)| (s, o))
                .eq(selected
                    .outputs
                    .iter()
                    .filter(|(_, _, o)| !matches!(o, control::Output::Quit))
                    .map(|(_, s, o)| (s, o)))
            {
                return Err(
                    "conditional .control output requests change across sweep points".into(),
                );
            } else if runs != run_blocks {
                varying_runs = true;
                // Even a block without a write can shift another plot's
                // ordinal. Locate the inserted or omitted block in either
                // sweep direction, before the writer uses point zero's plan.
                let common = runs
                    .iter()
                    .zip(&run_blocks)
                    .take_while(|(a, b)| a == b)
                    .count();
                let longer = if runs.len() > run_blocks.len() {
                    &runs
                } else {
                    &run_blocks
                };
                self.control.check_guarded_outputs(&longer[common])?;
            }
        }
        // A constant schedule can safely replace unused cards before .data
        // lowering. Otherwise the point selector needs both candidates.
        self.defer_controls = varying_runs;
        if self.batch_schedule.programs.len() <= 1 {
            self.batch_schedule = Default::default();
        }
        // The writer assigns plot numbers from these sites before solving.
        // An inactive tran must not consume a plot number.
        if !self.control.outputs.is_empty() {
            self.control_sites
                .retain(|site| active_sites.contains(site));
        }
        Ok(())
    }

    fn read_root(&mut self, path: &Path, target: &Path, cache: &mut CardCache) -> Result<()> {
        cache.invocation = self.invocation;
        self.inputs.insert(target.to_owned());
        let src = cache.read_source(target, true)?.clone();
        let header = crate::spectre::spice_alter_header(&src)
            .or_else(|| spice_function_header(self.invocation, path, &src, cache));
        let batch = if header.is_none() {
            spice_batch_source(self.invocation, &src, path, cache)
        } else {
            None
        };
        let src = batch.as_ref().unwrap_or(&src);
        let mut lines = src.lines().enumerate();
        if header.is_none() && batch.is_none() {
            // A nested mixed-language include can expand a PDK path even
            // when the root has no variables. Compile the reader's resolved
            // lines instead of letting the solver reopen the original tree.
            // The Spectre reader accepts an overlay for this purpose. Keep
            // an existing extraction, otherwise supply zero extra cards only
            // for the duration of compilation.
            let includes = (src.contains("simulator")
                || path
                    .extension()
                    .is_some_and(|ext| ext.eq_ignore_ascii_case("scs")))
                && src.lines().any(|raw| {
                    let (cmd, args) = split(raw);
                    cmd == "include" || is_include(cmd) || is_bare_include(cmd, args)
                });
            let empty_overlay = includes && self.sens_rc.is_none();
            if empty_overlay {
                self.sens_rc = Some(Arc::default());
            }
            let mixed = crate::spectre::Template::read(src, path, path.parent().unwrap(), self);
            if empty_overlay {
                self.sens_rc = None;
            }
            if mixed? {
                cache.dialect = "spectre";
                // The mixed-language reader returns an already compiled
                // template. Retain the locations of its SPICE option cards
                // for diagnostics after selection.
                for (i, raw) in src.lines().enumerate() {
                    let (cmd, args) = split(physical_card(raw, None));
                    if cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options") {
                        for key in args
                            .split(|c: char| c.is_whitespace() || c == ',')
                            .filter(|s| !s.is_empty())
                        {
                            let name = key.split('=').next().unwrap().to_ascii_lowercase();
                            self.mixed_option_origins.insert(
                                name,
                                SourceLine {
                                    file: path.into(),
                                    line: i + 1,
                                },
                            );
                        }
                    }
                }
                self.mixed_functions |= includes;
                return Ok(());
            }
        }
        let first = lowercase(split(src.lines().next().unwrap_or_default()).0);
        if first == "simulator" && header.is_none() {
            return Err(format!("{}:1: unsupported simulator directive, use simulator lang=spice or simulator lang=spectre",path.display()).into());
        }
        // Only the root deck has a title. Keep file directives visible
        // so an encrypted block is diagnosed at its opening marker.
        if header.is_some() || !is_root_directive(&first) {
            self.title = lines.nth(header.unwrap_or(0)).map_or("", |(_, s)| s).into();
        }
        // Only source bytes are shared with includes. A root stops at .end
        // and must bypass both the in-memory and on-disk include trees.
        let mut parsed = ParsedCards::default();
        let result = parsed.parse(self.invocation, path, src, lines, None);
        if parsed.actions.is_empty() && self.lines.is_empty() && cache.bins.is_empty() {
            cache.bins = Arc::new(parsed.bins);
            self.lines = parsed.lines;
        } else {
            self.append(&parsed, &mut vec![(target.to_owned(), None)], cache, None)?;
        }
        cache.dialect = crate::compat::dialect(path, &self.title, &self.lines);
        result?;
        // Card-indexed rewrites and guarded sections need the complete
        // mutable sequence before any preprocessing or control replay.
        if !self.rc_runs.is_empty()
            && (self.control.present
                || self.has_deferred_cards()
                || self.lines.iter().any(|line| {
                    let (cmd, args) = split(&line.text);
                    matches!(lowercase(cmd).as_ref(), ".alter" | ".step" | ".data")
                        || (cmd.eq_ignore_ascii_case(".dc")
                            && args.split_whitespace().any(|arg| {
                                arg.starts_with(['r', 'R']) || arg.eq_ignore_ascii_case("temp")
                            }))
                        || parasitics::candidate(&line.text)
                }))
        {
            self.materialize_runs();
        }
        self.select_control_outputs(cache)
    }
}

#[derive(Clone, Default)]
pub(crate) struct SourcePath {
    approved: Arc<Mutex<BTreeMap<PathBuf, String>>>,
    trusted_kit: Option<PathBuf>,
    dirs: Vec<PathBuf>,
    confined: BTreeSet<IncludeSite>,
}

impl SourcePath {
    pub fn is_empty(&self) -> bool {
        self.dirs.is_empty()
    }

    fn confine(&mut self, origin: &SourceLine) {
        self.confined.insert((origin.file.clone(), origin.line));
    }

    pub fn confined(&self, origin: &SourceLine) -> bool {
        !self.confined.is_empty() && self.confined.contains(&(origin.file.clone(), origin.line))
    }
}

pub(crate) struct Include<'a> {
    pub confined: bool,
    pub target: IncludeTarget,
    section: Option<&'a str>,
    origin: &'a SourceLine,
}

impl<'a> Include<'a> {
    pub fn resolve(raw: &'a str, origin: &'a SourceLine) -> Result<Self> {
        Self::search(raw, origin, &SourcePath::default())
    }
    pub fn search(raw: &'a str, origin: &'a SourceLine, paths: &SourcePath) -> Result<Self> {
        let (file, mut section) = include_args(raw).map_err(|e| format!("{origin}: {e}"))?;
        let dir = origin.file.parent().unwrap();
        let (mut path, searched) =
            pdk_path::search(dir, file, &paths.dirs).map_err(|e| format!("{origin}: {e}"))?;
        if !path.try_exists()? {
            if let Some(installed) =
                crate::pdk::library(file, section).map_err(|e| format!("{origin}: {e}"))?
            {
                (path, section) = installed;
            }
        }
        let path = crate::source_text::canonicalize_input(&path)
            .map_err(|e| format!("{origin}: cannot open include {file}: {e}"))?;
        Ok(Self {
            confined: searched || paths.confined(origin),
            target: (path, section.map(str::to_ascii_lowercase)),
            section,
            origin,
        })
    }
}

struct CampaignSnapshot {
    text: Arc<String>,
    hash: String,
    bytes: u64,
}

// Each elaboration clones the syntax cache. Share the bytes selected by the
// nominal points across those clones, including deferred .lib and nport files.
#[derive(Default)]
pub(crate) struct CampaignSources {
    files: Mutex<BTreeMap<PathBuf, CampaignSnapshot>>,
    // Spectre and PWL readers retain only parsed lines or samples.
    parsed: Mutex<BTreeMap<PathBuf, String>>,
}

impl CampaignSources {
    pub(crate) fn record(&self, path: &Path, bytes: &[u8]) -> Result<()> {
        let hash = crate::compile::digest(bytes)?;
        let mut parsed = self.parsed.lock().unwrap();
        // Replaying a conditional or sampled deck must not replace the first digest.
        match parsed.get(path) {
            Some(first) if first != &hash => {
                Err(zams_cli::campaign::CampaignError::InputChanged(path.to_owned()).into())
            }
            Some(_) => Ok(()),
            None => {
                parsed.insert(path.to_owned(), hash);
                Ok(())
            }
        }
    }

    pub(crate) fn load(&self, path: &Path) -> std::io::Result<(Arc<String>, String)> {
        self.load_limited(path, None)
    }

    pub(crate) fn load_limited(
        &self,
        path: &Path,
        limit: Option<u64>,
    ) -> std::io::Result<(Arc<String>, String)> {
        let mut files = self.files.lock().unwrap();
        if let Some(snapshot) = files.get(path) {
            if let Some(limit) = limit.filter(|&limit| snapshot.bytes > limit) {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!("input exceeds {limit} bytes"),
                ));
            }
            return Ok((snapshot.text.clone(), snapshot.hash.clone()));
        }
        let source = crate::source_text::SourceText::load(path)?;
        let bytes = match limit {
            Some(limit) => source.bytes_limited(limit)?,
            None => source.bytes()?,
        };
        let size = bytes.len() as u64;
        let (text, hash) = CardCache::decode_snapshot(bytes)?;
        files.insert(
            path.to_owned(),
            CampaignSnapshot {
                text: text.clone(),
                hash: hash.clone(),
                bytes: size,
            },
        );
        Ok((text, hash))
    }
}

// Only syntax belongs in the cache. Replaying include edges against the
// current stack preserves cycle traces, depth limits and deferred origins.
#[derive(Clone, Default)]
pub(crate) struct CardCache {
    pub(crate) campaign: Option<Arc<CampaignSources>>,
    pub(crate) sourcepath: SourcePath,
    dialect: &'static str,
    // Deferred includes must lower control sweeps and measurements in
    // the same mode as eager includes, including during batch planning.
    invocation: Invocation,
    pub(crate) control_sources: Option<crate::front::Sources>,
    // Deferred .dc cards must see the same scalar --temp as eager cards.
    pub(crate) dc_temp_override: Option<f64>,
    // The batch planner has already copied selected top-level analysis
    // and measurement cards out of deferred includes in declaration order.
    pub(crate) batch_scheduled: bool,
    disk: disk::Disk,
    pub(crate) bins: Arc<bins::Index>,
    pub(crate) psp: Arc<psp::Index>,
    pub(crate) literals: Arc<parameters::Index>,
    sources: BTreeMap<PathBuf, Arc<String>>,
    sections: BTreeMap<IncludeTarget, Arc<ParsedCards>>,
}

impl CardCache {
    pub(crate) fn dialect(&self) -> &'static str {
        self.dialect
    }

    pub(crate) fn hspice(&self) -> bool {
        self.dialect == "hspice"
    }

    // Grid selection can read an include before point elaboration. Match
    // its command language and skip analyses already scheduled by batch.
    pub(crate) fn inherit_context(&mut self, root: &Self) {
        self.invocation = root.invocation;
        self.dialect = root.dialect;
        self.batch_scheduled = root.batch_scheduled;
        self.dc_temp_override = root.dc_temp_override;
        if !root.sourcepath.is_empty() && self.sourcepath.is_empty() {
            self.sourcepath = root.sourcepath.clone();
        }
    }

    fn control_at(&mut self, invocation: Invocation, origin: &SourceLine) -> Result<ControlBlock> {
        let mut lines = self.source(&origin.file)?.lines().enumerate();
        let (_, opening) = lines.nth(origin.line - 1).ok_or("missing .control")?;
        let (cmd, args) = split(physical_card(opening, None));
        if !cmd.eq_ignore_ascii_case(".control") {
            return Err(format!("{origin}: missing .control").into());
        }
        ControlBlock::read_with_invocation(
            invocation,
            &mut lines,
            origin.clone(),
            args,
            origin.file.parent().unwrap(),
        )
    }

    fn snapshot(
        path: &Path,
        ready: impl FnOnce(&Arc<String>),
    ) -> std::io::Result<(Arc<String>, String)> {
        let bytes = crate::source_text::SourceText::load(path)?.bytes()?;
        let (src, hash) = Self::decode_snapshot(bytes)?;
        ready(&src);
        Ok((src, hash))
    }

    fn decode_snapshot(bytes: Vec<u8>) -> std::io::Result<(Arc<String>, String)> {
        let hash = crate::compile::digest(&bytes[..])?;
        Ok((
            Arc::new(crate::source_text::SourceText::decode(bytes)),
            hash,
        ))
    }

    fn source(&mut self, path: &Path) -> Result<&Arc<String>> {
        self.read_source(path, false)
    }

    fn read_source(&mut self, path: &Path, root: bool) -> Result<&Arc<String>> {
        Ok(match self.sources.entry(path.to_owned()) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let (src, hash) = match &self.campaign {
                    Some(sources) => sources.load(path),
                    None => Self::snapshot(path, |_| {}),
                }
                .map_err(|e| {
                    if let Some(bad) = e.get_ref().and_then(|cause| {
                        cause.downcast_ref::<crate::source_text::InvalidSourceLine>()
                    }) {
                        let context = if root && bad.line == 1 {
                            "SPICE title: "
                        } else {
                            ""
                        };
                        format!("{}:{}: {context}{}", path.display(), bad.line, bad.error)
                    } else {
                        format!("{}: {e}", path.display())
                    }
                })?;
                self.disk.hashes.insert(path.to_owned(), hash);
                entry.insert(src)
            }
        })
    }
}

#[derive(Default)]
struct ParsedCards {
    first_section: Option<String>,
    bins: bins::Index,
    psp: psp::Index,
    literals: parameters::Index,
    lines: Vec<SpiceLine>,
    actions: Vec<(usize, Action)>,
}

// Resolve once per source snapshot. Publication and replay must use the
// same target that was read or validated, even if a symlink changes later.
struct EagerInclude {
    raw: String,
    origin: SourceLine,
    target: OnceLock<IncludeTarget>,
}

impl EagerInclude {
    fn resolve(&self, paths: &mut SourcePath) -> Result<Include<'_>> {
        if let Some(target) = self.target.get() {
            return Ok(Include {
                confined: paths.confined(&self.origin),
                target: target.clone(),
                section: target.1.as_deref(),
                origin: &self.origin,
            });
        }
        let include = Include::search(&self.raw, &self.origin, paths)?;
        // Preserve the search decision alongside the cached eager target.
        if include.confined {
            paths.confine(&self.origin);
        }
        let _ = self.target.set(include.target.clone());
        Ok(include)
    }
}

enum Action {
    // Syntax replay borrows consecutive R/C cards from the verified input
    // snapshot. Only the last line can still acquire a continuation.
    RcRun {
        first: SourceLine,
        src: Arc<String>,
        start: usize,
        end: usize,
    },
    Stitch(crate::rc::stitch::Request),
    Include(EagerInclude),
    Deferred(IncludeSite),
    Control(ControlBlock, bool),
}

impl ParsedCards {
    // Lines this file adds itself, without its nested includes.
    fn line_count(&self) -> usize {
        let runs = self.actions.iter().map(|(_, action)| match action {
            Action::RcRun {
                src, start, end, ..
            } => src[*start..*end].lines().count(),
            Action::Control(block, _) => block.cards.len(),
            _ => 0,
        });
        self.lines.len() + runs.sum::<usize>()
    }

    // For an unselected file these are exactly the effective unsectioned
    // cards. Includes and control commands can contribute without a line.
    fn has_content(&self) -> bool {
        !self.lines.is_empty()
            || self.actions.iter().any(|(_, action)| match action {
                Action::Control(block, _) => !block.cards.is_empty(),
                Action::Stitch(_)
                | Action::Include(..)
                | Action::Deferred(_)
                | Action::RcRun { .. } => true,
            })
    }

    fn record(&mut self, action: Action) {
        self.actions.push((self.lines.len(), action));
    }

    fn parse<'a>(
        &mut self,
        invocation: Invocation,
        path: &Path,
        src: &Arc<String>,
        lines: impl Iterator<Item = (usize, &'a str)>,
        include: Option<&Include<'_>>,
    ) -> Result<()> {
        let mut lines = lines.peekable();
        let file: Arc<Path> = path.into();
        let section = include.and_then(|edge| edge.section);
        let mut active = None;
        let mut first_definition = None;
        let mut spectre_fallback = None;
        let dir = path.parent().unwrap();
        let mut conditional_depth = 0usize;
        let mut subckts = Subckts::default();
        let mut previous = None::<usize>;
        let mut output = OutputCard::default();
        let mut data = None::<crate::rows::DataLines>;
        let mut physical = PhysicalCards::default();
        while let Some((i, raw)) = lines.next() {
            let source = || SourceLine {
                file: file.clone(),
                line: i + 1,
            };
            let card = |text| SpiceLine {
                text,
                source: Some(source()),
            };
            let raw = physical.line(raw);
            let folded;
            let raw = if raw.starts_with(['.', 'p', 'P', 'i', 'I']) && {
                let cmd = split(raw).0;
                is_include(cmd)
                    || cmd.eq_ignore_ascii_case("include")
                    || cmd.eq_ignore_ascii_case("pre_osdi")
            } {
                folded = fold_continuations(raw, &mut lines, &mut physical);
                SpiceComments::finish(&folded)
            } else {
                raw
            };
            if raw.is_empty() || raw.starts_with('*') {
                continue;
            }
            if !raw.starts_with('+')
                && (subckts.openings.is_empty() || invocation.command == Some("compat"))
            {
                output.record(&mut self.lines);
            }
            if output.continuation(raw)? {
                continue;
            }
            // The preceding card already belongs to the selected section.
            // Fold its continuations before allocating another command name.
            if let Some(rest) = raw.strip_prefix('+').filter(|_| data.is_none()) {
                if let Some(index) = previous {
                    append_continuation(&mut self.lines[index].text, rest);
                    continue;
                }
            }
            subckts.flush(&mut self.lines)?;
            let raw = if data.is_some() || split(raw).0.eq_ignore_ascii_case(".data") {
                raw.split('$').next().unwrap().trim_end()
            } else {
                raw
            };
            if raw.is_empty() {
                continue;
            }
            let (command, args) = split(raw);
            // Device names only need their original spelling at this stage.
            let cmd = if command.starts_with('.') {
                lowercase(subckt_alias(command).unwrap_or(command))
            } else {
                Cow::Borrowed(command)
            };
            if cmd == ".lib" && conditional_depth == 0 {
                let (name, tail) = file_arg(args).map_err(|e| format!("{}: {e}", source()))?;
                if tail.is_empty() {
                    let origin = source();
                    if active.is_some() || name.is_empty() {
                        return Err(format!("{origin}: invalid .lib section").into());
                    }
                    if section.is_some_and(|s| s.eq_ignore_ascii_case(name)) {
                        if let Some(first) = first_definition.replace(origin.clone()) {
                            return Err(format!(
                                "{origin}: duplicate .lib section {name} (first defined at {first})"
                            )
                            .into());
                        }
                    }
                    self.first_section.get_or_insert_with(|| name.to_owned());
                    active = Some((name.to_owned(), origin));
                    previous = None;
                    continue;
                }
            }
            if cmd == ".endl" {
                let origin = source();
                let (_, opening) = active
                    .take()
                    .ok_or_else(|| format!("{origin}: unmatched .endl"))?;
                // Foundry libraries may use a different closing label. Only
                // the opening .lib names the section for selection.
                if !args.is_empty() {
                    section_name(args)
                        .map_err(|e| format!("{origin}: {e} (.lib opened at {opening})"))?;
                }
                previous = None;
                continue;
            }
            let selected = match (&active, section) {
                (None, None) => true,
                (Some((name, _)), Some(requested)) => name.eq_ignore_ascii_case(requested),
                _ => false,
            };
            // A matching SPICE .lib takes precedence over a Spectre preamble
            // or a native section of the same name elsewhere in the file.
            if active.is_none() && cmd == "section" && section == Some(args) {
                spectre_fallback.get_or_insert_with(source);
            }
            if cmd == "simulator" && (selected || active.is_none()) {
                match crate::front::comma_fields(args)?.as_slice() {
                    ["lang", "=", "spectre", ..] if !selected => {
                        spectre_fallback.get_or_insert_with(source);
                    }
                    ["lang", "=", "spectre", ..] if conditional_depth == 0 => {
                        return Err(SpectreSwitch(source()).into());
                    }
                    ["lang", "=", "spectre", ..] => {
                        self.lines.push(card(SPECTRE_HEADER.into()));
                        previous = None;
                        continue;
                    }
                    ["lang", "=", "spice"] => {
                        previous = None;
                        continue;
                    }
                    _ => {}
                }
            }
            if !selected {
                continue;
            }
            // Match only literals that need no CLI unit rewrite. Leave
            // the final physical card mutable until all continuations,
            // including those after comments, have been seen.
            let simple_rc = |s: &str| {
                if !s.starts_with(['R', 'r', 'C', 'c'])
                    || s.contains(['=', '(', ')', '{', '}', ',', '\'', '"'])
                {
                    return false;
                }
                let (cmd, args) = split(s);
                let mut fields = args.split_whitespace();
                let Some(value) = fields.nth(2) else {
                    return false;
                };
                !cmd.contains(['.', '%'])
                    && fields.next().is_none()
                    && matches!(zams_solve::expr::parse_scale(value),
                        Ok(zams_solve::expr::ParsedScale::Scaled(n, power, 1))
                            if n.len() + zams_solve::expr::scale_len(power) == value.len())
            };
            if data.is_none() && simple_rc(raw) {
                let mut last = (i, raw);
                while let Some((j, next)) =
                    lines.next_if(|(_, next)| simple_rc(physical_card(next, None)))
                {
                    last = (j, physical_card(next, None));
                }
                if last.0 > i {
                    let offset = |s: &str| s.as_ptr() as usize - src.as_ptr() as usize;
                    let start = offset(raw);
                    let end = start + src[start..offset(last.1)].trim_end().len();
                    self.record(Action::RcRun {
                        first: source(),
                        src: src.clone(),
                        start,
                        end,
                    });
                }
                previous = Some(self.lines.len());
                self.lines.push(SpiceLine {
                    text: last.1.into(),
                    source: Some(SourceLine {
                        file: file.clone(),
                        line: last.0 + 1,
                    }),
                });
                continue;
            }
            // Keep enclosing boundaries visible even if the table is
            // missing .enddata. The row parser diagnoses the open table.
            if let Some(table) = data
                .as_mut()
                .filter(|_| !matches!(cmd.as_ref(), ".enddata" | ".ends" | ".end"))
            {
                let part = raw.strip_prefix('+');
                let text = part.unwrap_or(raw).trim();
                if table.continues(text, part.is_some()) {
                    append_continuation(&mut self.lines.last_mut().unwrap().text, text);
                } else {
                    self.lines.push(card(text.into()));
                }
                continue;
            }
            data = (cmd == ".data").then(|| crate::rows::DataLines::new(args));
            if let Some(rest) = raw.strip_prefix('+') {
                let index =
                    previous.ok_or_else(|| format!("{}: unexpected continuation", source()))?;
                append_continuation(&mut self.lines[index].text, rest);
                continue;
            }
            previous = None;
            match cmd.as_ref() {
                ".output_card" | ".control_block" => {
                    return Err(format!("{}: reserved directive {cmd}", source()).into())
                }
                ".alter" | ".step" if conditional_depth > 0 || !subckts.openings.is_empty() => {
                    return Err(format!(
                        "{}:{}: {cmd} requires the top level of the deck",
                        path.display(),
                        i + 1
                    )
                    .into());
                }
                _ if is_protection_marker(&cmd) => {
                    return Err(format!("{}: unsupported protected or encrypted {cmd} block, provide a plaintext netlist without protection markers",source()).into());
                }
                ".sweep" => {
                    return Err(format!("{}:{}: unsupported .sweep directive, use .step or an analysis with sweep data=NAME", path.display(), i + 1).into());
                }
                ".subckt" | ".ends" => subckts.pending = Some(self.lines.len()),
                ".if" => conditional_depth += 1,
                ".endif" => conditional_depth = conditional_depth.saturating_sub(1),
                _ => (),
            }
            if output.start(&cmd, args, subckts.openings.len(), source) {
                continue;
            }
            match cmd.as_ref() {
                ".control" => {
                    self.record(Action::Control(
                        ControlBlock::read_with_invocation(
                            invocation,
                            &mut lines,
                            source(),
                            args,
                            dir,
                        )?,
                        conditional_depth > 0,
                    ));
                }
                _ if zams_solve::SpiceTemplate::is_control_end(&cmd) => {
                    return Err(format!("{}:{}: invalid {raw}", path.display(), i + 1).into())
                }
                ".model" if bins::base(split(args).0).is_some() => {
                    // Keep a contiguous physical span, including any comments
                    // between continuations. Retain the folded payload only on demand.
                    let offset = |s: &str| s.as_ptr() as usize - src.as_ptr() as usize;
                    let start = offset(raw);
                    let mut end = start + raw.len();
                    while let Some((_, next)) = lines.next_if(|(_, next)| {
                        next.trim_start().starts_with(['*', '+'])
                            || physical_card(next, None).is_empty()
                    }) {
                        if next.trim_start().starts_with('+') {
                            end = offset(next) + next.len();
                        }
                    }
                    let (line, indexed) = bins::Card::index(src, start..end, source());
                    if let Some(entry) = indexed {
                        self.bins.insert((i + 1, file.clone()), entry);
                    }
                    self.lines.push(line);
                }
                _ if cmd.eq_ignore_ascii_case("pre_osdi") => {
                    let libraries =
                        pre_osdi(dir, args).map_err(|e| format!("{}: {e}", source()))?;
                    self.lines.extend(libraries.into_iter().map(card));
                }
                // Concatenated vendor files may each end with .end.
                // Only the root deck owns the end of the input.
                ".end" if include.is_some() => {}
                // Xschem wraps user code in a larger netlist. A user .end
                // inside that block can precede generated libraries and globals.
                ".end"
                    if invocation.sequential
                        && src.starts_with("** sch_path:")
                        && src
                            .lines()
                            .skip(i + 1)
                            .any(|l| l.trim() == "**** end user architecture code") => {}
                ".end" => break,
                ".opton" if invocation.sequential => {
                    self.lines.push(card(format!(".option {args}")));
                }
                ".dspf_include" => self.record(Action::Stitch(crate::rc::stitch::Request::card(
                    args,
                    dir,
                    source(),
                    conditional_depth > 0 || !subckts.openings.is_empty(),
                )?)),
                _ if is_include(&cmd) || is_bare_include(&cmd, args) => {
                    if conditional_depth > 0 || !subckts.openings.is_empty() {
                        self.record(Action::Deferred((file.clone(), i + 1)));
                        previous = Some(self.lines.len());
                        // Deferred readers recognize directives by command alone.
                        self.lines
                            .push(card(if cmd.eq_ignore_ascii_case("include") {
                                format!(".{raw}")
                            } else {
                                raw.into()
                            }));
                        continue;
                    }
                    self.record(Action::Include(EagerInclude {
                        raw: raw.into(),
                        origin: source(),
                        target: OnceLock::new(),
                    }));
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
        if subckts.openings.is_empty() {
            output.record(&mut self.lines);
        }
        output.finish()?;
        subckts.flush(&mut self.lines)?;
        subckts.finish()?;
        if let Some((name, opening)) = active {
            return Err(format!("{opening}: unclosed .lib section {name}").into());
        }
        if let (Some(name), Some(edge), None) = (section, include, first_definition) {
            let origin = edge.origin;
            if let Some(header) = spectre_fallback {
                return Err(SpectreSwitch(header).into());
            }
            return Err(format!(
                "{origin}: missing .lib section {name} in {}",
                path.display()
            )
            .into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::take_scalar_option;

    #[test]
    fn trimmed_cache_retains_dialect_for_inherited_context() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("deck.sp");
        for (option, dialect) in [("post", "hspice"), ("plotwinsize=0", "ltspice")] {
            std::fs::write(&path, format!("* test\n.option {option}\nR1 x 0 1k\n.end"))?;
            let cards = super::Cards::load(&path)?;
            assert!(cards.preloaded.sources.is_empty());
            let mut inherited = super::CardCache::default();
            inherited.inherit_context(&cards.preloaded);
            assert_eq!(inherited.dialect, dialect);
        }
        Ok(())
    }

    #[test]
    fn inactive_control_does_not_select_scripted_mode() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("inactive.sp");
        for header in [
            "plain",
            "simulator lang=spectre\nanchor (ref 0) resistor r=1k\nsimulator lang=spice",
        ] {
            for guard in [
                ".if 0",
                ".param en=0\n.if en",
                ".step param en list 0 1\n.if en > 1",
            ] {
                std::fs::write(
                    &path,
                    format!(
                        "{header}\nV1 out 0 1\n.tran 1n 2n\n{guard}\n.control\nquit\n.endc\n.endif"
                    ),
                )?;
                for sequential in [false, true] {
                    let mut cards = super::Cards {
                        invocation: super::Invocation {
                            sequential,
                            command: None,
                        },
                        analysis: Some("tran".into()),
                        ..Default::default()
                    };
                    super::Cards::load_root(&mut cards, &path, Some("tran"), None)?;
                    assert!(!cards.control.present, "{header} {guard}");
                    assert!(cards.control.program.is_empty() && cards.control.outputs.is_empty());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn spectre_batch_phase_alone_has_zero_magnitude() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("ph_let.scs");
        std::fs::write(
            &path,
            "simulator lang=spectre
parameters OUT=2
V1 (out 0) vsource phase=90
I1 (out 0) isource phase=90
V2 (ref 0) vsource mag=OUT phase=45
simulator lang=spice
R1 OUT 0 1k
.control
ac lin 2 1k 2k
let result = v(out)
print result
.endc",
        )?;
        let cards = super::Cards::load(&path)?;
        assert!(
            cards.spectre.is_empty(),
            "expected direct batch translation"
        );
        let deck = crate::front::Template::new(&cards, 0)?
            .elaborate(0, &mut Default::default())?
            .0;
        assert_eq!(deck.ac_polar(0), Some((0., 90.)));
        assert_eq!(deck.ac_polar(1), Some((0., 90.)));
        assert_eq!(deck.ac_polar(2), Some((2., 45.)));
        Ok(())
    }

    #[test]
    fn spectre_batch_reports_case_distinct_names_at_the_second_spelling() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        for (file, body, line, names) in [
            (
                "cp_let.scs",
                "parameters A=1 a=2\nV1 (out 0) vsource dc=A",
                2,
                "parameters A and a",
            ),
            (
                "cp_let.scs",
                "parameters A=1\nparameters a=2\nV1 (out 0) vsource dc=A",
                3,
                "parameters A and a",
            ),
            (
                "cn_let.scs",
                "V1 (out 0) vsource dc=1\nR1 (OUT 0) resistor r=1k",
                3,
                "nets out and OUT",
            ),
        ] {
            let path = dir.0.join(file);
            std::fs::write(
                &path,
                format!(
                    "simulator lang=spectre
{body}
simulator lang=spice
.control
op
let result = v(out)
print result
.endc"
                ),
            )?;
            let err = super::Cards::load(&path).err().unwrap().to_string();
            assert!(
                err.contains(&format!("{file}:{line}: case-distinct Spectre {names}")),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn end_ignores_inline_text_and_the_entire_trailer() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        for header in ["title", "simulator lang=spice"] {
            for end in [
                ".end",
                "  .EnD trailing text",
                ".END; comment",
                ".end // note",
                ".end trailing text \\",
            ] {
                std::fs::write(
                    &deck,
                    format!(
                        "{header}\nV1 a 0 1\nR1 a 0 1k\n{end}\n* trailer\n+ ignored\n\
                         .ends stray\n.include missing.inc\nsimulator lang=spice\n.func broken"
                    ),
                )?;
                let circuit = crate::deck::load_deck(&deck, &Default::default())?.circuit()?;
                assert!(circuit.branch("v1").is_some());
            }
        }
        Ok(())
    }

    #[test]
    fn unterminated_subckt_reports_the_opening_at_end_or_eof() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        for header in ["title", "simulator lang=spice"] {
            for tail in ["", ".end\n.ends Cell"] {
                std::fs::write(
                    &deck,
                    format!("{header}\n.subckt Cell a\nR1 a 0 1k\n{tail}"),
                )?;
                let err = super::Cards::load(&deck).err().unwrap().to_string();
                assert!(
                    err.contains("deck.sp:2:")
                        && err.contains(".subckt Cell")
                        && err.contains("missing .ends"),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn stray_and_mismatched_ends_report_the_closing_card() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        for header in ["title", "simulator lang=spice"] {
            std::fs::write(&deck, format!("{header}\n.ends stray"))?;
            let err = super::Cards::load(&deck).err().unwrap().to_string();
            assert!(err.contains("deck.sp:2: unmatched .ends"), "{err}");

            std::fs::write(
                &deck,
                format!("{header}\n.subckt Outer p\n.SUBCKT Inner(p)\n.EnDs Outer\n.ends"),
            )?;
            let err = super::Cards::load(&deck).err().unwrap().to_string();
            assert!(
                err.contains("deck.sp:4:")
                    && err.contains(".ends Outer")
                    && err.contains("Inner")
                    && err.contains("deck.sp:3"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn only_unnested_ends_may_drop_a_mismatched_label() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        std::fs::write(&deck, "title\n.subckt cell p\nR1 p 0 1k\n.ends typo\n.end")?;
        let cards = super::Cards::load(&deck)?;
        assert_eq!(cards.lines[2].text, ".ends");
        for header in ["title", "simulator lang=spice"] {
            std::fs::write(
                &deck,
                format!("{header}\n.subckt outer p\n.subckt cell p\n.ends typo\n.ends outer"),
            )?;
            let error = super::Cards::load(&deck).err().unwrap().to_string();
            assert!(
                error.contains("deck.sp:4: .ends typo does not match .subckt cell"),
                "{error}"
            );
        }
        Ok(())
    }

    #[test]
    fn nested_ends_accepts_omitted_and_case_insensitive_names() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        for header in ["title", "simulator lang=spice"] {
            std::fs::write(
                &deck,
                format!(
                    "{header}\n.subckt Outer p\n.subckt Inner p\n.ends\n+ iNNER\n.ends $note\n.end"
                ),
            )?;
            super::Cards::load(&deck)?;
        }
        Ok(())
    }

    #[test]
    fn continued_subckt_cards_match_single_lines_and_origins() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let model = dir.0.join("cell ; $ model.inc");
        std::fs::write(
            &model,
            "* library\r\n.SuBcKt Cell (p,\r\n+ n) params:r=1k ; default\r\n\
             Rload p n {r}\r\n.EnDs Cell",
        )?;
        let continued = r#"title
.InClUdE ".//cell ; $ model.inc" // file
.PaRaMs base=1k ; comment
* between parts
  + scale={1 + 1} $ignored
.if 1
Xone (Out,
+ 0) cell // master
+ params:r='base * scale' ; value
V1 Out 0
+ DC 1V
.endif
.end"#;
        std::fs::write(&deck, continued)?;
        let cards = super::Cards::load(&deck)?;
        let deck = zams_api::clean_canonicalize(&deck)?;
        let model = zams_api::clean_canonicalize(&model)?;
        let actual: Vec<_> = cards
            .lines
            .iter()
            .map(|line| {
                let at = line.source.as_ref().unwrap();
                (at.file.as_ref(), at.line, line.text.as_str())
            })
            .collect();
        assert_eq!(
            actual,
            [
                (model.as_path(), 2, ".SuBcKt Cell (p, n) params: r=1k"),
                (model.as_path(), 4, "Rload p n {r}"),
                (model.as_path(), 5, ".EnDs Cell"),
                (deck.as_path(), 3, ".param base=1k scale={1 + 1}"),
                (deck.as_path(), 6, ".if 1"),
                (
                    deck.as_path(),
                    7,
                    "Xone (Out, 0) cell params: r='base * scale'"
                ),
                (deck.as_path(), 10, "V1 Out 0 DC 1"),
                (deck.as_path(), 12, ".endif"),
            ]
        );

        // Keep the starting lines fixed so the comparison includes source locations.
        std::fs::write(
            &model,
            "* library\n.SuBcKt Cell (p, n) params: r=1k\n\nRload p n {r}\n.EnDs Cell",
        )?;
        std::fs::write(
            &deck,
            "title\n.include 'cell ; $ model.inc'\n.param base=1k scale={1 + 1}\n\n\n.if 1\n\
             Xone (Out, 0) cell params: r='base * scale'\n\n\nV1 Out 0 DC 1\n\n.endif\n.end",
        )?;
        let single = super::Cards::load(&deck)?;
        assert!(cards
            .lines
            .iter()
            .map(|l| (&l.source, &l.text))
            .eq(single.lines.iter().map(|l| (&l.source, &l.text))));
        let render = |cards: &super::Cards| -> crate::Result<Vec<_>> {
            let template = crate::front::Template::new(cards, 0)?;
            let lines = template.reference_lines(0, cards, &mut Default::default())?;
            Ok(lines
                .into_owned()
                .into_iter()
                .map(|l| (l.source, l.text))
                .collect())
        };
        assert_eq!(render(&cards)?, render(&single)?);
        Ok(())
    }

    #[test]
    fn windows_relative_library_keeps_crlf_source_location() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let models = dir.0.join("model kit");
        std::fs::create_dir(&models)?;
        let lib = models.join("part.lib");
        std::fs::write(&lib, ".lib tt\r\n* comment\r\nR1 p 0 1k\r\n.endl\r\n")?;
        std::fs::write(&deck, "title\r\n.lib 'model kit\\part.lib' TT\r\n.end\r\n")?;
        let cards = super::Cards::load(&deck)?;
        assert_eq!(cards.title, "title");
        let origin = cards.lines[0].source.as_ref().unwrap();
        assert_eq!(origin.file.as_ref(), zams_api::clean_canonicalize(&lib)?);
        assert_eq!(origin.line, 3);
        Ok(())
    }

    #[test]
    fn nport_paths_resolve_beside_the_declaring_card() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let origin = super::SourceLine {
            file: dir.0.join("circuit.scs").into(),
            line: 1,
        };
        assert_eq!(
            super::nport_path(r#""rf data\load.s1p""#, &origin)?,
            dir.0.join("rf data").join("load.s1p")
        );
        assert!(super::nport_path("''", &origin).is_err());
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn native_names_and_windows_roots_are_preserved() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let literal = r"kit\part.inc";
        std::fs::write(dir.0.join(literal), "")?;
        for name in [
            literal,
            r"\\server\share\part",
            r"C:\kit\part",
            r"\kit\part",
        ] {
            assert_eq!(super::deck_path(&dir.0, name), dir.0.join(name));
        }
        Ok(())
    }

    #[test]
    fn spice_include_reports_unselected_spectre_sections() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let section = "section tt\nparameters rr=1k\nendsection tt";
        for text in [
            section.to_owned(),
            format!("simulator lang=spectre\nlibrary l\n{section}\nendlibrary l"),
        ] {
            std::fs::write(dir.0.join("corners.scs"), text)?;
            for header in ["title", "simulator lang=spice"] {
                std::fs::write(&deck, format!("{header}\n.include \"corners.scs\""))?;
                let err = super::Cards::load(&deck).err().unwrap().to_string();
                assert!(
                    err.contains("deck.sp:2") && err.contains("corners.scs"),
                    "{err}"
                );
                assert!(err.contains("section=tt"), "{err}");
            }
        }
        Ok(())
    }

    #[test]
    fn self_include_reports_the_closing_card_in_both_spice_readers() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        for header in ["title", "simulator lang=spice"] {
            std::fs::write(&deck, format!("{header}\n.include './deck.sp'"))?;
            let err = super::Cards::load(&deck).err().unwrap().to_string();
            assert_eq!(
                err,
                format!(
                    "{}:2: cyclic include or .lib: deck.sp -> deck.sp",
                    zams_api::clean_canonicalize(&deck)?.display()
                )
            );
        }
        Ok(())
    }

    #[test]
    fn include_cycle_omits_the_prefix_and_distinguishes_same_named_files() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        std::fs::create_dir(dir.0.join("nested"))?;
        std::fs::write(&deck, "title\n.include a.inc")?;
        std::fs::write(dir.0.join("a.inc"), ".inc nested/a.inc")?;
        let last = dir.0.join("nested/a.inc");
        std::fs::write(&last, "* back edge\n.include '../a.inc'")?;
        let err = super::Cards::load(&deck).err().unwrap().to_string();
        assert_eq!(
            err,
            format!(
                "{}:2: cyclic include or .lib: a.inc -> {} -> a.inc",
                zams_api::clean_canonicalize(&last)?.display(),
                std::path::Path::new("nested").join("a.inc").display()
            )
        );
        Ok(())
    }

    #[test]
    fn lib_cycle_tracks_sections_case_insensitively_across_includes() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&deck, "title\n.lib models.lib TT")?;
        std::fs::write(
            &lib,
            ".lib tt\n.include link.inc\n.endl\n.lib ff\n.lib ./models.lib Tt\n.endl",
        )?;
        std::fs::write(dir.0.join("link.inc"), ".lib models.lib FF")?;
        let err = super::Cards::load(&deck).err().unwrap().to_string();
        assert_eq!(
            err,
            format!("{}:5: cyclic include or .lib: models.lib[tt] -> link.inc -> models.lib[ff] -> models.lib[tt]", zams_api::clean_canonicalize(&lib)?.display())
        );
        Ok(())
    }

    #[test]
    fn lib_cycle_takes_precedence_at_the_include_depth_limit() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        std::fs::write(&deck, "title\n.lib corners.lib c0")?;
        // The root and 127 distinct sections fill the active stack.
        let mut library = String::new();
        for i in 0..127 {
            let next = if i == 126 { 125 } else { i + 1 };
            library.push_str(&format!(".lib c{i}\n.lib corners.lib c{next}\n.endl\n"));
        }
        std::fs::write(dir.0.join("corners.lib"), library)?;
        let err = super::Cards::load(&deck).err().unwrap().to_string();
        assert!(err.ends_with("cyclic include or .lib: corners.lib[c125] -> corners.lib[c126] -> corners.lib[c125]"), "{err}");
        Ok(())
    }

    #[test]
    fn lib_selection_uses_the_opening_name_with_optional_endl_labels() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&deck, "title\n.lib models.lib mos_tt")?;
        for label in ["", "mos_tt", "MOS_TT", "tt", "'mos_ss'"] {
            std::fs::write(
                &lib,
                format!(
                    ".lib mos_ss\n.param r=2\n.endl mos_tt\n\
                     .LIB 'Mos_Tt' $ typical\n.param r=1\n.ENDL {label} $ end\n\
                     .lib mos_ff\n.param r=3\n.endl mos_ff"
                ),
            )?;
            let cards = super::Cards::load(&deck)?;
            let lines: Vec<_> = cards.lines.iter().map(|line| line.text.as_str()).collect();
            assert_eq!(lines, [".param r=1"], "closing label {label:?}");
        }
        Ok(())
    }

    #[test]
    fn mismatched_endl_reports_closing_and_opening_lines() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&deck, "title\n.lib models.lib tt")?;
        std::fs::write(
            &lib,
            "* corners\r\n\r\n.LIB 'Tt' $ typical\r\n* body\r\n.ENDL ss extra $ stale",
        )?;
        let err = super::Cards::load(&deck).err().unwrap().to_string();
        let lib = zams_api::clean_canonicalize(&lib)?;
        let path = lib.display();
        assert_eq!(
            err,
            format!("{path}:5: invalid .lib section ss extra (.lib opened at {path}:3)")
        );
        Ok(())
    }

    #[test]
    fn duplicate_lib_section_reports_both_definitions() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&deck, "title\n.lib models.lib Tt")?;
        std::fs::write(
            &lib,
            "* corners\n.lib tt\n.endl\n.lib ss\n.endl SS\n.lib TT $ duplicate\n.endl",
        )?;
        let err = super::Cards::load(&deck).err().unwrap().to_string();
        let lib = zams_api::clean_canonicalize(&lib)?;
        let path = lib.display();
        assert_eq!(
            err,
            format!("{path}:6: duplicate .lib section TT (first defined at {path}:2)")
        );
        Ok(())
    }

    #[test]
    fn missing_lib_section_reports_nested_request_and_target() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let caller = dir.0.join("corners.lib");
        let target = dir.0.join("device models.lib");
        std::fs::write(&deck, "title\n.lib corners.lib tt")?;
        std::fs::write(
            &caller,
            ".lib TT\n* devices\n\n.lib 'device models.lib' Fast\n.endl",
        )?;
        std::fs::write(&target, ".lib slow\n.endl Fast")?;
        let err = super::Cards::load(&deck).err().unwrap().to_string();
        assert_eq!(
            err,
            format!(
                "{}:4: missing .lib section Fast in {}",
                zams_api::clean_canonicalize(&caller)?.display(),
                zams_api::clean_canonicalize(&target)?.display()
            )
        );
        Ok(())
    }

    #[test]
    fn unclosed_lib_section_reports_its_opening_line() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let lib = dir.0.join("models.lib");
        std::fs::write(&lib, ".lib ss\n.endl slow\n.lib tt\n.param r=1\n")?;
        for requested in ["tt", "ss"] {
            std::fs::write(&deck, format!("title\n.lib models.lib {requested}"))?;
            let err = super::Cards::load(&deck).err().unwrap().to_string();
            assert_eq!(
                err,
                format!(
                    "{}:3: unclosed .lib section tt",
                    zams_api::clean_canonicalize(&lib)?.display()
                )
            );
        }
        Ok(())
    }

    #[test]
    fn repeated_sibling_includes_can_reuse_a_library_section() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        std::fs::write(&deck, "title\n.include a.inc\n.include a.inc")?;
        std::fs::write(dir.0.join("a.inc"), ".lib models.lib tt")?;
        std::fs::write(
            dir.0.join("models.lib"),
            ".lib tt\n.lib models.lib base\n.endl\n.lib base\n.param r=1\n.endl",
        )?;
        let cards = super::Cards::load(&deck)?;
        let lines: Vec<_> = cards.lines.iter().map(|line| line.text.as_str()).collect();
        assert_eq!(lines, [".param r=1", ".param r=1"]);
        Ok(())
    }

    #[test]
    fn bare_quoted_includes_resolve_relative_to_each_spice_file() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let models = dir.0.join("models");
        std::fs::create_dir(&models)?;
        std::fs::write(&deck, "corner\n.lib models/corners.lib tt\n.end")?;
        std::fs::write(
            models.join("corners.lib"),
            r#".lib ss
include "missing.spice"
.endl ss
.lib tt
Iinclude n1 n2 1m
InClUdE 'device wrapper.spice' $wrapper
.endl tt"#,
        )?;
        std::fs::write(
            models.join("device wrapper.spice"),
            "include \"device.pm3\" // model\ninclude n1 n2 1m",
        )?;
        let model = models.join("device.pm3");
        std::fs::write(&model, ".model nfet nmos")?;
        let cards = super::Cards::load(&deck)?;
        let lines: Vec<_> = cards.lines.iter().map(|l| l.text.as_str()).collect();
        assert_eq!(
            lines,
            ["Iinclude n1 n2 1m", ".model nfet nmos", "include n1 n2 1m"]
        );
        assert!(cards
            .inputs
            .contains(&zams_api::clean_canonicalize(&model)?));
        assert!(!cards.has_deferred_cards());
        Ok(())
    }

    #[test]
    fn bare_include_requires_exactly_one_quoted_path() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let deck = dir.0.join("deck.sp");
        let ordinary = [
            "include n1 n2 1m",
            "include n1 $n2 1m",
            "include \"n1\" n2 1m",
            "INCLUDE 'n1' 'n2' 1m",
            "Iinclude \"file.pm3\"",
            "include_extra 'file.pm3'",
            "include file.pm3",
            "include \"\"",
            "include 'one' 'two'",
            "include \"file.pm3\"suffix",
            "include \"unterminated",
        ];
        std::fs::write(&deck, format!("title\n{}", ordinary.join("\n")))?;
        let cards = super::Cards::load(&deck)?;
        let lines: Vec<_> = cards.lines.iter().map(|l| l.text.as_str()).collect();
        assert_eq!(lines, ordinary);
        assert!(!cards.has_deferred_cards());
        Ok(())
    }

    #[test]
    fn issue_2094_continuation_keeps_comment_markers_inside_open_quotes() {
        for quote in ['\'', '"'] {
            let prefix = format!(".param name={quote}a b");
            let part = format!("+ c ; $ // d{quote}");
            let raw = format!("{part} ; ignored");
            let mut state = super::PhysicalCards::default();
            assert_eq!(super::physical_card(&prefix, Some(&mut state)), prefix);
            let mut continued = state;
            assert_eq!(super::physical_card(&raw, Some(&mut continued)), part);
            assert_eq!(
                super::physical_card("R1 a 0 1k ; new", Some(&mut state)),
                "R1 a 0 1k"
            );
        }
    }

    #[test]
    fn slash_comments_leave_quoted_model_fields_and_paths_intact() {
        for card in [
            r#".model m native label="a//b" url="https://host/path" file='dir//name.inc'"#,
            r#".include "dir//cell.inc""#,
            "M1 d g 0 0 n w=w l=l",
        ] {
            assert_eq!(
                super::physical_card(&format!("{card}// trailing"), None),
                card
            );
        }
    }

    #[test]
    fn double_slashes_in_unquoted_include_paths_survive_inline_comments() {
        for card in [
            ".include /opt/pdk//models.spice",
            ".inc //server/models.spice",
            "include .//x.sp",
            ".include 'cell ; // $ model.inc'",
            ".lib pdk//cells.lib tt",
            "R1 a 0 1k",
        ] {
            assert_eq!(super::physical_card(&format!("{card} // note"), None), card);
        }
        assert_eq!(super::physical_card("R1 a 0 1k//note", None), "R1 a 0 1k");
    }

    #[test]
    fn continued_include_paths_and_quoted_comments_survive_all_readers() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let root = dir.0.join("main.sp");
        let pdk = dir.0.join("pdk");
        std::fs::create_dir(&pdk)?;
        std::fs::write(
            pdk.join("models.lib"),
            ".lib tt//typical\n.param r='500 +\n+ 500' ; total\n.endl tt",
        )?;
        std::fs::write(pdk.join("x.sp"), ".param r='500 + ; first\n+ 500'")?;
        for request in [
            ".lib pdk//models.lib\n+ tt",
            ".lib pdk//models.lib\n* gap\n\n+ tt//select",
            ".include\n+ pdk//x.sp",
            "InClUdE .//pdk/x.sp",
        ] {
            std::fs::write(dir.0.join("wrapper.inc"), request)?;
            for include in [request, ".include wrapper.inc"] {
                for title in ["* paths", "simulator lang=spice"] {
                    std::fs::write(&root, format!("{title}\n{include}\nR1 in 0 {{r}}\n.end"))?;
                    let deck = zams_solve::parse_spice_file(&root)?;
                    assert_eq!(deck.elements()[0].args, ["1000"], "{title} {request}");
                    if title.starts_with('*') {
                        let cards = super::Cards::load(&root)?;
                        assert_eq!(cards.lines[0].text, ".param r='500 + 500'", "{request}");
                        assert_eq!(
                            cards.lines[0].source.as_ref().unwrap().line,
                            if request.starts_with(".lib") { 2 } else { 1 }
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn lib_section_names_end_at_attached_comments() -> crate::Result<()> {
        assert_eq!(super::physical_card(".lib tt// typical", None), ".lib tt");
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("deck.sp");
        std::fs::write(&path, "corner\n.lib .//models.lib tt//select\n.end")?;
        std::fs::write(
            dir.0.join("models.lib"),
            ".lib tt//typical\nR1 out 0 1k\n.endl tt",
        )?;
        let cards = super::Cards::load(&path)?;
        assert_eq!(cards.lines.len(), 1);
        assert_eq!(cards.lines[0].text, "R1 out 0 1k");
        Ok(())
    }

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

    #[test]
    fn skip_top_level_output_cards_with_their_continuations() -> crate::Result<()> {
        let temp = crate::Scratch::new()?;
        let path = temp.0.join("test.sp");
        std::fs::write(
            &path,
            "* title
R1 a 0 1k
.SAVE v(a)
* comment
+ v(b)
+ i(v1)
.Probe tran v(a)
.print tran v(a)
+ v(b)
.tran 1n 2n
.meas tran peak max v(a)
.printout v(a)
.subckt cell a
.save v(a)
.ends",
        )?;
        let cards = super::Cards::load(&path)?;
        let lines: Vec<_> = cards.lines.iter().map(|l| l.text.as_str()).collect();
        assert_eq!(
            lines,
            [
                "R1 a 0 1k",
                ".tran 1n 2n",
                ".meas tran peak max v(a)",
                ".printout v(a)",
                ".subckt cell a",
                ".save v(a)",
                ".ends"
            ]
        );
        Ok(())
    }

    #[test]
    fn print_and_save_deduplicate_normalized_signals() -> crate::Result<()> {
        for directive in [".print", ".save"] {
            for analysis in ["", "TrAn", "dC", "Op", "NoIsE", "aC"] {
                let args = format!(
                    "{analysis} V(Out), i(X1.Vs) v(out) V(OUT, ref) I( x1.vs ) v(out,REF) v(out,0)"
                );
                let signals = super::parse_output_card(directive, &args)?;
                let mut labels: Vec<_> = signals.iter().map(|s| s.label()).collect();
                labels.sort();
                assert_eq!(labels, ["i(x1.vs)", "v(out)", "v(out,0)", "v(out,ref)"]);
            }
            let ac = super::parse_output_card(directive, "Ac VdB(out) vdb(OUT) VP(out) v(out)")?;
            assert_eq!(ac.len(), 3);
        }
        Ok(())
    }

    #[test]
    fn print_and_save_are_advisory_in_both_spice_readers() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        for header in ["title", "simulator lang=spice"] {
            std::fs::write(
                &file,
                format!(
                    "{header}
V1 a 0 1
R1 a 0 1k
.SaVe AlL
.PrInT TrAn V(X1.P,
* comment
+ X1.N), i(Vs)
+ v(x1.p,x1.n)
.SAVE V(a) v(A)
+ I(v1)"
                ),
            )?;
            let circuit = crate::deck::load_deck(&file, &Default::default())?.circuit()?;
            assert!(circuit.probe_node("a").is_some());
            assert!(circuit.branch("v1").is_some());
        }
        Ok(())
    }

    #[test]
    fn ngspice_output_vectors_coexist_with_checked_probes() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("output.sp");
        for header in ["title", "simulator lang=spice"] {
            std::fs::write(
                &file,
                format!(
                    "{header}
R1 out 0 1k
.save @m1[id]
+ @m.x1.m2[gm] v(out)
.print tran all
.print noise onoise_spectrum INOISE_SPECTRUM"
                ),
            )?;
            let circuit = crate::deck::load_deck(&file, &Default::default())?.circuit()?;
            assert!(circuit.probe_node("out").is_some());
        }
        for (directive, args) in [
            (".save", "@m1[id] v()"),
            (".print", "tran all i(v1,v2)"),
            (".print", "noise onoise_spectrum v(out"),
        ] {
            assert!(super::parse_output_card(directive, args).is_err(), "{args}");
        }
        Ok(())
    }

    #[test]
    fn print_and_save_report_bad_signals_at_the_directive() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        for header in ["title", "simulator lang=spice"] {
            for directive in [".print", ".save"] {
                for (args, reason) in [
                    ("TrAn", "at least one signal"),
                    ("v()", "node name"),
                    ("DC i( )", "branch name"),
                    ("v(a,)", "reference node"),
                    ("v(a,b,c)", "one or two nodes"),
                    ("i(v1,v2)", "exactly one branch"),
                    ("i(x1..vs)", "empty path component"),
                    ("v(a b)", "unexpected character"),
                    ("v(a),,i(v1)", "empty probe"),
                    ("v(a", "unclosed"),
                    ("i(v1))", "unmatched"),
                    ("v(a)extra", "expected"),
                    ("v(a) V(A) p(r1)", "unknown signal expression"),
                    ("v(a)\n+ I()", "branch name"),
                    ("unknown", "unknown signal expression"),
                ] {
                    std::fs::write(&file, format!("{header}\nR1 a 0 1k\n{directive} {args}"))?;
                    let err = super::Cards::load(&file).err().unwrap().to_string();
                    assert!(
                        err.contains("test.sp:3:")
                            && err.contains(directive)
                            && err.contains(&args.replace("\n+ ", " "))
                            && err.contains(reason),
                        "{err}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn probe_cards_validate_complete_expressions_without_selecting_outputs() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        std::fs::write(
            &file,
            "title
R1 a 0 1k
.Probe TRAN V(X1.X2.p,
* continuation
+ X1.X2.n), I(X1.X2.Vs)
+ v(out[2]) v(0)
.tran 1n 2n
.probe ac vdb(x%2e1.out,0)
.probe v(out+) v(vdd!) v(net<3>) v(bus<7:0>,in-)
.probe alli
.probe vd(m1:d,m1:s)
.probe p(r1)
.probe ib(q1)
.probe tran custom(a, b), V(out+,in-)
+ ib(q1) I(v1)",
        )?;
        let cards = super::Cards::load(&file)?;
        assert!(cards
            .lines
            .iter()
            .map(|l| l.text.as_str())
            .eq(["R1 a 0 1k", ".tran 1n 2n"]));
        Ok(())
    }

    #[test]
    fn probe_card_errors_include_source_and_bad_argument() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        for header in ["title", "simulator lang=spice"] {
            for (args, reason) in [
                ("v(a,)", "reference node"),
                ("alli V()", "node name"),
                ("p(r1), I(v1,v2)", "exactly one branch"),
                ("vd(m1:d,m1:s) v(out+,net<3)", "closing"),
                ("v(a b)", "unexpected character"),
                ("v(a\x7fb)", "unexpected character"),
                ("i(v1\t)", "unexpected character"),
                ("i(v%zz)", "%25"),
                ("v(out+))", "unmatched"),
                ("v(x1..p,n)", "empty path component"),
                ("v(p,\n+ x1..n)", "reference node"),
                ("i(x1.x2.)", "branch name"),
                ("i(v1,v2)", "exactly one branch"),
                ("v(a),,i(v1)", "empty probe"),
                ("v(a", "unclosed"),
            ] {
                std::fs::write(&file, format!("{header}\nR1 a 0 1k\n.probe tran {args}"))?;
                let err = super::Cards::load(&file).err().unwrap().to_string();
                assert!(
                    err.contains("test.sp:3:") && err.contains(".probe") && err.contains(reason),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn output_cards_do_not_relax_control_command_checks() -> crate::Result<()> {
        let temp = crate::Scratch::new()?;
        let path = temp.0.join("test.sp");
        std::fs::write(
            &path,
            "* title\n.save all\n.control\nprint v(a)\nalter r1=5\n.endc",
        )?;
        let error = super::Cards::load(&path).err().unwrap().to_string();
        assert!(
            error.contains("unsupported .control command: alter"),
            "{error}"
        );
        Ok(())
    }
}
