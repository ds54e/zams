//! File-relative includes and section selection, before declaration lookup.
use super::{error, fields, located, structural::Declarations};
use crate::{
    front::{MixedCard, MixedConditions},
    source_text::SourceText,
    Result,
};
use std::{
    borrow::Cow,
    collections::{btree_map::Entry, BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    sync::{Arc, OnceLock},
};
use zams_solve::{SourceLine, SpiceTemplate};

// Only the reader can attach validated native-code bindings. A deck cannot
// forge one by spelling a model or a path in a card.
#[derive(Clone)]
pub(super) enum Include {
    Deferred {
        insensitive: bool,
        sources: super::ahdl::Sources,
        depth: usize,
        inherited: bool,
        replaced_temperature: bool,
        overrides: Option<Arc<CliOverrides>>,
        functions: Option<Arc<crate::front::Functions>>,
    },
    Ahdl {
        unit: Arc<super::ahdl::Unit>,
        module: usize,
    },
}

#[derive(Clone)]
pub(super) struct Line {
    pub spice: bool,
    pub inline: Option<String>,
    pub primary: bool,
    pub text: String,
    pub origin: SourceLine,
    pub outer: Option<Box<(String, SourceLine)>>,
    pub include: Option<Arc<Include>>,
}

impl Line {
    pub(super) fn name(&self) -> &str {
        super::split(&self.text)
            .0
            .split('(')
            .next()
            .unwrap_or_default()
    }

    pub(super) fn cli_override(&self) -> Option<(&'static str, &str)> {
        if self.origin.file.as_ref() != Path::new(super::CLI_ORIGIN) {
            return None;
        }
        let (cmd, args) = super::split(&self.text);
        match cmd {
            ".temp" => Some(("--temp", "temp")),
            ".param" => Some(("--set", args.split_once('=')?.0)),
            ".step" => Some(("--set", crate::front::step_name(args)?)),
            _ => None,
        }
    }

    pub(super) fn inherit_include(&mut self) {
        if let Some(Include::Deferred { inherited, .. }) = self.include.as_mut().map(Arc::make_mut)
        {
            *inherited = true;
        }
    }

    fn structural_default(&self) -> bool {
        let (cmd, args) = super::split(&self.text);
        super::is_parameters(&self.text)
            || [".param", ".temp", ".option", ".options"]
                .iter()
                .any(|name| cmd.eq_ignore_ascii_case(name))
            || (!self.spice && super::split(args).0 == "options")
    }

    fn temperature_card(&self) -> bool {
        let (cmd, args) = super::split(&self.text);
        self.spice
            && (cmd.eq_ignore_ascii_case(".temp")
                || (cmd.eq_ignore_ascii_case(".step") && crate::front::is_temperature_step(args)))
    }

    // A scalar alter supersedes inherited temperature axes, including
    // those in files that will only be opened after guard selection.
    pub(super) fn keep_after_temperature_alter(&mut self) -> bool {
        if let Some(Include::Deferred {
            replaced_temperature,
            ..
        }) = self.include.as_mut().map(Arc::make_mut)
        {
            *replaced_temperature = true;
        }
        !self.temperature_card()
    }

    pub(super) fn declare_function(&self, functions: &mut crate::front::Functions) -> Result<()> {
        functions.declare(
            &zams_solve::SpiceLine {
                text: self.text.clone(),
                source: Some(self.origin.clone()),
            },
            &BTreeSet::new(),
        )
    }

    pub(super) fn expand_functions(&mut self, functions: &crate::front::Functions) -> Result<()> {
        let mut card = zams_solve::SpiceLine {
            text: std::mem::take(&mut self.text),
            source: Some(self.origin.clone()),
        };
        functions.line(&mut card)?;
        self.text = card.text;
        Ok(())
    }

    pub(super) fn ahdl_args(&self) -> Option<&str> {
        let (cmd, args) = super::split(&self.text);
        (!self.spice && cmd == "ahdl_include" && !args.starts_with('(')).then_some(args)
    }

    pub(super) fn is_include(&self) -> bool {
        let (cmd, args) = super::split(&self.text);
        if self.spice {
            crate::cards::is_include(cmd) || crate::cards::is_bare_include(cmd, args)
        } else {
            cmd == "include"
        }
    }

    // Native keywords are case sensitive. In SPICE only dotted directives
    // open or close a cell, even if a device is named "ends".
    pub(super) fn opens_cell(&self) -> bool {
        let cmd = super::split(&self.text).0;
        if self.spice {
            cmd.eq_ignore_ascii_case(".subckt")
        } else {
            cmd == "subckt"
        }
    }

    pub(super) fn closes_cell(&self) -> bool {
        let cmd = super::split(&self.text).0;
        if self.spice {
            cmd.eq_ignore_ascii_case(".ends")
        } else {
            cmd == "ends"
        }
    }

    pub(super) fn directive(text: String, origin: SourceLine) -> Self {
        Self::new(text, origin, true)
    }

    pub(super) fn new(text: String, origin: SourceLine, spice: bool) -> Self {
        Self {
            text,
            origin,
            spice,
            primary: false,
            inline: None,
            outer: None,
            include: None,
        }
    }
}

// A SPICE-only deck can use the language header in place of its title.
// Leave .alter guards and includes to the per-case SPICE expander. A later
// language switch still needs the mixed-language reader.
pub(crate) fn spice_alter_header(src: &str) -> Option<usize> {
    let (index, header) = SpiceTemplate::spectre_header(src)?;
    let lines = src.lines().enumerate().skip(index + 1);
    let ("simulator", args) = super::split(&header) else {
        return None;
    };
    if fields(args).ok()?.as_slice() != ["lang", "=", "spice"] {
        return None;
    }
    let mut alter = false;
    for (_, line) in lines {
        let cmd = super::split(crate::cards::physical_card(line, None)).0;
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
        || SpiceTemplate::spectre_header(src).is_some_and(|(_, s)| {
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
    library: Option<(String, SourceLine)>,
    // A SPICE library section may be requested from a Spectre include.
    before_lib: Option<bool>,
    found: bool,
}

fn section_selector(tail: &str) -> Result<Option<String>> {
    if tail.is_empty() {
        return Ok(None);
    }
    // fields() treats commas as separators. Require the exact operands so
    // section=,tt and section=tt, cannot silently select tt.
    if let ["section", "=", name] = fields(tail)?.as_slice() {
        if tail
            .split_once('=')
            .is_some_and(|(key, value)| key.trim_end() == "section" && value.trim_start() == *name)
            && !name.trim_matches(['\'', '"']).is_empty()
        {
            return Ok(Some((*name).to_owned()));
        }
    }
    Err(error("expected include \"file\" [section=name]"))
}

// Comments are already stripped. Consume escaped delimiters the same way
// as spectre_line, including on cards such as save that bypass fields().
pub(super) fn skip_string(chars: &mut std::str::CharIndices<'_>, quote: char) -> Result<()> {
    while let Some((_, c)) = chars.next() {
        if c == quote {
            return Ok(());
        }
        if c == '\\' {
            chars.next();
        }
    }
    Err(error(format!(
        "unterminated Spectre string (unclosed {quote})"
    )))
}

fn check_strings(text: &str) -> Result<()> {
    if text.contains(['"', '\'']) {
        let mut chars = text.char_indices();
        while let Some((_, c)) = chars.next() {
            match c {
                '\\' => {
                    chars.next();
                }
                '"' | '\'' => skip_string(&mut chars, c)?,
                _ => {}
            }
        }
    }
    Ok(())
}

impl Selection<'_> {
    fn active(&self) -> bool {
        match (&self.section, self.wanted) {
            (Some((name, _)), Some(wanted)) if self.before_lib.is_some() => {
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
        spice: &mut bool,
    ) -> Result<bool> {
        match cmd {
            _ if cmd.eq_ignore_ascii_case(".lib") && (*spice || self.wanted.is_some()) => {
                let (name, tail) = crate::cards::include_file(args, true)?;
                if !tail.is_empty() {
                    // Two arguments request another file, even inside a section.
                    return Ok(false);
                }
                if self.section.is_some() {
                    return Err(error("nested .lib section"));
                }
                self.before_lib = Some(*spice);
                *spice = true;
                self.section = Some((name.into(), origin.clone()));
                if self.active() && std::mem::replace(&mut self.found, true) {
                    return Err(error(format!("duplicate .lib section {name}")));
                }
            }
            _ if cmd.eq_ignore_ascii_case(".endl") => {
                *spice = self.before_lib.take().ok_or("unmatched .endl")?;
                // SPICE selects by the opening name. A closing label is optional.
                if !args.is_empty() {
                    crate::cards::section_name(args)?;
                }
                self.section = None;
            }
            "library" | "section" => {
                check_strings(args)?;
                if args.split_whitespace().count() != 1
                    || args.trim_matches(['\'', '"']).is_empty()
                    || self.section.is_some()
                {
                    return Err(error(format!("invalid {cmd} {args}")));
                }
                if cmd == "section" {
                    self.first_section.get_or_insert_with(|| args.into());
                    if Some(args) == self.wanted {
                        if self.found {
                            return Err(error(format!("duplicate section {args}")));
                        }
                        // A SPICE .lib can select a headerless native section.
                        *spice = false;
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
    pub amsd: Option<(String, SourceLine)>,
    pub lines: Vec<Line>,
    pub control: crate::cards::ControlState,
    pub control_blocks: Vec<std::ops::Range<usize>>,
    pub guarded_functions: bool,
    // The suffix starting with the first deferred block must be replayed in
    // order. In particular a quit cannot affect a later block until selected.
    // Only guarded blocks carry an opening site.
    pub deferred_controls: Vec<(Option<SourceLine>, Arc<crate::cards::ControlBlock>)>,
    pub sections: Vec<Section>,
    pub translated: bool,
    pub conditions: super::structural::Conditions,
}

// A name can be declared only in a deferred file. Record matches across
// selected files and epochs without opening any inactive include.
pub(super) struct CliOverrides {
    sets: BTreeMap<String, OnceLock<()>>,
    temperature: bool,
    scalar_temp: Option<String>,
}

impl CliOverrides {
    // Only alterparam can set temp. Its own generated .param and references
    // to the built-in temperature are not declarations in the selected deck.
    pub(super) fn check_temp_declaration(&self, lines: &[Line]) -> Result<()> {
        if let Some(matched) = self.sets.get("temp") {
            let mut scope = super::sweep::ScopeDepth::default();
            if !lines.iter().any(|line| {
                scope.top_level(line)
                    && line.spice
                    && line.cli_override().is_none()
                    && super::sweep::declares(line, "temp")
            }) {
                return Err("alterparam temp requires a top-level .param temp declaration".into());
            }
            matched.get_or_init(|| ());
        }
        Ok(())
    }

    pub(super) fn validate(&self, cards: &mut crate::cards::Cards) -> Result<()> {
        // Nominal expansion cannot see a parameter declared only on another
        // native row. Replay just the scheduled points until all names match.
        // Never open a file from an excluded corner to validate an override.
        let direct = cards.spectre.iter().map(|template| (template, None));
        let batch = cards
            .spectre_batch
            .iter()
            .filter_map(|run| {
                let point = cards.spectre_templates.get(run.point?)?;
                Some(
                    point
                        .spectre
                        .iter()
                        .map(|template| (template, run.selection.as_ref())),
                )
            })
            .flatten();
        for (template, selection) in direct.chain(batch) {
            if self.sets.values().all(|matched| matched.get().is_some()) {
                return Ok(());
            }
            let (Some(rows), Some(layout)) = (&template.rows, &template.sampling) else {
                continue;
            };
            let grid = template.grid();
            let inner = grid.point_count();
            let count = rows
                .len()
                .checked_mul(inner)
                .ok_or("row sweep size overflow")?;
            crate::limits::points("Spectre sweep", count)?;
            for point in 0..count {
                if let Some(selection) = selection {
                    if !selection.contains(point, grid, Some(rows))? {
                        continue;
                    }
                }
                let row = rows
                    .bindings(point / inner)
                    .map(|(k, v)| (k.clone(), v))
                    .collect();
                let coordinates = template.coordinates(point, point % inner, row)?;
                layout.expand(coordinates, Default::default(), None, &mut cards.inputs)?;
                if self.sets.values().all(|matched| matched.get().is_some()) {
                    return Ok(());
                }
            }
        }
        for (name, matched) in &self.sets {
            if matched.get().is_none() {
                return Err(format!("unknown --set parameter {name:?}").into());
            }
        }
        Ok(())
    }

    fn filter(self: &Arc<Self>, lines: &mut Vec<Line>, deferred: bool) -> Result<Vec<usize>> {
        if let Some(temp) = &self.scalar_temp {
            let mut scope = super::sweep::ScopeDepth::default();
            for line in &mut *lines {
                if scope.top_level(line)
                    && line.spice
                    && super::split(&line.text).0.eq_ignore_ascii_case(".dc")
                {
                    crate::cards::Cards::override_dc_temperature(&mut line.text, temp)?;
                }
            }
        }
        if self.sets.values().any(|m| m.get().is_none()) {
            let defaults = super::sweep::top_defaults(lines)?;
            for (name, matched) in &self.sets {
                if name == "temp" {
                    continue;
                }
                // Guarded declarations are legal override targets even though
                // they are excluded from the unconditional grid defaults.
                let mut scope = super::sweep::ScopeDepth::default();
                if defaults.contains_key(name)
                    || lines
                        .iter()
                        .any(|line| scope.top_level(line) && super::sweep::declares(line, name))
                    || super::sweep::references(lines, name)
                {
                    matched.get_or_init(|| ());
                }
            }
        }
        // A bare step can name a device in a different file. Leave it
        // for BatchGroup until the whole selected circuit is available.
        let targets = if deferred || self.sets.is_empty() {
            None
        } else {
            Some(super::sampling::device_targets(lines)?)
        };
        let mut scope = super::sweep::ScopeDepth::default();
        let mut offsets = Vec::with_capacity(lines.len() + 1);
        let mut kept = 0;
        lines.retain_mut(|line| {
            offsets.push(kept);
            if scope.top_level(line) {
                if let Some(Include::Deferred { overrides, .. }) =
                    line.include.as_mut().map(Arc::make_mut)
                {
                    *overrides = Some(self.clone());
                }
                if self.temperature && line.temperature_card() {
                    return false;
                }
                let (cmd, args) = super::split(&line.text);
                if line.spice && cmd.eq_ignore_ascii_case(".step") {
                    if let Some(step) = crate::front::step_header(args) {
                        let name = step.name.to_ascii_lowercase();
                        if let Some(matched) = self.sets.get(&name).filter(|_| {
                            step.explicit_param
                                || !step.is_temperature()
                                    && targets.as_ref().is_some_and(|t| !t.contains(&name))
                        }) {
                            matched.get_or_init(|| ());
                            return false;
                        }
                    }
                }
            }
            kept += 1;
            true
        });
        offsets.push(kept);
        Ok(offsets)
    }
}

impl Flat {
    // Install CLI cards before guard selection and sweep discovery. Both
    // removed and inserted cards move the flattened section/control ranges.
    pub(super) fn apply_overrides(
        &mut self,
        overrides: crate::deck::Overrides,
    ) -> Result<Arc<CliOverrides>> {
        let filter = Arc::new(CliOverrides {
            sets: overrides
                .sets
                .iter()
                .map(|s| (s.name.clone(), OnceLock::new()))
                .collect(),
            temperature: overrides.temp.is_some(),
            scalar_temp: overrides.temp.clone().filter(|s| !s.contains(' ')),
        });
        let deferred = self
            .lines
            .iter()
            .any(|line| line.spice && super::split(&line.text).0.eq_ignore_ascii_case(".if"));
        let mut offsets = filter.filter(&mut self.lines, deferred)?;
        let end = self
            .lines
            .iter()
            .position(super::alter::is_alter)
            .unwrap_or(self.lines.len());
        let cards = overrides
            .sets
            .into_iter()
            .map(|set| set.card.text)
            .chain(overrides.temp.map(|temp| format!(".temp {temp}")));
        // An include ending immediately before the alter owns no CLI cards.
        let inserted = filter.sets.len() + usize::from(filter.temperature);
        for offset in &mut offsets {
            if *offset > end {
                *offset += inserted;
            }
        }
        self.remap(&offsets);
        self.lines.splice(
            end..end,
            cards.enumerate().map(|(i, text)| {
                Line::directive(
                    text,
                    SourceLine {
                        file: Path::new(super::CLI_ORIGIN).into(),
                        line: i + 1,
                    },
                )
            }),
        );
        Ok(filter)
    }

    pub(super) fn select_blocks(&mut self) -> Result<Option<SourceLine>> {
        let start = self.control_blocks.len() - self.deferred_controls.len();
        let mut markers = Vec::new();
        let mut guarded = None;
        for (span, (opening, block)) in self.control_blocks[start..]
            .iter()
            .zip(self.deferred_controls.drain(..))
        {
            if !span.is_empty() {
                guarded = guarded.or(opening);
                self.control.accept(&block)?;
                if block.cards.is_empty() {
                    markers.push(span.start);
                }
            }
        }
        self.remove_cards(&markers);
        Ok(guarded)
    }

    pub(super) fn remap(&mut self, offsets: &[usize]) {
        if offsets.is_empty() {
            return;
        }
        self.translated = true;
        for span in self
            .sections
            .iter_mut()
            .map(|s| &mut s.span)
            .chain(&mut self.control_blocks)
        {
            *span = offsets[span.start]..offsets[span.end];
        }
    }

    pub(super) fn control_runs(&self, wanted: Option<&str>) -> Vec<crate::cards::ControlRun> {
        // The batch VM dispatches the program by command site. Only standalone
        // transient runs need to be materialized as separate plot epochs.
        if wanted != Some("tran") || !self.control.program.is_empty() {
            return Vec::new();
        }
        crate::cards::take_control_runs(
            self.control_blocks
                .iter()
                .cloned()
                .flatten()
                .map(|i| (i, self.lines[i].text.as_str())),
        )
    }

    pub(super) fn skip_deck_runs(&mut self, runs: &mut Vec<crate::cards::ControlRun>) {
        let mut skipped = Vec::new();
        crate::cards::ControlRun::skip_deck_runs(runs, &mut skipped);
        if !skipped.is_empty() {
            for index in runs.iter_mut().flat_map(|run| &mut run.indices) {
                *index -= skipped.partition_point(|&i| i < *index);
            }
            self.remove_cards(&skipped);
        }
    }

    pub(super) fn select_control(
        &mut self,
        runs: &[crate::cards::ControlRun],
        ordinal: usize,
    ) -> Result<()> {
        let mask = if runs.is_empty() && ordinal == 0 {
            None
        } else if ordinal < runs.len() {
            Some(crate::cards::control_mask(
                analysis_cards(&self.lines, &super::front::top_masters(&self.lines)?),
                runs,
                ordinal,
            ))
        } else {
            return Err("structural condition changes the control schedule".into());
        };
        let removed: Vec<_> = self
            .lines
            .iter()
            .enumerate()
            .filter_map(|(i, line)| {
                mask.as_ref()
                    .map_or_else(|| line.text == crate::cards::RUN, |m| !m[i])
                    .then_some(i)
            })
            .collect();
        self.remove_cards(&removed);
        Ok(())
    }

    // Section replacement uses flattened line offsets. Removing a run
    // marker before or inside an include moves its boundaries.
    fn remove_cards(&mut self, removed: &[usize]) {
        if removed.is_empty() {
            return;
        }
        let mut indices = removed.iter().copied().peekable();
        let mut index = 0;
        self.lines.retain(|_| {
            let keep = indices.next_if_eq(&index).is_none();
            index += 1;
            keep
        });
        let remap = |i| i - removed.partition_point(|&deleted| deleted < i);
        for span in self
            .sections
            .iter_mut()
            .map(|s| &mut s.span)
            .chain(&mut self.control_blocks)
        {
            *span = remap(span.start)..remap(span.end);
        }
    }
}

// Give the shared plot mask the same view of native windows as
// SPICE cards. A device or subcircuit named tran is still a device.
fn analysis_cards<'a>(
    lines: &'a [Line],
    cells: &'a BTreeSet<String>,
) -> impl Iterator<Item = &'a str> {
    let mut depth = super::sweep::ScopeDepth::default();
    lines.iter().map(move |line| {
        if depth.top_level(line)
            && !line.spice
            && super::alter::analysis(line, cells) == Some("tran")
        {
            ".tran"
        } else {
            line.text.as_str()
        }
    })
}

// Zero or one run has already been selected in place. Multiple runs
// still refer to indices in the unfiltered input.
pub(super) fn plots(
    mut lines: Vec<Line>,
    runs: &[crate::cards::ControlRun],
) -> Result<impl Iterator<Item = (Option<usize>, Vec<Line>)> + '_> {
    let cells = if runs.len() > 1 {
        super::front::top_masters(&lines)?
    } else {
        BTreeSet::new()
    };
    Ok((0..runs.len().max(1)).map(move |ordinal| {
        if runs.len() <= 1 {
            return (None, std::mem::take(&mut lines));
        }
        let keep = crate::cards::control_mask(analysis_cards(&lines, &cells), runs, ordinal);
        let selected = lines
            .iter()
            .zip(keep)
            .filter(|(_, keep)| *keep)
            .map(|(line, _)| line.clone())
            .collect();
        (Some(ordinal), selected)
    }))
}

// Keep one entry per physical line, including blanks, for source locations.
// SPICE comment rules depend on the preceding card, so retain the raw text
// alongside the end of the uncommented Spectre prefix.
struct ParsedLine {
    raw: Box<str>,
    spectre_len: Option<usize>,
}

// A short chain of files that each include the next one twice grows
// exponentially. Bound the lines replayed from files already read, charging
// each repeated include for its own overhead even if the file is empty.
pub(crate) const MAX_REPLAYED_LINES: usize = 1 << 24;
pub(crate) const REPLAY_OVERHEAD: usize = 256;

#[derive(Default)]
struct IncludeCache<'a> {
    campaign: Option<&'a crate::cards::CampaignSources>,
    files: BTreeMap<PathBuf, Arc<[ParsedLine]>>,
    arguments: BTreeMap<String, (String, Option<String>)>,
}

impl IncludeCache<'_> {
    fn lines(&mut self, path: &Path) -> Result<Arc<[ParsedLine]>> {
        if let Some(lines) = self.files.get(path) {
            return Ok(lines.clone());
        }
        let bytes = SourceText::include_bytes(path)?;
        if let Some(campaign) = self.campaign {
            campaign.record(path, &bytes)?;
        }
        let lines: Arc<[_]> = SourceText::decode(bytes)
            .lines()
            .map(|raw| {
                let raw = raw.trim();
                ParsedLine {
                    raw: raw.into(),
                    spectre_len: (!raw.contains("/*"))
                        .then(|| SpiceTemplate::spectre_line(raw, &mut None, 0).len()),
                }
            })
            .collect();
        self.files.insert(path.into(), lines.clone());
        Ok(lines)
    }

    fn target(&mut self, args: &str, dir: &Path) -> Result<crate::cards::IncludeTarget> {
        // Only the tokens are shared. Identical directives in different
        // directories can refer to different files.
        let (name, section) = match self.arguments.entry(args.to_owned()) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                // Delimit the path before scanning assignment syntax. A file
                // name can itself contain commas, brackets or equals signs.
                let (name, tail) = crate::cards::include_file(args, true)?;
                let section = section_selector(tail)?;
                entry.insert((name.to_owned(), section))
            }
        };
        let path = crate::cards::deck_path(dir, name);
        let path = crate::source_text::canonicalize_input(&path)
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        Ok((path, section.clone()))
    }
}

// Normalize names before scope and master lookup. Spectre scale suffixes
// (notably M and m), units and quoted file names retain their spelling.
fn fold_names(text: &str) -> Result<String> {
    let mut out = String::with_capacity(text.len());
    let (cmd, args) = super::split(text);
    let include = cmd.eq_ignore_ascii_case("include") || cmd.eq_ignore_ascii_case("ahdl_include");
    let mut rest = text;
    if include && !args.starts_with(['"', '\'']) {
        let (_, tail) = crate::cards::include_file(args, true)?;
        out.push_str(&cmd.to_ascii_lowercase());
        out.push_str(&text[cmd.len()..text.len() - tail.len()]);
        rest = tail;
    }
    let mut chars = rest.char_indices();
    while let Some((start, c)) = chars.next() {
        if matches!(c, '"' | '\'') {
            skip_string(&mut chars, c)?;
            out.push_str(&rest[start..rest.len() - chars.as_str().len()]);
        } else if c.is_ascii_alphanumeric() || c == '_' {
            let word = &rest[start..];
            let n = if c.is_ascii_digit() {
                // Consume the decimal point and suffix together, even in 1.M.
                zams_solve::expr::numeric_token_len(word)
            } else {
                zams_solve::expr::identifier_len(word)
            };
            if c.is_ascii_digit() {
                out.push_str(&word[..n]);
            } else {
                out.push_str(&word[..n].to_ascii_lowercase());
            }
            if n > 1 {
                chars.nth(n - 2);
            }
        } else {
            out.push(c);
        }
    }
    Ok(out)
}

struct Reader<'a> {
    insensitive: bool,
    // Deferred includes supply cards to an existing schedule. Only the
    // original reader can register control commands in that schedule.
    control_invocation: Option<crate::cards::Invocation>,
    inputs: &'a mut BTreeSet<PathBuf>,
    cache: IncludeCache<'a>,
    stack: Vec<crate::cards::IncludeTarget>,
    parent_depth: usize,
    flat: Flat,
    in_section_include: bool,
    cells: usize,
    replayed: usize,
}

impl<'i> Reader<'i> {
    fn new(
        path: &Path,
        inputs: &'i mut BTreeSet<PathBuf>,
        campaign: Option<&'i crate::cards::CampaignSources>,
        control_invocation: Option<crate::cards::Invocation>,
    ) -> Self {
        Self {
            insensitive: false,
            control_invocation,
            inputs,
            cache: IncludeCache {
                campaign,
                ..Default::default()
            },
            stack: vec![(
                crate::source_text::canonicalize_input(path).unwrap_or_else(|_| path.into()),
                None,
            )],
            flat: Flat::default(),
            parent_depth: 0,
            in_section_include: false,
            cells: 0,
            replayed: 0,
        }
    }

    fn deferred(&self) -> Arc<Include> {
        Arc::new(Include::Deferred {
            insensitive: self.insensitive,
            sources: self.flat.conditions.ahdl.clone(),
            depth: self.parent_depth + self.stack.len() - 1,
            inherited: false,
            replaced_temperature: false,
            overrides: None,
            functions: None,
        })
    }

    // Keep logical output cards in deck order alongside native save statements.
    fn record_output(&mut self, output: &crate::cards::OutputCard) {
        if self.cells == 0 {
            if let Some((text, origin)) = output.logical("") {
                self.flat.lines.push(Line::directive(text, origin));
            }
        }
    }

    fn read<'a>(
        &mut self,
        lines: impl Iterator<Item = (&'a str, Option<&'a str>)>,
        path: &Path,
        dir: &Path,
        section: Option<&str>,
        mut spice: bool,
    ) -> Result<()> {
        let inherited_mode = self.insensitive;
        let mut previous = None::<usize>;
        let file: Arc<Path> = path.into();
        let mut selection = Selection {
            wanted: section,
            ..Default::default()
        };
        let mut has_content = false;
        let mut conditions = MixedConditions::default();
        let mut branches = super::structural::Branches::default();
        let mut pending = None::<(usize, String)>;
        let mut physical = crate::cards::PhysicalCards::default();
        let mut output = crate::cards::OutputCard::default();
        let mut block = None;
        let mut lines = lines.enumerate().peekable();
        while let Some((i, (raw, spectre))) = lines.next() {
            if block.is_none() && pending.is_none() && raw.trim_start().starts_with('*') {
                continue;
            }
            let native;
            let text = if spice && block.is_none() {
                let clean = physical.spice_line(raw, pending.is_some());
                self.flat.translated |= clean.len() != raw.trim().len();
                if super::split(clean).0 == "simulator" && clean.contains("/*") {
                    native = SpiceTemplate::spectre_line(clean, &mut block, i + 1);
                    native.as_ref()
                } else {
                    clean
                }
            } else if let Some(clean) = spectre.filter(|_| block.is_none()) {
                clean
            } else {
                native = SpiceTemplate::spectre_line(raw, &mut block, i + 1);
                native.as_ref()
            };
            // After a Spectre backslash, a leading '*' is multiplication.
            if text.is_empty() || (text.starts_with('*') && (spice || pending.is_none())) {
                continue;
            }
            // Only backslash continuations need a temporary logical line.
            // A leading '+' can be appended directly from the source slice.
            let (start, mut text) = if pending.is_some() || text.ends_with('\\') {
                let (start, mut joined) = pending.take().unwrap_or_else(|| (i + 1, String::new()));
                if !joined.is_empty() {
                    joined.push(' ');
                }
                if let Some(part) = text.strip_suffix('\\') {
                    self.flat.translated |= !spice;
                    joined.push_str(part);
                    pending = Some((start, joined));
                    continue;
                }
                joined.push_str(text);
                (start, Cow::Owned(joined))
            } else {
                (i + 1, Cow::Borrowed(text))
            };
            // These headers are parsed immediately, before the ordinary
            // continuation pass can append to a preceding statement.
            let cmd = super::split(&text).0;
            if (!spice
                && (matches!(cmd, "include" | "inline") || super::structural::starts_branch(&text)))
                || (spice
                    && (crate::cards::is_include(cmd)
                        || cmd.eq_ignore_ascii_case("include")
                        || cmd.eq_ignore_ascii_case("pre_osdi")))
            {
                while let Some(&(j, (raw, _))) = lines.peek() {
                    // Commit comment state only when consuming the line.
                    // The next card may open or close a block comment.
                    let mut next_block = block;
                    let mut next_physical = physical;
                    let part = if block.is_none() && raw.trim_start().starts_with('*') {
                        Cow::Borrowed("")
                    } else if spice {
                        Cow::Borrowed(crate::cards::physical_card(raw, Some(&mut next_physical)))
                    } else {
                        SpiceTemplate::spectre_line(raw, &mut next_block, j + 1)
                    };
                    if let Some(rest) = part.strip_prefix('+') {
                        crate::cards::append_continuation(text.to_mut(), rest);
                        self.flat.translated = true;
                    } else if !part.is_empty() && !part.starts_with('*') {
                        break;
                    }
                    lines.next();
                    block = next_block;
                    physical = next_physical;
                    if text.ends_with('\\') {
                        break;
                    }
                }
                if text.ends_with('\\') {
                    text.to_mut().pop();
                    pending = Some((start, text.into_owned()));
                    continue;
                }
            }
            if spice {
                let end = zams_solve::SpiceComments::finish(&text).len();
                if end < text.len() {
                    text.to_mut().truncate(end);
                    self.flat.translated = true;
                }
            }
            let origin = SourceLine {
                file: file.clone(),
                line: start,
            };
            let at = |e| located(Some(&origin), e);
            if self.insensitive && !spice {
                text = Cow::Owned(fold_names(&text).map_err(at)?);
            }
            let (cmd, args) = super::split(&text);
            if selection
                .boundary(cmd, args, &origin, &mut spice)
                .map_err(at)?
            {
                self.flat.translated |= cmd.starts_with('.');
                previous = None;
                continue;
            }
            if spice && selection.active() {
                self.flat.conditions.record(&text, &origin, true);
            }
            if !text.starts_with('+') {
                self.record_output(&output);
            }
            if output.continuation(&text)? {
                continue;
            }
            let language_header = cmd == "simulator" && selection.section.is_none();
            if !language_header && !selection.active() {
                continue;
            }
            // Count source cards, including includes and control blocks that
            // may not append a line. Language switches alone add no content.
            has_content |= !(language_header || spice && cmd.eq_ignore_ascii_case(".end"));
            let directive = if spice && cmd.starts_with('.') {
                crate::cards::lowercase(cmd)
            } else {
                Cow::Borrowed("")
            };
            match conditions.select(&directive, args).map_err(at)? {
                MixedCard::Skip => {
                    self.flat.translated = true;
                    previous = None;
                    continue;
                }
                MixedCard::StartGuard => {
                    // A dynamic .elseif after constant false arms becomes
                    // the first surviving predicate in the hierarchy.
                    previous = Some(self.flat.lines.len());
                    self.flat
                        .lines
                        .push(Line::directive(format!(".if {args}"), origin));
                    self.flat.translated = true;
                    continue;
                }
                MixedCard::Keep => {}
            }
            if output.start(&directive, args, self.cells, || origin.clone()) {
                self.flat.translated = true;
                previous = None;
                continue;
            }
            let params_alias = directive == ".params";
            if !spice {
                let first = self.flat.lines.len();
                match branches
                    .select(
                        &text,
                        &origin,
                        &mut self.flat.conditions,
                        self.cells != 0,
                        &mut self.flat.lines,
                    )
                    .map_err(at)?
                {
                    None => {
                        for i in first..self.flat.lines.len() {
                            if self.flat.lines[i].is_include() {
                                self.flat.lines[i].include = Some(self.deferred());
                            }
                        }
                        self.flat.translated = true;
                        previous = None;
                        continue;
                    }
                    Some(selected) if selected != text => {
                        self.flat.translated = true;
                        text = Cow::Owned(selected.to_owned());
                    }
                    _ => (),
                }
            }
            if !spice && super::amsd::starts_block(&text) {
                if self.cells != 0 {
                    return Err(at(error("amsd requires top level")));
                }
                if self.flat.amsd.is_some() {
                    return Err(at(error("duplicate amsd block")));
                }
                let mut body = lines.by_ref().map(|(_, (raw, _))| raw);
                let config = super::amsd::read_block(&text, &mut body).map_err(at)?;
                self.flat.amsd = Some((config, origin));
                self.flat.translated = true;
                previous = None;
                continue;
            }
            if let Some(rest) = text.strip_prefix('+') {
                self.flat.translated |= !spice;
                if self.cells == 0 {
                    self.flat.conditions.defaults = None;
                }
                let index = previous.ok_or_else(|| at(error("unexpected netlist continuation")))?;
                crate::cards::append_continuation(&mut self.flat.lines[index].text, rest);
                continue;
            }
            let mut line = Line::new(text.into_owned(), origin, spice);
            let at = |e| located(Some(&line.origin), e);
            // Normalize the SPICE alias before caching structural defaults
            // or forwarding declarations to hierarchy and sweep processing.
            if params_alias {
                line.text.replace_range(..".params".len(), ".param");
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
            if line.opens_cell() {
                // Match the solver's definition limit before any pass builds
                // per-scope state over the flattened input (including includes).
                if self.cells >= 64 {
                    return Err(at(error(
                        "subcircuit definition nesting exceeds maximum depth 64",
                    )));
                }
                self.cells += 1;
            } else if line.closes_cell() {
                self.cells = self.cells.saturating_sub(1);
            } else if self.cells == 0 && line.structural_default() {
                self.flat.conditions.defaults = None;
                if let Declarations::Selecting(later) = &mut self.flat.conditions.declarations {
                    if later.front().is_some_and(|l| l.origin == line.origin) {
                        later.pop_front();
                    }
                }
            }
            match cmd {
                "simulator" => {
                    spice = match fields(args).map_err(at)?.as_slice() {
                        ["lang", "=", "spectre"] => false,
                        ["lang", "=", "spectre", "insensitive", "=", mode @ ("yes" | "no")] => {
                            self.insensitive = *mode == "yes";
                            self.flat.translated = true;
                            false
                        }
                        ["lang", "=", "spice"] => true,
                        _ => return Err(at(error(format!("unsupported simulator {args}")))),
                    };
                    previous = None;
                }
                _ if spice && cmd.eq_ignore_ascii_case(".end") => break,
                _ if spice && cmd.eq_ignore_ascii_case(".control") => {
                    let Some(invocation) = self.control_invocation else {
                        return Err(at(error(
                            ".control in a guard-selected include is unsupported. Move the block to an unconditional location",
                        )));
                    };
                    let guarded = conditions.deferred().then(|| line.origin.clone());
                    self.flat.translated = true;
                    let mut raw = lines.by_ref().map(|(i, (raw, _))| (i, raw));
                    let block = crate::cards::ControlBlock::read_with_invocation(
                        invocation,
                        &mut raw,
                        line.origin.clone(),
                        args,
                        dir,
                    )?;
                    let start = self.flat.lines.len();
                    if guarded.is_some() || !self.flat.deferred_controls.is_empty() {
                        // Output-only blocks and quit/reset have no solver
                        // card. Give their opening a selectable span too.
                        if block.cards.is_empty() {
                            self.flat
                                .lines
                                .push(Line::directive(".control_block".into(), line.origin));
                        }
                        self.flat.lines.extend(
                            block.cards.iter().map(|(text, origin)| {
                                Line::new(text.clone(), origin.clone(), true)
                            }),
                        );
                        self.flat.deferred_controls.push((guarded, Arc::new(block)));
                    } else {
                        self.flat.control.accept(&block)?;
                        for (text, origin) in block.cards {
                            self.flat.lines.push(Line::new(text, origin, true));
                        }
                    }
                    self.flat.control_blocks.push(start..self.flat.lines.len());
                    previous = None;
                }
                _ if spice && SpiceTemplate::is_control_end(cmd) => {
                    return Err(at(error(format!("invalid {}", line.text))));
                }
                _ if line.is_include() => {
                    if conditions.deferred() {
                        // Even resolving the path touches the filesystem. Keep the
                        // directive and its origin until a call selects this arm.
                        if spice && !cmd.starts_with('.') {
                            line.text.insert(0, '.');
                        }
                        line.include = Some(self.deferred());
                        self.flat.lines.push(line);
                        self.flat.translated = true;
                        previous = None;
                        continue;
                    }
                    self.include(&line, dir)?;
                    previous = None;
                }
                _ if spice && cmd.eq_ignore_ascii_case("pre_osdi") => {
                    // Compile the resolved cards. Replaying the original text
                    // would pass the whole operand list to the single-path reader.
                    self.flat.translated = true;
                    for text in crate::cards::pre_osdi(dir, args).map_err(at)? {
                        self.flat.lines.push(Line {
                            text,
                            ..line.clone()
                        });
                    }
                    previous = None;
                }
                _ => {
                    previous = Some(self.flat.lines.len());
                    self.flat.lines.push(line);
                }
            }
        }
        if let Some(start) = block {
            return Err(error(format!(
                "{}:{start}: unclosed block comment",
                path.display()
            )));
        }
        self.record_output(&output);
        output.finish()?;
        branches.finish(&mut self.flat.lines)?;
        conditions
            .finish()
            .map_err(|e| error(format!("{}: {e}", path.display())))?;
        if let Some((start, _)) = pending {
            return Err(error(format!(
                "{}:{start}: dangling continuation",
                path.display()
            )));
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
        } else if self.stack.len() > 1 && !has_content {
            if let Some(name) = selection.first_section {
                return Err(error(format!(
                    "{} contains only named sections, select a section with section={name}",
                    path.display()
                )));
            }
        }
        self.insensitive = inherited_mode;
        Ok(())
    }

    fn include(&mut self, line: &Line, dir: &Path) -> Result<()> {
        // Compile the decoded cards. The original-source reader would
        // reopen the include as strict UTF-8.
        self.flat.translated = true;
        let (cmd, args) = super::split(&line.text);
        let origin = &line.origin;
        let spice = line.spice;
        let at = |e| located(Some(origin), e);
        let key = if spice && cmd.eq_ignore_ascii_case(".lib") {
            crate::cards::Include::resolve(&line.text, origin)?.target
        } else {
            self.cache.target(args, dir).map_err(at)?
        };
        self.include_target(key, spice, origin).map_err(at)
    }

    fn include_target(
        &mut self,
        key: crate::cards::IncludeTarget,
        spice: bool,
        origin: &SourceLine,
    ) -> Result<()> {
        if let Some(message) = crate::cards::include_cycle(&self.stack, &key) {
            return Err(error(message));
        }
        let (path, section) = &key;
        if self.parent_depth + self.stack.len() >= 128 {
            return Err(error(format!(
                "include depth exceeds 128 at {}",
                path.display()
            )));
        }
        let repeated = self.cache.files.contains_key(path);
        let source = self.cache.lines(path)?;
        if repeated {
            self.replayed = crate::cards::replay_budget(self.replayed, source.len())
                .map_err(|e| error(format!("{e} at {}", path.display())))?;
        }
        self.inputs.insert(path.clone());
        let owner = !self.in_section_include && !spice && section.is_some();
        let start = self.flat.lines.len();
        self.in_section_include |= owner;
        self.stack.push(key.clone());
        let lines = source.iter().map(|line| {
            (
                line.raw.as_ref(),
                line.spectre_len.map(|end| &line.raw[..end]),
            )
        });
        self.read(
            lines,
            path,
            path.parent().unwrap(),
            section.as_deref(),
            spice,
        )?;
        self.stack.pop();
        if owner {
            self.in_section_include = false;
            self.flat.sections.push(Section {
                path: key.0,
                origin: origin.clone(),
                span: start..self.flat.lines.len(),
            });
        }
        Ok(())
    }
}

#[cfg(test)]
pub(super) fn read(
    src: &str,
    path: &Path,
    dir: &Path,
    inputs: &mut BTreeSet<PathBuf>,
) -> Result<Flat> {
    select(
        src,
        path,
        dir,
        inputs,
        Default::default(),
        None,
        Default::default(),
    )
}

pub(super) fn select(
    src: &str,
    path: &Path,
    dir: &Path,
    inputs: &mut BTreeSet<PathBuf>,
    conditions: super::structural::Conditions,
    campaign: Option<&crate::cards::CampaignSources>,
    invocation: crate::cards::Invocation,
) -> Result<Flat> {
    let mut reader = Reader::new(path, inputs, campaign, Some(invocation));
    reader.flat.conditions = conditions;
    reader.flat.conditions.ahdl.set_deck(path, dir);
    let lines = src
        .trim_start_matches('\u{feff}')
        .lines()
        .map(|raw| (raw, None));
    reader.read(lines.clone(), path, dir, None, false)?;
    if matches!(
        reader.flat.conditions.declarations,
        Declarations::Collecting
    ) {
        let first = std::mem::take(&mut reader.flat);
        let mut scope = super::sweep::ScopeDepth::default();
        let mut guards = super::parameters::Guards::default();
        let later = first
            .lines
            .into_iter()
            .filter(|l| scope.top_level(l) && !guards.guarded(l) && l.structural_default())
            .collect();
        reader.flat.conditions = first.conditions;
        reader.flat.conditions.declarations = Declarations::Selecting(later);
        if let Some(inventory) = &mut reader.flat.conditions.inventory {
            inventory.clear();
        }
        reader.cells = 0;
        reader.replayed = 0;
        reader.read(lines, path, dir, None, false)?;
    }
    let mut flat = finish(reader)?;
    included_functions(&mut flat, Default::default())?;
    Ok(flat)
}

pub(super) fn selected_include(
    line: &Line,
    inputs: &mut BTreeSet<PathBuf>,
    campaign: Option<&crate::cards::CampaignSources>,
) -> Result<Vec<Line>> {
    let path = line.origin.file.as_ref();
    let mut reader = Reader::new(path, inputs, campaign, None);
    // The file is part of the calling cell. Its own guards can also
    // depend on instance parameters.
    reader.cells = 1;
    let Some(Include::Deferred {
        insensitive,
        sources,
        depth,
        inherited,
        replaced_temperature,
        overrides,
        functions,
    }) = line.include.as_deref()
    else {
        return Err(error("missing deferred Spectre include context"));
    };
    reader.flat.conditions.ahdl = sources.clone();
    reader.insensitive = *insensitive;
    reader.parent_depth = *depth;
    reader.include(line, path.parent().unwrap())?;
    let mut flat = finish(reader).map_err(|e| located(Some(&line.origin), e))?;
    if let Some(parent) = functions {
        let mut globals = crate::front::Functions::default();
        globals.parent = Some(parent.clone());
        included_functions(&mut flat, globals)?;
    }
    let mut lines = flat.lines;
    if let Some(overrides) = overrides {
        overrides.filter(&mut lines, true)?;
    }
    if *replaced_temperature {
        let mut scope = super::sweep::ScopeDepth::default();
        lines.retain_mut(|line| !scope.top_level(line) || line.keep_after_temperature_alter());
    }
    if *inherited {
        super::alter::declarations_only(lines)
    } else {
        Ok(lines)
    }
}

// The root .func pass cannot see declarations in includes. Bind them in
// the flattened hierarchy, including subcircuit defaults and bodies. A
// selected include can supply further definitions after guard selection.
pub(super) fn included_functions(flat: &mut Flat, globals: crate::front::Functions) -> Result<()> {
    if globals.is_empty()
        && !flat
            .lines
            .iter()
            .any(|l| l.spice && super::split(&l.text).0.eq_ignore_ascii_case(".func"))
    {
        for line in &mut flat.lines {
            if line.spice {
                flat.translated |= crate::front::normalize_sine_source(&mut line.text);
            }
        }
        return Ok(());
    }
    // A deferred file inherits the caller's scope and can itself provide
    // declarations to later predicates in the caller. Leave those visible.
    let keep_globals = globals.parent.is_some();
    let mut scopes = vec![(0, globals)];
    let mut scope = 0;
    let mut active = Vec::new();
    let mut depth = super::sweep::ScopeDepth::default();
    let mut guards = super::parameters::Guards::default();
    let mut removed = Vec::new();
    for (i, line) in flat.lines.iter_mut().enumerate() {
        let in_block = depth.in_block();
        depth.top_level(line);
        if in_block {
            continue;
        }
        if line.opens_cell() {
            scopes.push((scope, Default::default()));
            scope = scopes.len() - 1;
        } else if line.closes_cell() {
            scope = scopes[scope].0;
            continue;
        }
        if !line.spice {
            continue;
        }
        let guarded = guards.guarded(line);
        if super::split(&line.text).0.eq_ignore_ascii_case(".func") {
            // A selected definition can replace a default even in calls
            // preceding the guard. No lines have been rewritten yet.
            if guarded {
                flat.guarded_functions = true;
                return Ok(());
            }
            line.declare_function(&mut scopes[scope].1)?;
            if scope != 0 || !keep_globals {
                removed.push(i);
            }
        } else {
            active.push((scope, line));
        }
    }
    if removed.is_empty() && scopes[0].1.is_empty() {
        return Ok(());
    }
    let bound = crate::front::Functions::bind_scopes(scopes)?;
    for (scope, line) in active {
        if let Some(include) = &mut line.include {
            if let Include::Deferred { functions, .. } = Arc::make_mut(include) {
                // This file may call a function from an earlier include.
                // Keep its guard bound to the current sweep point.
                flat.guarded_functions = true;
                *functions = Some(bound[scope].clone());
            }
        }
        line.expand_functions(&bound[scope])?;
        crate::front::normalize_sine_source(&mut line.text);
    }
    flat.remove_cards(&removed);
    flat.translated = true;
    Ok(())
}

fn finish(mut reader: Reader<'_>) -> Result<Flat> {
    let mut depth = super::sweep::ScopeDepth::default();
    // A language switch can pair a SPICE boundary with a native one.
    // Leave those scopes to the mixed-language hierarchy parser.
    let spice_cells = !reader
        .flat
        .lines
        .iter()
        .any(|line| !line.spice && (line.opens_cell() || line.closes_cell()));
    let mut subckts = crate::cards::Subckts::default();
    for line in &mut reader.flat.lines {
        if !line.spice {
            reader.flat.translated |=
                SpiceTemplate::decode_spectre_statement(&mut line.text, &line.origin)?;
        }
        let top = depth.top_level(line);
        let (cmd, args) = super::split(&line.text);
        if !line.spice && cmd != "include" && line.ahdl_args().is_none() {
            check_strings(&line.text).map_err(|e| located(Some(&line.origin), e))?;
        }
        if cmd.eq_ignore_ascii_case(".alter") {
            return Err(error(format!(
                "{}: unsupported .alter in a Spectre deck, use alter or altergroup",
                line.origin
            )));
        }
        if cmd.eq_ignore_ascii_case(".sweep") {
            return Err(error(format!(
                "{}: unsupported .sweep directive, use a Spectre sweep block",
                line.origin
            )));
        }
        if cmd.eq_ignore_ascii_case(".step") && (!top || !line.spice) {
            return Err(error(format!(
                "{}: .step requires the top level of a SPICE section, use a Spectre sweep block",
                line.origin
            )));
        }
        if line.spice {
            if spice_cells && !depth.in_block() {
                subckts.boundary(cmd, args, &line.origin)?;
            }
            reader.flat.translated |= crate::cards::normalize_spice_header(&mut line.text);
        }
    }
    subckts.finish()?;
    super::validate_cells(&mut reader.flat, reader.inputs, reader.cache.campaign)?;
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
        if line.opens_cell() {
            scopes.push(
                line.inline
                    .as_ref()
                    .map(|name| (name.clone(), line.origin.clone(), false)),
            );
        } else if line.closes_cell() {
            if let Some(Some((name, origin, false))) = scopes.pop() {
                return Err(format!(
                    "{origin}: inline subckt {name} requires a primary instance named {name}"
                )
                .into());
            }
        } else if let Some(Some((name, _, found))) = scopes.last_mut() {
            if cmd.split('(').next() == Some(name.as_str()) {
                if *found {
                    return Err(format!("{}: duplicate inline primary {name}", line.origin).into());
                }
                *found = true;
                line.primary = true;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_directives_keep_language_and_origins_across_amsd() -> Result<()> {
        let src = r#"simulator lang=spice
.PaRaMs gain=2 ; amsd {}
+ load=1k
simulator lang=spectre
amsd{
  /* }
     simulator lang=spice
     .end */
  config instance="top.Xa" use=rtl; ie vsup=.8V // }
};
parameters bias=1 // .end
simulator lang=spice
.TeMp 27 $ simulator lang=spectre
.EnD
simulator lang=spectre
amsd {}"#;
        let path = Path::new("mixed.scs");
        let flat = read(src, path, Path::new("."), &mut BTreeSet::new())?;
        let cards: Vec<_> = flat
            .lines
            .iter()
            .map(|line| (line.origin.line, line.spice, line.text.as_str()))
            .collect();
        assert_eq!(
            cards,
            [
                (2, true, ".param gain=2 load=1k"),
                (11, false, "parameters bias=1"),
                (13, true, ".TeMp 27"),
            ]
        );
        let (block, origin) = flat.amsd.unwrap();
        assert_eq!(origin.file.as_ref(), path);
        assert_eq!(origin.line, 5);
        let config = crate::front::views::parse(&block)?;
        assert_eq!(config.view_for("top.Xa"), crate::front::views::View::Rtl);
        assert_eq!(
            config.default_ie.vsup,
            zams_cli::cosim_config::Supply::Volts(0.8)
        );
        Ok(())
    }

    #[test]
    fn structural_headers_join_plus_lines_before_branch_selection() -> Result<()> {
        let src = "parameters k=2 w=1u
if(k==1 && /* width
*/ + w<2u) {
    no
} else if (k>1
+ && w<2u)
+ {
    yes
}
subckt cell (p) enabled=1
if (enabled &&
+ k>1) {
    r (p 0) resistor r=1k
}
ends";
        let parse = |text| {
            read(
                text,
                Path::new("test.scs"),
                Path::new("."),
                &mut BTreeSet::new(),
            )
        };
        let flat = parse(src)?;
        assert_eq!(flat.lines[1].text, "yes");
        assert_eq!(flat.lines[1].origin.line, 8);
        assert!(flat.lines[3].text.starts_with(".if "));
        assert_eq!(flat.lines[3].origin.line, 11);
        let err = parse(&src.replace("&& w<2u)", "&& w<2u")).err().unwrap();
        assert!(err.to_string().contains("test.scs:5:"), "{err}");
        Ok(())
    }

    #[test]
    fn continuation_cannot_cross_language_or_amsd_boundaries() {
        for boundary in ["simulator lang=spice", "amsd {}"] {
            let src = format!("simulator lang=spectre\nparameters a=1\n{boundary}\n+ b=2");
            let err = read(
                &src,
                Path::new("mixed.scs"),
                Path::new("."),
                &mut BTreeSet::new(),
            )
            .err()
            .unwrap();
            assert!(
                err.to_string()
                    .contains("mixed.scs:4: unexpected netlist continuation"),
                "{boundary}: {err}"
            );
        }
    }

    #[test]
    fn spectre_included_spice_functions_bind_before_checking_call_arity() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("divider.scs");
        let body = ".func f(x) {x*2}\nR2 b 0 {f(500)}";
        std::fs::write(scratch.0.join("part.sp"), body)?;
        std::fs::write(
            scratch.0.join("part.scs"),
            format!("simulator lang=spice\n{body}"),
        )?;
        std::fs::write(
            scratch.0.join("m.lib"),
            ".lib tt\n.func f(x) {x*2}\n.param rr={f(500)}\n.endl tt",
        )?;
        for include in [
            ".include \"part.sp\"",
            ".lib \"m.lib\" tt\nR2 b 0 {rr}",
            "simulator lang=spectre\ninclude \"part.scs\"\nsimulator lang=spice",
        ] {
            for parent in ["", ".func f(x,y) {x*y}"] {
                std::fs::write(
                    &path,
                    format!(
                        "simulator lang=spectre
V1 (a 0) vsource dc=1
simulator lang=spice
{parent}
{include}
R1 a b {{f(500)}}
.op"
                    ),
                )?;
                let mut c = crate::deck::load_deck(&path, &BTreeMap::new())?.circuit()?;
                let x = c.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
                assert!((x[c.node("b").unwrap().0] - 0.5).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn includes_decode_legacy_comments_in_both_languages() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("deck.scs");
        let file = scratch.0.join("part.inc");
        for (directive, body) in [
            ("include \"part.inc\"", "r (a 0) resistor r=1k"),
            (
                "include \"part.inc\" section=tt",
                "section tt\nr (a 0) resistor r=1k\nendsection tt",
            ),
            ("simulator lang=spice\n.include \"part.inc\"", "R1 a 0 1k"),
        ] {
            std::fs::write(
                &file,
                [b"// 25 \xb0C\n* \xb5m^2\n".as_slice(), body.as_bytes()].concat(),
            )?;
            std::fs::write(
                &path,
                format!("simulator lang=spectre\ndrive (0 a) isource dc=1m\n{directive}"),
            )?;
            let mut circuit = crate::deck::load_deck(&path, &BTreeMap::new())?.circuit()?;
            let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
            assert_eq!(point[circuit.node("a").unwrap().0], 1., "{directive}");
        }
        Ok(())
    }

    #[test]
    fn include_encoding_errors_identify_the_physical_card() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        for (src, line) in [
            (b"r1 (a\xb0 0) resistor r=1k".as_slice(), 1),
            (b"// 25 \xb0C\r\n// \x00", 2),
        ] {
            std::fs::write(dir.join("part.scs"), src)?;
            let err = read(
                "include \"part.scs\"",
                &dir.join("deck.scs"),
                dir,
                &mut BTreeSet::new(),
            )
            .err()
            .expect("invalid include")
            .to_string();
            assert!(err.contains(&format!("part.scs:{line}:")), "{err}");
        }
        Ok(())
    }

    #[test]
    fn section_only_includes_require_a_selector() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        let load = |tail: &str| {
            read(
                &format!("include \"corners.scs\"{tail}"),
                &dir.join("deck.scs"),
                dir,
                &mut BTreeSet::new(),
            )
        };
        let section = "section tt\nparameters rr=1k\nendsection tt";
        let path = dir.join("corners.scs");
        for text in [
            section.to_owned(),
            format!("simulator lang=spectre\nlibrary l\n{section}\nendlibrary l"),
        ] {
            std::fs::write(&path, text)?;
            let err = load("").err().unwrap().to_string();
            assert!(
                err.contains("deck.scs:1") && err.contains("corners.scs"),
                "{err}"
            );
            assert!(err.contains("section=tt"), "{err}");
            assert_eq!(load(" section=tt")?.lines[0].text, "parameters rr=1k");
        }
        std::fs::write(path, format!("parameters rr=3k\n{section}"))?;
        assert_eq!(load("")?.lines[0].text, "parameters rr=3k");
        Ok(())
    }

    #[test]
    fn include_and_inline_continuations_skip_comment_and_blank_lines() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        std::fs::write(
            dir.join("models.scs"),
            "section ff\nparameters rs=500\nendsection ff",
        )?;
        for gap in ["", "  // choice", "* pins", "/* a\ncomment */"] {
            let src = format!(
                "include \"models.scs\"
{gap}
+ section=ff
inline subckt b (a
{gap}
+ b)
b (a b) resistor r=rs
ends b"
            );
            let flat = read(&src, &dir.join("deck.scs"), dir, &mut BTreeSet::new())?;
            assert_eq!(flat.lines[0].text, "parameters rs=500");
            assert_eq!(flat.lines[1].text, "subckt b (a b)");
            assert_eq!(flat.lines[1].inline.as_deref(), Some("b"));
            assert_eq!(flat.lines[1].origin.line, 4 + gap.matches('\n').count());
        }
        Ok(())
    }

    #[test]
    fn include_lines_are_shared_by_canonical_path_for_one_pass() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        let file = dir.join("part.scs");
        std::fs::write(&file, "parameters x=1")?;
        let mut cache = IncludeCache::default();
        let first = cache.target("\"part.scs\"", dir)?;
        let lines = cache.lines(&first.0)?;
        std::fs::write(&file, "parameters x=2")?;
        let alias = cache.target("\"./part.scs\" section=tt", dir)?;
        assert!(Arc::ptr_eq(&lines, &cache.lines(&alias.0)?));

        let flat = read(
            "include \"part.scs\"",
            &dir.join("deck.scs"),
            dir,
            &mut BTreeSet::new(),
        )?;
        assert_eq!(flat.lines[0].text, "parameters x=2");
        Ok(())
    }

    #[test]
    fn exponential_include_chains_are_rejected() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        for i in 0..40 {
            let next = format!("include \"i{}.scs\"\n", i + 1);
            std::fs::write(dir.join(format!("i{i}.scs")), next.repeat(2))?;
        }
        std::fs::write(dir.join("i40.scs"), "// empty\n")?;
        let read = |src: &str| {
            super::read(src, &dir.join("deck.scs"), dir, &mut BTreeSet::new()).map(|_| ())
        };
        let error = read("include \"i0.scs\"\n").unwrap_err().to_string();
        assert!(error.contains("repeated includes exceed"), "{error}");
        // Ordinary reuse of a shared file stays far below the limit.
        read("include \"i30.scs\"\n")?;
        Ok(())
    }

    #[test]
    fn mixed_separators_resolve_from_including_file_with_crlf() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        let kit = dir.join("model kit");
        std::fs::create_dir_all(kit.join("tt"))?;
        let part = kit.join("part.scs");
        std::fs::write(&part, "// comment\r\nparameters x=1\r\n")?;
        std::fs::write(
            kit.join("tt").join("lib.scs"),
            "include \"..\\part.scs\"\r\n",
        )?;
        let flat = read(
            "include \"model kit\\tt/lib.scs\"\r\n",
            &dir.join("deck.scs"),
            dir,
            &mut BTreeSet::new(),
        )?;
        assert!(flat.translated);
        assert_eq!(flat.lines[0].text, "parameters x=1");
        assert_eq!(
            flat.lines[0].origin.file.as_ref(),
            zams_api::clean_canonicalize(&part)?
        );
        assert_eq!(flat.lines[0].origin.line, 2);
        Ok(())
    }

    #[test]
    fn include_paths_are_not_expressions_in_either_language() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        std::fs::write(
            dir.join("corner=1,2.scs"),
            "section tt\nparameters x=1\nendsection tt",
        )?;
        std::fs::write(dir.join("part[1.inc"), "R1 p 0 1k")?;
        let src = "include corner=1,2.scs section = tt\nsimulator lang=spice\n.inc part[1.inc";
        let flat = read(src, &dir.join("deck.scs"), dir, &mut BTreeSet::new())?;
        assert!(flat.translated);
        assert_eq!(flat.lines.len(), 2);
        assert_eq!(flat.lines[0].text, "parameters x=1");
        assert_eq!(flat.lines[1].text, "R1 p 0 1k");
        assert!(flat.lines[1].spice);
        Ok(())
    }

    #[test]
    fn malformed_include_paths_report_the_directive_location() {
        for (args, message) in [
            ("\"\"", "empty include path"),
            ("'part.inc", "unterminated quoted file path"),
            ("\"part.inc\"suffix", "expected whitespace"),
        ] {
            let src = format!("simulator lang=spice\n.inc {args}");
            let err = read(
                &src,
                Path::new("deck.scs"),
                Path::new("."),
                &mut BTreeSet::new(),
            )
            .err()
            .expect("invalid include")
            .to_string();
            assert!(err.contains(&format!("deck.scs:2: {message}")), "{err}");
        }
    }

    #[test]
    fn cached_lines_follow_the_including_language() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        std::fs::write(dir.join("part.inc"), "R1 p 0 1k ; comment // tail")?;
        let src = "include \"part.inc\"\nsimulator lang=spice\n.inc \"part.inc\"";
        let flat = read(src, &dir.join("deck.scs"), dir, &mut BTreeSet::new())?;
        assert_eq!(flat.lines.len(), 2);
        assert_eq!(flat.lines[0].text, "R1 p 0 1k ; comment");
        assert_eq!(flat.lines[1].text, "R1 p 0 1k");
        assert!(!flat.lines[0].spice && flat.lines[1].spice);
        Ok(())
    }

    #[test]
    fn repeated_includes_match_expanded_deck_and_keep_origins() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = zams_api::clean_canonicalize(&scratch.0)?;
        let deck = dir.join("deck.scs");
        let lib = dir.join("models/lib.scs");
        std::fs::create_dir(dir.join("models"))?;
        std::fs::write(
            &lib,
            "\u{feff}section tt\n\n  include \"part.scs\" // local\nendsection\n\
             section ff\nparameters x=2\nendsection\n",
        )?;
        let part = dir.join("models/part.scs");
        std::fs::write(
            &part,
            "// model\r\n  parameters x=1 \\\r\n  y=3 // tail\r\n",
        )?;
        std::fs::write(dir.join("part.scs"), "parameters x=4")?;
        let src = r#"include "models/lib.scs" section=tt
include "models/./lib.scs" section=ff
include "part.scs"
include "models/lib.scs" section=tt"#;
        let mut inputs = BTreeSet::new();
        let flat = read(src, &deck, &dir, &mut inputs)?;
        let expanded = read(
            "parameters x=1  y=3\nparameters x=2\nparameters x=4\nparameters x=1  y=3",
            &deck,
            &dir,
            &mut BTreeSet::new(),
        )?;
        let cards = |line: &Line| (line.spice, line.text.clone());
        assert!(flat
            .lines
            .iter()
            .map(cards)
            .eq(expanded.lines.iter().map(cards)));
        assert_eq!(
            inputs,
            BTreeSet::from([lib.clone(), part.clone(), dir.join("part.scs")])
        );
        assert_eq!(
            flat.lines
                .iter()
                .map(|l| (l.origin.file.as_ref(), l.origin.line))
                .collect::<Vec<_>>(),
            [
                (part.as_path(), 2),
                (lib.as_path(), 6),
                (dir.join("part.scs").as_path(), 1),
                (part.as_path(), 2)
            ]
        );
        assert_eq!(
            flat.sections
                .iter()
                .map(|s| (s.origin.line, s.span.clone()))
                .collect::<Vec<_>>(),
            [(1, 0..1), (2, 1..2), (4, 3..4)]
        );
        Ok(())
    }

    #[test]
    fn repeated_include_reports_exact_section_cycle_and_line_numbers() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = zams_api::clean_canonicalize(&scratch.0)?;
        let deck = dir.join("deck.scs");
        let lib = dir.join("lib.scs");
        std::fs::write(
            &lib,
            r#"section ok
endsection
section A
  include "./lib.scs" section=B
endsection
section B
  // back edge
  include "lib.scs" \
    section=A
endsection"#,
        )?;
        let src = "include \"lib.scs\" section=ok\n\ninclude \"lib.scs\" section=A";
        let err = read(src, &deck, &dir, &mut BTreeSet::new()).err().unwrap();
        assert_eq!(
            err.to_string(),
            format!(
                "{}:3: {lib}:4: {lib}:8: cyclic include or .lib: lib.scs[A] -> lib.scs[B] -> lib.scs[A]",
                deck.display(),
                lib = lib.display()
            )
        );
        Ok(())
    }

    #[test]
    fn spice_continuations_keep_card_origins_and_control_range() -> Result<()> {
        let path = Path::new("mixed.scs");
        let src = r#"simulator lang=spice
.PARAMS a=1
+ b={a + \
* comment
  2} $ ignored
M1 d g s b model ; device
+ $mfactor=2 // multiplier
+ file="dir//a ; $ b" other='a // b' ; paths
.probe tran V(d,
+ s)
.control
TRAN 1n
+ 10n
.ENDC
R2 d
+ 0 1k"#;
        let flat = read(src, path, Path::new("."), &mut BTreeSet::new())?;
        let cards: Vec<_> = flat
            .lines
            .iter()
            .map(|line| {
                assert_eq!(line.origin.file.as_ref(), path);
                (line.origin.line, line.text.as_str())
            })
            .collect();
        assert_eq!(
            cards,
            [
                (2, ".param a=1 b={a +  2}"),
                (
                    6,
                    r#"M1 d g s b model $mfactor=2 file="dir//a ; $ b" other='a // b'"#
                ),
                (9, ".probe tran V(d, s)"),
                (12, ".tran 1n 10n"),
                (15, "R2 d 0 1k"),
            ]
        );
        assert_eq!(flat.control_blocks.len(), 1);
        assert_eq!(flat.control_blocks[0], 3..4);
        assert_eq!(
            crate::front::tokens(cards[1].1)?,
            [
                "M1",
                "d",
                "g",
                "s",
                "b",
                "model",
                "$mfactor",
                "=",
                "2",
                "file",
                "=",
                r#""dir//a ; $ b""#,
                "other",
                "=",
                "'a // b'"
            ]
        );
        Ok(())
    }
}
