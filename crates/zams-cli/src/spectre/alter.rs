//! Materialize lexical Spectre environments before the ordinary declaration pass.
//! Keep a section's expansion in a single slot, including nested includes and
//! empty sections. Replacing that slot preserves the order of unrelated cards.
use super::{
    fields,
    front::{device_header, top_masters, DeviceHeader, Params},
    input::{Flat, Line, Section},
    located, parameters, split,
    sweep::{self, ScopeDepth},
};
use crate::Result;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::PathBuf,
};
use zams_solve::SourceLine;

struct Chunk {
    section: Option<Section>,
    lines: Vec<Line>,
}

impl Chunk {
    fn card(line: Line) -> Self {
        Self {
            section: None,
            lines: vec![line],
        }
    }
}

fn chunks(flat: Flat) -> Result<Vec<Chunk>> {
    let count = flat.lines.len();
    let mut chunks = Vec::new();
    let mut lines = flat.lines.into_iter();
    let mut index = 0;
    for section in flat.sections {
        if section.span.start < index
            || section.span.end < section.span.start
            || section.span.end > count
        {
            return Err(format!("{}: invalid alter section range", section.origin).into());
        }
        chunks.extend(
            lines
                .by_ref()
                .take(section.span.start - index)
                .map(Chunk::card),
        );
        index = section.span.end;
        chunks.push(Chunk {
            lines: lines.by_ref().take(section.span.len()).collect(),
            section: Some(section),
        });
    }
    chunks.extend(lines.map(Chunk::card));
    Ok(chunks)
}

fn statement(line: &Line) -> (&str, &str) {
    let (name, tail) = split(&line.text);
    if line.spice
        || super::is_parameters(&line.text)
        || matches!(name, "model" | "subckt" | "ends" | "global")
    {
        return ("", "");
    }
    let (kind, args) = split(tail);
    if matches!(kind, "alter" | "altergroup") {
        return (kind, args);
    }
    if kind.starts_with("altergroup{") {
        return ("altergroup", &tail["altergroup".len()..]);
    }
    let arg = tail.split(|c: char| c.is_whitespace() || c == '=').next();
    if (name == "alter"
        && (tail.is_empty() || matches!(arg, Some("param" | "dev" | "mod" | "value"))))
        || (name == "altergroup" && (tail.is_empty() || tail.starts_with('{')))
    {
        return (name, tail);
    }
    if name.starts_with("altergroup{") {
        return (
            "altergroup",
            line.text.trim_start().trim_start_matches("altergroup"),
        );
    }
    ("", "")
}

pub(super) fn is_alter(line: &Line) -> bool {
    matches!(statement(line).0, "altergroup" | "alter")
}

#[derive(Default)]
struct Step {
    changes: Vec<Chunk>,
    analyses: Vec<Line>,
}

// Analysis cards can be interleaved with groups. In that form each command
// sees the analyses declared in its own epoch. Decks with analyses only in the
// base (or supplied by CLI flags) run those analyses across all alterations.
pub(super) fn analysis(line: &Line, cells: &BTreeSet<String>) -> Option<&'static str> {
    let kind = if line.spice {
        split(&line.text).0.strip_prefix('.')?
    } else {
        let words = fields(&line.text).ok()?;
        if device_header(&words, cells).is_some() {
            return None;
        }
        let kind = native_analysis(&words)?;
        if kind == "envlp" {
            return Some("envlp");
        }
        kind
    };
    if kind.eq_ignore_ascii_case("op") {
        return Some("dc");
    }
    use crate::cards::vocabulary::*;
    let lower = kind.to_ascii_lowercase();
    let row = lookup(
        if line.spice { &lower } else { kind },
        Dialect::Spectre,
        Scope::Card,
    )?;
    Some(row.name)
}

pub(super) fn native_analysis<'a>(words: &[&'a str]) -> Option<&'a str> {
    Some(match words {
        // Dot directives, including measurements in a native section, have
        // no instance name. Their first argument can name an analysis.
        [name, ..] if name.starts_with('.') => return None,
        // A node name can also be the name of an analysis.
        ["parameters" | "model" | "subckt" | "ends" | "global" | "save", ..]
        | ["ic" | "nodeset", _, "=", ..] => return None,
        [_, pins, "tf", ..] if pins.starts_with('(') => "tf",
        [_, "tf", rest @ ..] if Params::read(rest).is_ok() => "tf",
        words if let Some(i) = super::front::frequency_analysis(words) => words[i],
        w if let Some(i) = super::dcmatch::keyword(w) => w[i],
        [_, kind, ..]
            if crate::cards::vocabulary::lookup(
                kind,
                crate::cards::vocabulary::Dialect::Spectre,
                crate::cards::vocabulary::Scope::Card,
            )
            .is_some() =>
        {
            kind
        }
        _ => return None,
    })
}

fn is_four(line: &Line) -> bool {
    line.spice && split(&line.text).0.eq_ignore_ascii_case(".four")
}

// These directives apply to every epoch, even when written after the last
// analysis. Keep topology changes and .step out of the shared declarations.
fn netlist_directive(line: &Line) -> bool {
    let (cmd, args) = split(&line.text);
    if cmd.eq_ignore_ascii_case(".meas") || cmd.eq_ignore_ascii_case(".measure") {
        return true;
    }
    if line.spice {
        return matches!(
            crate::cards::lowercase(cmd).as_ref(),
            ".save"
                | ".print"
                | ".probe"
                | ".assert"
                | ".soa"
                | ".option"
                | ".options"
                | ".param"
                | ".params"
                | ".ic"
                | ".nodeset"
                | ".temp"
        ) || super::spice_advisory(cmd);
    }
    matches!(cmd, "save" | "ic" | "nodeset" | "options") || split(args).0 == "options"
}

fn is_guard(line: &Line) -> bool {
    line.spice
        && matches!(
            crate::cards::lowercase(split(&line.text).0).as_ref(),
            ".if" | ".elseif" | ".else" | ".endif"
        )
}

#[derive(Default)]
struct EpochScope {
    depth: ScopeDepth,
    sweeps: sweep::Blocks,
    cells: BTreeSet<String>,
}

impl EpochScope {
    fn take_analysis(&mut self, line: &Line) -> Result<bool> {
        let top = self.depth.top_level(line);
        if self.sweeps.depth() != 0 || top && sweep::header(line).is_some() {
            // Validate even when this epoch will be filtered.
            self.sweeps.visit(line)?;
            return Ok(true);
        }
        Ok(top && (is_four(line) || analysis(line, &self.cells).is_some()))
    }
}

// XF can borrow AC rows only when no dedicated grid is present. Include
// analyses inside nested sweep blocks, but ignore local device names.
pub(super) fn has_xf(lines: &[Line]) -> Result<bool> {
    let mut scope = EpochScope {
        cells: top_masters(lines)?,
        ..Default::default()
    };
    for line in lines {
        if scope.take_analysis(line)? && analysis(line, &scope.cells) == Some("xf") {
            return Ok(true);
        }
    }
    Ok(false)
}

// A deferred base include can contain both the circuit and analyses.
// Interleaved alters inherit only its circuit, including nested files.
pub(super) fn declarations_only(lines: Vec<Line>) -> Result<Vec<Line>> {
    let mut scope = EpochScope {
        cells: top_masters(&lines)?,
        ..Default::default()
    };
    let mut kept = Vec::new();
    for mut line in lines {
        if !scope.take_analysis(&line)? {
            line.inherit_include();
            kept.push(line);
        }
    }
    scope.sweeps.finish()?;
    Ok(kept)
}

// A structural branch can change the number of devices preceding a card.
// Identify a run by its position among the analyses of the bound epoch.
#[derive(Clone, Copy, PartialEq)]
pub(super) struct BatchAnalysis {
    pub run: crate::cards::Analysis,
    pub kind: &'static str,
    ordinal: usize,
    count: usize,
}

impl BatchAnalysis {
    pub(super) fn reselect(
        self,
        source: super::Lowering<'_>,
        same_command: impl FnOnce(&SourceLine) -> bool,
    ) -> Result<Vec<Line>> {
        let (_, origin, selected) = batch_analyses(source.schedule().unwrap_or(source.guarded))?
            .nth(self.ordinal)
            .filter(|(analysis, origin, _)| *analysis == self && same_command(origin))
            .ok_or("structural condition changes the analysis schedule")?;
        if source.replay_sweep(&selected) {
            source.guarded_sweep(self, origin, &selected)
        } else {
            Ok(selected)
        }
    }
}

// Select exactly one declaration and its enclosing sweep. Keep declarations
// and device cards in lexical order, including ones from selected sections.
pub(super) fn batch_analyses(
    lines: &[Line],
) -> Result<impl ExactSizeIterator<Item = (BatchAnalysis, &SourceLine, Vec<Line>)> + '_> {
    use crate::cards::{Analysis, Directive};
    let mut scope = EpochScope {
        cells: top_masters(lines)?,
        ..Default::default()
    };
    let mut common = Vec::new();
    let mut selected = Vec::new();
    let mut cell_analyses = Vec::new();
    let mut openings = Vec::new();
    let mut spans = BTreeMap::new();
    let mut carrier = None;
    for (i, line) in lines.iter().enumerate() {
        let before = scope.sweeps.depth();
        if !scope.depth.is_top() && !scope.depth.in_block() {
            if let Some(Directive::Execute(run)) =
                analysis(line, &scope.cells).map(Directive::parse)
            {
                cell_analyses.push((run, &line.origin));
            }
        }
        let card = scope.take_analysis(line)?;
        common.push(!card);
        if !card {
            continue;
        }
        if before < scope.sweeps.depth() {
            openings.push(i);
        } else if before > scope.sweeps.depth() {
            let open = openings.pop().ok_or("unmatched sweep brace")?;
            spans.insert(open, open..i);
            spans.insert(i, open..i);
        } else if let Some(kind) = analysis(line, &scope.cells) {
            let Directive::Execute(run) = Directive::parse(kind) else {
                return Err(format!(
                    "{}: unsupported batch analysis {kind}, run separately",
                    line.origin
                )
                .into());
            };
            if matches!(kind, "hb" | "pss") {
                carrier = Some(i);
            }
            let dependency = matches!(kind, "pnoise" | "hbnoise" | "hbxf")
                .then_some(carrier)
                .flatten();
            selected.push((i, kind, run, dependency));
        }
    }
    scope.sweeps.finish()?;
    for (run, at) in cell_analyses {
        run.check_cell_scope(Some(at), selected.iter().map(|&(_, _, kind, _)| kind))?;
    }
    // A Fourier request inherits the preceding transient and its sweep,
    // or the first transient if the request precedes all of them.
    let mut transient = selected
        .iter()
        .find_map(|&(i, _, run, _)| (run == Analysis::Tran).then_some(i));
    for (i, kind, run, dependency) in &mut selected {
        if *run == Analysis::Tran {
            transient = Some(*i);
        } else if *run == Analysis::Four {
            let tran = transient
                .ok_or_else(|| format!("{}: .four requires a .tran analysis", lines[*i].origin))?;
            *kind = "tran";
            *dependency = Some(tran);
        }
    }
    let count = selected.len();
    Ok(selected
        .into_iter()
        .enumerate()
        .map(move |(ordinal, (i, kind, run, dependency))| {
            // Keep both braces of every ancestor, excluding sibling sweeps.
            let owner = if run == Analysis::Four {
                dependency.unwrap_or(i)
            } else {
                i
            };
            let selected = lines
                .iter()
                .enumerate()
                .filter(|(j, _)| {
                    common[*j]
                        || Some(*j) == dependency
                        || *j == i
                        || spans.get(j).is_some_and(|span| span.contains(&owner))
                })
                .map(|(_, l)| l.clone())
                .collect();
            (
                BatchAnalysis {
                    run,
                    kind,
                    ordinal,
                    count,
                },
                &lines[i].origin,
                selected,
            )
        }))
}

// The implicit OP is a deck-wide fallback. An inactive guard in one
// epoch must not add an OP when another epoch runs a declared analysis.
pub(super) fn batch_epochs(
    flat: Flat,
    cards: &mut crate::cards::Cards,
    mut compile: impl FnMut(usize, &[Line], &[Line], bool, &mut crate::cards::Cards) -> Result<()>,
) -> Result<()> {
    let mut empty = Vec::new();
    epochs(flat, None, None, |index, lines, overrides| {
        compile(index, &lines, overrides, false, cards)?;
        if cards.spectre_batch.is_empty() && cards.control.program.is_empty() {
            empty.push((index, lines, overrides.to_vec()));
        } else {
            empty.clear();
        }
        Ok(())
    })?;
    if !empty.is_empty() {
        crate::front::warn_option_once(
            cards,
            "no analysis declared, computing the operating point".into(),
        );
        for (index, mut lines, overrides) in empty {
            implicit_op(&mut lines)?;
            compile(index, &lines, &overrides, true, cards)?;
        }
    }
    Ok(())
}

// A structural if may already have removed the last analysis, leaving
// no SPICE guards for batch_schedule to visit.
pub(super) fn implicit_op(lines: &mut Vec<Line>) -> Result<()> {
    let origin = lines
        .first()
        .ok_or("empty Spectre alter epoch")?
        .origin
        .clone();
    lines.push(Line::directive(".op".into(), origin));
    Ok(())
}

pub(super) fn epochs(
    flat: Flat,
    wanted: Option<&str>,
    only: Option<usize>,
    mut compile: impl FnMut(usize, Vec<Line>, &[Line]) -> Result<()>,
) -> Result<()> {
    let structural = !flat.conditions.path.is_empty();
    let mut state = Vec::new();
    let mut steps = Vec::new();
    let mut step = Step::default();
    let mut group = None::<SourceLine>;
    let mut scope = EpochScope {
        cells: top_masters(&flat.lines)?,
        ..Default::default()
    };
    for line in &flat.lines {
        if !line.spice || !split(&line.text).0.eq_ignore_ascii_case(".step") {
            continue;
        }
        // Only native sweep rows are available when replaying an epoch.
        if structural {
            return Err(format!(
                "{}: .step with structural if and alter is unsupported, use Spectre sweep",
                line.origin
            )
            .into());
        }
        if crate::front::is_alter_step(&line.text) {
            return Err(format!("{}: the alter sweep axis is already in use", line.origin).into());
        }
    }
    let mut guards = super::parameters::Guards::default();
    for mut chunk in chunks(flat)? {
        if let Some(line) = chunk
            .lines
            .iter()
            .find(|l| !l.spice && l.text.split(['{', ' ', '\t']).next() == Some("statistics"))
        {
            return Err(format!(
                "{}: statistics inside an alter plan is unsupported",
                line.origin
            )
            .into());
        }
        if let Some(section) = &chunk.section {
            if let Some(line) = chunk.lines.iter().find(|l| is_alter(l)) {
                return Err(format!("{}: alter inside a selected section", line.origin).into());
            }
            if group.is_some() {
                step.changes.push(chunk);
            } else if steps.is_empty() || scope.sweeps.depth() != 0 {
                if !scope.depth.is_top() {
                    chunk.section = None;
                }
                for line in std::mem::take(&mut chunk.lines) {
                    if scope.depth.is_top() && is_guard(&line) {
                        step.analyses.push(line.clone());
                    }
                    if scope.take_analysis(&line)? {
                        step.analyses.push(line);
                    } else {
                        chunk.lines.push(line);
                    }
                }
                if steps.is_empty() {
                    state.push(chunk);
                } else if let Some(line) = chunk.lines.first() {
                    return Err(format!(
                        "{}: expected analysis after a Spectre overlay",
                        line.origin
                    )
                    .into());
                }
            } else {
                return Err(
                    format!("{}: section switch requires an altergroup", section.origin).into(),
                );
            }
            continue;
        }
        let line = chunk.lines.first().ok_or("missing Spectre alter card")?;
        let (kind, args) = statement(line);
        let guarded = scope.depth.is_top() && guards.guarded(line);
        if matches!(kind, "alter" | "altergroup") {
            if group.is_some() || !scope.depth.is_top() {
                return Err(
                    format!("{}: nested Spectre {kind} requires top level", line.origin).into(),
                );
            }
            steps.push(std::mem::take(&mut step));
            if kind == "altergroup" {
                if args.strip_prefix('{').is_some_and(|s| s.trim() == "}") {
                    return Err(format!("{}: empty Spectre altergroup", line.origin).into());
                }
                if args != "{" {
                    return Err(format!("{}: expected altergroup {{", line.origin).into());
                }
                group = Some(line.origin.clone());
            } else {
                step.changes.push(chunk);
            }
        } else if let Some(open) = &group {
            if sweep::header(line).is_some() {
                return Err(format!(
                    "{}: sweep requires the top level, outside altergroup",
                    line.origin
                )
                .into());
            }
            if !line.spice && line.text == "}" {
                if step.changes.is_empty() {
                    return Err(format!("{open}: empty Spectre altergroup").into());
                }
                group = None;
            } else {
                step.changes.push(chunk);
            }
        } else if scope.depth.is_top() && is_guard(line) {
            // Moving analyses to the end of the epoch must move their
            // predicates too. Base devices retain the same guard structure.
            step.analyses.push(line.clone());
            if steps.is_empty() {
                state.push(chunk);
            }
        } else if scope.take_analysis(line)? {
            step.analyses.append(&mut chunk.lines);
        } else if steps.is_empty() || (scope.depth.is_top() && !guarded && netlist_directive(line))
        {
            state.push(chunk);
        } else if line.spice && split(&line.text).0.eq_ignore_ascii_case(".step") {
            return Err(format!("{}: .step must precede Spectre alter statements, use a sweep block for an individual epoch", line.origin).into());
        } else {
            return Err(format!(
                "{}: expected analysis or alter after a Spectre overlay",
                line.origin
            )
            .into());
        }
    }
    if let Some(open) = group {
        return Err(format!("{open}: unclosed Spectre altergroup").into());
    }
    scope.sweeps.finish()?;
    steps.push(step);
    // Explicit analysis cards own their epochs, even with a probe or
    // frequency override. XF otherwise follows the AC schedule.
    let declared = |kind| {
        steps
            .iter()
            .flat_map(|step| &step.analyses)
            .any(|line| analysis(line, &scope.cells) == Some(kind))
    };
    let wanted = match wanted {
        Some("xf") if !declared("xf") => Some("ac"),
        Some("sens" | "ac-sens") if declared("sens") => Some("sens"),
        Some("sens") => Some("dc"),
        Some("ac-sens") => Some("ac"),
        other => other,
    };
    let base_analyses = steps
        .first()
        .map(|s| s.analyses.clone())
        .unwrap_or_default();
    // Slots stay stable as overlays append declarations or replace a whole chunk.
    // Two base occurrences of the same library make a later switch ambiguous.
    let mut slots = BTreeMap::new();
    for (index, chunk) in state.iter().enumerate() {
        if let Some(s) = &chunk.section {
            slots
                .entry(s.path.clone())
                .and_modify(|slot| *slot = None)
                .or_insert(Some(index));
        }
    }
    // A .four request consumes a transient, but does not schedule one.
    let scheduled = steps
        .iter()
        .skip(1)
        .flat_map(|step| &step.analyses)
        .any(|line| !is_four(line) && !is_guard(line));
    // Keep parameter and options overlays for structural re-selection. Copying
    // the entire environment would leak defaults from the original branch.
    let mut overrides = Vec::new();
    for (index, step) in steps.into_iter().enumerate() {
        // When replaying a structural branch, later overlays belong to
        // other epochs and can refer to different declarations.
        if only.is_some_and(|target| index > target) {
            break;
        }
        let mut targets = BTreeMap::new();
        for change in step.changes {
            if let Some(section) = &change.section {
                if structural {
                    return Err(format!(
                        "{}: section changes with structural if and alter are unsupported",
                        section.origin
                    )
                    .into());
                }
                replace_section(&mut state, &mut slots, change)?;
            } else {
                let line = change.lines.first().ok_or("missing Spectre alter change")?;
                apply(&mut state, line, &scope.cells, &mut overrides, &mut targets)
                    .map_err(|e| located(Some(&line.origin), e))?;
            }
        }
        if only.is_some_and(|target| index != target) {
            continue;
        }
        let analyses = if scheduled || index == 0 {
            step.analyses
        } else if step.analyses.is_empty() {
            base_analyses.clone()
        } else {
            // Keep the inherited transient and replace its Fourier requests.
            base_analyses
                .iter()
                .filter(|line| !is_four(line))
                .cloned()
                .chain(step.analyses)
                .collect()
        };
        // A parameter or temperature change can enable an analysis absent
        // from the nominal path. Filter that epoch on the bound replay.
        let reselect = structural && only.is_none() && !overrides.is_empty();
        // Validate the actual environment before analysis filtering. A later
        // section switch can remove an invalid declaration entirely.
        if !reselect {
            parameters::validate(state.iter().flat_map(|chunk| &chunk.lines))?;
        }
        if scheduled
            && !reselect
            && !analyses.iter().any(|l| {
                wanted.is_none_or(|w| {
                    let Some(kind) = analysis(l, &scope.cells) else {
                        return false;
                    };
                    // A bias point is classified as DC. Driven Spectre PSS
                    // cards lower to the same carrier as HB.
                    kind == w
                        || matches!((w, kind), ("op", "dc") | ("envlp", "hb"))
                        || (w == "hb" && kind == "pss" && !l.spice)
                })
            })
        {
            continue;
        }
        let mut lines: Vec<_> = state.iter().flat_map(|c| &c.lines).cloned().collect();
        if scheduled && index != 0 {
            for line in &mut lines {
                line.inherit_include();
            }
        }
        lines.extend(analyses);
        compile(index, lines, &overrides)?;
    }
    Ok(())
}

fn model_type(kind: &str, params: &[&str]) -> Result<String> {
    if kind != "osdi" {
        return Ok(kind.to_ascii_lowercase());
    }
    let descriptor = Params::read(params)?
        .osdi_descriptor()
        .ok_or("missing OSDI descriptor")?;
    Ok(format!(
        "osdi {}",
        descriptor.trim_matches('"').to_ascii_lowercase()
    ))
}

fn model_types(chunk: &Chunk) -> Result<BTreeMap<String, String>> {
    let mut models = BTreeMap::new();
    for line in &chunk.lines {
        let (cmd, args) = split(&line.text);
        match (line.spice, cmd.to_ascii_lowercase().as_str()) {
            (true, ".param" | ".params" | ".option" | ".options") => (),
            (false, _) if super::is_parameters(&line.text) => (),
            (false, _)
                if split(args).0 == "options"
                    && !matches!(cmd, "subckt" | "ends" | "model" | "global") => {}
            (true, ".model") | (false, "model") => {
                let w = fields(args).map_err(|e| located(Some(&line.origin), e))?;
                let [name, kind, params @ ..] = w.as_slice() else {
                    return Err(format!("{}: invalid section model", line.origin).into());
                };
                models.insert(
                    name.to_ascii_lowercase(),
                    model_type(kind, params).map_err(|e| located(Some(&line.origin), e))?,
                );
            }
            _ => {
                return Err(format!(
                    "{}: section replacement cannot change subckts or topology ({cmd})",
                    line.origin
                )
                .into())
            }
        }
    }
    Ok(models)
}

fn replace_section(
    state: &mut Vec<Chunk>,
    slots: &mut BTreeMap<PathBuf, Option<usize>>,
    new: Chunk,
) -> Result<()> {
    let section = new.section.as_ref().ok_or("missing alter section")?;
    let kinds = model_types(&new)?;
    if let Some(slot) = slots.get(&section.path) {
        let i = slot.ok_or_else(|| {
            format!(
                "{}: ambiguous section ownership for {}",
                section.origin,
                section.path.display()
            )
        })?;
        let slot = &mut state[i];
        for (name, old) in model_types(slot)? {
            if kinds.get(&name).is_some_and(|new| *new != old) {
                return Err(
                    format!("{}: section changes model type of {name}", section.origin).into(),
                );
            }
        }
        *slot = new;
    } else {
        slots.insert(section.path.clone(), Some(state.len()));
        state.push(new);
    }
    Ok(())
}

// Rebuild each analysis from its pristine cards, so reset restores the
// original expressions and options can be applied in the same pass.
pub(super) fn control_devices(
    lines: &mut [Line],
    edits: &BTreeMap<String, crate::batch_plan::DeviceEdits>,
) -> Result<()> {
    let masters = top_masters(lines)?;
    let mut scope = ScopeDepth::default();
    let mut found = BTreeSet::new();
    for line in lines.iter_mut().filter(|l| scope.top_level(l)) {
        let name = line.name().to_ascii_lowercase();
        let Some(edit) = edits.get(&name) else {
            continue;
        };
        if !found.insert(name.clone()) {
            return Err(format!("ambiguous top-level alter target {name}").into());
        }
        if line.spice {
            let card = zams_solve::SpiceLine {
                text: std::mem::take(&mut line.text),
                source: Some(line.origin.clone()),
            };
            line.text = edit
                .apply_device(
                    &card,
                    |_, _| false,
                    |model, area| {
                        masters.contains(&model.to_ascii_lowercase())
                            && !masters.contains(&area.to_ascii_lowercase())
                    },
                )?
                .text;
            continue;
        }
        let words = fields(&line.text)?;
        let header = device_header(&words, &masters)
            .filter(|h| !masters.contains(&h.master.to_ascii_lowercase()))
            .ok_or_else(|| edit.missing(&name))?;
        let field = match header.master {
            "vsource" | "isource" => "dc",
            "resistor" => "r",
            "capacitor" => "c",
            "inductor" => "l",
            _ => return Err(format!("unsupported Spectre alter target {name}").into()),
        };
        let mut params = Params::read(header.args)?;
        params
            .0
            .insert(field.into(), edit.spectre_value(field)?.to_string());
        line.text = format!(
            "{} {}",
            header.grouped(words[0]),
            params.ordered_assignments(header.args)?
        );
    }
    for (name, edit) in edits {
        if !found.contains(name) {
            return Err(edit.missing(name).into());
        }
    }
    Ok(())
}

fn top_lines(state: &[Chunk]) -> impl Iterator<Item = ((usize, usize), &Line)> {
    let mut depth = ScopeDepth::default();
    state
        .iter()
        .enumerate()
        .flat_map(|(i, c)| c.lines.iter().enumerate().map(move |(j, l)| ((i, j), l)))
        .filter(move |(_, l)| depth.top_level(l))
}

enum Target<'a> {
    Model(&'a str, Option<(&'a str, &'a [&'a str])>),
    Device(&'a str, Option<DeviceHeader<'a, 'a>>),
}

// A model card replaces the entire declaration. Device cards patch individual
// arguments, which may be split over several cards in the same group.
type Targets = BTreeMap<(String, Option<String>), SourceLine>;

fn update(
    state: &mut [Chunk],
    target: Target<'_>,
    cells: &BTreeSet<String>,
    mut patch: Params,
    at: &Line,
    targets: &mut Targets,
) -> Result<()> {
    let name = match target {
        Target::Model(n, _) | Target::Device(n, _) => n,
    };
    let line_models = if matches!(target, Target::Device(..))
        && patch.0.keys().any(|k| super::mtline::loss_key(k).is_some())
    {
        super::mtline::models(state.iter().flat_map(|chunk| &chunk.lines))?
    } else {
        BTreeSet::new()
    };
    let mut selected: Option<(usize, usize)> = None;
    for (position, line) in top_lines(state) {
        let (first, rest) = split(&line.text);
        let candidate = match target {
            Target::Model(..) if line.spice => {
                first.eq_ignore_ascii_case(".model") && split(rest).0.eq_ignore_ascii_case(name)
            }
            Target::Model(..) => first == "model" && split(rest).0 == name,
            Target::Device(_, ref replacement) if line.spice => {
                replacement.is_none() && !first.starts_with('.') && first.eq_ignore_ascii_case(name)
            }
            Target::Device(..) => {
                first.split('(').next() == Some(name)
                    && device_header(&fields(&line.text)?, cells).is_some()
            }
        };
        if !candidate {
            continue;
        }
        if let Some((i, j)) = selected {
            return Err(format!(
                "ambiguous top-level alter target {name} (at {} and {})",
                state[i].lines[j].origin, line.origin
            )
            .into());
        }
        selected = Some(position);
    }
    if let Some((i, j)) = selected {
        let mut record = |key: Option<&str>| -> Result<()> {
            let id = (name.to_owned(), key.map(str::to_owned));
            if let Some(first) = targets.insert(id, at.origin.clone()) {
                let field = key.map_or_else(String::new, |k| format!(".{k}"));
                return Err(format!(
                    "duplicate altergroup target {name}{field} (first at {first})"
                )
                .into());
            }
            Ok(())
        };
        let line = &state[i].lines[j];
        if line.spice && matches!(target, Target::Device(_, None)) {
            let mut fields = patch.0.iter();
            let (Some((param, value)), None) = (fields.next(), fields.next()) else {
                return Err(format!("expected one parameter for SPICE device {name}").into());
            };
            record(Some(param))?;
            // The analysis is selected later. Preserve both the DC and
            // waveform clauses, including the original file's location.
            state[i].lines[j].text = sweep::spice_device_value(
                &line.text,
                param,
                &scalar(value)?,
                crate::cards::SourceMode::Both,
                state.iter().flat_map(|chunk| &chunk.lines),
            )?;
            return Ok(());
        }
        let line = &mut state[i].lines[j];
        let words = fields(&line.text)?;
        let (mut prefix, args, osdi, mtline) = match &target {
            Target::Model(_, replacement) => {
                let [a, b, c, args @ ..] = words.as_slice() else {
                    return Err(format!("invalid model declaration for {name}").into());
                };
                if !line.spice && matches!(*c, "diode" | "resistor" | "capacitor") {
                    for value in patch.0.values() {
                        scalar(value)?;
                    }
                }
                if let Some((kind, params)) = replacement {
                    record(None)?;
                    if model_type(c, args)? != model_type(kind, params)? {
                        return Err(format!("alter changes model type of {name}").into());
                    }
                    *line = at.clone();
                    return Ok(());
                }
                (
                    format!("{a} {b} {c}"),
                    args,
                    *c == "osdi",
                    !line.spice && *c == "mtline",
                )
            }
            Target::Device(_, replacement) => {
                let header = device_header(&words, cells).ok_or("invalid device declaration")?;
                if replacement
                    .as_ref()
                    .is_some_and(|new| new.master != header.master || new.pins != header.pins)
                {
                    return Err(format!("alter changes topology or model type of {name}").into());
                }
                if patch.0.is_empty() {
                    return Err(format!("empty device override for {name}").into());
                }
                // Other operands can be files, vectors or behavioral laws.
                let key = match header.master {
                    "vsource" | "isource" => Some("dc"),
                    "resistor" => Some("r"),
                    "capacitor" => Some("c"),
                    "inductor" => Some("l"),
                    _ => None,
                };
                if let Some(value) = key.and_then(|k| patch.0.get(k)) {
                    scalar(value)?;
                }
                let mtline = header.is_mtline(cells, &line_models);
                (header.grouped(name), header.args, false, mtline)
            }
        };
        let mut params = Params::read(args)?;
        if mtline {
            super::mtline::normalize_losses(&mut params.0)?;
            super::mtline::normalize_losses(&mut patch.0)?;
        }
        if matches!(target, Target::Device(_, Some(_))) {
            for key in patch.0.keys() {
                record(Some(key))?;
            }
        }
        if osdi {
            for key in ["model", "module"] {
                if patch
                    .0
                    .get(key)
                    .is_some_and(|v| params.0.get(key) != Some(v))
                {
                    return Err(format!("alter changes OSDI descriptor of {name}").into());
                }
            }
        }
        // Inherited file operands keep resolving relative to their declaring card.
        let inherited_file = params.contains("file") && !patch.contains("file");
        if !mtline {
            // Apply the patch last, even when it uses another spelling of
            // an inherited OSDI parameter. Keep previous alters in order.
            params.0.retain(|k, _| !patch.contains(k));
            for (key, value) in params.in_order(args)? {
                prefix.push_str(&format!(" {key}={value}"));
            }
            params = Params(BTreeMap::new());
        }
        for (key, value) in patch.0 {
            // Only the patch uses Spectre units. Inherited SPICE literals
            // retain their original meaning (in particular, M is milli).
            let value = if line.spice {
                Params::model_value(&key, value)?
            } else {
                value
            };
            params.0.insert(key, value);
        }
        // A device altergroup can itself contain aliases. Its own order
        // determines which assignment wins, even for an existing key.
        let fields = if let Target::Device(_, Some(header)) = &target {
            header.args
        } else {
            args
        };
        line.text = format!("{prefix} {}", params.ordered_assignments(fields)?);
        if !inherited_file {
            line.origin = at.origin.clone();
        }
        return Ok(());
    }
    Err(format!("unknown top-level alter target {name}").into())
}

// Check the syntax before filtering analysis epochs. Leave name resolution
// and sampled values to the selected environment.
fn scalar(value: &str) -> Result<String> {
    super::checked_scalar("alter", value)
}

// The ordinary field scanner discards commas. Between assignments a single
// comma is legal, but it must not conceal a missing name or value. Grouped
// expressions, vectors and quoted operands stay intact.
fn override_fields(text: &str) -> Result<Vec<&str>> {
    let words = fields(text)?;
    if text.contains(',') {
        check_commas(text, &words)?;
        // A grouped argument list follows the optional card header.
        // A group following an assignment belongs to the value itself.
        if !words.contains(&"=") {
            if let Some(group) = words.last().and_then(|arg| super::parameter_group(&[arg])) {
                check_commas(group, &fields(group)?)?;
            }
        }
    }
    Ok(words)
}

fn check_commas(mut rest: &str, words: &[&str]) -> Result<()> {
    let invalid = "invalid parameter assignment near comma";
    let mut assignments = false;
    for (i, &word) in words.iter().enumerate() {
        let (gap, tail) = rest.split_once(word).ok_or(invalid)?;
        // Positional device pins can also be comma-separated.
        if !gap.trim().is_empty()
            && (gap.trim() != ","
                || i == 0
                || word == "="
                || words[i - 1] == "="
                || (assignments && words.get(i + 1) != Some(&"=")))
        {
            return Err(invalid.into());
        }
        assignments |= word == "=";
        rest = tail;
    }
    if !rest.trim().is_empty() {
        return Err(invalid.into());
    }
    Ok(())
}

// Place an override alongside the declaration it changes. If it belongs to a
// section, switching that section also resets its subsequently altered value.
fn parameter(
    state: &mut Vec<Chunk>,
    name: &str,
    value: &str,
    at: &Line,
    must_exist: bool,
    overrides: &mut Vec<Line>,
) -> Result<()> {
    let mut depth = ScopeDepth::default();
    let mut slot = None;
    for (i, chunk) in state.iter().enumerate() {
        for (j, line) in chunk.lines.iter().enumerate() {
            if !depth.top_level(line) {
                continue;
            }
            let matches = if line.spice {
                let (cmd, args) = split(&line.text);
                if !cmd.eq_ignore_ascii_case(".param") && !cmd.eq_ignore_ascii_case(".params") {
                    continue;
                }
                crate::front::param_defs(args)
                    .map_err(|e| located(Some(&line.origin), e))?
                    .contains_key(&name.to_ascii_lowercase())
            } else if super::is_parameters(&line.text) {
                let mut found = false;
                for (prior, _) in parameters::declaration(&line.text)
                    .map_err(|e| located(Some(&line.origin), e))?
                {
                    if prior.eq_ignore_ascii_case(name) {
                        if prior != name {
                            return Err(format!(
                                "case-distinct Spectre parameters {prior} and {name} (first at {})",
                                line.origin
                            )
                            .into());
                        }
                        found = true;
                    }
                }
                found
            } else {
                false
            };
            if matches {
                slot = Some((i, j));
            }
        }
    }
    if must_exist && slot.is_none() {
        return Err(format!("unknown top-level alter parameter {name}").into());
    }
    // An override of a SPICE declaration must remain case-insensitive on
    // later alters. Convert its Spectre literal before switching languages.
    let expr = scalar(value)?;
    let card = if slot.is_some_and(|(i, j)| state[i].lines[j].spice) {
        Line::directive(format!(".param {name}={expr}"), at.origin.clone())
    } else {
        Line {
            text: format!("parameters {name}={value}"),
            ..at.clone()
        }
    };
    overrides.push(card.clone());
    if let Some((i, j)) = slot {
        state[i].lines.insert(j + 1, card);
    } else {
        state.push(Chunk::card(card));
    }
    Ok(())
}

fn apply(
    state: &mut Vec<Chunk>,
    line: &Line,
    cells: &BTreeSet<String>,
    overrides: &mut Vec<Line>,
    targets: &mut Targets,
) -> Result<()> {
    if line.spice {
        return Err("expected a Spectre declaration in altergroup".into());
    }
    let (kind, tail) = statement(line);
    // Keep temperature and option overrides for structural predicate replay.
    let mut push = |card: Line| {
        if card.spice && split(&card.text).0 == ".temp" {
            let mut scope = ScopeDepth::default();
            for chunk in state.iter_mut() {
                chunk.lines.retain_mut(|line| {
                    !scope.top_level(line) || line.keep_after_temperature_alter()
                });
            }
        }
        overrides.push(card.clone());
        state.push(Chunk::card(card));
    };
    let temperature = |value: &str| -> Result<Line> {
        // Replace inherited temperature settings before selecting the new epoch.
        Ok(Line::directive(
            format!(".temp {{{}}}", scalar(value)?),
            line.origin.clone(),
        ))
    };
    if kind == "alter" {
        let mut p = Params::read(&override_fields(tail)?)?;
        let key = p.raw("param")?;
        parameters::check_name(&key)?;
        let value = p.raw("value")?;
        if p.contains("dev") && p.contains("mod") {
            return Err("alter cannot specify both dev and mod".into());
        }
        let target =
            p.0.remove("dev")
                .map(|n| (false, n))
                .or_else(|| p.0.remove("mod").map(|n| (true, n)));
        p.finish()?;
        if let Some((model, mut name)) = target {
            zams_solve::SpiceTemplate::unescape_spectre_names(&mut name);
            let target = if model {
                Target::Model(&name, None)
            } else {
                Target::Device(&name, None)
            };
            return update(
                state,
                target,
                cells,
                Params(BTreeMap::from([(key.to_ascii_lowercase(), value)])),
                line,
                targets,
            );
        }
        if key == "temp" {
            push(temperature(&value)?);
        } else {
            return parameter(state, &key, &value, line, true, overrides);
        }
    } else {
        let words = override_fields(&line.text)?;
        match words.as_slice() {
            ["parameters", args @ ..] => {
                for (name, value) in parameters::assignments(args)? {
                    parameter(state, name, &value, line, false, overrides)?;
                }
                return Ok(());
            }
            ["model", name, kind, args @ ..] => {
                return update(
                    state,
                    Target::Model(name, Some((kind, args))),
                    cells,
                    Params::model(name, args)?,
                    line,
                    targets,
                );
            }
            [name, ..] if let Some(header) = device_header(&words, cells) => {
                let patch = Params::read(header.args)?;
                return update(
                    state,
                    Target::Device(name, Some(header)),
                    cells,
                    patch,
                    line,
                    targets,
                );
            }
            [_, "options", args @ ..] | ["options", args @ ..] => {
                let mut params = Params::read(args)?;
                if params.0.is_empty() {
                    return Err("empty options override in altergroup".into());
                }
                if let Some(value) = params.0.get("tnom") {
                    scalar(value)?;
                }
                if let Some(value) = params.0.remove("temp") {
                    push(temperature(&value)?);
                }
                if !params.0.is_empty() {
                    let mut options = line.clone();
                    let name = match words.as_slice() {
                        [name, "options", ..] => name,
                        _ => "alterOptions",
                    };
                    options.text = format!("{name} options {}", params.ordered_assignments(args)?);
                    push(options);
                }
            }
            _ => return Err("altergroup cannot redefine subckts, topology or analyses".into()),
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn plan(src: &str) -> Result<Flat> {
        super::super::input::read(
            src,
            Path::new("plan.scs"),
            Path::new("."),
            &mut BTreeSet::new(),
        )
    }

    #[test]
    fn overlays_resolve_only_top_level_declarations_and_keep_ordinals() -> Result<()> {
        let flat = plan(
            "parameters(Gain=1)
subckt cell (a) Gain=10
parameters Gain=20
ends
base dc
a alter param=Gain value=2
other ac freq=1k
b altergroup{
parameters (Offset=3 Gain=4)
}
last dc",
        )?;
        let mut runs = Vec::new();
        epochs(flat, Some("dc"), None, |index, lines, _| {
            let defs = super::super::sweep::top_defaults(&lines)?;
            assert!(lines.iter().any(|line| line.text == "parameters Gain=20"));
            runs.push((
                index,
                defs["gain"].parse::<f64>()?,
                defs.contains_key("offset"),
            ));
            Ok(())
        })?;
        assert_eq!(runs, [(0, 1., false), (2, 4., true)]);
        Ok(())
    }

    #[test]
    fn altergroup_switches_the_same_library_across_windows_and_slash_paths() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let dir = &scratch.0;
        let kit = dir.join("Model Kits 回路");
        std::fs::create_dir(&kit)?;
        let lib = kit.join("Corners.scs");
        std::fs::write(&lib, "section tt\r\nparameters gain=1 ttOnly=7\r\nendsection\r\nsection ff\r\nparameters gain=3\r\nendsection\r\n")?;
        let src = r#"include "Model Kits 回路\Corners.scs" section=tt
base dc
raise alter param=gain value=2
switch altergroup {
include "Model Kits 回路/./Corners.scs" section=ff
}"#;
        let mut inputs = BTreeSet::new();
        let flat = super::super::input::read(src, &dir.join("deck.scs"), dir, &mut inputs)?;
        assert_eq!(
            inputs,
            BTreeSet::from([zams_api::clean_canonicalize(&lib)?])
        );
        let mut runs = Vec::new();
        epochs(flat, Some("dc"), None, |index, lines, _| {
            let defs = super::super::sweep::top_defaults(&lines)?;
            runs.push((
                index,
                defs["gain"].parse::<f64>()?,
                defs.contains_key("ttonly"),
            ));
            Ok(())
        })?;
        assert_eq!(runs, [(0, 1., true), (1, 2., true), (2, 3., false)]);
        Ok(())
    }

    #[test]
    fn repeated_spice_parameter_alters_fold_names_but_use_native_units() -> Result<()> {
        let flat = plan(
            "simulator lang=spice
.params Gain=1
simulator lang=spectre
a alter param=GAIN value=2M
b alter param=gain value=3m",
        )?;
        let mut values = Vec::new();
        epochs(flat, None, None, |_, lines, _| {
            let defs = super::super::sweep::top_defaults(&lines)?;
            values.push(defs["gain"].parse::<f64>()?);
            Ok(())
        })?;
        assert_eq!(values, [1., 2e6, 3e-3]);
        Ok(())
    }

    #[test]
    fn incomplete_sweep_in_filtered_epoch_reports_its_opening_line() -> Result<()> {
        let flat = plan("parameters gain=1\nbase dc\na alter param=gain value=2\ns sweep param=gain values=[1] {\nother ac freq=1k")?;
        let err = epochs(flat, Some("dc"), None, |_, _, _| Ok(()))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("plan.scs:4: missing closing brace for sweep"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn invalid_overlays_fail_even_when_analysis_is_filtered() -> Result<()> {
        for (change, line, reason) in [
            (
                "a alter param=Local value=1",
                7,
                "unknown top-level alter parameter Local",
            ),
            (
                "a alter param=gain value=1",
                7,
                "case-distinct Spectre parameters Gain and gain",
            ),
            (
                "a altergroup {\nparameters(gain=2)\n}",
                8,
                "case-distinct Spectre parameters Gain and gain",
            ),
            (
                "a altergroup {\nparameters(a=1 A=2)\n}",
                8,
                "case-distinct Spectre parameters a and A",
            ),
            (
                "a altergroup {\nparameters a = = 1\n}",
                8,
                "invalid parameter assignment",
            ),
            ("a altergroup {\nparameters()\n}", 8, "empty parameters"),
            ("a alter param=Gain value=", 7, "parameter"),
            (
                "a alter param=Gain value= = 1",
                7,
                "invalid parameter assignment",
            ),
            (
                "a alter dev=x mod=y param=dc value=1",
                7,
                "both dev and mod",
            ),
            ("alter", 7, "missing parameter"),
            ("altergroup", 7, "expected altergroup"),
        ] {
            let flat = plan(&format!("parameters Gain=1\nsubckt cell (p)\nparameters Local=2\nends\nbase dc\nload (p 0) resistor r=1k\n{change}\nother ac freq=1k"))?;
            let err = epochs(flat, Some("dc"), None, |_, _, _| Ok(()))
                .unwrap_err()
                .to_string();
            assert!(
                err.contains(&format!("plan.scs:{line}:")) && err.contains(reason),
                "{change}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn filtered_epoch_checks_inherited_names_at_the_local_declaration() -> Result<()> {
        let flat = plan("subckt cell (a) gain=2\nends\nbase dc\nchange altergroup {\nparameters Gain=1\n}\nother ac freq=1k")?;
        let err = epochs(flat, Some("dc"), None, |_, _, _| Ok(()))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("plan.scs:1: case-distinct Spectre parameters Gain and gain"),
            "{err}"
        );
        assert!(err.contains("plan.scs:5"), "{err}");
        Ok(())
    }
}
