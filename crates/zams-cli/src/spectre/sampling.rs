//! Specialize only hierarchy and parameter cards. Everything else returns to
//! the ordinary Spectre lowering pass, in its original language and scope.
use super::{
    fields,
    front::{Declarations, Params},
    input::Line,
    statistics::Trial,
    Template,
};
use crate::{
    cards::split,
    front::{self, DrawKey},
    Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};
use zams_solve::SpiceLine;

// Match Statistics::take across physical lines and compact blocks. Keep
// source slices so only the relevant expressions need to be rewritten.
fn statistics_words(lines: &[Line]) -> Vec<(usize, &str)> {
    let mut words = Vec::new();
    let mut statistics = false;
    let mut depth = 0usize;
    for (i, line) in lines.iter().enumerate() {
        if line.spice {
            continue;
        }
        if !statistics {
            if !line.text.strip_prefix("statistics").is_some_and(|tail| {
                tail.is_empty() || tail.starts_with('{') || tail.starts_with(char::is_whitespace)
            }) {
                continue;
            }
            statistics = true;
        }
        for part in line.text.split_inclusive(['{', '}', '=', '[', ']']) {
            let prefix = part.trim_end_matches(['{', '}', '=', '[', ']']);
            words.extend(prefix.split_whitespace().map(|w| (i, w)));
            if prefix.len() != part.len() {
                let symbol = &part[prefix.len()..];
                words.push((i, symbol));
                match symbol {
                    "{" => depth += 1,
                    "}" => {
                        depth = depth.saturating_sub(1);
                        statistics = depth != 0;
                    }
                    _ => (),
                }
            }
        }
    }

    words
}

// Check the declared spread before percent or multiplicity scaling. A positive
// percentage of a zero nominal is legitimate. DC mismatch also needs a
// zero-width site in the draw ledger to report its zero variance.
pub(super) fn prepare_widths(lines: &mut [Line], allow_zero: bool) -> Result<()> {
    let words = statistics_words(lines);
    let mut edits = Vec::new();
    for (i, &(line, key)) in words.iter().enumerate() {
        if !(key.eq_ignore_ascii_case("std") || key.eq_ignore_ascii_case("n"))
            || words.get(i + 1).is_none_or(|t| t.1 != "=")
        {
            continue;
        }
        let start = i + 2;
        let mut end = start;
        while let Some(&(_, word)) = words.get(end) {
            if matches!(
                word,
                "{" | "}" | "vary" | "truncate" | "process" | "mismatch" | "correlate"
            ) || words.get(end + 1).is_some_and(|t| t.1 == "=")
            {
                break;
            }
            end += 1;
        }
        if start == end {
            continue;
        }
        let raw = words[start..end]
            .iter()
            .map(|t| t.1)
            .collect::<Vec<_>>()
            .join(" ");
        // Leave malformed options to the statistics parser for its usual
        // statement-level diagnostic.
        let parse =
            |s: &str| super::front::expression(s).and_then(|s| crate::expr::Expr::parse(&s));
        let Ok(expr) = parse(&raw) else {
            continue;
        };
        if expr.independent(false) {
            if !expr
                .constant_value()
                .is_ok_and(|v| v > 0. || (allow_zero && v == 0.))
            {
                let limit = if allow_zero {
                    "nonnegative"
                } else {
                    "positive"
                };
                return Err(format!(
                    "{}: vary {key} must be finite and {limit}",
                    lines[line].origin
                )
                .into());
            }
        } else if !allow_zero {
            // Width expressions bind in the sampled instance, possibly after
            // a sweep or another draw. Route zero to the sampler's negative
            // width check and return every nonzero value unchanged.
            let (first, head) = words[start];
            let (last, tail) = words[end - 1];
            let a = lines[first]
                .text
                .substr_range(head)
                .ok_or("missing width start")?
                .start;
            let b = lines[last]
                .text
                .substr_range(tail)
                .ok_or("missing width end")?
                .end;
            // Reuse an enclosing group when the extra call would exceed
            // the expression parser's nesting limit. Never reduce that limit
            // for an otherwise valid deck.
            if parse(&format!("if({raw},1,-1)")).is_ok() {
                edits.push((first, a, "if(".to_owned()));
                edits.push((last, b, format!(",{raw},-1)")));
            } else if let Some(inner) = raw
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix(')'))
                .filter(|s| parse(s).is_ok())
            {
                edits.push((first, a, "if".to_owned()));
                edits.push((last, b - 1, format!(",{inner},-1")));
            }
        }
    }
    // Apply ordered insertions in one pass even for a long line of vary cards.
    for group in edits.chunk_by(|a, b| a.0 == b.0) {
        let line = &mut lines[group[0].0].text;
        let mut out = String::with_capacity(line.len());
        let mut start = 0;
        for &(_, offset, ref text) in group {
            out.push_str(&line[start..offset]);
            out.push_str(text);
            start = offset;
        }
        out.push_str(&line[start..]);
        *line = out;
    }
    Ok(())
}

pub(super) fn parameters(fields: &[&str]) -> Result<String> {
    Ok(format!(".param {}", Params::read(fields)?.render(false)?))
}

// Only a single voltage or current law can defer probe evaluation. Keep
// malformed cards and other device arguments on their usual diagnostic path.
fn bsource_law(text: &str) -> Result<bool> {
    if !text.contains("bsource") {
        return Ok(false);
    }
    let words = fields(text)?;
    let Some(header) = super::front::bsource(&words) else {
        return Ok(false);
    };
    Ok(header.pins.len() == 2
        && Params::read(header.args).is_ok_and(|p| {
            p.0.len() == 1 && (p.contains("v") || p.contains("i"))
                || p.0.len() == 2 && p.contains("i") && p.contains("m")
        }))
}

// Only inspect assignment values. Parentheses in the instance header
// contain pins, and quoted parameter strings are opaque.
fn binary_calls(text: &str) -> impl Iterator<Item = std::ops::Range<usize>> + '_ {
    let mut quote = None;
    let mut start = None;
    let mut depth = 0;
    let offset = text.find('=').unwrap_or(text.len());
    text[offset..].char_indices().filter_map(move |(pos, ch)| {
        let i = pos + offset;
        if let Some(q) = quote {
            if ch == q {
                quote = None;
            }
        } else if matches!(ch, '\'' | '"') {
            quote = Some(ch);
        } else if ch == '(' {
            if start.is_none() {
                let prefix = text[..i].trim_end();
                let name = prefix
                    .rsplit(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                    .next()?;
                if ["pow", "min", "max"]
                    .iter()
                    .any(|s| s.eq_ignore_ascii_case(name))
                {
                    start = Some(prefix.len() - name.len());
                }
            }
            if start.is_some() {
                depth += 1;
            }
        } else if ch == ')' && start.is_some() {
            depth -= 1;
            if depth == 0 {
                return Some(start.take()?..i + 1);
            }
        }
        None
    })
}

// Keep parasitic options with the original terminals until pin binding.
// Expand PAT only after the instance parameters are known. Likewise,
// bind scalar L here so local m= divides L without scaling its IC.
// Behavioral storage laws are stamped separately after specialization.
pub(crate) fn scoped_spice_card(text: &str) -> bool {
    let (cmd, args) = split(text);
    crate::cards::parasitics::candidate(text)
        || front::has_pattern(cmd, args)
        || (cmd.starts_with(['l', 'L']) && args.contains('=') && !front::spice_storage(cmd, args))
}

struct GeneratedDevice {
    header: String,
    params: Params,
    expressions: Vec<&'static str>,
}

// These primitives generate a behavioral law or a PWL pattern before the
// native solver sees them. Evaluate their operands in the caller's scope.
fn generated_device(text: &str) -> Result<Option<GeneratedDevice>> {
    if !text.contains("relay") && !text.contains("prbs") {
        return Ok(None);
    }
    let words = fields(text)?;
    let Some(header) = super::front::device_header(&words, &BTreeSet::new()) else {
        return Ok(None);
    };
    let keys: &[&str] = match header.master {
        "relay" => &["vt1", "vt2", "ropen", "rclosed"],
        "vsource" | "isource" => &["period", "bitrate", "val0", "val1", "delay", "rise", "fall"],
        _ => return Ok(None),
    };
    let params = Params::read(header.args)?;
    if header.master != "relay" && !params.0.get("type").is_some_and(|s| s == "prbs") {
        return Ok(None);
    }
    let expressions = keys
        .iter()
        .copied()
        .filter(|key| {
            params
                .0
                .get(*key)
                .is_some_and(|v| super::number(v).is_err())
        })
        .collect::<Vec<_>>();
    Ok((!expressions.is_empty()).then(|| GeneratedDevice {
        header: header.grouped(words[0]),
        params,
        expressions,
    }))
}

pub(super) fn needs_binding(line: &Line) -> bool {
    if line.spice {
        // An X call can target a native cell even without a SPICE .subckt.
        let (cmd, args) = split(&line.text);
        return scoped_spice_card(&line.text)
            || ((cmd.eq_ignore_ascii_case(".param") || cmd.starts_with(['x', 'X']))
                && front::statistical_expression(args));
    }
    binary_calls(&line.text).next().is_some()
        || generated_device(&line.text).is_ok_and(|device| device.is_some())
}

pub(super) fn nominal_temperature(line: &Line) -> Result<Option<String>> {
    let (cmd, args) = split(&line.text);
    if line.spice {
        if cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options") {
            return Ok(front::take_options(args, &["tnom"])?.0.remove("tnom"));
        }
        return Ok(None);
    }
    super::temperature_option(args, "tnom")
}

pub(super) type Expanded = (Vec<Line>, front::SpiceWindings);

pub(crate) struct Layout {
    pub(crate) conditional: bool,
    pub(super) hierarchy: Hierarchy,
    source_steps: BTreeSet<String>,
    pub(super) device_steps: BTreeMap<String, String>,
    pub(super) replay: Option<Box<super::structural::Replay>>,
    directory: PathBuf,
}

pub(crate) struct Hierarchy {
    pub(crate) network: Option<std::sync::Arc<crate::rc::Network>>,
    pub(crate) warnings: Option<std::sync::Arc<std::sync::Mutex<BTreeSet<String>>>>,
    pub(super) campaign: Option<std::sync::Arc<crate::cards::CampaignSources>>,
    pub(crate) swaps: Option<front::views::Swaps>,
    pub(crate) deferred_views: Option<Box<front::views::Config>>,
    pub(crate) lines: Vec<SpiceLine>,
    pub(super) behavior_names: BTreeMap<String, String>,
    // These markers replay an explicit temperature after parameter binding.
    temperature_cards: BTreeSet<usize>,
    cards: Vec<Line>,
    include_scopes: Option<Box<Declarations>>,
    sources: front::Sources,
}

impl Hierarchy {
    pub(super) fn has_spice_draws(&self) -> bool {
        self.lines.iter().any(|line| {
            let (cmd, args) = split(&line.text);
            // A guarded include is opened only when its arm is selected.
            crate::cards::is_include(cmd) || front::statistical_expression(args)
        })
    }

    // Keep the same calls, parameters and ports for sampling and for SPICE
    // devices stamped by the CLI. Sampling replays the other cards by index.
    pub(super) fn new(lines: &[Line], selected: Option<&BTreeSet<usize>>) -> Result<Self> {
        let declarations = super::structural::declarations(lines)?;
        let (hierarchy, temperature_cards) =
            Self::translate(lines, selected, 0, |index, master| {
                declarations.cell(index, master)
            })?;
        Ok(Self {
            network: None,
            warnings: None,
            campaign: None,
            swaps: None,
            deferred_views: None,
            lines: hierarchy,
            behavior_names: BTreeMap::new(),
            include_scopes: lines
                .iter()
                .any(Line::is_include)
                .then(|| Box::new(declarations)),
            temperature_cards,
            sources: Default::default(),
            cards: if selected.is_none() {
                lines.to_vec()
            } else {
                Vec::new()
            },
        })
    }

    fn translate(
        lines: &[Line],
        selected: Option<&BTreeSet<usize>>,
        offset: usize,
        cell: impl Fn(usize, &str) -> bool,
    ) -> Result<(Vec<SpiceLine>, BTreeSet<usize>)> {
        let mut guards = super::parameters::Guards::default();
        let check_selected = selected.is_none()
            && lines.iter().any(|line| {
                guards.guarded(line) && !line.spice && super::is_parameters(&line.text)
            });
        let mut hierarchy = Vec::new();
        let mut temperature_cards = BTreeSet::new();
        for (local, line) in lines.iter().enumerate() {
            let index = offset + local;
            let (cmd, args) = split(&line.text);
            // Options are otherwise opaque markers until after the draws.
            // Bind both temperatures before lowering SPICE inductors in this scope.
            if selected.is_none() {
                let temp = super::sweep::operating_temperature(line)?;
                if temp.is_some() || (line.spice && cmd.eq_ignore_ascii_case(".temp")) {
                    temperature_cards.insert(index);
                }
                if let Some(temp) = temp {
                    hierarchy.push(SpiceLine {
                        text: format!(".param temper={temp}"),
                        source: Some(line.origin.clone()),
                    });
                }
                if let Some(tnom) =
                    nominal_temperature(line).map_err(|e| super::located(Some(&line.origin), e))?
                {
                    hierarchy.push(SpiceLine {
                        text: format!(".options tnom={tnom}"),
                        source: Some(line.origin.clone()),
                    });
                }
            }
            let marker = || match selected {
                None => format!(".spectre_card {index}"),
                Some(ids) if ids.contains(&index) => line.text.clone(),
                Some(_) if cmd == "global" || cmd.eq_ignore_ascii_case(".global") => {
                    format!(".global {args}")
                }
                Some(_) => String::new(),
            };
            let text = if line.is_include() {
                // Use the normal include selection path, carrying the original
                // language, path and optional section by card index.
                format!(".include {index}")
            } else if line.spice {
                if cmd.starts_with(['x', 'X']) {
                    format!("x{}", line.text)
                } else if (selected.is_none()
                    && (scoped_spice_card(&line.text)
                        || crate::cards::commercial::hierarchy_option(cmd, args)))
                    || [
                        ".subckt", ".ends", ".param", ".if", ".elseif", ".else", ".endif",
                    ]
                    .iter()
                    .any(|k| cmd.eq_ignore_ascii_case(k))
                {
                    line.text.clone()
                } else {
                    marker()
                }
            } else {
                let words = fields(&line.text)?;
                match words.as_slice() {
                    ["parameters", params @ ..] => parameters(params)?,
                    ["ends", ..] => format!(".ends {args}"),
                    ["subckt", name, tail @ ..] => {
                        let (pins, params) = front::parameters::split_assignments(tail);
                        format!(
                            ".subckt {name} {} {}",
                            pins.join(" "),
                            Params::read(params)?.render(false)?
                        )
                    }
                    [name, tail @ ..] if !matches!(*name, "global" | "model") => {
                        // Group positional calls just as in ordinary device lowering.
                        // Preserve the pin spelling when replaying the specialized cell.
                        match super::front::instance_parts(tail) {
                            Some((pins, master, rest)) if cell(local, master) => {
                                let group = match pins {
                                    [group] if group.starts_with('(') => group.to_string(),
                                    _ => format!("({})", pins.join(" ")),
                                };
                                // Keep the original card in case a selected local
                                // model shadows this cell for just this instance.
                                format!(
                                    "x{name} .spectre_call {index} {group} {master} {}",
                                    Params::render_pairs(
                                        Params::read(rest)?.in_order(rest)?,
                                        false
                                    )?
                                )
                            }
                            _ => marker(),
                        }
                    }
                    _ => marker(),
                }
            };
            if text.is_empty() {
                continue;
            }
            hierarchy.push(SpiceLine {
                text,
                source: Some(line.origin.clone()),
            });
            // Preserve original parameter spellings through branch selection.
            // Each expanded definition has its own header and closing .ends.
            if check_selected
                && (line.opens_cell() || (!line.spice && super::is_parameters(&line.text)))
            {
                hierarchy.push(SpiceLine {
                    text: format!(".spectre_param {index}"),
                    source: Some(line.origin.clone()),
                });
            }
            if selected.is_none() && line.inline.is_some() {
                // The expanded header receives a generated master name. Carry
                // its original inline name into each selected definition.
                hierarchy.push(SpiceLine {
                    text: format!(".spectre_inline {index}"),
                    source: Some(line.origin.clone()),
                });
            }
        }
        Ok((hierarchy, temperature_cards))
    }
}

// Each expansion keeps the cards from selected files after the immutable
// layout's indices. Other instances can reuse their syntax in this expansion.
pub(crate) struct Replay<'a> {
    layout: &'a Hierarchy,
    included: Vec<Line>,
    // A selected include can introduce private cells and further guarded
    // includes. Keep the declaration table and enclosing directive by offset.
    scopes: BTreeMap<usize, (Declarations, usize)>,
    temperatures: BTreeSet<usize>,
}

impl<'a> Replay<'a> {
    pub(crate) fn new(layout: &'a Hierarchy) -> Self {
        Self {
            layout,
            included: Vec::new(),
            scopes: BTreeMap::new(),
            temperatures: BTreeSet::new(),
        }
    }

    pub(crate) fn include(
        &mut self,
        index: usize,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Vec<SpiceLine>> {
        let directive = self.card(index)?;
        let mut lines =
            super::input::selected_include(directive, inputs, self.layout.campaign.as_deref())?;
        super::lower_spice(&mut lines, inputs)?;
        for line in &mut lines {
            let replacement = if line.spice {
                self.layout.sources.lower(&line.text, false)
            } else {
                super::front::normalize_pins(&line.text)
            };
            if let Some(text) = replacement.map_err(|e| super::located(Some(&line.origin), e))? {
                line.text = text;
            }
        }
        let offset = self.layout.cards.len() + self.included.len();
        let declarations = super::structural::declarations(&lines)?;
        let root = self
            .layout
            .include_scopes
            .as_ref()
            .ok_or("missing include scope")?;
        let (hierarchy, temperatures) =
            Hierarchy::translate(&lines, None, offset, |local, master| {
                // Resolve forward declarations in this file first. A local model
                // also shadows a cell from an enclosing file.
                let mut table = &declarations;
                let mut position = local;
                let mut parent = index;
                loop {
                    if let Some(cell) = table.cell_binding(position, master) {
                        return cell;
                    }
                    let Some((&start, (outer, site))) = self.scopes.range(..=parent).next_back()
                    else {
                        return root.cell(parent, master);
                    };
                    table = outer;
                    position = parent - start;
                    parent = *site;
                }
            })?;
        if lines.iter().any(Line::is_include) {
            self.scopes.insert(offset, (declarations, index));
        }
        self.temperatures.extend(temperatures);
        self.included.extend(lines);
        Ok(hierarchy)
    }

    pub(crate) fn temperature(&self, index: usize) -> bool {
        self.layout.temperature_cards.contains(&index) || self.temperatures.contains(&index)
    }

    fn card(&self, index: usize) -> Result<&Line> {
        if let Some(line) = self.layout.cards.get(index) {
            return Ok(line);
        }
        self.included
            .get(index - self.layout.cards.len())
            .ok_or_else(|| format!("invalid Spectre card index {index}").into())
    }

    pub(crate) fn model_name(&self, index: usize) -> Option<&str> {
        super::front::model_name(self.card(index).ok()?)
    }

    // Opaque markers still reserve names in their original scope.
    pub(crate) fn marker_text(&self, text: &str) -> Option<&str> {
        let index = text.strip_prefix(".spectre_card ")?.parse().ok()?;
        Some(&self.card(index).ok()?.text)
    }

    // Other two-terminal devices on the extracted net are normally left
    // to the native reader. Rebind their terminals on the selected card.
    pub(crate) fn bind_pair(
        &self,
        index: usize,
        marker: &mut String,
        pins: &mut crate::rc::PinBindings<'_>,
        instance: impl Fn(&str) -> String,
        resolve: impl Fn(&str) -> String,
    ) -> Result<()> {
        let line = self.card(index)?;
        let (_, bound) = split(split(marker).1);
        let text = if bound.is_empty() { &line.text } else { bound };
        let name = split(text).0;
        if line.spice {
            if !name.starts_with(['r', 'R', 'l', 'L', 'c', 'C', 'v', 'V', 'i', 'I']) {
                return Ok(());
            }
        } else if !super::front::device_header(&fields(text)?, &BTreeSet::new())
            .is_some_and(|header| header.pins.len() == 2)
        {
            return Ok(());
        }
        let card = SpiceLine {
            text: text.to_owned(),
            source: Some(line.origin.clone()),
        };
        if let Some(rebound) = pins.bind_pair(&card, &instance(name), resolve)? {
            *marker = format!(".spectre_card {index} {}", rebound.text);
        }
        Ok(())
    }

    pub(crate) fn behavior_name(&self, name: &str) -> Option<&str> {
        self.layout.behavior_names.get(name).map(String::as_str)
    }

    // The native instance reader accepts arithmetic only. Evaluate a whole
    // function call with the CLI evaluator after lexical and sweep binding.
    pub(crate) fn bind_card(
        &self,
        index: usize,
        env: &impl front::ParameterLookup,
        path: &str,
    ) -> Result<String> {
        let line = self.card(index)?;
        let mut marker = format!(".spectre_card {index}");
        let name = split(&line.text).0.split('(').next().unwrap_or_default();
        if self.layout.sources.samples(path, name) {
            if line.spice {
                if let Some(text) = self.layout.sources.lower_sampled(&line.text)? {
                    return Ok(format!("{marker} {text}"));
                }
            } else {
                let words = fields(&line.text)?;
                let (source, tail) = words.split_first().ok_or("expected a sampled source")?;
                if let Some((pins, master @ ("vsource" | "isource"), rest)) =
                    super::front::instance_parts(tail)
                {
                    let mut params = Params::read(rest)?;
                    params.0.retain(|k, _| {
                        matches!(k.as_str(), "m" | "mag" | "phase" | "pacmag" | "pacphase")
                    });
                    return Ok(format!(
                        "{marker} {source} {} {master} dc=0 {}",
                        pins.join(" "),
                        params.assignments()
                    ));
                }
            }
        }
        if !line.spice {
            if let Some(GeneratedDevice {
                header,
                mut params,
                expressions,
            }) = generated_device(&line.text)?
            {
                for key in expressions {
                    let expr = super::front::expression(&params.raw(key)?)?;
                    let value = front::bound_value(&expr, env)?;
                    params.0.insert(key.into(), format!("{value:e}"));
                }
                return Ok(format!("{marker} {header} {}", params.assignments()));
            }
            let bsource = bsource_law(&line.text)?;
            let mut last = 0;
            for range in binary_calls(&line.text) {
                let call = &line.text[range.clone()];
                let expr = if bsource {
                    let (expr, has_probe) = super::front::behavior_expression(call)?;
                    if has_probe {
                        // Check the original call for located syntax errors, but leave
                        // its probes and enclosing function for behavioral evaluation.
                        crate::expr::Expr::parse_live(&expr, false)?;
                        continue;
                    }
                    expr
                } else {
                    super::front::expression(call)?
                };
                if last == 0 {
                    marker.push(' ');
                }
                marker.push_str(&line.text[last..range.start]);
                last = range.end;
                let value = front::bound_value(&expr, env)?;
                marker.push_str(&format!("({value:e})"));
            }
            if last != 0 {
                marker.push_str(&line.text[last..]);
            }
        }
        Ok(marker)
    }
}

pub(super) fn source_steps(lines: &[Line], sources: &front::Sources) -> Result<BTreeSet<String>> {
    // Bare V/I axes name parameters unless a top-level source matches.
    // Resolve that distinction before sampling hides devices behind markers.
    let mut source_steps = BTreeSet::new();
    if sources.has_steps() {
        let mut scope = super::sweep::ScopeDepth::default();
        for line in lines {
            if !scope.top_level(line) {
                continue;
            }
            let cmd = split(&line.text).0;
            let name = cmd
                .split('(')
                .next()
                .unwrap_or_default()
                .to_ascii_lowercase();
            if name.starts_with(['v', 'i'])
                && sources.is_stepped(&name)
                && (line.spice
                    || matches!(
                        fields(&line.text)?
                            .get(1..)
                            .and_then(super::front::instance_parts),
                        Some((_, "vsource" | "isource", _))
                    ))
            {
                source_steps.insert(name);
            }
        }
    }
    Ok(source_steps)
}

impl Layout {
    pub(super) fn new(
        lines: &[Line],
        dir: &Path,
        conditional: bool,
        sources: &front::Sources,
    ) -> Result<Self> {
        let source_steps = source_steps(lines, sources)?;
        let mut hierarchy = Hierarchy::new(lines, None)?;
        hierarchy.sources = sources.clone();
        Ok(Self {
            conditional,
            hierarchy,
            source_steps,
            device_steps: BTreeMap::new(),
            replay: None,
            directory: dir.into(),
        })
    }

    pub(super) fn top_defaults(&self) -> Result<BTreeMap<String, String>> {
        super::sweep::top_defaults(&self.hierarchy.cards)
    }

    pub(crate) fn sample(
        &self,
        mut coordinates: BTreeMap<String, f64>,
        key: DrawKey,
        trial: Option<&Trial>,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Template> {
        if let Some(&temp) = coordinates.get("temp") {
            coordinates.insert("temper".into(), temp);
        } else if let Some(&temp) = coordinates.get("temper") {
            coordinates.insert("temp".into(), temp);
        }
        let selected = match (&self.replay, trial) {
            (Some(replay), Some(trial)) => replay.expand_selected(
                &self.directory,
                &coordinates,
                &self.source_steps,
                key,
                trial,
                inputs,
            )?,
            _ => None,
        };
        let expanded = match selected {
            Some(expanded) => expanded,
            None => self.expand(coordinates, key, trial, inputs)?,
        };
        Template::compile_lines(
            expanded,
            inputs,
            self.hierarchy.campaign.clone(),
            &self.directory,
            None,
            false,
            self.hierarchy.sources.mode,
        )
    }

    pub(super) fn expand(
        &self,
        mut coordinates: BTreeMap<String, f64>,
        key: DrawKey,
        trial: Option<&Trial>,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Expanded> {
        let bound = !coordinates.is_empty();
        let temperature = coordinates.get("temp").copied();
        // Let the native solver apply each source bias as a singleton step.
        // Only parameter coordinates may override lexical definitions here.
        let mut lines = Vec::new();
        let origin = || {
            self.hierarchy
                .cards
                .first()
                .map(|l| l.origin.clone())
                .ok_or("missing Spectre source card")
        };
        for name in &self.source_steps {
            if let Some(value) = coordinates.remove(name) {
                lines.push(Line::directive(
                    format!(".step {name} list {value:e}"),
                    origin()?,
                ));
            }
        }
        for (axis, operand) in &self.device_steps {
            // The initial expansion builds the grid. A stepped L with IC
            // or m needs a scalar even here, before any points are solved.
            let value = if bound {
                coordinates
                    .remove(axis)
                    .ok_or_else(|| format!("missing sweep coordinate {axis}"))?
            } else {
                1.
            };
            coordinates.insert(operand.clone(), value);
        }
        let (expanded, replay, windings) =
            front::sample_hierarchy(&self.hierarchy, coordinates, key, trial, inputs)?;
        if let Some(t) = temperature {
            lines.push(Line {
                spice: true,
                text: format!(".temp {t:e}"),
                origin: origin()?,
                inline: None,
                primary: false,
                outer: None,
                include: None,
            });
        }
        let mut declarations = Vec::new();
        let mut header = None;
        for card in expanded {
            let (cmd, args) = split(&card.text);
            if cmd == ".subckt" {
                header = Some(lines.len());
            }
            if cmd == ".spectre_param" {
                declarations.push(replay.card(args.parse()?)?.clone());
                continue;
            }
            if cmd == ".spectre_inline" {
                let original = replay.card(args.parse()?)?;
                let index = header.take().ok_or("missing inline subckt header")?;
                lines[index].inline.clone_from(&original.inline);
                lines[index].origin.clone_from(&original.origin);
                continue;
            }
            if cmd == ".spectre_card" {
                let (index, bound_text) = split(args);
                let mut line = replay.card(index.parse()?)?.clone();
                if !bound_text.is_empty() {
                    line.text = bound_text.into();
                }
                if line.spice {
                    let (command, args) = split(&line.text);
                    if (bound && command.eq_ignore_ascii_case(".step"))
                        || (temperature.is_some() && command.eq_ignore_ascii_case(".temp"))
                    {
                        continue;
                    }
                    if temperature.is_some()
                        && (command.eq_ignore_ascii_case(".option")
                            || command.eq_ignore_ascii_case(".options"))
                    {
                        let (removed, remaining) = front::take_options(args, &["temp"])
                            .map_err(|e| super::located(Some(&line.origin), e))?;
                        if !removed.is_empty() {
                            if remaining.is_empty() {
                                continue;
                            }
                            line.text = format!("{command} {remaining}");
                        }
                    }
                }
                if temperature.is_some() && !line.spice && split(split(&line.text).1).0 == "options"
                {
                    // The row's .temp supersedes only temp, not tnom or solver tolerances.
                    let words = fields(&line.text)?;
                    let [name, "options", args @ ..] = words.as_slice() else {
                        return Err(
                            format!("{}: expected named Spectre options", line.origin).into()
                        );
                    };
                    let mut options =
                        Params::read(args).map_err(|e| super::located(Some(&line.origin), e))?;
                    if options.0.remove("temp").is_some() {
                        if !options.0.is_empty() {
                            let mut card = line.clone();
                            card.text = format!("{name} options");
                            for (key, value) in options.0 {
                                card.text.push_str(&format!(" {key}={value}"));
                            }
                            lines.push(card);
                        }
                        continue;
                    }
                }
                lines.push(line);
                continue;
            }
            let origin = match card.source {
                Some(origin) => origin,
                None => origin()?,
            };
            if cmd == ".ends" && !declarations.is_empty() {
                declarations.push(Line::directive(".ends".into(), origin.clone()));
            }
            let (spice, text) = if cmd == ".spectre_call" {
                (false, args.to_owned())
            } else if let Some(name) = cmd.strip_prefix('x') {
                (true, format!("{name} {args}"))
            } else {
                (true, card.text)
            };
            lines.push(Line {
                spice,
                text,
                origin,
                inline: None,
                primary: false,
                outer: None,
                include: None,
            });
        }
        if !declarations.is_empty() {
            super::parameters::validate(&declarations)?;
        }
        super::input::inline_cells(&mut lines)?;
        Ok((lines, windings))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conditional_parameters_follow_each_instances_sample() -> Result<()> {
        use super::super::statistics::{Statistics, Variation};
        let src = "simulator lang=spectre
statistics {
    process { vary offset dist=gauss std=0.5 }
    mismatch { vary offset dist=gauss std=1 }
}
parameters offset=2
subckt cell (p) offset=100
parameters alias=offset-2.25
if (alias > 0) { parameters branch=1 }
else { parameters branch=-1 }
ends
a (x) cell offset=offset
b (y) cell offset=offset m=4";
        let dir = Path::new(".");
        let mut lines =
            super::super::input::read(src, Path::new("trial.scs"), dir, &mut BTreeSet::new())?
                .lines;
        let stats = Statistics::take(&mut lines)?.unwrap();
        let layout = Layout::new(&lines, dir, true, &Default::default())?;
        for mode in [Variation::Process, Variation::Mismatch, Variation::All] {
            let mut opposite = false;
            for run in 0..16 {
                let trial = Trial::new(&stats, mode);
                let (expanded, _) = trial.replay(|| {
                    layout.expand(
                        BTreeMap::new(),
                        DrawKey::new(42, run),
                        Some(&trial),
                        &mut BTreeSet::new(),
                    )
                })?;
                let values = |key: &str| -> Result<Vec<f64>> {
                    let prefix = format!(".param {key}=");
                    expanded
                        .iter()
                        .filter_map(|line| line.text.strip_prefix(&prefix))
                        .map(|v| Ok(v.parse()?))
                        .collect()
                };
                let offsets = values("offset")?;
                let branches = values("branch")?;
                assert_eq!(branches.len(), 2);
                assert_eq!(offsets.len(), 3);
                for (&branch, &offset) in branches.iter().zip(&offsets[1..]) {
                    assert_eq!(branch, if offset > 2.25 { 1. } else { -1. });
                    if mode == Variation::Process {
                        assert_eq!(offset.to_bits(), offsets[0].to_bits());
                    }
                }
                opposite |= branches[0] != branches[1];
            }
            assert_eq!(opposite, mode != Variation::Process);
        }
        Ok(())
    }

    #[test]
    fn sampled_temperature_replaces_only_spice_operating_temperature() -> Result<()> {
        let dir = Path::new(".");
        let src = "simulator lang=spectre
setup options temp=10
simulator lang=spice
.temp 15
.OPTION TEMP = 20
.options tnom=45 Temp={20 + 5} reltol=1e-4";
        let lines =
            super::super::input::read(src, Path::new("case.scs"), dir, &mut BTreeSet::new())?.lines;
        let layout = Layout::new(&lines, dir, true, &Default::default())?;
        let (swept, _) = layout.expand(
            BTreeMap::from([("temp".into(), 85.), ("temper".into(), 85.)]),
            Default::default(),
            None,
            &mut BTreeSet::new(),
        )?;
        let cards: Vec<_> = swept.iter().map(|line| line.text.as_str()).collect();
        assert_eq!(
            cards,
            [
                ".temp 8.5e1",
                ".param temp=8.5e1",
                ".param temper=8.5e1",
                ".options tnom = 45 reltol = 1e-4",
            ]
        );
        let (fixed, _) = layout.expand(
            BTreeMap::new(),
            Default::default(),
            None,
            &mut BTreeSet::new(),
        )?;
        assert_eq!(fixed.last().unwrap().text, lines.last().unwrap().text);
        Ok(())
    }

    #[test]
    fn temperature_override_rejects_a_missing_options_name() -> Result<()> {
        let dir = Path::new(".");
        let lines = super::super::input::read(
            ", options",
            Path::new("case.scs"),
            dir,
            &mut BTreeSet::new(),
        )?
        .lines;
        let layout = Layout::new(&lines, dir, true, &Default::default())?;
        let result = layout.expand(
            BTreeMap::from([("temp".into(), 25.)]),
            Default::default(),
            None,
            &mut BTreeSet::new(),
        );
        let err = result
            .err()
            .ok_or("accepted malformed options")?
            .to_string();
        assert!(
            err.contains("case.scs:1: expected named Spectre options"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn inactive_nested_model_leaves_outer_cell_visible() -> Result<()> {
        let src = "simulator lang=spectre
subckt load (a b)
r (a b) resistor r=1k
ends
subckt stage (p) flag=0
if (1) {
    if (flag) { model load diode is=1p }
}
d1 (p 0) load
ends
dut (out) stage";
        let dir = Path::new(".");
        let lines =
            super::super::input::read(src, Path::new("test.scs"), dir, &mut BTreeSet::new())?.lines;
        let layout = Layout::new(&lines, dir, true, &Default::default())?;
        let (expanded, _) = layout.expand(
            BTreeMap::new(),
            Default::default(),
            None,
            &mut BTreeSet::new(),
        )?;
        assert!(expanded
            .iter()
            .any(|line| line.text == "r (a b) resistor r=1k"));
        assert!(!expanded.iter().any(|line| line.text.starts_with("model ")));
        Ok(())
    }
}
