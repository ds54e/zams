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
// Evaluate statistical values on native primitives before specialization.
// CLI stamps (including behavioral storage laws) bind their own draws later.
pub(crate) fn scoped_spice_card(text: &str) -> bool {
    let (cmd, args) = split(text);
    crate::cards::parasitics::candidate(text)
        || front::has_pattern(cmd, args)
        || (cmd.starts_with(['l', 'L']) && args.contains('=') && !front::spice_storage(cmd, args))
        || (matches!(
            cmd.as_bytes().first().map(u8::to_ascii_lowercase),
            Some(b'c' | b'l' | b'v' | b'i' | b'm')
        ) && front::statistical_expression(args)
            && !super::spice_device(cmd, args))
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
        return cmd.eq_ignore_ascii_case(".func")
            || scoped_spice_card(&line.text)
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
    pub(super) source_steps: BTreeSet<String>,
    pub(super) replay: Option<Box<super::structural::Replay>>,
    directory: PathBuf,
}

// Keep the declaration kind through SPICE selection. A .temp card has
// precedence over options even when the latter appear later in the deck.
fn temperature_binding(line: &Line) -> Result<Option<String>> {
    Ok(super::sweep::operating_temperature(line)?.map(|temp| {
        if line.spice && split(&line.text).0.eq_ignore_ascii_case(".temp") {
            line.text.clone()
        } else {
            format!(".options temp={temp}")
        }
    }))
}

// Expose just the declarations and guards needed by the SPICE selector.
// Keep an ordered marker for every surviving original card, including
// parameter declarations and entire cells, for analysis-specific lowering.
fn batch_lines(lines: &[Line], offset: usize) -> Result<Vec<SpiceLine>> {
    let mut scope = super::sweep::ScopeDepth::default();
    let mut cards = Vec::new();
    let mut predicates = Vec::new();
    for (i, line) in lines.iter().enumerate() {
        let index = offset + i;
        let mut push = |text| {
            cards.push(SpiceLine {
                text,
                source: Some(line.origin.clone()),
            })
        };
        if scope.top_level(line) {
            let cmd = split(&line.text).0;
            if line.is_include() {
                push(format!(".include {index}"));
                continue;
            }
            if line.spice
                && matches!(
                    crate::cards::lowercase(cmd).as_ref(),
                    ".if" | ".elseif" | ".else" | ".endif"
                )
            {
                // Expose an included file's predicates only to callers that
                // selected this include. They can be the sole use of a step.
                if offset != 0
                    && (cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".elseif"))
                {
                    predicates.push(SpiceLine {
                        text: format!(".spectre_guard {index}"),
                        source: Some(line.origin.clone()),
                    });
                }
                push(line.text.clone());
                continue;
            }
            if line.spice
                && (cmd.eq_ignore_ascii_case(".param") || cmd.eq_ignore_ascii_case(".func"))
            {
                push(line.text.clone());
            } else if !line.spice && super::is_parameters(&line.text) {
                let words = fields(&line.text)?;
                push(parameters(&words[1..])?);
            } else if let Some(temp) = temperature_binding(line)? {
                push(temp);
            } else if step_or_temp(line) {
                push(format!(".spectre_axis {index}"));
                continue;
            }
        }
        push(format!(".spectre_card {index}"));
    }
    cards.extend(predicates);
    Ok(cards)
}

#[derive(PartialEq, Eq)]
pub(super) struct BatchGrid {
    sites: Vec<zams_solve::SourceLine>,
    // A guarded arm or include can introduce a bare step on the first replay.
    sets: BTreeSet<String>,
    defaults: BTreeMap<String, String>,
    pub(super) targets: BTreeSet<String>,
}

pub(super) fn device_targets(lines: &[Line]) -> Result<BTreeSet<String>> {
    let sources =
        front::Sources::from_steps(lines.iter().filter(|l| l.spice).map(|l| l.text.as_str()));
    let mut targets = source_steps(lines, &sources)?;
    targets.extend(super::sweep::bind_steps(lines, None, None, sources.mode)?.into_keys());
    Ok(targets)
}

impl BatchGrid {
    fn new(lines: &mut Vec<Line>) -> Result<Self> {
        let targets = device_targets(lines)?;
        let sets: BTreeSet<_> = lines
            .iter()
            .filter_map(Line::cli_override)
            .filter(|(flag, name)| *flag == "--set" && !targets.contains(*name))
            .map(|(_, name)| name.to_owned())
            .collect();
        if !sets.is_empty() {
            let mut scope = super::sweep::ScopeDepth::default();
            lines.retain(|line| {
                let (cmd, args) = split(&line.text);
                !(scope.top_level(line)
                    && line.spice
                    && cmd.eq_ignore_ascii_case(".step")
                    && front::step_header(args).is_some_and(|s| {
                        !s.explicit_param
                            && !s.is_temperature()
                            && sets.contains(&s.name.to_ascii_lowercase())
                    }))
            });
        }
        Ok(Self {
            sites: axis_sites(lines)?,
            sets,
            defaults: super::sweep::top_defaults(lines)?,
            targets,
        })
    }

    // A guard may change arbitrary device parameters. A change to a
    // declaration used by an axis (also through aliases) is a cycle, even
    // if this particular slot of a LIST happens to be a literal.
    fn check_bounds(&self, selected: &Self, lines: &[Line]) -> Result<()> {
        if self.sites.is_empty() || self.defaults == selected.defaults {
            return Ok(());
        }
        let mut changed = self
            .defaults
            .keys()
            .chain(selected.defaults.keys())
            .filter(|name| self.defaults.get(*name) != selected.defaults.get(*name))
            .cloned()
            .collect();
        extend_aliases(&mut changed, &self.defaults);
        if let Some(axis) = lines
            .iter()
            .find(|line| self.sites.contains(&line.origin) && reads_any(line, &changed))
        {
            return Err(format!("{}: cyclic conditional sweep axis", axis.origin).into());
        }
        Ok(())
    }
}

pub(super) struct BatchGroup {
    pub lines: Vec<Line>,
    pub included_guards: Vec<Line>,
    // Direct DC must install these before the per-point include replay.
    included_dc: Vec<Line>,
    pub grid: BatchGrid,
    // Preserve the position of each adjacent run without compiling the
    // selected cards again when a fast axis alternates between arms.
    pub runs: Vec<(usize, Option<super::BatchSelection>)>,
}

struct DirectGrid {
    steps: front::StepGrid,
    sites: Vec<zams_solve::SourceLine>,
    rows: Option<crate::rows::RowAxis>,
}

impl BatchGroup {
    fn steps(&self) -> Result<front::StepGrid> {
        let mut grid = super::sweep::inner_grid(&self.lines, &self.grid.defaults, None, true)?;
        grid.source_steps.clone_from(&self.grid.targets);
        Ok(grid)
    }

    fn direct_grid(
        &self,
        wanted: Option<&str>,
        mode: crate::cards::SourceMode,
    ) -> Result<DirectGrid> {
        // Match read_lines: only temperature and device scans turn into
        // steps. Ordinary source operands bind separately at each corner.
        let mut lines = self.lines.clone();
        super::statistics::Statistics::take(&mut lines)?;
        let (rows, _) = super::sweep::take(
            &mut lines,
            wanted,
            mode,
            Some(&self.lines),
            false,
            Default::default(),
        )?;
        super::sweep::rebuild_dc(&mut lines, wanted)?;
        Ok(DirectGrid {
            steps: super::sweep::inner_grid(&lines, &self.grid.defaults, None, true)?,
            sites: axis_sites(&lines)?,
            rows,
        })
    }

    // An axis first discovered in two different arms has no common
    // predecessor for check_bounds. Direct lowering uses the first arm's
    // defaults everywhere, so verify them at the other arm's actual points.
    fn check_direct_steps(&self, first: &DirectGrid, other: &DirectGrid) -> Result<()> {
        let sites = &other.sites;
        let (first, other) = (&first.steps, &other.steps);
        let axes = other.shape.axes();
        let mismatch = |site: &zams_solve::SourceLine| {
            format!("{site}: conditional arms require different sweep axes")
        };
        for (((a, x), (b, y)), site) in first.shape.axes().iter().zip(axes).zip(sites) {
            if a != b || !front::same_coordinates(x, y) {
                return Err(mismatch(site).into());
            }
        }
        // LIST values can depend on the outer coordinates. The grid shape
        // alone contains only placeholders for these operands.
        if first.has_lists() || other.has_lists() {
            let check = |i| -> Result<()> {
                let a = first.spectre_coordinates(i, BTreeMap::new())?;
                let b = other.spectre_coordinates(i, BTreeMap::new())?;
                for ((name, _), site) in axes.iter().zip(sites) {
                    if a[name].to_bits() != b[name].to_bits() {
                        return Err(mismatch(site).into());
                    }
                }
                Ok(())
            };
            for (_, selection) in &self.runs {
                match selection {
                    Some(selected) => {
                        let width = selected.point_width(&other.shape);
                        for &point in selected.points.iter() {
                            (point * width..(point + 1) * width).try_for_each(check)?;
                        }
                    }
                    None => (0..other.shape.point_count()).try_for_each(check)?,
                }
            }
        }
        Ok(())
    }

    pub(super) fn contains(
        &self,
        point: usize,
        grid: &zams_solve::SweepGrid,
        rows: Option<&crate::rows::RowAxis>,
    ) -> Result<bool> {
        for (_, selection) in &self.runs {
            if let Some(selection) = selection {
                if !selection.contains(point, grid, rows)? {
                    continue;
                }
            }
            return Ok(true);
        }
        Ok(false)
    }

    fn new(
        mut lines: Vec<Line>,
        included_guards: Vec<Line>,
        included_dc: Vec<Line>,
    ) -> Result<Self> {
        Ok(Self {
            grid: BatchGrid::new(&mut lines)?,
            lines,
            included_guards,
            included_dc,
            runs: Vec::new(),
        })
    }
}

fn step_or_temp(line: &Line) -> bool {
    let cmd = split(&line.text).0;
    line.spice && (cmd.eq_ignore_ascii_case(".step") || cmd.eq_ignore_ascii_case(".temp"))
}

fn axis(line: &Line) -> Result<bool> {
    Ok(step_or_temp(line) && temperature_binding(line)?.is_none())
}

pub(super) fn extend_aliases(names: &mut BTreeSet<String>, defaults: &BTreeMap<String, String>) {
    let mut pending: Vec<_> = names.iter().cloned().collect();
    while let Some(name) = pending.pop() {
        for (alias, value) in defaults {
            if !names.contains(alias) && crate::expr::references_name(value, &name) {
                names.insert(alias.clone());
                pending.push(alias.clone());
            }
        }
    }
}

fn reads_any(line: &Line, names: &BTreeSet<String>) -> bool {
    names
        .iter()
        .any(|name| front::card_references(&line.text, name))
}

// Native and rebuilt DC sweeps have a fixed SPICE grid. Track both the
// guards that can change and the declarations they can replace. Carry
// that context into files only when their include is actually selected.
#[derive(Clone, Default)]
pub(super) struct AxisGuards {
    varying: BTreeSet<String>,
    conditional: BTreeSet<String>,
    defaults: BTreeMap<String, String>,
    axes: Vec<Line>,
    includes: Vec<zams_solve::SourceLine>,
    // Keep parent predicates available when a selected file adds a
    // declaration that can vary. Share the root across point replays.
    files: Vec<(Option<zams_solve::SourceLine>, std::sync::Arc<[Line]>)>,
}

impl AxisGuards {
    pub(super) fn new(
        lines: &[Line],
        mut varying: BTreeSet<String>,
        schedule: &[Line],
        lowered: &[Line],
    ) -> Result<Self> {
        let (defaults, spice_temp) = super::sweep::defaults_with_temperature(schedule)?;
        if varying.contains("temp") {
            varying.insert("temper".into());
            if spice_temp {
                varying.remove("temp");
            }
        }
        let mut state = Self {
            varying,
            defaults,
            ..Default::default()
        };
        let mut scope = super::sweep::ScopeDepth::default();
        for line in lowered {
            if scope.top_level(line) && axis(line)? {
                state.axes.push(line.clone());
            }
        }
        state.check(lines, None)?;
        Ok(state)
    }

    fn check(&mut self, lines: &[Line], site: Option<zams_solve::SourceLine>) -> Result<()> {
        let mut scope = super::sweep::ScopeDepth::default();
        let mut declarations = Vec::new();
        for line in lines {
            if !scope.top_level(line) {
                continue;
            }
            let cmd = split(&line.text).0;
            if line.is_include()
                || step_or_temp(line)
                || (line.spice
                    && matches!(
                        crate::cards::lowercase(cmd).as_ref(),
                        ".if" | ".elseif" | ".endif" | ".param"
                    ))
                || (!line.spice && super::is_parameters(&line.text))
                || temperature_binding(line)?.is_some()
            {
                declarations.push(line.clone());
            }
        }
        self.files.push((site, declarations.into()));
        let reject = |line: &Line| {
            format!(
                "{}: conditional SPICE axis depends on a native or rebuilt DC sweep",
                line.origin
            )
        };
        // A guarded assignment can itself control a later guard. Resolve
        // these dependencies to a fixed point regardless of card order.
        loop {
            self.varying.extend(self.conditional.iter().cloned());
            extend_aliases(&mut self.varying, &self.defaults);
            let before = (self.conditional.len(), self.includes.len());
            for (site, declarations) in &self.files {
                let inherited = site.as_ref().is_some_and(|at| self.includes.contains(at));
                let mut guards = Vec::new();
                for line in declarations.iter() {
                    let cmd = split(&line.text).0;
                    if line.spice {
                        match crate::cards::lowercase(cmd).as_ref() {
                            ".if" => {
                                guards.push(reads_any(line, &self.varying));
                                continue;
                            }
                            ".elseif" => {
                                if let Some(active) = guards.last_mut() {
                                    *active |= reads_any(line, &self.varying);
                                }
                                continue;
                            }
                            ".endif" => {
                                guards.pop();
                                continue;
                            }
                            _ => {}
                        }
                    }
                    if inherited || guards.contains(&true) {
                        if axis(line)? {
                            return Err(reject(line).into());
                        }
                        if line.is_include() && !self.includes.contains(&line.origin) {
                            self.includes.push(line.origin.clone());
                        }
                        self.conditional.extend(
                            super::sweep::top_defaults(std::slice::from_ref(line))?.into_keys(),
                        );
                    }
                }
            }
            if self.conditional.contains("temper") && !self.defaults.contains_key("temp") {
                self.conditional.insert("temp".into());
            }
            if (self.conditional.len(), self.includes.len()) == before {
                break;
            }
        }
        extend_aliases(&mut self.conditional, &self.defaults);
        if let Some(axis) = self
            .axes
            .iter()
            .find(|line| reads_any(line, &self.conditional))
        {
            return Err(reject(axis).into());
        }
        Ok(())
    }
}

// A native or rebuilt DC row reselects the circuit, including scalar
// temperatures. Only the axes belong to the already selected schedule.
pub(super) fn native_grid(guarded: Vec<Line>, selected: &[Line]) -> Result<Vec<Line>> {
    let mut scope = super::sweep::ScopeDepth::default();
    let mut lines = Vec::with_capacity(guarded.len());
    for line in guarded {
        if !scope.top_level(&line) || !axis(&line)? {
            lines.push(line);
        }
    }
    let mut scope = super::sweep::ScopeDepth::default();
    for line in selected {
        if scope.top_level(line) && axis(line)? {
            lines.push(line.clone());
        }
    }
    Ok(lines)
}

// The selector has to run before either language evaluates a bound.
// Paramset cells, just like expression-valued lists, can read a guarded
// declaration. Literal grids need no preliminary include expansion.
fn needs_defaults(lines: &[Line]) -> Result<bool> {
    for line in lines {
        if line.spice {
            if (step_or_temp(line) || split(&line.text).0.eq_ignore_ascii_case(".dc"))
                && front::parameterized_axis(&line.text)
            {
                return Ok(true);
            }
            continue;
        }
        let params = if let Some(args) = super::sweep::header(line) {
            fields(args)
                .and_then(|w| Params::read(&w))
                .map_err(|e| super::located(Some(&line.origin), e))?
        } else if let Some(params) = super::sweep::inline_dc(line)? {
            params
        } else {
            continue;
        };
        if params.0.iter().any(|(key, value)| match key.as_str() {
            "paramset" => true,
            "values" | "start" | "stop" | "step" | "lin" | "log" | "dec" | "oct" | "center"
            | "span" => value
                .split([',', ' ', '\t', '[', ']'])
                .any(|v| !v.is_empty() && super::number(v).is_err()),
            _ => false,
        }) {
            return Ok(true);
        }
    }
    Ok(false)
}

// Every direct analysis can replay guards per point, but can expose only
// one grid. Select it after binding the plot, alter or structural branch.
pub(super) fn direct<T>(
    lines: Vec<Line>,
    wanted: Option<&str>,
    cards: &mut crate::cards::Cards,
    compile: impl FnOnce(Vec<Line>, super::Lowering<'_>, &mut crate::cards::Cards) -> Result<T>,
) -> Result<T> {
    let mut groups = batch_groups(&lines, cards, Mode::Direct(wanted))?.into_iter();
    let Some(first) = groups.next() else {
        return compile(lines, super::Lowering::default(), cards);
    };
    // Two arms can keep the same SPICE sites while supplying different
    // bounds to the same sweep. Compare the resolved coordinates, since
    // unrelated defaults are allowed to vary across the SPICE corners.
    let varying_defaults = groups
        .as_slice()
        .iter()
        .any(|g| g.grid.defaults != first.grid.defaults);
    let first_grid = (varying_defaults && needs_defaults(&first.lines)?)
        .then(|| first.direct_grid(wanted, cards.source_mode()))
        .transpose()?;
    // A deferred DC sweep can supply a direct grid only when every
    // selected corner runs the same declaration.
    let dc = &first.included_dc;
    for group in groups {
        let other = &group.included_dc;
        if dc
            .iter()
            .map(|l| &l.origin)
            .ne(other.iter().map(|l| &l.origin))
        {
            let site = &dc.iter().chain(other).next().unwrap().origin;
            return Err(format!("{site}: conditional sweep requires batch analysis").into());
        }
        if first.grid.sites != group.grid.sites || first.grid.targets != group.grid.targets {
            let sites = &first.grid.sites;
            let other = &group.grid.sites;
            let site = sites
                .iter()
                .find(|s| !other.contains(s))
                .or_else(|| other.iter().find(|s| !sites.contains(s)))
                .or_else(|| sites.first())
                .ok_or("missing conditional sweep site")?;
            return Err(format!("{site}: conditional arms require different sweep axes").into());
        }
        if first.grid.defaults == group.grid.defaults {
            continue;
        }
        if let Some(grid) = &first_grid {
            let other = group.direct_grid(wanted, cards.source_mode())?;
            group.check_direct_steps(grid, &other)?;
            if grid.rows != other.rows {
                let site = &grid
                    .rows
                    .as_ref()
                    .or(other.rows.as_ref())
                    .ok_or("missing native sweep")?
                    .origin;
                return Err(
                    format!("{site}: conditional arms require different sweep axes").into(),
                );
            }
        }
    }
    let mut selected = native_grid(lines.clone(), &first.lines)?;
    if !dc.is_empty() {
        for line in &mut selected {
            line.inherit_include();
        }
        selected.extend_from_slice(dc);
    }
    compile(
        selected,
        super::Lowering::selected(&lines, Some(&first)),
        cards,
    )
}

fn axis_sites(lines: &[Line]) -> Result<Vec<zams_solve::SourceLine>> {
    let mut scope = super::sweep::ScopeDepth::default();
    let mut sites = Vec::new();
    for line in lines {
        if scope.top_level(line) && axis(line)? {
            sites.push(line.origin.clone());
        }
    }
    Ok(sites)
}

// These declarations are consumed before per-point replay. An inactive
// sweep must never be lowered as an unconditional one.
fn check_direct_sweep(lines: &[Line], wanted: &str) -> Result<()> {
    use super::sweep::{self, Blocks, Card};
    let line = &lines[0];
    let reject = || format!("{}: conditional sweep requires batch analysis", line.origin);
    if wanted == "dc"
        && ((line.spice && split(&line.text).0.eq_ignore_ascii_case(".dc"))
            || sweep::inline_dc(line)?.is_some())
    {
        return Err(reject().into());
    }
    // A native sweep applies only to its child analyses. As in sweep::take,
    // a block around DC operating points also supplies an OP request.
    if sweep::header(line).is_some() {
        let mut blocks = Blocks::default();
        for child in lines {
            match blocks.visit(child)? {
                Card::Analysis(kind) if kind == wanted || (wanted == "op" && kind == "dc") => {
                    return Err(reject().into());
                }
                Card::Close if blocks.depth() == 0 => break,
                _ => {}
            }
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
pub(super) enum Mode<'a> {
    Batch,
    Direct(Option<&'a str>),
}

// A deferred include can introduce several analyses. Select it before
// counting them, grouping adjacent points that chose the same cards.
pub(super) fn batch_groups(
    lines: &[Line],
    cards: &mut crate::cards::Cards,
    mode: Mode<'_>,
) -> Result<Vec<BatchGroup>> {
    if !lines
        .iter()
        .any(|line| line.spice && split(&line.text).0.eq_ignore_ascii_case(".if"))
    {
        return Ok(Vec::new());
    }
    let mut scope = super::sweep::ScopeDepth::default();
    let cells = super::front::top_masters(lines)?;
    let needs_defaults = needs_defaults(lines)?;
    let wanted = match mode {
        Mode::Direct(wanted) => super::sweep::requested(lines, wanted)?,
        Mode::Batch => None,
    };
    let bare: BTreeSet<_> = lines
        .iter()
        .filter_map(|line| {
            let (cmd, args) = split(&line.text);
            if !line.spice || !cmd.eq_ignore_ascii_case(".step") {
                return None;
            }
            front::step_header(args)
                .filter(|s| !s.explicit_param)
                .map(|s| s.name.to_ascii_lowercase())
        })
        .collect();
    let mut guards = super::parameters::Guards::default();
    let mut guarded = lines
        .iter()
        .filter_map(Line::cli_override)
        .any(|(flag, name)| flag == "--set" && (name == "temp" || bare.contains(name)));
    for (i, line) in lines.iter().enumerate() {
        if !scope.top_level(line) || !guards.guarded(line) {
            continue;
        }
        let cmd = split(&line.text).0;
        if let Some(kind) = wanted {
            check_direct_sweep(&lines[i..], kind)?;
        }
        let parameter = if line.spice {
            cmd.eq_ignore_ascii_case(".param")
        } else {
            super::is_parameters(&line.text)
        };
        let scheduled = matches!(mode, Mode::Batch)
            && if line.spice {
                crate::cards::Directive::line(&line.text).scheduled()
            } else {
                super::sweep::header(line).is_some()
                    || super::alter::analysis(line, &cells).is_some()
            };
        guarded |= step_or_temp(line)
            || line.is_include()
            || scheduled
            || (!bare.is_empty()
                && (parameter || bare.contains(&line.name().to_ascii_lowercase())))
            || (needs_defaults
                && (parameter
                    || temperature_binding(line)?.is_some()
                    || nominal_temperature(line)?.is_some()));
    }
    if !guarded {
        return Ok(Vec::new());
    }
    let layout = Hierarchy {
        lines: batch_lines(lines, 0)?,
        cards: lines.to_vec(),
        campaign: cards.preloaded.campaign.clone(),
        batch: true,
        ..Default::default()
    };
    let mut guards = super::parameters::Guards::default();
    let common = lines
        .iter()
        .filter(|l| !guards.guarded(l))
        .cloned()
        .collect();
    let mut initial = BatchGroup::new(common, Vec::new(), Vec::new())?;
    // A guarded declaration can supply an operand of a common axis. Do
    // not open speculative includes for grids made entirely of literals.
    if needs_defaults
        && initial.lines.iter().any(|line| {
            initial.grid.sites.contains(&line.origin) && front::parameterized_axis(&line.text)
        })
    {
        // Literal steps already have their operands. Other pending
        // axes defer only the guards that need their coordinates.
        let literals = initial
            .lines
            .iter()
            .filter(|line| step_or_temp(line) && !front::parameterized_axis(&line.text))
            .map(|line| line.origin.clone())
            .collect::<Vec<_>>();
        let empty = super::sweep::inner_grid(&[], &BTreeMap::new(), None, true)?;
        front::select_spectre(
            &layout,
            &empty,
            &literals,
            &initial.grid.sets,
            |_| Ok(Some(0)),
            &mut cards.inputs,
            |_, _, markers, replay| {
                let mut selected = Vec::new();
                for marker in markers {
                    let (cmd, args) = split(&marker.text);
                    if cmd == ".spectre_card" {
                        selected.push(replay.card(args.parse()?)?.clone());
                    }
                }
                initial.grid.defaults = super::sweep::top_defaults(&selected)?;
                Ok(())
            },
        )?;
    }

    // Each run owns a position in the schedule. A grid extension splits
    // that position into child runs, even when many non-adjacent positions
    // share one replay of the extended grid.
    initial.runs.push((0, None));
    let mut children = vec![Vec::new()];
    let mut groups = vec![initial];
    let mut pending = vec![(0, Vec::new())];
    while let Some((id, mut previous)) = pending.pop() {
        let parents = std::mem::take(&mut groups[id].runs);
        let base = &groups[id];
        let key = &base.grid;
        let grid = base.steps()?;
        let count = grid.shape.point_count();
        crate::limits::points("Spectre sweep", count)?;
        previous.push(key.targets.clone());
        // All parents were selected on the same grid. Project once per
        // point, including when a new axis precedes the original axes.
        let mut owner = BTreeMap::new();
        for (run, selection) in &parents {
            if let Some(selection) = selection {
                owner.extend(selection.points.iter().map(|&i| (i, *run)));
            }
        }
        // Include indices belong to this replay. Intern the selections
        // locally so equal IDs from another expansion can never alias.
        let mut cache = BTreeMap::new();
        let mut selected = Vec::<BatchGroup>::new();
        let mut runs = BTreeMap::<usize, Vec<(usize, Vec<usize>)>>::new();
        front::select_spectre(
            &layout,
            &grid,
            &key.sites,
            &key.sets,
            |i| match &parents[0].1 {
                None => Ok(Some(parents[0].0)),
                Some(selection) => Ok(owner
                    .get(&selection.project(i, &grid.shape, None)?)
                    .copied()),
            },
            &mut cards.inputs,
            |parent, i, markers, replay| {
                let mut ids = Vec::new();
                for marker in markers {
                    let (cmd, args) = split(&marker.text);
                    if matches!(cmd, ".spectre_card" | ".spectre_axis" | ".spectre_guard") {
                        ids.push((args.parse::<usize>()?, cmd == ".spectre_guard"));
                    }
                }
                let index = if let Some(&index) = cache.get(&ids) {
                    index
                } else {
                    let mut active = Vec::new();
                    let mut guards = Vec::new();
                    let mut dc_sites = Vec::new();
                    for &(id, guard) in &ids {
                        let line = replay.card(id)?;
                        if let Some(kind) = wanted.filter(|_| id >= lines.len()) {
                            if matches!(mode, Mode::Direct(Some("dc")))
                                && line.spice
                                && split(&line.text).0.eq_ignore_ascii_case(".dc")
                            {
                                dc_sites.push(active.len());
                            } else {
                                check_direct_sweep(&replay.included[id - lines.len()..], kind)?;
                            }
                        }
                        let dest = if guard { &mut guards } else { &mut active };
                        dest.push(line.clone());
                    }
                    // A later declaration can identify an R-prefixed source.
                    let mut included_dc = Vec::new();
                    for site in dc_sites {
                        if !super::sweep::is_rebuilt_dc(&active, site) {
                            check_direct_sweep(&active[site..], "dc")?;
                        }
                        included_dc.push(active[site].clone());
                    }
                    let group = BatchGroup::new(active, guards, included_dc)?;
                    key.check_bounds(&group.grid, &group.lines)?;
                    // Replay discards provisional device and analysis choices.
                    // Intern by grid until those choices become final.
                    let reselect =
                        group.grid.sites != key.sites || group.grid.targets != key.targets;
                    let index = selected
                        .iter()
                        .position(|g| reselect && g.grid == group.grid)
                        .unwrap_or_else(|| {
                            selected.push(group);
                            selected.len() - 1
                        });
                    cache.insert(ids, index);
                    index
                };
                let runs = runs.entry(parent).or_default();
                if let Some((_, points)) = runs.last_mut().filter(|(last, _)| *last == index) {
                    points.push(i);
                } else {
                    runs.push((index, vec![i]));
                }
                Ok(())
            },
        )?;
        let axes: std::sync::Arc<[_]> = grid
            .shape
            .axes()
            .iter()
            .zip(&key.sites)
            .map(|((name, values), site)| (name.clone(), values.len(), site.clone()))
            .collect();
        for (parent, runs) in runs {
            for (index, points) in runs {
                let selection = (points.len() != count).then(|| super::BatchSelection {
                    axes: axes.clone(),
                    points: points.into(),
                });
                let run = children.len();
                children[parent].push(run);
                children.push(Vec::new());
                selected[index].runs.push((run, selection));
            }
        }
        let start = groups.len();
        for (index, group) in selected.iter().enumerate().rev() {
            let next = &group.grid;
            if next.sites == key.sites && next.targets == key.targets {
                continue;
            }
            if let Some(site) = key.sites.iter().find(|site| !next.sites.contains(site)) {
                return Err(format!("{site}: cyclic conditional sweep axis").into());
            }
            let extend = next.sites.len() > key.sites.len();
            if !extend && previous.contains(&next.targets) {
                return Err(format!("{}: cyclic conditional sweep target", key.sites[0]).into());
            }
            let history = if extend { Vec::new() } else { previous.clone() };
            pending.push((start + index, history));
        }
        groups.extend(selected);
    }
    groups.retain(|group| !group.runs.is_empty());
    // Restore depth-first run order independently of replay order.
    let mut order = vec![0; children.len()];
    let mut stack = vec![0];
    let mut ordinal = 0;
    while let Some(run) = stack.pop() {
        if children[run].is_empty() {
            order[run] = ordinal;
            ordinal += 1;
        } else {
            stack.extend(children[run].iter().rev().copied());
        }
    }
    for group in &mut groups {
        for (run, _) in &mut group.runs {
            *run = order[*run];
        }
        group.runs.sort_by_key(|r| r.0);
    }
    groups.sort_by_key(|group| group.runs[0].0);
    Ok(groups)
}

#[derive(Default)]
pub(crate) struct Hierarchy {
    pub(crate) network: Option<std::sync::Arc<crate::rc::Network>>,
    batch: bool,
    pub(super) fixed_axes: bool,
    pub(super) device_steps: BTreeMap<String, String>,
    pub(super) axis_guards: Option<Box<AxisGuards>>,
    pub(crate) warnings: Option<std::sync::Arc<std::sync::Mutex<BTreeSet<String>>>>,
    pub(super) campaign: Option<std::sync::Arc<crate::cards::CampaignSources>>,
    pub(crate) swaps: Option<front::views::Swaps>,
    pub(crate) deferred_views: Option<Box<front::views::Config>>,
    pub(crate) lines: Vec<SpiceLine>,
    pub(super) behavior_names: BTreeMap<String, String>,
    cards: Vec<Line>,
    include_scopes: Option<Box<Declarations>>,
    sources: front::Sources,
}

impl Hierarchy {
    // The translated hierarchy holds .spectre_card indices in place of
    // step cards. Recover the target from the original top-level cards.
    pub(crate) fn selects_temp_parameter(&self) -> bool {
        let mut scope = super::sweep::ScopeDepth::default();
        self.cards.iter().any(|line| {
            let (cmd, args) = split(&line.text);
            scope.top_level(line)
                && line.spice
                && cmd.eq_ignore_ascii_case(".step")
                && front::step_header(args).is_some_and(|step| step.selects_temp_parameter())
        })
    }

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
        let hierarchy = Self::translate(lines, selected, 0, |index, master| {
            declarations.cell(index, master)
        })?;
        Ok(Self {
            lines: hierarchy,
            include_scopes: lines
                .iter()
                .any(Line::is_include)
                .then(|| Box::new(declarations)),
            cards: if selected.is_none() {
                lines.to_vec()
            } else {
                Vec::new()
            },
            ..Default::default()
        })
    }

    fn translate(
        lines: &[Line],
        selected: Option<&BTreeSet<usize>>,
        offset: usize,
        cell: impl Fn(usize, &str) -> bool,
    ) -> Result<Vec<SpiceLine>> {
        let mut guards = super::parameters::Guards::default();
        let check_selected = selected.is_none()
            && lines.iter().any(|line| {
                guards.guarded(line) && !line.spice && super::is_parameters(&line.text)
            });
        let mut hierarchy = Vec::new();
        let mut scope = super::sweep::ScopeDepth::default();
        for (local, line) in lines.iter().enumerate() {
            let index = offset + local;
            let (cmd, args) = split(&line.text);
            let root = scope.top_level(line);
            // Only the root aliases temper to temp. A local option binds
            // both temper and the device ambient, including when replaying
            // just the devices omitted from the native deck.
            if !root || selected.is_none() {
                if let Some(temp) = super::sweep::operating_temperature(line)? {
                    hierarchy.push(SpiceLine {
                        text: format!(".option temp={temp}"),
                        source: Some(line.origin.clone()),
                    });
                }
            }
            if selected.is_none() {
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
                } else if (selected.is_some()
                    && cmd.eq_ignore_ascii_case(".model")
                    && front::resistor_model(args))
                    || (selected.is_none()
                        && (scoped_spice_card(&line.text)
                            || crate::cards::commercial::hierarchy_option(cmd, args)))
                    || [
                        ".subckt", ".ends", ".param", ".func", ".if", ".elseif", ".else", ".endif",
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
        Ok(hierarchy)
    }
}

// Each expansion keeps the cards from selected files after the immutable
// layout's indices. Other instances can reuse their syntax in this expansion.
pub(crate) struct Replay<'a> {
    // The selected root knows whether a temper coordinate is physical.
    pub(crate) swept_temperature: Option<f64>,
    layout: &'a Hierarchy,
    axis_guards: Option<Box<AxisGuards>>,
    included: Vec<Line>,
    // A selected include can introduce private cells and further guarded
    // includes. Keep the declaration table and enclosing directive by offset.
    scopes: BTreeMap<usize, (Declarations, usize)>,
}

impl<'a> Replay<'a> {
    pub(crate) fn new(layout: &'a Hierarchy) -> Self {
        Self {
            layout,
            swept_temperature: None,
            axis_guards: None,
            included: Vec::new(),
            scopes: BTreeMap::new(),
        }
    }

    pub(crate) fn include(
        &mut self,
        index: usize,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Vec<SpiceLine>> {
        let directive = self.card(index)?;
        let lines =
            super::input::selected_include(directive, inputs, self.layout.campaign.as_deref())?;
        // The reader already locates include errors. Add the caller's
        // location only for errors translating the selected cards.
        let origin = directive.origin.clone();
        self.translate_include(index, lines, inputs)
            .map_err(|e| super::located(Some(&origin), e))
    }

    fn translate_include(
        &mut self,
        index: usize,
        mut lines: Vec<Line>,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Vec<SpiceLine>> {
        if self.layout.batch {
            let cards = batch_lines(&lines, self.layout.cards.len() + self.included.len())?;
            self.included.extend(lines);
            return Ok(cards);
        }
        if let Some(initial) = &self.layout.axis_guards {
            let at = self.card(index)?.origin.clone();
            let state = self.axis_guards.get_or_insert_with(|| initial.clone());
            state.check(&lines, Some(at))?;
        }
        // native_grid already installed each selected axis once. The
        // deferred file still supplies devices and scalar temperatures.
        if self.layout.fixed_axes {
            lines = native_grid(lines, &[])?;
        }
        let root = self
            .layout
            .include_scopes
            .as_ref()
            .ok_or("missing include scope")?;
        super::lower_spice(&mut lines, inputs)?;
        // A nested include is top-level only if every enclosing directive
        // is. Never bind a same-named local device in a subcircuit.
        let mut site = index;
        let mut top = true;
        while let Some((&start, (table, parent))) = self.scopes.range(..=site).next_back() {
            top &= table.top_level(site - start);
            site = *parent;
        }
        top &= root.top_level(site);
        if top && !self.layout.device_steps.is_empty() {
            super::sweep::bind_devices(
                &mut lines,
                &self.layout.device_steps,
                self.layout.sources.mode,
            )?;
        }
        let mut scope = super::sweep::ScopeDepth::default();
        for line in &mut lines {
            let at_root = top && scope.top_level(line);
            let replacement = if line.spice {
                self.layout.sources.lower(&line.text, at_root)
            } else {
                super::front::normalize_pins(&line.text)
            };
            if let Some(text) = replacement.map_err(|e| super::located(Some(&line.origin), e))? {
                line.text = text;
            }
        }
        let offset = self.layout.cards.len() + self.included.len();
        let declarations = super::structural::declarations(&lines)?;
        let hierarchy = Hierarchy::translate(&lines, None, offset, |local, master| {
            // Resolve forward declarations in this file first. A local model
            // also shadows a cell from an enclosing file.
            let mut table = &declarations;
            let mut position = local;
            let mut parent = index;
            loop {
                if let Some(cell) = table.cell_binding(position, master) {
                    return cell;
                }
                let Some((&start, (outer, site))) = self.scopes.range(..=parent).next_back() else {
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
        self.included.extend(lines);
        Ok(hierarchy)
    }

    // Both languages lower parameter cards to .param. Consult the winning
    // declaration, including overrides from a selected include.
    pub(crate) fn spice_parameter(&self, origin: &zams_solve::SourceLine) -> bool {
        self.layout
            .cards
            .iter()
            .chain(&self.included)
            .any(|line| line.spice && &line.origin == origin)
    }

    pub(crate) fn axis_name(&self, index: usize) -> Result<String> {
        let line = self.card(index)?;
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".temp") {
            return Ok("temp".into());
        }
        front::step_name(args)
            .map(str::to_ascii_lowercase)
            .ok_or_else(|| format!("{}: missing .step target", line.origin).into())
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

    // Bind scalar calls in the instance scope after lexical and sweep binding.
    pub(crate) fn bind_card(
        &self,
        index: usize,
        env: &impl front::ParameterLookup,
        path: &str,
        functions: Option<&front::Functions>,
    ) -> Result<String> {
        let line = self.card(index)?;
        let mut marker = format!(".spectre_card {index}");
        let name = line.name();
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
        if line.spice {
            // The SPICE selector sees only the marker. Expand the actual
            // device in the same function scope as its selected guards.
            if let Some(functions) = functions {
                let mut card = SpiceLine {
                    text: line.text.clone(),
                    source: Some(line.origin.clone()),
                };
                functions.line(&mut card)?;
                if card.text != line.text {
                    return Ok(format!("{marker} {}", card.text));
                }
            }
        } else {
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
            // The ordinary expression parser evaluates conditional arms and
            // logical operands lazily. Extracting a call here would evaluate
            // it before its guard, including in live behavioral expressions.
            if line.text.contains('?')
                || line.text.contains("&&")
                || line.text.contains("||")
                || front::function_sites(&line.text)
                    .any(|(name, _)| name.eq_ignore_ascii_case("if"))
            {
                return Ok(marker);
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
            let name = line.name().to_ascii_lowercase();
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
            replay: None,
            directory: dir.into(),
        })
    }

    pub(super) fn top_defaults(&self) -> Result<BTreeMap<String, String>> {
        super::sweep::top_defaults(&self.hierarchy.cards)
    }

    pub(crate) fn sample(
        &self,
        coordinates: BTreeMap<String, f64>,
        key: DrawKey,
        trial: Option<&Trial>,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Template> {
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
            // A rewritten operand consumes its coordinate below.
            if self.hierarchy.device_steps.contains_key(name) {
                continue;
            }
            if let Some(value) = coordinates.remove(name) {
                lines.push(Line::directive(
                    format!(".step {name} list {value:e}"),
                    origin()?,
                ));
            }
        }
        for (axis, operand) in &self.hierarchy.device_steps {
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
        let temperature = replay.swept_temperature;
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
    fn conditional_grid_mismatch_locates_the_changed_or_missing_axis() -> Result<()> {
        let site = zams_solve::SourceLine {
            file: Path::new("sweep.inc").into(),
            line: 9,
        };
        let selection = super::super::BatchSelection {
            axes: [("x".into(), 2, site.clone())].into(),
            points: [0].into(),
        };
        for lines in [
            vec![],
            vec![Line::directive(".step param x list 1".into(), site.clone())],
        ] {
            let grid = super::super::sweep::inner_grid(&lines, &BTreeMap::new(), None, true)?;
            let error = selection.contains(0, &grid.shape, None).unwrap_err();
            assert_eq!(
                error.to_string(),
                "sweep.inc:9: conditional analysis grid mismatch"
            );
        }
        Ok(())
    }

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
