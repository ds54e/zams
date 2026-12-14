//! Materialize lexical Spectre environments before the ordinary declaration pass.
//! Keep a section's expansion in a single slot, including nested includes and
//! empty sections. Replacing that slot preserves the order of unrelated cards.
use super::{
    fields,
    front::{device_header, top_masters, DeviceHeader, Params},
    input::{Flat, Line, Section},
    located, split,
    sweep::ScopeDepth,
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
    fn origin(&self) -> &SourceLine {
        self.section
            .as_ref()
            .map_or_else(|| &self.lines[0].origin, |s| &s.origin)
    }
}

fn chunks(flat: Flat) -> Vec<Chunk> {
    let mut chunks = Vec::new();
    let mut lines = flat.lines.into_iter();
    let mut index = 0;
    for section in flat.sections {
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
    chunks
}

fn statement(line: &Line) -> (&str, &str) {
    let (name, tail) = split(&line.text);
    if line.spice || matches!(name, "model" | "subckt" | "ends" | "parameters" | "global") {
        return ("", "");
    }
    let (kind, args) = split(tail);
    if matches!(kind, "alter" | "altergroup") {
        return (kind, args);
    }
    if kind == "altergroup{" {
        return ("altergroup", &tail["altergroup".len()..]);
    }
    let arg = tail.split(|c: char| c.is_whitespace() || c == '=').next();
    if (name == "alter" && matches!(arg, Some("param" | "dev" | "mod" | "value")))
        || (name == "altergroup" && tail.starts_with('{'))
        || name == "altergroup{"
    {
        let kind = name.trim_end_matches('{');
        return (kind, line.text[kind.len()..].trim());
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
fn analysis(line: &Line, cells: &BTreeSet<String>) -> Option<&'static str> {
    let kind = if line.spice {
        split(&line.text).0.strip_prefix('.')?
    } else {
        let words = fields(&line.text).ok()?;
        if device_header(&words, cells).is_some() {
            return None;
        }
        match words.as_slice() {
            ["parameters" | "model" | "subckt" | "ends" | "global", ..] => return None,
            [_, pins, "tf", ..] if pins.starts_with('(') => "tf",
            [_, "tf", rest @ ..] if Params::read(rest).is_ok() => "tf",
            words if let Some(i) = super::front::frequency_analysis(words) => words[i],
            w if let Some(i) = super::dcmatch::keyword(w) => w[i],
            [_, "envlp", ..] => return Some("envlp"),
            [_, kind @ ("dc" | "op" | "tran" | "hb" | "pac" | "sens"), ..] => kind,
            _ => return None,
        }
    };
    if kind.eq_ignore_ascii_case("op") {
        return Some("dc");
    }
    [
        "dc", "dcmatch", "acmatch", "hbmatch", "tran", "ac", "sp", "stb", "tf", "xf", "pz", "hb",
        "noise", "pac", "hbac", "hbxf", "hbnoise", "pnoise", "qpac", "qpxf", "sens",
    ]
    .into_iter()
    .find(|k| {
        if line.spice {
            kind.eq_ignore_ascii_case(k)
        } else {
            kind == *k
        }
    })
}

fn is_four(line: &Line) -> bool {
    line.spice && split(&line.text).0.eq_ignore_ascii_case(".four")
}

#[derive(Default)]
struct EpochScope {
    depth: ScopeDepth,
    in_sweep: bool,
    cells: BTreeSet<String>,
}

impl EpochScope {
    fn take_analysis(&mut self, line: &Line) -> bool {
        let top = self.depth.top_level(line);
        let sweep = self.in_sweep
            || (top
                && !line.spice
                && split(split(&line.text).1).0 == "sweep"
                && line.text.ends_with('{'));
        self.in_sweep = sweep && !self.depth.is_top();
        sweep || (top && (is_four(line) || analysis(line, &self.cells).is_some()))
    }
}

pub(super) fn epochs(
    flat: Flat,
    wanted: Option<&str>,
    only: Option<usize>,
    mut compile: impl FnMut(usize, Vec<Line>, &[Line]) -> Result<()>,
) -> Result<()> {
    let structural = !flat.conditions.path.is_empty();
    let mut state = Vec::new();
    let mut steps = vec![Step::default()];
    let mut group = None::<SourceLine>;
    let mut scope = EpochScope {
        cells: top_masters(&flat.lines)?,
        ..Default::default()
    };
    if structural {
        let mut depth = ScopeDepth::default();
        for line in &flat.lines {
            // SPICE grid coordinates are bound after structural selection.
            // Only native sweep rows are available when replaying an epoch.
            if depth.top_level(line)
                && line.spice
                && split(&line.text).0.eq_ignore_ascii_case(".step")
            {
                return Err(format!(
                    "{}: .step with structural if and alter is unsupported, use Spectre sweep",
                    line.origin
                )
                .into());
            }
        }
    }
    for mut chunk in chunks(flat) {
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
        if chunk.section.is_some() {
            if let Some(line) = chunk.lines.iter().find(|l| is_alter(l)) {
                return Err(format!("{}: alter inside a selected section", line.origin).into());
            }
            if group.is_some() {
                steps.last_mut().unwrap().changes.push(chunk);
            } else if steps.len() == 1 || scope.in_sweep {
                if !scope.depth.is_top() {
                    chunk.section = None;
                }
                let (analyses, declarations) = chunk
                    .lines
                    .into_iter()
                    .partition::<Vec<_>, _>(|line| scope.take_analysis(line));
                steps.last_mut().unwrap().analyses.extend(analyses);
                chunk.lines = declarations;
                if steps.len() == 1 {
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
                    format!("{}: section switch requires an altergroup", chunk.origin()).into(),
                );
            }
            continue;
        }
        let line = &chunk.lines[0];
        let (kind, args) = statement(line);
        if matches!(kind, "alter" | "altergroup") {
            if group.is_some() || !scope.depth.is_top() {
                return Err(
                    format!("{}: nested Spectre {kind} requires top level", line.origin).into(),
                );
            }
            let mut step = Step::default();
            if kind == "altergroup" {
                if args != "{" {
                    return Err(format!("{}: expected altergroup {{", line.origin).into());
                }
                group = Some(line.origin.clone());
            } else {
                step.changes.push(chunk);
            }
            steps.push(step);
        } else if let Some(open) = &group {
            let step = steps.last_mut().unwrap();
            if !line.spice && line.text == "}" {
                if step.changes.is_empty() {
                    return Err(format!("{open}: empty Spectre altergroup").into());
                }
                group = None;
            } else {
                step.changes.push(chunk);
            }
        } else if scope.take_analysis(line) {
            steps.last_mut().unwrap().analyses.append(&mut chunk.lines);
        } else if steps.len() == 1 {
            state.push(chunk);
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
        .any(|line| !is_four(line));
    let base_analyses = steps[0].analyses.clone();
    // Keep parameter and options overlays for structural re-selection. Copying
    // the entire environment would leak defaults from the original branch.
    let mut overrides = Vec::new();
    for (index, step) in steps.into_iter().enumerate() {
        // When replaying a structural branch, later overlays belong to
        // other epochs and can refer to different declarations.
        if only.is_some_and(|target| index > target) {
            break;
        }
        for change in step.changes {
            if change.section.is_some() {
                if structural {
                    return Err(format!(
                        "{}: section changes with structural if and alter are unsupported",
                        change.origin()
                    )
                    .into());
                }
                replace_section(&mut state, &mut slots, change)?;
            } else {
                let line = &change.lines[0];
                apply(&mut state, line, &scope.cells, &mut overrides)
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
        if scheduled
            && !reselect
            && !analyses.iter().any(|l| {
                wanted.is_none_or(|w| {
                    let kind = analysis(l, &scope.cells);
                    kind == Some(w) || (w == "envlp" && kind == Some("hb"))
                })
            })
        {
            continue;
        }
        let lines = state
            .iter()
            .flat_map(|c| &c.lines)
            .cloned()
            .chain(analyses)
            .collect();
        compile(index, lines, &overrides)?;
    }
    Ok(())
}

fn model_type(kind: &str, params: &[&str]) -> Result<String> {
    if kind != "osdi" {
        return Ok(kind.to_ascii_lowercase());
    }
    let params = Params::read(params)?;
    let descriptor = params
        .0
        .get("model")
        .or_else(|| params.0.get("module"))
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
    let section = new.section.as_ref().unwrap();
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

fn top_lines(state: &mut [Chunk]) -> impl Iterator<Item = &mut Line> {
    let mut depth = ScopeDepth::default();
    state
        .iter_mut()
        .flat_map(|c| &mut c.lines)
        .filter(move |l| depth.top_level(l))
}

enum Target<'a> {
    Model(&'a str, Option<&'a [&'a str]>),
    Device(&'a str, Option<DeviceHeader<'a, 'a>>),
}

fn update(
    state: &mut [Chunk],
    target: Target<'_>,
    cells: &BTreeSet<String>,
    mut patch: Params,
    at: &Line,
) -> Result<()> {
    let name = match target {
        Target::Model(n, _) | Target::Device(n, _) => n,
    };
    // Resolve named line models too. Other devices and subcircuits can
    // legitimately have independent parameters named rs and rskin.
    let mut line_models = BTreeSet::new();
    if matches!(target, Target::Device(..))
        && ["rs", "gd", "rskin", "gdloss"]
            .iter()
            .any(|k| patch.contains(k))
    {
        for line in top_lines(state) {
            let (cmd, args) = split(&line.text);
            if !line.spice && cmd == "model" {
                if let [model, "mtline", ..] = fields(args)?.as_slice() {
                    line_models.insert(model.to_ascii_lowercase());
                }
            }
        }
    }
    for line in top_lines(state) {
        let (first, rest) = split(&line.text);
        let candidate = match target {
            Target::Model(..) if line.spice => {
                first.eq_ignore_ascii_case(".model") && split(rest).0.eq_ignore_ascii_case(name)
            }
            Target::Model(..) => first == "model" && split(rest).0 == name,
            Target::Device(..) => !line.spice && first.split('(').next() == Some(name),
        };
        if !candidate {
            continue;
        }
        let words = fields(&line.text)?;
        let (prefix, args, osdi, mtline) = match &target {
            Target::Model(_, replacement) => {
                let [a, b, c, args @ ..] = words.as_slice() else {
                    continue;
                };
                if let Some(header) = replacement {
                    if model_type(c, args)? != model_type(header[2], &header[3..])? {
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
                let Some(header) = device_header(&words, cells) else {
                    continue;
                };
                if replacement
                    .as_ref()
                    .is_some_and(|new| new.master != header.master || new.pins != header.pins)
                {
                    return Err(format!("alter changes topology or model type of {name}").into());
                }
                let mtline = header.master == "mtline"
                    || line_models.contains(&header.master.to_ascii_lowercase());
                (header.grouped(name), header.args, false, mtline)
            }
        };
        let mut params = Params::read(args)?;
        if mtline {
            super::mtline::normalize_losses(&mut params.0)?;
            super::mtline::normalize_losses(&mut patch.0)?;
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
        line.text = format!("{prefix} {}", params.assignments());
        if !inherited_file {
            line.origin = at.origin.clone();
        }
        return Ok(());
    }
    Err(format!("unknown top-level alter target {name}").into())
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
            if line.spice {
                let (cmd, _) = split(&line.text);
                if !cmd.eq_ignore_ascii_case(".param") && !cmd.eq_ignore_ascii_case(".params") {
                    continue;
                }
            } else if !super::is_parameters(&line.text) {
                continue;
            }
            let words = fields(&line.text)?;
            let args = if line.spice {
                (&words[1..]).into()
            } else {
                super::parameter_fields(&words[1..])?
            };
            if args.windows(2).any(|w| {
                w[1] == "=" && (w[0] == name || (line.spice && w[0].eq_ignore_ascii_case(name)))
            }) {
                slot = Some((i, j));
            }
        }
    }
    let card = Line {
        text: format!("parameters {name}={value}"),
        ..at.clone()
    };
    overrides.push(card.clone());
    if let Some((i, j)) = slot {
        state[i].lines.insert(j + 1, card);
    } else if must_exist {
        return Err(format!("unknown top-level alter parameter {name}").into());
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
) -> Result<()> {
    if line.spice {
        return Err("expected a Spectre declaration in altergroup".into());
    }
    let (kind, tail) = statement(line);
    let mut card = line.clone();
    if kind == "alter" {
        let mut p = Params::read(&fields(tail)?)?;
        let key = p.raw("param")?;
        let value = p.raw("value")?;
        let target =
            p.0.remove("dev")
                .map(|n| (false, n))
                .or_else(|| p.0.remove("mod").map(|n| (true, n)));
        p.finish()?;
        if let Some((model, name)) = target {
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
            );
        }
        if key == "temp" {
            card.text = format!("alterOptions options temp={value}");
        } else {
            return parameter(state, &key, &value, line, true, overrides);
        }
    } else {
        let words = fields(&line.text)?;
        match words.as_slice() {
            ["parameters", args @ ..] if !args.is_empty() => {
                let args = super::parameter_fields(args)?;
                if args.is_empty() {
                    return Err("empty parameters in altergroup".into());
                }
                let values = Params::read(&args)?;
                for pair in args.windows(2).filter(|w| w[1] == "=") {
                    let name = pair[0];
                    let value = values
                        .0
                        .get(&name.to_ascii_lowercase())
                        .ok_or_else(|| format!("invalid parameter assignment at {name}"))?;
                    parameter(state, name, value, line, false, overrides)?;
                }
                return Ok(());
            }
            ["model", name, _, args @ ..] => {
                return update(
                    state,
                    Target::Model(name, Some(&words)),
                    cells,
                    Params::read(args)?,
                    line,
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
                );
            }
            [_, "options", args @ ..] => {
                Params::read(args)?;
            }
            ["options", args @ ..] => {
                Params::read(args)?;
                card.text = format!("alterOptions {}", line.text);
            }
            _ => return Err("altergroup cannot redefine subckts, topology or analyses".into()),
        }
    }
    // Only options reach here. top_defaults extracts their operating
    // temperature when replaying the structural predicates.
    overrides.push(card.clone());
    state.push(Chunk::card(card));
    Ok(())
}
