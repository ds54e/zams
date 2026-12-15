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

pub(super) fn parameters(fields: &[&str]) -> Result<String> {
    Ok(format!(".param {}", Params::read(fields)?.render(false)?))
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

// Lower the entire L card in the lexical instance. The native reader
// scales both L and IC for a trailing m=, whereas a local SPICE m=
// divides L and leaves the declared aggregate branch current intact.
pub(super) fn spice_inductor(line: &Line) -> bool {
    line.spice && line.text.starts_with(['l', 'L']) && line.text.contains('=')
}

pub(super) fn needs_binding(line: &Line) -> bool {
    spice_inductor(line) || (!line.spice && binary_calls(&line.text).next().is_some())
}

pub(crate) struct Layout {
    pub(crate) conditional: bool,
    hierarchy: Hierarchy,
    source_steps: BTreeSet<String>,
    pub(super) replay: Option<Box<super::structural::Replay>>,
    directory: PathBuf,
    use_waveform: bool,
}

pub(crate) struct Hierarchy {
    pub(crate) lines: Vec<SpiceLine>,
    cards: Vec<Line>,
    sources: front::Sources,
}

impl Hierarchy {
    // Keep the same calls, parameters and ports for sampling and for SPICE
    // devices stamped by the CLI. Sampling replays the other cards by index.
    pub(super) fn new(lines: &[Line], selected: Option<&BTreeSet<usize>>) -> Result<Self> {
        let declarations = Declarations::collect(lines, true)?;
        let mut guards = super::parameters::Guards::default();
        let check_selected = selected.is_none()
            && lines.iter().any(|line| {
                guards.guarded(line) && !line.spice && super::is_parameters(&line.text)
            });
        let mut hierarchy = Vec::new();
        for (index, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            // Options are otherwise opaque markers until after the draws.
            // Bind their temperature expression alongside the sampled parameters.
            if selected.is_none() {
                if let Some(temp) = super::sweep::operating_temperature(line)? {
                    hierarchy.push(SpiceLine {
                        text: format!(".param temper={temp}"),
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
            let text = if line.spice {
                if cmd.starts_with(['x', 'X']) {
                    format!("x{}", line.text)
                } else if (selected.is_none() && spice_inductor(line))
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
                        let i = tail
                            .windows(2)
                            .position(|w| w[1] == "=")
                            .unwrap_or(tail.len());
                        format!(
                            ".subckt {name} {} {}",
                            tail[..i].join(" "),
                            Params::read(&tail[i..])?.render(false)?
                        )
                    }
                    [name, tail @ ..] if !matches!(*name, "global" | "model") => {
                        // Group positional calls just as in ordinary device lowering.
                        // Preserve the pin spelling when replaying the specialized cell.
                        match super::front::instance_parts(tail) {
                            Some((pins, master, rest)) if declarations.cell(index, master) => {
                                let group = match pins {
                                    [group] if group.starts_with('(') => group.to_string(),
                                    _ => format!("({})", pins.join(" ")),
                                };
                                // Keep the original card in case a selected local
                                // model shadows this cell for just this instance.
                                format!(
                                    "x{name} .spectre_call {index} {group} {master} {}",
                                    Params::read(rest)?.render(false)?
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
        Ok(Self {
            lines: hierarchy,
            sources: Default::default(),
            cards: if selected.is_none() {
                lines.to_vec()
            } else {
                Vec::new()
            },
        })
    }

    fn card(&self, index: usize) -> Result<&Line> {
        self.cards
            .get(index)
            .ok_or_else(|| format!("invalid Spectre card index {index}").into())
    }

    pub(crate) fn model_name(&self, index: usize) -> Option<&str> {
        super::front::model_name(self.cards.get(index)?)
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
        if self.sources.samples(path, name) {
            if line.spice {
                if let Some(text) = self.sources.lower_sampled(&line.text)? {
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
            let mut last = 0;
            for range in binary_calls(&line.text) {
                if last == 0 {
                    marker.push(' ');
                }
                marker.push_str(&line.text[last..range.start]);
                last = range.end;
                let expr = super::front::expression(&line.text[range])?;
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

impl Layout {
    pub(super) fn new(
        lines: &[Line],
        dir: &Path,
        conditional: bool,
        sources: &front::Sources,
    ) -> Result<Self> {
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
                if sources.is_stepped(&name)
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
        let mut hierarchy = Hierarchy::new(lines, None)?;
        hierarchy.sources = sources.clone();
        Ok(Self {
            conditional,
            hierarchy,
            source_steps,
            replay: None,
            directory: dir.into(),
            use_waveform: sources.use_waveform,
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
        }
        let selected = match (&self.replay, trial) {
            (Some(replay), Some(trial)) => {
                replay.expand_selected(&self.directory, &coordinates, key, trial, inputs)?
            }
            _ => None,
        };
        let lines = match selected {
            Some(lines) => lines,
            None => self.expand(coordinates, key, trial)?,
        };
        Template::compile_lines(
            &lines,
            inputs,
            &self.directory,
            None,
            false,
            self.use_waveform,
        )
    }

    pub(super) fn expand(
        &self,
        mut coordinates: BTreeMap<String, f64>,
        key: DrawKey,
        trial: Option<&Trial>,
    ) -> Result<Vec<Line>> {
        let bound = !coordinates.is_empty();
        let temperature = coordinates.get("temp").copied();
        // Let the native solver apply each source bias as a singleton step.
        // Only parameter coordinates may override lexical definitions here.
        let mut lines = Vec::new();
        for name in &self.source_steps {
            if let Some(value) = coordinates.remove(name) {
                lines.push(Line::directive(
                    format!(".step {name} list {value:e}"),
                    self.hierarchy.card(0)?.origin.clone(),
                ));
            }
        }
        let expanded = front::sample_hierarchy(&self.hierarchy, coordinates, key, trial)?;
        if let Some(t) = temperature {
            lines.push(Line {
                spice: true,
                text: format!(".temp {t:e}"),
                origin: self.hierarchy.card(0)?.origin.clone(),
                inline: None,
                primary: false,
                outer: None,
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
                declarations.push(self.hierarchy.card(args.parse()?)?.clone());
                continue;
            }
            if cmd == ".spectre_inline" {
                let original = self.hierarchy.card(args.parse()?)?;
                let index = header.take().ok_or("missing inline subckt header")?;
                lines[index].inline.clone_from(&original.inline);
                lines[index].origin.clone_from(&original.origin);
                continue;
            }
            if cmd == ".spectre_card" {
                let (index, bound_text) = split(args);
                let mut line = self.hierarchy.card(index.parse()?)?.clone();
                if !bound_text.is_empty() {
                    line.text = bound_text.into();
                }
                if line.spice {
                    let command = split(&line.text).0;
                    if (bound && command.eq_ignore_ascii_case(".step"))
                        || (temperature.is_some() && command.eq_ignore_ascii_case(".temp"))
                    {
                        continue;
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
                None => self.hierarchy.card(0)?.origin.clone(),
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
            });
        }
        if !declarations.is_empty() {
            super::parameters::validate(&declarations)?;
        }
        super::input::inline_cells(&mut lines)?;
        Ok(lines)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        let expanded = layout.expand(BTreeMap::new(), Default::default(), None)?;
        assert!(expanded
            .iter()
            .any(|line| line.text == "r (a b) resistor r=1k"));
        assert!(!expanded.iter().any(|line| line.text.starts_with("model ")));
        Ok(())
    }
}
