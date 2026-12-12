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

pub(crate) struct Layout {
    hierarchy: Vec<SpiceLine>,
    cards: Vec<Line>,
    directory: PathBuf,
    call_pins: BTreeMap<(std::sync::Arc<Path>, usize), String>,
}

impl Layout {
    pub(super) fn new(lines: &[Line], dir: &Path) -> Result<Self> {
        let declarations = Declarations::new(lines)?;
        let mut hierarchy = Vec::new();
        let mut call_pins = BTreeMap::new();
        for (index, line) in lines.iter().enumerate() {
            let (cmd, args) = split(&line.text);
            let marker = || format!(".spectre_card {index}");
            let text = if line.spice {
                if cmd.starts_with(['x', 'X']) {
                    format!("x{}", line.text)
                } else if [".subckt", ".ends", ".param"]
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
                    [name, pins, master, params @ ..]
                        if pins.starts_with('(') && declarations.cell(index, master) =>
                    {
                        // Preserve the original pins (including case) when replaying
                        // the call. Only the selected master changes.
                        call_pins.insert(
                            (line.origin.file.clone(), line.origin.line),
                            format!("{name} {pins}"),
                        );
                        format!(
                            "x{name} {} {master} {}",
                            pins.trim_matches(['(', ')']),
                            Params::read(params)?.render(false)?
                        )
                    }
                    _ => marker(),
                }
            };
            hierarchy.push(SpiceLine {
                text,
                source: Some(line.origin.clone()),
            });
        }
        Ok(Self {
            hierarchy,
            cards: lines.to_vec(),
            directory: dir.into(),
            call_pins,
        })
    }

    pub(crate) fn sample(
        &self,
        coordinates: BTreeMap<String, f64>,
        key: DrawKey,
        trial: &Trial,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Template> {
        let temperature = coordinates.get("temp").copied();
        let expanded = front::sample_hierarchy(&self.hierarchy, coordinates, key, trial)?;
        let mut lines = Vec::new();
        if let Some(t) = temperature {
            lines.push(Line {
                spice: true,
                text: format!(".temp {t:e}"),
                origin: self.cards[0].origin.clone(),
                outer: None,
            });
        }
        for card in expanded {
            let (cmd, args) = split(&card.text);
            if cmd == ".spectre_card" {
                let line = &self.cards[args.parse::<usize>()?];
                if line.spice {
                    let command = split(&line.text).0;
                    if command.eq_ignore_ascii_case(".step")
                        || (temperature.is_some() && command.eq_ignore_ascii_case(".temp"))
                    {
                        continue;
                    }
                }
                lines.push(line.clone());
                continue;
            }
            let origin = card.source.unwrap_or_else(|| self.cards[0].origin.clone());
            let (spice, text) = if let Some(name) = cmd.strip_prefix('x') {
                let master = args
                    .split_whitespace()
                    .next_back()
                    .ok_or("missing specialized subcircuit")?;
                match self.call_pins.get(&(origin.file.clone(), origin.line)) {
                    Some(prefix) => (false, format!("{prefix} {master}")),
                    None => (true, format!("{name} {args}")),
                }
            } else {
                (true, card.text)
            };
            lines.push(Line {
                spice,
                text,
                origin,
                outer: None,
            });
        }
        Template::compile_lines(&lines, inputs, &self.directory, None, false)
    }
}
