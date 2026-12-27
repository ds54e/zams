//! Lower validated CLI values to ordinary SPICE cards before building the grid.
//! Keep the original deck paths and source locations for includes and diagnostics.
use crate::cards::{split, Cards, ParameterOverride};
use crate::Result;
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::SpiceLine;

impl Cards {
    // Keep the table's row identity and other columns. Bind scalar overrides
    // before planning so guards, dependent steps and output labels all see
    // the same value. A list still conflicts with the existing sweep axis.
    pub(crate) fn override_data_columns(&mut self) {
        let Some(table) = &mut self.rows else { return };
        for set in &self.sets {
            if !set.fallback && split(&set.card.text).0 == ".param" {
                if let Some(i) = table.columns.iter().position(|k| k == &set.name) {
                    for row in &mut table.rows {
                        row[i] = set.initial;
                    }
                }
            }
        }
    }
}

fn values(text: &str, temperature: bool) -> Result<Vec<String>> {
    text.split(',')
        .map(|item| {
            let item = item.trim();
            let value = if temperature {
                crate::sample_number("--temp", item)?
            } else {
                crate::expr::scalar(item).map_err(|e| format!("--set: {e}"))?
            };
            if temperature && value <= -273.15 {
                return Err("--temp must be above absolute zero (-273.15 C)".into());
            }
            Ok(value.to_string())
        })
        .collect()
}

pub(crate) fn apply_overrides(cards: &mut Cards, flags: &BTreeMap<String, String>) -> Result<()> {
    let temp = flags.get("--temp");
    let sets = flags.get("--set");
    if temp.is_none() && sets.is_none() {
        return Ok(());
    }
    if !cards.spectre.is_empty() {
        return Err("--temp and --set require a SPICE deck".into());
    }
    let mut names = BTreeSet::new();
    let temp = temp.map(|text| values(text, true)).transpose()?;
    for pair in sets.into_iter().flat_map(|s| s.split('\0')) {
        let (name, text) = pair.split_once('=').ok_or("expected --set NAME=VALUE")?;
        let name = name.trim().to_ascii_lowercase();
        if !crate::front::parameters::ordinary_parameter(&name) || !names.insert(name.clone()) {
            return Err(format!("invalid or duplicate --set parameter {name:?}").into());
        }
        let list = values(text, false)?;
        let text = if list.len() == 1 {
            format!(".param {name}={}", list[0])
        } else {
            format!(".step param {name} list {}", list.join(" "))
        };
        cards.sets.push(ParameterOverride {
            name,
            initial: list[0].parse()?,
            card: SpiceLine { text, source: None },
            fallback: false,
        });
    }

    cards.override_data_columns();
    let Some(temp) = temp else { return Ok(()) };
    cards.full_lines.take();
    let mut depth = crate::cards::SpiceDepth::default();
    let mut kept = Vec::with_capacity(cards.lines.len());
    for mut line in std::mem::take(&mut cards.lines) {
        let (cmd, args) = split(&line.text);
        if depth.at_root(cmd) {
            if cmd.eq_ignore_ascii_case(".temp")
                || (cmd.eq_ignore_ascii_case(".step") && crate::front::is_temperature_step(args))
            {
                continue;
            }
            if cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options") {
                let (removed, other) = crate::front::take_options(args, &["temp"])?;
                if !removed.is_empty() {
                    if other.is_empty() {
                        continue;
                    }
                    line.text = format!("{cmd} {other}");
                }
            }
        }
        kept.push(line);
    }
    // All .alter cases inherit the base temperature.
    let end = kept
        .iter()
        .position(|l| split(&l.text).0.eq_ignore_ascii_case(".alter"))
        .unwrap_or(kept.len());
    kept.insert(
        end,
        SpiceLine {
            text: format!(".temp {}", temp.join(" ")),
            source: None,
        },
    );
    cards.lines = kept;
    Ok(())
}
