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
        let mut replace = |name: &str, value| {
            if let Some(i) = table.columns.iter().position(|k| k == name) {
                for row in &mut table.rows {
                    row[i] = value;
                }
            }
        };
        for set in &self.sets {
            if !set.fallback && split(&set.card.text).0 == ".param" {
                replace(&set.name, set.initial);
            }
        }
        if let Some(temp) = self.scalar_temp_override {
            replace("temp", temp);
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

// A mixed deck selects includes while it is being read. Stage the same
// validated cards for that reader and the ordinary SPICE elaborator.
#[derive(Clone)]
pub(crate) struct Overrides {
    pub sets: Vec<ParameterOverride>,
    pub temp: Option<String>,
}

impl Overrides {
    pub(crate) fn parse(flags: &BTreeMap<String, String>) -> Result<Option<Box<Self>>> {
        let temp = flags.get("--temp");
        let sets = flags.get("--set");
        if temp.is_none() && sets.is_none() {
            return Ok(None);
        }
        let mut parsed = Vec::new();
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
            parsed.push(ParameterOverride {
                name,
                initial: list[0].parse()?,
                card: SpiceLine { text, source: None },
                fallback: false,
            });
        }

        Ok(Some(Box::new(Self {
            sets: parsed,
            temp: temp.map(|values| values.join(" ")),
        })))
    }
}

pub(crate) fn apply_overrides(cards: &mut Cards, flags: &BTreeMap<String, String>) -> Result<()> {
    cards.pending_overrides = Overrides::parse(flags)?;
    cards.finish_overrides()
}

impl Cards {
    // Retain a single DC coordinate for measurements. If another axis
    // remains, sweep it normally at the overridden .temp instead.
    pub(crate) fn override_dc_temperature(text: &mut String, temp: &str) -> Result<()> {
        let args = split(text).1;
        let fields = crate::front::comma_fields(args)?;
        let first = fields
            .first()
            .is_some_and(|s| s.eq_ignore_ascii_case("temp"));
        let list = crate::front::dc_list_args(".dc", args).is_some();
        if !list && fields.len() == 8 {
            let second = fields[4].eq_ignore_ascii_case("temp");
            if first != second {
                let other = if first { &fields[4..] } else { &fields[..4] };
                *text = format!(".dc {}", other.join(" "));
            }
        } else if first && (fields.len() == 4 || (list && fields.len() >= 3)) {
            *text = format!(".dc temp {temp} {temp} 1");
        }
        Ok(())
    }

    pub(crate) fn declares_temp_parameter(&self) -> bool {
        // A forward declaration can make .step param temp independent of --temp.
        let mut depth = crate::cards::SpiceDepth::default();
        self.lines.iter().any(|line| {
            let (cmd, args) = split(&line.text);
            depth.at_root(cmd)
                && (cmd.eq_ignore_ascii_case(".param") || cmd.eq_ignore_ascii_case(".params"))
                && crate::front::param_defs(args).is_ok_and(|defs| defs.contains_key("temp"))
        })
    }

    // A control script's set temp sets the bias for subsequent commands.
    // An explicit dc temp command still owns its full sweep.
    pub(crate) fn apply_control_temperature(&mut self, temp: f64) -> Result<()> {
        self.pending_overrides =
            Overrides::parse(&BTreeMap::from([("--temp".into(), temp.to_string())]))?;
        self.finish_temperature_overrides(false)
    }

    pub(crate) fn finish_overrides(&mut self) -> Result<()> {
        self.finish_temperature_overrides(true)
    }

    pub(super) fn finish_temperature_overrides(&mut self, replace_dc: bool) -> Result<()> {
        let Some(overrides) = self.pending_overrides.take() else {
            return Ok(());
        };
        if !self.spectre.is_empty() || !self.spectre_templates.is_empty() {
            if self.preloaded.campaign.is_some() {
                return Err("--temp and --set with --campaign require a SPICE-only deck".into());
            }
            return Err("--temp and --set require a SPICE or mixed Spectre/SPICE deck".into());
        }
        self.sets.extend(overrides.sets);
        // Batch and wire analyses can select their table after this pass.
        // Only a single validated value replaces a column.
        if let Some(temp) = overrides.temp.as_ref().filter(|t| !t.contains(' ')) {
            self.scalar_temp_override = Some(temp.parse()?);
            if replace_dc {
                self.preloaded.dc_temp_override = self.scalar_temp_override;
            }
        }
        self.override_data_columns();
        let Some(temp) = overrides.temp else {
            return Ok(());
        };
        self.full_lines.take();
        let declared_temp = self.declares_temp_parameter();
        let mut depth = crate::cards::SpiceDepth::default();
        let mut kept = Vec::with_capacity(self.lines.len());
        for mut line in std::mem::take(&mut self.lines) {
            let (cmd, args) = split(&line.text);
            if depth.at_root(cmd) {
                if cmd.eq_ignore_ascii_case(".temp")
                    || (cmd.eq_ignore_ascii_case(".step")
                        && crate::front::step_header(args).is_some_and(|step| {
                            step.is_temperature()
                                && !(declared_temp && step.selects_temp_parameter())
                        }))
                {
                    continue;
                }
                if replace_dc
                    && self.preloaded.dc_temp_override.is_some()
                    && cmd.eq_ignore_ascii_case(".dc")
                {
                    Self::override_dc_temperature(&mut line.text, &temp)?;
                    kept.push(line);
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
                text: format!(".temp {temp}"),
                source: None,
            },
        );
        self.lines = kept;
        Ok(())
    }
}
