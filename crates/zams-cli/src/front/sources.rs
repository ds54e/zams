//! Bind a source's DC component independently of its AC and transient clauses.
use super::{comma_fields, split, tokens, Block, DrawKey, Env, Expr, Result, Scope};
use std::collections::BTreeMap;

// SIN and EXP also name unary functions. Check the source fields before
// trying a scalar parse, which would read SIN(0 -1) as subtraction.
pub(super) fn positional_waveform(rhs: &str) -> Result<bool> {
    let Some((name, _)) = rhs.split_once('(') else {
        return Ok(false);
    };
    if !["sin", "exp"]
        .iter()
        .any(|k| name.trim_end().eq_ignore_ascii_case(k))
    {
        return Ok(false);
    }
    // Isolate the argument list from any following AC or DC clause.
    let fields = tokens(&rhs[name.len()..])?;
    if fields.get(1).is_some_and(|s| !s.eq_ignore_ascii_case("ac")) {
        return Ok(false);
    }
    let Some(args) = fields[0]
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
    else {
        return Ok(false);
    };
    let Ok(params) = comma_fields(args) else {
        // The outer parentheses can belong to different calls in a sum.
        return Ok(false);
    };
    // A standalone operator in sin(0 - 1) is not a positional argument.
    // Probe syntax without recording any draws against the source's key.
    Ok(params.len() >= 2
        && params
            .iter()
            .all(|s| Expr::parse_with_seed(s, Some(DrawKey::default())).is_ok()))
}

fn voltage_literal(s: &str) -> Option<&str> {
    s.strip_suffix(['V', 'v'])
        .filter(|v| crate::expr::scalar(v).is_ok())
}

// In a positional waveform only the levels carry volts. Leave timing,
// frequency, expressions and all non-voltage sources to the native parser.
fn voltage_waveform(call: &str) -> Option<String> {
    let (wave, args) = call.strip_suffix(')')?.split_once('(')?;
    if !args.contains(['V', 'v']) {
        return None;
    }
    let mut values = comma_fields(args).ok()?;
    let mut changed = false;
    for (i, value) in values.iter_mut().enumerate() {
        let level = if wave.eq_ignore_ascii_case("pwl") {
            i % 2 == 1
        } else {
            i < 2
        };
        if level {
            if let Some(v) = voltage_literal(value) {
                *value = v;
                changed = true;
            }
        }
    }
    changed.then(|| format!("{wave}({})", values.join(" ")))
}

#[derive(Clone, Default)]
pub(crate) struct Sources {
    // Symbolic for decks lowered before grid expansion, numeric at a point.
    steps: BTreeMap<String, String>,
    pub(crate) use_waveform: bool,
}

pub(super) fn step_source(args: &str) -> Option<&str> {
    let (first, rest) = split(args);
    let name = match first.to_ascii_lowercase().as_str() {
        "lin" | "oct" | "dec" => split(rest).0,
        _ => first,
    };
    // Explicit PARAM stays in the parameter namespace, even when
    // an independent source happens to have the same name.
    name.starts_with(['v', 'V', 'i', 'I']).then_some(name)
}

impl Sources {
    pub(crate) fn new<'a>(lines: impl Iterator<Item = &'a str>, use_waveform: bool) -> Self {
        let mut steps = BTreeMap::new();
        for line in lines {
            let (cmd, args) = split(line);
            if !cmd.eq_ignore_ascii_case(".step") {
                continue;
            }
            if let Some(name) = step_source(args) {
                steps.insert(name.to_ascii_lowercase(), format!("{{{name}}}"));
            }
        }
        Self {
            steps,
            use_waveform,
        }
    }

    // Keep the original coordinates for reporting. A bare .step is only
    // a candidate until the point's guards and includes have been selected.
    pub(super) fn at_point(&self, coordinates: &Env) -> Result<Self> {
        let mut steps = BTreeMap::new();
        for name in self.steps.keys() {
            let bias = coordinates
                .get(name)
                .ok_or_else(|| format!("missing source sweep coordinate {name}"))?;
            steps.insert(name.clone(), format!("{bias:e}"));
        }
        Ok(Self {
            steps,
            use_waveform: self.use_waveform,
        })
    }

    // Bind unconditional sources before evaluating guards. If a match is
    // still possible, repeat on the selected block after include expansion,
    // when subcircuit bodies have been separated from the top-level cards.
    pub(super) fn bind(&mut self, block: &Block<'_>, scope: &mut Scope) -> bool {
        let mut deferred = false;
        self.steps.retain(|name, _| {
            let mut depth = 0;
            let mut pending = false;
            for line in block.lines.iter().chain(&block.changes) {
                let cmd = split(&line.text).0;
                if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".subckt") {
                    depth += 1;
                } else if cmd.eq_ignore_ascii_case(".endif") || cmd.eq_ignore_ascii_case(".ends") {
                    depth -= 1;
                } else if cmd.eq_ignore_ascii_case(name) {
                    if depth == 0 {
                        scope.overrides.remove(name);
                        scope.env.remove(name);
                        return true;
                    }
                    pending = true;
                } else if crate::cards::is_include(cmd) {
                    pending = true;
                }
            }
            deferred |= pending;
            pending
        });
        deferred
    }

    // A selected include can supply a top-level source. Discard values
    // derived from its provisional parameter override before the next guard.
    pub(super) fn bind_selected(&self, name: &str, scope: &mut Scope) {
        if scope.path.is_empty()
            && self.steps.contains_key(name)
            && scope.overrides.remove(name).is_some()
        {
            scope.env.clone_from(&scope.overrides);
        }
    }

    pub(super) fn has_steps(&self) -> bool {
        !self.steps.is_empty()
    }

    // File-backed sources are extracted before lower() sees the rendered deck.
    // Select their bias in the same scope, leaving the samples active in tran.
    pub(super) fn file_bias(
        &self,
        name: &str,
        fields: &[&str],
        scope: &Scope,
        key: DrawKey,
    ) -> Result<Option<f64>> {
        if scope.path.is_empty() && !self.use_waveform {
            if let Some(bias) = self.steps.get(name) {
                return Ok(Some(super::value(bias, &scope.env, key)?));
            }
        }
        let fields = match fields {
            [dc, rest @ ..] if dc.eq_ignore_ascii_case("dc") => rest,
            [] => return Ok(None),
            other => other,
        };
        if fields.is_empty() {
            return Err("missing DC source value".into());
        }
        let bias = match fields {
            [v] if name.starts_with('v') => voltage_literal(v).unwrap_or(v).to_owned(),
            _ => fields.join(" "),
        };
        if self.use_waveform {
            Expr::parse(&bias)?;
            return Ok(None);
        }
        Ok(Some(super::value(&bias, &scope.env, key)?))
    }

    pub(crate) fn lower(&self, text: &str, top_level: bool) -> Result<Option<String>> {
        let (name, args) = split(text);
        if !name.starts_with(['v', 'V', 'i', 'I']) {
            return Ok(None);
        }
        let bias = top_level
            .then(|| self.steps.get(&name.to_ascii_lowercase()))
            .flatten();
        let stepped = bias.is_some();
        let fields = tokens(args)?;
        let pins = if fields.first().is_some_and(|s| s.starts_with('(')) {
            1
        } else {
            2
        };
        let Some(rhs) = fields.get(pins..) else {
            return Ok(None);
        };
        let is_wave = |word: &str| {
            let keyword = word.split_once('(').map_or(word, |(k, _)| k);
            ["pulse", "sin", "pwl", "exp", "am", "sffm"]
                .iter()
                .any(|k| keyword.eq_ignore_ascii_case(k))
        };
        // FILE= belongs to the PWL clause in mixed-language decks. Other
        // top-level assignments start the trailing instance options.
        let options = rhs
            .windows(2)
            .position(|w| w[1] == "=" && !w[0].eq_ignore_ascii_case("file"))
            .unwrap_or(rhs.len());
        let (rhs, modifiers) = rhs.split_at(options);
        let mut components = rhs.to_vec();
        let mut ac = Vec::new();
        if let Some(i) = rhs.iter().position(|word| word.eq_ignore_ascii_case("ac")) {
            let end = rhs[i + 1..]
                .iter()
                .position(|word| is_wave(word) || word.eq_ignore_ascii_case("dc"))
                .map_or(rhs.len(), |n| i + 1 + n);
            ac.extend(components.drain(i..end));
        }
        let wave = components.iter().position(|word| is_wave(word));
        let voltage_source = name.starts_with(['V', 'v']);
        let normalized = wave
            .filter(|_| voltage_source)
            .and_then(|i| voltage_waveform(components[i]));
        if let (Some(i), Some(call)) = (wave, &normalized) {
            components[i] = call;
        }
        let (dc, transient) = match wave {
            Some(0) => {
                let end = components
                    .iter()
                    .position(|word| word.eq_ignore_ascii_case("dc"))
                    .unwrap_or(components.len());
                (&components[end..], &components[..end])
            }
            _ => components.split_at(wave.unwrap_or(components.len())),
        };
        let has_dc = !dc.is_empty();
        let dc = match dc {
            [keyword, rest @ ..] if keyword.eq_ignore_ascii_case("dc") => rest,
            _ => dc,
        };
        // A literal bias can also appear before or after an AC or transient
        // clause, where the standalone DC card normalizer cannot see it.
        let voltage = match dc {
            [value] if voltage_source => voltage_literal(value),
            _ => None,
        };
        if !stepped
            && normalized.is_none()
            && (!has_dc || (transient.is_empty() && voltage.is_none()))
        {
            return Ok(None);
        }
        let dc = if voltage.is_some() {
            voltage.as_slice()
        } else {
            dc
        };
        if !stepped && has_dc {
            if dc.is_empty() {
                return Err("missing DC source value".into());
            }
            crate::expr::Expr::parse(&dc.join(" "))?;
        }
        // The solver accepts one time-domain source and an optional AC phasor.
        // Keep the selected expression in its original scope for evaluation.
        let selected = if (self.use_waveform || (!stepped && !has_dc)) && !transient.is_empty() {
            transient
        } else if let Some(bias) = bias {
            &[bias.as_str()][..]
        } else {
            dc
        };
        Ok(Some(format!(
            "{name} {} {}",
            fields[..pins].join(" "),
            selected
                .iter()
                .chain(&ac)
                .chain(modifiers)
                .copied()
                .collect::<Vec<_>>()
                .join(" ")
        )))
    }
}
