//! Bind and validate independent sources and their AC and transient clauses.
use super::{comma_fields, located_at, split, tokens, Block, DrawKey, Env, Expr, Result, Scope};
use std::collections::BTreeMap;
use zams_solve::{AnalyticWaveform, SpiceDeck};

const CHECKED_WAVES: &[&str] = &["pulse", "sin", "exp", "sffm"];

// A waveform keyword is literal even when its arguments depend on the
// instance. Accept false positives (e.g. a node named SIN) and leave all
// binding, scaling and diagnostics to check_waveforms.
pub(super) fn may_need_waveform_check(cmd: &str, args: &str) -> bool {
    crate::cards::is_include(cmd)
        || (cmd.starts_with(['v', 'V', 'i', 'I'])
            && args
                .split(|c: char| !c.is_ascii_alphabetic())
                .any(|word| CHECKED_WAVES.iter().any(|w| word.eq_ignore_ascii_case(w))))
}

pub(super) fn is_waveform(keyword: &str) -> bool {
    ["pulse", "sin", "pwl", "exp", "am", "sffm"]
        .iter()
        .any(|k| keyword.eq_ignore_ascii_case(k))
}

// Check the selected waveform after parameter binding and current scaling.
// Keep the original arguments intact so the solver applies its own defaults.
pub(super) fn check_waveforms(deck: &SpiceDeck) -> Result<()> {
    let (step, stop) = deck.tran.unwrap_or((1e-12, 1.));
    for element in deck.elements() {
        if !matches!(element.kind, 'v' | 'i') {
            continue;
        }
        let args = match element.args.as_slice() {
            [dc, _, rest @ ..] if dc == "dc" => rest,
            args => args,
        };
        let Some((wave, params)) = args.split_first() else {
            continue;
        };
        if !CHECKED_WAVES.contains(&wave.as_str()) {
            continue;
        }
        check_waveform(wave, params, step, stop).map_err(|e| {
            located_at(
                element.location.as_ref(),
                format!(
                    "invalid independent source {} ({}): {e}",
                    element.name,
                    wave.to_ascii_uppercase()
                ),
            )
        })?;
    }
    Ok(())
}

fn check_waveform(wave: &str, params: &[String], step: f64, stop: f64) -> Result<()> {
    let values = params
        .iter()
        .enumerate()
        .map(|(i, s)| crate::expr::scalar(s).map_err(|e| format!("parameter {} ({s}): {e}", i + 1)))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    if wave == "pulse" {
        let &[_, _, delay, rise, fall, width, period] = values.as_slice() else {
            return Err("expected seven PULSE parameters (V1 V2 TD TR TF PW PER)".into());
        };
        if delay < 0. {
            return Err("delay (TD) must be nonnegative".into());
        }
        if rise < 0. {
            return Err("rise time (TR) must be nonnegative".into());
        }
        if fall < 0. {
            return Err("fall time (TF) must be nonnegative".into());
        }
        if period <= 0. {
            return Err("period (PER) must be positive".into());
        }
        if width < 0. || width > period {
            return Err(
                "pulse width (PW) must be nonnegative and must not exceed the period (PER)".into(),
            );
        }
        // Match PulseWaveform's zero-edge defaults and tolerance for a
        // full cycle rounded slightly above PER by the two additions.
        let edge = |time| if time == 0. { step } else { time };
        let duration = edge(rise) + width + edge(fall);
        if duration - period > 4. * f64::EPSILON * period {
            return Err(
                "rise time + pulse width + fall time must not exceed the period (PER)".into(),
            );
        }
    } else {
        if wave == "exp" {
            if values.get(3).is_some_and(|&t| t < 0.) {
                return Err("rise time constant (TAU1) must be nonnegative".into());
            }
            if values.get(5).is_some_and(|&t| t < 0.) {
                return Err("fall time constant (TAU2) must be nonnegative".into());
            }
        }
        AnalyticWaveform::parse(wave, &values, step, stop)?;
    }
    Ok(())
}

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

// R and TD belong to PWL even when written after AC or before DC. Keep
// them with the selected waveform, separate from the bias and instance M.
fn take_pwl_options<'a>(name: &str, fields: &mut Vec<&'a str>) -> Result<Vec<&'a str>> {
    let mut options = Vec::new();
    if !fields.contains(&"=")
        || !fields.iter().any(|s| {
            s.split_once('(')
                .map_or(*s, |(k, _)| k)
                .eq_ignore_ascii_case("pwl")
        })
    {
        return Ok(options);
    }
    for key in ["r", "td"] {
        let mut matches = fields
            .windows(2)
            .enumerate()
            .filter(|(_, w)| w[0].eq_ignore_ascii_case(key) && w[1] == "=");
        let Some((i, _)) = matches.next() else {
            continue;
        };
        if matches.next().is_some() {
            return Err(format!("invalid independent source {name}: duplicate PWL {key}").into());
        }
        // Leave spaced arithmetic together for the scoped expression parser.
        // Otherwise the tail of TD=1 + 2 could change the last PWL value.
        let end = (i + 2..fields.len())
            .find(|&j| {
                fields[j].eq_ignore_ascii_case("ac")
                    || fields[j].eq_ignore_ascii_case("dc")
                    || fields.get(j + 1) == Some(&"=")
            })
            .unwrap_or(fields.len());
        if end == i + 2 {
            return Err(
                format!("invalid independent source {name}: missing PWL {key} value").into(),
            );
        }
        options.extend(fields.drain(i..end));
    }
    Ok(options)
}

#[derive(Clone, Default)]
pub(crate) struct Sources {
    // Symbolic for decks lowered before grid expansion, numeric at a point.
    steps: BTreeMap<String, String>,
    pub(crate) use_waveform: bool,
    sampled: Option<String>,
}

pub(super) fn step_source(args: &str) -> Option<&str> {
    let header = super::step_header(args)?;
    // Explicit PARAM stays in the parameter namespace, even when
    // an independent source happens to have the same name.
    (!header.explicit_param && header.name.starts_with(['v', 'V', 'i', 'I'])).then_some(header.name)
}

#[derive(PartialEq)]
pub(super) enum StepTarget {
    Parameter,
    Source,
    Deferred,
}

// The grid and point passes must agree on bare names. Only a top-level
// source can claim a step, and guards or includes can defer that decision.
pub(super) fn step_target(block: &Block<'_>, name: &str) -> StepTarget {
    let mut depth = 0;
    let mut target = StepTarget::Parameter;
    for line in block.lines.iter().chain(&block.changes) {
        let cmd = split(&line.text).0;
        if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".subckt") {
            depth += 1;
        } else if cmd.eq_ignore_ascii_case(".endif") || cmd.eq_ignore_ascii_case(".ends") {
            depth -= 1;
        } else if cmd.eq_ignore_ascii_case(name) {
            if depth == 0 {
                return StepTarget::Source;
            }
            target = StepTarget::Deferred;
        } else if crate::cards::is_include(cmd) {
            target = StepTarget::Deferred;
        }
    }
    target
}

impl Sources {
    pub(crate) fn new<'a>(lines: impl Iterator<Item = &'a str>, cards: &super::Cards) -> Self {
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
            use_waveform: cards.use_waveform(),
            sampled: cards.sampled_source.clone(),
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
            sampled: self.sampled.clone(),
        })
    }

    // Use the point pass to settle guards and included sources before
    // reading an ambiguous outer step. Later list axes are still unbound.
    pub(super) fn list_bindings(
        &self,
        root: &Block<'_>,
        coordinates: &Env,
        seed: DrawKey,
    ) -> Result<super::ListBindings> {
        let data = super::Expansion {
            sources: self.clone(),
            seed,
            ..Default::default()
        };
        let mut bindings = super::ListBindings::default();
        data.settled_declarations(
            root,
            coordinates,
            &mut Default::default(),
            Some(&mut bindings),
        )?;
        Ok(bindings)
    }

    // Bind unconditional sources before evaluating guards. If a match is
    // still possible, repeat on the selected block after include expansion,
    // when subcircuit bodies have been separated from the top-level cards.
    pub(super) fn bind(&mut self, block: &Block<'_>, scope: &mut Scope) -> bool {
        let mut deferred = false;
        self.steps.retain(|name, _| match step_target(block, name) {
            StepTarget::Parameter => false,
            StepTarget::Source => {
                scope.overrides.remove(name);
                scope.env.hide(name);
                true
            }
            StepTarget::Deferred => {
                deferred = true;
                true
            }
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
            scope.reset_to_overrides();
        }
    }

    pub(crate) fn is_stepped(&self, name: &str) -> bool {
        self.steps.contains_key(name)
    }

    pub(crate) fn has_steps(&self) -> bool {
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
                return Ok(Some(scope.value(bias, key)?));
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
        Ok(Some(scope.value(&bias, key)?))
    }

    pub(crate) fn samples(&self, path: &str, name: &str) -> bool {
        let Some(target) = &self.sampled else {
            return false;
        };
        let local = if path.is_empty() {
            target.as_str()
        } else {
            let Some(local) = target.strip_prefix(path).and_then(|s| s.strip_prefix('.')) else {
                return false;
            };
            local
        };
        local.eq_ignore_ascii_case(name)
    }

    pub(crate) fn lower_sampled(&self, text: &str) -> Result<Option<String>> {
        self.lower_source(text, false, true)
    }

    pub(crate) fn lower(&self, text: &str, top_level: bool) -> Result<Option<String>> {
        self.lower_source(
            text,
            top_level,
            top_level && self.samples("", split(text).0),
        )
    }

    fn lower_source(&self, text: &str, top_level: bool, sampled: bool) -> Result<Option<String>> {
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
        let is_wave = |word: &str| is_waveform(word.split_once('(').map_or(word, |(k, _)| k));
        let mut components = rhs.to_vec();
        let pwl_options = take_pwl_options(name, &mut components)?;
        // FILE= belongs to the PWL clause in mixed-language decks. Other
        // top-level assignments start the trailing instance options.
        let options = components
            .windows(2)
            .position(|w| w[1] == "=" && !w[0].eq_ignore_ascii_case("file"))
            .unwrap_or(components.len());
        let modifiers = components.split_off(options);
        let mut ac = Vec::new();
        if let Some(i) = components
            .iter()
            .position(|word| word.eq_ignore_ascii_case("ac"))
        {
            let end = components[i + 1..]
                .iter()
                .position(|word| is_wave(word) || word.eq_ignore_ascii_case("dc"))
                .map_or(components.len(), |n| i + 1 + n);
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
        // The native setter edits only the DC bias of a waveform. Give
        // the sampled source a scalar slot before binding the trial deck.
        // Its AC phasor and instance modifiers remain independent.
        let sampled = sampled && !transient.is_empty();
        if !sampled
            && !stepped
            && normalized.is_none()
            && pwl_options.is_empty()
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
        let use_waveform =
            !sampled && (self.use_waveform || (!stepped && !has_dc)) && !transient.is_empty();
        let selected = if sampled {
            &["0"][..]
        } else if use_waveform {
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
                .chain(pwl_options.iter().filter(|_| use_waveform))
                .chain(&ac)
                .chain(&modifiers)
                .copied()
                .collect::<Vec<_>>()
                .join(" ")
        )))
    }
}
