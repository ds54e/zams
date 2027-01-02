//! Bind and validate independent sources and their AC and transient clauses.
use super::{comma_fields, located_at, split, Block, DrawKey, Env, Expr, Result, Scope};
use crate::cards::SourceMode;
use std::collections::BTreeMap;
use zams_solve::{AnalyticWaveform, SpiceDeck};

// Inline PWL pairs and timing options are checked by the native reader.
const CHECKED_WAVES: &[&str] = &["pulse", "sin", "exp", "sffm", "am"];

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
    keyword.eq_ignore_ascii_case("pwl")
        || keyword.eq_ignore_ascii_case("pat")
        || CHECKED_WAVES
            .iter()
            .any(|k| keyword.eq_ignore_ascii_case(k))
}

// Check the selected waveform after parameter binding and current scaling.
// Keep the original arguments intact so the solver applies its own defaults.
pub(super) fn check_waveforms(deck: &SpiceDeck) -> Result<()> {
    let (step, stop) = deck.tran.unwrap_or((1e-12, 1.));
    for (name, args, location) in deck.source_cards() {
        let args = match args {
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
                location,
                format!(
                    "invalid independent source {name} ({}): {e}",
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
    check_values(wave, &values, step, stop)
}

fn check_values(wave: &str, values: &[f64], step: f64, stop: f64) -> Result<()> {
    if wave == "pulse" {
        zams_solve::PulseWaveform::from_spice(values, step, stop)?;
    } else {
        if wave == "exp" {
            if values.get(3).is_some_and(|&t| t < 0.) {
                return Err("rise time constant (TAU1) must be nonnegative".into());
            }
            if values.get(5).is_some_and(|&t| t < 0.) {
                return Err("fall time constant (TAU2) must be nonnegative".into());
            }
        }
        AnalyticWaveform::parse(wave, values, step, stop)?;
    }
    Ok(())
}

// A DC bias or sweep can replace a waveform before the native reader sees
// it. Check literal operands here, without binding names outside their scope
// or drawing random values for an unused clause.
fn check_discarded_waveform(
    name: &str,
    pins: [&str; 2],
    transient: &[&str],
    options: &[&str],
) -> Result<()> {
    let call = transient.join(" ");
    let mut fields = super::table_fields(&call)?;
    fields.retain(|&s| !matches!(s, "(" | ")"));
    let Some((&wave, params)) = fields.split_first() else {
        return Ok(());
    };
    let wave = wave.to_ascii_lowercase();
    // Bare words in an ungrouped list can be parameter names (e.g. AM).
    for (i, pair) in transient.windows(2).enumerate() {
        if pair[0].ends_with(')') {
            if positional_waveform(transient, i + 1) {
                return Err(
                    format!("invalid independent source {name}: multiple waveforms").into(),
                );
            }
            if pair[1].eq_ignore_ascii_case("dc") {
                return Err(format!("invalid independent source {name}: duplicate DC bias").into());
            }
        }
    }
    let (coords, inside) = super::split_assignments(params);
    let mut values = Vec::with_capacity(coords.len());
    for field in coords {
        let Ok(value) = zams_solve::expr::scalar(field) else {
            return Ok(());
        };
        if !value.is_finite() {
            return Err(format!(
                "invalid independent source {name}: non-finite {wave} value {field}"
            )
            .into());
        }
        values.push(value);
    }
    if wave == "pwl" || transient.len() > 1 || !inside.is_empty() {
        // Keep the native knot rounding, repeat matching and TD checks.
        // For multiple groups, let the same reader distinguish a single
        // parenthesized operand from an entire list followed by extra fields.
        let literal = |fields: &[&str]| {
            fields
                .chunks(3)
                .all(|opt| matches!(opt, [_, "=", v] if zams_solve::expr::scalar(v).is_ok()))
        };
        if literal(inside) && literal(options) {
            let mut line = super::SpiceLine {
                text: format!("{name} {} {call} {}", pins.join(" "), options.join(" ")),
                source: None,
            };
            super::normalize_spice_units(&mut line)?;
            super::parse_spice_lines(vec![line])?;
        }
    }
    if wave != "pwl" {
        // TD1=0 defaults to the unbound print step. A positive explicit
        // TD2 can only constrain that step once a transient is selected.
        let step = match (wave.as_str(), values.as_slice()) {
            ("exp", [_, _, 0., _, end, ..]) if *end > 0. => *end,
            _ => 1e-12,
        };
        check_values(&wave, &values, step, 1.).map_err(|e| {
            format!(
                "invalid independent source {name} ({}): {e}",
                wave.to_ascii_uppercase()
            )
        })?;
    }
    Ok(())
}

// Multi-argument .func calls use commas. Preserve such calls until
// expansion can resolve the name in the source's lexical scope.
pub(crate) fn possible_sine_function(card: &str) -> bool {
    card.starts_with(['v', 'V', 'i', 'I'])
        && card.contains(',')
        && super::function_calls(card).any(|s| s.eq_ignore_ascii_case("sine"))
}

// Canonicalize only the selected source clause. Leave pins, parameters
// and scalar calls alone. Active cards get full diagnostics on elaboration.
pub(crate) fn normalize_sine_source(card: &mut String) -> bool {
    let (name, args) = split(card);
    if !super::function_calls(args).any(|s| s.eq_ignore_ascii_case("sine")) {
        return false;
    }
    let Ok(clauses) = Clauses::parse(name, args) else {
        return false;
    };
    let Some(first) = clauses.transient.first() else {
        return false;
    };
    let keyword = first.split('(').next().unwrap();
    if !keyword.eq_ignore_ascii_case("sine") {
        return false;
    }
    let start = first.as_ptr() as usize - card.as_ptr() as usize;
    card.remove(start + 3);
    true
}

// SIN and EXP also name unary functions. Check the source fields before
// trying a scalar parse, which would read SIN(0 -1) as subtraction.
pub(crate) fn positional_waveform(fields: &[&str], i: usize) -> bool {
    let word = fields[i];
    let (name, call) = match word.find('(') {
        Some(start) => (&word[..start], Some(&word[start..])),
        None => (word, None),
    };
    let sine = name.eq_ignore_ascii_case("sine")
        && (call.is_some() || fields.get(i + 1).is_some_and(|s| s.starts_with('(')));
    let name = if sine { "sin" } else { name };
    if !is_waveform(name) {
        return false;
    }
    if !name.eq_ignore_ascii_case("sin") && !name.eq_ignore_ascii_case("exp") {
        return true;
    }
    // SIN and EXP can be scalar DC operands. SINE is a waveform even
    // after a bare DC. Still require the call to end at a clause boundary.
    if let Some(prev) = fields[..i].last() {
        if (!sine && prev.eq_ignore_ascii_case("dc"))
            || prev.ends_with(['+', '-', '*', '/', '^', '?', ':', '<', '>', '=', '&', '|'])
        {
            return false;
        }
    }
    let (call, end) = match call {
        Some(call) => (call, i + 1),
        None => match fields.get(i + 1) {
            Some(args) if args.starts_with('(') => (*args, i + 2),
            _ => return true,
        },
    };
    if fields.get(end + 1) != Some(&"=")
        && fields
            .get(end)
            .is_some_and(|s| !s.eq_ignore_ascii_case("ac") && !s.eq_ignore_ascii_case("dc"))
    {
        return false;
    }
    let Some(args) = call.strip_prefix('(').and_then(|s| s.strip_suffix(')')) else {
        return false;
    };
    let Ok(params) = comma_fields(args) else {
        // The outer parentheses can belong to different calls in a sum.
        return false;
    };
    // A standalone operator in sin(0 - 1) is not a positional argument.
    // At header normalization .func calls have not been expanded yet.
    // Check syntax without binding functions or drawing random values.
    params.len() >= 2 && params.iter().all(|s| Expr::check_syntax(s).is_ok())
}

fn voltage_literal(s: &str) -> Option<&str> {
    s.strip_suffix(['V', 'v'])
        .filter(|v| crate::expr::scalar(v).is_ok())
}

// Inspect separators before normalizing voltage units. At most two groups
// enclose a coordinate: the waveform itself and an optional PWL pair.
fn empty_field(args: &str, depth: usize) -> Result<bool> {
    if !args.contains(',') {
        return Ok(false);
    }
    let fields = super::scan_fields(args, super::Fields::Assignments)?;
    if fields.first() == Some(&",")
        || fields.last() == Some(&",")
        || fields.windows(2).any(|w| w == [",", ","])
    {
        return Ok(true);
    }
    if depth > 0 {
        for field in fields {
            if let Some(inner) = field.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                if empty_field(inner, depth - 1)? {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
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
fn take_pwl_options<'a>(
    name: &str,
    fields: &mut Vec<&'a str>,
    file_pwl: bool,
) -> Result<Vec<&'a str>> {
    let mut options = Vec::new();
    if !fields.contains(&"=")
        || !file_pwl
            && !fields.iter().any(|s| {
                s.split_once('(')
                    .map_or(*s, |(k, _)| k)
                    .eq_ignore_ascii_case("pwl")
            })
    {
        return Ok(options);
    }
    for key in ["r", "td"] {
        let Some(range) = super::parameters::unique_assignment(fields, &[key], || {
            format!("invalid independent source {name}: duplicate PWL {key}")
        })?
        else {
            continue;
        };
        let i = range.start;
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

// A parenthesized pin list occupies one grouped field. Keep the original
// suffix for scalar evaluation, including commas inside function arguments.
pub(crate) fn prefix(args: &str) -> Result<([&str; 2], &str)> {
    let fields = super::scan_fields(args, super::Fields::SourcePins)?;
    let mut pins = fields
        .iter()
        .flat_map(|field| super::terminal_fields(field));
    let (Some(p), Some(n), None) = (pins.next(), pins.next(), pins.next()) else {
        return Err("expected two source terminals".into());
    };
    let last = fields.last().unwrap();
    let end = last.as_ptr() as usize - args.as_ptr() as usize + last.len();
    Ok((
        [p, n],
        args[end..].trim_start_matches(|c: char| c.is_whitespace() || c == ','),
    ))
}

// Only top-level fields delimit clauses. In particular, expressions and
// parenthesized waveform parameters can themselves contain the word AC.
pub(super) struct Clauses<'a> {
    pub(super) pins: [&'a str; 2],
    pub(super) dc: Vec<&'a str>,
    transient: Vec<&'a str>,
    pub(super) ac: Vec<&'a str>,
    pub(super) pwl_options: Vec<&'a str>,
    modifiers: Vec<&'a str>,
}

impl<'a> Clauses<'a> {
    fn parse(name: &str, args: &'a str) -> Result<Self> {
        Self::parse_source(name, args, false)
    }

    // FILE binding has already removed the waveform and its path. Keep
    // the same bias, phase and timing grammar as an inline PWL.
    pub(super) fn file(name: &str, args: &'a str) -> Result<Self> {
        let clauses = Self::parse_source(name, args, true)?;
        if !clauses.transient.is_empty() || !clauses.modifiers.is_empty() {
            return Err(format!(
                "invalid independent source {name}: unexpected PWL FILE arguments"
            )
            .into());
        }
        Ok(clauses)
    }

    fn parse_source(name: &str, args: &'a str, file_pwl: bool) -> Result<Self> {
        let (pins, rhs) = prefix(args)?;
        let mut components = comma_fields(rhs)?;
        let mut assigned_ac = false;
        let mut assigned_dc = false;
        for i in (1..components.len()).rev() {
            if components[i] == "="
                && (components[i - 1].eq_ignore_ascii_case("dc")
                    || components[i - 1].eq_ignore_ascii_case("ac"))
            {
                assigned_ac |= components[i - 1].eq_ignore_ascii_case("ac");
                assigned_dc |= components[i - 1].eq_ignore_ascii_case("dc");
                components.remove(i);
            }
        }
        let pwl_options = take_pwl_options(name, &mut components, file_pwl)?;
        // FILE= belongs to the PWL clause in mixed-language decks. Other
        // top-level assignments start the trailing instance options.
        let options = super::assignment_keys(&components)
            .find(|(_, name)| !name.eq_ignore_ascii_case("file"))
            .map_or(components.len(), |(i, _)| i);
        let modifiers = components.split_off(options);
        let mut wave = (0..components.len()).find(|&i| positional_waveform(&components, i));
        let mut ac = Vec::new();
        if let Some(i) = components
            .iter()
            .position(|word| word.eq_ignore_ascii_case("ac"))
        {
            let end = (i + 1..components.len())
                .find(|&j| wave == Some(j) || components[j].eq_ignore_ascii_case("dc"))
                .unwrap_or(components.len());
            ac.extend(components.drain(i..end));
            if assigned_ac && ac.len() == 1 {
                return Err(
                    format!("invalid independent source {name}: missing AC magnitude").into(),
                );
            }
            if let Some(start) = &mut wave {
                if *start >= end {
                    *start -= end - i;
                }
            }
        }
        let (mut dc, transient) = match wave {
            Some(0) => {
                let end = components
                    .iter()
                    .position(|word| word.eq_ignore_ascii_case("dc"))
                    .unwrap_or(components.len());
                (components.split_off(end), components)
            }
            Some(start) => {
                let transient = components.split_off(start);
                (components, transient)
            }
            None => (components, Vec::new()),
        };
        if matches!(dc.as_slice(), [word] if word.eq_ignore_ascii_case("dc")) {
            if assigned_dc {
                return Err("missing DC source value".into());
            }
            if transient.is_empty() {
                // A step can replace an omitted bias just like an explicit zero.
                dc.clear();
            } else {
                // Keep a bare DC distinct from a waveform with no DC clause.
                dc[0] = "0";
            }
        }
        if !transient.is_empty() && empty_field(rhs, 2)? {
            return Err(format!("invalid independent source {name}: empty waveform field").into());
        }
        Ok(Self {
            pins,
            dc,
            transient,
            ac,
            pwl_options,
            modifiers,
        })
    }
}

// PAT expands to a numeric PWL, so its operands need the active point
// and instance bindings before generating any knots.
pub(crate) fn has_pattern(cmd: &str, args: &str) -> bool {
    cmd.starts_with(['v', 'V', 'i', 'I'])
        && args
            .split(|c: char| c.is_whitespace() || matches!(c, ',' | '('))
            .any(|s| s.eq_ignore_ascii_case("pat"))
}

fn pattern(call: &str, scope: &Scope, key: DrawKey) -> Result<String> {
    let args = call[3..].trim();
    let args = args
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or(args);
    let fields = comma_fields(args)?;
    let [high, low, delay, rise, fall, period, bits] = fields[..] else {
        return Err("expected PAT high low delay rise fall period bBITS".into());
    };
    let value = |field, name| scope.value(field, key.named(name));
    crate::cards::commercial::pattern(
        bits.trim_start_matches(['b', 'B']).as_bytes(),
        [value(low, "low")?, value(high, "high")?],
        value(delay, "delay")?,
        value(period, "period")?,
        value(rise, "rise")?,
        value(fall, "fall")?,
        false,
    )
}

// Bind independent clauses in the active instance. AC and DC operands
// have their own keys and must not shift the waveform's group indices.
pub(super) fn scoped_waveform(text: &str, scope: &Scope, key: DrawKey) -> Result<Option<String>> {
    let (name, args) = split(text);
    let clauses = Clauses::parse(name, args)?;
    let Some(first) = clauses.transient.first() else {
        return Ok(None);
    };
    let pat = first
        .get(..3)
        .is_some_and(|s| s.eq_ignore_ascii_case("pat"));
    let ac = clauses.ac.get(1..).unwrap_or_default();
    let literal_ac = ac.iter().all(|s| crate::expr::scalar(s).is_ok());
    if !pat && clauses.dc.is_empty() && literal_ac {
        return Ok(Some(scope.group_values(text, key)?));
    }
    let mut result = format!("{name} {}", clauses.pins.join(" "));
    if !clauses.dc.is_empty() {
        let bias = dc_value(name, &clauses.dc, scope, key)?;
        result.push_str(&format!(" DC {bias:e}"));
    }
    let wave = clauses
        .transient
        .iter()
        .chain(&clauses.pwl_options)
        .copied()
        .collect::<Vec<_>>()
        .join(" ");
    result.push(' ');
    if pat {
        result.push_str(&pattern(&wave, scope, key)?);
    } else {
        result.push_str(&scope.group_values(&wave, key)?);
    }
    if !literal_ac {
        let (mag, phase) = super::ac_values(ac, &scope.env, key)?;
        result.push_str(&format!(" AC {mag:e} {phase:e}"));
    } else if !clauses.ac.is_empty() {
        result.push(' ');
        result.push_str(&clauses.ac.join(" "));
    }
    if !clauses.modifiers.is_empty() {
        result.push(' ');
        result.push_str(&clauses.modifiers.join(" "));
    }
    Ok(Some(result))
}

fn dc_operand(name: &str, fields: &[&str]) -> Result<String> {
    let fields = match fields {
        [dc, rest @ ..] if dc.eq_ignore_ascii_case("dc") => rest,
        other => other,
    };
    match fields {
        [] => Err("missing DC source value".into()),
        [v] if name.starts_with(['v', 'V']) => Ok(voltage_literal(v).unwrap_or(v).to_owned()),
        _ => Ok(fields.join(" ")),
    }
}

fn dc_value(name: &str, fields: &[&str], scope: &Scope, key: DrawKey) -> Result<f64> {
    scope.value(&dc_operand(name, fields)?, key)
}

pub(crate) fn voltage_port_option(word: &str) -> bool {
    [
        "portnum",
        "z0",
        "noise",
        "noisy",
        "noisetemp_k",
        "noisetemp",
    ]
    .iter()
    .any(|key| word.eq_ignore_ascii_case(key))
}

pub(super) fn may_be_port(name: &str, args: &str) -> bool {
    name.starts_with(['v', 'V'])
        && args
            .split(|c: char| c.is_whitespace() || matches!(c, ',' | '='))
            .any(voltage_port_option)
}

// Mixed decks must decide which sources to leave with the native reader
// before the instance parameters are bound. Exclude pins and DC/AC operands.
pub(crate) fn is_voltage_port(name: &str, args: &str) -> bool {
    may_be_port(name, args) && voltage_port_args(args).is_ok_and(|args| args.is_some())
}

// Keep positional port options out of the source clauses when changing
// the drive, whether the change comes from a sweep or a control command.
pub(crate) fn split_voltage_port<'a>(name: &str, args: &'a str) -> Result<(&'a str, Vec<&'a str>)> {
    if may_be_port(name, args) {
        if let Some(port) = voltage_port_args(args)? {
            return Ok(port);
        }
    }
    Ok((args, Vec::new()))
}

fn voltage_port_args(args: &str) -> Result<Option<(&str, Vec<&str>)>> {
    let (_, rhs) = prefix(args)?;
    let mut fields = comma_fields(rhs)?;
    let option = |(i, s): (usize, &&str)| {
        voltage_port_option(s)
            && (i == 0
                || !["=", "dc", "ac"]
                    .iter()
                    .any(|k| fields[i - 1].eq_ignore_ascii_case(k)))
    };
    let Some(start) = fields.iter().enumerate().position(option) else {
        return Ok(None);
    };
    if fields.len() == 1 {
        return Ok(None);
    }
    let end = fields[start].as_ptr() as usize - args.as_ptr() as usize;
    fields.drain(..start);
    Ok(Some((&args[..end], fields)))
}

// PORTNUM or Z0 identifies a voltage port. Noise options may precede
// either one, but cannot turn an ordinary voltage source into a port.
pub(super) fn voltage_port(
    name: &str,
    args: &str,
    scope: &Scope,
    key: DrawKey,
) -> Result<Option<crate::rf::Port>> {
    let Some((source, options)) = voltage_port_args(args)? else {
        return Ok(None);
    };
    let mut rest = options.as_slice();
    let source = Clauses::parse(name, source)?;
    if !source.transient.is_empty() || !source.modifiers.is_empty() {
        return Err(format!("{name}: expected DC and AC clauses before RF port parameters").into());
    }
    let dc = if source.dc.is_empty() {
        0.
    } else {
        dc_value(name, &source.dc, scope, key)?
    };
    let polar = source
        .ac
        .get(1..)
        .map(|fields| super::ac_values(fields, &scope.env, key))
        .transpose()?;
    let mut number = None;
    let mut z0 = None;
    let mut fields = crate::rf::PortNoiseFields::default();
    while let Some((&param, tail)) = rest.split_first() {
        let tail = tail.strip_prefix(&["="]).unwrap_or(tail);
        let (&expr, tail) = tail
            .split_first()
            .filter(|(v, _)| **v != "=")
            .ok_or_else(|| format!("{name}: missing RF port parameter value for {param}"))?;
        let duplicate = if param.eq_ignore_ascii_case("portnum") {
            number
                .replace(crate::rf::positive_integer(
                    scope.value(expr, key.named("num"))?,
                )?)
                .is_some()
        } else if param.eq_ignore_ascii_case("z0") {
            z0.replace(scope.value(expr, key.named("z0"))?).is_some()
        } else {
            fields.set(name, param, expr)?
        };
        if duplicate {
            return Err(format!("{name}: duplicate port parameter {param}").into());
        }
        rest = tail;
    }
    if number.is_none() && z0.is_none() {
        return Err(
            format!("{name}: RF port noise on a voltage source requires portnum or z0").into(),
        );
    }
    let (noise, noisetemp_k) =
        fields.bind(name, |field, expr| scope.value(expr, key.named(field)))?;
    Ok(Some(crate::rf::Port {
        name: name.into(),
        origin: None,
        pins: source.pins.map(str::to_owned),
        number,
        z0: z0.unwrap_or(50.),
        dc,
        noise,
        noisetemp_k,
        spectre: false,
        source_ac: Some(crate::rf::PortDrive { polar }),
    }))
}

#[derive(Clone, Default)]
pub(crate) struct Sources {
    // Symbolic for decks lowered before grid expansion, numeric at a point.
    steps: BTreeMap<String, String>,
    pub(crate) mode: SourceMode,
    sampled: Vec<String>,
}

pub(super) fn step_source(args: &str) -> Option<&str> {
    let header = super::step_header(args)?;
    // Explicit PARAM stays in the parameter namespace, even when
    // an independent source happens to have the same name.
    (!header.explicit_param
        && header
            .name
            .starts_with(['v', 'V', 'i', 'I', 'r', 'R', 'c', 'C', 'l', 'L']))
    .then_some(header.name)
}

#[derive(PartialEq)]
pub(super) enum StepTarget {
    Parameter,
    Source,
    Deferred,
}

fn declared_passive_parameter(block: &Block<'_>, name: &str) -> bool {
    name.starts_with(['r', 'c', 'l'])
        && !block.dc_resistors.contains(name)
        && (block.params.defs.contains_key(name)
            || block
                .literals
                .as_ref()
                .is_some_and(|env| env.contains_key(name)))
}

// Check only authored bare steps, once the passive and its parameter
// definitions are both visible. A .dc resistor axis always names a device.
pub(super) fn checked_step_target(
    block: &Block<'_>,
    name: &str,
    line: &zams_solve::SpiceLine,
) -> Result<StepTarget> {
    let target = step_target(block, name);
    if target == StepTarget::Source
        && declared_passive_parameter(block, name)
        && block.reads_parameter(name)
    {
        return Err(super::located(line, format!(
            "ambiguous .step target {name}: both a passive and a parameter used elsewhere. Use .step param {name} to sweep the parameter"
        )).into());
    }
    Ok(target)
}

// The grid and point passes must agree on bare names. Only a top-level
// element can claim a step, and guards or includes can defer that decision.
pub(super) fn step_target(block: &Block<'_>, name: &str) -> StepTarget {
    let mut depth = 0;
    let mut target = StepTarget::Parameter;
    for line in block.changes.iter().chain(&block.lines) {
        let (cmd, args) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".subckt") {
            depth += 1;
        } else if cmd.eq_ignore_ascii_case(".endif") || cmd.eq_ignore_ascii_case(".ends") {
            depth -= 1;
        } else if cmd.eq_ignore_ascii_case(name) {
            if depth == 0 {
                // Preserve parameterized loads such as CL out 0 {cl/2}.
                // An unrelated declaration must not hide a scalar element.
                let key = crate::cards::lowercase(name);
                if key.starts_with(['r', 'c', 'l']) && !block.dc_resistors.contains(key.as_ref()) {
                    if block.has_deferred_parameters() {
                        return StepTarget::Deferred;
                    }
                    if declared_passive_parameter(block, &key) {
                        if zams_solve::expr::references_parameter(
                            crate::cards::positional_pair(args).2,
                            &key,
                            &block.params.defs,
                        ) {
                            return StepTarget::Parameter;
                        }
                        // Only selected consumers can make a literal passive ambiguous.
                        if block
                            .lines
                            .iter()
                            .chain(&block.changes)
                            .any(|l| split(&l.text).0.eq_ignore_ascii_case(".if"))
                        {
                            return StepTarget::Deferred;
                        }
                    }
                }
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
        Self {
            mode: cards.source_mode(),
            sampled: cards.sampled_sources.clone(),
            ..Self::from_steps(lines)
        }
    }

    pub(crate) fn from_steps<'a>(lines: impl Iterator<Item = &'a str>) -> Self {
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
            ..Self::default()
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
            mode: self.mode,
            sampled: self.sampled.clone(),
        })
    }

    // Lowering applies direct element steps after the card edits. Keep the
    // grid coordinates intact and update only this point's device values.
    pub(super) fn apply_edits(&mut self, edits: &BTreeMap<String, crate::batch_plan::DeviceEdits>) {
        for (name, step) in &mut self.steps {
            if let Some(value) = edits.get(name).and_then(|e| e.value_override(name)) {
                *step = format!("{value:e}");
            }
        }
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
        // Passives wait for the full selected parameter scope.
        if scope.path.is_empty()
            && name.starts_with(['v', 'i'])
            && self.steps.contains_key(name)
            && scope.overrides.remove(name).is_some()
        {
            scope.reset_to_overrides();
        }
    }

    pub(super) fn passive_value(&self, name: &str) -> Option<&str> {
        self.steps.get(name).map(String::as_str)
    }

    pub(crate) fn is_stepped(&self, name: &str) -> bool {
        self.steps.contains_key(name)
    }

    pub(crate) fn has_steps(&self) -> bool {
        !self.steps.is_empty()
    }

    fn check_waveform_step(&self, name: &str) -> Result<()> {
        if self.mode == SourceMode::Waveform && self.is_stepped(&name.to_ascii_lowercase()) {
            return Err(format!(
                "cannot .step waveform source {name} directly, use .step param with a parameterized waveform"
            ).into());
        }
        Ok(())
    }

    // File-backed sources are extracted before lower() sees the rendered deck.
    pub(super) fn file_bias(
        &self,
        name: &str,
        fields: &[&str],
        scope: &Scope,
        key: DrawKey,
    ) -> Result<Option<f64>> {
        if scope.path.is_empty() {
            self.check_waveform_step(name)?;
            if let Some(bias) = self.steps.get(name) {
                if !fields.is_empty() {
                    Expr::check_syntax(&dc_operand(name, fields)?)?;
                }
                return Ok(Some(scope.value(bias, key)?));
            }
        }
        if fields.is_empty() {
            return Ok(None);
        }
        let bias = dc_value(name, fields, scope, key)?;
        Ok((self.mode != SourceMode::Waveform).then_some(bias))
    }

    pub(crate) fn samples(&self, path: &str, name: &str) -> bool {
        self.sampled.iter().any(|target| {
            if path.is_empty() {
                target.eq_ignore_ascii_case(name)
            } else {
                target
                    .strip_prefix(path)
                    .and_then(|s| s.strip_prefix('.'))
                    .is_some_and(|local| local.eq_ignore_ascii_case(name))
            }
        })
    }

    pub(crate) fn lower_sampled(&self, text: &str) -> Result<Option<String>> {
        self.lower_source(text, None, true)
    }

    pub(crate) fn lower(&self, text: &str, top_level: bool) -> Result<Option<String>> {
        let (name, args) = split(text);
        if is_voltage_port(name, args) {
            return Ok(None);
        }
        let bias = (top_level && !self.steps.is_empty())
            .then(|| self.steps.get(&name.to_ascii_lowercase()))
            .flatten();
        self.lower_source(
            text,
            bias.map(String::as_str),
            top_level && self.samples("", name),
        )
    }

    pub(crate) fn lower_swept_dc(
        text: &str,
        key: &str,
        mode: SourceMode,
    ) -> Result<Option<String>> {
        Self {
            mode,
            ..Self::default()
        }
        .lower_source(text, Some(&format!("{{{key}}}")), false)
    }

    fn lower_source(
        &self,
        text: &str,
        bias: Option<&str>,
        sampled: bool,
    ) -> Result<Option<String>> {
        let (name, args) = split(text);
        if !name.starts_with(['v', 'V', 'i', 'I']) {
            return Ok(None);
        }
        let stepped = bias.is_some();
        let (args, port) = if stepped {
            split_voltage_port(name, args)?
        } else {
            (args, Vec::new())
        };
        let Clauses {
            pins,
            dc,
            mut transient,
            ac,
            pwl_options,
            modifiers,
        } = Clauses::parse(name, args)?;
        if stepped && !transient.is_empty() {
            self.check_waveform_step(name)?;
        }
        let voltage_source = name.starts_with(['V', 'v']);
        let normalized = transient
            .first()
            .filter(|_| voltage_source)
            .and_then(|call| voltage_waveform(call));
        if let Some(call) = &normalized {
            transient[0] = call;
        }
        let dc = dc.as_slice();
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
        if has_dc && dc.is_empty() {
            return Err("missing DC source value".into());
        }
        if (stepped || sampled)
            && matches!(dc, [v] if zams_solve::expr::scalar(v).is_ok_and(|x| !x.is_finite()))
        {
            return Err(format!("invalid independent source {name}: non-finite DC value").into());
        }
        if (stepped || sampled) && !dc.is_empty() {
            Expr::check_syntax(&dc.join(" "))?;
        }
        // Without a bias the waveform supplies the operating point too.
        // A dual binding keeps both clauses in the same instance and draw.
        let use_waveform = !sampled
            && (self.mode != SourceMode::Bias || (!stepped && !has_dc))
            && !transient.is_empty();
        if !use_waveform && !transient.is_empty() {
            check_discarded_waveform(name, pins, &transient, &pwl_options)?;
        }
        // A native template can still have symbolic operands. Keep the
        // bias until the reader binds it in each instantiated subcircuit.
        let dc = if stepped { bias.as_slice() } else { dc };
        let bind_dc = use_waveform
            && !dc.is_empty()
            && (self.mode == SourceMode::Both
                || (!stepped && !matches!(dc, [v] if crate::expr::scalar(v).is_ok())));
        let selected = if sampled {
            &["0"][..]
        } else if use_waveform {
            transient.as_slice()
        } else {
            dc
        };
        Ok(Some(format!(
            "{name} {} {}",
            pins.join(" "),
            dc.iter()
                .filter(|_| bind_dc)
                .chain(selected)
                .chain(pwl_options.iter().filter(|_| use_waveform))
                .chain(&ac)
                .chain(&modifiers)
                .chain(&port)
                .copied()
                .collect::<Vec<_>>()
                .join(" ")
        )))
    }
}
