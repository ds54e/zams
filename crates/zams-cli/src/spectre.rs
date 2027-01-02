//! Extend Spectre at the card boundary. The solver's Spectre front end still
//! binds the ordinary instances and elaborates one shared hierarchy.
mod ahdl;
mod alter;
pub(crate) mod amsd;
mod dcmatch;
pub(crate) use dcmatch::MatchCard;
mod fanout;
mod front;
mod input;
pub(crate) use input::{spice_alter_header, MAX_REPLAYED_LINES, REPLAY_OVERHEAD};
mod laplace;
mod mos;
mod mtline;
mod parameters;
pub(crate) mod pwl;
pub(crate) mod sampling;
pub(crate) mod statistics;
mod structural;
mod sweep;

use crate::{
    cards::{split, SourceMode},
    front::views,
    Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Display,
    path::{Path, PathBuf},
};
use zams_solve::{SourceLine, SpiceDeck, SpiceLine, SpiceTemplate, SweepGrid};

// Cards::load_for_analysis constructs its own Cards and calls Template::read
// synchronously. Pass the external config through that call once, before
// Spectre compiles any hierarchy. SPICE can take it after the load instead.
thread_local! {
    static PENDING_CONFIG: std::cell::Cell<Option<views::Config>> = const { std::cell::Cell::new(None) };
}

pub(crate) fn load_with_config(
    config: views::Config,
    load: impl FnOnce() -> Result<crate::cards::Cards>,
) -> Result<crate::cards::Cards> {
    struct Restore(Option<views::Config>);
    impl Drop for Restore {
        fn drop(&mut self) {
            PENDING_CONFIG.set(self.0.take());
        }
    }
    let _restore = Restore(PENDING_CONFIG.replace(Some(config)));
    let mut cards = load()?;
    if let Some(config) = PENDING_CONFIG.take() {
        cards.cosim_config = Some(config);
    }
    Ok(cards)
}

fn merge_config(
    external: Option<views::Config>,
    embedded: Option<(String, SourceLine)>,
) -> Result<Option<views::Config>> {
    let Some((block, origin)) = embedded else {
        return Ok(external);
    };
    let config = external
        .unwrap_or_default()
        .with_embedded_at(&block, &origin.file);
    Ok(Some(config.map_err(|e| located(Some(&origin), e))?))
}

fn fields(s: &str) -> Result<Vec<&str>> {
    let words = crate::front::grouped_fields(s, true)?;
    if !matches!(words.first(), Some(&("ic" | "nodeset"))) || !s.contains(['!', '>', '<']) {
        return Ok(words);
    }
    // At an assignment boundary a trailing !, < or > belongs to the node.
    // Keep comparisons intact in values, including after a spaced operator.
    let mut out: Vec<&str> = Vec::with_capacity(words.len() + 2);
    for word in words {
        if let Some((node, value)) = word.split_once('=').filter(|(node, _)| {
            node.ends_with(['!', '<', '>'])
                && SpiceTemplate::spectre_circuit_name(node)
                && out
                    .last()
                    .is_some_and(|prev| crate::front::option_value_len(&[prev, word]) == 1)
        }) {
            out.extend([node, "="]);
            if !value.is_empty() {
                out.push(value);
            }
        } else {
            out.push(word);
        }
    }
    Ok(out)
}

// On a switch out of SPICE, a '//' or ';' inside a header comment can
// truncate the line before '*/'. Strip complete comments before either
// language reads the header. Keep physical line numbers for diagnostics.
fn switch_headers(src: &str) -> Option<String> {
    if !src.contains("/*") {
        return None;
    }
    let mut lines: Option<Vec<_>> = None;
    let mut block = None;
    for (i, raw) in src.lines().enumerate() {
        let commented = block.is_some();
        if !commented && (!raw.contains("/*") || raw.trim_start().starts_with('*')) {
            continue;
        }
        let header = SpiceTemplate::spectre_line(raw, &mut block, i + 1);
        if !commented && block.is_none() && split(raw).0 == "simulator" && header != raw.trim() {
            let original = || src.lines().map(std::borrow::Cow::Borrowed).collect();
            lines.get_or_insert_with(original)[i] = header;
        }
    }
    lines.map(|v| v.join("\n"))
}

// A block can start after the model type or on the next logical line.
// Braces inside ordinary parameter values belong to the expression parser.
fn bin_header(text: &str) -> Option<(&str, &str, Option<&str>)> {
    let ("model", args) = split(text) else {
        return None;
    };
    let (name, tail) = split(args);
    let (head, body) = tail
        .split_once('{')
        .map_or((tail, None), |(h, b)| (h.trim_end(), Some(b)));
    let (kind, common) = split(head);
    if kind.is_empty() || kind.contains('=') {
        return None;
    }
    if !common.is_empty() && !matches!(fields(common).ok()?.as_slice(), ["type", "=", "n" | "p"]) {
        return None;
    }
    Some((name, head, body))
}

// Both the selected deck and compat's inventory need whole declarations.
// The returned offsets map section and control ranges to the expanded deck.
fn expand_bins<T>(
    lines: &mut Vec<T>,
    native: impl Fn(&T) -> Option<(&str, &SourceLine)>,
    model: impl Fn(String, SourceLine) -> T,
) -> Result<Vec<usize>> {
    if !lines.iter().any(|l| {
        native(l)
            .is_some_and(|(s, _)| s.starts_with('{') || (s.starts_with("model") && s.contains('{')))
    }) {
        return Ok(Vec::new());
    }
    let mut offsets = Vec::with_capacity(lines.len() + 1);
    let mut source = std::mem::take(lines).into_iter().peekable();
    while let Some(line) = source.next() {
        offsets.push(lines.len());
        let Some(((name, head, body), opening)) =
            native(&line).and_then(|(s, at)| Some((bin_header(s)?, at)))
        else {
            lines.push(line);
            continue;
        };
        let separate = source.next_if(|next| {
            body.is_none()
                && native(next).is_some_and(|(s, at)| s.starts_with('{') && at.file == opening.file)
        });
        if separate.is_some() {
            offsets.push(lines.len());
        }
        let Some(body) = body.or_else(|| native(separate.as_ref()?)?.0.strip_prefix('{')) else {
            lines.push(line);
            continue;
        };
        let (kind, common) = split(head);
        let mut bins = Vec::<(String, SourceLine, String)>::new();
        let mut labels = BTreeSet::new();
        let mut ternary = 0usize;
        let mut row = |text: &str, at: &SourceLine| -> Result<bool> {
            // A final '}' can also close a grouped value such as wmax={2*w}.
            let closing = text.strip_suffix('}').and_then(|s| fields(s).ok());
            let closed = closing.is_some();
            let words = match closing {
                Some(words) => words,
                None => fields(text)
                    .map_err(|e| format!("{at}: invalid model brace or expression: {e}"))?,
            };
            let mut words = words.into_iter().peekable();
            while let Some(mut word) = words.next() {
                let (id, tail) = word.split_at(word.bytes().take_while(u8::is_ascii_digit).count());
                let label = if ternary != 0 || id.is_empty() {
                    None
                } else if tail.is_empty() {
                    words.next_if(|w| w.starts_with(':')).map(|w| &w[1..])
                } else {
                    tail.strip_prefix(':')
                };
                if let Some(rest) = label {
                    if !labels.insert(id.to_owned()) {
                        return Err(format!("{at}: duplicate model bin {name}.{id}").into());
                    }
                    bins.push((id.into(), at.clone(), common.into()));
                    word = rest;
                }
                // fields() balances each word, so only top-level operators can span words.
                let (mut depth, mut quote) = (0usize, None);
                for c in word.chars() {
                    match c {
                        _ if quote == Some(c) => quote = None,
                        _ if quote.is_some() => continue,
                        '"' | '\'' => quote = Some(c),
                        '(' | '[' | '{' => depth += 1,
                        ')' | ']' | '}' => depth -= 1,
                        '?' if depth == 0 => ternary += 1,
                        ':' if depth == 0 => ternary = ternary.saturating_sub(1),
                        _ => (),
                    }
                }
                let Some((_, _, params)) = bins.last_mut() else {
                    return Err(format!("{at}: expected numbered bin in model {name}").into());
                };
                params.push(' ');
                params.push_str(word);
            }
            Ok(closed)
        };
        let first = separate
            .as_ref()
            .and_then(&native)
            .map_or(opening, |(_, at)| at);
        let mut closed = row(body, first)?;
        while !closed {
            let next = source.next();
            let Some((text, origin)) = next
                .as_ref()
                .and_then(&native)
                .filter(|(_, at)| at.file == opening.file)
            else {
                return Err(format!("{opening}: unclosed model {name} block").into());
            };
            offsets.push(lines.len());
            closed = row(text, origin)?;
        }
        if bins.is_empty() {
            return Err(format!("{opening}: empty model {name} block").into());
        }
        for (id, origin, params) in bins {
            let values = fields(&params)
                .and_then(|w| parameters::assignments(&w))
                .map_err(|e| format!("{origin}: model {name}.{id}: {e}"))?;
            for key in crate::front::BIN_BOUNDS {
                if !values.iter().any(|(k, _)| k.eq_ignore_ascii_case(key)) {
                    return Err(format!("{origin}: missing {key} on model bin {name}.{id}").into());
                }
            }
            let mut text = format!("model {name}.{id} {kind}");
            for (key, value) in values {
                use std::fmt::Write;
                // Keep a spaced expression or conditional as one SPICE operand.
                if value.contains([' ', '?']) && !value.starts_with(['"', '\'']) {
                    write!(text, " {key}=({value})")?;
                } else {
                    write!(text, " {key}={value}")?;
                }
            }
            lines.push(model(text, origin));
        }
    }
    offsets.push(lines.len());
    Ok(offsets)
}

fn expand_models(lines: &mut Vec<input::Line>) -> Result<Vec<usize>> {
    expand_bins(
        lines,
        |l| (!l.spice).then_some((&l.text, &l.origin)),
        |text, origin| input::Line {
            spice: false,
            ..input::Line::directive(text, origin)
        },
    )
}

// Check the selected hierarchy before unused cells, analyses or alter epochs
// can be filtered out. A language switch need not coincide with a boundary.
fn validate_cells(
    flat: &mut input::Flat,
    inputs: &mut BTreeSet<PathBuf>,
    campaign: Option<&crate::cards::CampaignSources>,
) -> Result<()> {
    let mut stack = Vec::new();
    let mut scope = sweep::ScopeDepth::default();
    let mut units = Vec::new();
    for (index, line) in flat.lines.iter().enumerate() {
        if let Some(args) = line.ahdl_args() {
            let at = &line.origin;
            let unit = flat
                .conditions
                .ahdl
                .load(&at.file, args, inputs, campaign)
                .map_err(|e| format!("{at}: ahdl_include {args}: {e}"))?;
            units.push((index, unit));
            continue;
        }
        let in_block = scope.in_block();
        scope.top_level(line);
        if in_block {
            continue;
        }
        let (cmd, args) = split(&line.text);
        let at = &line.origin;
        if line.opens_cell() {
            let name = crate::front::subckt_name(args);
            if name.is_empty() || name.contains('=') {
                return Err(format!("{at}: missing subckt name").into());
            }
            stack.push((name, at, line.spice));
        } else if line.closes_cell() {
            let Some((name, opening, spice)) = stack.pop() else {
                return Err(format!("{at}: unmatched {cmd}").into());
            };
            // Pure SPICE boundaries already have their own compatibility rules.
            let matches = if line.spice {
                spice || args.eq_ignore_ascii_case(name)
            } else {
                args == name
            };
            if !args.is_empty() && !matches {
                return Err(format!("{at}: expected ends {name} (opened at {opening})").into());
            }
        }
    }
    // Let a still-open table or sweep diagnose its own missing close first.
    if let Some((name, opening, _)) = stack.last().filter(|_| !scope.in_block()) {
        return Err(format!("{opening}: missing ends {name}").into());
    }
    if !units.is_empty() {
        // Check the whole source set before looking up an artifact. Multiple
        // modules expand to separate declarations at the same lexical site.
        let mut offsets = Vec::with_capacity(flat.lines.len() + 1);
        let mut units = units.into_iter().peekable();
        for (i, line) in std::mem::take(&mut flat.lines).into_iter().enumerate() {
            offsets.push(flat.lines.len());
            let Some((_, unit)) = units.next_if(|(index, _)| *index == i) else {
                flat.lines.push(line);
                continue;
            };
            let args = split(&line.text).1;
            unit.request()
                .map_err(|e| format!("{}: ahdl_include {args}: {e}", line.origin))?;
            for (module, declaration) in unit.modules.iter().enumerate() {
                let name = &declaration.name;
                let mut model =
                    input::Line::new(format!("model {name} {name}"), line.origin.clone(), false);
                model.include = Some(std::sync::Arc::new(input::Include::Ahdl {
                    unit: unit.clone(),
                    module,
                }));
                flat.lines.push(model);
            }
        }
        offsets.push(flat.lines.len());
        flat.remap(&offsets);
    }
    Ok(())
}

// Check masters even when the structural reader never selects the statement.
pub(crate) fn check_master(text: &str, declared: impl Fn(&str) -> bool) -> Result<()> {
    let (cmd, args) = split(text);
    use crate::cards::vocabulary::*;
    if lookup(
        cmd.trim_end_matches('{'),
        Dialect::Spectre,
        Scope::Statement,
    )
    .is_some()
        || lookup(
            split(args).0.trim_end_matches('{'),
            Dialect::Spectre,
            Scope::Named,
        )
        .is_some()
        || args.ends_with('{')
        || matches!(cmd, "{" | "}")
    {
        return Ok(());
    }
    if (split(args).0 == "pss" || cmd == "pss" && !args.starts_with('('))
        && !args.replace(' ', "").contains("harms=")
    {
        return Err("unsupported Spectre analysis pss".into());
    }
    let words = fields(text)?;
    if alter::native_analysis(&words).is_some() {
        return Ok(());
    }
    let [_, tail @ ..] = words.as_slice() else {
        return Err(format!("invalid Spectre statement {text}").into());
    };
    let master = front::instance_parts(tail).map_or(split(args).0, |(_, master, _)| master);
    if !front::primitive(master) && !declared(master) {
        return Err(format!("unknown or unsupported Spectre master {master}").into());
    }
    Ok(())
}

// Check scalar syntax without resolving names or sampling the expression.
fn checked_scalar(kind: &str, value: &str) -> Result<String> {
    let expr = front::expression(value)?;
    if let Err(e) = crate::expr::Expr::parse_with_seed(&expr, Some(Default::default())) {
        // The native reader folds long flat sums iteratively. Let the
        // selected reader enforce its own expression depth limit.
        if !e.is::<crate::expr::ExpressionTooDeep>() {
            return Err(format!("invalid {kind} value {value}: {e}").into());
        }
    }
    Ok(expr)
}

// A failed load stops at the first error, possibly before later analyses
// have been selected. Reuse normal lowering for independent statements.
// Leave user masters, file access and parameter binding to the full deck.
pub(crate) fn check_statement(
    text: &str,
    origin: &SourceLine,
    declared: impl Fn(&str) -> bool,
) -> Result<()> {
    use crate::cards::vocabulary::*;
    let (cmd, tail) = split(text);
    let standalone = matches!(cmd, "parameters" | "save" | "ic" | "nodeset");
    if !standalone
        && (lookup(cmd, Dialect::Spectre, Scope::Statement).is_some()
            || tail.is_empty()
            || text.ends_with('{'))
    {
        return Ok(());
    }
    let mut line = input::Line::new(text.into(), origin.clone(), false);
    SpiceTemplate::unescape_spectre_names(&mut line.text);
    let words = fields(&line.text).map_err(|e| located(Some(origin), e))?;
    let [_, args @ ..] = words.as_slice() else {
        return Ok(());
    };
    let independent = match front::instance_parts(args) {
        Some((_, master, _)) if declared(master) => false,
        Some((_, master, params)) if front::primitive(master) => {
            !crate::front::parameters::assignment_keys(&parameter_fields(params)?)
                .any(|(_, key)| key.eq_ignore_ascii_case("file"))
        }
        _ => {
            standalone
                || matches!(args, ["options" | "info", ..])
                || alter::native_analysis(&words).is_some()
        }
    };
    if !independent || sweep::inline_dc(&line)?.is_some() || sampling::needs_binding(&line) {
        return Ok(());
    }
    // These expressions are normally parsed only when binding the point.
    if matches!(cmd, "ic" | "nodeset") && matches!(args, [_, "=", ..]) {
        parameters::visit(args, |_, value| {
            checked_scalar(cmd, &value.join(" ")).map(|_| ())
        })
        .map_err(|e| located(Some(origin), e))?;
    }
    Template::read_lines(
        vec![line],
        origin.file.parent().unwrap_or(Path::new(".")),
        Default::default(),
        None,
        None,
        false,
        &mut Default::default(),
    )
}

// Lower embedded SPICE before handing the mixed hierarchy to the solver.
// Keep native metadata and the physical origin of every expanded vector.
fn lower_spice(lines: &mut Vec<input::Line>, inputs: &mut BTreeSet<PathBuf>) -> Result<bool> {
    // Structural replays and deferred cell-local includes read fresh cards.
    let mut changed = !expand_models(lines)?.is_empty();
    let ac = lines.iter().find_map(|line| {
        let (cmd, args) = split(&line.text);
        (line.spice && cmd.eq_ignore_ascii_case(".ac")).then(|| args.to_owned())
    });
    let mut expanded = vec![];
    for (index, line) in lines.iter_mut().enumerate().filter(|(_, l)| l.spice) {
        if !line.text.starts_with(['.', 'v', 'V', 'i', 'I']) {
            continue;
        }
        let mut card = SpiceLine {
            text: line.text.clone(),
            source: Some(line.origin.clone()),
        };
        if let Some(sources) =
            crate::cards::commercial::lower_card(&mut card, ac.as_deref(), inputs)?
        {
            expanded.push((index, sources));
        }
        crate::front::analysis_cards::compat_options(&mut card)?;
        if line.text != card.text {
            line.text = card.text;
            changed = true;
        }
    }
    changed |= !expanded.is_empty();
    for (i, sources) in expanded.into_iter().rev() {
        let origin = lines[i].origin.clone();
        lines.splice(
            i..=i,
            sources
                .into_iter()
                .map(|s| input::Line::directive(s.text, origin.clone())),
        );
    }
    Ok(changed)
}

// These cards need the CLI stamps even in a mixed hierarchy. Keep the
// native reader for ordinary linear sources and scalar storage elements.
fn spice_device(cmd: &str, args: &str) -> bool {
    match cmd.as_bytes().first().map(u8::to_ascii_lowercase) {
        Some(b'b' | b'k') => true,
        Some(b'v') => crate::front::is_voltage_port(cmd, args),
        Some(b'r') => {
            crate::front::spice_resistance(args) || crate::front::statistical_expression(args)
        }
        Some(b'c' | b'l') => crate::front::spice_storage(cmd, args),
        Some(b'f' | b'h') => {
            crate::front::statistical_expression(args)
                || crate::front::source_prefix(args)
                    .is_ok_and(|(_, tail)| crate::devices::poly::arguments(tail).is_some())
        }
        _ => false,
    }
}

fn spice_advisory(cmd: &str) -> bool {
    use crate::cards::vocabulary::*;
    cmd.strip_prefix('.').is_some_and(|name| {
        spice(&crate::cards::lowercase(name), Scope::Card) == Some(Disposition::Advisory)
    })
}

fn is_parameters(text: &str) -> bool {
    text.split(|c: char| c.is_whitespace() || c == '(').next() == Some("parameters")
}

// Validation and lowering must agree when "options" is a name on another card.
fn option_args<'a>(cmd: &str, args: &'a str) -> Option<&'a str> {
    let ("options", tail) = split(args) else {
        return None;
    };
    (!tail.starts_with('=') && !matches!(cmd, "subckt" | "ends" | "model" | "save" | "global"))
        .then_some(tail)
}

fn temperature_option(args: &str, key: &str) -> Result<Option<String>> {
    let ("options", params) = split(args) else {
        return Ok(None);
    };
    let words = fields(params)?;
    if !matches!(parameter_fields(&words)?.as_ref(), [_, "=", ..]) {
        return Ok(None);
    }
    front::Params::read(&words)?
        .0
        .remove(key)
        .map(|s| front::expression(&s))
        .transpose()
}

// Match the native Spectre expression environment during earlier binding
// passes. Keep the operating temperature symbolic until any sweep overrides
// have been applied. Explicit parameters still shadow the built-ins.
pub(crate) fn expression_temperatures(defs: &mut BTreeMap<String, String>, tnom: Option<&str>) {
    defs.entry("temp".into()).or_insert_with(|| "temper".into());
    defs.entry("tnom".into())
        .or_insert_with(|| tnom.unwrap_or("27").into());
}

fn parameter_group<'a>(words: &[&'a str]) -> Option<&'a str> {
    let [group] = words else { return None };
    group.strip_prefix('(')?.strip_suffix(')')
}

fn parameter_fields<'a, 's>(words: &'a [&'s str]) -> Result<std::borrow::Cow<'a, [&'s str]>> {
    match parameter_group(words) {
        Some(group) => Ok(fields(group)?.into()),
        None => Ok(words.into()),
    }
}

fn error(s: impl Display) -> Box<dyn std::error::Error> {
    s.to_string().into()
}
fn located(
    origin: Option<&SourceLine>,
    e: Box<dyn std::error::Error>,
) -> Box<dyn std::error::Error> {
    match origin {
        Some(o) => error(format!("{o}: {e}")),
        None => e,
    }
}

pub(super) fn number(s: &str) -> Result<f64> {
    number_in(s, None)
}

// Bare numbers use the field's native units. When an explicit unit is
// present, convert its SI exponent before rounding the decimal literal.
fn number_in(s: &str, expected: Option<(&str, i32)>) -> Result<f64> {
    let i = s.trim_end_matches(|c: char| c.is_ascii_alphabetic()).len();
    let suffix = &s[i..];
    let (scale, unit) = ["Ohm", "Hz", "V", "A", "F", "H", "s", "m"]
        .into_iter()
        .filter(|&u| u != "m" || suffix.len() > 1)
        .find_map(|u| suffix.strip_suffix(u).map(|scale| (scale, u)))
        .unwrap_or((suffix, ""));
    let power = match scale {
        "" => 0,
        "T" => 12,
        "G" => 9,
        "M" => 6,
        "k" | "K" => 3,
        "m" => -3,
        "u" => -6,
        "n" => -9,
        "p" => -12,
        "f" => -15,
        "a" => -18,
        _ => return Err(format!("unsupported Spectre scale factor {suffix}").into()),
    };
    let offset = match expected {
        Some((wanted, _)) if !unit.is_empty() && unit != wanted => {
            let wanted = if wanted.is_empty() {
                "a unitless ratio"
            } else {
                wanted
            };
            return Err(format!("unexpected unit {unit} in {s:?}, expected {wanted}").into());
        }
        Some((_, exponent)) if !unit.is_empty() => exponent,
        _ => 0,
    };
    let v = crate::expr::scale_decimal(&s[..i], power - offset)?;
    if !v.is_finite() {
        return Err("non-finite Spectre number".into());
    }
    Ok(v)
}

// File data stays outside the metadata deck. A DC step can replace the
// bias, but only current multiplicity changes this unit waveform sample.
const FILE_WAVEFORM: &str = "PWL(0 1)";

enum Device {
    Laplace(laplace::Filter),
    Xf {
        scale: String,
        paths: [Option<String>; 2],
    },
    Pz {
        source: Option<String>,
        paths: [Option<String>; 2],
    },
    OscProbe,
    HbOutput {
        voltage: bool,
        current: Option<String>,
        input: Option<String>,
    },
    Port {
        spectre: bool,
    },
    Relay {
        lo: f64,
        hi: f64,
        open: f64,
        closed: f64,
    },
    Nport(PathBuf, bool),
    Mos1,
    Mtline,
    File(pwl::Points),
}

#[derive(Clone, PartialEq)]
pub(crate) enum Spacing<T> {
    Native,
    Auto,
    Log,
    Step(T),
}
#[derive(Clone, PartialEq)]
pub(crate) struct FrequencyGrid<T> {
    pub spacing: Spacing<T>,
    pub explicit: Vec<T>,
    pub range: bool,
}
struct DcGrid {
    tag: String,
    top_level: bool,
    origin: SourceLine,
}

fn grid_model(
    deck: &mut SpiceDeck,
    tag: &str,
    analysis: &str,
) -> Result<Option<zams_solve::ModelCard>> {
    let suffix = format!(".{tag}");
    let mut keys = deck
        .models
        .keys()
        .filter(|k| *k == tag || k.ends_with(&suffix));
    let Some(key) = keys.next().cloned() else {
        return Ok(None);
    };
    if keys.next().is_some() {
        return Err(format!("multiple instances of the {analysis} analysis").into());
    }
    Ok(deck.models.remove(&key))
}

impl DcGrid {
    fn bind(&self, deck: &mut SpiceDeck) -> Result<()> {
        let record = if self.top_level {
            deck.models.remove(&self.tag).ok_or("missing DC grid")?
        } else if let Some(record) = grid_model(deck, &self.tag, "dc")? {
            record
        } else {
            return Ok(());
        };
        if let Some((key, _)) = record.strings.first() {
            return Err(format!("DC {key} requires a numeric value").into());
        }
        let values: BTreeMap<_, _> = record.numeric.into_iter().collect();
        for (suffix, axis) in [("", &mut deck.dc), ("2", &mut deck.dc2)] {
            let Some(&lin) = values.get(&format!("lin{suffix}")) else {
                continue;
            };
            if lin < 1.
                || lin.fract() != 0.
                || lin >= (1_u64 << 53) as f64
                || lin >= usize::MAX as f64
            {
                return Err("DC lin requires a representable positive integer step count".into());
            }
            let axis = axis.as_mut().ok_or("missing DC sweep axis")?;
            axis.stop = *values
                .get(&format!("stop{suffix}"))
                .ok_or_else(|| format!("DC stop{suffix} requires a numeric value"))?;
            if axis.start != axis.stop {
                let delta = axis.stop - axis.start;
                axis.step = if delta.is_finite() {
                    delta / lin
                } else {
                    axis.stop / lin - axis.start / lin
                };
                if !axis.step.is_finite() || axis.step == 0. {
                    return Err("unrepresentable DC sweep increment".into());
                }
            }
        }
        Ok(())
    }
}

fn bind_port(
    name: String,
    element: &zams_solve::SpiceElement,
    origin: Option<SourceLine>,
    spectre: bool,
) -> Result<crate::rf::Port> {
    let (params, remaining) = element.args[1..].as_chunks::<2>();
    if !remaining.is_empty() {
        return Err("missing RF port parameter value".into());
    }
    let mut port = crate::rf::Port {
        name,
        origin,
        pins: element
            .nodes
            .clone()
            .try_into()
            .map_err(|_| "expected two port terminals")?,
        number: None,
        z0: 50.,
        dc: 0.,
        noise: None,
        noisetemp_k: zams_solve::RF_T0_K,
        spectre,
        source_ac: None,
    };
    for [key, raw] in params {
        let value = crate::expr::scalar(raw)?;
        match key.as_str() {
            "num" => {
                port.number = Some(
                    crate::rf::positive_integer(value)
                        .map_err(|e| format!("{}: RF port number: {e}", port.name))?,
                )
            }
            "r" => port.z0 = value,
            "dc" => port.dc = value,
            "noise" => port.noise = Some(crate::front::binary_flag(value)?),
            "noisetemp_k" => port.noisetemp_k = value,
            _ => return Err(format!("{}: unexpected RF port operand {key}", port.name).into()),
        }
    }
    Ok(port)
}

struct SpAnalysis {
    origin: SourceLine,
    intervals: bool,
    mixed_mode: bool,
    scale: String,
    ports: Vec<String>,
    noise: Option<bool>,
}

#[derive(Clone, PartialEq)]
pub(crate) struct BatchSelection {
    pub axes: std::sync::Arc<[(String, usize, SourceLine)]>,
    pub points: std::sync::Arc<[usize]>,
}

impl BatchSelection {
    // Rebuilt DC axes are appended after the selected SPICE axes. Each
    // original slot now owns a contiguous curve, including repeated biases.
    pub(super) fn point_width(&self, grid: &SweepGrid) -> usize {
        grid.axes()
            .iter()
            .skip(self.axes.len())
            .map(|(_, values)| values.len())
            .product()
    }

    // Project by slot, not value. A selected arm can insert axes anywhere,
    // and a rebuilt DC curve can add more at the end.
    pub(super) fn contains(
        &self,
        index: usize,
        grid: &SweepGrid,
        rows: Option<&crate::rows::RowAxis>,
    ) -> Result<bool> {
        let point = self.project(index, grid, rows)?;
        Ok(self.points.binary_search(&point).is_ok())
    }

    fn project(
        &self,
        mut index: usize,
        grid: &SweepGrid,
        rows: Option<&crate::rows::RowAxis>,
    ) -> Result<usize> {
        let mut common = self.axes.iter().rev().peekable();
        let mut point = 0;
        let mut stride = 1;
        for (name, values) in grid.axes().iter().rev() {
            if let Some((_, count, site)) = common.next_if(|(axis, ..)| axis == name) {
                if *count != values.len() {
                    return Err(format!("{site}: conditional analysis grid mismatch").into());
                }
                point += (index % count) * stride;
                stride *= count;
            }
            index /= values.len();
        }
        // Native sweep rows are outside the SPICE grid. A paramset still
        // contributes a single slot, regardless of its number of columns.
        for (name, count, site) in common {
            let axis = rows
                .and_then(|r| r.axes().find(|a| a.columns.contains(name)))
                .filter(|a| a.rows.len() == *count)
                .ok_or_else(|| format!("{site}: conditional analysis grid mismatch"))?;
            point += axis.index(index) * stride;
            stride *= count;
        }
        Ok(point)
    }
}

pub(crate) struct BatchAnalysis {
    pub kind: crate::cards::Analysis,
    pub origin: SourceLine,
    // Index of the template compiled for this analysis and its selected arms.
    pub point: Option<usize>,
    pub selection: Option<BatchSelection>,
}

pub struct Template {
    info: InfoCards,
    pub(super) epoch: Option<usize>,
    pub(super) deck_tran: bool,
    variant_by_point: Vec<usize>,
    // A control plot or guarded batch run can cover a subset of the grid.
    pub(super) grid_points: Vec<usize>,
    // Inner axis values in plot point order, frozen at structural selection.
    structural_coordinates: Vec<f64>,
    variants: Vec<Template>,
    // Guarded .control blocks can select different units at each sweep point.
    pub(super) phase_units: Option<std::sync::Arc<crate::cards::PhaseUnits>>,
    pub(super) batch_saves: Option<Box<crate::cards::SaveSet>>,
    pub(super) statistics: Option<std::sync::Arc<statistics::Statistics>>,
    pub(super) rows: Option<crate::rows::RowAxis>,
    pub(super) dc_values: Option<crate::rows::RowAxis>,
    pub(super) mismatch: MatchCard,
    pub(super) sampling: Option<sampling::Layout>,
    pub(super) dc_list: Option<(String, String, SourceLine)>,
    pub(super) dc_inner: Option<String>,
    pub(super) dc_outer: Option<String>,
    noise_origin: Option<SourceLine>,
    pub(super) four: Vec<(String, SourceLine)>,
    pub(super) measurements: Vec<(String, SourceLine, crate::expr::NumberParser)>,
    pub(super) spice_devices: Option<sampling::Hierarchy>,
    pub(super) windings: crate::front::SpiceWindings,
    pub(super) startup: crate::front::Startup,
    sp: Option<SpAnalysis>,
    dc_grids: Vec<DcGrid>,
    has_dc_sweep: bool,
    envlp_tags: Vec<String>,
    hb_tags: Vec<(String, bool)>,
    pac_sources: BTreeMap<String, String>,
    line_meters: BTreeSet<String>,
    grids: Vec<(String, FrequencyGrid<String>, String)>,
    pub(super) dynamic_grid: Option<crate::front::StepGrid>,
    row_text: Option<RowText>,
    inner: SpiceTemplate,
    devices: Option<SpiceTemplate>,
    bindings: BTreeMap<usize, Device>,
    pub(super) osdi: Option<(String, SourceLine)>,
    pub(super) ahdl: BTreeMap<String, std::sync::Arc<ahdl::Unit>>,
    origins: Vec<Option<SourceLine>>,
    names: BTreeMap<usize, InstanceName>,
}

// A batch run can change options that participate in hierarchy expansion,
// including the temperature used by device expressions. Keep the selected
// analysis before lowering, with its original include and command sites.
pub(crate) struct BatchSource {
    lines: Vec<input::Line>,
    dir: PathBuf,
    guarded: Option<GuardedAnalysis>,
}

// A reset may change which devices and includes are active. Share the
// unselected epoch across analyses, retaining each run's original slots.
struct GuardedAnalysis {
    lines: std::sync::Arc<[input::Line]>,
    commands: std::sync::Arc<BTreeSet<crate::cards::IncludeSite>>,
    command: Option<crate::cards::IncludeSite>,
    analysis: alter::BatchAnalysis,
    runs: Vec<(usize, Option<BatchSelection>)>,
}

enum InstanceName {
    Inline,
    Renamed(String, String),
}
const LOWERED: &str = "<translated-spectre>";
pub(crate) const CLI_ORIGIN: &str = "<command line>";
// Keep the lowered cards and source map shared. The solver accepts overrides
// through .step, so append singleton axes for just the requested table row.
struct RowText {
    inner: String,
    devices: Option<String>,
    dir: PathBuf,
}

fn compile_solver(text: &str, dir: &Path, origins: &[Option<SourceLine>]) -> Result<SpiceTemplate> {
    SpiceTemplate::spectre(text, Path::new(LOWERED), dir, &mut BTreeSet::new())
        .map_err(|e| remap(origins, e))?
        .ok_or_else(|| error("missing Spectre language header"))
}

// A batch can bind devices from the guarded circuit while its sweep
// declarations come from the selected arm. Retain the predicates too, since
// they may be the only use of a free .step parameter.
#[derive(Clone, Copy, Default)]
struct Lowering<'a> {
    original: Option<(&'a str, &'a Path)>,
    group: Option<&'a sampling::BatchGroup>,
    guarded: &'a [input::Line],
}

impl<'a> Lowering<'a> {
    fn selected(guarded: &'a [input::Line], group: Option<&'a sampling::BatchGroup>) -> Self {
        Self {
            group,
            guarded,
            original: None,
        }
    }

    fn schedule(self) -> Option<&'a [input::Line]> {
        self.group.map(|g| g.lines.as_slice())
    }

    fn targets(self) -> Option<&'a BTreeSet<String>> {
        self.group.map(|g| &g.grid.targets)
    }

    fn native_sweep(&self, selected: &[input::Line]) -> bool {
        self.group.is_some()
            && selected.iter().any(|line| {
                sweep::header(line).is_some() || matches!(sweep::inline_dc(line), Ok(Some(_)))
            })
    }

    fn rebuilt_dc(&self, selected: &[input::Line]) -> bool {
        self.group.is_some() && (0..selected.len()).any(|i| sweep::is_rebuilt_dc(selected, i))
    }

    fn replay_sweep(&self, selected: &[input::Line]) -> bool {
        self.native_sweep(selected) || self.rebuilt_dc(selected)
    }

    fn guarded_sweep(
        &self,
        analysis: alter::BatchAnalysis,
        origin: &SourceLine,
        selected: &[input::Line],
    ) -> Result<Vec<input::Line>> {
        if let Some((_, _, guarded)) = alter::batch_analyses(self.guarded)?
            .find(|(run, site, _)| *site == origin && run.run == analysis.run)
        {
            return sampling::native_grid(guarded, selected);
        }
        // A deferred file's analysis has no site in the unexpanded deck.
        // Replay its circuit without scheduling the included analyses again.
        if let Some((_, dc)) = selected
            .iter()
            .enumerate()
            .find(|(i, line)| &line.origin == origin && sweep::is_rebuilt_dc(selected, *i))
        {
            let mut guarded = alter::declarations_only(self.guarded.to_vec())?;
            guarded.push(dc.clone());
            return sampling::native_grid(guarded, selected);
        }
        Err(format!("{origin}: native sweep inside a conditional include").into())
    }
}

impl Template {
    pub(super) fn has_deck_transient(&self) -> bool {
        self.deck_tran || self.variants.iter().any(Self::has_deck_transient)
    }

    pub(super) fn has_ahdl(&self) -> bool {
        !self.ahdl.is_empty() || self.variants.iter().any(Self::has_ahdl)
    }

    pub(super) fn dc_source_rows(&self) -> Option<&crate::rows::RowAxis> {
        self.rows.as_ref().filter(|r| r.dc_operating_points)
    }

    // DC emits its own bias column. MC retains the row axis.
    pub(super) fn continue_dc_source(&mut self) {
        if self.dc_source_rows().is_some() {
            self.dc_values = self.rows.take();
            self.has_dc_sweep = true;
            for variant in &mut self.variants {
                variant.continue_dc_source();
            }
        }
    }

    pub fn read(
        src: &str,
        path: &Path,
        dir: &Path,
        cards: &mut crate::cards::Cards,
    ) -> Result<bool> {
        if !input::detected(src, path) {
            return Ok(false);
        }
        if cards.cosim_config.is_none() {
            cards.cosim_config = PENDING_CONFIG.take();
        }
        // A plain SPICE deck may contain arbitrary simulator and function
        // text after .end. Only expand functions for mixed-language input.
        let headers = switch_headers(src);
        let src = headers.as_deref().unwrap_or(src);
        let expanded = crate::front::mixed_functions(src, path)?;
        cards.mixed_functions = expanded.is_some();
        let src = expanded.as_deref().unwrap_or(src);
        let inventory = cards.invocation.sequential || cards.invocation.command == Some("compat");
        let mut flat = input::select(
            src,
            path,
            dir,
            &mut cards.inputs,
            structural::Conditions {
                inventory: inventory.then(Vec::new),
                ..Default::default()
            },
            cards.preloaded.campaign.as_deref(),
            cards.invocation,
        )?;
        let mut overrides = None;
        if flat.lines.iter().any(|l| l.spice) {
            if let Some(cli) = cards.pending_overrides.take() {
                if !flat.conditions.path.is_empty() {
                    return Err("--temp and --set are unsupported in mixed decks with a structural Spectre if".into());
                }
                overrides = Some(flat.apply_overrides(*cli)?);
            }
        }
        if let Some(dc) = &mut cards.cli_dc {
            dc.consumed = sweep::override_inline_dc(&mut flat.lines, &dc.axis)?;
            flat.translated |= dc.consumed;
        }
        sampling::prepare_widths(
            &mut flat.lines,
            cards.analysis.as_deref() == Some("dcmatch"),
        )?;
        let offsets = expand_models(&mut flat.lines)?;
        flat.remap(&offsets);
        let has_alters = flat.lines.iter().any(alter::is_alter);
        // A fixed SPICE guard can be selected once, before either the batch
        // VM or a standalone command inspects the program or its sweeps.
        let deferred = !flat.deferred_controls.is_empty() || flat.guarded_functions;
        let stepped = deferred && structural::spice_guards(&flat.lines, false)?.per_point;
        if deferred && !stepped {
            let native = std::mem::take(&mut flat.conditions.path);
            structural::select_spice_guards(&mut flat, &BTreeMap::new(), cards)?;
            flat.conditions.path = native;
        }
        flat.control.check_sweep(cards.analysis.as_deref())?;
        if let Some(inventory) = flat.conditions.inventory.take() {
            cards.original_cards = inventory;
            expand_bins(
                &mut cards.original_cards,
                |card| (!card.spice).then_some((&card.line.text, card.line.source.as_ref()?)),
                |text, origin| crate::compat::Card {
                    spice: false,
                    line: SpiceLine {
                        text,
                        source: Some(origin),
                    },
                },
            )?;
            if cards.invocation.sequential {
                // Check syntax independently of branch selection. Values and
                // device identities still bind in the selected environment.
                for card in &cards.original_cards {
                    let line = &card.line;
                    let (name, args) = split(&line.text);
                    if name.eq_ignore_ascii_case(".model") {
                        crate::front::validate_model(line, args)?;
                    } else if !card.spice && split(args).0 == "pss" {
                        check_master(&line.text, |_| false)
                            .map_err(|e| crate::front::located(line, e))?;
                    }
                }
            }
        }
        if flat.conditions.path.is_empty() {
            cards.cosim_config = merge_config(cards.cosim_config.take(), flat.amsd.take())?;
        }
        let analysis = cards.analysis.clone().filter(|_| !cards.inventory_sweeps);
        // Older decks use DC sweep blocks to select mismatch bias points.
        let wanted = match analysis.as_deref() {
            Some(k @ ("acmatch" | "dcmatch"))
                if !flat.lines.iter().any(|l| dcmatch::candidate(l) == Some(k)) =>
            {
                Some(if k == "acmatch" { "ac" } else { "dc" })
            }
            other => other,
        };
        if has_alters || !flat.conditions.path.is_empty() {
            flat.control.reject_conditional_reset()?;
        }
        let mut depth = sweep::ScopeDepth::default();
        flat.control.check_temperature_reset(
            flat.lines
                .iter()
                .filter(|l| depth.top_level(l) && l.spice)
                .map(|l| l.text.as_str()),
        )?;
        let guards = if stepped
            || (!cards.invocation.sequential
                && matches!(
                    wanted,
                    Some("ac" | "dc" | "stb" | "xf" | "op" | "tran") | None
                )) {
            structural::spice_guards(&flat.lines, flat.control.resets_temperature())?
        } else {
            Default::default()
        };
        if flat.control.resets_temperature() {
            structural::check_step_temperatures(
                &flat.lines,
                &sweep::top_defaults(&flat.lines)?,
                &flat.control,
            )?;
        }
        // The direct reader owns ordinary device guards, including axes from
        // selected includes and CLI replacements. Materialize separate paths
        // only when the program or an analysis card needs point selection.
        let select_program = (!cards.invocation.sequential || !flat.deferred_controls.is_empty())
            && (flat.control.present || deferred || guards.sweep)
            && !has_alters
            && flat.conditions.path.is_empty();
        if select_program && !guards.per_point && guards.sweep {
            structural::select_spice_guards(&mut flat, &BTreeMap::new(), cards)?;
            flat.conditions.path.clear();
            // A standalone DC command cannot use a sweep absent from the
            // selected arm. Retain the diagnostic at the original card.
            if let Some(at) = guards.dc.as_ref().filter(|_| wanted == Some("dc")) {
                if !flat
                    .lines
                    .iter()
                    .any(|l| l.spice && split(&l.text).0.eq_ignore_ascii_case(".dc"))
                {
                    return Err(format!("{at}: conditional sweep requires batch analysis").into());
                }
            }
        }
        if select_program && guards.per_point {
            if wanted == Some("tran") {
                cards.control = flat.control.clone();
            } else {
                cards.control.present = flat.control.present;
            }
            structural::compile_spice(&flat, dir, wanted, None, cards)?;
            if let Some(overrides) = overrides {
                overrides.validate(cards)?;
            }
            return Ok(true);
        }
        let mut runs = flat.control_runs(wanted);
        let (kind, deck) =
            if !guards.per_point && (flat.control.resets_options() || !runs.is_empty()) {
                // Only a bare run needs to discover deck analyses. XF also
                // needs to know whether it borrows the selected AC grid.
                let needs_deck =
                    wanted == Some("xf") || flat.lines.iter().any(|l| l.text == crate::cards::RUN);
                let selected;
                let lines = if guards.analysis && needs_deck {
                    let mut layout =
                        sampling::Layout::new(&flat.lines, dir, true, &Default::default())?;
                    layout.hierarchy.campaign = cards.preloaded.campaign.clone();
                    selected = layout
                        .expand(BTreeMap::new(), Default::default(), None, &mut cards.inputs)?
                        .0;
                    &selected
                } else {
                    &flat.lines
                };
                Self::active_sweep(lines, &flat.control, wanted)?
            } else {
                (wanted.unwrap_or("op"), false)
            };
        if kind == "tran" && !deck && !guards.per_point {
            flat.skip_deck_runs(&mut runs);
        }
        if cards.invocation.sequential || wanted == Some("tran") {
            cards.control = std::mem::take(&mut flat.control);
        } else {
            cards.control.present = flat.control.present;
            cards.control.units = std::mem::take(&mut flat.control.units);
            cards.control.overrides = std::mem::take(&mut flat.control.overrides);
        }
        // Deferred bare runs may own measurements but execute no transient.
        // Count their outputs only after selecting the point's deck window.
        cards.has_control_output =
            !guards.per_point && runs.iter().any(crate::cards::ControlRun::has_output);
        if runs.len() > 1 {
            parameters::validate(&flat.lines)?;
        } else {
            flat.select_control(&runs, 0)?;
        }
        // Batch needs the analysis kind before lowering sources or selecting
        // sweep rows. Expand overlays once, then bind each declaration in
        // its own environment, just as a single-analysis command would.
        if cards.invocation.sequential
            && flat.conditions.path.is_empty()
            && (cards.control.present
                || flat.lines.iter().any(|l| !l.spice)
                || path
                    .extension()
                    .is_some_and(|ext| ext.eq_ignore_ascii_case("scs")))
        {
            if has_alters {
                alter::batch_epochs(flat, cards, |index, lines, _, _, cards| {
                    Self::compile_batch(lines, dir, Some(index), cards)
                })?;
            } else {
                Self::compile_batch(&flat.lines, dir, None, cards)?;
                if cards.spectre_batch.is_empty() {
                    Self::read_lines(
                        flat.lines,
                        dir,
                        Default::default(),
                        None,
                        wanted,
                        false,
                        cards,
                    )?;
                }
            }
        } else if !flat.conditions.path.is_empty() {
            structural::compile(src, path, dir, wanted, flat, &runs, cards)?;
        } else {
            let control = if kind == "tran" {
                &cards.control
            } else {
                &flat.control
            };
            let direct =
                |lines, epoch, original: Option<(&str, &Path)>, cards: &mut crate::cards::Cards| {
                    sampling::direct(lines, wanted, cards, |lines, source, cards| {
                        let source = Lowering {
                            original: original.filter(|_| source.schedule().is_none()),
                            ..source
                        };
                        Self::read_lines(lines, dir, source, epoch, wanted, false, cards)
                    })
                };
            if runs.len() > 1 {
                for (plot, mut lines) in input::plots(flat.lines, &runs)? {
                    Self::select_options(
                        &mut lines,
                        &cards.control,
                        kind,
                        deck,
                        plot.unwrap_or(0),
                    )?;
                    direct(lines, plot, None, cards)?;
                }
            } else if has_alters {
                alter::epochs(flat, wanted, None, |ordinal, lines, _| {
                    direct(lines, Some(ordinal), None, cards)
                })?;
            } else {
                Self::select_options(&mut flat.lines, control, kind, deck, 0)?;
                direct(
                    flat.lines,
                    None,
                    (!flat.translated).then_some((src, path)),
                    cards,
                )?;
            }
        }
        if kind == "tran" && deck && !guards.per_point {
            for template in &mut cards.spectre {
                if template.variant_by_point.is_empty() {
                    template.deck_tran = true;
                }
            }
        }
        if let Some(overrides) = overrides {
            overrides.validate(cards)?;
        }
        if !cards.invocation.sequential
            && has_alters
            && cards.spectre.is_empty()
            && cards.spectre_batch.is_empty()
        {
            return Err("no matching analysis in Spectre alter epochs".into());
        }
        Ok(true)
    }

    fn batch_point(cards: &crate::cards::Cards, analysis: Option<String>) -> crate::cards::Cards {
        let mut point = crate::cards::Cards {
            analysis,
            invocation: cards.invocation,
            cosim_config: cards.cosim_config.clone(),
            mixed_functions: cards.mixed_functions,
            option_warnings: cards.option_warnings.clone(),
            ..Default::default()
        };
        point.preloaded.campaign = cards.preloaded.campaign.clone();
        point
    }

    fn batch_schedule(
        lines: &[input::Line],
        cards: &mut crate::cards::Cards,
        implicit_op: bool,
    ) -> Result<Vec<sampling::BatchGroup>> {
        let mut groups = sampling::batch_groups(lines, cards, sampling::Mode::Batch)?;
        // If no arm declares an active analysis, use the same selected
        // schedules for the implicit OP. Re-reading the raw deck here
        // would revive inactive steps and includes.
        if implicit_op
            && !groups.is_empty()
            && cards.control.program.is_empty()
            && groups
                .iter()
                .all(|g| alter::batch_analyses(&g.lines).is_ok_and(|a| a.len() == 0))
        {
            crate::front::warn_option_once(
                cards,
                "no analysis declared, computing the operating point".into(),
            );
            for group in &mut groups {
                group.lines.push(input::Line::directive(
                    ".op".into(),
                    lines[0].origin.clone(),
                ));
            }
        }
        Ok(groups)
    }

    fn compile_batch(
        lines: &[input::Line],
        dir: &Path,
        epoch: Option<usize>,
        cards: &mut crate::cards::Cards,
    ) -> Result<()> {
        let alters_parameters = cards
            .control
            .program
            .iter()
            .any(|(_, command)| split(command).0.eq_ignore_ascii_case("alterparam"));
        let vm_edits = alters_parameters
            || cards.control.program.iter().any(|(_, command)| {
                let (name, args) = split(command);
                name.eq_ignore_ascii_case("alter")
                    || name.eq_ignore_ascii_case("option")
                    || name.eq_ignore_ascii_case("options")
                    || name.eq_ignore_ascii_case("set")
                        && crate::front::comma_fields(args).is_ok_and(|fields| {
                            fields
                                .windows(2)
                                .any(|w| w[0].eq_ignore_ascii_case("temp") && w[1] == "=")
                        })
            });
        let guarded = (alters_parameters
            && lines
                .iter()
                .any(|line| line.spice && split(&line.text).0.eq_ignore_ascii_case(".if")))
        .then(|| {
            let commands = cards
                .control
                .program
                .iter()
                .map(|(origin, _)| (origin.file.clone(), origin.line))
                .collect::<BTreeSet<_>>();
            (
                std::sync::Arc::<[input::Line]>::from(lines),
                std::sync::Arc::new(commands),
            )
        });
        Self::batch_analyses(
            lines,
            cards,
            epoch.is_none(),
            |analysis, origin, selected, source, point| {
                point.batch_source = vm_edits.then(|| {
                    std::sync::Arc::new(BatchSource {
                        lines: selected.clone(),
                        dir: dir.into(),
                        guarded: guarded.as_ref().map(|(lines, commands)| GuardedAnalysis {
                            lines: lines.clone(),
                            commands: commands.clone(),
                            command: commands.get(&(origin.file.clone(), origin.line)).cloned(),
                            analysis,
                            runs: source
                                .group
                                .map_or_else(|| vec![(0, None)], |g| g.runs.clone()),
                        }),
                    })
                });
                Self::batch_point_lines(selected, dir, source, epoch, Some(analysis.kind), point)
            },
        )
    }

    fn batch_point_lines(
        lines: Vec<input::Line>,
        dir: &Path,
        source: Lowering<'_>,
        epoch: Option<usize>,
        wanted: Option<&str>,
        cards: &mut crate::cards::Cards,
    ) -> Result<()> {
        // A selected schedule already carries its own point mask. Otherwise
        // rebind device guards to the active options and sweep coordinates.
        if source.schedule().is_none()
            && epoch.is_none()
            && structural::spice_guards(&lines, false)?.per_point
        {
            let flat = input::Flat {
                lines,
                ..Default::default()
            };
            structural::compile_spice(&flat, dir, wanted, epoch, cards)
        } else {
            Self::read_lines(lines, dir, source, epoch, wanted, false, cards)
        }
    }

    fn batch_analyses(
        lines: &[input::Line],
        cards: &mut crate::cards::Cards,
        implicit_op: bool,
        mut compile: impl FnMut(
            alter::BatchAnalysis,
            &SourceLine,
            Vec<input::Line>,
            Lowering<'_>,
            &mut crate::cards::Cards,
        ) -> Result<()>,
    ) -> Result<()> {
        let groups = Self::batch_schedule(lines, cards, implicit_op)?;
        let mut ordered = Vec::<(usize, BatchAnalysis)>::new();
        let mut native = Vec::<(&sampling::BatchGrid, usize, Vec<usize>)>::new();
        let all = [(0, None)];
        for group in groups
            .iter()
            .map(Some)
            .chain(groups.is_empty().then_some(None))
        {
            let source = Lowering::selected(lines, group);
            let schedule = source.schedule().unwrap_or(lines);
            let runs = group.map_or(all.as_slice(), |g| g.runs.as_slice());
            for (analysis, origin, mut selected) in alter::batch_analyses(schedule)? {
                // A native sweep binds the guarded circuit at every row. All
                // arms with the same grid and defaults share its row order
                // and continuation, even if a sibling changes the ordinal.
                let sweep = group.filter(|_| source.native_sweep(&selected));
                if let Some(group) = sweep {
                    let points = runs
                        .iter()
                        .filter_map(|(_, s)| s.as_ref())
                        .flat_map(|s| s.points.iter().copied());
                    if let Some((_, _, union)) = native.iter_mut().find(|(grid, i, _)| {
                        *grid == &group.grid && ordered[*i].1.origin == *origin
                    }) {
                        union.extend(points);
                        continue;
                    }
                    native.push((&group.grid, ordered.len(), points.collect()));
                }
                // A rebuilt DC curve runs inside each SPICE corner. Replay
                // its guards but keep alternating runs in their original order.
                if sweep.is_some() || source.rebuilt_dc(&selected) {
                    selected = source.guarded_sweep(analysis, origin, &selected)?;
                }
                let mut point = Self::batch_point(cards, Some(analysis.kind.into()));
                point.control = std::mem::take(&mut cards.control);
                let compiled = compile(analysis, origin, selected, source, &mut point);
                cards.control = std::mem::take(&mut point.control);
                compiled?;
                // Only lowering knows whether a bare dc inside a sweep became
                // an independent-source scan or a sequence of operating points.
                let mut run = analysis.run;
                if run == crate::cards::Analysis::Dc {
                    for template in &mut point.spectre {
                        template.continue_dc_source();
                    }
                    if !point.spectre.iter().any(|t| t.has_dc_sweep)
                        && !point
                            .lines
                            .iter()
                            .any(|l| split(&l.text).0.eq_ignore_ascii_case(".dc"))
                    {
                        run = crate::cards::Analysis::Op;
                    }
                }
                cards.inputs.append(&mut point.inputs);
                let index = cards.spectre_templates.len();
                cards.spectre_templates.push(point);
                for (order, selection) in runs {
                    ordered.push((
                        *order,
                        BatchAnalysis {
                            kind: run,
                            origin: origin.clone(),
                            point: Some(index),
                            selection: selection.clone(),
                        },
                    ));
                    if sweep.is_some() {
                        break;
                    }
                }
            }
        }
        for (_, i, mut points) in native {
            if let Some(selection) = &mut ordered[i].1.selection {
                points.sort_unstable();
                points.dedup();
                if points.len() == selection.axes.iter().map(|(_, n, _)| n).product::<usize>() {
                    ordered[i].1.selection = None;
                } else {
                    selection.points = points.into();
                }
            }
        }
        ordered.sort_by_key(|(order, _)| *order);
        cards
            .spectre_batch
            .extend(ordered.into_iter().map(|(_, analysis)| analysis));
        Ok(())
    }

    pub(crate) fn with_batch_edits<'a>(
        cards: &mut crate::cards::Cards,
        options: impl Iterator<Item = &'a SpiceLine>,
        replace_temp: bool,
    ) -> Result<Option<Vec<Self>>> {
        let options: Vec<_> = options.collect();
        let params = cards.pending_overrides.take();
        if options.is_empty() && cards.device_edits.is_empty() && params.is_none() {
            return Ok(None);
        }
        let unsupported = || match options.first() {
            Some(first) => crate::front::located(
                first,
                "batch option cannot change a preselected Spectre sweep",
            ),
            None => "alter cannot change a preselected Spectre sweep".into(),
        };
        let [template] = cards.spectre.as_slice() else {
            return Err(unsupported().into());
        };
        let input = cards.batch_source.as_ref().ok_or_else(unsupported)?;
        // Apply reset parameters before selecting guards and binding sweeps,
        // exactly as when loading a mixed deck with scalar overrides.
        let guarded = input.guarded.as_ref().filter(|_| params.is_some());
        let mut flat = input::Flat {
            lines: guarded.map_or_else(|| input.lines.clone(), |g| g.lines.to_vec()),
            ..Default::default()
        };
        let overrides = params
            .map(|values| flat.apply_overrides(*values))
            .transpose()?;
        let mut lines = flat.lines;
        if options.iter().any(|line| split(&line.text).0 == ".temp") {
            // A control temperature replaces the scalar default before binding
            // guards. Only set temp also replaces a temperature step.
            let mut scope = sweep::ScopeDepth::default();
            lines.retain(|line| {
                let (cmd, args) = split(&line.text);
                !(scope.top_level(line)
                    && line.spice
                    && (cmd.eq_ignore_ascii_case(".temp")
                        || replace_temp
                            && cmd.eq_ignore_ascii_case(".step")
                            && crate::front::is_temperature_step(args)))
            });
        }
        for line in &options {
            let origin = line.source.clone().ok_or("missing batch option origin")?;
            lines.push(input::Line::directive(line.text.clone(), origin));
        }
        let mut point = Self::batch_point(cards, cards.analysis.clone());
        point.batch_source.clone_from(&cards.batch_source);
        let groups;
        let (source, mut selected) = if let Some(guarded) = guarded {
            groups = sampling::batch_groups(&lines, &mut point, sampling::Mode::Batch)?;
            // The VM already scheduled these slots. Never silently reuse an
            // old mask if the parameter edit changes the sweep partition.
            let group = if groups.is_empty() && guarded.runs == [(0, None)] {
                None
            } else {
                Some(
                    groups
                        .iter()
                        .find(|g| g.runs == guarded.runs)
                        .ok_or("alterparam changes the conditional sweep schedule")?,
                )
            };
            let source = Lowering::selected(&lines, group);
            // Deck cards can move between arms, but the VM dispatches each
            // explicit .control command by its original source location.
            let selected = guarded.analysis.reselect(source, |origin| {
                guarded.commands.get(&(origin.file.clone(), origin.line))
                    == guarded.command.as_ref()
            })?;
            (source, selected)
        } else {
            (Lowering::default(), lines)
        };
        if let Some(overrides) = &overrides {
            overrides.check_temp_declaration(source.schedule().unwrap_or(&selected))?;
        }
        if !cards.device_edits.is_empty() {
            alter::control_devices(&mut selected, &cards.device_edits)?;
        }
        Self::batch_point_lines(
            selected,
            &input.dir,
            source,
            template.epoch,
            cards.analysis.as_deref(),
            &mut point,
        )?;
        if let Some(overrides) = overrides {
            overrides.validate(&mut point)?;
        }
        let [configured] = point.spectre.as_mut_slice() else {
            return Err(unsupported().into());
        };
        if template.has_dc_sweep {
            configured.continue_dc_source();
        }
        Ok(Some(point.spectre))
    }

    fn select_options(
        lines: &mut Vec<input::Line>,
        control: &crate::cards::ControlState,
        kind: &str,
        deck: bool,
        plot: usize,
    ) -> Result<()> {
        if control.present {
            let discarded = control.discarded_options(kind, deck, plot)?;
            let cells = front::top_masters(lines)?;
            let mut depth = sweep::ScopeDepth::default();
            lines.retain(|l| {
                let top = depth.top_level(l);
                (discarded.is_empty()
                    || !discarded.contains(&(l.origin.file.clone(), l.origin.line)))
                    && (!top
                        || !Self::analysis_kind(l, &cells)
                            .is_some_and(|kind| control.overrides_kind(kind, Some(&l.origin))))
            });
        }
        Ok(())
    }

    fn analysis_kind<'a>(line: &'a input::Line, cells: &BTreeSet<String>) -> Option<&'a str> {
        // A dotted observer such as .meas ac can also appear in a Spectre
        // section. Its second word names the observed analysis.
        if line.spice || line.text.starts_with('.') {
            let (cmd, args) = split(&line.text);
            SpiceTemplate::spice_card_name(cmd, args).strip_prefix('.')
        } else {
            alter::analysis(line, cells)
        }
    }

    fn active_sweep<'a>(
        lines: &[input::Line],
        control: &crate::cards::ControlState,
        wanted: Option<&'a str>,
    ) -> Result<(&'a str, bool)> {
        let cells = front::top_masters(lines)?;
        let mut depth = sweep::ScopeDepth::default();
        Ok(control.active_sweep(
            wanted,
            lines.iter().filter_map(|line| {
                if !depth.top_level(line) {
                    return None;
                }
                let kind = Self::analysis_kind(line, &cells)?;
                Some((kind, Some(&line.origin)))
            }),
        ))
    }

    fn read_lines(
        mut lines: Vec<input::Line>,
        dir: &Path,
        source: Lowering<'_>,
        epoch: Option<usize>,
        wanted: Option<&str>,
        structural: bool,
        cards: &mut crate::cards::Cards,
    ) -> Result<()> {
        // Plot and section selection above still rely on flattened offsets.
        cards
            .control
            .apply_overrides(&mut lines, |line| (&line.text, Some(&line.origin)));
        // Cell-local conditions survive as SPICE guards. The same instance
        // name can denote different masters in different calls or samples.
        let guarded = lines
            .iter()
            .any(|l| l.spice && split(&l.text).0.eq_ignore_ascii_case(".if"));
        let mut swaps = None;
        let mut deferred_views = None;
        if let Some(config) = &cards.cosim_config {
            if guarded && config.needs_hierarchy() {
                deferred_views = Some(Box::new(config.clone()));
            } else if config.needs_hierarchy() {
                let layout = sampling::Hierarchy::new(&lines, Some(&BTreeSet::new()))?;
                let mut plan = crate::front::views::check_spectre(config, &layout)?;
                // Keep the parsed config available for inspection. Report missing
                // implementations when constructing the executable template.
                cards.view_errors.append(&mut plan.unavailable);
                swaps = plan.into_swaps();
            }
        }
        // Alter plans and control runs validate their shared declarations
        // before filtering or materializing individual runs.
        if epoch.is_none() {
            parameters::validate(&lines)?;
        }
        let mut saved = lower_spice(&mut lines, &mut cards.inputs)?;
        let mut depth = sweep::ScopeDepth::default();
        let mut save_all = None;
        let mut first_pins = BTreeSet::new();
        let mut include_currents = true;
        for line in &mut lines {
            let top = depth.top_level(line);
            let (cmd, args) = split(&line.text);
            if line.spice {
                // Leave all other SPICE cards intact for analysis and device binding.
                if !top || !cmd.starts_with('.') {
                    continue;
                }
                let directive = crate::cards::lowercase(cmd);
                if matches!(directive.as_ref(), ".save" | ".print" | ".probe") {
                    crate::cards::SaveSet::add_output(
                        &mut cards.saves,
                        &directive,
                        args,
                        Some(&line.origin),
                        &cards.option_warnings,
                    )?;
                } else if spice_advisory(&directive) {
                    crate::front::warn_option_once(
                        cards,
                        format!("{}: ignoring {cmd}", line.origin),
                    );
                } else {
                    continue;
                }
                line.text.clear();
                saved = true;
                continue;
            }
            if let Some(tail) = option_args(cmd, args) {
                let mut opts = fields(tail)
                    .and_then(|w| front::Params::read(&w))
                    .map_err(|e| located(Some(&line.origin), e))?
                    .0;
                use crate::cards::vocabulary::*;
                for key in ["rforce", "pivrel"] {
                    if let Some(v) = opts.remove(key) {
                        if !number(&v).is_ok_and(|v| v > 0. && v.is_finite()) {
                            return Err(format!(
                                "{}: {key} must be finite and positive",
                                line.origin
                            )
                            .into());
                        }
                        if lookup(key, Dialect::Spectre, Scope::Option)
                            .is_some_and(|r| r.disposition == Disposition::Advisory)
                        {
                            crate::front::warn_option_once(
                                cards,
                                format!("{}: {key} has no Zams solver equivalent", line.origin),
                            );
                        }
                    }
                }
                if let Some(mode) = opts.get("currents") {
                    include_currents = mode != "none";
                }
                if let Some(mode) = opts.remove("save") {
                    match mode.as_str() {
                        "all" | "allpub" => save_all = Some(line.origin.clone()),
                        "selected" => {}
                        _ => return Err(format!("{}: unsupported save={mode}", line.origin).into()),
                    }
                }
                line.text = if opts.is_empty() {
                    String::new()
                } else {
                    format!(
                        "{cmd} options {}",
                        opts.iter()
                            .map(|(k, v)| format!("{k}={v}"))
                            .collect::<Vec<_>>()
                            .join(" ")
                    )
                };
                saved = true;
                continue;
            }
            if cmd != "save" {
                continue;
            }
            if !top || args.is_empty() {
                return Err(format!("{}: expected top-level save NODE ...", line.origin).into());
            }
            for node in args.split_whitespace() {
                let analyses = ["dc", "op", "ac", "tran", "hb", "pss"];
                if let Some((device, pin @ ("1" | "p" | "d" | "g" | "s" | "b"))) =
                    node.rsplit_once(':')
                {
                    if matches!(pin, "1" | "p") {
                        first_pins.insert(device.to_ascii_lowercase());
                    }
                    for analysis in analyses {
                        cards
                            .saves
                            .entry(analysis.into())
                            .or_default()
                            .spectre_terminal(device, pin, &line.origin, analysis);
                    }
                    continue;
                }
                let signal = if node == "*" {
                    "allv".into()
                } else if node.contains([':', '=', '*', '(', ')', ',']) {
                    return Err(format!("{}: unsupported save selector {node}", line.origin).into());
                } else {
                    format!("v({node})")
                };
                for analysis in analyses {
                    cards
                        .saves
                        .entry(analysis.into())
                        .or_default()
                        .control_save(&signal, &line.origin);
                }
            }
            line.text.clear();
            saved = true;
        }
        // A separate options statement can turn off implicit currents.
        // Explicit signal requests, including source terminals, still apply.
        if let Some(origin) = save_all {
            let selector = if include_currents { "all" } else { "allv" };
            for key in ["op", "dc", "tran", "ac", "hb", "pss"] {
                cards
                    .saves
                    .entry(key.into())
                    .or_default()
                    .control_save(selector, &origin);
            }
        }
        lines.retain(|line| !line.text.is_empty());
        // Consume statistics before scanning sweep sources, then remove sweep
        // blocks before DC rebuild validates individual declarations.
        cards.statistics = statistics::Statistics::take(&mut lines)?.map(std::sync::Arc::new);
        // Both native and embedded sources are lowered before DeckPlan can
        // see the assertion monitors. Preserve the drive for their transient.
        let mode = cards.source_mode().with_assertions(
            lines
                .iter()
                .any(|line| line.spice && split(&line.text).0.eq_ignore_ascii_case(".assert")),
        );
        let (rows, mut changed) = sweep::take(
            &mut lines,
            wanted,
            mode,
            source.schedule(),
            cards.invocation.sequential,
            crate::front::analysis_cards::Single::requested(cards),
        )?;
        let dc = sweep::rebuild_dc(&mut lines, wanted)?;
        let axis_guards =
            if let Some(schedule) = source.schedule().filter(|_| rows.is_some() || dc.is_some()) {
                // DC source and resistor operands do not override same-named
                // parameters. Only temperature can change a guard directly.
                let varying = rows
                    .iter()
                    .flat_map(|r| r.parameters())
                    .chain(
                        dc.iter()
                            .flat_map(|d| d.inner.iter().chain(&d.outer_name))
                            .filter(|name| *name == "temp"),
                    )
                    .cloned()
                    .collect();
                Some(Box::new(sampling::AxisGuards::new(
                    source.guarded,
                    varying,
                    schedule,
                    &lines,
                )?))
            } else {
                None
            };
        changed |= dc.is_some();
        changed |= saved;
        for line in &lines {
            if line.spice {
                continue;
            }
            if let Some(left) = line.text.trim_end().strip_suffix('=') {
                let key = left.split_whitespace().next_back().unwrap_or("");
                return Err(format!("{}: missing parameter value for {key}", line.origin).into());
            }
            if line.text.contains(['{', '}']) {
                fields(&line.text).map_err(|e| {
                    format!("{}: invalid Spectre brace or expression: {e}", line.origin)
                })?;
            }
        }
        if let Some(config) = &mut deferred_views {
            config.ground_alias = front::bind_ground_formals(&mut lines)?;
            changed |= config.ground_alias.is_some();
        } else {
            changed |= front::rename_ground_formals(&mut lines)?;
        }
        let (mismatch, has_match) = dcmatch::take(&mut lines, wanted)?;
        changed |= has_match;
        // Use the ordinary SPICE elaborator when the circuit is entirely SPICE.
        // Spectre parameters and statistics can still drive that circuit.
        let mut seen_step = false;
        let spice_extension = rows.is_none()
            && lines.iter().any(|line| {
                let (cmd, args) = split(&line.text);
                if line.spice && cmd.eq_ignore_ascii_case(".step") {
                    let nested = seen_step;
                    seen_step = true;
                    return nested;
                }
                line.spice
                    && (crate::front::startup_directive(cmd, args)
                        || crate::front::has_inline_ic(cmd, args)
                        || sampling::scoped_spice_card(&line.text)
                        || crate::front::dc_list_args(cmd, args).is_some()
                        || cmd.starts_with(['e', 'E', 'g', 'G', 'w', 'W'])
                        || spice_device(cmd, args)
                        || cmd.eq_ignore_ascii_case(".soa")
                        || cmd.eq_ignore_ascii_case(".assert")
                        || cmd.eq_ignore_ascii_case(".meas")
                        || cmd.eq_ignore_ascii_case(".measure"))
            });
        // Keep the mixed template on both initial selection and reset. The
        // selected SPICE cards alone lose native parameters and inactive arms.
        let replay_batch = cards.batch_source.as_ref().is_some_and(|input| {
            input.guarded.is_some()
                || input
                    .lines
                    .iter()
                    .any(|l| !l.spice && is_parameters(&l.text))
        });
        // A structural arm can leave just parameters and SPICE cards. Keep
        // its Spectre layout so a process draw can select a different arm.
        if dc.is_none()
            && epoch.is_none()
            && !replay_batch
            && !(structural
                && (cards.statistics.is_some()
                    || lines.iter().any(|l| {
                        let cmd = split(&l.text).0;
                        l.spice
                            && (cmd.eq_ignore_ascii_case(".step")
                                || cmd.eq_ignore_ascii_case(".temp"))
                    })))
            && (cards.statistics.is_some()
                || has_match
                || spice_extension
                || (cards.batch_source.is_some() && rows.is_none()))
            && lines.iter().any(|l| l.spice)
            && lines.iter().all(|l| l.spice || is_parameters(&l.text))
            && !sweep::requires_temperature_replay(&lines, guarded)
        {
            cards.rows = rows;
            cards.mismatch = mismatch;
            for line in lines {
                let text = if line.spice {
                    line.text
                } else {
                    let args = line.text.trim_start_matches("parameters");
                    fields(args)
                        .and_then(|w| sampling::parameters(&w))
                        .map_err(|e| located(Some(&line.origin), e))?
                };
                cards.lines.push(SpiceLine {
                    text,
                    source: Some(line.origin),
                });
            }
            return Ok(());
        }
        if let Some(rc) = &cards.sens_rc {
            lines.extend(rc.lines.iter().map(|line| {
                input::Line::directive(line.text.clone(), line.source.clone().unwrap())
            }));
            changed = true;
        }
        let device_steps = sweep::bind_steps(&lines, dc.as_ref(), Some(source), mode)?;
        sweep::bind_devices(&mut lines, &device_steps, mode)?;
        changed |= !device_steps.is_empty();
        // Even the first LIST can depend on a structural choice or a draw.
        // Keep the selected schedule's ranges too. Nominal expansion can
        // otherwise restore another arm's bounds.
        let defer_lists = structural
            || cards.statistics.is_some()
            || (dc.is_some() && source.schedule().is_some());
        let dynamic_grid = if lines
            .iter()
            .filter(|line| {
                let cmd = split(&line.text).0;
                line.spice
                    && (cmd.eq_ignore_ascii_case(".step") || cmd.eq_ignore_ascii_case(".temp"))
            })
            .nth(if defer_lists { 0 } else { 1 })
            .is_some()
        {
            let defs = sweep::top_defaults(source.schedule().unwrap_or(&lines))?;
            let grid = sweep::inner_grid(&lines, &defs, rows.as_ref(), defer_lists)?;
            (source.schedule().is_some() || grid.has_lists()).then_some(grid)
        } else {
            None
        };
        let mut sources = crate::front::Sources::new(
            lines
                .iter()
                .filter(|line| line.spice)
                .map(|line| line.text.as_str()),
            cards,
        );
        sources.mode = mode;
        let mut scope = sweep::ScopeDepth::default();
        let mut scoped_global = false;
        for line in &mut lines {
            let top = scope.top_level(line);
            // The solver collects globals before expanding the hierarchy.
            // Select instantiated cells first, including embedded SPICE.
            if !top {
                let cmd = split(&line.text).0;
                scoped_global |= if line.spice {
                    cmd.eq_ignore_ascii_case(".global")
                } else {
                    cmd == "global"
                };
            }
            let replacement = if line.spice {
                sources.lower(&line.text, top)
            } else {
                front::normalize_pins(&line.text)
            };
            if let Some(text) = replacement.map_err(|e| located(Some(&line.origin), e))? {
                line.text = text;
                changed = true;
            }
        }
        if !first_pins.is_empty() {
            let ports = front::port_currents(&lines, &first_pins)?;
            for saves in cards.saves.values_mut() {
                saves.port_currents.clone_from(&ports);
            }
        }
        let mut line_meters = BTreeSet::new();
        if cards.meter_native_lines {
            line_meters = crate::rf::insert_line_meters(
                &mut lines,
                |l| (&l.text, l.spice),
                |l, text| l.text = text,
            );
            changed |= !line_meters.is_empty();
        }
        // A sampled source belongs to one instance, even when multiple
        // instances share its declaration. Bind it during specialization.
        let spice_hierarchy = lines.iter().any(|l| {
            let (cmd, args) = split(&l.text);
            l.spice
                && (crate::cards::commercial::hierarchy_option(cmd, args)
                    || cmd.eq_ignore_ascii_case(".subckt"))
        });
        let conditional = device_steps.iter().any(|(axis, operand)| axis != operand)
            || spice_hierarchy
            || swaps.is_some()
            || scoped_global
            || !cards.sampled_sources.is_empty()
            || guarded
            || lines.iter().any(sampling::needs_binding);
        // Specialization can visit every instance. A view can replace a large
        // cell, so in that case count only the specialized hierarchy.
        if conditional && swaps.is_none() && deferred_views.is_none() {
            fanout::check(&lines)?;
        }
        let mut sampling = (conditional || cards.statistics.is_some())
            .then(|| sampling::Layout::new(&lines, dir, conditional, &sources))
            .transpose()
            .map_err(|cause| {
                // Recover the token or parameter site only on a failed conversion.
                for line in lines.iter().filter(|l| !l.spice) {
                    let check = fields(&line.text).and_then(|w| match w.as_slice() {
                        ["parameters", args @ ..] => sampling::parameters(args),
                        ["subckt", _, tail @ ..] => sampling::parameters(
                            crate::front::parameters::split_assignments(tail).1,
                        ),
                        _ => Ok(String::new()),
                    });
                    if check.is_err_and(|e| e.to_string() == cause.to_string()) {
                        return located(Some(&line.origin), cause);
                    }
                }
                cause
            })?;
        if let Some(layout) = &mut sampling {
            if let Some(schedule) = source.schedule() {
                layout.source_steps = sampling::source_steps(schedule, &sources)?;
            }
            layout.hierarchy.device_steps = device_steps;
            layout.hierarchy.fixed_axes = source.schedule().is_some();
            layout.hierarchy.axis_guards = axis_guards;
            layout.hierarchy.campaign = cards.preloaded.campaign.clone();
            if spice_hierarchy || guarded {
                layout.hierarchy.warnings = Some(cards.option_warnings.clone());
            }
            layout.hierarchy.swaps = swaps;
            layout.hierarchy.deferred_views = deferred_views;
        }
        // Even an unused inline definition needs a primary. Guarded bodies
        // can have alternative primaries and are checked after selection.
        if !guarded {
            input::inline_cells(&mut lines)?;
        }
        let mut windings = Default::default();
        if conditional {
            (lines, windings) = sampling.as_ref().unwrap().expand(
                BTreeMap::new(),
                Default::default(),
                None,
                &mut cards.inputs,
            )?;
            changed = true;
        }
        if let Some(grid) = &dynamic_grid {
            let temp = grid.shape.axes().iter().any(|(k, _)| k == "temp");
            let mut scope = sweep::ScopeDepth::default();
            lines.retain(|line| {
                let cmd = split(&line.text).0;
                !(scope.top_level(line)
                    && line.spice
                    && (cmd.eq_ignore_ascii_case(".step")
                        || (temp && cmd.eq_ignore_ascii_case(".temp"))))
            });
            changed = true;
        }
        if !cards.invocation.sequential {
            // Only the selected hierarchy competes for a single analysis
            // slot. XF borrows the AC slot when it has no grid of its own.
            let dedicated_xf = wanted == Some("xf")
                && Self::active_sweep(&lines, &cards.control, wanted)?.0 == "xf";
            // SPICE permits unrelated AC cards during a DC sweep. Native
            // declarations must still pass the Spectre reader's validation.
            let dc = matches!(wanted, Some("dc" | "dcmatch"));
            let mut depth = sweep::ScopeDepth::default();
            let mut selected =
                crate::front::analysis_cards::Single::requested(cards).with_xf(dedicated_xf);
            let cells = front::top_masters(&lines)?;
            for line in &mut lines {
                if !depth.top_level(line) {
                    continue;
                }
                let Some(kind) = Self::analysis_kind(line, &cells) else {
                    continue;
                };
                // Native DC declarations already check for duplicate sweeps
                // and allow an annotation-only operating point beside one.
                let spice = line.spice || line.text.starts_with('.');
                if spice || kind != "dc" {
                    selected.check_kind(kind, Some(&line.origin))?;
                }
                if ((dedicated_xf || (dc && spice)) && kind.eq_ignore_ascii_case("ac"))
                    || (wanted == Some("op") && kind.eq_ignore_ascii_case("dc"))
                {
                    line.text.clear();
                    changed = true;
                }
            }
            if dedicated_xf || dc || wanted == Some("op") {
                lines.retain(|line| !line.text.is_empty());
            }
        }
        let mut template = Self::compile_lines(
            (lines, windings),
            &mut cards.inputs,
            cards.preloaded.campaign.clone(),
            dir,
            source.original.filter(|_| !changed && sampling.is_none()),
            rows.is_some() || dynamic_grid.is_some(),
            sources.mode,
        )?;
        template.dynamic_grid = dynamic_grid;
        if let Some(dc) = dc {
            template.has_dc_sweep = true;
            template.dc_inner = dc.inner;
            template.dc_outer = dc.outer_name;
        }
        template.line_meters = line_meters;
        template.statistics = cards.statistics.clone();
        // Expansion replaces arguments and defaults with numbers. Inspect the
        // original hierarchy so even an unswept deck can replay those draws.
        template.sampling = sampling.filter(|layout| {
            layout.hierarchy.has_spice_draws()
                || layout
                    .hierarchy
                    .lines
                    .iter()
                    .any(|line| crate::cards::parasitics::candidate(&line.text))
                || cards.statistics.is_some()
                || rows.is_some()
                || !template.grid().axes().is_empty()
        });
        template.mismatch = mismatch;
        template.epoch = epoch;
        template.has_dc_sweep |= rows.as_ref().is_some_and(|r| r.innermost().dc_parameter);
        template.rows = rows;
        cards.spectre.push(template);
        Ok(())
    }

    fn compile_lines(
        (lines, windings): sampling::Expanded,
        inputs: &mut BTreeSet<PathBuf>,
        campaign: Option<std::sync::Arc<crate::cards::CampaignSources>>,
        dir: &Path,
        original: Option<(&str, &Path)>,
        rows: bool,
        mode: SourceMode,
    ) -> Result<Self> {
        let lines = lines.as_slice();
        fanout::check(lines)?;
        let mut changed = false;
        let mut declarations = front::Declarations::new(lines)?;
        declarations.source_mode = mode;
        let mut text = String::from("simulator lang=spectre\n");
        let mut origins = vec![None];
        let mut spice = false;
        let mut names = BTreeMap::new();
        let mut bindings = BTreeMap::new();
        let mut files = pwl::Files::default();
        files.campaign = campaign;
        let mut dc_list = None;
        let mut has_dc_sweep = false;
        let mut noise_origin = None;
        let mut measurements = Vec::new();
        let mut four = Vec::new();
        let mut spice_devices = BTreeSet::new();
        let mut behavior_names = BTreeMap::new();
        let mut device_lines = std::borrow::Cow::Borrowed(lines);
        let shadowed_dc = declarations.shadowed_dc(lines)?;
        for (index, line) in lines.iter().enumerate() {
            if !line.spice {
                if let Some(text) = front::behavior(&line.text, |name, master| {
                    (!declarations.declared(index, master)).then(|| declarations.name(name, 'b'))
                })
                .map_err(|e| located(Some(&line.origin), e))?
                {
                    // These stamps bypass the solver's instance name map.
                    if let Some((internal, external)) = declarations.alias.take() {
                        behavior_names.insert(internal, external);
                    }
                    device_lines.to_mut()[index] =
                        input::Line::directive(text, line.origin.clone());
                    spice_devices.insert(index);
                    changed = true;
                    continue;
                }
            }
            if shadowed_dc.contains(&index) {
                changed = true;
                continue;
            }
            let (name, args) = split(&line.text);
            if let Some((source, fields)) = crate::front::dc_list_args(name, args) {
                // Bind SPICE list expressions alongside .meas once the
                // parameters and random draws for this point are known.
                if !declarations.top_level(index) {
                    return Err(format!("{}: expected a top-level {name}", line.origin).into());
                }
                if dc_list.is_some() {
                    return Err(format!("{}: multiple .dc analysis cards", line.origin).into());
                }
                dc_list = Some((source.to_owned(), fields.to_owned(), line.origin.clone()));
                changed = true;
                continue;
            }
            if line.spice && name.eq_ignore_ascii_case(".four") && declarations.top_level(index) {
                four.push((args.to_owned(), line.origin.clone()));
                changed = true;
                continue;
            }
            if name.eq_ignore_ascii_case(".meas") || name.eq_ignore_ascii_case(".measure") {
                // Measurements are CLI observers. Bind them after the solver
                // resolves the parameters for this sweep point.
                if declarations.top_level(index) {
                    let parse_number = if line.spice {
                        crate::expr::measurement_scalar
                    } else {
                        number
                    };
                    measurements.push((args.to_owned(), line.origin.clone(), parse_number));
                } else if line.spice {
                    spice_devices.insert(index);
                } else {
                    return Err(format!("{}: expected a top-level {name}", line.origin).into());
                }
                changed = true;
                continue;
            }
            let mut card = SpiceLine {
                text: line.text.clone(),
                source: Some(line.origin.clone()),
            };
            let lang = if line.spice {
                if declarations.top_level(index) {
                    crate::front::analysis_cards::check(&card, name, args)?;
                }
                // Check embedded SPICE in the selected instance scope. The
                // solver still owns the .ic clamp and its source location.
                let name = SpiceTemplate::spice_card_name(name, args);
                if name.eq_ignore_ascii_case(".step") {
                    // bind_steps already chose the device operand or parameter.
                    // Preserve native V/I bindings and bare temperature steps.
                    // Adding PARAM to .step temp can target a .param instead.
                    if let Some(step) = crate::front::step_header(args).filter(|s| {
                        !s.explicit_param
                            && !s.name.eq_ignore_ascii_case("temp")
                            && !s.name.starts_with(['v', 'V', 'i', 'I'])
                    }) {
                        let (first, rest) = crate::cards::positional(args);
                        card.text = if first == step.name {
                            format!(".step param {args}")
                        } else {
                            format!(".step {first} param {rest}")
                        };
                    }
                } else if name.eq_ignore_ascii_case(".tran") {
                    let window = declarations
                        .startup
                        .spice(args, Some(&line.origin))
                        .map_err(|e| located(Some(&line.origin), e))?;
                    card.text = format!(".tran {window}");
                } else if crate::front::startup_directive(name, args) {
                    spice_devices.insert(index);
                    if !name.eq_ignore_ascii_case(".ic") {
                        changed = true;
                        continue;
                    }
                }
                crate::front::normalize_spice_units(&mut card)?;
                changed |= card.text != line.text;
                changed |= crate::cards::normalize_dc_voltage_unit(&mut card.text);
                if name.eq_ignore_ascii_case(".noise") {
                    crate::rf::check_noise_card(args)
                        .map_err(|e| located(Some(&line.origin), e))?;
                    noise_origin = Some(line.origin.clone());
                } else if name.eq_ignore_ascii_case(".trannoise") {
                    card.text = crate::sim::noise::spice_options(args, |_, raw| Ok(raw.to_owned()))
                        .map_err(|e| located(Some(&line.origin), e))?;
                    changed = true;
                } else if name.eq_ignore_ascii_case(".hb") {
                    let hb =
                        crate::rf::hb_fields(args).map_err(|e| located(Some(&line.origin), e))?;
                    card.text = declarations.hb(hb);
                    changed = true;
                } else if name.eq_ignore_ascii_case(".sp") {
                    card.text = declarations
                        .spice_sp(args, &line.origin)
                        .map_err(|e| located(Some(&line.origin), e))?;
                    changed = true;
                } else if name.starts_with(['p', 'P']) && !name.eq_ignore_ascii_case("pre_osdi") {
                    let port = crate::rf::spice_port_fields(name, args)
                        .map_err(|e| located(Some(&line.origin), e))?;
                    card.text = declarations.port_instance(name, port, None, false);
                    changed = true;
                } else if name.eq_ignore_ascii_case(".xf") {
                    let (probe, sweep) = args
                        .split_once(')')
                        .ok_or("expected .xf V(out[,ref]) sweep")?;
                    let pins = crate::rf::voltage_nodes(&format!("{probe})"))?;
                    let tag = declarations.grid_name("xf");
                    declarations.grid_card = Some(format!(".model {tag} grid"));
                    card.text = declarations.xf_instance(index, &pins, sweep, &tag)?;
                    changed = true;
                } else if name.eq_ignore_ascii_case(".soa")
                    || name.eq_ignore_ascii_case(".assert")
                    // Top-level saves have already been collected. Bind local
                    // probes in each instance, just like local measurements.
                    || (name.eq_ignore_ascii_case(".save") && !declarations.top_level(index))
                    || spice_device(name, args)
                {
                    spice_devices.insert(index);
                    changed = true;
                    continue;
                } else if name.starts_with(['e', 'E', 'g', 'G']) {
                    changed = true;
                    let Some(text) = declarations
                        .spice_laplace(name, args)
                        .map_err(|e| located(Some(&line.origin), e))?
                    else {
                        spice_devices.insert(index);
                        continue;
                    };
                    card.text = text;
                } else if name.starts_with(['y', 'Y']) {
                    let args = crate::touchstone::spice_args(args)
                        .map_err(|e| located(Some(&line.origin), e))?;
                    card.text = declarations
                        .nport(
                            name,
                            &args.pins.join(" "),
                            args.file,
                            args.multiplier,
                            args.clip,
                            &line.origin,
                        )
                        .map_err(|e| located(Some(&line.origin), e))?;
                    changed = true;
                }
                files.bind(&mut card, inputs)?;
                if let Some((_, points)) = files.source(&card, inputs)? {
                    let (source, m) = crate::cards::take_scalar_option(&card.text, "m")?;
                    let (source, repeat) = crate::cards::take_scalar_option(&source, "r")?;
                    let (source, delay) = crate::cards::take_scalar_option(&source, "td")?;
                    // A mixed-language block elaborates timing expressions in
                    // the SPICE reader, which needs the actual repeat points.
                    let mut wave = if repeat.is_some() || delay.is_some() {
                        pwl::Files::inline(&source, &points)?
                    } else {
                        declarations.device = Some(Device::File(points));
                        format!("{source} {FILE_WAVEFORM}")
                    };
                    for (key, value) in [("r", repeat), ("td", delay), ("m", m)] {
                        if let Some(value) = value {
                            use std::fmt::Write;
                            write!(wave, " {key}={value}")?;
                        }
                    }
                    card.text = wave;
                    changed = true;
                }
                true
            } else if let Some((lang, lowered)) = declarations
                .lower(line, index, inputs, &mut files)
                .map_err(|e| located(Some(&line.origin), e))?
            {
                changed = true;
                card.text = lowered;
                lang
            } else {
                false
            };
            if lang
                && declarations.top_level(index)
                && split(&card.text).0.eq_ignore_ascii_case(".dc")
            {
                has_dc_sweep = true;
            }
            if lang
                && !line.spice
                && (card.text.starts_with(".ic ") || card.text.starts_with(".nodeset "))
            {
                device_lines.to_mut()[index] =
                    input::Line::directive(card.text.clone(), line.origin.clone());
                spice_devices.insert(index);
                if card.text.starts_with(".nodeset ") {
                    continue;
                }
            }
            // The native SPICE reader expects a positional C/L value before IC.
            if line.spice && card.text.starts_with(['c', 'C', 'l', 'L']) && card.text.contains('=')
            {
                if let Some((before, value, after)) =
                    crate::cards::scalar_option(&card.text, &card.text[..1])
                        .map_err(|e| located(Some(&line.origin), e))?
                {
                    card.text = format!("{before}{value}{after}");
                    changed = true;
                }
            }
            // The native reader stamps both devices and binds the inductor
            // current. Bind the capacitor voltage in the CLI instance scope.
            if lang && card.text.starts_with(['c', 'C', 'l', 'L']) && card.text.contains('=') {
                let (name, args) = split(&card.text);
                let (fields, ic) = crate::front::passive_fields(name, args)
                    .map_err(|e| located(Some(&line.origin), e))?;
                if ic.is_some() && name.starts_with(['c', 'C']) {
                    let scalar = format!("{name} {}", fields.join(" "));
                    device_lines.to_mut()[index] =
                        input::Line::directive(card.text, line.origin.clone());
                    spice_devices.insert(index);
                    card.text = scalar;
                    changed = true;
                }
            }
            // Retain the full instance multiplier for PAC and swept mismatch,
            // even when the solver scales replacement DC biases itself.
            if lang
                && declarations.device.is_none()
                && card.text.starts_with(['i', 'I'])
                && (!declarations.top_level(index)
                    || crate::cards::scalar_option(&card.text, "m")?.is_some())
            {
                if !line.spice {
                    device_lines.to_mut()[index] =
                        input::Line::directive(card.text.clone(), line.origin.clone());
                }
                spice_devices.insert(index);
            }
            if lang != spice {
                text.push_str(if lang {
                    "simulator lang=spice\n"
                } else {
                    "simulator lang=spectre\n"
                });
                origins.push(None);
                spice = lang;
            }
            let alias = declarations.alias.take();
            if line.primary {
                names.insert(origins.len() + 1, InstanceName::Inline);
            } else if let Some((internal, external)) = alias {
                names.insert(origins.len() + 1, InstanceName::Renamed(internal, external));
            }
            if let Some(device) = declarations.device.take() {
                bindings.insert(origins.len() + 1, device);
            }
            // The input reader already folded continuations and decoded
            // escapes. Protect a leading name character on the second read.
            if !spice && card.text.starts_with(['+', '-']) {
                text.push('\\');
            }
            text.push_str(&card.text);
            text.push('\n');
            origins.push(Some(line.origin.clone()));
            if let Some(params) = declarations.grid_card.take() {
                if !spice {
                    text.push_str("simulator lang=spice\n");
                    origins.push(None);
                    spice = true;
                }
                for param in params.lines() {
                    text.push_str(param);
                    text.push('\n');
                    origins.push(Some(line.origin.clone()));
                }
            }
        }
        let compile = |src: &str| compile_solver(src, dir, &origins);
        let mut device_text = None;
        // Elaborate terminal bindings and parameters for the devices stamped by
        // the CLI. Omit these instances from the ordinary circuit builder.
        let devices = if bindings.is_empty() {
            None
        } else {
            let metadata = compile(&text)?;
            let filtered = text
                .lines()
                .enumerate()
                .map(|(i, s)| {
                    if bindings.contains_key(&(i + 1)) {
                        ""
                    } else {
                        s
                    }
                })
                .collect::<Vec<_>>()
                .join("\n");
            if rows {
                device_text = Some(text);
            }
            text = filtered;
            Some(metadata)
        };
        let inner = if let Some((src, path)) = original.filter(|_| !changed) {
            origins.clear();
            SpiceTemplate::spectre(src, path, dir, inputs)?
                .ok_or("missing Spectre language header")?
        } else {
            compile(&text)?
        };
        Ok(Self {
            ahdl: declarations.ahdl_units(),
            epoch: None,
            deck_tran: false,
            variant_by_point: vec![],
            grid_points: vec![],
            structural_coordinates: vec![],
            variants: vec![],
            phase_units: None,
            batch_saves: None,
            statistics: None,
            rows: None,
            dc_values: None,
            dynamic_grid: None,
            row_text: rows.then(|| RowText {
                inner: text,
                devices: device_text,
                dir: dir.into(),
            }),
            sampling: None,
            has_dc_sweep: has_dc_sweep || dc_list.is_some(),
            dc_inner: None,
            dc_outer: None,
            dc_list,
            noise_origin,
            measurements,
            four,
            info: declarations.info,
            startup: declarations.startup,
            windings,
            spice_devices: if spice_devices.is_empty() {
                None
            } else {
                let mut hierarchy = sampling::Hierarchy::new(&device_lines, Some(&spice_devices))?;
                hierarchy.behavior_names = behavior_names;
                Some(hierarchy)
            },
            mismatch: MatchCard::default(),
            inner,
            sp: declarations.sp,
            devices,
            bindings,
            osdi: declarations.osdi,
            origins,
            names,
            grids: declarations.grids,
            dc_grids: declarations.dc_grids,
            envlp_tags: declarations.envlp_tags,
            hb_tags: declarations.hb_tags,
            pac_sources: declarations.pac_sources,
            line_meters: BTreeSet::new(),
        })
    }

    // Annotated extractions need the original cards. Mixed decks with
    // scoped SPICE devices replay those cards before native compilation.
    pub(super) fn bind_pins(&mut self, network: &std::sync::Arc<crate::rc::Network>) -> Result<()> {
        let layout = self
            .sampling
            .as_mut()
            .filter(|layout| layout.conditional && layout.replay.is_none())
            .ok_or("this operation requires SPICE source cards")?;
        layout.hierarchy.network = Some(network.clone());
        for variant in &mut self.variants {
            variant.bind_pins(network)?;
        }
        Ok(())
    }

    // Both the sampled parameter hierarchy and the SPICE devices omitted
    // from the native deck can require a fresh expansion on each MC trial.
    pub(super) fn has_spice_draws(&self) -> bool {
        self.sampling
            .iter()
            .map(|layout| &layout.hierarchy)
            .chain(&self.spice_devices)
            .any(sampling::Hierarchy::has_spice_draws)
            || self.variants.iter().any(Self::has_spice_draws)
    }

    pub(super) fn at_point(&self, point: usize) -> &Self {
        match self.variant_by_point.get(point) {
            Some(&index) if index > 0 => &self.variants[index - 1],
            _ => self,
        }
    }
    pub fn grid(&self) -> &SweepGrid {
        self.dynamic_grid
            .as_ref()
            .map_or_else(|| self.inner.grid(), |g| &g.shape)
    }
    pub(super) fn coordinates(
        &self,
        point: usize,
        index: usize,
        mut bindings: BTreeMap<String, f64>,
    ) -> Result<BTreeMap<String, f64>> {
        if !self.structural_coordinates.is_empty() {
            let axes = self.grid().axes();
            let offset = point * axes.len();
            bindings.extend(
                axes.iter()
                    .zip(&self.structural_coordinates[offset..])
                    .map(|((name, _), &value)| (name.clone(), value)),
            );
            return Ok(bindings);
        }
        if let Some(grid) = &self.dynamic_grid {
            return grid.spectre_coordinates(index, bindings);
        }
        bindings.extend(self.inner.grid().coordinates(index)?);
        Ok(bindings)
    }
    pub fn point(
        &self,
        i: usize,
        bindings: &BTreeMap<String, f64>,
        extra: &mut Vec<crate::devices::LocatedExtra>,
        rf: &mut crate::rf::Deck,
    ) -> Result<SpiceDeck> {
        rf.noise_origin = self.noise_origin.clone();
        let mut suffix = String::new();
        if self.row_text.is_some() {
            use std::fmt::Write;
            suffix.push_str("\nsimulator lang=spice\n");
            let grid = self.dynamic_grid.as_ref();
            for (name, value) in bindings {
                let prefix = if grid.is_some_and(|g| g.source_steps.contains(name))
                    || (name == "temp" && !grid.is_some_and(|g| g.explicit_temp))
                {
                    ""
                } else {
                    "param "
                };
                writeln!(suffix, ".step {prefix}{name} list {value:e}")?;
            }
        }
        let point = |base: &SpiceTemplate, text: Option<&str>| -> Result<SpiceDeck> {
            let bound;
            let template = if let Some((src, row)) = text.zip(self.row_text.as_ref()) {
                bound = compile_solver(&[src, &suffix].concat(), &row.dir, &self.origins)?;
                &bound
            } else {
                base
            };
            template
                .point(i)
                .map_err(|e| remap(&self.origins, crate::front::analysis_cards::diagnostic(e)))
        };
        if let Some(devices) = &self.devices {
            let metadata = point(
                devices,
                self.row_text.as_ref().and_then(|t| t.devices.as_deref()),
            )?;
            let scale = mos::scale(&metadata)?;
            for (ordinal, element) in metadata.elements().iter().enumerate() {
                let Some(line) = element.location.as_ref().map(|loc| loc.line) else {
                    continue;
                };
                let Some(device) = self.bindings.get(&line) else {
                    continue;
                };
                let origin = self.origins.get(line.saturating_sub(1)).cloned().flatten();
                let at = |msg: String| located(origin.as_ref(), error(msg));
                let (model, params) = element
                    .args
                    .split_first()
                    .ok_or_else(|| at(format!("missing operands for {}", element.name)))?;
                let model_card = || {
                    metadata
                        .models
                        .get(model)
                        .ok_or_else(|| at(format!("missing model {model} for {}", element.name)))
                };
                let scoped = |name: &String| match element.name.rsplit_once('.') {
                    Some((path, _)) => format!("{path}.{name}"),
                    None => name.clone(),
                };
                let probe_pins = |paths: &[Option<String>; 2]| -> Result<[String; 2]> {
                    let [p, n] = element.nodes.as_slice() else {
                        return Err("expected two output terminals".into());
                    };
                    let pin = |node: &String, path: &Option<String>| {
                        path.as_ref().map_or_else(|| node.clone(), scoped)
                    };
                    Ok([pin(p, &paths[0]), pin(n, &paths[1])])
                };
                let stamp = match device {
                    Device::Laplace(filter) => filter
                        .bind(
                            self.original(line, &element.name)
                                .unwrap_or_else(|| element.name.clone()),
                            element,
                        )
                        .map_err(|e| located(origin.as_ref(), e))?,
                    Device::Mtline => {
                        let name = self
                            .original(line, &element.name)
                            .unwrap_or_else(|| element.name.clone());
                        rf.lines.push(
                            mtline::bind(name, element, model_card()?, origin.clone())
                                .map_err(|e| located(origin.as_ref(), e))?,
                        );
                        continue;
                    }
                    Device::Nport(file, clip) => {
                        rf.nports.push(crate::touchstone::Instance {
                            clip: *clip,
                            name: self
                                .original(line, &element.name)
                                .unwrap_or_else(|| element.name.clone()),
                            file: file.clone(),
                            multiplier: match params {
                                [] => 1.,
                                [key, value] if matches!(key.as_str(), "m" | "$mfactor") => {
                                    crate::expr::scalar(value)
                                        .map_err(|e| located(origin.as_ref(), e))?
                                }
                                _ => return Err("unexpected nport operand".into()),
                            },
                            pins: element.nodes.clone(),
                            origin: origin.ok_or("missing nport origin")?,
                        });
                        continue;
                    }
                    Device::OscProbe => {
                        let [p, n] = &element.nodes[..] else {
                            return Err("expected two oscillator probe terminals".into());
                        };
                        if rf
                            .osc_probe
                            .replace(crate::rf::voltage_label([p.clone(), n.clone()]))
                            .is_some()
                        {
                            return Err("multiple oscillator probe instances".into());
                        }
                        continue;
                    }
                    Device::HbOutput {
                        voltage,
                        current,
                        input,
                    } => {
                        let (scope, tag) = model.split_at(model.rfind('.').map_or(0, |i| i + 1));
                        let scoped = |s: &String| format!("{scope}{s}");
                        let probe = if *voltage {
                            let [p, n] = &element.nodes[..] else {
                                return Err("expected two HB output terminals".into());
                            };
                            Some(crate::rf::voltage_label([p.clone(), n.clone()]))
                        } else {
                            current.as_ref().map(|s| format!("i({})", scoped(s)))
                        };
                        if rf
                            .hb_outputs
                            .insert(tag.into(), (probe, input.as_ref().map(scoped)))
                            .is_some()
                        {
                            return Err("multiple instances of the HB readout".into());
                        }
                        continue;
                    }
                    Device::Pz { source, paths } => {
                        let input = source.as_ref().map(scoped);
                        let output = probe_pins(paths)?;
                        let card = crate::analysis::pz::Card::named(output, input);
                        if rf.pz.replace(card).is_some() {
                            return Err(located(
                                origin.as_ref(),
                                error("multiple .pz analysis cards"),
                            ));
                        }
                        continue;
                    }
                    Device::Xf { scale, paths } => {
                        let get = |key: &str| {
                            let pair = params
                                .as_chunks::<2>()
                                .0
                                .iter()
                                .find(|p| p[0] == key)
                                .ok_or_else(|| format!("missing XF {key}"))?;
                            crate::expr::scalar(&pair[1])
                        };
                        rf.set_xf(
                            probe_pins(paths)?,
                            crate::rf::sweep(scale, get("count")?, get("start")?, get("stop")?)?,
                        )?;
                        continue;
                    }
                    Device::Relay {
                        lo,
                        hi,
                        open,
                        closed,
                    } => {
                        let name = self
                            .original(line, &element.name)
                            .unwrap_or_else(|| element.name.clone());
                        let multiplier = match params {
                            [] => 1.,
                            [key, value] if matches!(key.as_str(), "m" | "$mfactor") => {
                                crate::expr::scalar(value)?
                            }
                            _ => return Err("unexpected relay operand".into()),
                        };
                        crate::devices::Relay::bind(
                            name,
                            &element.nodes,
                            [*lo, *hi],
                            [*closed, *open],
                            multiplier,
                        )
                        .map_err(|e| located(origin.as_ref(), e))?
                    }
                    Device::Port { spectre } => {
                        let name = self
                            .original(line, &element.name)
                            .unwrap_or_else(|| element.name.clone());
                        let port = bind_port(name, element, origin.clone(), *spectre)
                            .map_err(|e| located(origin.as_ref(), e))?;
                        rf.ports.push(port);
                        continue;
                    }
                    Device::Mos1 => mos::device(
                        self.original(line, &element.name)
                            .unwrap_or_else(|| element.name.clone()),
                        element,
                        model_card()?,
                        metadata.options.get("gmin").map(String::as_str),
                        scale,
                    )
                    .map_err(|e| located(origin.as_ref(), e))?,
                    Device::File(points) => {
                        let [bias @ .., wave, _, sample] = element.args.as_slice() else {
                            return Err("missing file waveform sample".into());
                        };
                        if wave != "pwl" {
                            return Err("expected file waveform metadata".into());
                        }
                        let dc = if bias.is_empty() {
                            None
                        } else {
                            Some(
                                crate::deck::dc_source_value(bias)
                                    .ok_or("invalid file waveform bias")?,
                            )
                        };
                        let multiplier = crate::expr::scalar(sample)?;
                        crate::devices::Extra::FileSource {
                            multiplier,
                            name: self
                                .original(line, &element.name)
                                .unwrap_or_else(|| element.name.clone()),
                            voltage: element.kind == 'v',
                            pins: element
                                .nodes
                                .clone()
                                .try_into()
                                .map_err(|_| "expected two source terminals")?,
                            delay: 0.,
                            repeat: None,
                            points: pwl::scaled(points.clone(), multiplier)?,
                            ac: element.ac.unwrap_or_default(),
                            polar: metadata.ac_polar(ordinal),
                            dc,
                            keep_waveform: dc.is_some(),
                        }
                    }
                };
                extra.push((stamp, origin));
            }
        }
        let mut deck = point(
            &self.inner,
            self.row_text.as_ref().map(|t| t.inner.as_str()),
        )?;
        if mos::scale(&deck)? != 1. && deck.elements().iter().any(|e| e.kind == 'm') {
            return Err(
                "mixed-language .options scale is unsupported for native or OSDI MOS instances"
                    .into(),
            );
        }
        // The generated local names are unique across the input. A subcircuit
        // can contribute several instances of the same meter to the solver.
        if !self.line_meters.is_empty() {
            for element in deck.elements() {
                if element.kind == 'v'
                    && self
                        .line_meters
                        .contains(element.name.rsplit('.').next().unwrap())
                {
                    rf.line_meter_sources.insert(element.name.clone());
                }
            }
        }
        // These are per-copy phasors. The periodic drive applies the full
        // current multiplier after hierarchy and file-source binding.
        if !self.pac_sources.is_empty() {
            let mut pac_models = Vec::new();
            for (key, record) in &deck.models {
                let (scope, tag) = key.split_at(key.rfind('.').map_or(0, |i| i + 1));
                let Some(source) = self.pac_sources.get(tag) else {
                    continue;
                };
                let param = |key: &str| {
                    crate::deck::first_numeric(record, key)
                        .ok_or_else(|| error(format!("PAC source requires numeric {key}")))
                };
                let magnitude = param("mag")?;
                let (sin, cos) = (param("phase")? % 360.).to_radians().sin_cos();
                let source = zams_solve::escape_spice_name(source);
                rf.pac_sources.insert(
                    format!("{scope}{source}"),
                    zams_solve::Complex64::new(magnitude * cos, magnitude * sin),
                );
                pac_models.push(key.clone());
            }
            for key in pac_models {
                deck.models.remove(&key);
            }
        }
        for tag in &self.envlp_tags {
            let Some(record) = grid_model(&mut deck, tag, "envlp")? else {
                continue;
            };
            if rf.envlp.is_some() {
                return Err("multiple envlp analysis cards".into());
            }
            if let Some((key, _)) = record.strings.first() {
                return Err(format!("envlp requires numeric {key}").into());
            }
            let number = |key| crate::deck::first_numeric(&record, key);
            rf.envlp = Some(crate::rf::EnvelopeCard {
                grid: crate::rf::carrier_grid(
                    number("fund").ok_or("missing envlp fund")?,
                    number("harmonics").ok_or("missing envlp harmonics")?,
                )?,
                stop: number("stop").ok_or("missing envlp stop")?,
                step: number("step"),
                min_step: number("minstep"),
                max_step: number("maxstep"),
                atol: number("abstol"),
                rtol: number("reltol"),
            });
        }
        for (tag, autonomous) in &self.hb_tags {
            if let Some(record) = grid_model(&mut deck, tag, "hb")? {
                if let Some((key, _)) = record.strings.first() {
                    return Err(format!("HB requires numeric {key}").into());
                }
                let number = |key| crate::deck::first_numeric(&record, key);
                let grid = if *autonomous && record.numeric.is_empty() {
                    None
                } else {
                    Some((
                        number("fund").ok_or("HB requires numeric fund")?,
                        number("harmonics").ok_or("HB requires numeric harmonics")?,
                    ))
                };
                rf.set_hb(grid, *autonomous)?;
                if let Some(f2) = number("fund2") {
                    if !f2.is_finite() || f2 <= 0. {
                        return Err("HB requires a finite positive second fundamental".into());
                    }
                    rf.fund2 = Some(f2);
                    rf.harmonics2 = number("harmonics2")
                        .map(crate::rf::positive_integer)
                        .transpose()?;
                }
            }
        }
        for grid in &self.dc_grids {
            grid.bind(&mut deck)
                .map_err(|e| located(Some(&grid.origin), e))?;
        }
        Ok(deck)
    }
    pub fn frequency_grids(
        &self,
        deck: &mut SpiceDeck,
        rf: &mut crate::rf::Deck,
    ) -> Result<BTreeMap<String, FrequencyGrid<f64>>> {
        let mut grids = BTreeMap::new();
        for (analysis, spec, tag) in &self.grids {
            let mut values = BTreeMap::new();
            if !tag.is_empty() {
                let Some(record) = grid_model(deck, tag, analysis)? else {
                    continue;
                };
                if let Some((key, _)) = record.strings.first() {
                    return Err(format!("{analysis} {key} requires a numeric value").into());
                }
                values.extend(record.numeric);
            }
            let number = |key: &str| {
                values
                    .get(key)
                    .copied()
                    .ok_or_else(|| error(format!("invalid {analysis} frequency parameter {key}")))
            };
            if matches!(
                analysis.as_str(),
                "hbac" | "hbxf" | "hbnoise" | "pnoise" | "qpac" | "qpxf"
            ) {
                let scale = ["lin", "oct", "dec"]
                    .into_iter()
                    .find(|s| values.contains_key(*s))
                    .ok_or("missing HBAC sweep scale")?;
                let sweep =
                    crate::rf::sweep(scale, number(scale)?, number("start")?, number("stop")?)?;
                let integer = |key, lo, hi| -> Result<Option<i32>> {
                    values
                        .get(key)
                        .map(|&v| {
                            if v.fract() != 0. || !(lo..=hi).contains(&v) {
                                return Err(format!(
                                    "{analysis} {key} requires an integer in {lo}..={hi}"
                                )
                                .into());
                            }
                            Ok(v as i32)
                        })
                        .transpose()
                };
                let limit = integer("maxsideband", 0., 31.)?.map(|v| v as usize);
                if analysis == "hbac" {
                    if rf.hbac.replace(sweep).is_some() {
                        return Err("multiple HBAC analysis cards".into());
                    }
                    rf.max_sideband = limit;
                } else {
                    let (probe, source) = rf.hb_outputs.remove(tag).ok_or("missing HB readout")?;
                    let card = crate::rf::HbReadout {
                        flicker: values.get("flicker").map(|&v| v == 1.),
                        sweep,
                        limit,
                        probe,
                        source,
                        reference: integer("refsideband", -31., 31.)?,
                        reference2: integer("refsideband2", -31., 31.)?,
                        limit2: integer("maxsideband2", 0., 31.)?.map(|v| v as usize),
                    };
                    if rf.hb_readouts.insert(analysis.clone(), card).is_some() {
                        return Err(format!("multiple {analysis} analysis cards").into());
                    }
                }
            }
            if analysis == "sp" {
                let sp = self.sp.as_ref().ok_or("missing SP analysis")?;
                // Spectre lin/log count intervals. Params::sweep adds one
                // endpoint, so a zero interval count would look like one point.
                let count = number("count")?;
                if sp.intervals && count == 1. {
                    return Err(format!(
                        "{}: SP interval count must be a positive integer",
                        sp.origin
                    )
                    .into());
                }
                let sweep = crate::rf::sweep(&sp.scale, count, number("start")?, number("stop")?)
                    .map_err(|e| format!("{}: SP sweep count: {e}", sp.origin))?;
                rf.set_sweep(sweep, Some(sp.origin.clone()))?;
                rf.selection.clone_from(&sp.ports);
                rf.noise = values
                    .get("noise")
                    .copied()
                    .map(crate::rf::noise_selector)
                    .transpose()
                    .map_err(|e| located(Some(&sp.origin), e))?
                    .or(sp.noise);
                rf.mixed_mode = sp.mixed_mode;
            }
            let spacing = match &spec.spacing {
                Spacing::Step(_) => Spacing::Step(number("step")?),
                Spacing::Native => Spacing::Native,
                Spacing::Log => Spacing::Log,
                Spacing::Auto => Spacing::Auto,
            };
            let mut explicit = (0..spec.explicit.len())
                .map(|i| number(&format!("f{i}")))
                .collect::<Result<Vec<_>>>()?;
            explicit.sort_by(f64::total_cmp);
            explicit.dedup();
            grids.insert(
                analysis.clone(),
                FrequencyGrid {
                    range: spec.range,
                    spacing,
                    explicit,
                },
            );
        }
        Ok(grids)
    }

    fn original(&self, line: usize, name: &str) -> Option<String> {
        match self.names.get(&line)? {
            InstanceName::Inline => Some(name.rsplit_once('.')?.0.to_owned()),
            InstanceName::Renamed(internal, external) => {
                // The solver escapes each component during expansion. Replace
                // only the lowered leaf, preserving the instance path verbatim.
                let internal = zams_solve::escape_spice_name(internal);
                let external = zams_solve::escape_spice_name(external);
                Some(format!(
                    "{}{external}",
                    name.strip_suffix(internal.as_ref())?
                ))
            }
        }
    }
    pub fn restore_locations(&self, deck: &mut SpiceDeck) {
        if !self.origins.is_empty() {
            deck.remap_locations(|origin| {
                if origin.file.as_ref() == Path::new(LOWERED) {
                    if let Some(Some(original)) = self.origins.get(origin.line - 1) {
                        *origin = original.clone();
                    }
                }
            });
        }
    }

    pub fn aliases(&self, deck: &SpiceDeck) -> BTreeMap<String, String> {
        if self.names.is_empty() {
            return BTreeMap::new();
        }
        deck.elements()
            .iter()
            .filter_map(|e| {
                let name = self.original(e.location.as_ref()?.line, &e.name)?;
                Some((name, e.name.clone()))
            })
            .collect()
    }
}

fn remap(origins: &[Option<SourceLine>], err: impl Display) -> Box<dyn std::error::Error> {
    let mut s = err.to_string();
    if let Some(i) = s.find(LOWERED) {
        let Some(tail) = s[i + LOWERED.len()..].strip_prefix(':') else {
            return error(s);
        };
        let n = tail.bytes().take_while(u8::is_ascii_digit).count();
        if let Some(origin) = tail[..n]
            .parse::<usize>()
            .ok()
            .and_then(|v| v.checked_sub(1))
            .and_then(|v| origins.get(v))
            .and_then(Option::as_ref)
        {
            s.replace_range(i..i + LOWERED.len() + 1 + n, &origin.to_string());
        }
    }
    error(s)
}

#[derive(Default)]
struct InfoCards {
    cards: BTreeMap<String, crate::analysis::info::Kind>,
    grid: Option<(String, Option<String>)>,
}

impl Template {
    pub(crate) fn bind_info(
        &self,
        deck: &mut SpiceDeck,
        command: Option<&str>,
    ) -> Result<Option<crate::analysis::info::Request>> {
        let cards = &self.info.cards;
        if cards.is_empty() && self.info.grid.is_none() {
            return Ok(None);
        }
        let mut times = vec![];
        let target = if let Some((tag, name)) = &self.info.grid {
            if command != Some("sim") {
                return Err("infotimes requires sim --info-out".into());
            }
            let grid = grid_model(deck, tag, "infotimes")?.ok_or("missing infotimes grid")?;
            if !grid.strings.is_empty() {
                return Err("non-numeric infotimes".into());
            }
            let stop = deck.tran.ok_or("infotimes requires tran")?.1;
            for (_, t) in grid.numeric {
                if !t.is_finite() || t.is_sign_negative() || t > stop {
                    return Err(format!("infotimes {t} outside [0, {stop}]").into());
                }
                times.push(t);
            }
            times.sort_by(f64::total_cmp);
            times.dedup();
            name.as_ref()
        } else {
            if command != Some("op") {
                return Err("info requires op or sim with tran infotimes".into());
            }
            None
        };
        let kind = match target {
            Some(name) => *cards
                .get(name)
                .ok_or_else(|| format!("unresolved infoname {name}"))?,
            None => *cards
                .values()
                .next()
                .ok_or("infotimes requires an info card")?,
        };
        if cards.len() != 1 {
            return Err("multiple info cards cannot share one report".into());
        }
        Ok(Some(crate::analysis::info::Request { kind, times }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spice_cell_saves_bind_to_each_spectre_instance() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("saves.scs");
        std::fs::write(
            &path,
            "simulator lang=spectre
V1 (a 0) vsource dc=1
R2 (out 0) resistor r=1k
simulator lang=spice
X1 a out c
X2 a 0 c
.subckt c a b
R1 a n 500
R3 n b 500
.save v(n)
.ends",
        )?;
        let deck = crate::deck::load_deck(&path, &BTreeMap::new())?;
        assert_eq!(deck.saves.labels, ["v(x1.n)", "v(x2.n)"]);
        let mut c = deck.circuit()?;
        let x = c.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        for (node, expected) in [("x1.n", 0.75), ("x2.n", 0.5)] {
            assert!((x[c.node(node).unwrap().0] - expected).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn spice_behavioral_resistance_binds_model_and_instance_temperature() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("resistor.scs");
        for (model, instance) in [("rsh=1", "tc1=5m"), ("tc1=5m", ""), ("tc1=2m", "tc1=5m")] {
            std::fs::write(
                &path,
                format!(
                    "simulator lang=spectre
V1 (a 0) vsource dc=1
R2 (out 0) resistor r=1k
simulator lang=spice
R1 a out rm R='1k*(1+0.1*v(a))' {instance}
.model rm r({model})
.temp 90"
                ),
            )?;
            let mut c = crate::deck::load_deck(&path, &BTreeMap::new())?.circuit()?;
            let x = c.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
            let expected = 1. / (1. + 1.1 * (1. + 0.005 * 63.));
            assert!(
                (x[c.node("out").unwrap().0] - expected).abs() < 1e-9,
                "{x:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn device_alters_preserve_alias_order_through_lowering() -> Result<()> {
        let src = include_str!("../../../tests/fixtures/issues/1218/alias.scs");
        let mut cards = crate::cards::Cards {
            analysis: Some("dc".into()),
            ..Default::default()
        };
        Template::read(src, Path::new("alias.scs"), Path::new("."), &mut cards)?;
        let plan = crate::front::Template::new(&cards, 0)?;
        let deck = plan.elaborate(1, &mut BTreeSet::new())?.0;
        let instance = deck.elements().iter().find(|e| e.kind == 'm').unwrap();
        let keys: Vec<_> = instance.args[1..]
            .iter()
            .step_by(2)
            .map(String::as_str)
            .collect();
        assert_eq!(keys, ["scale", "mult"]);
        Ok(())
    }

    #[test]
    fn alters_rebind_caller_expressions_without_overwriting_subckt_defaults() -> Result<()> {
        let src = "simulator lang=spectre
parameters gain=1 bias=2
subckt cell (p) gain=10
parameters level=gain+bias
drive (p 0) vsource dc=level
ends cell
fixed (a) cell
bound (b) cell gain=gain
drive (c 0) vsource dc=gain
raise alter param=gain value=3
pair altergroup {
parameters bias=4
drive (c 0) vsource dc=gain+20
}
again alter param=gain value=5";
        let mut cards = crate::cards::Cards {
            analysis: Some("dc".into()),
            ..Default::default()
        };
        Template::read(src, Path::new("scope.scs"), Path::new("."), &mut cards)?;
        let plan = crate::front::Template::new(&cards, 0)?;
        assert_eq!(plan.axes(), ["alter"]);
        assert_eq!(plan.point_count(), 4);
        // The group changes bias and the top-level drive in a single point.
        // Only the explicit gain=gain argument follows the caller's gain.
        for (point, [fixed, bound, drive]) in
            [[12., 3., 1.], [12., 5., 3.], [14., 7., 23.], [14., 9., 25.]]
                .into_iter()
                .enumerate()
        {
            let deck = plan.elaborate(point, &mut BTreeSet::new())?.0;
            let values = deck
                .elements()
                .iter()
                .map(|element| {
                    (
                        element.nodes[0].as_str(),
                        crate::deck::dc_source_value(&element.args).unwrap(),
                    )
                })
                .collect::<BTreeMap<_, _>>();
            assert_eq!(
                values,
                BTreeMap::from([("a", fixed), ("b", bound), ("c", drive)]),
                "point {point}"
            );
        }
        Ok(())
    }

    #[test]
    fn lowering_retains_each_linear_dc_cards_grid_and_origin() -> Result<()> {
        let path = Path::new("deck.scs");
        let src = "simulator lang=spectre
subckt a (p)
sweep dc dev=drive start=0 stop=2 lin=2
ends a
subckt b (p)
sweep dc dev=drive start=1 stop=9 lin=4
ends b";
        let mut inputs = BTreeSet::new();
        let lines = input::read(src, path, Path::new("."), &mut inputs)?.lines;
        let mut declarations = front::Declarations::new(&lines)?;
        let mut files = pwl::Files::default();
        let mut records = Vec::new();
        for (i, line) in lines.iter().enumerate() {
            declarations.lower(line, i, &mut inputs, &mut files)?;
            if let Some(record) = declarations.grid_card.take() {
                records.push(record);
            }
        }
        assert_eq!(records.len(), 2);
        assert_eq!(declarations.dc_grids.len(), records.len());
        for ((grid, record), (line, stop)) in declarations
            .dc_grids
            .iter()
            .zip(records)
            .zip([(3, 2.), (6, 9.)])
        {
            assert_eq!(grid.origin.line, line);
            assert_eq!(record.split_whitespace().nth(1), Some(grid.tag.as_str()));
            let src =
                format!("grid\n.subckt cell p\n{record}\n.ends\nX1 p cell\nV1 p 0 1\n.dc V1 0 0 1");
            let mut deck = zams_solve::parse_spice_str(&src, None)?;
            for candidate in &declarations.dc_grids {
                candidate.bind(&mut deck)?;
            }
            assert_eq!(deck.dc.unwrap().stop, stop);
            assert!(deck.models.is_empty());
        }
        Ok(())
    }

    #[test]
    fn dc_grid_reports_string_operands_on_either_axis() {
        for key in ["stop", "stop2", "lin", "lin2"] {
            let params = ["stop", "lin", "stop2", "lin2"]
                .map(|k| {
                    let value = if k == key { "\"invalid\"" } else { "2" };
                    format!("{k}={value}")
                })
                .join(" ");
            let src = format!("grid\nV1 a 0 1\nV2 b 0 1\n.dc V1 0 0 1 V2 0 0 1\n.model testgrid grid {params}\n.end");
            let mut deck = zams_solve::parse_spice_str(&src, None).unwrap();
            let grid = DcGrid {
                tag: "testgrid".into(),
                top_level: true,
                origin: SourceLine {
                    file: Path::new("deck.scs").into(),
                    line: 4,
                },
            };
            assert_eq!(
                grid.bind(&mut deck).unwrap_err().to_string(),
                format!("DC {key} requires a numeric value")
            );
        }
    }
}
