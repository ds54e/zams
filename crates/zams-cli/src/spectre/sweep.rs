//! Resolve named tables after include/section selection and before card lowering.
use super::{fields, front::Params, input::Line, located, split};
use crate::{cards::SourceMode, rows::RowAxis, Result};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{DcSweep, SourceLine};

#[derive(Default)]
pub(super) struct ScopeDepth {
    subckts: usize,
    braces: usize,
}

impl ScopeDepth {
    pub(super) fn in_block(&self) -> bool {
        self.braces != 0
    }

    pub(super) fn is_top(&self) -> bool {
        self.subckts == 0 && self.braces == 0
    }

    // True for a card beginning in the top-level scope.
    pub(super) fn top_level(&mut self, line: &Line) -> bool {
        let top = self.is_top();
        if self.braces == 0 {
            if line.opens_cell() {
                self.subckts += 1;
            } else if line.closes_cell() {
                self.subckts = self.subckts.saturating_sub(1);
            }
        }
        if !line.spice && line.text.contains(['{', '}']) {
            // A statistics card can open and close several scopes on one
            // line. Quoted paths and strings do not contribute delimiters.
            let mut chars = line.text.char_indices();
            while let Some((_, c)) = chars.next() {
                match c {
                    '\\' => {
                        chars.next();
                    }
                    '{' => self.braces += 1,
                    '}' => self.braces = self.braces.saturating_sub(1),
                    '"' | '\'' => {
                        // The input reader diagnoses unterminated strings.
                        let _ = super::input::skip_string(&mut chars, c);
                    }
                    _ => {}
                }
            }
        }
        top
    }
}

fn design_parameter(key: &str, defs: &BTreeMap<String, String>) -> Result<()> {
    if key != "temp" && !defs.contains_key(key) {
        return Err(format!("unknown top-level sweep parameter {key}").into());
    }
    Ok(())
}

// Use the selected declarations for the scheduling decision and for
// lowering. A Spectre source named Ref must stay on the bias sweep path.
fn dc_axes(lines: &[Line], i: usize) -> Result<Option<crate::front::RebuiltDc>> {
    let line = &lines[i];
    let args = split(&line.text).1;
    // Avoid a declaration pass for ordinary V/I and temperature sweeps.
    let sources = args
        .split(|c: char| c.is_whitespace() || c == ',')
        .any(|s| s.starts_with(['r', 'R']))
        .then(|| super::front::SweepSources::collect(lines))
        .transpose()?;
    crate::front::rebuild_dc_axes(args, false, false, |name| {
        sources
            .as_ref()
            .is_some_and(|s| s.spectre_source_for_spice(i, name))
    })
}

pub(super) fn is_rebuilt_dc(lines: &[Line], i: usize) -> bool {
    lines[i].spice
        && split(&lines[i].text).0.eq_ignore_ascii_case(".dc")
        && matches!(dc_axes(lines, i), Ok(Some(_)))
}

pub(super) fn rebuild_dc(
    lines: &mut Vec<Line>,
    wanted: Option<&str>,
) -> Result<Option<crate::front::RebuiltDc>> {
    if wanted.is_some_and(|kind| kind != "dc") {
        return Ok(None);
    }
    let mut scope = ScopeDepth::default();
    let Some(i) = lines.iter().position(|line| {
        scope.top_level(line) && line.spice && split(&line.text).0.eq_ignore_ascii_case(".dc")
    }) else {
        return Ok(None);
    };
    let line = &lines[i];
    let Some(dc) = dc_axes(lines, i).map_err(|e| located(Some(&line.origin), e))? else {
        return Ok(None);
    };
    // Validate before consuming the original card, including duplicate DCs.
    super::front::Declarations::new(lines)?;
    let origin = line.origin.clone();
    if let Some(source) = &dc.source {
        lines[i].text.clone_from(source);
    } else {
        lines.remove(i);
    }
    if split(&dc.axis).0.eq_ignore_ascii_case("temp")
        || dc
            .outer
            .as_deref()
            .is_some_and(|card| split(split(card).1).0.eq_ignore_ascii_case("temp"))
    {
        let mut depth = ScopeDepth::default();
        lines.retain(|l| {
            !(depth.top_level(l) && l.spice && split(&l.text).0.eq_ignore_ascii_case(".temp"))
        });
    }
    if let Some(outer) = &dc.outer {
        lines.push(Line::directive(outer.clone(), origin.clone()));
    }
    lines.push(Line::directive(format!(".step {}", dc.axis), origin));
    Ok(Some(dc))
}

// An alter supplies a normalized Spectre expression, a sweep its row key.
// Both replace only the nominal operand of the original SPICE card.
pub(super) fn spice_device_value<'a>(
    text: &str,
    param: &str,
    value: &str,
    mode: SourceMode,
    lines: impl Iterator<Item = &'a Line> + Clone,
) -> Result<String> {
    let (cmd, args) = split(text);
    if param.eq_ignore_ascii_case("dc") {
        if let Some(card) = crate::front::Sources::lower_swept_dc(text, value, mode)? {
            return Ok(card);
        }
    } else if cmd.starts_with(['r', 'R', 'c', 'C', 'l', 'L'])
        && cmd[..1].eq_ignore_ascii_case(param)
    {
        return spice_passive(cmd, args, value, lines, false);
    }
    Err(format!("unsupported parameter {param} for SPICE device {cmd}").into())
}

// Keep the nominal operand separate from TC, IC and parallel copies. These
// modifiers must be applied to every stepped value in the ordinary binder.
fn spice_passive<'a>(
    cmd: &str,
    args: &str,
    operand: &str,
    lines: impl Iterator<Item = &'a Line> + Clone,
    require_nominal: bool,
) -> Result<String> {
    let fields = crate::front::comma_fields(args)?;
    let pins = if fields.first().is_some_and(|s| s.starts_with('(')) {
        1
    } else {
        2
    };
    let (pins, tail) = fields
        .split_at_checked(pins)
        .ok_or("missing passive terminals")?;
    let (value, options) = crate::front::parameters::split_assignments(tail);
    if value
        .first()
        .is_some_and(|s| s.eq_ignore_ascii_case("table"))
    {
        return Err(format!("cannot .step table value of {cmd}").into());
    }
    let mut text = format!("{cmd} {}", pins.join(" "));
    // As in the SPICE binder, either positional field can be the model.
    let spaced = value.len() > 1 && crate::expr::Expr::check_syntax(&value.join(" ")).is_ok();
    let is_model = |name: &str| {
        if spaced {
            return false;
        }
        let name = name.to_ascii_lowercase();
        let bare = zams_solve::SpiceTemplate::spice_passive_value(tail).is_some();
        let mut depth = ScopeDepth::default();
        let mut found = false;
        for line in lines.clone().filter(|l| depth.top_level(l)) {
            if bare && declares(line, &name) {
                return false;
            }
            if super::front::model_name(line).is_some_and(|m| m.eq_ignore_ascii_case(&name)) {
                let kind = crate::front::model_parts(split(&line.text).1).0;
                found = kind.eq_ignore_ascii_case(&cmd[..1])
                    || match cmd.as_bytes()[0].to_ascii_lowercase() {
                        b'r' => {
                            kind.eq_ignore_ascii_case("res") || (!line.spice && kind == "resistor")
                        }
                        b'c' => !line.spice && kind == "capacitor",
                        b'l' => !line.spice && kind == "inductor",
                        _ => false,
                    };
            }
        }
        found
    };
    let (value, model) = match value {
        [nominal @ .., name] if is_model(name) => (nominal, Some(name)),
        [name, nominal @ ..] if is_model(name) => (nominal, Some(name)),
        _ => (value, None),
    };
    if let Some(name) = model {
        if !value.is_empty() {
            crate::expr::Expr::check_syntax(&value.join(" "))?;
        }
        // The mixed reader takes a capacitor override as a model parameter.
        if cmd.starts_with(['c', 'C']) {
            text.push_str(&format!(" {name} cap={{{operand}}}"));
        } else {
            text.push_str(&format!(" {{{operand}}} {name}"));
        }
    } else {
        text.push_str(&format!(" {{{operand}}}"));
        if value.len() > 1 && !spaced {
            text.push(' ');
            text.push_str(&value[1..].join(" "));
        }
    }
    let mut assigned = false;
    crate::front::parameters::visit_assignments(options, |name, rhs| {
        if name.eq_ignore_ascii_case(&cmd[..1])
            || (cmd.starts_with(['c', 'C']) && name.eq_ignore_ascii_case("cap"))
        {
            if assigned || !value.is_empty() {
                return Err(format!("duplicate nominal value of {cmd}").into());
            }
            assigned = true;
        } else {
            text.push_str(&format!(" {name}={}", rhs.join(" ")));
        }
        Ok(())
    })?;
    if value.is_empty() && !assigned {
        if model.is_none() {
            return Err(format!("missing nominal value of {cmd}").into());
        }
        // A named Spectre assignment supplies a new instance value. A
        // SPICE .step or .dc must replace an existing nominal operand.
        if require_nominal {
            return Err(format!(
                "cannot .step geometry-derived value of {}",
                cmd.to_ascii_lowercase()
            )
            .into());
        }
    }
    Ok(text)
}

pub(super) fn declares(line: &Line, name: &str) -> bool {
    if line.spice {
        let (cmd, args) = split(&line.text);
        (cmd.eq_ignore_ascii_case(".param") || cmd.eq_ignore_ascii_case(".params"))
            && crate::front::param_defs(args).is_ok_and(|defs| defs.contains_key(name))
    } else {
        super::is_parameters(&line.text)
            && super::parameters::declaration(&line.text)
                .is_ok_and(|defs| defs.iter().any(|(key, _)| key.eq_ignore_ascii_case(name)))
    }
}

// A local declaration shadows free references throughout its cell, including
// references that precede the declaration.
pub(super) fn references(lines: &[Line], name: &str) -> bool {
    let mut scopes = Vec::new();
    let (mut local, mut used) = (false, false);
    for line in lines {
        if line.closes_cell() {
            if let Some((parent, seen)) = scopes.pop() {
                used = seen || (!local && used);
                local = parent;
            }
            continue;
        }
        if line.opens_cell() {
            scopes.push((local, used));
            local = crate::front::header(split(&line.text).1)
                .is_ok_and(|(_, defs)| defs.contains_key(name));
            used = false;
        } else {
            local |= declares(line, name);
        }
        used |= if line.spice {
            crate::front::card_references(&line.text, name)
        } else {
            line.text
                .split_once('=')
                .is_some_and(|(_, rhs)| crate::expr::references_name(rhs, name))
        };
    }
    used && !local
}

// A bare passive step follows the declared parameter when the device
// already uses it, including through top-level aliases. Otherwise replace
// only its nominal operand. Only matching V/I names survive source lowering.
enum DeviceStep {
    Bias,
    Operand(Option<String>),
}

fn device_step(
    line: &Line,
    masters: &BTreeSet<String>,
    resistor: bool,
    aliases: &BTreeSet<String>,
    operand: Option<(&str, &[Line])>,
    mode: SourceMode,
) -> Result<Option<DeviceStep>> {
    let (cmd, args) = split(&line.text);
    let at = |e| located(Some(&line.origin), e);
    if line.spice {
        if cmd.starts_with(['v', 'V', 'i', 'I']) {
            return Ok(Some(DeviceStep::Bias));
        }
        if !cmd.starts_with(['r', 'R', 'c', 'C', 'l', 'L'])
            || aliases
                .iter()
                .any(|name| crate::front::card_references(&line.text, name))
        {
            return Ok(None);
        }
        let text = operand
            .map(|(key, lines)| spice_passive(cmd, args, key, lines.iter(), true))
            .transpose()
            .map_err(at)?;
        return Ok(Some(DeviceStep::Operand(text)));
    }
    let words = fields(&line.text).map_err(at)?;
    let Some(header) = super::front::device_header(&words, masters) else {
        return Ok(None);
    };
    if masters.contains(header.master) {
        return Ok(None);
    }
    let key = match header.master {
        "vsource" | "isource" if !resistor => "dc",
        "resistor" => "r",
        "capacitor" if !resistor => "c",
        "inductor" if !resistor => "l",
        _ => return Ok(None),
    };
    let mut params = Params::read(header.args).map_err(at)?;
    if key == "dc" && cmd.starts_with(['v', 'V', 'i', 'I']) {
        if mode == SourceMode::Waveform && params.0.get("type").is_some_and(|ty| ty != "dc") {
            return Err(at(format!(
                "cannot .step waveform source {} directly, use .step param with a parameterized waveform", words[0]
            ).into()));
        }
        // An opposite-prefix source can acquire an internal name before
        // the native bias step runs. Bind its public coordinate here.
        if cmd[..1].eq_ignore_ascii_case(&header.master[..1]) {
            return Ok(Some(DeviceStep::Bias));
        }
    }
    if key != "dc"
        && aliases.iter().any(|name| {
            params
                .0
                .values()
                .any(|rhs| crate::expr::references_name(rhs, name))
        })
    {
        return Ok(None);
    }
    let text = if let Some((operand, _)) = operand {
        params.0.insert(key.into(), operand.into());
        Some(format!(
            "{} {}",
            header.grouped(words[0]),
            params.ordered_assignments(header.args).map_err(at)?
        ))
    } else {
        None
    };
    Ok(Some(DeviceStep::Operand(text)))
}

// Apply the selected operands both to the root and to files opened later.
// The latter may supply the only definition of a stepped device.
pub(super) fn bind_devices(
    lines: &mut [Line],
    devices: &BTreeMap<String, String>,
    mode: SourceMode,
) -> Result<()> {
    if devices.is_empty() {
        return Ok(());
    }
    let masters = super::front::top_masters(lines)?;
    let mut scope = ScopeDepth::default();
    for i in 0..lines.len() {
        let line = &lines[i];
        if !scope.top_level(line) {
            continue;
        }
        let name = line.name().to_ascii_lowercase();
        if let Some(operand) = devices.get(&name) {
            if let Some(DeviceStep::Operand(Some(text))) = device_step(
                line,
                &masters,
                false,
                &BTreeSet::new(),
                Some((operand, lines)),
                mode,
            )? {
                lines[i].text = text;
            }
        }
    }
    Ok(())
}

pub(super) fn bind_steps(
    lines: &[Line],
    dc: Option<&crate::front::RebuiltDc>,
    source: Option<super::Lowering<'_>>,
    mode: SourceMode,
) -> Result<BTreeMap<String, String>> {
    let mut devices = BTreeMap::new();
    let mut scope = ScopeDepth::default();
    let steps = lines
        .iter()
        .filter(|l| scope.top_level(l) && l.spice)
        .filter_map(|line| {
            let (cmd, args) = split(&line.text);
            if !cmd.eq_ignore_ascii_case(".step") {
                return None;
            }
            let step = crate::front::step_header(args)?;
            Some((
                step.name.to_ascii_lowercase(),
                step.explicit_param,
                line.origin.clone(),
            ))
        })
        .collect::<Vec<_>>();
    if steps.is_empty() {
        return Ok(devices);
    }
    let declarations = source.and_then(super::Lowering::schedule).unwrap_or(lines);
    let defs = top_defaults(declarations)?;
    let masters = super::front::top_masters(declarations)?;
    for (name, explicit, origin) in steps {
        let resistor = dc.and_then(|d| d.resistor.as_ref()) == Some(&name);
        let declared = defs.contains_key(&name) || matches!(name.as_str(), "temp" | "temper");
        // Keep the public coordinate separate from the device operand so
        // stepping a passive cannot change unrelated parameter references.
        let mut operand = name.clone();
        if declared && !explicit {
            while defs.contains_key(&operand) {
                operand.push('_');
            }
        }
        let target = source
            .and_then(super::Lowering::targets)
            .map(|t| t.contains(&name));
        let mut found = false;
        if !explicit && (resistor || target != Some(false)) {
            let mut aliases = BTreeSet::new();
            if declared && !resistor && target.is_none() {
                aliases.insert(name.clone());
                super::sampling::extend_aliases(&mut aliases, &defs);
            }
            // A deferred include may contain the only selected device.
            let mut scope = ScopeDepth::default();
            for line in declarations {
                if !scope.top_level(line) || !line.name().eq_ignore_ascii_case(&name) {
                    continue;
                }
                match device_step(line, &masters, resistor, &aliases, None, mode)? {
                    Some(DeviceStep::Bias) => {}
                    Some(DeviceStep::Operand(_)) => {
                        devices.insert(name.clone(), operand);
                    }
                    None => continue,
                }
                found = true;
                break;
            }
            if !found && target == Some(true) {
                return Err(format!("{origin}: cannot bind selected .step device {name}").into());
            }
        }
        if found {
            continue;
        }
        if resistor {
            return Err(format!("{origin}: unknown .dc resistor {name}").into());
        }
        // Free parameters are legal in SPICE. Only count expression operands,
        // never the step header, an instance name or a terminal.
        // Discovery cannot check a target supplied by a deferred include.
        let Some(source) = source else { continue };
        let mut depth = ScopeDepth::default();
        if !declared
            && origin.file.as_ref() != std::path::Path::new(super::CLI_ORIGIN)
            && !references(lines, &name)
            && !source
                .schedule()
                .is_some_and(|active| references(active, &name))
            && !source
                .guarded
                .iter()
                .chain(source.group.into_iter().flat_map(|g| &g.included_guards))
                .any(|line| {
                    let (cmd, args) = split(&line.text);
                    depth.top_level(line)
                        && line.spice
                        && (cmd.eq_ignore_ascii_case(".if") || cmd.eq_ignore_ascii_case(".elseif"))
                        && crate::expr::references_name(args, &name)
                })
        {
            let kind = if explicit { "param" } else { "target" };
            return Err(format!("{origin}: unknown .step {kind} {name}").into());
        }
    }
    Ok(devices)
}

pub(super) fn operating_temperature(line: &Line) -> Result<Option<String>> {
    let (cmd, args) = split(&line.text);
    if line.spice {
        return crate::front::operating_temperature(cmd, args)
            .map_err(|e| located(Some(&line.origin), e));
    }
    super::temperature_option(args, "temp")
}

// Only unconditional declarations are known when planning the grid.
// Guarded declarations and includes are resolved by hierarchy replay.
pub(super) fn declares_temper(lines: &[Line]) -> bool {
    let mut scope = ScopeDepth::default();
    let mut guards = super::parameters::Guards::default();
    lines
        .iter()
        .any(|line| scope.top_level(line) && !guards.guarded(line) && declares(line, "temper"))
}

// A guarded deck can still use plain SPICE if its selection does not
// involve Spectre temperature aliases. An include can introduce either name.
// Within each scope SPICE gives a scalar .temp priority over later options,
// while a mixed deck takes the last setting in source order.
pub(super) fn requires_temperature_replay(lines: &[Line], guarded: bool) -> bool {
    let mut parents = Vec::new();
    let mut scalar = false;
    let mut root_temperature = false;
    let mut cell_scalar = false;
    for line in lines {
        if line.opens_cell() {
            parents.push(scalar);
            scalar = false;
        } else if line.closes_cell() {
            scalar = parents.pop().unwrap_or_default();
        } else if (parents.is_empty() && (declares(line, "temper") || declares(line, "temp")))
            || (guarded && (line.is_include() || crate::expr::references_name(&line.text, "temp")))
        {
            return true;
        } else if line.spice && operating_temperature(line).is_ok_and(|t| t.is_some()) {
            let is_scalar = split(&line.text).0.eq_ignore_ascii_case(".temp");
            if guarded || (scalar && !is_scalar) {
                return true;
            }
            if parents.is_empty() {
                root_temperature = true;
            } else {
                cell_scalar |= is_scalar;
            }
            scalar |= is_scalar;
        }
    }
    // Only pure SPICE promotes a lone instantiated .temp to an unset root.
    cell_scalar && !root_temperature
}

pub(super) fn top_defaults(lines: &[Line]) -> Result<BTreeMap<String, String>> {
    Ok(defaults_with_temperature(lines)?.0)
}

// Only a winning SPICE .param temp shadows the operating temperature.
pub(super) fn defaults_with_temperature<'a>(
    lines: impl IntoIterator<Item = &'a Line>,
) -> Result<(BTreeMap<String, String>, bool)> {
    let mut defs = BTreeMap::new();
    let mut operating = None;
    let mut spice_temp = false;
    let mut nominal = None;
    let mut names = super::parameters::Spellings::default();
    let mut scope = ScopeDepth::default();
    let mut guards = super::parameters::Guards::default();
    for line in lines {
        // Only unconditional defaults are visible before arm selection.
        if !scope.top_level(line) || guards.guarded(line) {
            continue;
        }
        let (cmd, args) = split(&line.text);
        match cmd.to_ascii_lowercase().as_str() {
            _ if !line.spice && super::is_parameters(&line.text) => {
                let at = |e| located(Some(&line.origin), e);
                for (name, value) in super::parameters::declaration(&line.text).map_err(at)? {
                    names.declare(name, &line.origin)?;
                    if name.eq_ignore_ascii_case("temp") {
                        spice_temp = false;
                    }
                    defs.insert(
                        name.to_ascii_lowercase(),
                        super::front::expression(&value).map_err(at)?,
                    );
                }
            }
            ".param" if line.spice => {
                let params =
                    crate::front::param_defs(args).map_err(|e| located(Some(&line.origin), e))?;
                spice_temp |= params.contains_key("temp");
                defs.extend(params);
            }
            _ => {
                if let Some(temp) = operating_temperature(line)? {
                    operating = Some(temp);
                }
                if let Some(tnom) = super::sampling::nominal_temperature(line)
                    .map_err(|e| located(Some(&line.origin), e))?
                {
                    nominal = Some(tnom);
                }
            }
        }
    }
    if defs.contains_key("temper") {
        defs.entry("temp".into())
            .or_insert_with(|| operating.unwrap_or_else(|| "27".into()));
    } else if let Some(expr) = operating {
        defs.insert("temper".into(), expr);
    }
    if let Some(expr) = nominal {
        defs.entry("tnom".into()).or_insert(expr);
    }
    Ok((defs, spice_temp))
}

fn analysis(text: &str) -> Result<Option<&str>> {
    let words = fields(text)?;
    if let Some(i) = super::front::frequency_analysis(&words) {
        if matches!(words[i], "pz" | "xf") {
            return Ok(Some(words[i]));
        }
    }
    if let Some(i) = super::dcmatch::keyword(&words) {
        return Ok(Some(words[i]));
    }
    Ok(match words.as_slice() {
        [_, k @ ("dc" | "tran" | "ac" | "stb" | "noise" | "sp"), ..] => Some(*k),
        [_, _, "noise", ..] | [_, _, _, "noise", ..] => Some("noise"),
        _ => None,
    })
}

pub(super) fn header(line: &Line) -> Option<&str> {
    let (kind, args) = split(split(&line.text).1);
    args.strip_suffix('{')
        .filter(|_| !line.spice && kind == "sweep")
}

fn child_analysis(child: &Line) -> Result<&str> {
    analysis(&child.text)
        .map_err(|e| located(Some(&child.origin), e))?
        .filter(|_| !child.spice)
        .ok_or_else(|| {
            format!(
                "{}: expected dc, dcmatch, acmatch, hbmatch, tran, ac, stb, noise, xf, pz or sp in sweep",
                child.origin
            ).into()
        })
}

// Validate the same lexical structure during analysis discovery, alter
// filtering and lowering. A block can contain several sibling analyses.
const MAX_DEPTH: usize = 16;

struct Block {
    name: String,
    target: String,
    at: SourceLine,
    restart_no: bool,
    seen: bool,
}

#[derive(Default)]
pub(super) struct Blocks(Vec<Block>);

pub(super) enum Card<'a> {
    Open(Params),
    Close,
    Analysis(&'a str),
}

impl Blocks {
    pub(super) fn depth(&self) -> usize {
        self.0.len()
    }

    pub(super) fn visit<'a>(&mut self, line: &'a Line) -> Result<Card<'a>> {
        if !line.spice && line.text == "}" {
            let block = self
                .0
                .pop()
                .ok_or_else(|| format!("{}: unexpected closing brace", line.origin))?;
            if !block.seen {
                return Err(format!("{}: empty Spectre sweep block", block.at).into());
            }
            return Ok(Card::Close);
        }
        let args = header(line);
        if let Some(parent) = self.0.last_mut() {
            parent.seen = true;
            if parent.restart_no && args.is_some() {
                return Err(
                    format!("{}: restart=no requires the innermost sweep", parent.at).into(),
                );
            }
        }
        let Some(args) = args else {
            let name = child_analysis(line)?;
            if let Some(parent) = self.0.last().filter(|b| b.restart_no) {
                if name != "dc" {
                    return Err(format!(
                        "{}: restart=no requires a DC analysis, found {name}",
                        parent.at
                    )
                    .into());
                }
                // An inline parameter or device scan is itself the inner axis.
                if !dc_operating_point(line)? {
                    return Err(format!(
                        "{}: restart=no requires the innermost sweep around a DC operating point",
                        parent.at
                    )
                    .into());
                }
            }
            return Ok(Card::Analysis(name));
        };
        let at = &line.origin;
        if self.depth() >= MAX_DEPTH {
            return Err(format!("{at}: nested sweep exceeds depth limit of {MAX_DEPTH}").into());
        }
        let name = split(&line.text).0;
        let mut p = fields(args)
            .and_then(|w| Params::read(&w))
            .map_err(|e| located(Some(at), e))?;
        if let Some(dev) = p.0.get_mut("dev") {
            zams_solve::SpiceTemplate::unescape_spectre_names(dev);
        }
        if p.0.get("restart").is_some_and(|s| s != "no") {
            return Err(format!("{at}: Spectre sweep supports only restart=no").into());
        }
        let target = if let Some(table) = p.0.get("paramset") {
            format!("paramset {table}")
        } else if let Some(dev) = p.0.get("dev") {
            format!("{dev}_{}", p.0.get("param").map_or("dc", String::as_str))
        } else {
            p.0.get("param")
                .ok_or_else(|| format!("{at}: missing parameter param"))?
                .clone()
        };
        for parent in &self.0 {
            if parent.name == name || parent.target.eq_ignore_ascii_case(&target) {
                return Err(format!(
                    "{at}: cyclic nested sweep {name} on {target} (ancestor at {})",
                    parent.at
                )
                .into());
            }
        }
        self.0.push(Block {
            name: name.into(),
            target,
            at: at.clone(),
            restart_no: p.contains("restart"),
            seen: false,
        });
        Ok(Card::Open(p))
    }

    pub(super) fn finish(&self) -> Result<()> {
        if let Some(block) = self.0.last() {
            return Err(format!("{}: missing closing brace for sweep", block.at).into());
        }
        Ok(())
    }
}

fn density_grid(scale: &str, density: f64, start: f64, stop: f64) -> Result<Vec<f64>> {
    // Validate the frequency budget in ascending order, then anchor the
    // parameter grid at the requested start, even for partial decades.
    let sweep = crate::rf::sweep(scale, density, start.min(stop), start.max(stop))?;
    crate::limits::frequency(sweep)?;
    Ok(zams_solve::AcSweep {
        start,
        stop,
        ..sweep
    }
    .parameter_values()?)
}

fn scalar_axis(
    p: &mut Params,
    key: &str,
    defs: &BTreeMap<String, String>,
    outer: Option<&RowAxis>,
    at: &SourceLine,
) -> Result<RowAxis> {
    let eval = |s: &str| crate::front::sweep_grid_value(s, defs, outer);
    let value = |s: &str| eval(&super::front::expression(s)?);
    let mut axis = RowAxis::new(None, &[key], at)?;
    let values = if p.contains("values") {
        let raw = p.raw("values")?;
        let list = raw
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .ok_or("expected values=[...]")?;
        let values = super::front::vector_fields(list)?;
        crate::limits::points("Spectre sweep", values.len())?;
        values
            .iter()
            .map(|s| value(s))
            .collect::<Result<Vec<_>>>()?
    } else {
        let (start, stop) = p.limits()?;
        let start = eval(&start)?;
        let stop = eval(&stop)?;
        if let Some(scale) = ["dec", "oct", "log"].into_iter().find(|k| p.contains(k)) {
            let n = value(&p.raw(scale)?)?;
            let (lo, hi) = (start.min(stop), start.max(stop));
            if lo <= 0. {
                return Err("logarithmic sweep requires positive endpoints".into());
            }
            if scale == "log" {
                let steps = crate::rf::positive_integer(n)?;
                let count = if lo == hi { 1 } else { steps as u64 + 1 };
                let mut values = crate::analysis::fixed_grid(lo, hi, count, true)?;
                if start > stop {
                    values.reverse();
                }
                values
            } else {
                density_grid(scale, n, start, stop)?
            }
        } else {
            let step = if p.contains("step") {
                value(&p.raw("step")?)?
            } else {
                let steps = if p.contains("lin") {
                    crate::rf::positive_integer(value(&p.raw("lin")?)?)?
                } else {
                    50
                };
                if start == stop {
                    1.
                } else {
                    (stop - start) / steps as f64
                }
            };
            crate::limits::points("Spectre sweep", crate::limits::linear(start, stop, step))?;
            DcSweep {
                source: String::new(),
                start,
                stop,
                step,
            }
            .values()?
        }
    };
    for v in values {
        if key.eq_ignore_ascii_case("temp") && v <= -273.15 {
            return Err("invalid temperature sweep value".into());
        }
        axis.rows.push(vec![v]);
    }
    if axis.rows.is_empty() {
        return Err("empty sweep".into());
    }
    Ok(axis)
}

// A paramset can precede or follow the sweep that selects it. Its cells
// have the same dependency restrictions as a values list in that sweep.
struct Paramset {
    axis: RowAxis,
    rows: Vec<Line>,
}

impl Paramset {
    fn bind(mut self, defs: &BTreeMap<String, String>, outer: Option<&RowAxis>) -> Result<RowAxis> {
        for row in self.rows {
            let values = fields(&row.text).map_err(|e| located(Some(&row.origin), e))?;
            self.axis.push(
                &values,
                |s| crate::front::sweep_grid_value(&super::front::expression(s)?, defs, outer),
                &row.origin,
            )?;
        }
        Ok(self.axis)
    }
}

fn take_tables(
    lines: &mut Vec<Line>,
    defs: &BTreeMap<String, String>,
) -> Result<BTreeMap<String, Paramset>> {
    let mut tables = BTreeMap::new();
    let mut ordinary = Vec::new();
    let mut scope = ScopeDepth::default();
    let mut iter = std::mem::take(lines).into_iter();
    while let Some(line) = iter.next() {
        let (name, _) = split(&line.text);
        if line.spice || !crate::cards::vocabulary::table_header(&line.text) {
            scope.top_level(&line);
            ordinary.push(line);
            continue;
        }
        if scope.subckts != 0 {
            // A local declaration cannot be referenced by a top-level sweep.
            if !iter
                .by_ref()
                .take_while(|row| {
                    let cmd = split(&row.text).0.to_ascii_lowercase();
                    !matches!(cmd.as_str(), "ends" | ".ends" | ".endif")
                        && (row.spice || !row.text.ends_with('{'))
                })
                .any(|row| !row.spice && row.text == "}")
            {
                return Err(format!("{}: unclosed paramset {name}", line.origin).into());
            }
            continue;
        }
        if scope.braces != 0 {
            return Err(format!(
                "{}: paramset {name} requires the top level of the deck",
                line.origin
            )
            .into());
        }
        let header = iter
            .next()
            .ok_or_else(|| format!("{}: missing paramset header", line.origin))?;
        let columns = fields(&header.text).map_err(|e| located(Some(&header.origin), e))?;
        let axis = RowAxis::new(Some(name), &columns, &header.origin)?;
        for key in &axis.columns {
            design_parameter(key, defs).map_err(|e| located(Some(&header.origin), e))?;
        }
        let mut rows = Vec::new();
        loop {
            let row = iter
                .next()
                .ok_or_else(|| format!("{}: unclosed paramset {name}", line.origin))?;
            if !row.spice && row.text == "}" {
                break;
            }
            rows.push(row);
        }
        if rows.is_empty()
            || tables
                .insert(name.to_owned(), Paramset { axis, rows })
                .is_some()
        {
            return Err(format!("{}: empty or duplicate paramset {name}", line.origin).into());
        }
    }

    *lines = ordinary;
    Ok(tables)
}

fn dc_operating_point(line: &Line) -> Result<bool> {
    Ok(fields(&line.text)
        .and_then(|words| Params::dc_params(&words[2..]))
        .map_err(|e| located(Some(&line.origin), e))?
        .0
        .is_empty())
}

// A scaled inline primary cannot be swept by editing its flattened source.
// Feed the validated range into the same parameter lowering as a deck .dc.
pub(super) fn override_inline_dc(lines: &mut Vec<Line>, axis: &DcSweep) -> Result<bool> {
    if !lines.iter().any(|l| l.inline.is_some()) {
        return Ok(false);
    }
    let instances = super::front::SweepSources::collect(lines)?.inline_dc;
    let Some(name) = instances
        .iter()
        .find(|n| n.eq_ignore_ascii_case(&axis.source))
    else {
        return Ok(false);
    };
    let text = format!(
        ".dc {name} {:e} {:e} {:e}",
        axis.start, axis.stop, axis.step
    );
    let cells = super::front::top_masters(lines)?;
    let mut scope = ScopeDepth::default();
    let mut targets = lines
        .iter_mut()
        .filter(|l| scope.top_level(l) && super::alter::analysis(l, &cells) == Some("dc"));
    if let Some(line) = targets.next() {
        if targets.next().is_some() {
            return Err("multiple DC analyses for --source override".into());
        }
        line.text = text;
        line.spice = true;
    } else {
        lines.push(Line::directive(text, lines[0].origin.clone()));
    }
    Ok(true)
}

pub(super) fn inline_dc(line: &Line) -> Result<Option<Params>> {
    direct_dc(line, &BTreeSet::new())
}

// Only an inline primary shares its instance name. A nontrivial binding
// needs a parameter curve so every read of dc sees the new argument.
fn direct_dc(line: &Line, instances: &BTreeSet<String>) -> Result<Option<Params>> {
    let (cmd, tail) = split(&line.text);
    if line.spice && cmd.eq_ignore_ascii_case(".dc") {
        let (name, _) = crate::cards::positional(tail);
        return Ok(instances
            .iter()
            .find(|n| n.eq_ignore_ascii_case(name))
            .map(|n| Params(BTreeMap::from([("dev".into(), n.clone())]))));
    }
    let (kind, args) = split(tail);
    if line.spice
        || kind != "dc"
        || (instances.is_empty() && !args.to_ascii_lowercase().contains("param"))
    {
        return Ok(None);
    }
    let mut p = fields(args)
        .and_then(|w| Params::read(&w))
        .map_err(|e| located(Some(&line.origin), e))?;
    if let Some(name) = p.0.get_mut("dev") {
        zams_solve::SpiceTemplate::unescape_spectre_names(name);
        if !instances.contains(name) || p.0.get("param").is_some_and(|v| v != "dc") {
            return Ok(None);
        }
        p.annotate().map_err(|e| located(Some(&line.origin), e))?;
        return Ok(Some(p));
    }
    Ok(p.contains("param").then_some(p))
}

fn parameter_axis(
    mut p: Params,
    defs: &BTreeMap<String, String>,
    outer: Option<&RowAxis>,
    at: &SourceLine,
) -> Result<RowAxis> {
    p.annotate()?;
    let key = p.raw("param")?.to_ascii_lowercase();
    design_parameter(&key, defs)?;
    let mut axis = scalar_axis(&mut p, &key, defs, outer, at)?;
    p.finish()?;
    axis.dc_parameter = true;
    Ok(axis)
}

struct Sweep {
    index: usize,
    line: Line,
    params: Params,
    source: bool,
    selected: bool,
    dc_operating_points: bool,
}

struct Device {
    name: String,
    param: String,
    key: String,
    first: f64,
    at: SourceLine,
}

fn device_axis(
    p: &mut Params,
    defs: &BTreeMap<String, String>,
    outer: Option<&RowAxis>,
    line: &Line,
) -> Result<(RowAxis, Device)> {
    let name = p.raw("dev")?;
    let param = p.0.remove("param").unwrap_or_else(|| "dc".into());
    // The device lookup uses its decoded name, but the generated sweep
    // coordinate must also be a valid scalar parameter identifier.
    let mut key = String::new();
    for ch in name.chars() {
        if !line.spice && "<>[]+-.".contains(ch) {
            use std::fmt::Write;
            write!(key, "_{:02x}_", ch as u32)?;
        } else {
            key.push(ch);
        }
    }
    key.push('_');
    key.push_str(&param);
    key.make_ascii_lowercase();
    if defs.contains_key(&key) {
        return Err(format!("duplicate sweep parameter {key}").into());
    }
    let at = &line.origin;
    let axis = if line.spice {
        // Keep SPICE suffixes and expression grouping on a mixed .dc card.
        let (_, args) = crate::cards::positional(split(&line.text).1);
        let mut grid = zams_solve::SweepGrid::default();
        grid.take_card(".step", &format!("param {key} {args}"), |v| {
            crate::front::sweep_grid_value(v, defs, outer)
                .map_err(|e| zams_api::AmsError::ProtocolViolation(e.to_string()))
        })?;
        let mut axis = RowAxis::new(None, &[&key], at)?;
        axis.rows = grid.axes()[0].1.iter().map(|&v| vec![v]).collect();
        axis
    } else {
        scalar_axis(p, &key, defs, outer, at)?
    };
    let device = Device {
        name,
        param,
        key,
        first: axis.rows[0][0],
        at: at.clone(),
    };
    Ok((axis, device))
}

impl Sweep {
    // The existing single source range lowers directly to a solver DC
    // curve. A source inside a product instead binds its value per row.
    fn legacy_dc(&self) -> bool {
        self.source
            && ["values", "dec", "oct", "log", "paramset", "restart"]
                .iter()
                .all(|k| !self.params.contains(k))
            && self.params.0.get("param").is_none_or(|v| v == "dc")
    }

    fn bind(
        self,
        defs: &BTreeMap<String, String>,
        outer: Option<&RowAxis>,
        tables: &mut BTreeMap<String, Paramset>,
        devices: &mut Vec<Device>,
    ) -> Result<RowAxis> {
        let at = &self.line.origin;
        let mut p = self.params;
        p.annotate()?;
        let restart_no = p.0.remove("restart").is_some();
        let mut axis = if p.contains("paramset") {
            let name = p.raw("paramset")?;
            tables
                .remove(&name)
                .ok_or_else(|| format!("unknown paramset {name}"))?
                .bind(defs, outer)?
        } else if p.contains("dev") {
            let (mut axis, device) = device_axis(&mut p, defs, outer, &self.line)?;
            if self.source && device.param.eq_ignore_ascii_case("dc") {
                axis.dc_source = Some(device.name.clone());
                axis.dc_operating_points = self.dc_operating_points;
            }
            devices.push(device);
            axis
        } else {
            let key = p.raw("param")?.to_ascii_lowercase();
            design_parameter(&key, defs)?;
            scalar_axis(&mut p, &key, defs, outer, at)?
        };
        p.finish()?;
        axis.restart_no = restart_no;
        Ok(axis)
    }
}

// A transient table belongs to the whole sweep. Preserve its reference
// when a plot drops the original command, including on a bare run.
pub(super) fn share_tran_table(lines: &mut [Line], rows: Option<&RowAxis>) -> Result<()> {
    let Some(table) = rows
        .filter(|r| r.swept_analyses.contains(".tran"))
        .and_then(|r| r.name.as_ref())
    else {
        return Ok(());
    };
    let mut depth = ScopeDepth::default();
    for line in lines {
        if depth.top_level(line) && line.spice {
            let (cmd, args) = split(&line.text);
            if cmd.eq_ignore_ascii_case(".tran")
                && crate::rows::data_reference(cmd, args)?.is_none()
            {
                line.text.push_str(&format!(" sweep data={table}"));
            }
        }
    }
    Ok(())
}

fn take_spice_table(
    lines: &mut Vec<Line>,
    wanted: &str,
    single: crate::front::analysis_cards::Single,
) -> Result<Option<RowAxis>> {
    // Use the same row axis for scheduling and compiling each plot.
    // The SPICE reader removes tables and rewrites the analysis in
    // place, preserving the order and origins of surviving cards.
    let mut spice = lines
        .iter()
        .filter(|l| l.spice)
        .map(|l| zams_solve::SpiceLine {
            text: l.text.clone(),
            source: Some(l.origin.clone()),
        })
        .collect();
    let analysis = crate::cards::table_analysis(wanted);
    let rows = crate::rows::hspice(&mut spice, Some(analysis), single)?;
    let mut remaining = spice.into_iter().peekable();
    lines.retain_mut(|line| {
        if !line.spice {
            return true;
        }
        let Some(card) = remaining.next_if(|l| l.source.as_ref() == Some(&line.origin)) else {
            return false;
        };
        line.text = card.text;
        true
    });
    if let Some(card) = remaining.next() {
        return Err(crate::front::located(
            &card,
            "unmatched SPICE card after .data table selection",
        )
        .into());
    }
    Ok(rows)
}

pub(super) fn requested<'a>(lines: &[Line], wanted: Option<&'a str>) -> Result<Option<&'a str>> {
    Ok(match wanted {
        Some("xf") if !super::alter::has_xf(lines)? => Some("ac"),
        Some("sens")
            if lines.iter().any(|line| {
                let (cmd, args) = split(&line.text);
                line.spice
                    && cmd.eq_ignore_ascii_case(".sens")
                    && args.split_once(')').is_some_and(|(_, rest)| {
                        split(rest.trim_start()).0.eq_ignore_ascii_case("ac")
                    })
            }) =>
        {
            Some("ac")
        }
        Some("sens") => Some("dc"),
        Some("ac-sens") => Some("ac"),
        other => other,
    })
}

pub(super) fn take(
    lines: &mut Vec<Line>,
    wanted: Option<&str>,
    mode: SourceMode,
    schedule: Option<&[Line]>,
    batch: bool,
    single: crate::front::analysis_cards::Single,
) -> Result<(Option<RowAxis>, bool)> {
    // None means inventory all analyses. Keep OP distinct until inline DC
    // scans have been separated from explicit sweep blocks.
    let wanted = requested(lines, wanted)?;
    let mut changed = false;
    // Bind each parameter value before elaboration, but keep the inline
    // analysis distinct from an explicit sweep around an operating point.
    let mut dc = None;
    let instances = if lines.iter().any(|l| l.inline.is_some()) {
        super::front::SweepSources::collect(lines)?.inline_dc
    } else {
        BTreeSet::new()
    };
    let mut depth = ScopeDepth::default();
    for line in lines.iter_mut() {
        if !depth.top_level(line) {
            continue;
        }
        let Some(p) = direct_dc(line, &instances)? else {
            continue;
        };
        changed = true;
        if wanted.is_some_and(|k| k != "dc") {
            line.text.clear();
            continue;
        }
        if dc.is_some() {
            return Err(format!(
                "{}: multiple sweep axes for the selected analysis",
                line.origin
            )
            .into());
        }
        dc = Some((p, line.clone()));
        line.text = if line.spice {
            ".op".into()
        } else {
            format!("{} dc", split(&line.text).0)
        };
    }
    if changed {
        lines.retain(|l| !l.text.is_empty());
    }
    let has_blocks = lines.iter().any(|l| {
        !l.spice
            && l.text.ends_with('{')
            && matches!(
                split(split(&l.text).1).0.trim_end_matches('{'),
                "sweep" | "paramset"
            )
    });
    if !has_blocks && dc.is_none() {
        // Consume tables even when only a different analysis uses them.
        // No table or foreign sweep should reach the native solver.
        if let Some(kind) = wanted.filter(|_| {
            lines
                .iter()
                .any(|l| l.spice && split(&l.text).0.eq_ignore_ascii_case(".data"))
        }) {
            let rows = take_spice_table(lines, kind, single)?;
            return Ok((rows, true));
        }
        return Ok((None, changed));
    }
    // An explicit sweep around a DC operating point also applies to OP.
    let op = wanted == Some("op");
    let wanted = match wanted {
        Some("op") => Some("dc"),
        other => other,
    };
    let defs = top_defaults(schedule.unwrap_or(lines))?;
    let original_len = lines.len();
    let mut tables = take_tables(lines, &defs)?;
    let sources = super::front::SweepSources::collect(lines)?;
    changed |= original_len != lines.len();
    let independent_temper = declares_temper(lines);
    let mut devices = Vec::new();
    let mut selected = if let Some((mut p, line)) = dc {
        let at = &line.origin;
        let mut axis = if p.contains("dev") {
            let (mut axis, device) =
                device_axis(&mut p, &defs, None, &line).map_err(|e| located(Some(at), e))?;
            devices.push(device);
            p.finish().map_err(|e| located(Some(at), e))?;
            axis.dc_parameter = true;
            axis
        } else {
            parameter_axis(p, &defs, None, at).map_err(|e| located(Some(at), e))?
        };
        axis.independent_temper = independent_temper;
        Some(axis)
    } else {
        None
    };
    let mut scope = ScopeDepth::default();
    let mut blocks = Blocks::default();
    let mut path = Vec::new();
    let mut selected_block = None;
    let mut ancestors = Vec::new();
    let mut inner_dc = None;
    for (index, mut line) in std::mem::take(lines).into_iter().enumerate() {
        if path.is_empty() && header(&line).is_none() {
            scope.top_level(&line);
            lines.push(line);
            continue;
        }
        changed = true;
        let name = match blocks.visit(&line)? {
            Card::Open(params) => {
                let source = params
                    .0
                    .get("dev")
                    .is_some_and(|name| sources.contains(index, name));
                path.push(Sweep {
                    index,
                    line,
                    params,
                    source,
                    selected: false,
                    dc_operating_points: false,
                });
                continue;
            }
            Card::Close => {
                if let Some(sweep) = path.pop().filter(|s| s.selected) {
                    ancestors.push(sweep);
                }
                continue;
            }
            Card::Analysis(name) => name,
        };
        if wanted.is_some_and(|k| k != name) {
            continue;
        }
        let leaf = path.last().ok_or("missing Spectre sweep header")?;
        let at = &leaf.line.origin;
        let inline = inline_dc(&line)?;
        if path.len() == 1 && name == "dc" && inline.is_none() && leaf.legacy_dc() {
            let args = header(&leaf.line).unwrap().trim();
            line.outer = Some(Box::new((args.into(), at.clone())));
            lines.push(line);
            continue;
        }
        if !scope.is_top() {
            return Err(format!("{at}: a corner row axis requires a top-level sweep").into());
        }
        // Only the ancestors of the selected analysis contribute axes.
        // Sibling analyses in the same block share that exact path.
        if selected_block != Some(leaf.index) {
            if selected.is_some() || selected_block.is_some() {
                return Err(format!("{at}: multiple sweep axes for the selected analysis").into());
            }
            selected_block = Some(leaf.index);
            // Scalar DC trials replay the inner source prefix at the
            // current corner, never a bias from another outer row.
            let replay = name == "dc"
                && inline.is_none()
                && leaf.source
                && (path.len() > 1
                    || leaf.params.contains("values")
                    || leaf.params.contains("restart"))
                && dc_operating_point(&line)?;
            for sweep in &mut path {
                sweep.selected = true;
                sweep.dc_operating_points = replay && Some(sweep.index) == selected_block;
            }
        }
        if let Some(p) = inline {
            if inner_dc.replace((p, line.origin.clone())).is_some() {
                return Err(format!("{}: multiple inline DC sweeps", line.origin).into());
            }
            line.text = format!("{} dc", split(&line.text).0);
        }
        lines.push(line);
    }
    blocks.finish()?;

    // Check all braces before evaluating any sweep operand. Blocks closed
    // innermost first, so reverse them to bind in declaration order.
    for sweep in ancestors.into_iter().rev() {
        let at = sweep.line.origin.clone();
        let mut axis = sweep
            .bind(&defs, selected.as_ref(), &mut tables, &mut devices)
            .map_err(|e| located(Some(&at), e))?;
        axis.independent_temper = independent_temper;
        if let Some(rows) = &mut selected {
            rows.nest(axis).map_err(|e| located(Some(&at), e))?;
        } else {
            selected = Some(axis);
        }
    }
    if let Some((p, at)) = inner_dc {
        let rows = selected.as_mut().ok_or("missing outer sweep axis")?;
        parameter_axis(p, &defs, Some(rows), &at)
            .and_then(|axis| rows.nest(axis))
            .map_err(|e| located(Some(&at), e))?;
    }
    // Unused declarations still need their usual syntax and value checks.
    for table in tables.into_values() {
        table.bind(&defs, None)?;
    }

    if let Some(rows) = &selected {
        // A native axis owns its coordinate at every row. Reject a CLI
        // override here, after selecting the requested analysis and arm.
        for (flag, name) in lines.iter().filter_map(Line::cli_override) {
            if let Some(axis) = rows.axes().find(|a| a.columns.iter().any(|k| k == name)) {
                return Err(format!(
                    "{}: {flag} conflicts with native sweep parameter {name}",
                    axis.origin
                )
                .into());
            }
        }
        // The solver supplies the implicit temper alias. A synthetic .param
        // here would shadow it as a user declaration on every row.
        // DC runs a standalone source curve in full at each SPICE corner.
        // OP keeps the source rows, so SPICE corners still interleave them.
        let grid = inner_grid(lines, &defs, Some(rows), false)?;
        let axis = rows.innermost();
        if axis.restart_no
            && (!batch || axis.dc_parameter)
            && wanted == Some("dc")
            && grid.shape.point_count() > 1
            && (op || !rows.dc_operating_points)
        {
            return Err(format!(
                "{}: restart=no cannot continue across interleaved SPICE sweep points",
                axis.origin
            )
            .into());
        }
    }
    for Device {
        name,
        param,
        key,
        first,
        at,
    } in devices
    {
        bind_device(lines, &name, &param, &key, &at, mode)?;
        // Unlike a design parameter, the generated coordinate has no
        // declaration. Initial hierarchy specialization can read it before
        // per-row overrides are applied (e.g. in a cell-local guard).
        lines.push(Line::directive(format!(".param {key}={first:e}"), at));
    }
    Ok((selected, changed))
}

pub(super) fn source_steps(lines: &[Line]) -> Result<BTreeSet<String>> {
    let sources = crate::front::Sources::from_steps(
        lines.iter().filter(|l| l.spice).map(|l| l.text.as_str()),
    );
    super::sampling::source_steps(lines, &sources)
}

pub(super) fn inner_grid(
    lines: &[Line],
    defs: &BTreeMap<String, String>,
    rows: Option<&RowAxis>,
    structural: bool,
) -> Result<crate::front::StepGrid> {
    let targets = source_steps(lines)?;
    let mut scope = ScopeDepth::default();
    let spice = lines
        .iter()
        .filter(|l| scope.top_level(l) && l.spice)
        .map(|l| (l.text.as_str(), Some(&l.origin)));
    let independent_temper = rows.map_or_else(|| declares_temper(lines), |r| r.independent_temper);
    let dialect = crate::front::GridDialect::Spectre { independent_temper };
    crate::front::GridPlan::read(defs, spice, Default::default(), dialect)?
        .sweep_grid(rows, targets, structural)
}

fn bind_device(
    lines: &mut [Line],
    name: &str,
    param: &str,
    key: &str,
    at: &SourceLine,
    mode: SourceMode,
) -> Result<()> {
    let cells = super::front::top_masters(lines)?;
    let param = param.to_ascii_lowercase();
    let loss = super::mtline::loss_key(&param);
    let line_models = if loss.is_some() {
        super::mtline::models(lines.iter())?
    } else {
        Default::default()
    };
    let mut scope = ScopeDepth::default();
    let mut found = false;
    for i in 0..lines.len() {
        let line = &lines[i];
        if !scope.top_level(line) {
            continue;
        }
        if line.spice {
            let cmd = split(&line.text).0;
            if !cmd.starts_with('.') && cmd.eq_ignore_ascii_case(name) {
                lines[i].text = spice_device_value(&line.text, &param, key, mode, lines.iter())
                    .map_err(|e| located(Some(&line.origin), e))?;
                found = true;
            }
            continue;
        }
        if !line.text.starts_with(name) {
            continue;
        }
        let words = fields(&line.text).map_err(|e| located(Some(&line.origin), e))?;
        if words.first() != Some(&name) {
            continue;
        }
        let Some(header) = super::front::device_header(&words, &cells) else {
            continue;
        };
        let mut params = Params::read(header.args).map_err(|e| located(Some(&line.origin), e))?;
        // A previous assignment under another alias can follow this name.
        // The swept argument must always be the final assignment.
        if let Some(loss_key) = loss.filter(|_| header.is_mtline(&cells, &line_models)) {
            super::mtline::normalize_losses(&mut params.0)
                .map_err(|e| located(Some(&line.origin), e))?;
            params.0.remove(loss_key);
        } else {
            params.0.remove(&param);
        }
        found = true;
        lines[i].text = format!(
            "{} {} {param}={key}",
            header.grouped(name),
            params.ordered_assignments(header.args)?
        );
    }
    found
        .then_some(())
        .ok_or_else(|| format!("{at}: unknown sweep device {name}").into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn issue_1491_escaped_delimiters_do_not_change_scope() -> Result<()> {
        let deck = r#"simulator lang=spectre
save a\{ // }
statistics {
save b\}
save c\" }
op1 dc"#;
        let flat = super::super::input::read(
            deck,
            Path::new("scope.scs"),
            Path::new("."),
            &mut Default::default(),
        )?;
        let mut scope = ScopeDepth::default();
        let top: Vec<_> = flat
            .lines
            .iter()
            .map(|line| scope.top_level(line))
            .collect();
        assert_eq!(top, [true, true, false, false, true]);
        Ok(())
    }

    #[test]
    fn restart_no_requires_an_innermost_dc_sweep() -> Result<()> {
        for (child, reason) in [
            ("inner sweep param=x values=[0 1] {\nop1 dc\n}", "innermost"),
            ("scan dc param=x values=[0 1]", "innermost"),
            ("scan dc dev=v1 start=0 stop=1 step=1", "innermost"),
            ("response ac freq=1k", "DC analysis"),
            ("time tran stop=1n", "DC analysis"),
            ("op1 dc\nresponse ac freq=1k", "DC analysis"),
        ] {
            let deck = format!(
                "simulator lang=spectre\nparameters x=0\ntc sweep param=temp values=[27 85] restart=no {{\n{child}\n}}"
            );
            let mut lines = super::super::input::read(
                &deck,
                Path::new("restart.scs"),
                Path::new("."),
                &mut Default::default(),
            )?
            .lines;
            let err = take(
                &mut lines,
                Some("dc"),
                SourceMode::Bias,
                None,
                false,
                Default::default(),
            )
            .err()
            .unwrap()
            .to_string();
            assert!(
                err.contains("restart.scs:3:")
                    && err.contains("restart=no")
                    && err.contains(reason),
                "{child}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn descending_density_preserves_endpoints_across_extreme_ratios() -> Result<()> {
        let grid = density_grid("dec", 1., 1e300, 1e-300)?;
        assert_eq!(grid.len(), 601);
        assert_eq!(grid[0], 1e300);
        assert!((grid[400] / 1e-100 - 1.).abs() < 1e-12);
        assert_eq!(grid[600], 1e-300);
        Ok(())
    }

    #[test]
    fn sweep_source_case_follows_the_declaration_language() -> Result<()> {
        let deck = "simulator lang=spectre
Drive (in 0) vsource dc=1
simulator lang=spice
V1 out 0 1
iBias 0 out 2
simulator lang=spectre
s sweep dev=v1 start=0 stop=2 step=1 {
op1 dc
}";
        let mut lines = super::super::input::read(
            deck,
            Path::new("mixed.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .lines;
        let sources = super::super::front::SweepSources::collect(&lines)?;
        assert!(sources.contains(0, "IBIAS"));
        assert!(sources.contains(0, "Drive"));
        assert!(!sources.contains(0, "drive"));
        let (axis, _) = take(
            &mut lines,
            Some("dc"),
            SourceMode::Bias,
            None,
            false,
            Default::default(),
        )?;
        assert!(axis.is_none());
        assert!(lines.last().unwrap().outer.is_some());
        Ok(())
    }

    #[test]
    fn sweep_after_an_else_block_uses_top_level_parameters() -> Result<()> {
        let deck = "simulator lang=spectre
if (1) {
} else {
}
parameters bias=2
s sweep param=bias values=[bias 3] {
op1 dc
}";
        let mut lines = super::super::input::read(
            deck,
            Path::new("cond.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .lines;
        let (axis, _) = take(
            &mut lines,
            Some("dc"),
            SourceMode::Bias,
            None,
            false,
            Default::default(),
        )?;
        let axis = axis.unwrap();
        assert_eq!(axis.columns, ["bias"]);
        assert_eq!(axis.rows, [[2.], [3.]]);
        Ok(())
    }
}
