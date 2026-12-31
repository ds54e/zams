//! Render native device arguments and adapt the IHP four-terminal wrapper.
use super::{
    located, ordered_assignments, split, tokens, value, Block, DrawKey, FoundryModel, Frame, Model,
    OrderedParams, Result, ScopedEnv, SpiceLine,
};
use std::fmt::Write as _;
use std::io::Write as _;

#[path = "parasitics.rs"]
pub(super) mod parasitics;

// ngspice-47 replaces, rather than compounds, an existing device M
// when it propagates a subcircuit multiplier. Emit one combined value.
pub(super) fn ngspice_copies(text: &mut String, scope: &super::Scope, key: DrawKey) -> Result<()> {
    let (card, local) = crate::cards::take_scalar_option(text, "m")?;
    let copies = match local {
        Some(expr) => scope.value(expr, key.named("m"))? * scope.multiplier,
        None => scope.multiplier,
    };
    if !copies.is_finite() || copies <= 0. {
        return Err("instance multiplier m must be finite and positive".into());
    }
    *text = format!("{card} m={copies:e}");
    Ok(())
}

pub(super) fn has_off(cmd: &str, args: &str) -> bool {
    cmd.starts_with(['m', 'M', 'q', 'Q'])
        && args
            .split(|c: char| c.is_whitespace() || c == ',')
            .any(|field| field.eq_ignore_ascii_case("off"))
}

// A positional OFF requests the default zero-voltage Newton start.
// Remove it before counting BJT terminals and interpreting optional AREA.
pub(super) fn without_bjt_off(
    line: &SpiceLine,
    frames: &[Frame<'_, '_>],
) -> Result<Option<SpiceLine>> {
    let (cmd, args) = split(&line.text);
    if !cmd.starts_with(['q', 'Q']) || !has_off(cmd, args) {
        return Ok(None);
    }
    let mut fields = super::comma_fields(args)?;
    // The fourth ungrouped field can be a substrate or the model.
    let model = if args.starts_with('(') {
        1
    } else if fields
        .get(3)
        .is_some_and(|s| Frame::model(frames, &s.to_ascii_lowercase()).is_some())
    {
        3
    } else {
        4
    };
    // Keep an operand such as the final term of area=2 + off.
    let Some(i) = (model + 1..fields.len()).find(|&i| {
        fields[i].eq_ignore_ascii_case("off")
            && fields.get(i + 1) != Some(&"=")
            && !super::continues_operand(fields[i - 1])
    }) else {
        return Ok(None);
    };
    fields.remove(i);
    Ok(Some(SpiceLine {
        text: format!("{cmd} {}", fields.join(" ")),
        source: line.source.clone(),
    }))
}

// ngspice needs ungrouped terminals even when AREA is already named. Keep
// the original tail so other assignments (including comma lists) survive.
pub(super) fn ngspice_bjt(
    cmd: &str,
    args: &str,
    mut is_model: impl FnMut(&str) -> bool,
) -> Result<Option<String>> {
    let fields = super::comma_fields(args)?;
    let (pos, params) = super::split_assignments(&fields);
    // Count only terminals, model and area. The original suffix retains OFF.
    let pos = match pos {
        [rest @ .., flag] if flag.eq_ignore_ascii_case("off") => rest,
        _ => pos,
    };
    let grouped = args.starts_with('(');
    let terminals;
    let (pins, operands) = match pos {
        [group, rest @ ..] if grouped => {
            terminals = super::terminal_fields(group).collect::<Vec<_>>();
            if !matches!(terminals.len(), 3 | 4) {
                return Ok(None);
            }
            (terminals.as_slice(), rest)
        }
        [_, _, _, _, _] => pos.split_at(3),
        [_, _, _, _, _, _] => pos.split_at(4),
        _ => return Ok(None),
    };
    let suffix = |field: &str| &args[field.as_ptr().addr() - args.as_ptr().addr()..];
    let mut needs_name = |model: &str, area: &str| {
        if super::assignment_keys(params).any(|(_, k)| k.eq_ignore_ascii_case("area")) {
            return false;
        }
        // A substrate or thermal node can follow even a grouped pin list.
        // An external model may be absent from the reference lines.
        if super::parameters::identifier(area) {
            return is_model(model) && !is_model(area);
        }
        // A numeric model name can also parse as a scaled literal (1e2mod).
        area.starts_with(['{', '\'', '('])
            || (area.bytes().any(|b| b.is_ascii_alphabetic())
                && crate::expr::scalar(area).is_ok()
                && (!is_model(area) || ((grouped || pins.len() == 4) && is_model(model))))
    };
    Ok(match operands {
        [model, area] if needs_name(model, area) => Some(format!(
            "{cmd} {} {model} area={}",
            pins.join(" "),
            suffix(area)
        )),
        [node, model, area] if grouped && pins.len() == 3 && needs_name(model, area) => {
            Some(format!(
                "{cmd} {} {node} {model} area={}",
                pins.join(" "),
                suffix(area)
            ))
        }
        [model, ..] if grouped => Some(format!("{cmd} {} {}", pins.join(" "), suffix(model))),
        _ => None,
    })
}

#[test]
fn ngspice_bjt_preserves_models_after_extra_terminals() -> Result<()> {
    for (args, declared, expected) in [
        ("c b e s tj vbicmod", "vbicmod", None),
        (
            "(c b e) s tj vbicmod",
            "vbicmod",
            Some("Q1 c b e s tj vbicmod"),
        ),
        ("(c b e) s qm", "qm", Some("Q1 c b e s qm")),
        // The model may come from an include outside the reference lines.
        ("c b e s qm", "", None),
    ] {
        let card = ngspice_bjt("Q1", args, |name| name == declared)?;
        assert_eq!(card.as_deref(), expected, "{args}");
    }
    Ok(())
}

#[test]
fn ngspice_bjt_names_positional_area_before_off() -> Result<()> {
    for (args, expected) in [
        ("c b e qm 1e-2 off", "Q1 c b e qm area=1e-2 off"),
        ("(c b e) qm 1e-2 off", "Q1 c b e qm area=1e-2 off"),
        ("c b e qm {a} off", "Q1 c b e qm area={a} off"),
        ("(c b e) s qm {a} off", "Q1 c b e s qm area={a} off"),
        ("c b e s qm a OfF m=2", "Q1 c b e s qm area=a OfF m=2"),
    ] {
        let card = ngspice_bjt("Q1", args, |name| name == "qm")?;
        assert_eq!(card.as_deref(), Some(expected), "{args}");
    }
    Ok(())
}

#[test]
fn ngspice_bjt_keeps_options_after_grouped_terminals() -> Result<()> {
    for (args, expected) in [
        ("(c b e) qm off ic=0.6,1", "Q1 c b e qm off ic=0.6,1"),
        ("(c b e) qm a m=2", "Q1 c b e qm area=a m=2"),
        ("(c b e) s qm 1e-2", "Q1 c b e s qm area=1e-2"),
        ("(c b e) s qm 2k", "Q1 c b e s qm area=2k"),
        (
            "(c,b,e,s) qm area=1e-2 m=2 temp=30",
            "Q1 c b e s qm area=1e-2 m=2 temp=30",
        ),
        (
            "(c b e s) qm 1e-3 m=2 dtemp=0",
            "Q1 c b e s qm area=1e-3 m=2 dtemp=0",
        ),
    ] {
        let card = ngspice_bjt("Q1", args, |name| name == "qm")?;
        assert_eq!(card.as_deref(), Some(expected));
    }
    Ok(())
}

// Only the leading terminal list uses parentheses as a separator. Preserve
// grouped positional values (e.g. a BJT area expression) after the model.
pub(super) fn device_header(args: &str) -> Result<(Vec<String>, OrderedParams)> {
    device_fields(&tokens(args)?)
}

pub(super) fn device_fields(fields: &[&str]) -> Result<(Vec<String>, OrderedParams)> {
    let (pins, params) = super::split_assignments(fields);
    let (&first, tail) = pins.split_first().ok_or("missing device terminals")?;
    let pos = super::terminal_fields(first)
        .chain(tail.iter().copied())
        .map(str::to_ascii_lowercase)
        .collect();
    Ok((pos, ordered_assignments(params)?))
}

// The native SPICE reader also accepts alternating parameter/value pairs.
pub(super) fn mos_header(
    cmd: &str,
    args: &str,
    frames: &[Frame<'_, '_>],
) -> Result<(Vec<String>, OrderedParams)> {
    let fields = if has_off(cmd, args) {
        super::comma_fields(args)?
    } else {
        tokens(args)?
    };
    let first = *fields.first().ok_or("missing device terminals")?;
    // A grouped terminal list fixes the model position unambiguously.
    // Otherwise match the lexical model before counting alternating pairs,
    // including when a later parameter uses '='.
    let i = if first.starts_with('(') {
        if fields.len() < 2 {
            return Err("missing device model".into());
        }
        1
    } else {
        let positional = super::split_assignments(&fields).0.len();
        let model = (2..positional).rev().find(|&i| {
            // A key like W can itself be a model name. Its numeric value
            // cannot begin the parameter list of a model.
            if fields
                .get(i + 1)
                .is_some_and(|s| !super::parameter_name_start(s))
            {
                return false;
            }
            let candidate = fields[i].to_ascii_lowercase();
            frames.iter().rev().any(|f| {
                f.models.exact.contains_key(&candidate) || f.models.families.contains(&candidate)
            })
        });
        let Some(i) = model else {
            return device_header(args);
        };
        i
    };
    let pos = super::terminal_fields(first)
        .chain(fields[1..=i].iter().copied())
        .map(str::to_ascii_lowercase)
        .collect();
    let mut defs = Vec::new();
    super::visit_param_fields(
        &fields[i + 1..],
        |key| cmd.starts_with('m') && key.eq_ignore_ascii_case("off"),
        |key, value| {
            defs.push((key.to_ascii_lowercase(), value.join(" ")));
            Ok(())
        },
    )?;
    Ok((pos, defs))
}

pub(super) fn dimension_key(key: &str) -> &str {
    match key {
        "length" => "l",
        "width" => "w",
        _ => key,
    }
}

pub(super) fn instance_text(
    cmd: &str,
    pos: &[String],
    defs: OrderedParams,
    env: &ScopedEnv,
    seed: DrawKey,
) -> Result<String> {
    let mut text = format!("{cmd} {}", pos.join(" "));
    for (k, v) in defs {
        // Keep literal strings intact through SPICE specialization. A bare
        // identifier can also name a numeric parameter in the caller.
        if cmd.starts_with('n')
            && (v.starts_with('"')
                || (super::parameters::identifier(&v)
                    && super::lookup(env, &v.to_ascii_lowercase()).is_err()))
        {
            write!(text, " {k}={v}")?;
            continue;
        }
        let x = value(&v, env, seed.named(&k))?;
        let key = if cmd.starts_with('m') {
            dimension_key(&k)
        } else {
            &k
        };
        write!(text, " {key}={x:e}")?;
    }
    Ok(text)
}

pub(super) fn diode_text(
    cmd: &str,
    args: &str,
    frames: &[Frame<'_, '_>],
    seed: DrawKey,
    geometry: &mut super::passive::Models,
) -> Result<String> {
    let (mut pos, mut params) = device_header(args)?;
    let model = pos.get(2).and_then(|name| Frame::model(frames, name));
    if pos.len() == 2 {
        // Drop shadowed inline multipliers before evaluating expressions or
        // sending a reference card to another simulator.
        if let Some(last) = params.extract_if(.., |(key, _)| key == "m").last() {
            params.push(last);
        }
    } else if model.is_some() && pos.get(3).is_some_and(|arg| arg != "off") {
        // Only a model takes an area here. Inline diodes use IS VT instead.
        // Give positional area the same scope and draw key as area=.
        // Keep the whole expression together, including a possible trailing OFF.
        params.insert(0, ("area".into(), pos[3..].join(" ")));
        pos.truncate(3);
    }
    let scope = frames.last().unwrap().scope;
    let env = &scope.env;
    let mut off = false;
    for (key, raw) in &mut params {
        if let Some((prefix, flag)) = raw.rsplit_once(' ') {
            // In "area=2 + off", off is an operand. Only strip a bare flag
            // following a complete expression, as in "area=2 off pj=10u".
            if flag.eq_ignore_ascii_case("off") && value(prefix, env, seed.named(key)).is_ok() {
                raw.truncate(prefix.len());
                off = true;
            }
        }
    }
    if let Some((Model::Diode(model), _)) = model {
        if let Some(rect) = model.geometry(&mut params, env, seed)? {
            geometry.diode(&scope.definition, cmd, rect);
        }
    }
    let mut text = instance_text(cmd, &pos, params, env, seed)?;
    if off {
        text.push_str(" off");
    }
    Ok(text)
}

// Scale only the evaluated device arguments, after all selected options are known
// and before the solver selects bins. Model expressions still see the drawn L/W.
pub(super) fn scale_geometry(lines: &mut [SpiceLine], scale: f64) -> Result<()> {
    // Replayed wrappers often have identical evaluated cards, including
    // model, terminals and ordered arguments. Cache the exact scaled text
    // for this scale only. Bound the cache for decks with unique sizing.
    let mut scaled_cards = std::collections::HashMap::<String, String>::new();
    for line in lines {
        if !line.text.trim_start().starts_with('m') {
            continue;
        }
        if let Some(text) = scaled_cards.get(&line.text) {
            line.text.clone_from(text);
            continue;
        }
        let (cmd, args) = split(&line.text);
        let (pos, params) = device_header(args)?;
        let mut text = format!("{cmd} {}", pos.join(" "));
        for (key, raw) in params {
            let factor = match key.as_str() {
                "l" | "w" | "pd" | "ps" | "sa" | "sb" | "sd" | "sc" => scale,
                "ad" | "as" => scale * scale,
                _ => {
                    write!(text, " {key}={raw}")?;
                    continue;
                }
            };
            let scaled = raw.parse::<f64>()? * factor;
            if !scaled.is_finite() {
                return Err(located(line, format!("non-finite scaled {key}")).into());
            }
            write!(text, " {key}={scaled:e}")?;
        }
        if scaled_cards.len() < 1024 {
            scaled_cards.insert(std::mem::replace(&mut line.text, text.clone()), text);
        } else {
            line.text = text;
        }
    }
    Ok(())
}

fn bipolar_model<'a>(
    pos: &[String],
    frames: &'a [Frame<'_, '_>],
) -> Option<(usize, &'a FoundryModel, &'a super::Scope)> {
    let (i, route, scope) =
        pos.iter().enumerate().skip(3).rev().find_map(|(i, name)| {
            Frame::model(frames, name).map(|(model, scope)| (i, model, scope))
        })?;
    match route {
        Model::Foundry(m) if m.is_bipolar() => Some((i, m, scope)),
        _ => None,
    }
}

impl Block<'_> {
    pub(super) fn private_thermal_dummy<'a>(
        &self,
        lines: &[&'a SpiceLine],
        frames: &[Frame<'_, '_>],
    ) -> Option<(&'a SpiceLine, String)> {
        if self.ports.len() != 4 {
            return None;
        }
        let (q, node) = lines.iter().find_map(|&line| {
            let (cmd, args) = split(&line.text);
            if !cmd.starts_with(['q', 'Q']) {
                return None;
            }
            let (pos, _) = device_header(args).ok()?;
            (bipolar_model(&pos, frames).is_some_and(|(i, m, _)| {
                i == 5 && m.is_vbic() && m.descriptor != zams_osdi::VBIC_5T
            }))
            .then(|| (line, pos[4].clone()))
        })?;
        if matches!(node.as_str(), "0" | "gnd")
            || self.ports.contains(&node)
            || !node.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
        {
            return None;
        }
        let mut shunt = None;
        for &line in lines {
            let (_, args) = split(&line.text);
            // Include references in probes and expressions as well as terminals.
            let uses = args
                .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .filter(|s| s.eq_ignore_ascii_case(&node))
                .count();
            if uses == 0 || (uses == 1 && std::ptr::eq(line, q)) {
                continue;
            }
            // These logical lines have already had SPICE comments removed.
            // A surviving parameter such as $mfactor must not be discarded
            // as a DSPF annotation when recognizing the literal shunt.
            if uses != 1 || shunt.is_some() || args.contains(['$', ';', '/']) {
                return None;
            }
            let mut cards = parasitics::Lexer::new(&line.text);
            let card = cards.next()?.ok()?;
            if card.kind != parasitics::Kind::Resistor || cards.next().is_some() {
                return None;
            }
            let (pins, value) = card.fields.split_at_checked(2)?;
            if !pins.contains(&"0") || !pins.iter().any(|p| p.eq_ignore_ascii_case(&node)) {
                return None;
            }
            let value = match value {
                [v] => v,
                [r, "=", v] if r.eq_ignore_ascii_case("r") => v,
                _ => return None,
            };
            if crate::expr::scalar(value).ok() != Some(1e9) {
                return None;
            }
            shunt = Some(line);
        }
        let shunt = shunt?;
        let name = split(&shunt.text).0;
        if lines.iter().any(|line| {
            split(&line.text)
                .1
                .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .any(|word| word.eq_ignore_ascii_case(name))
        }) {
            return None;
        }
        Some((shunt, node))
    }
}

// A Q can bind to a declaration later in the block or in a lexical parent.
pub(super) fn bipolar_instance(
    cmd: &str,
    args: &str,
    frames: &[Frame<'_, '_>],
    thermal: Option<&str>,
    seed: DrawKey,
    root_seed: DrawKey,
    reference: bool,
) -> Result<Option<String>> {
    let (mut pos, mut defs) = device_header(args)?;
    let Some((index, model, declared)) = bipolar_model(&pos, frames) else {
        return Ok(None);
    };
    let frame = frames.last().expect("current lexical frame");
    let env = &frame.scope.env;
    if !(3..=5).contains(&index) || pos.len() > index + 2 {
        return Err(format!(
            "{cmd}: expected three to five bipolar terminals, model and optional area"
        )
        .into());
    }
    if pos.len() == index + 2 {
        let area = pos.pop().unwrap();
        if defs.iter().any(|(k, _)| k == "area") {
            return Err("duplicate bipolar area".into());
        }
        defs.push(("area".into(), area));
    }
    // VBIC 1.3 applies its own m to branch currents and then again to
    // shot noise. Use the simulator multiplier for both area and copies,
    // retaining separate draw keys until the two factors are evaluated.
    let native_vbic = model.is_vbic() && !reference;
    let multiplier = if native_vbic {
        let mut copies = defs.iter_mut().filter(|(k, _)| k == "m" || k == "$mfactor");
        if let Some((key, _)) = copies.next() {
            if copies.next().is_some() {
                return Err("duplicate bipolar multiplier m".into());
            }
            *key = "$mfactor".into();
        }
        "$mfactor"
    } else {
        "m"
    };
    if let Some((_, area)) = defs.iter().rev().find(|(k, _)| k == "area") {
        let area = value(area, env, seed.named("area"))?;
        // The model no longer sees area separately to check its range.
        if native_vbic && (!area.is_finite() || area <= 0.) {
            return Err(format!("{cmd}: VBIC area must be finite and positive").into());
        }
        defs.retain(|(k, _)| k != "area");
        if let Some((_, m)) = defs.iter_mut().rev().find(|(k, _)| k == multiplier) {
            *m = (value(m, env, seed.named(multiplier))? * area).to_string();
        } else {
            defs.push((multiplier.into(), area.to_string()));
        }
    }
    if model.is_vbic() {
        let dummy = index == 5 && Some(pos[4].as_str()) == thermal;
        for (key, expr) in &mut defs {
            if key == "selft" {
                *key = "sw_et".into();
            } else if key == "temp" {
                // Q specifies Celsius. Raw OSDI N uses kelvin, with DTEMP
                // applied independently by VBIC through its trise alias.
                *expr = (value(expr, env, seed.named(key))? + 273.15).to_string();
            }
        }
        if !defs.iter().chain(&model.params).any(|(k, _)| k == "sw_et") {
            if let Some(selft) = env.get("selft").or_else(|| env.get("sw_et")) {
                defs.push(("sw_et".into(), selft.to_string()));
            } else if index < 5 || dummy {
                defs.push(("sw_et".into(), "0".into()));
                if let Some((_, rth)) = model.params.iter().rev().find(|(k, _)| k == "rth") {
                    let key = root_seed
                        .named(&declared.path)
                        .named(&pos[index])
                        .named("rth");
                    if declared.value(rth, key)? > 0. {
                        let _ = writeln!(std::io::stderr(), "warning: {cmd} has rth > 0 but no thermal pin, defaulting to sw_et=0 (set sw_et=1 or selft=1 to enable self-heating)");
                    }
                }
            }
        }
        if dummy {
            pos.remove(4);
        }
    }
    if index == 3 {
        pos.insert(3, "0".into());
    }
    let text = instance_text(&format!("n{cmd}"), &pos, defs, env, seed)?;
    Ok(Some(text))
}
