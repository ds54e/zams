//! Render native device arguments and adapt the IHP four-terminal wrapper.
use super::{
    located, ordered_assignments, split, tokens, value, Block, DrawKey, Frame, Model,
    OrderedParams, Result, ScopedEnv, SpiceLine,
};
use std::fmt::Write as _;

// Only the leading terminal list uses parentheses as a separator. Preserve
// grouped positional values (e.g. a BJT area expression) after the model.
pub(super) fn device_header(args: &str) -> Result<(Vec<String>, OrderedParams)> {
    device_fields(&tokens(args)?)
}

pub(super) fn device_fields(fields: &[&str]) -> Result<(Vec<String>, OrderedParams)> {
    let end = fields
        .windows(2)
        .position(|w| w[1] == "=")
        .unwrap_or(fields.len());
    let (pins, params) = fields.split_at(end);
    let (&first, tail) = pins.split_first().ok_or("missing device terminals")?;
    let pos = super::terminal_fields(first)
        .chain(tail.iter().copied())
        .map(str::to_ascii_lowercase)
        .collect();
    Ok((pos, ordered_assignments(params)?))
}

// The native SPICE reader also accepts alternating parameter/value pairs.
pub(super) fn mos_header(
    args: &str,
    frames: &[Frame<'_, '_>],
) -> Result<(Vec<String>, OrderedParams)> {
    let fields = tokens(args)?;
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
        let positional = fields
            .windows(2)
            .position(|w| w[1] == "=")
            .unwrap_or(fields.len());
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
    super::visit_param_fields(&fields[i + 1..], |key, value| {
        defs.push((key.to_ascii_lowercase(), value.join(" ")));
        Ok(())
    })?;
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
    // Resolve the exact name before checking its type. Even a native card
    // shadows an outer level-3 diode.
    if let Some(Model::Diode(model)) = pos
        .get(2)
        .and_then(|name| frames.iter().rev().find_map(|f| f.models.exact.get(name)))
    {
        let positional_area = pos.get(3).is_some_and(|arg| arg != "off");
        if let Some(rect) = model.geometry(&mut params, positional_area, env, seed)? {
            if positional_area {
                value(&pos.remove(3), env, seed.named("area"))?;
            }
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
    for line in lines {
        let (cmd, args) = split(&line.text);
        if !cmd.starts_with('m') {
            continue;
        }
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
        line.text = text;
    }
    Ok(())
}

fn vbic_model_index(pos: &[String], frames: &[Frame<'_, '_>]) -> Option<usize> {
    let (i, route) = pos.iter().enumerate().skip(3).rev().find_map(|(i, name)| {
        frames
            .iter()
            .rev()
            .find_map(|f| f.models.exact.get(name))
            .map(|route| (i, route))
    })?;
    matches!(route, Model::Foundry(m) if m.is_vbic()).then_some(i)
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
            (vbic_model_index(&pos, frames) == Some(5)).then(|| (line, pos[4].clone()))
        })?;
        if matches!(node.as_str(), "0" | "gnd")
            || self.ports.contains(&node)
            || !node.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
        {
            return None;
        }
        let mut shunt = None;
        for &line in lines {
            let (cmd, args) = split(&line.text);
            // Include references in probes and expressions as well as terminals.
            let uses = args
                .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .filter(|s| s.eq_ignore_ascii_case(&node))
                .count();
            if uses == 0 || (uses == 1 && std::ptr::eq(line, q)) {
                continue;
            }
            if uses != 1 || shunt.is_some() || !cmd.starts_with(['r', 'R']) {
                return None;
            }
            let fields = tokens(args).ok()?;
            let (pins, value) = fields.split_at_checked(2)?;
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
pub(super) fn vbic_instance(
    cmd: &str,
    args: &str,
    frames: &[Frame<'_, '_>],
    thermal: Option<&str>,
    seed: DrawKey,
) -> Result<Option<String>> {
    let (mut pos, mut defs) = device_header(args)?;
    let Some(index) = vbic_model_index(&pos, frames) else {
        return Ok(None);
    };
    let frame = frames.last().expect("current lexical frame");
    let env = &frame.scope.env;
    if index == 5 && Some(pos[4].as_str()) == thermal {
        pos.remove(4);
        if let Some(selft) = env.get("selft") {
            if !defs.iter().any(|(k, _)| k == "sw_et") {
                defs.push(("sw_et".into(), selft.to_string()));
            }
        }
    } else if index != 4 {
        let wrapper = frame.block;
        if index == 5 && wrapper.ports.contains(&pos[4]) {
            return Err(
                format!("{} external thermal terminal is unsupported", wrapper.name).into(),
            );
        }
        return Err(format!("{cmd}: vbic13_4t requires four electrical terminals; external thermal terminal is unsupported").into());
    }
    if pos.len() == 6 {
        let area = pos.pop().unwrap();
        if defs.iter().any(|(k, _)| k == "area") {
            return Err("duplicate VBIC area".into());
        }
        defs.push(("area".into(), area));
    }
    if pos.len() != 5 {
        return Err("expected four VBIC terminals, model and optional area".into());
    }
    if let Some((_, area)) = defs.iter().rev().find(|(k, _)| k == "area") {
        let area = value(area, env, seed.named("area"))?;
        defs.retain(|(k, _)| k != "area");
        if let Some((_, m)) = defs.iter_mut().rev().find(|(k, _)| k == "m") {
            *m = (value(m, env, seed.named("m"))? * area).to_string();
        } else {
            defs.push(("m".into(), area.to_string()));
        }
    }
    let text = instance_text(&format!("n{cmd}"), &pos, defs, env, seed)?;
    Ok(Some(text))
}
