//! Preserve Veryl syntax that is lost on the way to Celox's RTL scheduler.
mod syntax;

use celox_sv_syntax::{
    DataTypeKind, Declarations, DimensionKind, Direction, ExprKind, Port, PortKind, UnitKind,
};
use std::collections::{HashMap, HashSet};
use std::fmt::Write;
use std::path::Path;
use syntax::{after_group, after_test, starts, tokens, Token};
use zams_cosim_runner_core::Result;

#[derive(Clone, Copy)]
struct Pin {
    position: usize,
    direction: Direction,
    width: Option<usize>,
}

// Only use widths fixed by the declaration. Elaboration can override parameters.
fn packed_width(sv: &Declarations, port: &Port) -> Option<usize> {
    if !port.dimensions.is_empty() {
        return None;
    }
    let ty = sv.data_type(port.data_type?);
    let bits: usize = match &ty.kind {
        DataTypeKind::Implicit => 1,
        DataTypeKind::Builtin(name) => match name.as_str() {
            "logic" | "bit" | "reg" => 1,
            "byte" => 8,
            "shortint" => 16,
            "int" | "integer" => 32,
            "longint" | "time" => 64,
            _ => return None,
        },
        _ => return None,
    };
    let bound = |id| match &sv.expression(id).kind {
        ExprKind::Literal(n) => n.replace('_', "").parse::<usize>().ok(),
        _ => None,
    };
    ty.packed_dimensions.iter().try_fold(bits, |bits, dim| {
        let DimensionKind::Range { left, right } = dim.kind else {
            return None;
        };
        bits.checked_mul(bound(left)?.abs_diff(bound(right)?).checked_add(1)?)
    })
}

pub(super) struct Frontend<'a> {
    sv: &'a [(String, &'a Path)],
    ports: HashMap<String, HashMap<String, Pin>>,
}

impl<'a> Frontend<'a> {
    pub fn new(sv: &'a [(String, &'a Path)]) -> Self {
        Self {
            sv,
            ports: HashMap::new(),
        }
    }

    // Use the preprocessed SV declarations, including inherited directions
    // and non-ANSI ports. Ordinary signal connections need no lookup.
    fn pin(&mut self, module: &str, pin: &str) -> Result<Pin> {
        if self.ports.is_empty() {
            for (text, path) in self.sv {
                let sv = Declarations::parse(text, path)?;
                for unit in &sv.units {
                    if unit.kind != UnitKind::Module || unit.external {
                        continue;
                    }
                    let mut pins = HashMap::new();
                    for (position, port) in unit.ports.iter().enumerate() {
                        if let (
                            PortKind::Named(name) | PortKind::Explicit { name, .. },
                            Some(direction),
                        ) = (&port.kind, port.direction)
                        {
                            pins.insert(
                                name.value().to_owned(),
                                Pin {
                                    position,
                                    direction,
                                    width: packed_width(&sv, port),
                                },
                            );
                        }
                    }
                    self.ports.insert(unit.name.value().to_owned(), pins);
                }
            }
        }
        self.ports
            .get(module)
            .and_then(|pins| pins.get(pin))
            .copied()
            .ok_or_else(|| format!("cannot determine direction of SV port {module}.{pin}").into())
    }

    pub fn prepare(&mut self, text: &str, path: &Path) -> Result<Option<String>> {
        if !["embed", "include", "initial", "final", "#[test"]
            .iter()
            .any(|word| text.contains(word))
            && (self.sv.is_empty() || !text.contains("$sv"))
        {
            return Ok(None);
        }
        let tokens = tokens(text);
        let mut signals = HashSet::new();
        let mut output = String::new();
        let mut copied = 0;
        let mut prefix = String::from("zams_pin_");
        while text.contains(&prefix) {
            prefix.push('_');
        }
        let mut rest = tokens.as_slice();
        while let Some((token, tail)) = rest.split_first() {
            if !self.sv.is_empty() && component_start(rest) {
                signals = local_signals(tail).map(|(name, _)| name.name()).collect();
            }
            let line = || 1 + text[..token.start].bytes().filter(|&b| b == b'\n').count();
            let block = match token.text {
                "#" if starts(tail, &["["]) => {
                    if let Some(after) = after_test(rest) {
                        let end = tokens[tokens.len() - after.len() - 1].end();
                        output.push_str(&text[copied..token.start]);
                        output.extend(text[token.start..end].matches('\n'));
                        copied = end;
                        rest = after;
                        continue;
                    }
                    rest = tail;
                    continue;
                }
                "embed" if starts(tail, &["(", "inline", ")", "sv"]) => "embed (inline) sv",
                "include" if starts(tail, &["(", "inline", ","]) => "embed (inline) sv",
                "initial" if starts(tail, &["{"]) && !memory_loads(&tail[1..]) => "initial",
                "final" if starts(tail, &["{"]) => "final",
                "inst" if !self.sv.is_empty() => {
                    let Some(end) = rest.iter().position(|t| t.text == ";") else {
                        return Err(format!(
                            "{}:{}: unterminated Veryl instance",
                            path.display(),
                            line()
                        )
                        .into());
                    };
                    let instance = self
                        .lower_instance(text, &prefix, &rest[..=end], &signals)
                        .map_err(|e| format!("{}:{}: {e}", path.display(), line()))?;
                    if let Some(instance) = instance {
                        output.push_str(&text[copied..token.start]);
                        output.push_str(&instance);
                        copied = rest[end].end();
                    }
                    rest = &rest[end + 1..];
                    continue;
                }
                _ => {
                    rest = tail;
                    continue;
                }
            };
            return Err(format!(
                "{}:{}: unsupported Veryl {block} block in Celox RTL co-simulation",
                path.display(),
                line()
            )
            .into());
        }
        if copied == 0 {
            return Ok(None);
        }
        output.push_str(&text[copied..]);
        Ok(Some(output))
    }

    // Veryl's black-box conversion flattens each actual into zero or more
    // signal paths. Give it exactly one path per expression instead.
    fn lower_instance(
        &mut self,
        text: &str,
        prefix: &str,
        inst: &[Token],
        signals: &HashSet<&str>,
    ) -> Result<Option<String>> {
        let Some((module, ports)) = sv_instance(inst) else {
            return Ok(None);
        };
        // Celox reads formal names from the source and rejects the r# that
        // Veryl requires for keywords. Use shorthand in SV declaration order
        // for the whole instance when any formal is raw.
        let positional = connections(ports)
            .any(|port| port.first().is_some_and(|pin| pin.text.starts_with("r#")));
        let mut ordered = Vec::new();
        let mut declarations = String::new();
        let mut instance = String::new();
        let mut copied = inst[0].start;
        for port in connections(ports) {
            let Some((pin, args)) = port.split_first() else {
                continue;
            };
            let expr = match args {
                [] => port,
                [colon, expr @ ..] if colon.text == ":" && !expr.is_empty() => expr,
                _ => return Err(format!("unsupported port association on $sv::{module}").into()),
            };
            let direct = simple_path(expr) && signals.contains(expr[0].name());
            if direct && !positional {
                continue;
            }
            let start = expr[0].start;
            let end = expr.last().unwrap().end();
            let actual = &text[start..end];
            let info = self
                .pin(module, pin.name())
                .map_err(|e| format!("{e} for expression `{actual}`"))?;
            let name = if direct && expr.len() == 1 {
                actual.to_owned()
            } else {
                let name = format!("{prefix}{start}");
                declare(&mut declarations, &name, info, actual, expr)
                    .map_err(|e| format!("{module}.{}: {e}", pin.name()))?;
                name
            };
            if positional {
                ordered.push((info.position, name));
                continue;
            }
            instance.push_str(&text[copied..start]);
            if args.is_empty() {
                write!(instance, "{}: ", pin.text)?;
            }
            instance.push_str(&name);
            copied = end;
        }
        if positional {
            ordered.sort_unstable_by_key(|&(position, _)| position);
            if ordered.len() != self.ports[module].len()
                || ordered.iter().enumerate().any(|(i, (pos, _))| i != *pos)
            {
                return Err(format!("expected each SV port of {module} exactly once").into());
            }
            instance.push_str(&text[copied..ports[0].start]);
            for (_, name) in ordered {
                write!(instance, "{name}, ")?;
            }
            copied = ports.last().unwrap().end();
        } else if declarations.is_empty() {
            return Ok(None);
        }
        instance.push_str(&text[copied..inst.last().unwrap().end()]);
        // Keep attributes and enclosing generate scopes on the whole group.
        Ok(Some(format!("{{ {declarations}{instance} }}")))
    }
}

fn declare(out: &mut String, name: &str, pin: Pin, expr: &str, tokens: &[Token]) -> Result<()> {
    match pin.direction {
        Direction::Input if expr != "_" => {
            // In type() a signed zero widens the operands to max(pin, expr)
            // without changing signedness. Only the original RHS executes.
            if let Some(width) = pin.width {
                write!(out, "const {name}_t: type = type(({expr}) | {width}'sb0); ")?;
            } else if self_sized(tokens) {
                // Celox can resize a value with its own width at the boundary.
                write!(out, "const {name}_t: type = type({expr}); ")?;
            } else {
                return Err(
                    format!("cannot determine SV input width for expression `{expr}`").into(),
                );
            }
            write!(out, "let {name}: {name}_t = {expr}; ")?;
        }
        Direction::Output if expr == "_" => {
            // An open output still needs a path to occupy its formal's slot.
            // The value is discarded, so even a parameterized port can use a bit.
            write!(out, "var {name}: logic; ")?;
        }
        Direction::Output => {
            write!(out, "const {name}_t: type = type({expr}); ")?;
            write!(out, "var {name}: {name}_t; assign {expr} = {name}; ")?;
        }
        _ => return Err(format!("unsupported SV pin expression `{expr}`").into()),
    }
    Ok(())
}

// Celox loads RAM images at startup. Other initial statements become
// callables that the zero-delay host never invokes.
fn memory_loads(mut body: &[Token]) -> bool {
    while starts(body, &["$readmemh", "("]) {
        let Some([semi, rest @ ..]) = after_group(&body[1..], "(", ")") else {
            return false;
        };
        if semi.text != ";" {
            return false;
        }
        body = rest;
    }
    starts(body, &["}"])
}

fn sv_instance<'a, 's>(inst: &'a [Token<'s>]) -> Option<(&'s str, &'a [Token<'s>])> {
    let scope = inst.iter().position(|t| t.text == "$sv" || t.text == "(")?;
    let scoped = &inst[scope..];
    if !starts(scoped, &["$sv", "::"]) {
        return None;
    }
    let module = scoped.get(2)?.name();
    let mut args = &scoped[3..];
    if starts(args, &["["]) {
        args = after_group(args, "[", "]")?;
    }
    if starts(args, &["#", "("]) {
        args = after_group(&args[1..], "(", ")")?;
    }
    let [open, pins @ .., close, _semi] = args else {
        return None;
    };
    (open.text == "(" && close.text == ")").then_some((module, pins))
}

fn connections<'a, 's>(tokens: &'a [Token<'s>]) -> impl Iterator<Item = &'a [Token<'s>]> {
    let mut depth = 0;
    tokens.split(move |t| {
        match t.text {
            "(" | "[" | "{" => depth += 1,
            ")" | "]" | "}" => depth -= 1,
            _ => {}
        }
        t.text == "," && depth == 0
    })
}

fn component_start(tokens: &[Token]) -> bool {
    matches!(tokens, [kind, name, ..] if matches!(kind.text, "module" | "interface") && name.identifier())
}

// Restrict names to the selected module header. Parameter defaults and
// groups of ports can contain braces inside the parenthesized lists.
pub(super) fn top_ports<'a>(
    texts: &'a [(String, &Path)],
    top: &str,
) -> Result<Option<HashSet<&'a str>>> {
    for (text, path) in texts {
        let ts = tokens(text);
        let Some(i) = ts
            .windows(2)
            .position(|pair| pair[0].text == "module" && pair[1].name() == top)
        else {
            continue;
        };
        let header = &ts[i + 2..];
        let mut depth = 0;
        for (end, token) in header.iter().enumerate() {
            match token.text {
                "(" => depth += 1,
                ")" => depth -= 1,
                "{" if depth == 0 => {
                    let mut ports = HashSet::new();
                    for (name, kind) in local_signals(&header[..end]) {
                        // A function-only modport need not contribute any named signals.
                        if matches!(kind, "modport" | "interface") {
                            let line = 1 + text[..name.start].matches('\n').count();
                            return Err(format!(
                                "{}:{line}: unsupported interface port {}. Flat SV pins cannot represent {kind} declarations",
                                path.display(), name.name()
                            ).into());
                        }
                        ports.insert(name.name());
                    }
                    return Ok(Some(ports));
                }
                _ => (),
            }
        }
    }
    Ok(None)
}

// Only local signals are guaranteed to give Celox a path. A bare name
// can also be a generic argument or a constant imported from another file.
fn local_signals<'a, 's>(
    tokens: &'a [Token<'s>],
) -> impl Iterator<Item = (Token<'s>, &'s str)> + 'a {
    tokens
        .windows(3)
        .take_while(|w| !component_start(w) && w[0].text != "package")
        .enumerate()
        .filter_map(|(i, w)| match (w[0].text, w[1].text) {
            (kind @ ("var" | "let" | "inst"), _) => Some((w[1], kind)),
            (_, ":") => {
                // A clock domain can precede an interface. Trivia can
                // separate the quote from the domain identifier.
                let kind = match w[2].text {
                    "'" => tokens.get(i + 4)?.text,
                    domain if domain.starts_with('\'') => tokens.get(i + 3)?.text,
                    kind => kind,
                };
                matches!(kind, "input" | "output" | "inout" | "modport" | "interface")
                    .then_some((w[0], kind))
            }
            _ => None,
        })
}

fn simple_path(tokens: &[Token]) -> bool {
    let [head, rest @ ..] = tokens else {
        return false;
    };
    head.identifier()
        && !matches!(
            head.text,
            "_" | "true" | "false" | "reset_active" | "reset_inactive"
        )
        && rest
            .chunks(2)
            .all(|pair| matches!(pair, [dot, member] if dot.text == "." && member.identifier()))
}

// Require the entire expression to be a sized literal, concatenation or
// reference. An operator outside a select may still need the pin width.
fn self_sized(tokens: &[Token]) -> bool {
    let head = tokens[0];
    if tokens.len() == 1 {
        return !head.text.starts_with('\'');
    }
    if head.text == "{" {
        return matches!(after_group(tokens, "{", "}"), Some([]));
    }
    if !head.identifier() {
        return false;
    }
    let mut rest = &tokens[1..];
    while let Some((op, tail)) = rest.split_first() {
        rest = match (op.text, tail) {
            ("." | "::", [member, rest @ ..]) if member.identifier() => rest,
            ("[", _) => match after_group(rest, "[", "]") {
                Some(rest) => rest,
                None => return false,
            },
            _ => return false,
        };
    }
    true
}

// Celox 0.19 exports every module as a potential SV root, skipping
// unbound *types* but not unbound dimensions of a known type. Give the
// offending template a required type parameter. Only concrete Veryl
// instances bind it. This keeps the original width expressions, even for
// multiple specializations, and never invents a default width for SV.
pub(super) fn mark_template(texts: &mut [(String, &Path)], module: &str) -> bool {
    let mut tag = format!("ZamsSpecialization_{module}");
    while texts.iter().any(|(s, _)| s.contains(&tag)) {
        tag.push('_');
    }
    let mut found = false;
    for (text, _) in texts {
        let ts = tokens(text);
        let mut edits = Vec::new();
        for (i, t) in ts.iter().enumerate() {
            if t.name() != module || !starts(&ts[i + 1..], &["::", "<"]) {
                continue;
            }
            let at = ts[i + 2].end();
            match ts[..i].last().map(|t| t.text) {
                Some("module") => {
                    let Some(header) = after_group(&ts[i + 2..], "<", ">") else {
                        continue;
                    };
                    // A defaulted template may itself be a valid SV root.
                    let params = &ts[i + 3..ts.len() - header.len() - 1];
                    if !connections(params).any(|p| {
                        matches!(p, [_, colon, ty]
                        if colon.text == ":" && matches!(ty.text, "u32" | "u64" | "i32" | "i64"))
                    }) {
                        continue;
                    }
                    let mut rest = header;
                    while let Some((token, tail)) = rest.split_first() {
                        match token.text {
                            "{" => {
                                edits.push((at, format!("{tag}: type, ")));
                                edits.push((token.end(), format!(" var _{tag}: {tag};")));
                                found = true;
                                break;
                            }
                            "(" => rest = after_group(rest, "(", ")").unwrap_or_default(),
                            ";" => break,
                            _ => rest = tail,
                        }
                    }
                }
                Some(":") if matches!(&ts[..i], [.., kw, _, _] if kw.text == "inst") => {
                    edits.push((at, "u32, ".to_owned()));
                }
                _ => {}
            }
        }
        for (offset, insert) in edits.into_iter().rev() {
            text.insert_str(offset, &insert);
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clock_domain_does_not_hide_interface_ports() {
        for port in [
            "bus: 'clk interface",
            "bus: 'clk modport Bus::consumer",
            "bus: ' clk interface",
            "bus: 'r#type interface",
        ] {
            let text = format!("module Consumer (\n    {port},\n) {{}}");
            let sources = [(text, Path::new("bus.veryl"))];
            let err = top_ports(&sources, "Consumer").unwrap_err().to_string();
            assert!(
                err.contains("bus.veryl:2: unsupported interface port bus."),
                "{err}"
            );
        }
    }
}
