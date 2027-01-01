mod dc;

use super::{
    ahdl::Unit,
    fields as tokens,
    input::{Include, Line},
    number, pwl, split,
};
use crate::{
    cards::SourceMode,
    front::parameters::{assignment_keys, split_assignments},
    Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::PathBuf,
    sync::Arc,
};

// Recognize the assignment boundary even when the value is missing or
// duplicated. A positional device still has a master before its arguments.
fn analysis_args(args: &[&str]) -> bool {
    matches!(args, [] | [_, "=", ..]) || super::parameter_group(args).is_some()
}

// Position of the analysis keyword after the name and optional output terminals.
pub(super) fn frequency_analysis(words: &[&str]) -> Option<usize> {
    (1..words.len().min(4)).rev().find(|&i| {
        let keyword = match words[i] {
            "ac" | "stb" | "sp" | "hbac" => i == 1,
            "noise" | "pz" | "xf" | "hbxf" | "hbnoise" | "pnoise" | "qpac" | "qpxf" => true,
            _ => false,
        };
        keyword && !words[1..i].contains(&"=") && analysis_args(&words[i + 1..])
    })
}

pub(super) fn instance_parts<'a, 's>(
    tail: &'a [&'s str],
) -> Option<(&'a [&'s str], &'s str, &'a [&'s str])> {
    let (pos, args) = match tail {
        [group, _, ..] if group.starts_with('(') => tail.split_at(2),
        _ => split_assignments(tail),
    };
    let (master, pins) = pos.split_last()?;
    (!pins.is_empty()).then_some((pins, *master, args))
}

// Collect declarations before checking uses, including forward references.
fn global_nodes(lines: &[Line]) -> Result<BTreeSet<String>> {
    let mut globals = BTreeSet::new();
    let mut seen_reference = false;
    let mut depth = super::sweep::ScopeDepth::default();
    for line in lines {
        let top = depth.top_level(line);
        let (cmd, args) = split(&line.text);
        if line.spice {
            if cmd.eq_ignore_ascii_case(".global") {
                globals.extend(args.split_whitespace().map(str::to_ascii_lowercase));
            }
        } else if cmd == "global" {
            let nodes = tokens(args).map_err(|e| super::located(Some(&line.origin), e))?;
            let Some(&first) = nodes.first() else {
                return Err(format!("{}: expected a node after global", line.origin).into());
            };
            // Only the first top-level Spectre global selects the reference.
            // A selected subcircuit can still add shared supply nets.
            if top && !seen_reference {
                if first != "0" {
                    return Err(format!(
                        "{}: unsupported Spectre global ground {first}, use global 0",
                        line.origin
                    )
                    .into());
                }
                seen_reference = true;
            }
            globals.extend(nodes.iter().map(|n| n.to_ascii_lowercase()));
        }
    }
    Ok(globals)
}

fn check_ground(node: &str) -> Result<()> {
    if node.eq_ignore_ascii_case("gnd") {
        return Err(format!(
            "Spectre net {node} would be shorted to ground by SPICE. Rename the net or use 0 for ground"
        )
        .into());
    }
    Ok(())
}

fn pin_names(pins: &str) -> impl Iterator<Item = &str> {
    pins.split(|c: char| c.is_whitespace() || c == ',')
        .filter(|pin| !pin.is_empty())
}

fn pin_group<'s>(words: &[&'s str]) -> Option<&'s str> {
    let group = match words {
        ["subckt", _, group, ..] => *group,
        [_, group, _, ..] => *group,
        _ => return None,
    };
    group.starts_with('(').then_some(group)
}

// Both the native parser and the SPICE cards emitted below expect whitespace
// between terminals. Leave commas in expressions and parameter values intact.
pub(super) fn normalize_pins(text: &str) -> Result<Option<String>> {
    if !text.contains(',') {
        return Ok(None);
    }
    let Some(group) = pin_group(&tokens(text)?).filter(|group| group.contains(',')) else {
        return Ok(None);
    };
    if let Some(pins) = group.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
        if pins.split(',').any(|pin| pin.trim().is_empty()) {
            return Err(format!("empty Spectre terminal in {group}").into());
        }
    }
    Ok(Some(text.replacen(group, &group.replace(',', " "), 1)))
}

// SPICE resolves gnd before looking up formal bindings. Give a Spectre
// formal a private spelling before either native or sampled elaboration.
// Only rewrite terminals in the declaring cell, never parameters or masters.
pub(super) fn rename_ground_formals(lines: &mut [Line]) -> Result<bool> {
    Ok(bind_ground_formals(lines)?.is_some())
}

pub(super) fn bind_ground_formals(lines: &mut [Line]) -> Result<Option<String>> {
    let mentions_gnd = |line: &Line| line.text.to_ascii_lowercase().contains("gnd");
    if !lines
        .iter()
        .any(|l| !l.spice && l.opens_cell() && mentions_gnd(l))
    {
        return Ok(None);
    }
    let mut alias = String::from("__zams_formal_gnd");
    while lines
        .iter()
        .any(|l| l.text.to_ascii_lowercase().contains(&alias))
    {
        alias.push('_');
    }
    let mut scopes: Vec<Option<String>> = Vec::new();
    let mut changed = false;
    for line in lines {
        if line.closes_cell() {
            scopes.pop();
            continue;
        }
        let header = line.opens_cell();
        if header {
            scopes.push(None);
        }
        let Some(formal) = scopes.last_mut() else {
            continue;
        };
        if line.spice || (!header && formal.is_none()) || !mentions_gnd(line) {
            continue;
        }
        let words = tokens(&line.text).map_err(|e| super::located(Some(&line.origin), e))?;
        let ic_nodes;
        let pins = match words.as_slice() {
            ["ic" | "nodeset", args @ ..] if matches!(args, [_, "=", ..]) => {
                ic_nodes = assignment_keys(args)
                    .map(|(_, key)| key)
                    .collect::<Vec<_>>();
                &ic_nodes[..]
            }
            ["subckt", _, tail @ ..] => split_assignments(tail).0,
            ["model" | "parameters" | "global", ..] => continue,
            [_, tail @ ..] if let Some((pins, _, _)) = instance_parts(tail) => pins,
            _ => continue,
        };
        // Check the original spelling before the private alias hides it.
        let mut offsets = Vec::new();
        for pin in pins
            .iter()
            .flat_map(|p| crate::front::terminal_fields(p))
            .filter(|p| p.eq_ignore_ascii_case("gnd"))
        {
            let prior = formal.get_or_insert_with(|| pin.to_owned());
            if prior != pin {
                return Err(format!(
                    "{}: case-distinct Spectre nets {prior} and {pin}",
                    line.origin
                )
                .into());
            }
            offsets.push(pin.as_ptr() as usize - line.text.as_ptr() as usize);
        }
        for start in offsets.into_iter().rev() {
            line.text.replace_range(start..start + 3, &alias);
            changed = true;
        }
    }
    Ok(changed.then_some(alias))
}

pub(super) fn primitive(master: &str) -> bool {
    use crate::cards::vocabulary::*;
    lookup(master, Dialect::Spectre, Scope::Master).is_some()
}

// Ordinary dotted models without geometry bounds are exact names only.
fn model_family<'a>(words: &[&'a str]) -> Result<Option<&'a str>> {
    let [name, _, params @ ..] = words else {
        return Ok(None);
    };
    let Some(base) = crate::front::mos_family(name) else {
        return Ok(None);
    };
    let bounded = assignment_keys(&super::parameter_fields(params)?).any(|(_, name)| {
        crate::front::BIN_BOUNDS
            .iter()
            .any(|key| name.eq_ignore_ascii_case(key))
    });
    Ok(bounded.then_some(base))
}

// Sweep and alter operate before lexical lowering. Include forward declarations
// but never make a nested model or subcircuit visible at the top level.
pub(super) fn top_masters(lines: &[Line]) -> Result<BTreeSet<String>> {
    let mut names = BTreeSet::new();
    let mut depth = super::sweep::ScopeDepth::default();
    for line in lines {
        if !depth.top_level(line) {
            continue;
        }
        let (cmd, tail) = split(&line.text);
        // Batch selection sees the original options before advisory keys and
        // save selectors are consumed and the remaining pairs are reprinted.
        if let (false, Some(args)) = (line.spice, super::option_args(cmd, tail)) {
            check_assignments(args).map_err(|e| super::located(Some(&line.origin), e))?;
        }
        if (!line.spice && matches!(cmd, "subckt" | "model"))
            || (line.spice && matches!(cmd.to_ascii_lowercase().as_str(), ".subckt" | ".model"))
        {
            let words = tokens(tail).map_err(|e| super::located(Some(&line.origin), e))?;
            if let Some(name) = words.first() {
                names.insert(name.to_ascii_lowercase());
            }
            if cmd == "model" || cmd.eq_ignore_ascii_case(".model") {
                if let Some(base) =
                    model_family(&words).map_err(|e| super::located(Some(&line.origin), e))?
                {
                    names.insert(base.to_ascii_lowercase());
                }
            }
        }
    }
    Ok(names)
}

pub(super) struct DeviceHeader<'a, 's> {
    pub(super) pins: Vec<&'s str>,
    pub(super) master: &'s str,
    pub(super) args: &'a [&'s str],
}

impl DeviceHeader<'_, '_> {
    pub(super) fn grouped(&self, name: &str) -> String {
        format!("{name} ({}) {}", self.pins.join(" "), self.master)
    }

    pub(super) fn is_mtline(&self, masters: &BTreeSet<String>, models: &BTreeSet<String>) -> bool {
        (self.master == "mtline" && !masters.contains("mtline"))
            || models.contains(&self.master.to_ascii_lowercase())
    }
}

pub(super) fn device_header<'a, 's>(
    words: &'a [&'s str],
    cells: &BTreeSet<String>,
) -> Option<DeviceHeader<'a, 's>> {
    let (&name, tail) = words.split_first()?;
    if matches!(name, "parameters" | "model" | "subckt" | "ends" | "global") {
        return None;
    }
    let (pins, master, args) = instance_parts(tail)?;
    if !primitive(master) && !cells.contains(&master.to_ascii_lowercase()) {
        return None;
    }
    let pins = match pins {
        [group] if group.starts_with('(') => {
            pin_names(group.strip_prefix('(')?.strip_suffix(')')?).collect()
        }
        _ => pins.to_vec(),
    };
    Some(DeviceHeader { pins, master, args })
}

// Keep incidence on the formal pin. After flattening, two ports may
// share the same actual net, or the actual may be global ground.
pub(super) fn port_currents(
    lines: &[Line],
    requested: &BTreeSet<String>,
) -> Result<BTreeMap<String, Vec<(String, usize)>>> {
    let mut depth = super::sweep::ScopeDepth::default();
    let cells = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| depth.top_level(l) && l.opens_cell())
        .map(|(i, l)| {
            (
                crate::front::subckt_name(split(&l.text).1).to_ascii_lowercase(),
                i,
            )
        })
        .collect::<BTreeMap<_, _>>();
    let mut ports = BTreeMap::new();
    if cells.is_empty() {
        return Ok(ports);
    }
    let mut depth = super::sweep::ScopeDepth::default();
    for line in lines {
        if !depth.top_level(line) || line.spice {
            continue;
        }
        let name = line.name().to_ascii_lowercase();
        if !requested.contains(&name) {
            continue;
        }
        let words = tokens(&line.text)?;
        let Some((_, master, _)) = instance_parts(&words[1..]) else {
            continue;
        };
        let Some(&start) = cells.get(&master.to_ascii_lowercase()) else {
            continue;
        };
        let header = tokens(&lines[start].text)?;
        let Some(formal) = header
            .get(2)
            .and_then(|s| crate::front::terminal_fields(s).next())
        else {
            continue;
        };
        let mut incident = Vec::new();
        let path = zams_solve::escape_spice_name(&name);
        let mut body = super::sweep::ScopeDepth::default();
        for child in &lines[start + 1..] {
            if !body.top_level(child) || child.opens_cell() {
                continue;
            }
            if child.closes_cell() {
                break;
            }
            let fields = tokens(&child.text)?;
            let Some((&leaf, tail)) = fields.split_first() else {
                continue;
            };
            if matches!(leaf, "parameters" | "model" | "global") {
                continue;
            }
            // Conditional bodies and mixed-language statements can have
            // different pin grammars. Never publish a partial sum.
            let Some((pins, _, _)) = instance_parts(tail).filter(|_| !child.spice && leaf != "if")
            else {
                return Err(format!(
                    "{}: unsupported subcircuit terminal current {name}:1 at {}",
                    child.origin,
                    child.name()
                )
                .into());
            };
            for (pin, node) in pins
                .iter()
                .flat_map(|s| crate::front::terminal_fields(s))
                .enumerate()
            {
                if node == formal {
                    let leaf = leaf.to_ascii_lowercase();
                    incident.push((
                        format!("{path}.{}", zams_solve::escape_spice_name(&leaf)),
                        pin,
                    ));
                }
            }
        }
        ports.insert(name, incident);
    }
    Ok(ports)
}

// A source sweep can be local to a cell. Resolve its device in that cell
// after collecting forward declarations, including cells named vsource.
pub(super) struct SweepSources {
    scope_at: Vec<usize>,
    names: Vec<SourceNames>,
    pub(super) inline_dc: BTreeSet<String>,
}

#[derive(Clone, Default)]
struct SourceNames {
    spectre: BTreeSet<String>,
    spice: BTreeSet<String>,
}

// Replacing just the source bias requires an identity binding and no other
// reads of dc. A source's type=dc is a literal, not a parameter reference.
fn forwards_dc(cell: &[Line], primary: usize, args: &[&str]) -> Result<bool> {
    let reads_dc = |text: &str| {
        text.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|name| name.eq_ignore_ascii_case("dc"))
    };
    let mut params = Params::read(args)?.0;
    params.remove("type");
    if !params
        .remove("dc")
        .is_some_and(|s| s.eq_ignore_ascii_case("dc"))
        || params.values().any(|value| reads_dc(value))
    {
        return Ok(false);
    }

    // Include defaults, aliases and nested bodies that can capture dc.
    // Leave ambiguous statements to per-row elaboration.
    let mut scope = super::sweep::ScopeDepth::default();
    for (index, line) in cell.iter().enumerate() {
        scope.top_level(line);
        if scope.is_top() {
            break;
        }
        if index == primary {
            continue;
        }
        let Ok(words) = tokens(&line.text) else {
            return Ok(false);
        };
        if words
            .iter()
            .enumerate()
            .any(|(i, word)| words.get(i + 1) != Some(&"=") && reads_dc(word))
        {
            return Ok(false);
        }
    }
    Ok(true)
}

impl SweepSources {
    pub(super) fn collect(lines: &[Line]) -> Result<Self> {
        let declarations = Declarations::unconditional(lines)?;
        let mut names = vec![SourceNames::default(); declarations.scopes.len()];
        let primitives_only = BTreeSet::new();
        let mut inline = BTreeMap::new();
        let mut forwarding = BTreeSet::new();
        let mut has_dc = BTreeSet::new();
        let assigns_dc =
            |args: &[&str]| assignment_keys(args).any(|(_, k)| k.eq_ignore_ascii_case("dc"));
        let mut rebuild = BTreeSet::new();
        // Sweep delimiters are not complete statements for the field scanner.
        let statements = || {
            lines.iter().enumerate().filter(|(_, line)| {
                line.spice || !(line.text.ends_with('{') || line.text.starts_with('}'))
            })
        };
        for (i, line) in statements() {
            let id = declarations.scope_at[i];
            let scope = &mut names[id];
            if inline.contains_key(&id) && super::sweep::declares(line, "dc") {
                has_dc.insert(id);
            }
            if line.spice {
                let name = split(&line.text).0;
                if name.starts_with(['v', 'V', 'i', 'I']) {
                    scope.spice.insert(name.to_ascii_lowercase());
                }
            } else if let Some(master) = &line.inline {
                if let Some(Master::Cell(child)) = declarations.master(id, master) {
                    inline.insert(child, (master.as_str(), i));
                    if assigns_dc(&tokens(&line.text)?) {
                        has_dc.insert(child);
                    }
                }
            } else {
                let words =
                    tokens(&line.text).map_err(|e| super::located(Some(&line.origin), e))?;
                if let Some(header) = device_header(&words, &primitives_only).filter(|header| {
                    matches!(header.master, "vsource" | "isource")
                        && !declarations.declared(i, header.master)
                }) {
                    let name = words[0];
                    scope.spectre.insert(name.to_owned());
                    if let Some(&(master, start)) = inline.get(&id) {
                        if master == name {
                            if forwards_dc(&lines[start..], i - start, header.args)? {
                                forwarding.insert(id);
                            } else {
                                rebuild.insert(id);
                            }
                        }
                    }
                }
            }
        }
        // Calls may precede their inline declaration.
        let mut inline_dc = BTreeSet::new();
        if !forwarding.is_empty() || !rebuild.is_empty() {
            for (i, line) in statements() {
                if line.spice {
                    continue;
                }
                let words =
                    tokens(&line.text).map_err(|e| super::located(Some(&line.origin), e))?;
                let Some((name, tail)) = words.split_first() else {
                    continue;
                };
                let Some((_, master, args)) = instance_parts(tail) else {
                    continue;
                };
                let id = declarations.scope_at[i];
                let Some(Master::Cell(child)) = declarations.master(id, master) else {
                    continue;
                };
                if forwarding.contains(&child) {
                    names[id].spectre.insert((*name).to_owned());
                } else if id == 0
                    && rebuild.contains(&child)
                    && (has_dc.contains(&child) || assigns_dc(&super::parameter_fields(args)?))
                {
                    inline_dc.insert((*name).to_owned());
                }
            }
        }
        Ok(Self {
            scope_at: declarations.scope_at,
            names,
            inline_dc,
        })
    }

    pub(super) fn contains(&self, index: usize, name: &str) -> bool {
        let scope = &self.names[self.scope_at[index]];
        scope.spectre.contains(name) || scope.spice.contains(&name.to_ascii_lowercase())
    }

    // A SPICE .dc card looks up even Spectre instance names without case.
    pub(super) fn spectre_source_for_spice(&self, index: usize, name: &str) -> bool {
        self.names[self.scope_at[index]]
            .spectre
            .iter()
            .any(|s| s.eq_ignore_ascii_case(name))
    }
}

pub(super) fn expression(s: &str) -> Result<String> {
    normalize_literals(s, None).map(zams_solve::expr::spectre_grouping)
}

// A probe argument like 1M or !reset is a name. Keep it opaque to both
// literal conversion and operator grouping. The scalar grammar rejects @.
const PROBE_ARGS: &str = "(@)";

// Downstream probe parsers use commas and parentheses as syntax. Do not
// let an escaped character turn a single node into a differential probe.
fn decode_probe_names(value: &mut String) -> Result<()> {
    let mut chars = value.chars();
    while let Some(c) = chars.next() {
        if c == '\\' && matches!(chars.next(), Some(',' | '(' | ')')) {
            return Err("unsupported escaped probe delimiter".into());
        }
    }
    zams_solve::SpiceTemplate::unescape_spectre_names(value);
    Ok(())
}

// Return the normalized law and whether it reads a voltage or current probe.
pub(super) fn behavior_expression(s: &str) -> Result<(String, bool)> {
    let mut probes = Vec::new();
    let normalized = normalize_literals(s, Some(&mut probes))?;
    let grouped = zams_solve::expr::spectre_grouping(normalized);
    if probes.is_empty() {
        return Ok((grouped, false));
    }
    let mut rest = grouped.as_str();
    let mut out = String::with_capacity(s.len());
    for args in probes {
        let (head, tail) = rest
            .split_once(PROBE_ARGS)
            .ok_or("missing probe arguments")?;
        out.push_str(head);
        if args.contains('\\') {
            let mut names = args.to_owned();
            decode_probe_names(&mut names)?;
            out.push_str(&names);
        } else {
            out.push_str(args);
        }
        rest = tail;
    }
    out.push_str(rest);
    Ok((out, true))
}

// Only convert numeric literals. Keep identifiers with embedded digits intact.
fn normalize_literals<'a>(s: &'a str, mut probes: Option<&mut Vec<&'a str>>) -> Result<String> {
    let mut out = String::new();
    let mut rest = s;
    while !rest.is_empty() {
        let first = rest.as_bytes()[0];
        if first.is_ascii_alphabetic() || first == b'_' {
            let (name, tail) = rest.split_at(zams_solve::expr::identifier_len(rest));
            out.push_str(name);
            rest = tail;
            if let Some(args) = &mut probes {
                if matches!(name, "v" | "V" | "i" | "I") && rest.trim_start().starts_with('(') {
                    let end = rest.find(')').ok_or("unterminated probe expression")? + 1;
                    args.push(&rest[..end]);
                    out.push_str(PROBE_ARGS);
                    rest = &rest[end..];
                }
            }
        } else if first.is_ascii_digit() || first == b'.' {
            let mut n = rest
                .bytes()
                .take_while(|c| c.is_ascii_digit() || *c == b'.')
                .count();
            if matches!(rest.as_bytes().get(n), Some(b'e' | b'E')) {
                n += 1;
                n += usize::from(matches!(rest.as_bytes().get(n), Some(b'+' | b'-')));
                n += rest[n..].bytes().take_while(u8::is_ascii_digit).count();
            }
            n += rest[n..]
                .bytes()
                .take_while(u8::is_ascii_alphabetic)
                .count();
            if matches!(rest.as_bytes().get(n), Some(b'0'..=b'9' | b'.')) {
                return Err(format!(
                    "invalid Spectre number in {s}: missing operator after {}",
                    &rest[..n]
                )
                .into());
            }
            out.push_str(&format!("{:e}", number(&rest[..n])?));
            rest = &rest[n..];
        } else if b"+-*/(){}, \t=!<>&|?:".contains(&first) {
            out.push(char::from(first));
            rest = &rest[1..];
        } else {
            let position = s[..s.len() - rest.len()].chars().count() + 1;
            return Err(
                format!("unsupported Spectre expression {s:?} at character {position}").into(),
            );
        }
    }
    Ok(out)
}

// The shared scanner skips zero-length fields. Account for all bytes so
// consecutive or dangling commas cannot silently remove an operand.
fn comma_entries(list: &str) -> Result<Vec<&str>> {
    let entries = crate::front::comma_list(list)?;
    if list.contains(',')
        && (entries.iter().any(|entry| entry.trim().is_empty())
            || entries.iter().map(|entry| entry.len() + 1).sum::<usize>() != list.len() + 1)
    {
        return Err("empty Spectre list entry".into());
    }
    Ok(entries)
}

// A comma can separate complete assignments, never a key from its value.
// The ordinary field scanner treats a comma just like whitespace.
fn check_assignments(args: &str) -> Result<()> {
    let args = super::parameter_group(&tokens(args)?).unwrap_or(args);
    if args.trim().is_empty() {
        return Err("expected Spectre parameter assignments".into());
    }
    for entry in comma_entries(args)? {
        Params::read(&tokens(entry)?)?;
    }
    Ok(())
}

// Local options can be overwritten before the solver evaluates them. Check
// constants here, leaving parameter-dependent expressions in their own scope.
fn check_options(args: &str) -> Result<()> {
    use crate::expr::Expr;
    let options = Params::read(&tokens(args)?)?;
    for key in ["scale", "temp", "tnom"] {
        let Some(raw) = options.0.get(key) else {
            continue;
        };
        let value = expression(raw).map_err(|e| format!("Spectre {key}={raw}: {e}"))?;
        let Ok(mut expr) = Expr::parse(&value) else {
            // The native parameter evaluator handles the full grammar.
            continue;
        };
        // NaN and Inf lex as names. Bind only those literals so lazy
        // conditionals still skip arithmetic in their unselected arm.
        expr.bind(&mut |node| match node {
            Expr::Name(s) if let Ok(v) = s.parse::<f64>() => Ok(Expr::Number(v)),
            _ => Ok(node.clone()),
        })?;
        if expr.independent(false) {
            let v = expr
                .constant_value()
                .map_err(|_| format!("non-finite Spectre {key}={raw}"))?;
            if key == "scale" && v <= 0. {
                return Err(format!("Spectre scale must be finite and positive, got {raw}").into());
            }
            if key != "scale" && v <= -273.15 {
                return Err(format!("Spectre {key} must exceed absolute zero, got {raw}").into());
            }
        }
    }
    Ok(())
}

// Commas always separate components. Spaces can surround an operator,
// but a signed literal like -2 starts a new component.
pub(super) fn vector_fields(list: &str) -> Result<Vec<String>> {
    let mut values = Vec::new();
    for entry in comma_entries(list)? {
        let words = crate::front::tokens(entry)?;
        for parts in words.chunk_by(|&a, &b| {
            a.ends_with(['+', '-', '*', '/']) || b.starts_with(['*', '/']) || matches!(b, "+" | "-")
        }) {
            values.push(parts.join(" "));
        }
    }
    Ok(values)
}

pub(super) struct Params(pub(super) BTreeMap<String, String>);
impl Params {
    // OSDI aliases can name the same descriptor slot. Preserve the order of
    // the remaining assignments after consuming header fields or overrides.
    pub(super) fn in_order(mut self, fields: &[&str]) -> Result<Vec<(String, String)>> {
        let mut ordered: Vec<_> = assignment_keys(&super::parameter_fields(fields)?)
            .filter_map(|(_, name)| self.0.remove_entry(&name.to_ascii_lowercase()))
            .collect();
        // A sweep or alter can supply a previously omitted argument.
        ordered.extend(self.0);
        Ok(ordered)
    }

    pub(super) fn ordered_assignments(self, fields: &[&str]) -> Result<String> {
        Ok(Self::format_pairs(self.in_order(fields)?))
    }

    pub(super) fn assignments(self) -> String {
        Self::format_pairs(self.0)
    }

    fn format_pairs(pairs: impl IntoIterator<Item = (String, String)>) -> String {
        pairs
            .into_iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(" ")
    }

    pub(super) fn read(fields: &[&str]) -> Result<Self> {
        Self::read_with(fields, str::to_ascii_lowercase)
    }
    pub(super) fn model(name: &str, fields: &[&str]) -> Result<Self> {
        Self::read(fields).map_err(|e| format!("model {name}: {e}").into())
    }
    fn read_with(fields: &[&str], canonical: fn(&str) -> String) -> Result<Self> {
        let mut p = BTreeMap::new();
        super::parameters::visit(fields, |key, value| {
            if p.insert(canonical(key), value.join(" ")).is_some() {
                return Err(format!("duplicate parameter {key}").into());
            }
            Ok(())
        })?;
        Ok(Self(p))
    }
    pub(super) fn analysis(fields: &[&str]) -> Result<Self> {
        let mut params = Self::read(fields)?;
        // Probe strings are names or expressions to parse again. Keep quoted
        // model parameters and other string-valued assignments opaque.
        for key in ["output", "input", "probe", "iprobe", "oprobe", "oscprobe"] {
            let Some(value) = params.0.get_mut(key) else {
                continue;
            };
            if let Some(inner) = ['"', '\'']
                .into_iter()
                .find_map(|quote| value.strip_prefix(quote)?.strip_suffix(quote))
            {
                *value = inner.to_owned();
            }
            if value.trim().is_empty() {
                return Err(format!("empty Spectre {key}").into());
            }
            decode_probe_names(value)?;
            if matches!(key, "input" | "iprobe" | "oprobe") {
                crate::deck::probe::validate_name(value.trim(), key)?;
            }
        }
        Ok(params)
    }
    pub(super) fn contains(&self, key: &str) -> bool {
        self.0.contains_key(key)
    }
    pub(super) fn raw(&mut self, key: &str) -> Result<String> {
        self.0
            .remove(key)
            .ok_or_else(|| format!("missing parameter {key}").into())
    }
    fn expr(&mut self, key: &str) -> Result<String> {
        Ok(format!("{{{}}}", expression(&self.raw(key)?)?))
    }
    pub(super) fn vector(&mut self, key: &str) -> Result<Vec<String>> {
        let raw = self.raw(key)?;
        let list = raw
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .ok_or_else(|| format!("expected {key}=[values]"))?;
        vector_fields(list)?
            .iter()
            .map(|s| Ok(format!("{{{}}}", expression(s)?)))
            .collect()
    }
    // Preserve each vector component as a separate scoped model expression.
    pub(super) fn hb_operand(&mut self, keys: &[&str]) -> Result<(String, Option<String>)> {
        let key = keys
            .iter()
            .find(|&&key| self.contains(key))
            .ok_or_else(|| format!("missing parameter {}", keys[0]))?;
        let raw = self.raw(key)?;
        let expr = |s: &str| -> Result<String> { Ok(format!("{{{}}}", expression(s)?)) };
        if let Some(list) = raw.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
            if *key == "fundfreqs" && vector_fields(list)?.len() > 2 {
                return Err("QP HB requires exactly two tones [hb_input reason=ToneCount]".into());
            }
            match tokens(list)?.as_slice() {
                [a, b] if !a.ends_with(['+', '-', '*', '/']) => Ok((expr(a)?, Some(expr(b)?))),
                // Scalar expressions such as [fund * 2] can contain whitespace.
                _ => Ok((expr(list.trim())?, None)),
            }
        } else {
            Ok((expr(&raw)?, None))
        }
    }
    pub(super) fn optional(&mut self, key: &str, default: &str) -> Result<String> {
        if self.0.contains_key(key) {
            self.expr(key)
        } else {
            Ok(default.into())
        }
    }
    pub(super) fn multiplier(&mut self) -> Result<String> {
        if self.contains("m") {
            Ok(format!(" m={}", self.expr("m")?))
        } else {
            Ok(String::new())
        }
    }
    fn pac_phasor(&mut self) -> Result<Option<String>> {
        if !self.contains("pacmag") && !self.contains("pacphase") {
            return Ok(None);
        }
        let mag = self.optional("pacmag", "0")?;
        let phase = self.optional("pacphase", "0")?;
        Ok(Some(format!("mag={mag} phase={phase}")))
    }
    pub(super) fn finish(self) -> Result<()> {
        if let Some(k) = self.0.keys().next() {
            return Err(format!("unsupported Spectre parameter {k}").into());
        }
        Ok(())
    }
    pub(super) fn osdi_descriptor(&mut self) -> Option<String> {
        self.0.remove("model").or_else(|| self.0.remove("module"))
    }

    pub(super) fn model_value(key: &str, value: String) -> Result<String> {
        match (key, value.as_str()) {
            // Spectre's numeric normalizer would turn 107 into 1.07e2
            // before the receiving .model reader can select the revision.
            ("version", _) => Ok(value),
            (_, v) if v.starts_with(['"', '\'']) => Ok(value),
            ("type", "n") => Ok("1".into()),
            ("type", "p") => Ok("-1".into()),
            // Spectre tokenization can separate a function from its argument
            // list. Keep the whole RHS together across SPICE model parsing,
            // where a free parenthesized group starts another set of keys.
            _ if value.contains('(') => Ok(format!("({})", expression(&value)?)),
            _ => expression(&value),
        }
    }
    pub(super) fn render(self, model: bool) -> Result<String> {
        Self::render_pairs(self.0, model)
    }
    pub(super) fn render_pairs(
        pairs: impl IntoIterator<Item = (String, String)>,
        model: bool,
    ) -> Result<String> {
        pairs
            .into_iter()
            .map(|(k, v)| {
                let v = if model {
                    Self::model_value(&k, v)?
                } else {
                    expression(&v)?
                };
                Ok(format!("{k}={v}"))
            })
            .collect::<Result<Vec<_>>>()
            .map(|v| v.join(" "))
    }
    pub(super) fn annotate(&mut self) -> Result<()> {
        if let Some(value) = self.0.remove("annotate") {
            if !matches!(
                value.as_str(),
                "no" | "status" | "sweep" | "steps" | "iters" | "detailed"
            ) {
                return Err(format!("invalid annotate={value}").into());
            }
        }
        Ok(())
    }

    pub(super) fn voltage_output(&mut self, pins: Option<&str>) -> Result<[String; 2]> {
        let raw = match pins {
            Some(group) => group.to_owned(),
            None => self.raw("output")?,
        };
        let words = tokens(&raw)?;
        let group = match words.as_slice() {
            [v, group] if v.eq_ignore_ascii_case("v") && group.starts_with('(') => *group,
            [group] => *group,
            [_, _] => raw.as_str(),
            _ => return Err("expected one or two output nodes".into()),
        };
        let nodes = group
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or(group);
        let nodes = if nodes.contains(',') {
            nodes.to_owned()
        } else {
            nodes.split_whitespace().collect::<Vec<_>>().join(",")
        };
        crate::rf::voltage_nodes(&format!("v({nodes})"))
    }

    fn transfer(mut self, pins: Option<&str>) -> Result<String> {
        let input = self
            .0
            .remove("iprobe")
            .or_else(|| self.0.remove("input"))
            .ok_or("tf requires an input source")?;
        let output = if let Some(group) = pins {
            format!("v{group}")
        } else if let Some(branch) = self.0.remove("oprobe") {
            format!("i({branch})")
        } else {
            let raw = self.raw("output")?;
            match tokens(&raw)?.as_slice() {
                [kind, group]
                    if matches!(kind.to_ascii_lowercase().as_str(), "v" | "i")
                        && group.starts_with('(') =>
                {
                    format!("{kind}{group}")
                }
                [group] if group.starts_with('(') => format!("v{group}"),
                [node] => format!("v({node})"),
                _ => return Err("tf requires V(out[,ref]) or I(branch)".into()),
            }
        };
        self.annotate()?;
        self.finish()?;
        Ok(format!(".tf {output} {input}"))
    }

    pub(super) fn limits(&mut self) -> Result<(String, String)> {
        if self.0.contains_key("center") {
            let center = self.expr("center")?;
            let span = self.optional("span", "0")?;
            Ok((
                format!("{{{center}-{span}/2}}"),
                format!("{{{center}+{span}/2}}"),
            ))
        } else {
            Ok((self.optional("start", "0")?, self.expr("stop")?))
        }
    }

    pub(super) fn sweep(&mut self) -> Result<(String, super::FrequencyGrid<String>)> {
        use super::Spacing;
        let explicit = self
            .0
            .remove("values")
            .map(|v| -> Result<Vec<String>> {
                let list = v
                    .strip_prefix('[')
                    .and_then(|s| s.strip_suffix(']'))
                    .ok_or("expected values=[frequencies]")?;
                let values = vector_fields(list)?
                    .iter()
                    .map(|s| expression(s))
                    .collect::<Result<Vec<_>>>()?;
                if values.is_empty() {
                    return Err("empty frequency vector".into());
                }
                Ok(values)
            })
            .transpose()?
            .unwrap_or_default();
        let (start, stop, range) = if self.0.contains_key("freq") {
            let freq = self.expr("freq")?;
            (freq.clone(), freq, true)
        } else if !explicit.is_empty()
            && !self.0.contains_key("center")
            && !self.0.contains_key("start")
            && !self.0.contains_key("stop")
        {
            // Explicit points may supplement a range. Without a range the
            // placeholder below would silently discard any spacing directive.
            for key in ["dec", "oct", "log", "lin", "step"] {
                if self.contains(key) {
                    return Err(format!("frequency {key} requires a sweep range").into());
                }
            }
            // A scalar placeholder lets the native hierarchy bind the analysis terminals.
            ("1".into(), "1".into(), false)
        } else {
            let (start, stop) = self.limits()?;
            (start, stop, true)
        };
        let (scale, count, spacing) = if self.0.contains_key("dec") {
            ("dec", self.expr("dec")?, Spacing::Native)
        } else if self.0.contains_key("oct") {
            ("oct", self.expr("oct")?, Spacing::Native)
        } else if self.contains("log") || self.contains("lin") {
            let (key, spacing) = if self.contains("log") {
                ("log", Spacing::Log)
            } else {
                ("lin", Spacing::Native)
            };
            let intervals = self.expr(key)?;
            // Bind all three expressions in the analysis scope. Leave a zero
            // count for the native point-count check unless the span is zero.
            let invalid = format!("({intervals}==0)*(1-({start}=={stop}))");
            ("lin", format!("{{{intervals}+1-{invalid}}}"), spacing)
        } else if self.0.contains_key("step") {
            (
                "lin",
                "1".into(),
                Spacing::Step(expression(&self.raw("step")?)?),
            )
        } else {
            ("lin", "51".into(), Spacing::Auto)
        };
        Ok((
            format!("{scale} {count} {start} {stop}"),
            super::FrequencyGrid {
                spacing,
                explicit,
                range,
            },
        ))
    }
}

// An index in this declaration table, never a path or a deck-provided id.
#[derive(Clone, Copy, PartialEq)]
struct VaMasterId(usize);

struct VaMaster {
    unit: Arc<Unit>,
    module: usize,
    defaults: Vec<(String, String)>,
}

impl VaMaster {
    fn model_card(&self, name: &str, overrides: &[(String, String)]) -> Result<String> {
        let descriptor = &self.unit.modules[self.module].name;
        let mut card = format!(".model {name} {descriptor}");
        // An alter can add operands to the generated declaration. Keep their
        // order and apply instance values last, including for OSDI aliases.
        let replaced: BTreeSet<_> = overrides.iter().map(|(key, _)| key).collect();
        let inherited = self
            .defaults
            .iter()
            .filter(|(key, _)| !replaced.contains(key));
        for (key, value) in inherited.chain(overrides) {
            card.push_str(&format!(
                " {key}={}",
                Params::model_value(key, value.clone())?
            ));
        }
        Ok(card)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Master {
    Cell(usize),
    Ahdl(VaMasterId),
    Builtin,
    Osdi,
    Mos1,
    Mtline,
}
#[derive(Default)]
struct Scope {
    parent: Option<usize>,
    cells: BTreeMap<String, (Master, bool)>,
    models: BTreeMap<String, (Master, bool)>,
    families: BTreeMap<String, Master>,
    dotted_ports: BTreeSet<String>,
}

impl Scope {
    // Only two SPICE declarations can share a spelling across namespaces.
    // The device prefix resolves SPICE calls. A Spectre call sees the cell
    // wrapper before its implementation model.
    fn declare(&mut self, key: String, master: Master, spice: bool) -> bool {
        let (own, other) = if matches!(master, Master::Cell(_)) {
            (&mut self.cells, &self.models)
        } else {
            (&mut self.models, &self.cells)
        };
        if other
            .get(&key)
            .is_some_and(|&(_, from_spice)| !spice || !from_spice)
        {
            return false;
        }
        own.insert(key, (master, spice)).is_none()
    }

    fn declare_model(&mut self, line: &Line, name: &str, master: Master) -> Result<()> {
        if !self.declare(name.to_ascii_lowercase(), master, line.spice) {
            return Err(format!("{}: duplicate model {name}", line.origin).into());
        }
        Ok(())
    }
}

pub(super) fn model_name(line: &Line) -> Option<&str> {
    let (cmd, args) = split(&line.text);
    ((!line.spice && cmd == "model") || (line.spice && cmd.eq_ignore_ascii_case(".model")))
        .then(|| split(args).0)
}

pub(super) struct Declarations {
    pub(super) info: super::InfoCards,
    pub(super) source_mode: SourceMode,
    scopes: Vec<Scope>,
    va: Vec<VaMaster>,
    globals: BTreeSet<String>,
    scope: usize,
    scope_at: Vec<usize>,
    dc_cards: Vec<usize>,
    analyses: BTreeMap<String, zams_solve::SourceLine>,
    taken: BTreeSet<String>,
    pub(super) osdi: Option<(String, zams_solve::SourceLine)>,
    pub(super) grids: Vec<(String, super::FrequencyGrid<String>, String)>,
    pub(super) envlp_tags: Vec<String>,
    pub(super) hb_tags: Vec<(String, bool)>,
    pub(super) pac_sources: BTreeMap<String, String>,
    pub(super) dc_grids: Vec<super::DcGrid>,
    pub(super) grid_card: Option<String>,
    pub(super) startup: crate::front::Startup,
    pub(super) sp: Option<super::SpAnalysis>,
    pub(super) device: Option<super::Device>,
    pub(super) alias: Option<(String, String)>,
}
impl Declarations {
    pub fn new(lines: &[Line]) -> Result<Self> {
        Self::collect(lines, false)
    }

    // Only unconditional models can hide an outer cell before instance binding.
    // Defer guarded models, validation and duplicate checks to the selected body.
    pub(super) fn unconditional(lines: &[Line]) -> Result<Self> {
        Self::collect(lines, true)
    }

    fn collect(lines: &[Line], cells_only: bool) -> Result<Self> {
        let mut scopes = vec![Scope::default()];
        let mut va = Vec::new();
        let mut current = 0;
        let mut openings = Vec::new();
        let mut guards = super::parameters::Guards::default();
        let mut taken = BTreeSet::new();
        let mut scope_at = Vec::with_capacity(lines.len());
        let mut dc_cards = Vec::new();
        let mut top_dc = None;
        let mut candidates = Vec::new();
        let globals = if cells_only {
            BTreeSet::new()
        } else {
            global_nodes(lines)?
        };
        let mut spellings = BTreeMap::new();
        let mut masters = vec![BTreeMap::new()];
        for (index, line) in lines.iter().enumerate() {
            scope_at.push(current);
            if cells_only && guards.guarded(line) {
                continue;
            }
            let (cmd, args) = split(&line.text);
            let at = |e| super::located(Some(&line.origin), e);
            if !line.spice {
                if matches!(cmd, "subckt" | "model") {
                    let name = crate::front::subckt_name(args);
                    masters[current].insert(name.to_ascii_lowercase(), (name, &line.origin));
                }
                if let Some(params) = super::option_args(cmd, args) {
                    check_options(params).map_err(at)?;
                } else if super::is_parameters(&line.text) && line.text.contains(',') {
                    check_assignments(&line.text["parameters".len()..]).map_err(at)?;
                } else if cells_only && cmd == "global" && tokens(args).map_err(at)?.is_empty() {
                    return Err(format!("{}: expected a node after global", line.origin).into());
                }
            }
            if let Some(Include::Ahdl { unit, module }) = line.include.as_deref() {
                let name = &unit.modules[*module].name;
                let id = VaMasterId(va.len());
                let words = tokens(&line.text).map_err(at)?;
                let ["model", _, _, rest @ ..] = words.as_slice() else {
                    return Err(format!("{}: invalid AHDL model declaration", line.origin).into());
                };
                va.push(VaMaster {
                    unit: unit.clone(),
                    module: *module,
                    defaults: Params::read(rest)
                        .and_then(|p| p.in_order(rest))
                        .map_err(at)?,
                });
                let key = name.to_ascii_lowercase();
                taken.insert(key.clone());
                if !scopes[current].declare(key, Master::Ahdl(id), false) && !cells_only {
                    return Err(
                        format!("{}: duplicate Spectre declaration {name}", line.origin).into(),
                    );
                }
                continue;
            }
            if cells_only {
                if let Some(name) = model_name(line) {
                    // Only the distinction between cell and non-cell matters here.
                    scopes[current].declare_model(line, name, Master::Osdi)?;
                    continue;
                }
                if !line.opens_cell() && !line.closes_cell() {
                    continue;
                }
            }
            taken.insert(cmd.to_ascii_lowercase());
            let words = tokens(&line.text).map_err(at)?;
            let Some((&first, tail)) = words.split_first() else {
                return Err(format!("{}: expected a statement", line.origin).into());
            };
            let name = words.get(1).copied().unwrap_or("");
            if !cells_only {
                if line.spice {
                    if !cmd.starts_with('.') && !cmd.eq_ignore_ascii_case("pre_osdi") {
                        candidates.push((index, first, None));
                    }
                } else if !matches!(cmd, "subckt" | "ends" | "parameters" | "global" | "model") {
                    if let Some((pins, master, _)) = instance_parts(tail) {
                        let known = primitive(master)
                            || (pins[0].starts_with('(')
                                && !matches!(master, "noise" | "tf" | "xf" | "pz"));
                        candidates.push((index, first, (!known).then_some(master)));
                    }
                }
            }
            let keyword = if line.spice {
                cmd.to_ascii_lowercase()
            } else {
                cmd.into()
            };
            match keyword.as_str() {
                _ if line.opens_cell() => {
                    openings.push((name, &line.origin));
                    if line.spice {
                        crate::front::validate_subckt(args).map_err(at)?;
                    } else if !zams_solve::SpiceTemplate::spectre_circuit_name(name) {
                        return Err(format!(
                            "{}: invalid Spectre subckt name {name:?}",
                            line.origin
                        )
                        .into());
                    }
                    let child = scopes.len();
                    masters.push(BTreeMap::new());
                    if !scopes[current].declare(
                        name.to_ascii_lowercase(),
                        Master::Cell(child),
                        line.spice,
                    ) {
                        return Err(format!(
                            "{}: duplicate Spectre declaration {name}",
                            line.origin
                        )
                        .into());
                    }
                    let (positional, _) = split_assignments(&words);
                    // Specialization emits a SPICE header with folded ports.
                    // Check formals here while the original line is available.
                    let mut dotted_ports = BTreeSet::new();
                    let mut formals = BTreeSet::new();
                    for port in positional
                        .iter()
                        .skip(2)
                        .flat_map(|word| crate::front::terminal_fields(word))
                    {
                        if !line.spice && !formals.insert(port) {
                            return Err(format!(
                                "{}: duplicate formal pin {port} in subckt {name}",
                                line.origin
                            )
                            .into());
                        }
                        if !line.spice && port == "0" {
                            return Err(format!(
                                "{}: SPICE binds Spectre formal pin {port} to ground. Rename the pin",
                                line.origin
                            )
                            .into());
                        }
                        if port.contains(['.', '%']) {
                            dotted_ports.insert(port.to_ascii_lowercase());
                        }
                    }
                    scopes.push(Scope {
                        parent: Some(current),
                        dotted_ports,
                        ..Default::default()
                    });
                    current = scopes.len() - 1;
                }
                _ if line.closes_cell() => {
                    // Specialization emits folded SPICE boundaries. Check the
                    // original native closing name before its case is lost.
                    let Some((open, _)) = openings.pop() else {
                        return Err(format!("{}: unmatched ends", line.origin).into());
                    };
                    if !tail.is_empty()
                        && tail != [open]
                        && !(line.spice && tail.len() == 1 && tail[0].eq_ignore_ascii_case(open))
                    {
                        return Err(format!("{}: expected ends {open}", line.origin).into());
                    }
                    current = scopes[current].parent.unwrap_or(0);
                }
                "model" | ".model" if model_name(line).is_some() => {
                    taken.insert(name.to_ascii_lowercase());
                    let ty = words.get(2).copied().unwrap_or("");
                    let native = match ty.to_ascii_lowercase().as_str() {
                        "mtline" if !line.spice => Master::Mtline,
                        ty if line.spice
                            && zams_solve::SpiceTemplate::spectre_builtin_model(ty) =>
                        {
                            Master::Builtin
                        }
                        "diode" | "d" | "sw" | "resistor" | "capacitor" => Master::Builtin,
                        "nmos" | "pmos"
                            if !line.spice
                                && Params::model(name, &words[3..])
                                    .map_err(at)?
                                    .0
                                    .get("level")
                                    .is_some_and(|l| matches!(number(l), Ok(72. | 73.))) =>
                        {
                            Master::Osdi
                        }
                        "nmos" | "pmos" | "mos1" if !line.spice => Master::Mos1,
                        _ => Master::Osdi,
                    };
                    // Lower family calls as MOS instances. The solver picks the
                    // actual bin after binding geometry in the instance scope.
                    if matches!(native, Master::Mos1 | Master::Osdi) {
                        if let Some(base) = model_family(tail).map_err(at)? {
                            if !line.spice {
                                masters[current]
                                    .insert(base.to_ascii_lowercase(), (base, &line.origin));
                            }
                            scopes[current]
                                .families
                                .insert(base.to_ascii_lowercase(), native);
                        }
                    }
                    scopes[current].declare_model(line, name, native)?;
                }
                "global" | "parameters" | ".global" | ".param" => (),
                "ic" | "nodeset" if matches!(tail, [_, "=", ..]) => (),
                _ => {
                    let mut bare = false;
                    let sweep = if line.spice {
                        keyword == ".dc"
                    } else if let [_, "dc", args @ ..] = words.as_slice() {
                        bare = super::parameter_fields(args).map_err(at)?.is_empty();
                        // An annotation-only operating point can accompany a sweep.
                        line.outer.is_some()
                            || ((instance_parts(tail).is_none()
                                || super::parameter_group(args).is_some())
                                && !Params::dc_params(args)
                                    .map_err(|e| super::located(Some(&line.origin), e))?
                                    .0
                                    .is_empty())
                    } else {
                        false
                    };
                    if current == 0 && (sweep || bare) {
                        if let Some(first) = top_dc.replace(&line.origin) {
                            return Err(format!(
                                "{}: duplicate dc analysis (first at {first})",
                                line.origin
                            )
                            .into());
                        }
                    }
                    if sweep {
                        dc_cards.push(index);
                    }
                }
            }
            if !line.spice {
                let mut check = |n: &str| -> Result<()> {
                    // Sweep discovery sees formals before bind_ground_formals
                    // gives a local gnd its private spelling.
                    if !cells_only {
                        check_ground(n).map_err(at)?;
                    }
                    if !zams_solve::SpiceTemplate::spectre_circuit_name(n) {
                        return Err(
                            format!("{}: unsupported Spectre node {n:?}", line.origin).into()
                        );
                    }
                    let key = n.to_ascii_lowercase();
                    let scope = if globals.contains(&key) { 0 } else { current };
                    let prior = spellings
                        .entry((scope, key))
                        .or_insert_with(|| n.to_owned());
                    if prior != n {
                        return Err(format!(
                            "{}: case-distinct Spectre nets {prior} and {n}",
                            line.origin
                        )
                        .into());
                    }
                    Ok(())
                };
                // Positional terminals can disappear into a SPICE card during
                // lowering, so check them alongside grouped terminals here.
                let pins = match words.as_slice() {
                    ["subckt", _, tail @ ..] => split_assignments(tail).0,
                    ["global", nodes @ ..] => nodes,
                    ["ic" | "nodeset", args @ ..] if matches!(args, [_, "=", ..]) => {
                        for (_, node) in assignment_keys(args) {
                            check(node)?;
                        }
                        &[]
                    }
                    ["parameters" | "model" | "ends", ..] => &[],
                    [cmd, ..] if cmd.starts_with('.') => &[],
                    [_, tail @ ..] => instance_parts(tail).map_or(&[][..], |(pins, _, _)| pins),
                    [] => &[],
                };
                for n in pins
                    .iter()
                    .flat_map(|pin| crate::front::terminal_fields(pin))
                {
                    // A qualified analysis probe does not declare a net
                    // in this scope. Its components may contain %2e or %25.
                    if matches!(words.get(1 + pins.len()), Some(&("xf" | "tf")))
                        && n.contains(['.', '%'])
                    {
                        continue;
                    }
                    check(n)?;
                }
            }
        }
        if let Some((name, origin)) = openings.last() {
            return Err(format!("{origin}: missing ends {name}").into());
        }
        // A later outer declaration is visible inside earlier cells. Check
        // only ancestors, before specialization folds or renames the masters.
        for (i, names) in masters.iter().enumerate() {
            let mut parent = scopes[i].parent;
            while let Some(id) = parent {
                for (key, (local, origin)) in names {
                    if let Some((outer, first)) = masters[id].get(key).filter(|(n, _)| n != local) {
                        return Err(format!("{origin}: case-distinct Spectre masters {outer} and {local} (outer declaration at {first})").into());
                    }
                }
                parent = scopes[id].parent;
            }
        }
        let mut declarations = Self {
            source_mode: SourceMode::Waveform,
            scopes,
            va,
            globals,
            dc_cards,
            analyses: BTreeMap::new(),
            scope: 0,
            scope_at,
            taken,
            osdi: None,
            grids: Default::default(),
            dc_grids: Vec::new(),
            envlp_tags: Vec::new(),
            hb_tags: Vec::new(),
            pac_sources: BTreeMap::new(),
            info: Default::default(),
            grid_card: None,
            startup: Default::default(),
            sp: None,
            device: None,
            alias: None,
        };
        // Positional calls can refer to a model or cell declared later.
        // Check their original names before lowering can generate aliases.
        let mut instances = BTreeMap::new();
        for (index, name, master) in candidates {
            if master.is_some_and(|m| !declarations.declared(index, m)) {
                continue;
            }
            let key = name.to_ascii_lowercase();
            let origin = &lines[index].origin;
            let scope = declarations.scope_at[index];
            if let Some(first) = instances.insert((scope, key.clone()), origin) {
                return Err(format!(
                    "{origin}: duplicate Spectre instance {name} (first defined at {first})"
                )
                .into());
            }
            declarations.taken.insert(key);
        }
        Ok(declarations)
    }
    pub(super) fn ahdl_units(&self) -> BTreeMap<String, Arc<Unit>> {
        self.va
            .iter()
            .map(|master| (master.unit.key.clone(), master.unit.clone()))
            .collect()
    }

    pub(super) fn top_level(&self, index: usize) -> bool {
        self.scope_at[index] == 0
    }

    // Batch execution has already selected a run. At this point duplicate
    // top-level grids compete for a single slot. Local copies are checked
    // after instance selection, and a declared master takes precedence.
    fn record_analysis(&mut self, kind: &str, line: &Line) -> Result<()> {
        if self.scope == 0 {
            if let Some(first) = self.analyses.insert(kind.into(), line.origin.clone()) {
                // Preserve the native and RF diagnostics with both origins.
                let message = match kind {
                    "ac" | "noise" | "stb" | "tran" => format!("duplicate {kind} analysis"),
                    "tf" => "duplicate .tf analysis".into(),
                    "pz" => "multiple .pz analysis cards".into(),
                    "xf" | "hb" | "hbac" => {
                        format!("multiple {} analysis cards", kind.to_ascii_uppercase())
                    }
                    _ => format!("multiple {kind} analysis cards"),
                };
                return Err(format!("{message} (first at {first})").into());
            }
        }
        Ok(())
    }

    pub(super) fn declared(&self, index: usize, name: &str) -> bool {
        self.master(self.scope_at[index], name).is_some()
    }

    pub(super) fn cell(&self, index: usize, master: &str) -> bool {
        self.cell_binding(index, master).unwrap_or(false)
    }

    // Only an absent name may fall through to the enclosing include site.
    pub(super) fn cell_binding(&self, index: usize, name: &str) -> Option<bool> {
        self.master(self.scope_at[index], name)
            .map(|master| matches!(master, Master::Cell(_)))
    }
    fn master(&self, from: usize, name: &str) -> Option<Master> {
        let key = name.to_ascii_lowercase();
        crate::front::lexical_scopes(&self.scopes, Some(from), |s| s.parent).find_map(|frame| {
            frame
                .cells
                .get(&key)
                .or_else(|| frame.models.get(&key))
                .map(|&(master, _)| master)
                .or_else(|| frame.families.get(&key).copied())
        })
    }
    fn unique_name(&mut self, mut tag: String) -> String {
        while !self.taken.insert(tag.clone()) {
            tag.push('_');
        }
        tag
    }
    pub(super) fn grid_name(&mut self, analysis: &str) -> String {
        self.unique_name(format!("__zams_{analysis}_grid"))
    }
    pub(super) fn name(&mut self, name: &str, kind: char) -> String {
        let name = name.to_ascii_lowercase();
        if name.starts_with(kind) {
            return name;
        }
        let internal = self.unique_name(format!("{kind}__{name}"));
        self.alias = Some((internal.clone(), name));
        internal
    }
    // Bind the terminals and expressions in the native hierarchy. Only
    // the metadata template sees this instance.
    pub(super) fn port_instance(
        &mut self,
        name: &str,
        port: crate::rf::SpicePort<'_>,
        pac: Option<String>,
        spectre: bool,
    ) -> String {
        let tag = self.grid_name("port");
        let mut model = format!(".model {tag} __cli_port");
        if let Some(phasor) = pac {
            self.pac_sources
                .insert(tag.clone(), name.to_ascii_lowercase());
            model.push(' ');
            model.push_str(&phasor);
        }
        self.grid_card = Some(model);
        self.device = Some(super::Device::Port { spectre });
        let [p, n] = port.pins;
        let mut card = format!("{} {p} {n} {tag}", self.name(name, 'n'));
        let enabled = port
            .noise
            .enabled
            .map(|s| match crate::front::option_bool(s) {
                Some(true) => "1",
                Some(false) => "0",
                None => s,
            });
        for (key, value) in [
            ("num", port.number),
            ("r", Some(port.z0)),
            ("dc", Some(port.dc)),
            ("noise", enabled),
            ("noisetemp_k", port.noise.kelvin),
        ] {
            if let Some(value) = value {
                card.push_str(&format!(" {key}={value}"));
            }
        }
        card
    }

    pub(super) fn spice_sp(
        &mut self,
        args: &str,
        origin: &zams_solve::SourceLine,
    ) -> Result<String> {
        let fields = crate::rf::spice_sweep_fields(args)?;
        if self.sp.is_some() {
            return Err("multiple SP analysis cards".into());
        }
        self.sp = Some(super::SpAnalysis {
            origin: origin.clone(),
            intervals: false,
            scale: fields.scale.into(),
            mixed_mode: fields.mixed,
            ports: Vec::new(),
            noise: None,
        });
        let tag = self.grid_name("sp");
        self.grids.push((
            "sp".into(),
            super::FrequencyGrid {
                spacing: super::Spacing::Native,
                explicit: Vec::new(),
                range: true,
            },
            tag.clone(),
        ));
        let noise = fields
            .noise
            .map(|n| format!(" noise={n}"))
            .unwrap_or_default();
        Ok(format!(
            ".model {tag} grid count={} start={} stop={}{noise}",
            fields.count, fields.start, fields.stop
        ))
    }

    fn probe_paths(&self, index: usize, pins: &[String; 2]) -> [Option<String>; 2] {
        // The metadata instance binds ordinary terminals (including ports
        // and globals). Qualified probes are paths relative to this scope,
        // not literal terminal names to be escaped by the instance reader.
        let scope = &self.scopes[self.scope_at[index]];
        pins.each_ref().map(|pin| {
            (pin.contains(['.', '%'])
                && !scope.dotted_ports.contains(pin)
                && !self.globals.contains(pin))
            .then(|| pin.clone())
        })
    }

    pub(super) fn xf_instance(
        &mut self,
        index: usize,
        pins: &[String; 2],
        sweep: &str,
        model: &str,
    ) -> Result<String> {
        let parts = crate::front::tokens(sweep)?;
        let [scale, count, start, stop] = parts[..] else {
            return Err("expected XF sweep scale, count, start and stop".into());
        };
        self.device = Some(super::Device::Xf {
            scale: scale.to_owned(),
            paths: self.probe_paths(index, pins),
        });
        let name = self.unique_name(format!("n{model}"));
        Ok(format!(
            "{name} {} {model} count={count} start={start} stop={stop}",
            pins.join(" ")
        ))
    }

    fn laplace(
        &mut self,
        name: &str,
        pins: &str,
        filter: super::laplace::Filter,
        args: &str,
    ) -> String {
        let tag = self.grid_name("laplace");
        self.grid_card = Some(format!(".model {tag} __cli_laplace"));
        self.device = Some(super::Device::Laplace(filter));
        format!("{} {pins} {tag}{args}", self.name(name, 'n'))
    }

    pub(super) fn spice_laplace(&mut self, name: &str, args: &str) -> Result<Option<String>> {
        let (p, tail) = split(args);
        let (n, tail) = split(tail);
        let (tail, td) = crate::cards::take_scalar_option(tail, "TD")?;
        let Some(card) = crate::devices::laplace::Card::recognize(&tail)? else {
            return Ok(None);
        };
        if td.is_some() {
            return Err(
                zams_api::support::binding_error(zams_api::support::Kind::Delay, name).into(),
            );
        }
        let [cp, cn] = card.input;
        let [num, den] = card.polynomials;
        let (filter, args) =
            super::laplace::Filter::operands(name.starts_with(['E', 'e']), false, "1", &num, &den)?;
        Ok(Some(self.laplace(
            name,
            &format!("{p} {n} {cp} {cn}"),
            filter,
            &args,
        )))
    }

    pub(super) fn nport(
        &mut self,
        name: &str,
        pins: &str,
        file: &str,
        multiplier: Option<&str>,
        clip: bool,
        origin: &zams_solve::SourceLine,
    ) -> Result<String> {
        let tag = self.grid_name("nport");
        self.grid_card = Some(format!(".model {tag} __cli_nport"));
        self.device = Some(super::Device::Nport(
            crate::cards::nport_path(file, origin)?,
            clip,
        ));
        // Native model elaboration combines a local m with the enclosing
        // instance factors, or supplies $mfactor when m is absent.
        let option = multiplier.map(|m| format!(" m={m}")).unwrap_or_default();
        Ok(format!("{} {pins} {tag}{option}", self.name(name, 'n')))
    }

    pub(super) fn hb(&mut self, card: crate::rf::HbCard) -> String {
        let tag = self.grid_name("hb");
        self.hb_tags.push((tag.clone(), card.autonomous));
        let mut model = format!(".model {tag} grid");
        if let Some((fund, k)) = card.grid {
            model.push_str(&format!(" fund={fund} harmonics={k}"));
        }
        if let Some(pins) = card.pins {
            self.grid_card = Some(model);
            self.device = Some(super::Device::OscProbe);
            format!(
                "{} {} {tag}",
                self.unique_name(format!("n{tag}")),
                pins.join(" ")
            )
        } else {
            model
        }
    }

    pub fn lower(
        &mut self,
        line: &Line,
        index: usize,
        inputs: &mut BTreeSet<PathBuf>,
        files: &mut pwl::Files,
    ) -> Result<Option<(bool, String)>> {
        self.scope = self.scope_at[index];
        let w = tokens(&line.text)?;
        let spice = |s| Ok(Some((true, s)));
        match w.as_slice() {
            ["model", name, _, ..]
                if let Some(Master::Ahdl(id)) = self.master(self.scope, name) =>
            {
                spice(self.va[id.0].model_card(name, &[])?)
            }
            ["model", name, "mtline", rest @ ..] => spice(format!(
                ".model {name} __cli_mtline {}",
                super::mtline::operands(Params::model(name, rest)?.0)?
            )),
            ["model", name, ty @ ("diode" | "resistor" | "capacitor"), rest @ ..] => {
                let mut params = Params::model(name, rest)?;
                if *ty == "capacitor"
                    && params
                        .0
                        .remove("c")
                        .and_then(|c| params.0.insert("cap".into(), c))
                        .is_some()
                {
                    return Err("duplicate capacitor model c and cap".into());
                }
                let kind = &ty[..1];
                if *ty == "resistor" && params.0.keys().any(|k| k != "r" && k != "res") {
                    return Err("unsupported resistor model parameter, specify a nominal r".into());
                }
                spice(format!(".model {name} {kind} {}", params.render(true)?))
            }
            ["model", name, ty, rest @ ..] => {
                let mut p = Params::model(name, rest)?;
                if self.master(self.scope, name) == Some(Master::Mos1) {
                    if let Some(level) = p.0.remove("level") {
                        if number(&level)? != 1. {
                            return Err(format!("unsupported {ty} level {level}").into());
                        }
                    }
                    let polarity = p.0.remove("type").unwrap_or_else(|| {
                        if ty.eq_ignore_ascii_case("pmos") {
                            "p".into()
                        } else {
                            "n".into()
                        }
                    });
                    let model = match polarity.as_str() {
                        "p" | "pmos" | "-1" => "__cli_pmos1",
                        "n" | "nmos" | "1" | "+1" => "__cli_nmos1",
                        _ => return Err(format!("invalid MOS polarity {polarity}").into()),
                    };
                    return spice(format!(".model {name} {model} {}", p.render(true)?));
                }
                let mut card = if matches!(*ty, "bsimcmg" | "bsimcmg_va" | "nmos" | "pmos") {
                    let kind = match p.0.remove("type").as_deref() {
                        Some("n" | "nmos" | "1" | "+1") => "nmos",
                        Some("p" | "pmos" | "-1") => "pmos",
                        None if *ty == "pmos" => "pmos",
                        None => "nmos",
                        Some(value) => return Err(format!("invalid MOS polarity {value}").into()),
                    };
                    let level =
                        p.0.remove("level")
                            .map(|value| number(&value))
                            .transpose()?
                            .unwrap_or(72.);
                    let descriptor = match level {
                        72. => "bsimcmg_va",
                        73. if !ty.starts_with("bsimcmg") => "hisimhv_va",
                        _ => return Err(format!("unsupported {ty} level {level}").into()),
                    };
                    self.osdi
                        .get_or_insert_with(|| (descriptor.into(), line.origin.clone()));
                    let polarity = if kind == "pmos" { -1 } else { 1 };
                    format!(".model {name} {descriptor} type={polarity}")
                } else {
                    let descriptor = match *ty {
                        "osdi" => p
                            .osdi_descriptor()
                            .ok_or("expected OSDI model descriptor")?,
                        "psp103" => "psp103va".into(),
                        "pspnqs103" => "pspnqs103va".into(),
                        _ => ty.to_string(),
                    };
                    self.osdi
                        .get_or_insert_with(|| (descriptor.clone(), line.origin.clone()));
                    format!(".model {name} {}", descriptor.trim_matches('"'))
                };
                for (key, value) in p.in_order(rest)? {
                    card.push_str(&format!(" {key}={}", Params::model_value(&key, value)?));
                }
                spice(card)
            }
            ["parameters", args @ ..] => {
                // Keep the declaration and its case-sensitive names in Spectre scope.
                // Normalize its literals before the native elaborator binds them.
                let fields = super::parameter_fields(args)?;
                let mut card = String::from("parameters");
                for (i, field) in fields.iter().enumerate() {
                    card.push(' ');
                    if *field == "=" || fields.get(i + 1) == Some(&"=") {
                        card.push_str(field);
                    } else {
                        // The native elaborator joins the fields before grouping operators.
                        card.push_str(&normalize_literals(field, None)?);
                    }
                }
                Ok(Some((false, card)))
            }
            ["subckt" | "ends" | "global", ..] => Ok(None),
            // Resolve a grouped or positional instance before testing analysis
            // keywords. A genuine "run dc dev=..." has no positional pins.
            [name, tail @ ..]
                if let Some((pins, master, rest)) = instance_parts(tail)
                    && let Some(kind) = self.master(self.scope, master) =>
            {
                for pin in pins {
                    check_ground(pin)?;
                }
                let group = pins.join(" ");
                let nodes = group
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .unwrap_or(&group);
                match kind {
                    Master::Ahdl(id) => {
                        let master = &self.va[id.0];
                        let module = &master.unit.modules[master.module];
                        if pin_names(nodes).count() != module.ports {
                            return Err(format!(
                                "AHDL module {} expects {} terminals",
                                module.name, module.ports
                            )
                            .into());
                        }
                        // A Verilog-A parameter belongs to the compiled model.
                        // Give overrides a private model in the caller's scope,
                        // leaving instance operands such as m on the device.
                        let (overrides, instance): (Vec<_>, Vec<_>) = Params::read(rest)?
                            .in_order(rest)?
                            .into_iter()
                            .partition(|(key, _)| module.parameters.contains(key));
                        let model = if overrides.is_empty() {
                            module.name.clone()
                        } else {
                            let tag = self.unique_name(format!("__ahdl_{index}"));
                            self.grid_card = Some(self.va[id.0].model_card(&tag, &overrides)?);
                            tag
                        };
                        let name = self.name(name, 'n');
                        spice(format!(
                            "{name} {nodes} {model} {}",
                            Params::render_pairs(instance, false)?
                        ))
                    }
                    Master::Mos1 | Master::Osdi => {
                        if kind == Master::Mos1 {
                            self.device = Some(super::Device::Mos1);
                        }
                        // A single OSDI port has no MOS terminal pair.
                        let one_port = kind == Master::Osdi && pin_names(nodes).count() == 1;
                        let name = self.name(name, if one_port { 'n' } else { 'm' });
                        spice(format!(
                            "{name} {nodes} {master} {}",
                            Params::render_pairs(Params::read(rest)?.in_order(rest)?, false)?
                        ))
                    }
                    Master::Mtline => {
                        let params = super::mtline::instance(Params::read(rest)?)?;
                        self.device = Some(super::Device::Mtline);
                        spice(format!("{} {nodes} {master}{params}", self.name(name, 'n')))
                    }
                    Master::Cell(_) | Master::Builtin => {
                        // Native primitive keywords are case sensitive, while
                        // lexical master lookup folds case. Use the folded
                        // namespace without changing instance or path names.
                        let native = matches!(
                            master,
                            "diode" | "resistor" | "capacitor" | "inductor" | "vsource" | "isource"
                        );
                        if !native && group.starts_with('(') {
                            return Ok(None);
                        }
                        let master = if native {
                            master.to_ascii_uppercase()
                        } else {
                            master.to_owned()
                        };
                        Ok(Some((
                            false,
                            format!("{name} ({nodes}) {master} {}", rest.join(" ")),
                        )))
                    }
                }
            }
            // The native parser expects grouped pins. Resolve the positional master
            // before grouping so a terminal may itself be an analysis keyword.
            [name, tail @ ..]
                if let Some((pins, master, rest)) = instance_parts(tail)
                    && !pins[0].starts_with('(')
                    && primitive(master) =>
            {
                for pin in pins {
                    check_ground(pin)?;
                }
                let mut grouped = line.clone();
                grouped.text = format!("{name} ({}) {master} {}", pins.join(" "), rest.join(" "));
                Ok(self
                    .lower(&grouped, index, inputs, files)?
                    .or(Some((false, grouped.text))))
            }
            [directive @ ("ic" | "nodeset"), args @ ..] if matches!(args, [_, "=", ..]) => {
                let mut card = format!(".{directive}");
                // Declaration collection already checked the circuit names.
                // Parameter keys have a narrower alphabet than these nets.
                let mut seen = BTreeSet::new();
                super::parameters::visit(args, |node, value| {
                    check_ground(node)?;
                    if !seen.insert(node.to_ascii_lowercase()) {
                        return Err(format!("duplicate {directive} node {node}").into());
                    }
                    card.push_str(&format!(" v({node})={{{}}}", expression(&value.join(" "))?));
                    Ok(())
                })?;
                spice(card)
            }
            [name, "info", args @ ..] => {
                if !self.top_level(index) {
                    return Err("info requires top level".into());
                }
                let mut p = Params::read(args)?;
                let what = p.raw("what")?;
                let kind = crate::analysis::info::Kind::parse(what.trim_matches('"'))?;
                if let Some(to) = p.0.remove("where") {
                    if !matches!(to.as_str(), "rawfile" | "screen") {
                        return Err("unsupported info where destination".into());
                    }
                }
                p.finish()?;
                if self
                    .info
                    .cards
                    .insert(name.to_ascii_lowercase(), kind)
                    .is_some()
                {
                    return Err(format!("duplicate info {name}").into());
                }
                spice("* info".into())
            }
            [name, "tran", args @ ..] => {
                self.record_analysis("tran", line)?;
                let mut p = Params::read(args)?;
                let annotated = p.contains("annotate");
                p.annotate()?;
                let timed = p.contains("infotimes") || p.contains("infoname");
                let mut times = None;
                if timed {
                    let values = p.vector("infotimes")?;
                    if values.is_empty() || self.info.grid.is_some() {
                        return Err("empty or duplicate infotimes".into());
                    }
                    let target =
                        p.0.remove("infoname")
                            .map(|s| s.trim_matches('"').to_ascii_lowercase());
                    let tag = self.grid_name("infotimes");
                    self.info.grid = Some((tag.clone(), target));
                    let fields = values
                        .into_iter()
                        .enumerate()
                        .map(|(i, v)| format!("t{i}={v}"))
                        .collect::<Vec<_>>()
                        .join(" ");
                    times = Some(format!(".model {tag} grid {fields}"));
                }
                let skipdc = p.0.remove("skipdc");
                self.startup.spectre(skipdc.as_deref(), &line.origin)?;
                let mut noise = Vec::new();
                for (key, option) in [
                    ("noisefmax", "fmax"),
                    ("noiseseed", "seed"),
                    ("noisescale", "scale"),
                ] {
                    if let Some(raw) = p.0.remove(key) {
                        let value = if key == "noiseseed" && raw.bytes().all(|b| b.is_ascii_digit())
                        {
                            raw
                        } else {
                            format!("{{{}}}", expression(&raw)?)
                        };
                        noise.push(format!("trannoise_{option}={value}"));
                    }
                }
                if let Some(raw) = p.0.remove("noiseflicker") {
                    noise.push(format!(
                        "trannoise_flicker={}",
                        u8::from(crate::rf::flicker_switch(&raw)?)
                    ));
                }
                if !noise.is_empty() {
                    self.grid_card = Some(format!(".options {}", noise.join(" ")));
                } else if skipdc.is_none() && !timed && !annotated {
                    return Ok(None);
                }
                if let Some(times) = times {
                    self.grid_card = Some(match self.grid_card.take() {
                        Some(noise) => format!("{noise}\n{times}"),
                        None => times,
                    });
                }
                // Leave time expressions and defaults to the native tran translator.
                Ok(Some((false, format!("{name} tran {}", p.assignments()))))
            }
            [_, "dc", rest @ ..] if !rest.is_empty() || line.outer.is_some() => {
                spice(self.dc(rest, line)?)
            }
            [_, "envlp", rest @ ..] => {
                self.record_analysis("envlp", line)?;
                let mut p = Params::read(rest)?;
                let (fund, second) = p.hb_operand(&["fund", "fundfreq", "fundfreqs"])?;
                let (k, k2) = p.hb_operand(&["harms", "harmonics", "maxharms"])?;
                if second.is_some() || k2.is_some() {
                    return Err(
                        "envlp requires one driven carrier [hb_input reason=ToneCount]".into(),
                    );
                }
                let stop = p.expr("stop")?;
                let tag = self.grid_name("envlp");
                let mut model = format!(".model {tag} grid fund={fund} harmonics={k} stop={stop}");
                self.envlp_tags.push(tag);
                for key in ["step", "minstep", "maxstep", "abstol", "reltol"] {
                    if p.contains(key) {
                        model.push_str(&format!(" {key}={}", p.expr(key)?));
                    }
                }
                p.annotate()?;
                p.finish()?;
                spice(model)
            }
            [_, kind @ ("hb" | "pss"), rest @ ..] => {
                self.record_analysis("hb", line)?;
                let mut p = Params::analysis(rest)?;
                if *kind == "pss" && (!p.contains("harms") || p.contains("oscprobe")) {
                    return Err(
                        "unsupported Spectre analysis pss: expected driven fund and harms=1..31"
                            .into(),
                    );
                }
                let (fund, fund2) = p.hb_operand(&["fund", "fundfreqs"])?;
                let (k, k2) = p.hb_operand(&["harmonics", "harms", "maxharms"])?;
                if *kind == "pss" && fund2.is_some() {
                    return Err("pss requires a single driven fundamental".into());
                }
                if fund2.is_none() && k2.is_some() {
                    return Err("two harmonic orders require two HB tones".into());
                }
                let pins = if let Some(probe) = p.0.remove("oscprobe") {
                    let nodes = probe
                        .strip_prefix('[')
                        .and_then(|s| s.strip_suffix(']'))
                        .unwrap_or(&probe);
                    Some(p.voltage_output(Some(nodes))?)
                } else {
                    None
                };
                p.annotate()?;
                p.finish()?;
                if fund2.is_some() && pins.is_some() {
                    return Err(
                        "autonomous HB requires one fundamental [hb_input reason=ToneCount]".into(),
                    );
                }
                let mut model = self.hb(crate::rf::HbCard {
                    grid: Some((&fund, &k)),
                    autonomous: pins.is_some(),
                    pins,
                });
                if let Some(second) = fund2 {
                    model.push_str(&format!(" fund2={second}"));
                    if let Some(k) = k2 {
                        model.push_str(&format!(" harmonics2={k}"));
                    }
                }
                spice(model)
            }
            [_, "tf", rest @ ..] if analysis_args(rest) => {
                self.record_analysis("tf", line)?;
                spice(Params::analysis(rest)?.transfer(None)?)
            }
            [_, group, "tf", rest @ ..] if group.starts_with('(') => {
                self.record_analysis("tf", line)?;
                spice(Params::analysis(rest)?.transfer(Some(group))?)
            }
            words if let Some(i) = frequency_analysis(words) => {
                let analysis = &words[i];
                if *analysis != "sp" {
                    self.record_analysis(analysis, line)?;
                }
                let rest = &words[i + 1..];
                let terminals = &words[1..i];
                for pin in terminals {
                    check_ground(pin)?;
                }
                let pins = (!terminals.is_empty()).then(|| terminals.join(" "));
                let sweep_error = |e| {
                    if *analysis == "sp" {
                        super::error(format!("SP frequency sweep: {e}"))
                    } else {
                        e
                    }
                };
                let mut p = Params::analysis(rest).map_err(sweep_error)?;
                if *analysis == "pz" {
                    let nodes = p.voltage_output(pins.as_deref())?;
                    let source = p.0.remove("iprobe").or_else(|| p.0.remove("input"));
                    p.annotate()?;
                    p.finish()?;
                    let tag = self.grid_name("pz");
                    self.grid_card = Some(format!(".model {tag} grid"));
                    self.device = Some(super::Device::Pz {
                        source,
                        paths: self.probe_paths(index, &nodes),
                    });
                    let instance = self.unique_name(format!("n{tag}"));
                    return spice(format!("{instance} {} {tag}", nodes.join(" ")));
                }
                let intervals = p.contains("lin") || p.contains("log");
                let (sweep, grid) = p.sweep().map_err(sweep_error)?;
                // The model-card IR already binds numeric expressions in their
                // declaring subcircuit. Keep custom grid operands in a private
                // data-only card until point elaboration has resolved that scope.
                let mut operands = grid
                    .explicit
                    .iter()
                    .enumerate()
                    .map(|(i, v)| format!("f{i}={{{v}}}"))
                    .collect::<Vec<_>>();
                if let super::Spacing::Step(v) = &grid.spacing {
                    operands.push(format!("step={{{v}}}"))
                }
                if matches!(
                    *analysis,
                    "sp" | "hbac" | "hbxf" | "hbnoise" | "pnoise" | "qpac" | "qpxf"
                ) {
                    let parts = crate::front::tokens(&sweep)?;
                    let [scale, count, start, stop] = parts[..] else {
                        return Err(format!("invalid {analysis} sweep").into());
                    };
                    operands.extend([format!("start={start}"), format!("stop={stop}")]);
                    if *analysis != "sp" {
                        operands.push(format!("{scale}={count}"));
                        if matches!(*analysis, "pnoise" | "hbnoise") && p.contains("flicker") {
                            let enabled = crate::rf::flicker_switch(&p.raw("flicker")?)?;
                            operands.push(format!("flicker={}", u8::from(enabled)));
                        }
                        let qp = matches!(*analysis, "qpac" | "qpxf");
                        for key in ["maxsideband", "refsideband"] {
                            if !p.contains(key) || (*analysis == "hbac" && key == "refsideband") {
                                continue;
                            }
                            if qp {
                                let (a, b) = p.hb_operand(&[key])?;
                                operands.push(format!("{key}={a}"));
                                if let Some(b) = b {
                                    operands.push(format!("{key}2={b}"));
                                } else if key == "refsideband" {
                                    return Err("QP refsideband requires [k1 k2]".into());
                                }
                            } else {
                                operands.push(format!("{key}={}", p.expr(key)?));
                            }
                        }
                        let tag = self.grid_name(analysis);
                        let mut instance = None;
                        if *analysis != "hbac" {
                            let voltage = pins.is_some() || p.contains("output");
                            let current = p.0.remove("oprobe");
                            if voltage && current.is_some() {
                                return Err("choose one HB output probe".into());
                            }
                            let nodes = if voltage {
                                p.voltage_output(pins.as_deref())?
                            } else {
                                ["0".into(), "0".into()]
                            };
                            self.device = Some(super::Device::HbOutput {
                                voltage,
                                current,
                                input: p.0.remove("iprobe"),
                            });
                            instance = Some(format!(
                                "{} {} {tag}",
                                self.unique_name(format!("n{tag}")),
                                nodes.join(" ")
                            ));
                        }
                        p.annotate()?;
                        p.finish()?;
                        self.grids.push((analysis.to_string(), grid, tag.clone()));
                        let model = format!(".model {tag} grid {}", operands.join(" "));
                        if let Some(instance) = instance {
                            self.grid_card = Some(model);
                            return spice(instance);
                        }
                        return spice(model);
                    }
                    operands.push(format!("count={count}"));
                    let mut ports = Vec::new();
                    if let Some(list) = p.0.remove("ports") {
                        let list = list
                            .strip_prefix('[')
                            .and_then(|s| s.strip_suffix(']'))
                            .ok_or("expected ports=[names]")?;
                        ports = tokens(list)?
                            .into_iter()
                            .map(str::to_ascii_lowercase)
                            .collect();
                        if ports.is_empty() {
                            return Err("empty SP ports list".into());
                        }
                    }
                    let noise = match p.0.remove("donoise").as_deref() {
                        None => None,
                        Some("yes") => Some(true),
                        Some("no") => Some(false),
                        _ => return Err("SP donoise requires yes or no".into()),
                    };
                    if self
                        .sp
                        .replace(super::SpAnalysis {
                            origin: line.origin.clone(),
                            intervals,
                            mixed_mode: match p.0.remove("mode").as_deref() {
                                None | Some("ss") => false,
                                Some("mm") => true,
                                _ => return Err("SP mode requires ss or mm".into()),
                            },
                            scale: scale.into(),
                            ports,
                            noise,
                        })
                        .is_some()
                    {
                        return Err("multiple SP analysis cards".into());
                    }
                }
                if *analysis == "xf" {
                    let pins = p.voltage_output(pins.as_deref())?;
                    p.annotate()?;
                    p.finish()?;
                    let tag = self.grid_name("xf");
                    self.grids.push(("xf".into(), grid, tag.clone()));
                    self.grid_card = Some(format!(".model {tag} grid {}", operands.join(" ")));
                    return spice(self.xf_instance(index, &pins, &sweep, &tag)?);
                }
                let mut tag = String::new();
                // A scalar sweep also needs an instance marker in a cell so
                // grid_model can detect multiple active copies of the card.
                if !operands.is_empty() || !self.top_level(index) {
                    tag = self.grid_name(analysis);
                    self.grid_card = Some(format!(".model {tag} grid {}", operands.join(" ")));
                }
                self.grids.push((analysis.to_string(), grid, tag));
                p.annotate()?;
                let args = match *analysis {
                    "noise" => {
                        let nodes = p.voltage_output(pins.as_deref())?;
                        let src =
                            p.0.remove("iprobe")
                                .or_else(|| p.0.remove("input"))
                                .ok_or("noise requires iprobe=input source")?;
                        format!("v({}) {src} {sweep}", nodes.join(","))
                    }
                    "stb" => format!("{} {sweep}", p.raw("probe")?),
                    _ => sweep,
                };
                p.finish().map_err(sweep_error)?;
                if *analysis == "sp" {
                    return spice(self.grid_card.take().ok_or("missing SP sweep operands")?);
                }
                spice(format!(".{analysis} {args}"))
            }
            [name, group, master, rest @ ..] if group.starts_with('(') && group.ends_with(')') => {
                let pins = &group[1..group.len() - 1];
                if *master == "relay" && !self.declared(index, master) {
                    if pins.split_whitespace().count() != 4 {
                        return Err("expected four relay pins".into());
                    }
                    let mut p = Params::read(rest)?;
                    let mut get =
                        |key, default| p.0.remove(key).map_or(Ok(default), |s| number(&s));
                    let lo = get("vt1", 0.)?;
                    let hi = get("vt2", lo + 1.)?;
                    let open = get("ropen", f64::INFINITY)?;
                    let closed = get("rclosed", 1.)?;
                    let m = p.multiplier()?;
                    p.finish()?;
                    if lo == hi || open <= 0. || closed <= 0. {
                        return Err("invalid relay thresholds or resistances".into());
                    }
                    // Retain the contact values and let native hierarchy
                    // binding qualify all four pins and the instance name.
                    let tag = self.grid_name("relay");
                    self.grid_card = Some(format!(".model {tag} __cli_relay"));
                    self.device = Some(super::Device::Relay {
                        lo,
                        hi,
                        open,
                        closed,
                    });
                    return spice(format!("{} {pins} {tag}{m}", self.name(name, 'n')));
                }
                if matches!(*master, "svcvs" | "svccs") {
                    let pins: Vec<_> = pin_names(pins).collect();
                    if pins.len() != 4 {
                        return Err(format!("{master} requires four terminals").into());
                    }
                    let (filter, args) =
                        super::laplace::Filter::read(*master == "svcvs", Params::read(rest)?)?;
                    return spice(self.laplace(name, &pins.join(" "), filter, &args));
                }
                if matches!(*master, "capacitor" | "inductor") {
                    let mut params = Params::read(rest)?;
                    // Keep the Spectre scale with the capacitor until its
                    // instance parameters are evaluated in the native scope.
                    if params.contains("ic")
                        && !(*master == "capacitor" && params.contains("scale"))
                    {
                        if pins.split_whitespace().count() != 2 {
                            return Err(format!("{master} requires two terminals").into());
                        }
                        let (kind, key) = if *master == "capacitor" {
                            ('c', "c")
                        } else {
                            ('l', "l")
                        };
                        let value = params.expr(key)?;
                        let ic = params.expr("ic")?;
                        let mut temperature = String::new();
                        for key in ["tc1", "tc2", "dtemp", "tnom"] {
                            if params.contains(key) {
                                temperature.push_str(&format!(" {key}={}", params.expr(key)?));
                            }
                        }
                        let m = params.multiplier()?;
                        params.finish()?;
                        return spice(format!(
                            "{} {pins} {value}{temperature} ic={ic}{m}",
                            self.name(name, kind)
                        ));
                    }
                }
                if *master == "nport" {
                    let mut params = Params::read(rest)?;
                    let file = params.raw("file")?;
                    let multiplier = params.contains("m").then(|| params.expr("m")).transpose()?;
                    let policy = params
                        .contains("passivity")
                        .then(|| params.raw("passivity"))
                        .transpose()?;
                    let clip = crate::touchstone::clip_policy(policy.as_deref())?;
                    params.finish()?;
                    return spice(self.nport(
                        name,
                        pins,
                        &file,
                        multiplier.as_deref(),
                        clip,
                        &line.origin,
                    )?);
                }
                if *master == "mtline" {
                    let model = self.grid_name("mtline");
                    self.grid_card = Some(format!(".model {model} __cli_mtline"));
                    let params = super::mtline::instance(Params::read(rest)?)?;
                    self.device = Some(super::Device::Mtline);
                    return spice(format!("{} {pins} {model}{params}", self.name(name, 'n')));
                }
                if *master == "tline" {
                    if pins.split_whitespace().count() != 4 {
                        return Err("tline requires four terminals".into());
                    }
                    let mut params = Params::read(rest)?;
                    let key = if params.0.contains_key("zo") {
                        "zo"
                    } else {
                        "z0"
                    };
                    let z0 = params.optional(key, "50")?;
                    let length = if params.0.contains_key("f") {
                        format!(
                            "F={} NL={}",
                            params.expr("f")?,
                            params.optional("nl", "0.25")?
                        )
                    } else {
                        format!("TD={}", params.expr("td")?)
                    };
                    let m = params.multiplier()?;
                    params.finish()?;
                    return spice(format!(
                        "{} {pins} Z0={z0} {length}{m}",
                        self.name(name, 't')
                    ));
                }
                if *master == "port" {
                    let mut pins = pins.split_whitespace();
                    let (Some(pos), Some(neg), None) = (pins.next(), pins.next(), pins.next())
                    else {
                        return Err("port requires two terminals".into());
                    };
                    let mut p = Params::read_with(rest, crate::rf::port_parameter)
                        .map_err(|e| format!("{name}: RF port: {e}"))?;
                    if p.contains("noisetemp") && p.contains("noisetemp_k") {
                        return Err(format!(
                            "{name}: specify either noisetemp in Celsius or noisetemp_k in Kelvin"
                        )
                        .into());
                    }
                    let number = p.contains("num").then(|| p.expr("num")).transpose()?;
                    let z0 = p.optional("r", "50")?;
                    let dc = p.optional("dc", "0")?;
                    let enabled =
                        p.0.remove("noise")
                            .map(|s| {
                                if crate::front::option_bool(&s).is_some() {
                                    Ok(s)
                                } else {
                                    expression(&s).map(|v| format!("{{{v}}}"))
                                }
                            })
                            .transpose()?;
                    let kelvin = if p.contains("noisetemp") {
                        let celsius = expression(&p.raw("noisetemp")?)?;
                        Some(format!("{{({celsius})+273.15}}"))
                    } else {
                        p.contains("noisetemp_k")
                            .then(|| p.expr("noisetemp_k"))
                            .transpose()?
                    };
                    if let Some(ty) = p.0.remove("type") {
                        if !matches!(ty.as_str(), "dc" | "sine") {
                            return Err(format!("unsupported port type {ty}").into());
                        }
                    }
                    if p.contains("pacdbm") {
                        return Err(format!("{name}: RF port pacdbm is unsupported. Use pacmag in open-circuit volts and pacphase in degrees.").into());
                    }
                    let pac = p.pac_phasor()?;
                    p.finish()?;
                    let port = crate::rf::SpicePort {
                        pins: [pos, neg],
                        number: number.as_deref(),
                        z0: &z0,
                        dc: &dc,
                        noise: crate::rf::PortNoiseFields {
                            enabled: enabled.as_deref(),
                            kelvin: kelvin.as_deref(),
                        },
                    };
                    return spice(self.port_instance(name, port, pac, true));
                }
                if *master == "iprobe" {
                    if !rest.is_empty() || pins.split_whitespace().count() != 2 {
                        return Err("iprobe requires two terminals".into());
                    }
                    return Ok(Some((false, format!("{name} {group} vsource dc=0"))));
                }
                if !matches!(*master, "vsource" | "isource") {
                    return Ok(None);
                }
                let mut p = Params::read(rest)?;
                let combined = p.contains("dc")
                    && matches!(
                        p.0.get("type").map(String::as_str),
                        Some("sine" | "pulse" | "pwl" | "pwlfile" | "prbs")
                    );
                let multiplier = if *master == "isource" {
                    p.multiplier()?
                } else {
                    String::new()
                };
                if !combined
                    && !p.0.get("type").is_some_and(|s| s == "prbs")
                    && multiplier.is_empty()
                    && !["mag", "phase", "file", "wave", "pacmag", "pacphase"]
                        .iter()
                        .any(|k| p.0.contains_key(*k))
                {
                    return Ok(None);
                }
                if pins.split_whitespace().count() != 2 {
                    return Err(format!("{master} requires two terminals").into());
                }
                let ac = if p.0.contains_key("mag") || p.0.contains_key("phase") {
                    format!(
                        " AC {} {}",
                        p.optional("mag", "0")?,
                        p.optional("phase", "0")?
                    )
                } else {
                    String::new()
                };
                let ty = p.0.remove("type").unwrap_or_else(|| "dc".into());
                if ty == "sine" && !p.0.contains_key("sinedc") {
                    if let Some(dc) = p.0.get("dc") {
                        p.0.insert("sinedc".into(), dc.clone());
                    }
                }
                let mut wave = match ty.as_str() {
                    "prbs" => prbs(&mut p)?,
                    "dc" => p.optional("dc", "0")?,
                    "pwl" | "pwlfile" if p.0.contains_key("file") => {
                        let points = files.load(&p.raw("file")?, &line.origin, inputs, true)?;
                        self.device = Some(super::Device::File(points));
                        super::FILE_WAVEFORM.into()
                    }
                    "pwl" => {
                        let v = p.vector("wave")?;
                        if v.is_empty() || !v.len().is_multiple_of(2) {
                            return Err("expected PWL time/value pairs".into());
                        }
                        format!("PWL({})", v.join(" "))
                    }
                    "pulse" => {
                        let [rise, fall] = zams_solve::SpiceTemplate::spectre_edges(
                            p.0.remove("rise"),
                            p.0.remove("fall"),
                            || {
                                p.0.get("period")
                                    .map_or_else(|| "0".into(), |t| format!("({t})*0.01"))
                            },
                        );
                        let mut args = vec![
                            p.expr("val0")?,
                            p.expr("val1")?,
                            p.optional("delay", "0")?,
                            format!("{{{}}}", expression(&rise)?),
                            format!("{{{}}}", expression(&fall)?),
                        ];
                        if p.0.contains_key("width") || p.0.contains_key("period") {
                            args.push(p.expr("width")?);
                        }
                        if p.0.contains_key("period") {
                            args.push(p.expr("period")?);
                        }
                        format!("PULSE({})", args.join(" "))
                    }
                    "sine" => format!(
                        "SIN({} {} {} {} 0 {})",
                        p.optional("sinedc", "0")?,
                        p.expr("ampl")?,
                        p.expr("freq")?,
                        p.optional("delay", "0")?,
                        p.optional("sinephase", "0")?
                    ),
                    _ => return Err(format!("unsupported Spectre source type {ty}").into()),
                };
                // Use the same analysis selection as a mixed-language SPICE
                // source, retaining the AC phasor in either case.
                if combined {
                    let bias = p.expr("dc")?;
                    match self.source_mode {
                        SourceMode::Bias => {
                            self.device = None;
                            wave = bias;
                        }
                        SourceMode::Waveform => (),
                        SourceMode::Both => wave = format!("DC {bias} {wave}"),
                    }
                }
                let internal = self.name(name, master.chars().next().unwrap());
                if let Some(phasor) = p.pac_phasor()? {
                    let tag = self.grid_name("pac_source");
                    let source = if self.device.is_some() {
                        name.to_ascii_lowercase()
                    } else {
                        internal.clone()
                    };
                    self.pac_sources.insert(tag.clone(), source);
                    self.grid_card = Some(format!(".model {tag} grid {phasor}"));
                }
                p.finish()?;
                spice(format!("{internal} {pins} {wave}{ac}{multiplier}"))
            }
            _ => Ok(None),
        }
    }
}

pub(super) fn bsource<'a, 's>(words: &'a [&'s str]) -> Option<DeviceHeader<'a, 's>> {
    device_header(words, &BTreeSet::new()).filter(|header| header.master == "bsource")
}

pub(super) fn behavior(
    text: &str,
    lower: impl FnOnce(&str, &str) -> Option<String>,
) -> Result<Option<String>> {
    if !text.contains("bsource") {
        return Ok(None);
    }
    let words = tokens(text)?;
    let Some(header) = bsource(&words) else {
        return Ok(None);
    };
    let Some(name) = lower(words[0], header.master) else {
        return Ok(None);
    };
    let mut p = Params::read(header.args)?;
    let m = if p.contains("i") {
        p.multiplier()?
    } else {
        String::new()
    };
    let [a, b] = header.pins.as_slice() else {
        return Err("expected two bsource pins".into());
    };
    let kind = if p.contains("v") { "v" } else { "i" };
    let expr = p.raw(kind)?;
    let (expr, _) = behavior_expression(expr.trim_matches(['"', '\'', '{', '}']))?;
    let card = format!("{name} {a} {b} {kind}={{{expr}}}");
    p.finish()?;
    Ok(Some(format!("{card}{m}")))
}

fn prbs(p: &mut Params) -> Result<String> {
    let order =
        p.0.remove("order")
            .unwrap_or_else(|| "7".into())
            .parse::<u32>()?;
    let tap = match order {
        7 => 6,
        9 => 5,
        11 => 9,
        15 => 14,
        20 => 17,
        23 => 18,
        31 => 28,
        _ => return Err("unsupported PRBS order".into()),
    };
    let mask = (1u32 << order) - 1;
    let mut state = p.0.remove("seed").map_or(Ok(mask), |v| v.parse::<u32>())?;
    if state == 0 || state > mask {
        return Err("invalid PRBS seed".into());
    }
    let count =
        p.0.remove("nbits")
            .or_else(|| p.0.remove("numbits"))
            .map_or(Ok(mask as usize), |s| s.parse::<usize>())?;
    // Reserve the wrap edge as well as the requested pattern before allocating.
    crate::limits::points("PRBS PWL", count.saturating_add(1).saturating_mul(2))?;
    if count == 0 {
        return Err("PRBS requires a positive bit count".into());
    }
    let period = if p.contains("period") {
        number(&p.raw("period")?)?
    } else {
        number(&p.raw("bitrate")?)?.recip()
    };
    let [rise, fall] = zams_solve::SpiceTemplate::spectre_edges(
        p.0.remove("rise").map(|s| number(&s)).transpose()?,
        p.0.remove("fall").map(|s| number(&s)).transpose()?,
        || period / 10.,
    );
    let mut get = |key, default| p.0.remove(key).map_or(Ok(default), |s| number(&s));
    let levels = [get("val0", 0.)?, get("val1", 1.)?];
    let bits = (0..count)
        .map(|_| {
            let high = state >> (order - 1);
            let feedback = (high ^ (state >> (tap - 1))) & 1;
            state = ((state << 1) | feedback) & mask;
            b'0' + high as u8
        })
        .collect::<Vec<_>>();
    crate::cards::commercial::pattern(&bits, levels, get("delay", 0.)?, period, rise, fall, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ahdl_masters_resolve_forward_references_in_their_lexical_scope() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("deck.scs");
        let mut sources = super::super::ahdl::Sources::default();
        sources.set_deck(&file, &dir.0);
        std::fs::write(
            dir.0.join("cells.va"),
            "module a(inout electrical p,n); endmodule
            module b(inout electrical p); endmodule",
        )?;
        let unit = sources.load(&file, "cells.va", &mut BTreeSet::new(), None)?;
        let mut lines = [
            "subckt child (p)",
            "d (p 0) a",
            "e p b",
            "model a a",
            "model b b",
            "ends",
            "run dc",
        ]
        .map(|text| {
            Line::new(
                text.into(),
                zams_solve::SourceLine {
                    file: file.as_path().into(),
                    line: 1,
                },
                false,
            )
        });
        for module in 0..2 {
            lines[3 + module].include = Some(Arc::new(Include::Ahdl {
                unit: unit.clone(),
                module,
            }));
        }
        let mut table = Declarations::new(&lines)?;
        let Some(Master::Ahdl(id)) = table.master(table.scope_at[1], "A") else {
            panic!("missing local AHDL binding");
        };
        assert!(table.master(table.scope_at[2], "b") != Some(Master::Ahdl(id)));
        assert!(!table.declared(6, "a"));
        assert_eq!(table.cell_binding(1, "a"), Some(false));
        let mut lower =
            |line: &Line| table.lower(line, 1, &mut BTreeSet::new(), &mut pwl::Files::default());
        let (spice, text) = lower(&lines[1])?.unwrap();
        assert!(spice && text.trim() == "n__d p 0 a", "{text}");
        lines[1].text = "d (p) a".into();
        assert!(lower(&lines[1])
            .unwrap_err()
            .to_string()
            .contains("2 terminals"));
        Ok(())
    }

    #[test]
    fn spectre_bsource_laws_match_design_parameters() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("laws.scs");
        for (law, expected) in [
            ("-v(in)**2", 9.),
            ("2**3**2", 512.),
            ("v(in)*1M", 3e6),
            ("(2==1<1)", 0.),
        ] {
            let reference = law.replace("v(in)", "bias");
            std::fs::write(
                &path,
                format!(
                    "simulator lang=spectre
parameters bias=3 result={reference}
Vin (in 0) vsource dc=bias
Vref (reference 0) vsource dc=result
Bv (voltage 0) bsource v={law}
Bi (0 current) bsource i={law}
Rload (current 0) resistor r=1"
                ),
            )?;
            let mut circuit = crate::deck::load_deck(&path, &BTreeMap::new())?.circuit()?;
            let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
            let voltage = |node| point[circuit.node(node).unwrap().0];
            assert_eq!(voltage("reference"), expected, "{reference}");
            assert_eq!(voltage("voltage"), voltage("reference"), "v={law}");
            assert_eq!(voltage("current"), voltage("reference"), "i={law}");
        }
        Ok(())
    }

    #[test]
    fn spectre_bsource_preserves_numeric_probe_names() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("numeric.scs");
        std::fs::write(
            &path,
            "simulator lang=spectre
V1 (1 0) vsource dc=3
b1 (2 0) bsource v=2*v(1)
b2 (0 3) bsource i=\"V (2,1)*1M\"
Rload (3 0) resistor r=1",
        )?;
        let mut circuit = crate::deck::load_deck(&path, &BTreeMap::new())?.circuit()?;
        let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        assert_eq!(point[circuit.node("2").unwrap().0], 6.);
        assert_eq!(point[circuit.node("3").unwrap().0], 3e6);
        let card = behavior("b3 (4 0) bsource v={I(1M)*1M+V(!a)**2}", |name, _| {
            Some(name.into())
        })?
        .unwrap();
        assert_eq!(card, "b3 4 0 v={I(1M)*1e6+V(!a)**(2e0)}");
        Ok(())
    }

    #[test]
    fn spectre_mos_model_values_keep_scale_grouping_and_order() -> Result<()> {
        use std::path::Path;
        for (kind, descriptor, polarity) in [
            ("bsimcmg", "bsimcmg_va", 1.),
            ("bsimcmg_va type=p", "bsimcmg_va", -1.),
            ("nmos level=72", "bsimcmg_va", 1.),
            ("pmos level=73", "hisimhv_va", -1.),
        ] {
            let src = format!(
                "simulator lang=spectre
model dut {kind} vsat=0.08M version=107.00 phig=4.5-(-0.3**2)
V1 (in 0) vsource dc=1"
            );
            let mut cards = crate::cards::Cards::default();
            crate::spectre::Template::read(&src, Path::new("mos.scs"), Path::new("."), &mut cards)?;
            let deck = cards.spectre[0].point(
                0,
                &BTreeMap::new(),
                &mut vec![],
                &mut Default::default(),
            )?;
            let model = &deck.models["dut"];
            assert_eq!(model.model_type, descriptor, "{kind}");
            assert_eq!(model.strings, [("version".into(), "107.00".into())]);
            assert_eq!(
                model.numeric,
                [
                    ("type".into(), polarity),
                    ("vsat".into(), 80000.),
                    ("phig".into(), 4.41)
                ],
                "{kind}"
            );
        }
        Ok(())
    }

    #[test]
    fn spectre_s4b_pacphase_defaults_to_zero_magnitude() -> Result<()> {
        let mut p = Params::read(&["pacphase", "=", "90"])?;
        let phasor = p.pac_phasor()?.unwrap();
        assert!(phasor.starts_with("mag=0 "), "{phasor}");
        Ok(())
    }

    #[test]
    fn spectre_ground_reference_and_formal_have_distinct_scopes() -> Result<()> {
        let card = |text: &str| Line {
            spice: false,
            ..Line::directive(
                text.into(),
                zams_solve::SourceLine {
                    file: std::path::Path::new("ground.scs").into(),
                    line: 1,
                },
            )
        };
        for name in ["gnd", "GND", "vss"] {
            let err = global_nodes(&[card(&format!("global {name}"))]).unwrap_err();
            assert!(err.to_string().contains("use global 0"));
        }
        let mut lines = [
            "global 0 __zams_formal_gnd",
            "subckt load (gnd)",
            "parameters gnd=1",
            "r gnd 0 resistor r=gnd",
            "ic gnd=gnd",
            "ends",
            "x (out) load",
        ]
        .map(card);
        assert!(rename_ground_formals(&mut lines)?);
        Declarations::new(&lines)?;
        assert_eq!(lines[1].text, "subckt load (__zams_formal_gnd_)");
        assert_eq!(lines[2].text, "parameters gnd=1");
        assert_eq!(lines[3].text, "r __zams_formal_gnd_ 0 resistor r=gnd");
        assert_eq!(lines[4].text, "ic __zams_formal_gnd_=gnd");
        Ok(())
    }

    #[test]
    fn ground_alias_preserves_case_checks_in_each_cell() -> Result<()> {
        for body in [
            "r (p gnd) resistor r=1k",
            "r p gnd resistor r=1k",
            "ic gnd=1",
        ] {
            let src = format!("subckt cell (p Gnd)\n{body}\nends");
            let mut lines = super::super::input::read(
                &src,
                std::path::Path::new("ground.scs"),
                std::path::Path::new("."),
                &mut BTreeSet::new(),
            )?
            .lines;
            let err = rename_ground_formals(&mut lines).unwrap_err().to_string();
            assert!(
                err.contains("ground.scs:2: case-distinct Spectre nets Gnd and gnd"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn forward_masters_and_dc_analysis_have_distinct_positions() -> Result<()> {
        let lines =
            ["dut dc 0 pz", "model pz diode", "run dc", "model dc diode"].map(|text| Line {
                spice: false,
                ..Line::directive(
                    text.into(),
                    zams_solve::SourceLine {
                        file: std::path::Path::new("test.scs").into(),
                        line: 1,
                    },
                )
            });
        let mut declarations = Declarations::new(&lines)?;
        let lowered = declarations.lower(
            &lines[0],
            0,
            &mut BTreeSet::new(),
            &mut pwl::Files::default(),
        )?;
        assert_eq!(lowered.unwrap().1.trim(), "dut (dc 0) pz");
        let mut duplicate = lines.to_vec();
        duplicate.push(lines[2].clone());
        assert!(Declarations::new(&duplicate)
            .err()
            .unwrap()
            .to_string()
            .contains("duplicate dc analysis"));
        Ok(())
    }

    #[test]
    fn extended_masters_lower_with_and_without_grouped_pins() -> Result<()> {
        let lower = |text| {
            let line = Line {
                text,
                spice: false,
                inline: None,
                primary: false,
                outer: None,
                include: None,
                origin: zams_solve::SourceLine {
                    file: std::path::Path::new("test.scs").into(),
                    line: 1,
                },
            };
            Declarations::new(std::slice::from_ref(&line))?.lower(
                &line,
                0,
                &mut BTreeSet::new(),
                &mut pwl::Files::default(),
            )
        };
        for (pins, tail) in [
            ("sp 0", "port r=50 num=1"),
            ("a b", "iprobe"),
            ("a 0 b 0", "tline z0=50 td=10p"),
            ("a b 0 0", "mtline len=0.1 l=[250n] c=[100p]"),
            ("a 0", r#"nport file="load.s1p""#),
            ("a 0 b 0", "svcvs numer=[1] denom=[1 1]"),
            ("a 0 b 0", "svccs numer=[1] denom=[1 1]"),
        ] {
            let expected = lower(format!("dev ({pins}) {tail}"))?.unwrap();
            assert_eq!(
                lower(format!("dev {pins} {tail}"))?,
                Some(expected),
                "{tail}"
            );
        }
        Ok(())
    }
}
