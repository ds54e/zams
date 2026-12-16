//! Lower the unencrypted Spectre core into the solver's ordinary hierarchy cards.
//! Spectre binds an instance by its master, which may be declared after use.
mod input;

use super::hierarchy::{arglist, assignments, fields, next_expression, Card, SpiceTemplate};
use super::{error, located, Result, SourceLine};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};

impl SpiceTemplate {
    /// Detect a Spectre deck by its language header or .scs extension. Includes
    /// inherit the language. Record the canonical paths read for the selected corner.
    pub fn spectre(
        src: &str,
        path: &Path,
        dir: &Path,
        inputs: &mut BTreeSet<PathBuf>,
    ) -> Result<Option<Self>> {
        if !input::detected(src, path) {
            return Ok(None);
        }
        let lines = input::read(src, path, dir, inputs)?;
        let mut scopes = vec![Namespace::default()];
        let mut active = 0;
        let mut statements = Vec::new();
        let mut global_nodes = BTreeSet::new();
        let mut ground = None;
        let mut input = lines.iter();
        while let Some(line) = input.next() {
            let at = |e| located(Some(&line.origin), e);
            let sweep = line
                .text
                .strip_suffix('{')
                .filter(|s| !line.spice && s.split_whitespace().nth(1) == Some("sweep"));
            let mut words = fields(sweep.unwrap_or(&line.text)).map_err(at)?;
            if words.is_empty() {
                return Err(at(error("empty netlist statement")));
            }
            // A source sweep around a scalar DC analysis is one
            // continuation, including when the values are nonuniform.
            if sweep.is_some() {
                let child = input
                    .next()
                    .filter(|l| !l.spice)
                    .ok_or_else(|| at(error("expected a DC analysis inside sweep")))?;
                if !matches!(fields(&child.text)?.as_slice(), [_, "dc"])
                    || !input.next().is_some_and(|l| !l.spice && l.text == "}")
                {
                    return Err(at(error(
                        "expected a single scalar DC analysis inside sweep",
                    )));
                }
                words[1] = "dc";
            }
            if line.spice {
                for keyword in [".subckt", ".ends", ".model", ".global", ".param"] {
                    if words[0].eq_ignore_ascii_case(keyword) {
                        words[0] = keyword;
                        break;
                    }
                }
            }
            match words.as_slice() {
                ["subckt" | ".subckt", name, ..] => {
                    scopes[active].declare(name, Master::Subckt).map_err(at)?;
                    scopes.push(Namespace {
                        parent: Some((active, name, &line.origin)),
                        ..Default::default()
                    });
                    active = scopes.len() - 1;
                }
                ["ends" | ".ends", tail @ ..] => {
                    let Some((parent, name, _)) = scopes[active].parent else {
                        return Err(at(error("unmatched ends")));
                    };
                    if !(tail.is_empty()
                        || tail == [name]
                        || (line.spice && tail.len() == 1 && tail[0].eq_ignore_ascii_case(name)))
                    {
                        return Err(at(error(format!("expected ends {name}"))));
                    }
                    active = parent;
                }
                ["global" | ".global", nodes @ ..] => {
                    // Only the first deck-level Spectre global selects ground.
                    // SPICE .global and subsequent globals just share nets.
                    if !line.spice && active == 0 && ground.is_none() {
                        ground = nodes.first().map(|&name| (name, &line.origin));
                    }
                    global_nodes.extend(nodes.iter().map(|n| n.to_ascii_lowercase()));
                }
                [".model", name, ty, ..] if ty.eq_ignore_ascii_case("d") => {
                    scopes[active].declare(name, Master::Diode).map_err(at)?
                }
                ["model", name, ty, rest @ ..] => {
                    let master = match *ty {
                        "diode" => Master::Diode,
                        "mos1" | "nmos" | "pmos" => Master::Mos1,
                        _ => return Err(at(error(format!("unsupported Spectre model type {ty}")))),
                    };
                    scopes[active].declare(name, master).map_err(at)?;
                    if matches!(master, Master::Mos1) {
                        if let Some(base) = super::hierarchy::bin_base(name) {
                            let params = arglist(rest).map_err(at)?;
                            if params.iter().any(|k| k.eq_ignore_ascii_case("lmin")) {
                                scopes[active]
                                    .mos_families
                                    .insert(base.to_ascii_lowercase());
                            }
                        }
                    }
                }
                _ => (),
            }
            if !line.spice && matches!(words[0], "parameters" | "subckt") {
                for pair in words.windows(2).filter(|w| w[1] == "=") {
                    let name = pair[0];
                    let spelling = scopes[active]
                        .params
                        .entry(name.to_ascii_lowercase())
                        .or_insert(name);
                    if *spelling != name {
                        return Err(at(error(format!(
                            "case-distinct Spectre parameters {spelling} and {name}"
                        ))));
                    }
                }
            }
            statements.push((active, words, line));
        }
        if let Some((_, name, loc)) = scopes[active].parent {
            return Err(error(format!("{loc}: missing ends {name}")));
        }
        // With no declaration Spectre uses 0. A named reference would also
        // make 0 an ordinary net, which the shared circuit cannot represent.
        if let Some((name, origin)) = ground.filter(|&(name, _)| name != "0") {
            return Err(error(format!(
                "{origin}: unsupported Spectre reference ground {name}. The first global node must be 0"
            )));
        }
        // The SPICE evaluator folds inherited names too. A differently cased
        // local would hide the outer declaration even at uses of its exact name.
        for ns in &scopes {
            let mut parent = ns.parent;
            while let Some((id, _, loc)) = parent {
                for (key, local) in &ns.params {
                    if let Some(outer) = scopes[id].params.get(key).filter(|outer| *outer != local)
                    {
                        return Err(error(format!(
                            "{loc}: case-distinct Spectre parameters {outer} and {local}"
                        )));
                    }
                }
                parent = scopes[id].parent;
            }
        }
        let mut cards = Vec::new();
        let mut spellings = BTreeMap::new();
        let mut gnd_ports = BTreeSet::new();
        let mut instances = BTreeSet::new();
        let mut analyses = BTreeSet::new();
        for (scope, words, line) in statements {
            let origin = &line.origin;
            // Nets shared by separate instances can have independent local spellings.
            // Within one scope the common IR cannot represent case-distinct names.
            let check_node = |name: &str, role: NodeRole| {
                identifier(name)?;
                let key = name.to_ascii_lowercase();
                // A formal is replaced by its actual before circuit building.
                // An ordinary net would collide with the builder's SPICE alias.
                if key == "gnd" {
                    match role {
                        NodeRole::Port => {
                            gnd_ports.insert(scope);
                        }
                        NodeRole::Terminal if gnd_ports.contains(&scope) => (),
                        _ => return Err(error(format!(
                            "unsupported ordinary Spectre net {name}. SPICE treats it as ground. Rename the net or use 0 for ground"
                        ))),
                    }
                }
                let ns = if global_nodes.contains(&key) {
                    0
                } else {
                    scope
                };
                let spelling = spellings
                    .entry((ns, key))
                    .or_insert_with(|| name.to_owned());
                if spelling != name {
                    return Err(error(format!(
                        "case-distinct Spectre nets {spelling} and {name}"
                    )));
                }
                Ok(())
            };
            let (cmd, kind, args) = if line.spice {
                let (cmd, args) = line
                    .text
                    .split_once(char::is_whitespace)
                    .unwrap_or((&line.text, ""));
                (cmd.to_ascii_lowercase(), None, args.trim().to_owned())
            } else {
                lower(&words, &scopes, scope, check_node).map_err(|e| located(Some(origin), e))?
            };
            let analysis = cmd.trim_start_matches('.');
            if kind.is_none()
                && matches!(
                    analysis,
                    "op" | "dc" | "tran" | "ac" | "noise" | "sens" | "stb"
                )
                && !analyses.insert(analysis.to_owned())
            {
                return Err(error(format!("{origin}: duplicate {analysis} analysis")));
            }
            if kind.is_some() && !instances.insert((scope, cmd.clone())) {
                return Err(error(format!("{origin}: duplicate Spectre instance {cmd}")));
            }
            cards.push(Card {
                cmd,
                kind,
                args,
                source: Some(origin.clone()),
            });
        }
        Self::from_cards(cards).map(Some)
    }
}

enum NodeRole {
    Port,
    Global,
    Terminal,
}

#[derive(Clone, Copy)]
enum Master {
    Subckt,
    Diode,
    Mos1,
}

#[derive(Default)]
struct Namespace<'a> {
    parent: Option<(usize, &'a str, &'a SourceLine)>,
    masters: BTreeMap<String, Master>,
    mos_families: BTreeSet<String>,
    params: BTreeMap<String, &'a str>,
}

impl Namespace<'_> {
    fn declare(&mut self, name: &str, master: Master) -> Result<()> {
        identifier(name)?;
        if self
            .masters
            .insert(name.to_ascii_lowercase(), master)
            .is_some()
        {
            return Err(error(format!("duplicate Spectre declaration {name}")));
        }
        Ok(())
    }
}

fn identifier(s: &str) -> Result<()> {
    if s.is_empty()
        || !s
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.$!:#[]".contains(&b))
    {
        return Err(error(format!("unsupported Spectre identifier {s:?}")));
    }
    Ok(())
}

// Normalize scale factors before SPICE's case-insensitive expression evaluator.
// Walk whole identifiers so digits in parameter names are never treated as literals.
fn expression(s: &str) -> Result<String> {
    let mut out = String::new();
    let mut rest = s;
    while !rest.is_empty() {
        let b = rest.as_bytes()[0];
        if b.is_ascii_alphabetic() || b == b'_' {
            let n = rest
                .bytes()
                .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
                .count();
            out.push_str(&rest[..n]);
            rest = &rest[n..];
        } else if b.is_ascii_digit() || b == b'.' {
            let mut n = rest
                .bytes()
                .take_while(|b| b.is_ascii_digit() || *b == b'.')
                .count();
            if matches!(rest.as_bytes().get(n), Some(b'e' | b'E')) {
                n += 1;
                n += usize::from(matches!(rest.as_bytes().get(n), Some(b'+' | b'-')));
                n += rest[n..].bytes().take_while(u8::is_ascii_digit).count();
            }
            let (literal, tail) = rest.split_at(n);
            let suffix = tail.bytes().take_while(u8::is_ascii_alphabetic).count();
            let suffix_text = &tail[..suffix];
            // Substitution must not join a scaled value to another literal.
            if matches!(tail.as_bytes().get(suffix), Some(b'0'..=b'9' | b'.')) {
                return Err(error(format!(
                    "invalid Spectre number in {s}: missing operator after {literal}{suffix_text}"
                )));
            }
            let scale_text = ["Ohm", "Hz", "V", "A", "F", "H", "s", "m"]
                .iter()
                .filter(|&&unit| unit != "m" || suffix_text.len() > 1)
                .find_map(|unit| suffix_text.strip_suffix(unit))
                .unwrap_or(suffix_text);
            let power = match scale_text {
                "" => 0,
                "T" => 12,
                "G" => 9,
                "M" => 6,
                "K" | "k" => 3,
                "m" => -3,
                "u" => -6,
                "n" => -9,
                "p" => -12,
                "f" => -15,
                "a" => -18,
                _ => {
                    return Err(error(format!(
                        "unsupported Spectre scale factor {suffix_text}"
                    )))
                }
            };
            let value = super::scale_decimal(literal, power)
                .map_err(|_| error(format!("invalid number {literal}")))?;
            if !value.is_finite() {
                return Err(error(format!("non-finite number {literal}{suffix_text}")));
            }
            out.push_str(&value.to_string());
            rest = &tail[suffix..];
        } else if b == b'^' {
            return Err(error("unsupported Spectre XOR operator ^"));
        } else if b"+-*/(){} \t".contains(&b) {
            out.push(char::from(b));
            rest = &rest[1..];
        } else {
            return Err(error(format!("unsupported Spectre expression {s}")));
        }
    }
    Ok(out)
}

struct Params(BTreeMap<String, String>);
impl Params {
    fn read(words: &[&str]) -> Result<Self> {
        let mut params = BTreeMap::new();
        for (key, value) in assignments(words)? {
            identifier(&key)?;
            if params.insert(key.clone(), value).is_some() {
                return Err(error(format!("duplicate parameter {key}")));
            }
        }
        Ok(Self(params))
    }
    fn take(&mut self, key: &str) -> Result<String> {
        expression(
            &self
                .0
                .remove(key)
                .ok_or_else(|| error(format!("missing parameter {key}")))?,
        )
    }
    fn optional(&mut self, key: &str, default: &str) -> Result<String> {
        self.0
            .remove(key)
            .map_or_else(|| Ok(default.into()), |s| expression(&s))
    }
    fn finish(self) -> Result<()> {
        if let Some(key) = self.0.keys().next() {
            return Err(error(format!("unsupported Spectre parameter {key}")));
        }
        Ok(())
    }
    fn render(self, allowed: Option<&[&str]>) -> Result<String> {
        let mut pairs = Vec::new();
        for (key, v) in self.0 {
            if allowed.is_some_and(|list| !list.contains(&key.as_str())) {
                return Err(error(format!("unsupported Spectre parameter {key}")));
            }
            pairs.push(format!("{key}={}", expression(&v)?));
        }
        Ok(pairs.join(" "))
    }
}

fn source(p: &mut Params) -> Result<String> {
    let ty = p.0.remove("type").unwrap_or_else(|| "dc".into());
    let mut waveform = match ty.as_str() {
        // Keep even a single identifier opaque to SPICE waveform and AC parsing.
        "dc" => format!("{{{}}}", p.optional("dc", "0")?),
        "pwl" => {
            let wave =
                p.0.remove("wave")
                    .ok_or_else(|| error("missing PWL wave vector"))?;
            let vector = wave
                .strip_prefix('[')
                .and_then(|s| s.strip_suffix(']'))
                .ok_or_else(|| error("expected PWL wave=[time value ...]"))?;
            let mut points = Vec::new();
            for group in vector.split(',') {
                let words = fields(group)?;
                let mut rest = words.as_slice();
                while !rest.is_empty() {
                    let value = expression(&next_expression(&mut rest)?)?;
                    points.push(format!("{{{value}}}"));
                }
            }
            if points.is_empty() || !points.len().is_multiple_of(2) {
                return Err(error("expected PWL time/value pairs"));
            }
            format!("pwl ({})", points.join(" "))
        }
        "pulse" => format!(
            "pulse ({})",
            [
                p.take("val0")?,
                p.take("val1")?,
                p.optional("delay", "0")?,
                p.take("rise")?,
                p.take("fall")?,
                p.take("width")?,
                p.take("period")?,
            ]
            .map(|s| format!("{{{s}}}"))
            .join(" ")
        ),
        "sine" => format!(
            "sin ({})",
            [
                p.optional("sinedc", "0")?,
                p.take("ampl")?,
                p.take("freq")?,
                p.optional("delay", "0")?,
                "0".into(),
                p.optional("sinephase", "0")?,
            ]
            .map(|s| format!("{{{s}}}"))
            .join(" ")
        ),
        _ => return Err(error(format!("unsupported Spectre source type {ty}"))),
    };
    if p.0.contains_key("dc") {
        waveform = format!("dc {{{}}} {waveform}", p.take("dc")?);
    }
    if p.0.contains_key("mag") || p.0.contains_key("phase") {
        waveform.push_str(&format!(
            " ac {{{}}} {{{}}}",
            p.optional("mag", "1")?,
            p.optional("phase", "0")?
        ));
    }
    Ok(waveform)
}

fn lower(
    words: &[&str],
    scopes: &[Namespace],
    mut scope: usize,
    mut check_node: impl FnMut(&str, NodeRole) -> Result<()>,
) -> Result<(String, Option<u8>, String)> {
    let directive = |cmd: &str, args: String| Ok((cmd.into(), None, args));
    match words {
        ["subckt", name, rest @ ..] => {
            let i = rest
                .windows(2)
                .position(|w| w[1] == "=")
                .unwrap_or(rest.len());
            let pins = if let [group] = &rest[..i] {
                group
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .unwrap_or(group)
            } else {
                &rest[..i].join(" ")
            };
            for node in pins.split_whitespace() {
                check_node(node, NodeRole::Port)?;
            }
            let defaults = Params::read(&rest[i..])?.render(None)?;
            directive(".subckt", format!("{name} {pins} {defaults}"))
        }
        ["ends", args @ ..] => directive(".ends", args.join(" ")),
        ["parameters", rest @ ..] if !rest.is_empty() => {
            directive(".param", Params::read(rest)?.render(None)?)
        }
        ["global", nodes @ ..] if !nodes.is_empty() => {
            for node in nodes {
                check_node(node, NodeRole::Global)?;
            }
            directive(".global", nodes.join(" "))
        }
        ["model", name, ty @ ("mos1" | "nmos" | "pmos"), rest @ ..] => {
            let mut params = Params::read(&arglist(rest)?)?;
            if let Some(level) = params.0.remove("level") {
                if super::number(&level)? != 1. {
                    return Err(error("expected MOS level 1"));
                }
            }
            let polarity = params.0.remove("type");
            let default = if *ty == "pmos" { "p" } else { "n" };
            let kind = match polarity.as_deref().unwrap_or(default) {
                "p" | "pmos" | "-1" => "__cli_pmos1",
                "n" | "nmos" | "1" | "+1" => "__cli_nmos1",
                _ => return Err(error("invalid MOS polarity")),
            };
            directive(".model", format!("{name} {kind} {}", params.render(None)?))
        }
        ["model", name, "diode", rest @ ..] => {
            let params = Params::read(&arglist(rest)?)?;
            let params = params.render(Some(&[
                "is", "n", "tnom", "eg", "xti", "cjo", "vj", "m", "fc", "tt",
            ]))?;
            directive(".model", format!("{name} d {params}"))
        }
        [_, "dc", rest @ ..] => {
            if rest.is_empty() {
                return directive(".op", String::new());
            }
            let mut p = Params::read(rest)?;
            let dev =
                p.0.remove("dev")
                    .ok_or_else(|| error("expected dc dev=source"))?;
            identifier(&dev)?;
            if p.0.remove("param").is_some_and(|s| s != "dc") {
                return Err(error("only a source dc parameter sweep is supported"));
            }
            if let Some(list) = p.0.remove("values") {
                p.finish()?;
                let list = list
                    .strip_prefix('[')
                    .and_then(|s| s.strip_suffix(']'))
                    .ok_or_else(|| error("expected values=[...]"))?;
                let biases = fields(list)?
                    .into_iter()
                    .map(|s| expression(s).map(|v| format!("{{{v}}}")))
                    .collect::<Result<Vec<_>>>()?;
                if biases.is_empty() {
                    return Err(error("empty DC sweep"));
                }
                return directive(".dc", format!("{dev} list {}", biases.join(" ")));
            }
            let args = format!(
                "{dev} {{{}}} {{{}}} {{{}}}",
                p.take("start")?,
                p.take("stop")?,
                p.take("step")?
            );
            p.finish()?;
            directive(".dc", args)
        }
        [_, "tran", rest @ ..] => {
            let mut p = Params::read(rest)?;
            let stop = p.take("stop")?;
            // Retain a bare print-step literal when the two dialects agree
            // on its unit, so both recover the same historical startup mesh.
            let raw_step = p.0.get("step").or_else(|| p.0.get("maxstep")).cloned();
            let max = p.0.remove("maxstep").map(|s| expression(&s)).transpose()?;
            let step = p.optional("step", max.as_deref().unwrap_or(&format!("({stop})/1000")))?;
            let step = raw_step
                .filter(|s| super::number(s).is_ok_and(|v| step.parse::<f64>() == Ok(v)))
                .unwrap_or_else(|| format!("{{{step}}}"));
            let start = p.optional("start", "0")?;
            let mut args = format!("{step} {{{stop}}} {{{start}}}");
            if let Some(max) = max {
                args.push_str(&format!(" {{{max}}}"));
            }
            p.finish()?;
            directive(".tran", args)
        }
        [_, "options", rest @ ..] => {
            let mut p = Params::read(rest)?;
            let mut opts = Vec::new();
            for (spectre, spice) in [
                ("reltol", "reltol"),
                ("vabstol", "vntol"),
                ("iabstol", "abstol"),
                ("temp", "temp"),
                ("tnom", "tnom"),
                ("gmin", "gmin"),
            ] {
                if let Some(v) = p.0.remove(spectre) {
                    opts.push(format!("{spice}={{{}}}", expression(&v)?));
                }
            }
            p.finish()?;
            directive(".options", opts.join(" "))
        }
        [name, group, master, rest @ ..] if group.starts_with('(') && group.ends_with(')') => {
            if !name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
                return Err(error(format!("unsupported Spectre instance name {name}")));
            }
            identifier(name)?;
            let pins = &group[1..group.len() - 1];
            let nodes: Vec<_> = pins.split_whitespace().collect();
            for n in &nodes {
                check_node(n, NodeRole::Terminal)?;
            }
            let mut p = Params::read(rest)?;
            let key = master.to_ascii_lowercase();
            let declared = loop {
                if let Some(found) = scopes[scope].masters.get(&key) {
                    break Some(*found);
                }
                if scopes[scope].mos_families.contains(&key) {
                    break Some(Master::Mos1);
                }
                let Some((parent, ..)) = scopes[scope].parent else {
                    break None;
                };
                scope = parent;
            };
            let (kind, args) = match declared {
                Some(Master::Diode) => (b'd', master.to_string()),
                Some(Master::Mos1) => {
                    if nodes.len() != 4 {
                        return Err(error("MOS1 requires four terminals (D G S B)"));
                    }
                    return Ok((
                        name.to_ascii_lowercase(),
                        Some(b'm'),
                        format!("{pins} {master} {}", p.render(None)?),
                    ));
                }
                Some(Master::Subckt) => {
                    let params = p.render(None)?;
                    return Ok((
                        name.to_ascii_lowercase(),
                        Some(b'x'),
                        format!("{pins} {master} {params}"),
                    ));
                }
                None => match *master {
                    "resistor" => (b'r', p.take("r")?),
                    "capacitor" => (b'c', p.take("c")?),
                    "inductor" => (b'l', p.take("l")?),
                    "vsource" | "isource" => (master.as_bytes()[0], source(&mut p)?),
                    "diode" => (b'd', String::new()),
                    _ => {
                        return Err(error(format!(
                            "unknown or unsupported Spectre master {master}"
                        )))
                    }
                },
            };
            if nodes.len() != 2 {
                return Err(error(format!("{master} requires two terminals")));
            }
            p.finish()?;
            Ok((
                name.to_ascii_lowercase(),
                Some(kind),
                format!("{pins} {args}"),
            ))
        }
        _ => Err(error(format!(
            "unsupported or malformed Spectre statement: {}",
            words.join(" ")
        ))),
    }
}
