//! Lower the unencrypted Spectre core into the solver's ordinary hierarchy cards.
//! Spectre binds an instance by its master, which may be declared after use.
mod input;

use super::hierarchy::{arglist, assignments, fields, next_expression, Card, SpiceTemplate};
use super::{error, located, Result, SourceLine};
use std::{
    borrow::Cow,
    collections::{btree_map::Entry, BTreeMap, BTreeSet, HashMap, HashSet},
    fmt::Write,
    path::{Path, PathBuf},
};

impl SpiceTemplate {
    /// Spectre pulse and PRBS sources copy a single specified transition
    /// time to the other edge. Preserve explicit zeros and symbolic times.
    pub fn spectre_edges<T: Clone>(
        rise: Option<T>,
        fall: Option<T>,
        default: impl FnOnce() -> T,
    ) -> [T; 2] {
        let rise = rise.or_else(|| fall.clone()).unwrap_or_else(default);
        let fall = fall.unwrap_or_else(|| rise.clone());
        [rise, fall]
    }

    /// Circuit names after decoding Spectre escapes.
    pub fn spectre_circuit_name(s: &str) -> bool {
        !matches!(s, "" | "+" | "-")
            && s.split("\\.").all(|part| {
                part.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.$!:#[]<>+-".contains(&b))
            })
    }

    /// Parameter keys exclude the operators used in expressions.
    pub fn spectre_parameter_name(s: &str) -> bool {
        !s.is_empty()
            && s.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"_.$!:#[]".contains(&b))
    }

    /// Whether the Spectre hierarchy handles this SPICE model type directly.
    pub fn spectre_builtin_model(ty: &str) -> bool {
        spice_kind(ty).is_some()
    }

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
        Self::from_spectre_lines(input::read(src, path, dir, Some(inputs))?).map(Some)
    }

    /// Parse a self-contained Spectre deck without resolving any files.
    /// The path is used only for language detection and diagnostics.
    pub fn spectre_inline(src: &str, path: &Path) -> Result<Option<Self>> {
        if !input::detected(src, path) {
            return Ok(None);
        }
        Self::from_spectre_lines(input::read(src, path, Path::new(""), None)?).map(Some)
    }

    fn from_spectre_lines(lines: Vec<input::Line>) -> Result<Self> {
        let mut scopes = vec![Namespace::default()];
        let mut active = 0;
        let mut statements = Vec::with_capacity(lines.len());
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
                if words.get(1) != Some(&"sweep") {
                    return Err(at(error("expected a named sweep")));
                }
                let child = input
                    .next()
                    .filter(|l| !l.spice && l.text != "}")
                    .ok_or_else(|| at(error("expected a DC analysis inside sweep")))?;
                if !matches!(
                    fields(&child.text)
                        .map_err(|e| located(Some(&child.origin), e))?
                        .as_slice(),
                    [_, "dc"]
                ) || !input.next().is_some_and(|l| !l.spice && l.text == "}")
                {
                    return Err(at(error(
                        "expected a single scalar DC analysis inside sweep",
                    )));
                }
                words[1] = "dc";
            }
            // Open a declaration group once, before recording spellings or bin families.
            if let ["parameters", group] | ["model", _, _, group] = words.as_slice() {
                if !line.spice && group.starts_with('(') {
                    let args = arglist(&[*group]).map_err(at)?;
                    words.pop();
                    words.extend(args);
                }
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
                ["subckt" | ".subckt", name, ..] if !line.spice || words[0] == ".subckt" => {
                    scopes[active]
                        .declare(name, Master::Subckt, line.spice)
                        .map_err(at)?;
                    if !line.spice {
                        scopes[active].spectre_masters.insert(folded(name), name);
                    }
                    scopes.push(Namespace {
                        parent: Some((active, name, &line.origin)),
                        ..Default::default()
                    });
                    active = scopes.len() - 1;
                }
                ["ends" | ".ends", tail @ ..] if !line.spice || words[0] == ".ends" => {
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
                ["global" | ".global", nodes @ ..] if !line.spice || words[0] == ".global" => {
                    // Only the first deck-level Spectre global selects ground.
                    // SPICE .global and subsequent globals just share nets.
                    if !line.spice && active == 0 && ground.is_none() {
                        ground = nodes.first().map(|&name| (name, &line.origin));
                    }
                    global_nodes.extend(nodes.iter().map(|n| n.to_ascii_lowercase()));
                }
                [".model", name, ty, rest @ ..] => {
                    if let Some(kind) = spice_kind(ty) {
                        let master = match kind {
                            b'r' | b'l' => Master::Passive(
                                kind,
                                super::hierarchy::model_assignments(name, ty, rest).map_err(at)?,
                            ),
                            _ => Master::Builtin(kind),
                        };
                        scopes[active]
                            .declare(name, master, line.spice)
                            .map_err(at)?;
                    }
                }
                ["model", name, ty, rest @ ..] if !line.spice => {
                    let master = match *ty {
                        "diode" => Master::Builtin(b'd'),
                        "mos1" | "nmos" | "pmos" => Master::Mos1,
                        _ => {
                            // Diagnose ambiguous assignments even for model types
                            // that require the extended CLI front end.
                            Params::model(name, rest).map_err(at)?;
                            return Err(at(error(format!("unsupported Spectre model type {ty}"))));
                        }
                    };
                    if matches!(master, Master::Mos1) {
                        if let Some(base) = super::hierarchy::bin_base(name) {
                            if rest.iter().any(|k| k.eq_ignore_ascii_case("lmin")) {
                                scopes[active]
                                    .mos_families
                                    .insert(base.to_ascii_lowercase());
                                scopes[active].spectre_masters.insert(folded(base), base);
                            }
                        }
                    }
                    scopes[active]
                        .declare(name, master, line.spice)
                        .map_err(at)?;
                    scopes[active].spectre_masters.insert(folded(name), name);
                }
                ["model", ..] if !line.spice => {
                    return Err(at(error("missing Spectre model name or type")))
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
                for (key, local) in &ns.spectre_masters {
                    if let Some(outer) = scopes[id].spectre_masters.get(key).filter(|n| *n != local)
                    {
                        return Err(error(format!(
                            "{loc}: case-distinct Spectre masters {outer} and {local}"
                        )));
                    }
                }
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
        let mut cards = Vec::with_capacity(statements.len());
        // Only used for membership. Card order always follows the input.
        let mut spellings = HashMap::new();
        let mut gnd_ports = BTreeSet::new();
        let mut instances = HashSet::with_capacity(statements.len());
        let mut analyses = BTreeSet::new();
        for (scope, words, line) in statements {
            let origin = &line.origin;
            // Nets shared by separate instances can have independent local spellings.
            // Within one scope the common IR cannot represent case-distinct names.
            let check_node = |name, role: NodeRole| {
                identifier(name)?;
                let key = folded(name);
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
                let ns = if scope != 0 && global_nodes.contains(key.as_ref()) {
                    0
                } else {
                    scope
                };
                let spelling = spellings.entry((ns, key)).or_insert(name);
                if *spelling != name {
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
                let mut args = args.trim().to_owned();
                if let [".model", name, ty, rest @ ..] = words.as_slice() {
                    let alias = match folded(ty).as_ref() {
                        "diode" => Some("d"),
                        "cap" => Some("c"),
                        "w" => Some("csw"),
                        _ => None,
                    };
                    if let Some(canonical) = alias {
                        args = format!("{name} {canonical} {}", rest.join(" "));
                    }
                }
                (
                    Self::spice_card_name(cmd, &args).to_ascii_lowercase(),
                    None,
                    args,
                )
            } else {
                lower(&words, &scopes, scope, check_node).map_err(|e| located(Some(origin), e))?
            };
            let analysis = cmd.trim_start_matches('.');
            if kind.is_none()
                && cmd.starts_with('.')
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
                rc: None,
                cmd,
                kind,
                args,
                source: Some(origin.clone()),
            });
        }
        Self::from_cards(cards, Some(&scopes[0].params), Default::default())
    }
}

enum NodeRole {
    Port,
    Global,
    Terminal,
}

enum Master {
    Subckt,
    Builtin(u8),
    Passive(u8, Vec<(String, String)>),
    Mos1,
}

fn folded(s: &str) -> Cow<'_, str> {
    if s.bytes().any(|b| b.is_ascii_uppercase()) {
        Cow::Owned(s.to_ascii_lowercase())
    } else {
        Cow::Borrowed(s)
    }
}

fn spice_kind(ty: &str) -> Option<u8> {
    Some(match folded(ty).as_ref() {
        "d" | "diode" => b'd',
        "npn" | "pnp" => b'q',
        "sw" => b's',
        "csw" | "w" => b'w',
        "r" | "res" => b'r',
        "c" | "cap" => b'c',
        "l" | "ind" => b'l',
        "njf" | "pjf" => b'j',
        "ltra" | "mtl" => b'o',
        _ => return None,
    })
}

#[derive(Default)]
struct Namespace<'a> {
    parent: Option<(usize, &'a str, &'a SourceLine)>,
    cells: BTreeMap<String, Master>,
    models: BTreeMap<String, Master>,
    spectre_masters: BTreeMap<Cow<'a, str>, &'a str>,
    mos_families: BTreeSet<String>,
    params: BTreeMap<String, &'a str>,
}

impl Namespace<'_> {
    fn declare(&mut self, name: &str, master: Master, spice: bool) -> Result<()> {
        identifier(name)?;
        let key = name.to_ascii_lowercase();
        let (own, other) = if matches!(master, Master::Subckt) {
            (&mut self.cells, &self.models)
        } else {
            (&mut self.models, &self.cells)
        };
        // SPICE distinguishes X calls from device models. Spectre has a
        // single master namespace, even in a mixed-language scope.
        if (other.contains_key(&key) && (!spice || self.spectre_masters.contains_key(key.as_str())))
            || own.insert(key, master).is_some()
        {
            return Err(error(format!("duplicate Spectre declaration {name}")));
        }
        Ok(())
    }
}

fn identifier(s: &str) -> Result<()> {
    if !SpiceTemplate::spectre_circuit_name(s) {
        return Err(error(format!("unsupported Spectre identifier {s:?}")));
    }
    Ok(())
}

// Normalize scale factors before SPICE's case-insensitive expression evaluator.
// Walk whole identifiers so digits in parameter names are never treated as literals.
fn expression(s: &str) -> Result<String> {
    let mut out = String::with_capacity(s.len().max(16));
    normalize(s, &mut out)?;
    Ok(crate::expr::spectre_grouping(out))
}

fn normalize(s: &str, out: &mut String) -> Result<()> {
    let normalized = SpiceTemplate::normalize_micro_suffixes(s)?;
    let mut rest = normalized.as_ref();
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
            write!(out, "{value}").unwrap();
            rest = &tail[suffix..];
        } else if b == b'^' {
            return Err(error("unsupported Spectre XOR operator ^"));
        } else if b"+-*/(){},=!<>&|?: \t".contains(&b) {
            out.push(char::from(b));
            rest = &rest[1..];
        } else {
            return Err(error(format!("unsupported Spectre expression {s}")));
        }
    }
    Ok(())
}

struct Params<'a>(BTreeMap<Cow<'a, str>, Cow<'a, str>>);
impl<'a> Params<'a> {
    fn model(name: &str, words: &[&'a str]) -> Result<Self> {
        Self::read(words).map_err(|e| error(format!("model {name}: {e}")))
    }

    fn read(words: &[&'a str]) -> Result<Self> {
        let mut params = BTreeMap::new();
        let mut insert = |key: Cow<'a, str>, value| {
            if !SpiceTemplate::spectre_parameter_name(&key) {
                return Err(error(format!("unsupported Spectre identifier {key:?}")));
            }
            match params.entry(key) {
                Entry::Vacant(slot) => {
                    slot.insert(value);
                    Ok(())
                }
                Entry::Occupied(slot) => Err(error(format!("duplicate parameter {}", slot.key()))),
            }
        };
        // Most instance values are single fields. Keep their source slices,
        // including balanced groups, and leave multi-field expressions to SPICE.
        let (triples, tail) = words.as_chunks::<3>();
        if tail.is_empty()
            && triples
                .iter()
                .all(|&[k, op, v]| op == "=" && k != "=" && v != "=")
        {
            for &[key, _, value] in triples {
                insert(folded(key), Cow::Borrowed(value))?;
            }
        } else {
            if words.windows(2).any(|p| p == ["=", "="]) {
                return Err(error("missing parameter name or expression"));
            }
            for (key, value) in assignments(words)? {
                insert(key.into(), value.into())?;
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
    fn render(self, prefix: &[&str], allowed: Option<&[&str]>) -> Result<String> {
        let head = prefix.iter().map(|s| s.len() + 1).sum::<usize>();
        let mut out = String::with_capacity(head + self.0.len() * 16);
        for field in prefix {
            out.push_str(field);
            out.push(' ');
        }
        for (i, (key, v)) in self.0.into_iter().enumerate() {
            if allowed.is_some_and(|list| !list.contains(&key.as_ref())) {
                return Err(error(format!("unsupported Spectre parameter {key}")));
            }
            if i != 0 {
                out.push(' ');
            }
            out.push_str(&key);
            out.push('=');
            // Only power and equality operators can require regrouping.
            if v.contains(['*', '=']) {
                out.push_str(&expression(&v)?);
            } else {
                normalize(&v, &mut out)?;
            }
        }
        Ok(out)
    }
}

fn source(p: &mut Params) -> Result<String> {
    let ty = p.0.remove("type").unwrap_or_else(|| "dc".into());
    if ty == "sine" && !p.0.contains_key("sinedc") {
        if let Some(dc) = p.0.get("dc") {
            p.0.insert("sinedc".into(), dc.clone());
        }
    }
    let mut waveform = match ty.as_ref() {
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
        "pulse" => {
            let [rise, fall] =
                SpiceTemplate::spectre_edges(p.0.remove("rise"), p.0.remove("fall"), || {
                    p.0.get("period")
                        .map_or("0".into(), |t| format!("({t})*0.01").into())
                });
            let mut args = vec![
                p.take("val0")?,
                p.take("val1")?,
                p.optional("delay", "0")?,
                expression(&rise)?,
                expression(&fall)?,
            ];
            if p.0.contains_key("width") || p.0.contains_key("period") {
                args.push(p.take("width")?);
            }
            if p.0.contains_key("period") {
                args.push(p.take("period")?);
            }
            format!(
                "pulse ({})",
                args.into_iter()
                    .map(|s| format!("{{{s}}}"))
                    .collect::<Vec<_>>()
                    .join(" ")
            )
        }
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
            p.optional("mag", "0")?,
            p.optional("phase", "0")?
        ));
    }
    Ok(waveform)
}

fn lower<'a>(
    words: &[&'a str],
    scopes: &[Namespace],
    mut scope: usize,
    mut check_node: impl FnMut(&'a str, NodeRole) -> Result<()>,
) -> Result<(String, Option<u8>, String)> {
    let directive = |cmd: &str, args: String| Ok((cmd.into(), None, args));
    match words {
        ["subckt", name, rest @ ..] => {
            let i = rest
                .windows(2)
                .position(|w| w[1] == "=")
                .unwrap_or(rest.len());
            let unwrapped;
            let pins = if let [group] = &rest[..i] {
                unwrapped = [group
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .unwrap_or(group)];
                &unwrapped[..]
            } else {
                &rest[..i]
            };
            let mut formals = BTreeSet::new();
            for node in pins.iter().flat_map(|s| s.split_whitespace()) {
                check_node(node, NodeRole::Port)?;
                if node == "0" {
                    return Err(error("Spectre formal pin 0 would be bound to ground"));
                }
                if !formals.insert(node) {
                    return Err(error(format!(
                        "duplicate formal pin {node} in subckt {name}"
                    )));
                }
            }
            let defaults = Params::read(&rest[i..])?.render(&[], None)?;
            directive(".subckt", format!("{name} {} {defaults}", pins.join(" ")))
        }
        ["ends", args @ ..] => directive(".ends", args.join(" ")),
        ["parameters", rest @ ..] if !rest.is_empty() => {
            directive(".param", Params::read(rest)?.render(&[], None)?)
        }
        ["global", nodes @ ..] if !nodes.is_empty() => {
            for node in nodes {
                check_node(node, NodeRole::Global)?;
            }
            directive(".global", nodes.join(" "))
        }
        ["model", name, ty @ ("mos1" | "nmos" | "pmos"), rest @ ..] => {
            let mut params = Params::model(name, rest)?;
            if let Some(level) = params.0.remove("level") {
                if super::number(&expression(&level)?)? != 1. {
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
            directive(".model", params.render(&[name, kind], None)?)
        }
        ["model", name, "diode", rest @ ..] => {
            let params = Params::model(name, rest)?;
            let params = params.render(
                &[name, "d"],
                Some(&["is", "n", "tnom", "eg", "xti", "cjo", "vj", "m", "fc", "tt"]),
            )?;
            directive(".model", params)
        }
        [_, "dc", rest @ ..] => {
            if rest.is_empty() {
                return directive(".op", String::new());
            }
            let mut p = Params::read(rest)?;
            let mut dev =
                p.0.remove("dev")
                    .ok_or_else(|| error("expected dc dev=source"))?
                    .into_owned();
            SpiceTemplate::unescape_spectre_names(&mut dev);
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
                .unwrap_or_else(|| format!("{{{step}}}").into());
            // SPICE TSTART gates output. Spectre start moves the initial
            // condition, which requires a solver time origin other than zero.
            if p.0.contains_key("start") && super::number(&p.take("start")?).ok() != Some(0.) {
                return Err(error(
                    "Spectre tran start must be literal zero or omitted. Use outputstart to delay output while integrating from zero",
                ));
            }
            let output = p.optional("outputstart", "0")?;
            let mut args = format!("{step} {{{stop}}} {{{output}}}");
            if let Some(max) = max {
                args.push_str(&format!(" {{{max}}}"));
            }
            p.finish()?;
            directive(".tran", args)
        }
        [_, "options", rest @ ..] => {
            let mut p = Params::read(rest)?;
            // ADE report and output controls have no effect on the circuit.
            for key in [
                "digits",
                "cols",
                "maxwarns",
                "maxnotes",
                "psfversion",
                "sensfile",
                "checklimitdest",
            ] {
                p.0.remove(key);
            }
            // The CLI validates these before lowering. Direct solver users
            // can also read the original options statement.
            for key in ["rforce", "pivrel"] {
                if let Some(v) = p.0.remove(key) {
                    if !super::number(&expression(&v)?).is_ok_and(|x| x.is_finite() && x > 0.) {
                        return Err(error(format!("{key} must be finite and positive")));
                    }
                }
            }
            if let Some(v) = p.0.remove("scalem") {
                if super::number(&expression(&v)?).ok() != Some(1.) {
                    return Err(error(format!("only scalem=1 is supported, got scalem={v}")));
                }
            }
            let mut opts = Vec::new();
            for (spectre, spice) in [
                ("reltol", "reltol"),
                ("vabstol", "vntol"),
                ("iabstol", "abstol"),
                ("temp", "temp"),
                ("tnom", "tnom"),
                ("gmin", "gmin"),
                ("scale", "scale"),
            ] {
                if let Some(v) = p.0.remove(spectre) {
                    opts.push(format!("{spice}={{{}}}", expression(&v)?));
                }
            }
            if let Some(v) = p.0.remove("currents") {
                opts.push(
                    match v.as_ref() {
                        "all" => "savecurrents=true",
                        "none" => "savecurrents=false",
                        _ => return Err(error("expected currents=all or none")),
                    }
                    .into(),
                );
            }
            p.finish()?;
            directive(".options", opts.join(" "))
        }
        [name, group, master, rest @ ..] if group.starts_with('(') && group.ends_with(')') => {
            if !name.starts_with(|c: char| c.is_ascii_alphabetic() || matches!(c, '_' | '+' | '-'))
            {
                return Err(error(format!("unsupported Spectre instance name {name}")));
            }
            identifier(name)?;
            let pins = &group[1..group.len() - 1];
            let mut count = 0;
            for n in pins.split_whitespace() {
                check_node(n, NodeRole::Terminal)?;
                count += 1;
            }
            let grouped;
            let rest = if matches!(rest, [group] if group.starts_with('(')) {
                grouped = arglist(rest)?;
                &grouped[..]
            } else {
                rest
            };
            let mut p = Params::read(rest)?;
            let key = folded(master);
            let declared = loop {
                let frame = &scopes[scope];
                if let Some(found) = frame
                    .cells
                    .get(key.as_ref())
                    .or_else(|| frame.models.get(key.as_ref()))
                {
                    break Some(found);
                }
                if scopes[scope].mos_families.contains(key.as_ref()) {
                    break Some(&Master::Mos1);
                }
                let Some((parent, ..)) = scopes[scope].parent else {
                    break None;
                };
                scope = parent;
            };
            let (kind, args) = match declared {
                Some(Master::Passive(kind, params)) => {
                    // Keep the master until hierarchy expansion has evaluated
                    // its declaration. Only instance overrides bind here.
                    let (key, alias) = if *kind == b'r' {
                        ("r", "res")
                    } else {
                        ("l", "ind")
                    };
                    let value = match params.as_slice() {
                        [] => format!("{{{}}}", p.take(key)?),
                        [(k, _)] if k == key || k == alias => {
                            if p.0.contains_key(key) {
                                format!("{{{}}}", p.take(key)?)
                            } else {
                                master.to_string()
                            }
                        }
                        _ => {
                            return Err(error(format!(
                                "expected a nominal {key} value on {master}"
                            )))
                        }
                    };
                    (*kind, value)
                }
                Some(Master::Builtin(kind)) => {
                    let allowed: &[&str] = match kind {
                        b'j' | b'q' => &["area", "m", "temp", "dtemp"],
                        b'd' => &["area", "m"],
                        b'c' => &[
                            "c", "cap", "l", "w", "scale", "m", "dtemp", "tc1", "tc2", "tnom",
                        ],
                        _ => &[],
                    };
                    let valid = match kind {
                        b'q' => matches!(count, 3 | 4),
                        b's' => count == 4,
                        // The third W operand names the controlling branch.
                        b'w' | b'j' => count == 3,
                        b'o' => matches!(count, 4 | 8 | 12 | 16),
                        _ => count == 2,
                    };
                    if !valid {
                        return Err(error(format!("invalid terminal count for {master}")));
                    }
                    // Keep each expression in one field while Q resolves its
                    // optional substrate, area and multiplier.
                    let mut args = format!("{group} {master}");
                    for &key in allowed {
                        if p.0.contains_key(key) {
                            args.push_str(&format!(" {key}={{{}}}", p.take(key)?));
                        }
                    }
                    p.finish()?;
                    return Ok((name.to_ascii_lowercase(), Some(*kind), args));
                }
                Some(Master::Mos1) => {
                    if count != 4 {
                        return Err(error("MOS1 requires four terminals (D G S B)"));
                    }
                    return Ok((
                        name.to_ascii_lowercase(),
                        Some(b'm'),
                        p.render(&[pins, master], None)?,
                    ));
                }
                Some(Master::Subckt) => {
                    return Ok((
                        name.to_ascii_lowercase(),
                        Some(b'x'),
                        p.render(&[pins, master], None)?,
                    ));
                }
                None => match *master {
                    "resistor" | "capacitor" | "inductor" => {
                        let key = match *master {
                            "resistor" => "r",
                            "capacitor" => "c",
                            _ => "l",
                        };
                        (key.as_bytes()[0], format!("{{{}}}", p.take(key)?))
                    }
                    "vcvs" | "vccs" | "ccvs" | "cccs" => {
                        let (kind, control, coefficient) = match *master {
                            "vcvs" => (b'e', false, "gain"),
                            "vccs" => (b'g', false, "gm"),
                            "ccvs" => (b'h', true, "rm"),
                            _ => (b'f', true, "gain"),
                        };
                        let required = if control { 2 } else { 4 };
                        if count != required {
                            return Err(error(format!("{master} requires {required} terminals")));
                        }
                        let probe = if control {
                            let mut branch =
                                p.0.remove("probe")
                                    .ok_or_else(|| error("missing parameter probe"))?
                                    .into_owned();
                            SpiceTemplate::unescape_spectre_names(&mut branch);
                            format!(" {branch}")
                        } else {
                            String::new()
                        };
                        let gain = p.take(coefficient)?;
                        let mut args = format!("{pins}{probe} {{{gain}}}");
                        if matches!(kind, b'g' | b'f' | b'h') && p.0.contains_key("m") {
                            write!(args, " m={{{}}}", p.take("m")?).unwrap();
                        }
                        p.finish()?;
                        return Ok((name.to_ascii_lowercase(), Some(kind), args));
                    }
                    "vsource" | "isource" => (master.as_bytes()[0], source(&mut p)?),
                    "diode" => {
                        // Without a model there is only the default junction.
                        // Scale its copies so it keeps the implicit thermal voltage.
                        let area = p.optional("area", "1")?;
                        let m = p.optional("m", "1")?;
                        (b'd', format!("m={{({area})*({m})}}"))
                    }
                    _ => {
                        return Err(error(format!(
                            "unknown or unsupported Spectre master {master}"
                        )))
                    }
                },
            };
            if count != 2 {
                return Err(error(format!("{master} requires two terminals")));
            }
            let mut args = args;
            if kind == b'c' && p.0.contains_key("scale") {
                write!(args, " scale={{{}}}", p.take("scale")?).unwrap();
            }
            if kind == b'c' && p.0.contains_key("ic") {
                write!(args, " ic={{{}}}", p.take("ic")?).unwrap();
            }
            if kind == b'r' && p.0.contains_key("temp") {
                write!(args, " temp={{{}}}", p.take("temp")?).unwrap();
            }
            if matches!(kind, b'r' | b'c' | b'l') {
                for key in ["dtemp", "tc1", "tc2", "tnom"] {
                    if p.0.contains_key(key) {
                        args.push_str(&format!(" {key}={{{}}}", p.take(key)?));
                    }
                }
            }
            if matches!(kind, b'r' | b'c' | b'l' | b'i') && p.0.contains_key("m") {
                args.push_str(&format!(" m={{{}}}", p.take("m")?));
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

#[cfg(test)]
mod tests {
    use super::super::parse_spice_str;
    use super::Result;

    #[test]
    fn spectre_report_options_leave_solver_settings_intact() -> Result<()> {
        let text = "simulator lang=spectre\n\
            simOpts options digits=8 cols=80 maxwarns=5 reltol=1e-4 vabstol=1µ iabstol=1p \
                maxnotes=5 rforce=1 pivrel=1e-3 psfversion=\"1.1.0\" sensfile=\"../psf/sens.output\" \
                checklimitdest=psf scalem=1\n\
            V1 (out 0) vsource dc=1\nR1 (out 0) resistor r=1k";
        crate::parse_netlist(text)?;
        let deck = parse_spice_str(text, None)?;
        for (key, value) in [("reltol", 1e-4), ("vntol", 1e-6), ("abstol", 1e-12)] {
            assert_eq!(deck.option(key, 0.)?, value);
        }
        assert_eq!(deck.options.len(), 3);
        for bad in ["scalem=0.1", "scalem=0", "scalem=2", "rseries=10"] {
            let err = parse_spice_str(&text.replace("scalem=1", bad), None)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("<input>:2:") && err.contains(bad.split('=').next().unwrap()),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn spectre_s4a_parameter_precedence() -> Result<()> {
        let c = crate::parse_netlist(
            "simulator lang=spectre
parameters a=2**3**2 b=-2**2 c=(2==1<1)
va (na 0) vsource dc=a
vb (nb 0) vsource dc=b
vc (nc 0) vsource dc=c",
        )?;
        let x = c.dc(0., &crate::linear::Backend::Auto)?;
        assert_eq!(
            ["na", "nb", "nc"].map(|n| x[c.node(n).unwrap().0]),
            [512., 4., 0.]
        );
        Ok(())
    }

    #[test]
    fn spectre_s4b_standalone_phase_is_zero_volts() -> Result<()> {
        let c = crate::parse_netlist(
            "simulator lang=spectre
drive (out 0) vsource dc=0 phase=90
reference (isolated 0) vsource mag=1",
        )?;
        let v = c.node("out").unwrap().0;
        let ac =
            c.map_ac_frequencies(&[1e3], None, 1, &crate::linear::Backend::Auto, |p| p.x[v])?;
        assert_eq!(ac[0], Default::default());
        Ok(())
    }

    #[test]
    fn spectre_only_spice_cells_and_models_have_separate_namespaces() -> Result<()> {
        let parse = |s: &str| parse_spice_str(&format!("simulator lang=spectre\n{s}"), None);
        let cell = ".subckt d1 p n\nD0 p n d1\n.ends";
        let model = ".model D1 d is=1p";
        for (first, last) in [(cell, model), (model, cell)] {
            let deck = parse(&format!("simulator lang=spice\n{first}\n{last}\nX1 p 0 d1"))?;
            assert_eq!(deck.elements()[0].kind, 'd');
            let err =
                parse(&format!("simulator lang=spice\n{first}\n{last}\n{first}")).unwrap_err();
            assert!(err.to_string().contains("duplicate Spectre declaration"));
        }
        for bad in [
            format!("model d1 diode\nsimulator lang=spice\n{cell}"),
            format!("simulator lang=spice\n{model}\nsimulator lang=spectre\nsubckt d1 (p n)\nends"),
        ] {
            assert!(parse(&bad)
                .unwrap_err()
                .to_string()
                .contains("duplicate Spectre declaration"));
        }
        Ok(())
    }

    #[test]
    fn mixed_spice_models_bind_by_master_and_preserve_instance_names() -> Result<()> {
        let deck = parse_spice_str(
            "simulator lang=spectre
junction (a 0) dm area=2 m=3
transistor (a b 0) qm area=1 + 1 m=1 + 2
contact (a b c 0) sm
sensor (a b vref) wm
load (a 0) rm
plate (b 0) cm
coil (a b) lm
simulator lang=spice
.MODEL DM DIODE(IS=1e-14)
.model qm PNP bf=100
.model sm sw ron=1
.model wm csw ron=2
.model rm res r=1k
.model cm cap cap=1u
.model lm ind l=1m
Vref c 0 0",
            None,
        )?;
        let devices = deck.elements();
        let kinds: String = devices.iter().map(|e| e.kind).collect();
        assert_eq!(kinds, "dqswrclv");
        assert_eq!(devices[0].name, "junction");
        assert_eq!(devices[0].args, ["dm", "area", "2", "m", "3"]);
        assert_eq!(devices[1].nodes, ["a", "b", "0", "0"]);
        assert_eq!(devices[1].args, ["qm", "2"]);
        assert_eq!(devices[1].multiplier, 3.);
        assert_eq!(devices[3].args, ["wm", "vref"]);
        assert_eq!(devices[4].args, ["1000"]);
        assert_eq!(devices[6].args, ["0.001"]);
        assert_eq!(deck.models["dm"].model_type, "d");
        assert_eq!(deck.models["cm"].model_type, "c");
        Ok(())
    }
    #[test]
    fn spectre_reports_the_unmatched_spice_terminator_as_written() {
        for end in [".endc", ".EndCtl", ".ENDCONTROL"] {
            let src = format!("simulator lang=spectre\nsimulator lang=spice\n{end}");
            let err = parse_spice_str(&src, None).unwrap_err().to_string();
            assert!(
                err.contains(&format!("<input>:3: unmatched {end}")),
                "{err}"
            );
        }
    }

    #[test]
    fn spectre_malformed_sweep_and_control_are_located() {
        for (body, line) in [
            (", sweep {\nop dc\n}", 2),
            ("simulator lang=spice\n.control\nop", 3),
            ("simulator lang=spice\n.endc", 3),
        ] {
            let err =
                parse_spice_str(&format!("simulator lang=spectre\n{body}"), None).unwrap_err();
            assert!(
                err.to_string().contains(&format!("<input>:{line}:")),
                "{err}"
            );
        }
    }

    #[test]
    fn spectre_passive_and_source_multipliers_combine_in_hierarchy() -> Result<()> {
        let deck = parse_spice_str(
            "simulator lang=spectre
subckt cell (p) copies=2
res (p 0) resistor r=1M m=copies
cap (p 0) capacitor c=1p m=copies
coil (p 0) inductor l=4μH m=copies
stim (0 p) isource dc=2m m=copies
ends
dut (out) cell m=2",
            None,
        )?;
        for (element, expected) in deck.elements().iter().zip([250000., 4e-12, 1e-6, 8e-3]) {
            assert_eq!(element.args[0].parse::<f64>().unwrap(), expected);
            assert_eq!(element.multiplier, 4.);
        }
        Ok(())
    }

    #[test]
    fn spectre_grouped_declarations_comments_and_spice_device_names() -> Result<()> {
        let deck = parse_spice_str(
            "/* preamble */\nsimulator lang=spectre
parameters (large=1M /* scale */ small=1m)
v (out 0) vsource dc=large*small
simulator lang=spice
ends copy 0 out 0 1
simulator lang=spectre // back
load (copy 0) resistor r=1k
+ m=2",
            None,
        )?;
        assert_eq!(deck.elements()[0].args, ["1000"]);
        assert_eq!(deck.elements()[1].kind, 'e');
        assert_eq!(deck.elements()[2].args, ["500"]);
        for (body, detail) in [
            ("parameters(a=1)\nparameters A=2", "case-distinct"),
            ("subckt cell (0)\nends", "formal pin"),
            ("model fet mos1 level=1M", "MOS level"),
            ("/* unclosed", "unclosed block comment"),
            ("+ m=2", "unexpected netlist continuation"),
        ] {
            let error =
                parse_spice_str(&format!("simulator lang=spectre\n{body}"), None).unwrap_err();
            assert!(error.to_string().contains(detail), "{error}");
        }
        Ok(())
    }
}
