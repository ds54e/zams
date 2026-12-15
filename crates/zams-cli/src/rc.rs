//! Streaming RC-only DSPF and IEEE SPEF import. Node names are interned
//! once, including expanded SPEF name-map references.
#[cfg(test)]
mod pex;
mod pins;
pub(crate) use pins::PinBindings;
mod reduction;

use crate::{expr::scalar, Result};
use std::{
    borrow::Cow,
    collections::{BTreeSet, HashMap},
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
};
use zams_solve::CircuitBuilder;

#[derive(Default)]
pub struct Network {
    names: HashMap<String, u32>,
    ports: BTreeSet<u32>,
    hierarchical_owners: BTreeSet<String>,
    formal_ports: Option<Vec<u32>>,
    dspf_ground: Option<String>,
    divider: Option<char>,
    aliases: HashMap<u32, u32>,
    name_bytes: usize,
    pins: Vec<pins::Pin>,
    circuit_aliases: HashMap<u32, String>,
    resistors: Vec<(u32, u32, f64)>,
    capacitors: Vec<(u32, u32, f64)>,
}
impl Network {
    fn id(&mut self, name: &str) -> Result<u32> {
        let name = if name.eq_ignore_ascii_case("gnd") {
            "0"
        } else {
            name
        };
        self.intern(name)
    }
    fn intern(&mut self, name: &str) -> Result<u32> {
        let lower;
        let name = if name.bytes().any(|b| b.is_ascii_uppercase()) {
            lower = name.to_ascii_lowercase();
            &lower
        } else {
            name
        };
        if let Some(&i) = self.names.get(name) {
            return Ok(i);
        }
        let id = self.names.len().try_into()?;
        self.name_bytes = self.name_bytes.saturating_add(name.len());
        self.names.insert(name.into(), id);
        Ok(id)
    }
    fn add_pin(&mut self, pin: pins::Pin) {
        self.name_bytes = self
            .name_bytes
            .saturating_add(pin.net.len() + pin.instance.len() + pin.terminal.len());
        self.pins.push(pin);
    }
    // An owner may first appear as an RC endpoint in another net. Keep
    // the declaration without allocating a node for a metadata-only name.
    fn record_owner(&mut self, name: &str, divider: char) {
        if name.starts_with('x')
            && name.contains(divider)
            && self.hierarchical_owners.insert(name.into())
        {
            self.name_bytes = self.name_bytes.saturating_add(name.len());
        }
    }
    fn ordered_names(&self) -> Vec<&str> {
        let mut names = vec![""; self.names.len()];
        for (name, &id) in &self.names {
            names[id as usize] = name;
        }
        names
    }
    // Flat ports and bound terminals are literal SPICE components. Other
    // extraction nodes may already be qualified paths into the host circuit.
    fn circuit_names(&self) -> Vec<&str> {
        let mut names = self.ordered_names();
        for (&id, name) in &self.circuit_aliases {
            names[id as usize] = name;
        }
        names
    }
    pub(crate) fn resistances(&self) -> impl Iterator<Item = (&str, &str, f64)> {
        let names = self.circuit_names();
        self.resistors
            .iter()
            .map(move |&(p, n, r)| (names[p as usize], names[n as usize], r))
    }
    pub fn stamp(&self, b: &mut CircuitBuilder) {
        // Preserve node allocation order for existing checkpoint layouts.
        // A metadata-only port does not add an unknown to the host circuit.
        let mut used = vec![false; self.names.len()];
        for &(p, n, _) in self.resistors.iter().chain(&self.capacitors) {
            used[p as usize] = true;
            used[n as usize] = true;
        }
        let nodes: Vec<_> = self
            .circuit_names()
            .into_iter()
            .zip(used)
            .map(|(name, used)| {
                if used {
                    b.node(name)
                } else {
                    zams_solve::GROUND
                }
            })
            .collect();
        for &(p, n, r) in &self.resistors {
            b.resistor(nodes[p as usize], nodes[n as usize], r);
        }
        for &(p, n, c) in &self.capacitors {
            if c != 0. {
                b.capacitor(nodes[p as usize], nodes[n as usize], c);
            }
        }
    }
    pub fn write_spice(&self, out: impl std::io::Write) -> Result<()> {
        // Use the same paths as stamp(), decoding solver escapes only on
        // mapped names. Raw extraction nodes can contain literal % sequences.
        let mut names = self.circuit_names();
        let aliases: Vec<_> = self
            .circuit_aliases
            .iter()
            .filter(|(_, name)| name.contains('%'))
            .map(|(&id, name)| (id, crate::spice_spelling(name)))
            .collect();
        for (id, name) in &aliases {
            names[*id as usize] = name;
        }
        self.write_branches(out, &names)
    }
    fn write_branches(
        &self,
        mut out: impl std::io::Write,
        names: &[impl std::fmt::Display],
    ) -> Result<()> {
        for (kind, entries) in [("R", &self.resistors), ("C", &self.capacitors)] {
            for (i, &(p, n, x)) in entries.iter().enumerate() {
                writeln!(
                    out,
                    "{kind}__zams_parasitic_{i} {} {} {x:e}",
                    names[p as usize], names[n as usize]
                )?;
            }
        }
        Ok(())
    }
    fn add(&mut self, r: bool, p: u32, n: u32, value: f64) -> Result<()> {
        if !value.is_finite() || value < 0. || (r && !value.recip().is_finite()) {
            return Err("invalid parasitic RC value".into());
        }
        let pair = (p, n, value);
        if r {
            self.resistors.push(pair)
        } else {
            self.capacitors.push(pair)
        };
        Ok(())
    }
    pub fn load(path: &Path) -> Result<Self> {
        let mut net = Self::read(path, false)?;
        if !net.pins.is_empty()
            || !net.hierarchical_owners.is_empty()
            || (net.divider.is_some() && !net.ports.is_empty())
        {
            net.map_pin_names()?;
        }
        Ok(net)
    }
    fn load_for_reduction(path: &Path) -> Result<Self> {
        Self::read(path, true)
    }
    fn read(path: &Path, reduction: bool) -> Result<Self> {
        if reduction && path.metadata()?.len() > 1 << 30 {
            return Err("TICER extraction exceeds input memory budget".into());
        }
        let mut spef = path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("spef"));
        let mut reader = BufReader::new(File::open(path)?);
        let mut net = Self::default();
        let mut spef_state = Spef::default();
        let mut line = String::new();
        let mut count = 0u64;
        let mut dspf_net = None;
        let mut instances = false;
        let mut formals = Vec::new();
        let mut subckt_seen = false;
        let mut port_continuation = false;
        loop {
            line.clear();
            // Bound a single allocation before parsing or expanding a name-map
            // reference. Normal import retains its streaming behavior.
            let len = if reduction {
                let len = reader.by_ref().take(1024 * 1024 + 1).read_line(&mut line)?;
                if len > 1024 * 1024 {
                    return Err("TICER input line exceeds memory budget".into());
                }
                len
            } else {
                reader.read_line(&mut line)?
            };
            if len == 0 {
                break;
            }
            if reduction
                && (net.name_bytes > 1 << 30
                    || net.names.len()
                        + formals.len()
                        + net.resistors.len()
                        + net.capacitors.len()
                        + net.pins.len()
                        + net.hierarchical_owners.len()
                        + spef_state.names.len()
                        > zams_solve::ticer::MAX_RECORDS)
            {
                return Err("TICER extraction exceeds graph memory budget".into());
            }
            count += 1;
            let s = if count == 1 {
                line.trim_start_matches('\u{feff}')
            } else {
                &line
            }
            .trim();
            // A comment may precede the *SPEF signature in a .pex file.
            if s.starts_with("//") {
                continue;
            }
            if !spef
                && s.split_whitespace()
                    .next()
                    .is_some_and(|cmd| cmd.eq_ignore_ascii_case("*SPEF"))
            {
                spef = true;
            }
            let record = if spef {
                Cow::Borrowed(s)
            } else {
                dspf_record(s)
            };
            let s = record.as_ref();
            if !spef {
                let cmd = s.split_whitespace().next().unwrap_or("");
                // The host deck already supplies the devices in the DSPF
                // instance section, including any R and C instances.
                if dspf_instance_header(s) {
                    instances = true;
                    port_continuation = false;
                    continue;
                }
                // Ground is file-wide, even between two ignored device cards.
                if instances && !cmd.eq_ignore_ascii_case("*|GROUND_NET") {
                    if !["*|NET", ".ends", ".subckt"]
                        .iter()
                        .any(|tag| cmd.eq_ignore_ascii_case(tag))
                    {
                        continue;
                    }
                    instances = false;
                }
                if cmd.eq_ignore_ascii_case(".subckt") {
                    if subckt_seen {
                        return Err(format!(
                            "{}:{count}: expected a single flat DSPF extraction",
                            path.display()
                        )
                        .into());
                    }
                    subckt_seen = true;
                    port_continuation = true;
                    formals.extend(s.split_whitespace().skip(2).map(str::to_owned));
                    continue;
                }
                if let Some(rest) = s.strip_prefix('+').filter(|_| port_continuation) {
                    formals.extend(rest.split_whitespace().map(str::to_owned));
                    continue;
                }
                if !s.is_empty() && !s.starts_with('*') {
                    port_continuation = false;
                }
            }
            let parsed = if spef {
                spef_state.card(s, &mut net)
            } else {
                dspf(s, &mut dspf_net, &mut net)
            };
            parsed.map_err(|e| format!("{}:{count}: {e}", path.display()))?;
        }
        if spef && spef_state.inside_net {
            return Err(format!("{}:{count}: missing *END", path.display()).into());
        }
        if net.capacitors.is_empty() && net.resistors.is_empty() && formals.is_empty() {
            return Err(format!("{}: no RC records", path.display()).into());
        }
        let mut ordered = Vec::with_capacity(formals.len());
        for name in formals {
            let id = net.intern(&name)?;
            net.ports.insert(id);
            ordered.push(id);
        }
        net.formal_ports = subckt_seen.then_some(ordered);
        if spef {
            net.divider = Some(spef_state.divider.unwrap_or('/'));
        } else {
            net.resolve_ground(reduction)?;
        }
        net.resolve_aliases(spef);
        Ok(net)
    }

    // Wait for the entire subcircuit header and all ground declarations.
    // A named formal return stays local only when exporting a subcircuit.
    fn resolve_ground(&mut self, reduction: bool) -> Result<()> {
        let ground = self.dspf_ground.take().filter(|name| name != "0");
        for name in ground.iter().map(String::as_str).chain(["gnd"]) {
            let Some(&id) = self.names.get(name) else {
                continue;
            };
            if reduction
                && ground.as_deref() == Some(name)
                && self.formal_ports.as_ref().is_some_and(|p| p.contains(&id))
            {
                continue;
            }
            if !reduction && !self.names.contains_key("0") {
                // Reuse the first reference's slot, including on large flat imports.
                self.names.remove(name);
                self.names.insert("0".into(), id);
            } else {
                let zero = self.id("0")?;
                self.aliases.insert(id, zero);
            }
        }
        self.dspf_ground = ground;
        Ok(())
    }
}

fn dspf_instance_header(s: &str) -> bool {
    let Some(comment) = s.strip_prefix('*') else {
        return false;
    };
    let header = comment.trim_start_matches(['*', ' ', '\t', '-']);
    let mut words = header.trim_start_matches('|').split_whitespace();
    let Some(first) = words.next() else {
        return false;
    };
    if first.eq_ignore_ascii_case("instance_section") {
        return true;
    }
    if !first.eq_ignore_ascii_case("instance") && !first.eq_ignore_ascii_case("instances") {
        return false;
    }
    header.starts_with('|')
        || words
            .next()
            .is_some_and(|s| s.trim_end_matches(':').eq_ignore_ascii_case("section"))
}

// Decode names and strip comments in one pass for headers, annotations and RC cards.
fn dspf_record(s: &str) -> Cow<'_, str> {
    let mut decoded = String::new();
    let mut start = 0;
    let mut end = s.len();
    let mut chars = s.char_indices().peekable();
    while let Some((i, c)) = chars.next() {
        match c {
            '\\' if matches!(chars.peek(), Some((_, '$' | ';' | '\\'))) => {
                decoded.push_str(&s[start..i]);
                start = i + 1;
                chars.next();
            }
            // Also accept unescaped, embedded dollars in extracted names.
            '$' if i > 0 && !s[..i].ends_with(char::is_whitespace) => (),
            ';' | '$' => {
                end = i;
                break;
            }
            _ => (),
        }
    }
    if start == 0 {
        Cow::Borrowed(&s[..end])
    } else {
        decoded.push_str(&s[start..end]);
        Cow::Owned(decoded)
    }
}

fn dspf(s: &str, owner: &mut Option<String>, net: &mut Network) -> Result<()> {
    let mut w = s.split_whitespace();
    let Some(cmd) = w.next() else { return Ok(()) };
    if cmd.eq_ignore_ascii_case("*|DIVIDER") {
        net.divider = Some(separator(w.next(), "divider")?);
        return Ok(());
    }
    if cmd.eq_ignore_ascii_case("*|GROUND_NET") {
        let name = w.next().ok_or("missing ground name")?.to_ascii_lowercase();
        if net.dspf_ground.as_ref().is_some_and(|prev| prev != &name) {
            return Err("conflicting DSPF *|GROUND_NET declarations".into());
        }
        net.dspf_ground = Some(name);
        return Ok(());
    }
    if cmd.eq_ignore_ascii_case("*|NET") {
        let name = w
            .next()
            .ok_or("missing DSPF net name")?
            .to_ascii_lowercase();
        if let Some(divider) = net.divider {
            net.record_owner(&name, divider);
        }
        *owner = Some(name);
        return Ok(());
    }
    let tag = cmd.split('(').next().unwrap_or(cmd);
    if tag.eq_ignore_ascii_case("*|I") || tag.eq_ignore_ascii_case("*|P") {
        let body = s[tag.len()..].trim_start();
        let body = match body.strip_prefix('(') {
            Some(rest) => {
                // A bus name can itself contain parentheses. Stop at the
                // record's closing delimiter, before any trailing comment.
                let mut depth = 1usize;
                let end = rest
                    .find(|c| {
                        match c {
                            '(' => depth += 1,
                            ')' => depth -= 1,
                            _ => (),
                        }
                        depth == 0
                    })
                    .ok_or("unclosed DSPF pin")?;
                &rest[..end]
            }
            None => body,
        };
        let mut fields = body.split_whitespace();
        let name = fields.next().ok_or("missing DSPF pin")?;
        let id = net.intern(name)?;
        net.ports.insert(id);
        if tag.eq_ignore_ascii_case("*|I") {
            net.add_pin(pins::Pin {
                node: id,
                instance: fields
                    .next()
                    .ok_or("missing DSPF instance")?
                    .to_ascii_lowercase(),
                terminal: fields
                    .next()
                    .ok_or("missing DSPF terminal")?
                    .to_ascii_lowercase(),
                net: owner.clone().ok_or("DSPF instance pin outside *|NET")?,
            });
        }
        return Ok(());
    }
    if cmd.starts_with('*')
        || [".subckt", ".ends", ".end", ".global"]
            .iter()
            .any(|x| cmd.eq_ignore_ascii_case(x))
    {
        return Ok(());
    }
    let r = match cmd.as_bytes()[0].to_ascii_lowercase() {
        b'r' => true,
        b'c' => false,
        _ => return Err(format!("expected RC card, got {cmd}").into()),
    };
    let p = w.next().ok_or("missing terminal")?;
    let n = w.next().ok_or("missing terminal")?;
    let x = scalar(w.next().ok_or("missing RC value")?)?;
    if w.next().is_some() {
        return Err("unexpected RC fields".into());
    }
    let p = net.intern(p)?;
    let n = net.intern(n)?;
    net.add(r, p, n, x)
}
#[derive(Default, PartialEq)]
enum Section {
    #[default]
    Header,
    Names,
    Metadata,
    Conn,
    Ports,
    Cap,
    Res,
    Other,
}
#[derive(Default)]
struct Spef {
    inside_net: bool,
    owner: String,
    divider: Option<char>,
    delimiter: Option<char>,
    bus: Option<[char; 2]>,
    net_index: u64,
    pin_start: usize,
    resistor_start: usize,
    // SPEF can list a coupling in both incident nets. Counts preserve
    // multiple equal-valued physical capacitors within a single net.
    couplings: HashMap<(u32, u32, u64), (u64, usize)>,
    section: Section,
    // A map entry can contain a complete pin, including escaped delimiters.
    names: HashMap<String, (String, Option<usize>)>,
    instance_pins: BTreeSet<u32>,
    r: Option<f64>,
    c: Option<f64>,
}
fn separator(token: Option<&str>, kind: &str) -> Result<char> {
    let value = token.ok_or_else(|| format!("missing SPEF {kind}"))?;
    let mut chars = value.chars();
    match (chars.next(), chars.next()) {
        (Some(c), None) => Ok(c),
        _ => Err(format!("invalid SPEF {kind}").into()),
    }
}

// SPEF values are decimal numbers scaled by the file's unit declaration.
// A SPICE suffix here would silently apply a second scale. Check every
// corner even though only the typical value is stamped.
fn spef_value(token: &str, scale: f64, resistance: bool) -> Result<f64> {
    let parse = |s: &str| -> Result<f64> {
        let raw = s
            .parse::<f64>()
            .map_err(|_| format!("invalid SPEF value {s:?}"))?;
        let value = raw * scale;
        if !value.is_finite()
            || value < 0.
            || (raw != 0. && value == 0.)
            || (resistance && !value.recip().is_finite())
        {
            return Err(format!("invalid parasitic RC value {s:?}").into());
        }
        Ok(value)
    };
    let Some((min, rest)) = token.split_once(':') else {
        return parse(token);
    };
    let (typ, max) = rest
        .split_once(':')
        .filter(|(_, max)| !max.contains(':'))
        .ok_or("invalid SPEF min:typ:max value")?;
    parse(min)?;
    parse(max)?;
    parse(typ)
}

fn spef_direction(direction: Option<&str>) -> Result<()> {
    if direction.is_some_and(|d| matches!(d, "I" | "O" | "B" | "i" | "o" | "b")) {
        Ok(())
    } else {
        Err("expected SPEF pin direction I, O or B".into())
    }
}

impl Spef {
    // A path may mix literal and mapped components, including a mapped
    // terminal with a bit suffix. Never reinterpret text from the map as
    // another reference. Keep the common single-reference case borrowed.
    fn name<'a>(&'a self, s: &'a str) -> Result<Cow<'a, str>> {
        if !s.contains(['*', '\\']) {
            return Ok(s.into());
        }
        self.expand(s).map(|(name, _)| name)
    }

    // Track the last explicit pin separator in the expanded spelling. A
    // delimiter escaped in the input or inside a mapped terminal is literal.
    fn expand<'a>(&'a self, s: &'a str) -> Result<(Cow<'a, str>, Option<usize>)> {
        let delimiter = self.delimiter.unwrap_or(':');
        let divider = self.divider.unwrap_or('/');
        let mut pin = None;
        let mut expanded = String::new();
        let mut start = 0;
        let mut component = true;
        let mut chars = s.char_indices().peekable();
        while let Some((i, c)) = chars.next() {
            if c == '*' && component {
                let mut n = i + 1;
                while chars.next_if(|(_, c)| c.is_ascii_digit()).is_some() {
                    n += 1;
                }
                let (name, mapped_pin) = self
                    .names
                    .get(&s[i..n])
                    .ok_or_else(|| format!("undefined SPEF name {}", &s[i..n]))?;
                if i == 0 && n == s.len() {
                    return Ok((name.as_str().into(), *mapped_pin));
                }
                expanded.push_str(&s[start..i]);
                if pin.is_none() {
                    pin = mapped_pin.map(|offset| expanded.len() + offset);
                }
                // Repeated map references can otherwise expand a single
                // routing token far beyond the input line budget.
                if expanded.len().saturating_add(name.len()) > 1 << 20 {
                    return Err("expanded SPEF name exceeds memory budget".into());
                }
                expanded.push_str(name);
                start = n;
            } else if c == '\\' {
                let (j, escaped) = chars.next().ok_or("dangling SPEF name escape")?;
                if escaped == delimiter || self.bus.is_some_and(|pair| pair.contains(&escaped)) {
                    expanded.push_str(&s[start..i]);
                    start = j;
                }
            } else if c == delimiter {
                pin = Some(expanded.len() + (i - start));
            } else if c == divider {
                // The terminal separator belongs after the last path component.
                pin = None;
            }
            component = c == delimiter || c == divider;
        }
        let name = if start == 0 {
            s.into()
        } else {
            expanded.push_str(&s[start..]);
            expanded.into()
        };
        Ok((name, pin))
    }

    fn card(&mut self, s: &str, net: &mut Network) -> Result<()> {
        let mut w = s
            .split_once("//")
            .map_or(s, |(line, _)| line)
            .split_whitespace();
        let Some(raw) = w.next() else { return Ok(()) };
        let upper;
        let cmd = if raw.starts_with('*') && raw.bytes().any(|b| b.is_ascii_lowercase()) {
            upper = raw.to_ascii_uppercase();
            &upper
        } else {
            raw
        };
        if matches!(
            cmd,
            "*CAP" | "*RES" | "*CONN" | "*END" | "*NAME_MAP" | "*PORTS"
        ) && w.clone().next().is_some()
        {
            return Err(format!("unexpected fields after {cmd}").into());
        }
        match cmd {
            "*DEFINE" | "*POWER_NETS" | "*GROUND_NETS" | "*PORTS" | "*NAME_MAP" | "*DIVIDER"
            | "*DELIMITER" | "*BUS_DELIMITER" | "*R_UNIT" | "*C_UNIT"
                if self.inside_net =>
            {
                return Err(format!("unexpected {cmd} inside *D_NET or missing *END").into());
            }
            "*R_UNIT" | "*C_UNIT" => {
                let scale = w
                    .next()
                    .ok_or("missing unit scale")?
                    .parse::<f64>()
                    .map_err(|_| "invalid SPEF unit scale")?;
                let unit = w.next().ok_or("missing SPEF unit")?.to_ascii_uppercase();
                let k = match (cmd, unit.as_str()) {
                    ("*R_UNIT", "OHM") | ("*C_UNIT", "F") => 1.,
                    ("*R_UNIT", "KOHM") => 1e3,
                    ("*R_UNIT", "MOHM") => 1e-3,
                    ("*C_UNIT", "PF") => 1e-12,
                    ("*C_UNIT", "FF") => 1e-15,
                    ("*C_UNIT", "NF") => 1e-9,
                    _ => return Err(format!("unknown SPEF unit {unit}").into()),
                };
                let scale = scale * k;
                if !scale.is_finite() || scale <= 0. || w.next().is_some() {
                    return Err("invalid SPEF unit scale".into());
                }
                let unit = if cmd == "*R_UNIT" {
                    &mut self.r
                } else {
                    &mut self.c
                };
                if unit.replace(scale).is_some() {
                    return Err(format!("duplicate SPEF unit {cmd}").into());
                }
            }
            "*DIVIDER" | "*DELIMITER" => {
                let (field, kind) = if cmd == "*DIVIDER" {
                    (&mut self.divider, "divider")
                } else {
                    (&mut self.delimiter, "delimiter")
                };
                let c = separator(w.next(), kind)?;
                if w.next().is_some() || field.replace(c).is_some() {
                    return Err(format!("invalid SPEF {kind}").into());
                }
            }
            "*BUS_DELIMITER" => {
                if self.bus.is_some() {
                    return Err("duplicate SPEF bus delimiter".into());
                }
                let mut chars = w.flat_map(str::chars);
                self.bus = match (chars.next(), chars.next(), chars.next()) {
                    (Some(open), Some(close), None) => Some([open, close]),
                    // A single separator (e.g. DATA_3) has no closing character.
                    (Some(open), None, None) => Some([open, open]),
                    _ => return Err("invalid SPEF bus delimiter".into()),
                };
            }
            "*NAME_MAP" => self.section = Section::Names,
            "*D_NET" => {
                if self.inside_net {
                    return Err("invalid *D_NET or missing *END".into());
                }
                self.owner = self
                    .name(w.next().ok_or("missing *D_NET name")?)?
                    .to_ascii_lowercase();
                spef_value(
                    w.next().ok_or("missing *D_NET total capacitance")?,
                    1.,
                    false,
                )?;
                if let Some(attribute) = w.next() {
                    if !attribute.eq_ignore_ascii_case("*V") || w.next().is_none() {
                        return Err("unexpected *D_NET fields".into());
                    }
                }
                net.record_owner(&self.owner, self.divider.unwrap_or('/'));
                self.pin_start = net.pins.len();
                self.resistor_start = net.resistors.len();
                self.net_index += 1;
                self.inside_net = true;
                self.section = Section::Other;
            }
            "*END" => {
                if !self.inside_net {
                    return Err("unexpected *END".into());
                }
                if net.resistors.len() == self.resistor_start && net.pins.len() > self.pin_start {
                    let owner = net.id(&self.owner)?;
                    for pin in &net.pins[self.pin_start..] {
                        net.aliases.insert(pin.node, owner);
                    }
                }
                self.inside_net = false;
                self.section = Section::Other;
            }
            "*CAP" | "*RES" if !self.inside_net => return Err("RC section outside *D_NET".into()),
            "*CAP" => self.section = Section::Cap,
            "*RES" => self.section = Section::Res,
            "*CONN" if !self.inside_net => return Err("*CONN outside *D_NET".into()),
            "*CONN" => self.section = Section::Conn,
            "*PORTS" => self.section = Section::Ports,
            "*DEFINE" | "*POWER_NETS" | "*GROUND_NETS" => {
                self.section = Section::Metadata;
                self.metadata(w)?;
            }
            "*I" | "*P" if self.section == Section::Conn => {
                let raw_pin = w.next().ok_or("missing SPEF pin")?;
                let (name, split) = self.expand(raw_pin)?;
                let node = net.id(&name)?;
                net.ports.insert(node);
                if cmd == "*I" {
                    let divider = self.divider.unwrap_or('/');
                    let delimiter = self.delimiter.unwrap_or(':');
                    let (instance, terminal) = split
                        .and_then(|i| Some((&name[..i], name[i..].strip_prefix(delimiter)?)))
                        .filter(|(path, pin)| {
                            !pin.is_empty() && path.split(divider).all(|part| !part.is_empty())
                        })
                        .ok_or("expected SPEF instance:pin")?;
                    net.add_pin(pins::Pin {
                        node,
                        instance: instance.to_ascii_lowercase(),
                        terminal: terminal.to_ascii_lowercase(),
                        net: self.owner.clone(),
                    });
                    if !self.instance_pins.insert(node) {
                        return Err(format!("duplicate SPEF instance pin {raw_pin}").into());
                    }
                }
                spef_direction(w.next())?;
            }
            "*I" | "*P" => return Err(format!("{cmd} outside SPEF *CONN").into()),
            "*N" if self.section == Section::Conn => {
                self.name(w.next().ok_or("missing SPEF coordinate node")?)?;
            }
            _ if self.section == Section::Ports
                && (!cmd.starts_with('*')
                    || cmd.as_bytes().get(1).is_some_and(u8::is_ascii_digit)) =>
            {
                let id = net.id(&self.name(raw)?)?;
                spef_direction(w.next())?;
                net.ports.insert(id);
            }
            _ if self.section == Section::Names
                && cmd
                    .strip_prefix('*')
                    .is_some_and(|s| s.parse::<u64>().is_ok()) =>
            {
                let raw = w.next().ok_or("missing mapped name")?;
                if w.next().is_some() {
                    return Err(format!("unexpected SPEF name fields for {cmd}").into());
                }
                let (name, pin) = self.expand(raw)?;
                net.name_bytes = net.name_bytes.saturating_add(name.len());
                if self
                    .names
                    .insert(cmd.into(), (name.into_owned(), pin))
                    .is_some()
                {
                    return Err(format!("duplicate SPEF name {cmd}").into());
                }
            }
            _ if matches!(self.section, Section::Cap | Section::Res) && !cmd.starts_with('*') => {
                let r = self.section == Section::Res;
                cmd.parse::<u64>().map_err(|_| "invalid SPEF RC index")?;
                let p = self.name(w.next().ok_or("missing RC node")?)?;
                let second = w.next().ok_or("missing RC value")?;
                let last = w.next();
                let coupled = !r && last.is_some();
                let (n, v) = match last {
                    Some(v) => (self.name(second)?, v),
                    None if !r => ("0".into(), second),
                    _ => return Err("missing resistance".into()),
                };
                if w.next().is_some() {
                    return Err("unexpected SPEF RC fields".into());
                }
                let scale = (if r { self.r } else { self.c }).ok_or("missing SPEF RC unit")?;
                let value = spef_value(v, scale, r)?;
                let (p, n) = (net.id(&p)?, net.id(&n)?);
                if coupled {
                    let key = (p.min(n), p.max(n), value.to_bits());
                    let (owner, remaining) =
                        self.couplings.entry(key).or_insert((self.net_index, 0));
                    if *owner != self.net_index && *remaining > 0 {
                        *remaining -= 1;
                        return Ok(());
                    }
                    *owner = self.net_index;
                    *remaining += 1;
                }
                net.add(r, p, n, value)?;
            }
            _ if self.section == Section::Metadata
                && (!raw.starts_with('*')
                    || raw.as_bytes().get(1).is_some_and(u8::is_ascii_digit)) =>
            {
                self.metadata(std::iter::once(raw).chain(w))?;
            }
            "*SPEF" | "*DESIGN" | "*DATE" | "*VENDOR" | "*PROGRAM" | "*VERSION"
            | "*DESIGN_FLOW" | "*T_UNIT" | "*L_UNIT"
                if self.section == Section::Header => {}
            _ => return Err(format!("unexpected or unsupported SPEF record {raw}").into()),
        }
        Ok(())
    }

    // Metadata may follow either *NAME_MAP or *PORTS and can span lines.
    // Resolve references without allocating ports or grounding supply nets.
    fn metadata<'a>(&self, fields: impl Iterator<Item = &'a str>) -> Result<()> {
        let mut quoted = false;
        for field in fields {
            if quoted {
                quoted = !field.ends_with('"');
            } else if let Some(text) = field.strip_prefix('"') {
                quoted = !text.ends_with('"');
            } else {
                self.name(field)?;
            }
        }
        if quoted {
            return Err("unterminated quoted SPEF metadata".into());
        }
        Ok(())
    }
}
pub fn run(args: Vec<String>) -> Result<()> {
    reduction::run(args)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufWriter, Write};

    #[test]
    fn spef_ports_escape_once_and_leave_unbound_nodes_qualified() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("ports.spef");
        std::fs::write(
            &path,
            "*R_UNIT 1 OHM
*PORTS
tap.v I
tap%2ev O
*D_NET tap.v 0
*RES
1 tap.v x1.mid 10
2 x1.mid tap%2ev 20
*END",
        )?;
        let net = Network::load(&path)?;
        assert_eq!(
            net.resistances().collect::<Vec<_>>(),
            [("tap%2ev", "x1.mid", 10.), ("x1.mid", "tap%252ev", 20.)]
        );
        Ok(())
    }

    #[test]
    fn compact_pin_records_end_before_trailing_comments() -> Result<()> {
        let mut net = Network::default();
        let mut owner = None;
        for record in [
            "*|NET n 0",
            "*|P(n(2)) // external",
            "*|i(tap R1 P) // device (output)",
        ] {
            dspf(record, &mut owner, &mut net)?;
        }
        assert_eq!(
            net.ports,
            BTreeSet::from([net.names["n(2)"], net.names["tap"]])
        );
        assert_eq!(net.pins[0].terminal, "p");
        Ok(())
    }

    #[test]
    #[ignore = "million-element release load benchmark"]
    fn million_rc_records() {
        let temp = crate::Scratch::new().unwrap();
        for ext in ["spef", "dspf"] {
            let path = temp.0.join(format!("million.{ext}"));
            let mut w = BufWriter::new(File::create(&path).unwrap());
            let n = 500_000;
            if ext == "spef" {
                writeln!(w,"*SPEF \"IEEE 1481-1998\"\n*C_UNIT 1 FF\n*R_UNIT 1 OHM\n*NAME_MAP\n*1 metal\n*D_NET *1 {n}\n*CAP").unwrap();
                for i in 0..n {
                    writeln!(w, "{} *1:{i} 1", i + 1).unwrap();
                }
                writeln!(w, "*RES").unwrap();
                for i in 0..n {
                    writeln!(w, "{} *1:{i} *1:{} 10", i + 1, i + 1).unwrap();
                }
                writeln!(w, "*END").unwrap();
            } else {
                for i in 0..n {
                    writeln!(w, "R{i} n{i} n{} 10\nC{i} n{i} 0 1f", i + 1).unwrap();
                }
            }
            w.flush().unwrap();
            let start = std::time::Instant::now();
            let network = Network::load(&path).unwrap();
            let elapsed = start.elapsed();
            assert_eq!(network.capacitors.len(), n);
            assert_eq!(network.resistors.len(), n);
            assert_eq!(network.names.len(), n + 2);
            eprintln!("{ext}: {elapsed:?}");
            assert!(elapsed <= std::time::Duration::from_secs(30));
        }
    }
}
