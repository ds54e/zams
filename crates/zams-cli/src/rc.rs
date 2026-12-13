//! Streaming RC-only DSPF and IEEE SPEF import. Node names are interned
//! once, including expanded SPEF name-map references.
#[cfg(test)]
mod pex;
mod pins;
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
    formal_ports: Option<Vec<u32>>,
    formal_ground: Option<u32>,
    aliases: HashMap<u32, u32>,
    name_bytes: usize,
    pins: Vec<pins::Pin>,
    escaped_pins: HashMap<u32, String>,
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
    fn dspf_node(&mut self, name: &str, ground: &str, reduction: bool) -> Result<u32> {
        if reduction {
            // A later formal or ground declaration can make this a local return.
            self.intern(name)
        } else if name.eq_ignore_ascii_case(ground) {
            self.id("0")
        } else {
            self.id(name)
        }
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
    fn ordered_names(&self) -> Vec<&str> {
        let mut names = vec![""; self.names.len()];
        for (name, &id) in &self.names {
            names[id as usize] = name;
        }
        names
    }
    // Only bound terminals are literal SPICE components. Other extraction
    // nodes may already be qualified paths into the host circuit.
    fn circuit_names(&self) -> Vec<&str> {
        let mut names = self.ordered_names();
        for (&id, name) in &self.escaped_pins {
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
        self.write_branches(out, &self.ordered_names())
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
        if !value.is_finite() || value < 0. || (r && value == 0.) {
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
        net.map_pin_names()?;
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
        let mut ground = "0".to_owned();
        let mut count = 0u64;
        let mut dspf_net = None;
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
                        + spef_state.names.len()
                        > zams_solve::ticer::MAX_RECORDS)
            {
                return Err("TICER extraction exceeds graph memory budget".into());
            }
            count += 1;
            let s = line.trim();
            if s.starts_with("*SPEF ") {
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
                dspf(s, &mut ground, &mut dspf_net, &mut net, reduction)
            };
            parsed.map_err(|e| format!("{}:{count}: {e}", path.display()))?;
        }
        if spef && spef_state.inside_net {
            return Err(format!("{}: missing *END", path.display()).into());
        }
        if net.capacitors.is_empty() && net.resistors.is_empty() && formals.is_empty() {
            return Err(format!("{}: no RC records", path.display()).into());
        }
        let mut ordered = Vec::with_capacity(formals.len());
        for name in formals {
            let id = net.dspf_node(&name, &ground, reduction)?;
            if reduction && ground != "0" && name.eq_ignore_ascii_case(&ground) {
                net.formal_ground = Some(id);
            }
            net.ports.insert(id);
            ordered.push(id);
        }
        net.formal_ports = subckt_seen.then_some(ordered);
        // During reduction the entire header (including continuations) decides
        // whether the declared return is a local port or a global reference.
        if reduction && !spef {
            let ground = ground.to_ascii_lowercase();
            for name in [ground.as_str(), "gnd"] {
                if let Some(&id) = net.names.get(name) {
                    if name != "0" && Some(id) != net.formal_ground {
                        let zero = net.id("0")?;
                        net.aliases.insert(id, zero);
                    }
                }
            }
        }
        net.resolve_aliases(spef);
        Ok(net)
    }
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

fn dspf(
    s: &str,
    ground: &mut String,
    owner: &mut Option<String>,
    net: &mut Network,
    reduction: bool,
) -> Result<()> {
    let mut w = s.split_whitespace();
    let Some(cmd) = w.next() else { return Ok(()) };
    if cmd.eq_ignore_ascii_case("*|GROUND_NET") {
        *ground = w.next().ok_or("missing ground name")?.into();
        return Ok(());
    }
    if cmd.eq_ignore_ascii_case("*|NET") {
        *owner = Some(
            w.next()
                .ok_or("missing DSPF net name")?
                .to_ascii_lowercase(),
        );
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
        let id = net.dspf_node(name, ground, reduction)?;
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
    let p = net.dspf_node(p, ground, reduction)?;
    let n = net.dspf_node(n, ground, reduction)?;
    net.add(r, p, n, x)
}
#[derive(Default, PartialEq)]
enum Section {
    #[default]
    Header,
    Names,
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
    delimiter: Option<char>,
    net_index: u64,
    pin_start: usize,
    resistor_start: usize,
    // SPEF can list a coupling in both incident nets. Counts preserve
    // multiple equal-valued physical capacitors within a single net.
    couplings: HashMap<(u32, u32, u64), (u64, usize)>,
    section: Section,
    names: HashMap<String, String>,
    r: Option<f64>,
    c: Option<f64>,
}
impl Spef {
    fn name<'a>(&'a self, s: &'a str) -> Result<std::borrow::Cow<'a, str>> {
        if !s.starts_with('*') {
            return Ok(s.into());
        }
        let n = 1 + s[1..].bytes().take_while(u8::is_ascii_digit).count();
        let name = self
            .names
            .get(&s[..n])
            .ok_or_else(|| format!("undefined SPEF name {}", &s[..n]))?;
        if n == s.len() {
            Ok(name.as_str().into())
        } else {
            Ok(format!("{name}{}", &s[n..]).into())
        }
    }
    fn card(&mut self, s: &str, net: &mut Network) -> Result<()> {
        let mut w = s.split("//").next().unwrap().split_whitespace();
        let Some(cmd) = w.next() else { return Ok(()) };
        match cmd {
            "*R_UNIT" | "*C_UNIT" => {
                let scale = scalar(w.next().ok_or("missing unit scale")?)?;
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
                if scale <= 0. {
                    return Err("invalid SPEF unit scale".into());
                }
                if cmd == "*R_UNIT" {
                    self.r = Some(scale * k)
                } else {
                    self.c = Some(scale * k)
                }
            }
            "*DELIMITER" => {
                let mut chars = w.next().ok_or("missing SPEF delimiter")?.chars();
                self.delimiter = chars.next();
                if chars.next().is_some() {
                    return Err("invalid SPEF delimiter".into());
                }
            }
            "*NAME_MAP" => self.section = Section::Names,
            "*D_NET" => {
                if self.inside_net {
                    return Err("invalid *D_NET or missing *END".into());
                }
                self.owner = self
                    .name(w.next().ok_or("missing *D_NET name")?)?
                    .to_ascii_lowercase();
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
            "*CONN" if self.inside_net => self.section = Section::Conn,
            "*PORTS" => self.section = Section::Ports,
            "*I" | "*P" if self.section == Section::Conn => {
                let name = self.name(w.next().ok_or("missing SPEF pin")?)?;
                let node = net.id(&name)?;
                net.ports.insert(node);
                if cmd == "*I" {
                    let (instance, terminal) = name
                        .rsplit_once(self.delimiter.unwrap_or(':'))
                        .ok_or("expected SPEF instance:pin")?;
                    net.add_pin(pins::Pin {
                        node,
                        instance: instance.to_ascii_lowercase(),
                        terminal: terminal.to_ascii_lowercase(),
                        net: self.owner.clone(),
                    });
                }
            }
            _ if self.section == Section::Ports
                && (!cmd.starts_with('*')
                    || cmd.as_bytes().get(1).is_some_and(u8::is_ascii_digit)) =>
            {
                let id = net.id(&self.name(cmd)?)?;
                net.ports.insert(id);
            }
            _ if self.section == Section::Names
                && cmd
                    .strip_prefix('*')
                    .is_some_and(|s| s.parse::<u64>().is_ok()) =>
            {
                self.names
                    .insert(cmd.into(), w.next().ok_or("missing mapped name")?.into());
            }
            _ if matches!(self.section, Section::Cap | Section::Res) => {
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
                // For SPEF min:typ:max values import the nominal (typical) corner.
                let mut corners = v.split(':');
                let first = corners.next().unwrap();
                let nominal = match (corners.next(), corners.next(), corners.next()) {
                    (None, None, None) => first,
                    (Some(typ), Some(max), None) => {
                        scalar(first)?;
                        scalar(max)?;
                        typ
                    }
                    _ => return Err("invalid SPEF min:typ:max value".into()),
                };
                let value = scalar(nominal)? * scale;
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
            _ => (),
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
    fn compact_pin_records_end_before_trailing_comments() -> Result<()> {
        let mut net = Network::default();
        let mut ground = String::from("0");
        let mut owner = None;
        for record in [
            "*|NET n 0",
            "*|P(n(2)) // external",
            "*|i(tap R1 P) // device (output)",
        ] {
            dspf(record, &mut ground, &mut owner, &mut net, false)?;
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
            assert!(elapsed <= std::time::Duration::from_secs(10));
        }
    }
}
