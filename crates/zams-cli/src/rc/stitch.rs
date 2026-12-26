//! Checked DSPF ownership and extraction transforms.
use super::{find, Network};
use crate::{
    outcome::{self, CodedError},
    Exit, Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

fn error(
    path: &Path,
    line: usize,
    number: usize,
    object: &str,
    message: impl ToString,
) -> Box<dyn std::error::Error> {
    let (code, hint) = match number {
        1 => (
            "STITCH-001",
            "Select one unconditional cell or instance path.",
        ),
        2 => ("STITCH-002", "Match the schematic port names and order."),
        3 => ("STITCH-003", "Select a single device and extraction owner."),
        4 => (
            "STITCH-004",
            "Match schematic devices or explicitly list extraction dummies in allow_extra=.",
        ),
        5 => (
            "STITCH-005",
            "Check device values, model, geometry, LDE and units.",
        ),
        6 => ("STITCH-006", "Check *|I records and terminal connectivity."),
        7 => ("STITCH-007", "Use a single flat supported DSPF cell."),
        8 => (
            "STITCH-008",
            "Remove --collapse-shorts to preserve individual wire segments.",
        ),
        _ => unreachable!(),
    };
    Box::new(CodedError {
        exit: Exit::Input,
        code,
        file: path.display().to_string(),
        line,
        object: object.into(),
        hint,
        message: message.to_string(),
    })
}

impl Network {
    pub(crate) fn owner(&self, index: usize) -> Option<&str> {
        self.resistor_owners[..self
            .resistor_owners
            .partition_point(|(start, _)| *start <= index)]
            .last()
            .map(|(_, n)| n.as_str())
    }
    pub(crate) fn prepare_import(
        &mut self,
        path: &Path,
        flags: &BTreeMap<String, String>,
        cards: &Cards,
    ) -> Result<()> {
        let warn = |code: &str, message: &str| {
            let text = format!("{}: {message}", path.display());
            if outcome::json() {
                outcome::report().diagnostic(code, "warning", &text);
            } else {
                eprintln!("warning: {text}");
            }
        };
        if self.ignored_devices {
            warn(
                "STITCH-005",
                "--parasitics ignores DSPF Instance Section device geometry; use .dspf_include for device ownership",
            );
        }
        if !path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("spef"))
        {
            let pins: BTreeSet<_> = self.pins.iter().map(|p| p.node).collect();
            if self.names.iter().any(|(s, id)| {
                !pins.contains(&id)
                    && s.rsplit_once(':').is_some_and(|(dev, t)| {
                        dev.starts_with(['m', 'x', 'q', 'd', 'r', 'c'])
                            && matches!(t, "d" | "s" | "g" | "b" | "p" | "n" | "c" | "e")
                    })
            }) {
                warn(
                    "STITCH-006",
                    "possible omitted *|I record for a DSPF terminal; partial extraction may detach a device",
                );
            }
        }
        if flags.contains_key("--collapse-shorts") {
            if self.wires.is_some() || flags.contains_key("--spef") || cards.sens_rc.is_some() {
                return Err(error(
                    path,
                    1,
                    8,
                    "--collapse-shorts",
                    "wire provenance requires original resistors",
                ));
            }
            // Host terminals, including an independently driven return, may
            // also appear as ordinary unannotated DSPF endpoints.
            for line in &cards.lines {
                for (text, _) in cards.stream_line(line) {
                    for token in text.split_whitespace().skip(1) {
                        if let Some(&node) = self.names.get(&token.to_ascii_lowercase()) {
                            self.ports.insert(node);
                        }
                    }
                }
            }
            self.collapse();
        }
        Ok(())
    }
    fn collapse(&mut self) {
        const LIMIT: f64 = 1e-6;
        // Charge even disjoint contractions to the original component. Otherwise
        // alternating links in a long chain could bypass the resistance budget.
        let mut component = self.resistor_roots(&self.boundary_shorts);
        let mut spent = vec![0.; component.len()];
        let mut parent: Vec<_> = (0..component.len() as u32).collect();
        let mut fixed = self.ports.clone();
        fixed.extend(self.boundary_shorts.iter().flat_map(|&(p, n)| [p, n]));
        for (name, id) in self.names.iter() {
            if name == "0"
                || self.defined.0.contains_key(name)
                || !name.contains(':') && self.defined.0.is_empty()
            {
                fixed.insert(id);
            }
        }
        let mut count = 0;
        let mut max: f64 = 0.;
        for &(p, n, r) in &self.resistors {
            if r >= LIMIT {
                continue;
            }
            let id = find(&mut component, p) as usize;
            let (mut a, mut b) = (find(&mut parent, p), find(&mut parent, n));
            if a == b || spent[id] + r > LIMIT || fixed.contains(&a) && fixed.contains(&b) {
                continue;
            }
            if fixed.contains(&b) {
                std::mem::swap(&mut a, &mut b);
            }
            parent[b as usize] = a;
            spent[id] += r;
            max = max.max(spent[id]);
            count += 1;
        }
        let mut owners = Vec::new();
        let mut kept = Vec::new();
        for (i, &(p, n, r)) in self.resistors.iter().enumerate() {
            let (a, b) = (find(&mut parent, p), find(&mut parent, n));
            if a != b || p == n {
                if let Some(name) = self.owner(i) {
                    if owners.last().is_none_or(|(_, s)| s != name) {
                        owners.push((kept.len(), name.to_string()));
                    }
                }
                kept.push((a, b, r));
            }
        }
        self.resistors = kept;
        self.resistor_owners = owners;
        for (p, n, _) in &mut self.capacitors {
            *p = find(&mut parent, *p);
            *n = find(&mut parent, *n);
        }
        self.capacitors.retain(|(p, n, _)| p != n);
        outcome::field("collapsed_count", count.to_string());
        outcome::field("max_component_ohm", max.to_string());
        if !outcome::json() {
            eprintln!("collapsed_count={count} max_component_ohm={max}");
        }
    }
}

use crate::{
    cards::{split, Cards},
    expr::scalar,
    front::{header, ReferenceHierarchy},
};
use std::path::PathBuf;
use zams_solve::{SourceLine, SpiceLine};

#[derive(Default, Clone)]
pub(crate) struct Origins {
    pub masters: BTreeMap<String, String>,
    pub wires: BTreeMap<String, Vec<(usize, String)>>,
}
#[derive(Default, Clone)]
pub(crate) struct Request {
    path: PathBuf,
    cell: Option<String>,
    inst: Option<String>,
    extras: BTreeSet<String>,
}
impl Request {
    pub(crate) fn card(
        args: &str,
        dir: &Path,
        source: SourceLine,
        conditional: bool,
    ) -> Result<Self> {
        let bad = |code, msg: &str| error(&source.file, source.line, code, ".dspf_include", msg);
        if conditional {
            return Err(bad(1, "conditional or nested stitch"));
        }
        let (file, args) =
            crate::cards::include_file(args, true).map_err(|_| bad(7, "invalid DSPF path"))?;
        let mut req = Self {
            path: crate::cards::deck_path(dir, file),
            ..Self::default()
        };
        for arg in args.split_whitespace() {
            if arg.starts_with('*') {
                break;
            }
            let (key, value) = arg
                .split_once('=')
                .filter(|(_, v)| !v.is_empty())
                .ok_or_else(|| bad(7, "invalid stitch option"))?;
            let value = value.to_ascii_lowercase();
            match key.to_ascii_lowercase().as_str() {
                "cell" if req.cell.is_none() => req.cell = Some(value),
                "inst" if req.inst.is_none() => req.inst = Some(value),
                "allow_extra" if req.extras.is_empty() => {
                    req.extras.extend(value.split(',').map(String::from))
                }
                _ => return Err(bad(7, "unknown or repeated stitch option")),
            }
        }
        Ok(req)
    }
}
struct Cell {
    name: String,
    ports: Vec<String>,
    line: usize,
    devices: Vec<SpiceLine>,
    rc: Network,
}
fn device_card(text: &str) -> bool {
    text.as_bytes()
        .first()
        .is_some_and(|c| b"mxdqrlcivj".contains(&c.to_ascii_lowercase()))
}

fn parse_cell(path: &Path) -> Result<Cell> {
    let text =
        crate::source_text::read_regular_string(path).map_err(|e| error(path, 1, 7, "DSPF", e))?;
    let mut cell = Cell {
        name: String::new(),
        ports: vec![],
        line: 1,
        devices: vec![],
        rc: Network::default(),
    };
    let mut state = super::DspfState::default();
    let mut instances = false;
    let mut ended = false;
    let mut lines: Vec<(usize, String)> = Vec::new();
    for (i, s) in text.lines().enumerate() {
        let s = s.trim();
        if s.is_empty() {
            continue;
        }
        if let Some(tail) = s.strip_prefix('+') {
            let (_, line) = lines
                .last_mut()
                .ok_or_else(|| error(path, i + 1, 7, "+", "unexpected continuation"))?;
            line.push(' ');
            line.push_str(tail);
        } else if !s.starts_with('*') || s.starts_with("*|") || super::dspf_instance_header(s) {
            lines.push((i + 1, s.into()));
        }
    }
    for (line, text) in lines {
        let (cmd, args) = split(&text);
        let bad = |msg: &str| error(path, line, 7, cmd, msg);
        if super::dspf_instance_header(&text) {
            if instances || ended || cell.name.is_empty() {
                return Err(bad("misplaced Instance Section"));
            }
            instances = true;
            continue;
        }
        let tag = cmd.split('(').next().unwrap().to_ascii_lowercase();
        match tag.as_str() {
            "*|dspf" | "*|design" | "*|date" | "*|vendor" | "*|program" | "*|version"
            | "*|busbit" | "*|bus_delimiter" => (),
            "*|delimiter" if args.trim() == ":" => (),
            "*|divider" if matches!(args.trim(), "/" | ".") => (),
            ".subckt" if cell.name.is_empty() && !ended => {
                let (name, ports) = split(args);
                cell.name = name.to_ascii_lowercase();
                cell.line = line;
                cell.ports = ports
                    .split_whitespace()
                    .map(str::to_ascii_lowercase)
                    .collect();
                for port in &cell.ports {
                    let id = cell.rc.intern(port)?;
                    cell.rc.ports.insert(id);
                }
            }
            ".ends"
                if !ended
                    && !cell.name.is_empty()
                    && (args.is_empty() || args.eq_ignore_ascii_case(&cell.name)) =>
            {
                ended = true
            }
            ".end" if ended => (),
            "*|ground_net" => super::dspf(&text, &mut state, &mut cell.rc, line as u64)
                .map_err(|e| bad(&e.to_string()))?,
            "*|s" if state.owner.is_some() && !instances && !ended => (),
            "*|net" | "*|p" | "*|i" if !instances && !ended && !cell.name.is_empty() => {
                super::dspf(&text, &mut state, &mut cell.rc, line as u64)
                    .map_err(|e| error(path, line, if tag == "*|i" { 6 } else { 7 }, cmd, e))?;
            }
            _ if ended || cell.name.is_empty() => return Err(bad("record outside DSPF cell")),
            _ if instances && device_card(cmd) => {
                cell.devices.push(SpiceLine {
                    text,
                    source: Some(SourceLine {
                        file: path.into(),
                        line,
                    }),
                });
            }
            _ if !instances && tag.starts_with(['r', 'c']) && state.owner.is_some() => {
                let record = text.split(['$', ';']).next().unwrap();
                super::dspf(record, &mut state, &mut cell.rc, line as u64)
                    .map_err(|e| bad(&e.to_string()))?;
            }
            _ => return Err(bad("unsupported DSPF record or delimiter")),
        }
    }
    if !ended {
        return Err(error(
            path,
            cell.line,
            7,
            "DSPF",
            "expected one complete .SUBCKT",
        ));
    }
    Ok(cell)
}

impl Cell {
    fn bind_ground(
        &mut self,
        cards: &Cards,
        globals: &BTreeSet<String>,
        source: Option<&str>,
    ) -> Result<()> {
        // Formals bind to each instance's actual node. Only a declared global
        // can see a host drive by name, and cell taps never move host pins.
        if let Some(ground) = &self.rc.dspf_ground {
            if self.ports.contains(ground)
                || (globals.contains(ground) && Network::driven_return(ground, cards, source, &[])?)
            {
                self.rc.dspf_ground = None;
            }
        }
        // Resolve ordinary SPICE aliases even when the named return is retained.
        self.rc.resolve_ground(false)
    }
}

struct Device {
    name: String,
    values: Vec<String>,
    nodes: Vec<String>,
    params: BTreeMap<String, String>,
    line: usize,
}
fn device(path: &Path, line: &SpiceLine) -> Result<Device> {
    let (name, args) = split(&line.text);
    let at = line.source.as_ref().map_or(1, |s| s.line);
    let (mut nodes, params) =
        crate::front::checked_header(args).map_err(|e| error(path, at, 5, name, e))?;
    // Sources may have a DC bias, AC magnitude/phase and a waveform.
    // Keep the entire positional tail separate from electrical terminals.
    let count = match name.as_bytes()[0].to_ascii_lowercase() {
        b'r' | b'c' | b'l' | b'i' | b'v' | b'd' => 2,
        b'j' => 3,
        b'q' if nodes.len() == 6 => 4,
        b'q' if nodes.len() == 5 && scalar(&nodes[4]).is_ok() => 3,
        _ => nodes.len().saturating_sub(1),
    };
    if count == 0 || nodes.len() < count || (nodes.len() == count && params.is_empty()) {
        return Err(error(
            path,
            at,
            5,
            name,
            "missing terminals, model or value",
        ));
    }
    let values = nodes.split_off(count);
    Ok(Device {
        name: name.to_ascii_lowercase(),
        values,
        nodes,
        params,
        line: at,
    })
}
fn same_value(a: &str, b: &str) -> bool {
    a.eq_ignore_ascii_case(b) || matches!((scalar(a), scalar(b)), (Ok(x), Ok(y)) if x == y)
}

fn finger(name: &str) -> &str {
    name.rsplit_once('@')
        .filter(|(_, suffix)| suffix.parse::<usize>().is_ok())
        .map_or(name, |(base, _)| base)
}
fn geometry(d: &Device, path: &Path) -> Result<(f64, f64)> {
    let bad = |k: &str| {
        error(
            path,
            d.line,
            5,
            &d.name,
            format!("missing or invalid {k} on {}", d.name),
        )
    };
    let value = |k: &str, default: Option<f64>| {
        d.params
            .get(k)
            .map_or(default, |s| scalar(s).ok())
            .filter(|v| v.is_finite() && *v > 0.)
            .ok_or_else(|| bad(k))
    };
    let nf = value("nf", Some(1.))?;
    if nf.fract() != 0. {
        return Err(bad("nf"));
    }
    let width = value("w", None)? * nf * value("m", Some(1.))?;
    if !width.is_finite() || width <= 0. {
        return Err(bad("width"));
    }
    Ok((width, value("l", None)?))
}

fn check_ownership(req: &Request, cell: &Cell, body: &[SpiceLine]) -> Result<()> {
    let path = &req.path;
    let mut host = BTreeMap::new();
    for line in body.iter().filter(|l| !l.text.starts_with('.')) {
        if !device_card(&line.text) {
            return Err(error(
                path,
                cell.line,
                7,
                split(&line.text).0,
                "unsupported schematic device",
            ));
        }
        let d = device(path, line)?;
        if host.insert(d.name.clone(), d).is_some() {
            return Err(error(
                path,
                cell.line,
                4,
                &cell.name,
                "duplicate schematic device",
            ));
        }
    }
    let mut totals = BTreeMap::new();
    let mut names = BTreeSet::new();
    let mut pins = BTreeMap::new();
    let nodes = cell.rc.extraction_names();
    // Metadata alone cannot connect an extracted pin. All taps of a net
    // must reach the same conductive component, including its formal port.
    let mut parent = cell.rc.resistor_roots(&cell.rc.boundary_shorts);
    let mut roots = BTreeMap::new();
    for net in cell.rc.defined.0.keys() {
        if let Some(&node) = cell.rc.names.get(net) {
            roots.insert(net.as_str(), find(&mut parent, node));
        }
    }
    for pin in &cell.rc.pins {
        let root = find(&mut parent, pin.node);
        if *roots.entry(&pin.net).or_insert(root) != root {
            return Err(error(
                path,
                cell.line,
                6,
                &pin.instance,
                "detached *|I terminal",
            ));
        }
        let key = (&pin.instance, &pin.terminal);
        if pins.insert(key, pin).is_some() {
            return Err(error(
                path,
                cell.line,
                6,
                &pin.instance,
                "duplicate *|I terminal",
            ));
        }
    }
    let mut components = BTreeSet::new();
    if roots.values().any(|id| !components.insert(*id)) {
        return Err(error(
            path,
            cell.line,
            6,
            &cell.name,
            "multiple named nets in one resistive component",
        ));
    }
    let mut consumed = BTreeSet::new();
    for line in &cell.devices {
        let d = device(path, line)?;
        let fail = |n, msg: &str| error(path, d.line, n, &d.name, msg);
        if !names.insert(d.name.clone()) {
            return Err(fail(4, "duplicate extracted device"));
        }
        let base = if d.name.starts_with(['m', 'x']) {
            finger(&d.name)
        } else {
            &d.name
        };
        let Some(original) = host.get(base) else {
            if req.extras.contains(&d.name) {
                continue;
            }
            return Err(fail(4, "unexpected extracted device"));
        };
        let has_model = d.name.starts_with(['m', 'x', 'd', 'q', 'j']);
        if (has_model && original.values.first() != d.values.first())
            || original.values.len() != d.values.len()
            || !original
                .values
                .iter()
                .zip(&d.values)
                .all(|(a, b)| same_value(a, b))
        {
            return Err(fail(5, "conflicting device model or value"));
        }
        if original.nodes.len() != d.nodes.len() {
            return Err(fail(6, "device terminal count mismatch"));
        }
        let mos = d.name.starts_with('m')
            || d.name.starts_with('x')
                && (d.params.contains_key("w")
                    || original.params.contains_key("w")
                    || d.values
                        .iter()
                        .any(|v| v.contains("fet") || v.contains("mos")));
        if !mos && base != d.name {
            return Err(fail(4, "unexpected non-MOS finger"));
        }
        if !mos
            && (original.params.len() != d.params.len()
                || original
                    .params
                    .iter()
                    .any(|(k, v)| d.params.get(k).is_none_or(|other| !same_value(v, other))))
        {
            return Err(fail(5, "conflicting device parameters"));
        }
        let total = totals.entry(base.to_string()).or_insert(0.);
        if mos {
            let (width, length) = geometry(&d, path)?;
            if length != geometry(original, path)?.1 {
                return Err(fail(5, "conflicting device length"));
            }
            for k in ["sa", "sb", "sd", "nf", "m"] {
                if original.params.contains_key(k) && !d.params.contains_key(k)
                    || d.params
                        .get(k)
                        .is_some_and(|v| scalar(v).ok().is_none_or(|n| !n.is_finite() || n < 0.))
                {
                    return Err(fail(5, &format!("missing or invalid {k}")));
                }
            }
            *total += width;
        }
        for (i, (tap, net)) in d.nodes.iter().zip(&original.nodes).enumerate() {
            let labels: &[&str] = if mos || d.name.starts_with('j') {
                &["d", "g", "s", "b"]
            } else if d.name.starts_with('q') {
                &["c", "b", "e", "s"]
            } else {
                &["p", "n"]
            };
            let terminal = labels.get(i).copied().unwrap_or("");
            let number = (i + 1).to_string();
            let aliases: &[&str] = match (d.name.as_bytes()[0], i) {
                (b'd', 0) => &["a"],
                (b'd', 1) => &["k"],
                (b'r' | b'c' | b'l' | b'i' | b'v', 0) => &["+", "pos"],
                (b'r' | b'c' | b'l' | b'i' | b'v', 1) => &["-", "neg"],
                _ => &[],
            };
            let mut labels = [terminal, &number]
                .into_iter()
                .chain(aliases.iter().copied())
                .filter(|s| !s.is_empty());
            let pin = labels
                .clone()
                .find_map(|t| pins.get(&(&d.name, &t.to_string())).copied());
            if let Some(pin) = pin {
                if nodes[pin.node as usize] != tap || &pin.net != net {
                    return Err(fail(6, "*|I terminal or net conflict"));
                }
                consumed.insert((&pin.instance, &pin.terminal));
            } else if tap != net
                || labels.any(|label| cell.rc.names.contains_key(&format!("{}:{label}", d.name)))
            {
                return Err(fail(6, &format!("missing *|I {}:{terminal}", d.name)));
            }
        }
    }
    for (name, original) in host {
        let total = totals
            .get(&name)
            .ok_or_else(|| error(path, cell.line, 4, &name, "missing extracted device"))?;
        if *total != 0. {
            let expected = geometry(&original, path)?.0;
            if (*total - expected).abs() > 1e-10 * expected {
                return Err(error(path, cell.line, 5, &name, "finger W*NF*M mismatch"));
            }
        }
    }
    for key in pins.keys() {
        if !consumed.contains(key) && !req.extras.contains(key.0) {
            return Err(error(path, cell.line, 6, key.0, "unmatched *|I terminal"));
        }
    }
    Ok(())
}

struct MatchedScope {
    index: usize,
    defs: Vec<(usize, usize)>,
    chain: Vec<(usize, usize)>,
}
fn match_scope(lines: &[SpiceLine], req: &Request, cell: &Cell) -> Result<MatchedScope> {
    let path = &req.path;
    let target = req.cell.as_deref().unwrap_or(&cell.name);
    let bad = || {
        error(
            path,
            cell.line,
            1,
            target,
            "missing, ambiguous or conditional stitch target",
        )
    };
    let mut definitions = vec![(0, lines.len())];
    let mut scope = 0;
    let mut matches = vec![];
    let mut calls = BTreeMap::new();
    for (i, line) in lines.iter().enumerate() {
        let (cmd, args) = split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        match cmd.as_str() {
            ".if" | ".alter" | ".lib" | ".inc" | ".include" => return Err(bad()),
            ".subckt" => {
                if scope != 0 {
                    return Err(bad());
                }
                scope = definitions.len();
                definitions.push((i, lines.len()));
                if crate::front::subckt_name(args).eq_ignore_ascii_case(target) {
                    matches.push(scope);
                }
            }
            ".ends" => {
                definitions[scope].1 = i;
                scope = 0;
            }
            ".option" | ".options" => {
                let compact = args
                    .to_ascii_lowercase()
                    .replace(" =", "=")
                    .replace("= ", "=");
                if compact
                    .split_whitespace()
                    .filter_map(|s| s.strip_prefix("scale="))
                    .any(|s| scalar(s).ok() != Some(1.))
                {
                    return Err(error(
                        path,
                        cell.line,
                        5,
                        target,
                        "ambiguous DSPF units with .option scale",
                    ));
                }
            }
            _ if cmd.starts_with('x') && calls.insert((scope, cmd.clone()), i).is_some() => {
                return Err(bad())
            }
            _ => (),
        }
    }
    let [index] = matches[..] else {
        return Err(bad());
    };
    let mut chain = Vec::new();
    if let Some(inst) = &req.inst {
        let hierarchy = ReferenceHierarchy::new(lines).map_err(|_| bad())?;
        let mut prefix = String::new();
        for part in inst.split('.') {
            let i = *calls.get(&(scope, part.to_string())).ok_or_else(bad)?;
            if !prefix.is_empty() {
                prefix.push('.');
            }
            prefix.push_str(part);
            scope = hierarchy.scope(&prefix).ok_or_else(bad)?;
            chain.push((scope, i));
        }
        if scope != index {
            return Err(bad());
        }
    }
    Ok(MatchedScope {
        index,
        defs: definitions,
        chain,
    })
}

fn retarget(line: &mut SpiceLine, name: &str) -> Result<()> {
    let (cmd, args) = split(&line.text);
    let (mut pos, params) = header(args)?;
    pos.pop().ok_or("missing instance master")?;
    pos.push(name.into());
    line.text = format!("{cmd} {}", pos.join(" "));
    for (k, v) in params {
        line.text.push_str(&format!(" {k}={v}"));
    }
    Ok(())
}

pub(crate) fn substitute(cards: &mut Cards, flags: &BTreeMap<String, String>) -> Result<()> {
    let mut requests = std::mem::take(&mut cards.stitches);
    if let Some(file) = flags.get("--dspf") {
        requests.push(Request {
            path: file.into(),
            ..Request::default()
        });
    }
    if requests.is_empty() {
        if flags.contains_key("--collapse-shorts") && !flags.contains_key("--parasitics") {
            return Err(outcome::input("--collapse-shorts requires an extraction"));
        }
        return Ok(());
    }
    cards.materialize_runs();
    let globals = crate::front::global_nodes(&cards.lines);
    let mut seen: Vec<(String, Option<String>)> = Vec::new();
    for (serial, req) in requests.iter().enumerate() {
        let path = &req.path;
        if flags.contains_key("--parasitics") {
            return Err(error(
                path,
                1,
                3,
                "--parasitics",
                "overlapping DSPF and deck ownership",
            ));
        }
        let mut cell = parse_cell(path)?;
        let lines = &cards.lines;
        let name = req.cell.as_ref().unwrap_or(&cell.name);
        if seen.iter().any(|(n, p)| match (p, &req.inst) {
            (Some(a), Some(b)) => {
                a == b || a.starts_with(&format!("{b}.")) || b.starts_with(&format!("{a}."))
            }
            _ => n == name,
        }) {
            return Err(error(path, cell.line, 3, name, "overlapping stitches"));
        }
        seen.push((name.clone(), req.inst.clone()));
        let MatchedScope { index, defs, chain } = match_scope(lines, req, &cell)?;
        let (start, end) = defs[index];
        let (_, ports) = split(split(&lines[start].text).1);
        let (ports, _) = header(ports)?;
        if ports != cell.ports || ports.iter().collect::<BTreeSet<_>>().len() != ports.len() {
            return Err(error(
                path,
                cell.line,
                2,
                name,
                "DSPF port name, count or order mismatch",
            ));
        }
        let mut owner = name.clone();
        cell.bind_ground(cards, &globals, flags.get("--source").map(String::as_str))
            .map_err(|e| error(path, cell.line, 7, "*|GROUND_NET", e))?;
        let body = &lines[start + 1..end];
        check_ownership(req, &cell, body)?;
        let mut replacement: Vec<_> = body
            .iter()
            .filter(|l| l.text.starts_with('.'))
            .cloned()
            .collect();
        if flags.contains_key("--collapse-shorts") {
            cell.rc.collapse();
        }
        let mut rc = Vec::new();
        cell.rc.write_spice(&mut rc)?;
        replacement.extend(std::str::from_utf8(&rc)?.lines().map(|t| SpiceLine {
            text: t.into(),
            source: Some(SourceLine {
                file: path.as_path().into(),
                line: cell.line,
            }),
        }));
        // Wire indices are local to the replacement, even for two copies of
        // the same master. Only subckt reporting should use the public name.
        replacement.extend(cell.devices);
        let lines = &mut cards.lines;
        if chain.is_empty() {
            lines.splice(start + 1..end, replacement);
        } else {
            // Copy every master on the path so even a shared ancestor stays private.
            let mut child: Option<(usize, String)> = None;
            for (scope, call) in chain.into_iter().rev() {
                let (first, last) = defs[scope];
                let mut copy = lines[first..=last].to_vec();
                let private = format!("__zams_stitch_{serial}_{scope}");
                let (master, args) = split(split(&copy[0].text).1);
                let master = master.to_ascii_lowercase();
                let public = cards
                    .stitched
                    .masters
                    .get(&master)
                    .unwrap_or(&master)
                    .clone();
                cards.stitched.masters.insert(private.clone(), public);
                copy[0].text = format!(".subckt {private} {args}");
                copy.last_mut().unwrap().text = ".ends".into();
                if let Some((i, ref target)) = child {
                    retarget(&mut copy[i - first], target)?;
                } else {
                    owner.clone_from(&private);
                    copy.splice(1..last - first, std::mem::take(&mut replacement));
                }
                lines.extend(copy);
                child = Some((call, private));
            }
            let (i, target) = child.unwrap();
            retarget(&mut lines[i], &target)?;
        }
        cards.stitched.wires.insert(owner, cell.rc.resistor_owners);
        cards.inputs.insert(path.canonicalize()?);
    }
    Ok(())
}
