//! Checked DSPF ownership and extraction transforms.
use super::{find, Network};
use crate::{
    outcome::{self, CodedError},
    Exit, Result,
};
use std::{
    collections::{btree_map::Entry, BTreeMap, BTreeSet},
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
        self.bind_literal_endpoints(cards)?;
        self.bind_partial_taps(path, cards)?;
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
            let canonical = Self::canonical_node(&self.aliases);
            if self.names.iter().any(|(s, id)| {
                !pins.contains(&canonical(id))
                    && s.rsplit_once(self.delimiter()).is_some_and(|(dev, t)| {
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
            self.protect_probes(cards, flags, None);
            self.collapse(cards, flags);
        }
        if flags.contains_key("--erc") {
            // Keep ties between distinct host ports visible to ERC. A SPICE
            // jumper has the same zero drop and a measurable branch current.
            self.resistors
                .extend(self.boundary_shorts.drain(..).map(|(p, n)| (p, n, 0.)));
        }
        Ok(())
    }

    // Imported networks use deck names. A replacement cell owns local
    // names, so a probe of x1.y:2 must keep y:2 in the shared master.
    fn protect_probes(
        &mut self,
        cards: &Cards,
        flags: &BTreeMap<String, String>,
        mut stitched: Option<&mut BTreeSet<String>>,
    ) {
        let import = stitched.is_none();
        let mut protect = |name: &str| {
            let name = crate::cards::lowercase(name);
            if let Some(&node) = self.names.get(name.as_ref()) {
                self.ports.insert(node);
            }
            let Some(paths) = &mut stitched else { return };
            let Some((_, tap)) = name.rsplit_once('.') else {
                return;
            };
            if let Some(&node) = self.names.get(tap) {
                self.ports.insert(node);
                if tap.contains(':') {
                    paths.insert(name.into_owned());
                }
            }
        };
        let mut scan = |args: &str, host: bool| {
            if host {
                args.split_whitespace().for_each(&mut protect);
            }
            // A voltage probe can occur inside a quoted expression.
            // Keep both terminals, including indices such as bus(3).
            for (i, _) in args.match_indices(['v', 'V']) {
                let tail = &args[i..];
                if tail[1..].trim_start().starts_with('(') {
                    let len = crate::expr::identifier_or_probe_len(tail);
                    crate::front::terminal_fields(tail[1..len].trim_start()).for_each(&mut protect);
                }
            }
        };
        for line in &cards.lines {
            for (text, _) in cards.stream_line(line) {
                let args = split(text).1;
                // Imported networks may also share unannotated host terminals.
                scan(args, import);
            }
        }
        if let Some(probes) = flags.get("--probe") {
            scan(probes, false);
        }
    }

    fn collapse(&mut self, cards: &Cards, flags: &BTreeMap<String, String>) {
        const LIMIT: f64 = 1e-6;
        // Shunts are stamped once per named node after elaboration. Keep the
        // original taps if any point could enable one, including expressions
        // whose values are not known until the sweep is bound.
        if flags.contains_key("--cmin")
            || cards.lines.iter().any(|line| {
                let (cmd, args) = split(&line.text);
                (cmd.eq_ignore_ascii_case(".option") || cmd.eq_ignore_ascii_case(".options"))
                    && ["rshunt", "cshunt"].iter().any(|key| {
                        match crate::cards::scalar_option(args, key) {
                            Ok(None) => false,
                            Ok(Some((_, value, _))) => scalar(value).ok().is_none_or(|v| v > 0.),
                            Err(_) => true,
                        }
                    })
            })
        {
            return Self::report_collapse(0, 0.);
        }
        // Charge even disjoint contractions to the original component. Otherwise
        // alternating links in a long chain could bypass the resistance budget.
        let mut component = self.resistor_roots(&self.boundary_shorts);
        let mut spent = vec![0.; component.len()];
        let mut parent: Vec<_> = (0..component.len() as u32).collect();
        let mut fixed = self.ports.clone();
        fixed.extend(self.boundary_shorts.iter().flat_map(|&(p, n)| [p, n]));
        for (name, id) in self.names.iter() {
            // Before elaboration, a host terminal like x1.mid may appear
            // only as mid in the cell definition. Preserve candidate instance
            // paths, but leave extraction taps such as x1.mid:1 eligible.
            let key = self.circuit_aliases.get(&id).map_or(name, String::as_str);
            if name == "0"
                || self.defined.0.contains_key(name)
                || zams_solve::spice_terminal_instance(key)
                    .is_some_and(|head| head.starts_with('x'))
                || !name.contains(self.delimiter()) && self.defined.0.is_empty()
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
        super::retain_branches(
            &mut self.resistors,
            &mut self.resistor_owners,
            None,
            |(p, n, _)| {
                let was_self = p == n;
                *p = find(&mut parent, *p);
                *n = find(&mut parent, *n);
                was_self || p != n
            },
        );
        super::retain_branches(
            &mut self.capacitors,
            &mut self.capacitor_owners,
            None,
            |(p, n, _)| {
                *p = find(&mut parent, *p);
                *n = find(&mut parent, *n);
                p != n
            },
        );
        Self::report_collapse(count, max);
    }

    fn report_collapse(count: usize, max: f64) {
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
    front::{header, subckt_name},
};
use std::path::PathBuf;
use zams_solve::{SourceLine, SpiceLine};

#[derive(Default, Clone)]
pub(crate) struct Origins {
    pub probe_paths: BTreeSet<String>,
    pub masters: BTreeMap<String, String>,
    pub wires: BTreeMap<String, Vec<(usize, String)>>,
    passives: BTreeMap<String, Vec<PassiveCheck>>,
}

#[derive(Clone)]
struct PassiveCheck {
    source: SourceLine,
    name: String,
    expression: String,
    extracted: f64,
}

impl Origins {
    pub(crate) fn has_passive_checks(&self) -> bool {
        !self.passives.is_empty()
    }

    pub(crate) fn check_passives(
        &self,
        master: &str,
        eval: impl Fn(&str) -> Result<f64>,
    ) -> Result<()> {
        if let Some(checks) = self.passives.get(master) {
            for check in checks {
                if eval(&check.expression).ok() != Some(check.extracted) {
                    return Err(error(
                        &check.source.file,
                        check.source.line,
                        5,
                        &check.name,
                        "conflicting device model or value",
                    ));
                }
            }
        }
        Ok(())
    }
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
    let text = crate::source_text::SourceKind::Dspf
        .read(path)
        .map_err(|e| error(path, 1, 7, "DSPF", e))?;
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
    let mut lines = crate::strip_bom(&text)
        .lines()
        .enumerate()
        .filter_map(|(i, s)| {
            let s = s.trim();
            let keep = !s.starts_with('*') || s.starts_with("*|") || super::dspf_instance_header(s);
            (keep && !s.is_empty()).then_some((i + 1, s))
        })
        .peekable();
    while let Some((line, head)) = lines.next() {
        if head.starts_with('+') {
            return Err(error(path, line, 7, "+", "unexpected continuation"));
        }
        // Strip each physical comment before folding the next '+' line.
        let device = instances && device_card(head);
        let rc = !instances && super::dspf_branch(head).is_some();
        let mut comments = zams_solve::SpiceComments::default();
        let mut text = String::new();
        let mut fields = 0;
        let mut part = head;
        loop {
            if device {
                text.push_str(crate::cards::dspf_device_text(part, &mut comments));
            } else if rc {
                // Use the extraction scanner's field boundaries across '+' lines.
                // M$1:d and a//b are names, whereas 50$via ends the card value.
                let mut block = None;
                let record = super::dspf_record(
                    part,
                    &mut block,
                    line as u64,
                    '/',
                    None,
                    Some((line as u64, fields)),
                );
                if block.is_some() {
                    return Err(error(path, line, 7, head, "unterminated RC comment"));
                }
                fields += record.split_whitespace().take(4 - fields).count();
                text.push_str(&record);
            } else {
                text.push_str(part);
            }
            let Some((_, tail)) = lines.next_if(|(_, s)| s.starts_with('+')) else {
                break;
            };
            text.push(' ');
            part = &tail[1..];
        }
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
            "*|dspf"
            | "*|design"
            | "*|date"
            | "*|vendor"
            | "*|program"
            | "*|version"
            | "*|busbit"
            | "*|bus_delimiter"
            | "*|operating_temperature" => (),
            "*|devicefingerdelim" if matches!(args, "@" | "\"@\"") => (),
            "*|delimiter" if matches!(args, ":" | "\":\"") => (),
            "*|divider" if matches!(args, "/" | "." | "\"/\"" | "\".\"") => (),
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
            _ if cell.name.is_empty() && tag.starts_with("*|") => {
                return Err(bad(&format!("unsupported DSPF header {text}")))
            }
            _ if ended || cell.name.is_empty() => return Err(bad("record outside DSPF cell")),
            _ if device => {
                cell.devices.push(SpiceLine {
                    text,
                    source: Some(SourceLine {
                        file: path.into(),
                        line,
                    }),
                });
            }
            _ if rc && state.owner.is_some() => {
                super::dspf(&text, &mut state, &mut cell.rc, line as u64)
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
    state
        .finish_net(&mut cell.rc)
        .map_err(|e| error(path, cell.line, 6, &cell.name, e))?;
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
fn geometry(d: &Device, path: &Path) -> Result<(f64, f64, [f64; 2])> {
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
    let m = value("m", Some(1.))?;
    let width = value("w", None)? * nf * m;
    if !width.is_finite() || width <= 0. {
        return Err(bad("width"));
    }
    Ok((width, value("l", None)?, [nf, m]))
}

fn reconcile_mos(path: &Path, original: &Device, d: &Device, line: &mut SpiceLine) -> Result<f64> {
    let bad = |msg: &str| error(path, d.line, 5, &d.name, msg);
    let (width, length, factors) = geometry(d, path)?;
    let (expected, original_length, original_factors) = geometry(original, path)?;
    if length != original_length {
        return Err(bad("conflicting device length"));
    }
    for k in ["sa", "sb", "sd", "nf", "m"] {
        if original.params.contains_key(k) && !d.params.contains_key(k)
            || d.params
                .get(k)
                .is_some_and(|v| scalar(v).ok().is_none_or(|n| !n.is_finite() || n < 0.))
        {
            return Err(bad(&format!("missing or invalid {k}")));
        }
    }

    // Keep expressions unevaluated so they bind in the original scope on
    // every draw. Copying an inline random call to multiple fingers would
    // turn one sample into independent samples. Likewise we cannot infer
    // per-finger junction geometry or source/drain resistance from a total.
    // Equal total widths can still represent different numbers of devices.
    let split = d.name != original.name
        || factors != original_factors
        || (width - expected).abs() > 1e-10 * expected;
    for (key, value) in &original.params {
        if matches!(key.as_str(), "w" | "l" | "nf" | "m" | "sa" | "sb" | "sd") {
            continue;
        }
        let junction = matches!(key.as_str(), "ad" | "as" | "pd" | "ps");
        if let Some(extracted) = d.params.get(key) {
            if !junction && !same_value(value, extracted) {
                return Err(bad(&format!("conflicting device parameter {key}")));
            }
        } else if split
            && (junction
                || matches!(key.as_str(), "nrd" | "nrs")
                || crate::front::statistical_expression(value))
        {
            return Err(bad(&format!("missing per-finger parameter {key}")));
        } else {
            line.text.push_str(&format!(" {key}={value}"));
        }
    }
    Ok(width)
}

fn check_ownership(
    req: &Request,
    cell: &mut Cell,
    lines: &[SpiceLine],
    matched: &MatchedScope,
) -> Result<Vec<PassiveCheck>> {
    let mut passives = Vec::new();
    let path = &req.path;
    let (start, end) = matched.defs[matched.index];
    let body = &lines[start + 1..end];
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
        let key = (pin.instance.as_str(), pin.terminal.as_str());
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
    let mut formal_ports = BTreeMap::<usize, Vec<String>>::new();
    for line in &mut cell.devices {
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
            // A cell can have different parameter bindings at each call.
            // Defer only a scalar passive expression against a literal.
            match (original.values.as_slice(), d.values.as_slice()) {
                ([expr], [value])
                    if d.name.starts_with(['r', 'c', 'l']) && expr.starts_with(['{', '\'']) =>
                {
                    passives.push(PassiveCheck {
                        source: SourceLine {
                            file: path.as_path().into(),
                            line: d.line,
                        },
                        name: d.name.clone(),
                        expression: expr.clone(),
                        extracted: scalar(value)
                            .map_err(|_| fail(5, "conflicting device model or value"))?,
                    });
                }
                _ => return Err(fail(5, "conflicting device model or value")),
            }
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
            *total += reconcile_mos(path, original, &d, line)?;
        }
        let mut formals: &[String] = &[];
        if d.name.starts_with('x') {
            if let Some(&Some(scope)) = matched.masters.get(&d.values[0]) {
                formals = match formal_ports.entry(scope) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => e.insert(matched.ports(lines, scope)?),
                };
            }
        }
        let labels: &[&[&str]] = if mos {
            &super::pins::MOS_TERMINALS
        } else if d.name.starts_with('j') {
            &[&["d"], &["g"], &["s"], &["b"]]
        } else if d.name.starts_with('q') {
            &[&["c"], &["b"], &["e"], &["s"]]
        } else if d.name.starts_with('d') {
            &[&["p", "a"], &["n", "k"]]
        } else if d.name.starts_with(['r', 'c', 'l', 'i', 'v']) {
            &[&["p", "+", "pos"], &["n", "-", "neg"]]
        } else {
            &[&["p"], &["n"]]
        };
        let mut lumped = Vec::new();
        for (i, (tap, net)) in d.nodes.iter().zip(&original.nodes).enumerate() {
            let number = (i + 1).to_string();
            let terminals = labels.get(i).copied().unwrap_or_default();
            let formal = formals.get(i).map(String::as_str);
            // A formal named "n" or "1" can be at any position. Never
            // consume its tap as a positional alias for another pin.
            let mut labels = formal
                .into_iter()
                .chain(terminals.iter().copied())
                .chain(std::iter::once(number.as_str()))
                .filter(|&s| formal == Some(s) || !formals.iter().any(|f| f == s));
            let pin = labels
                .clone()
                .find_map(|t| pins.get(&(d.name.as_str(), t)).copied());
            if let Some(pin) = pin {
                let node = nodes[pin.node as usize];
                if &pin.net != net {
                    return Err(fail(6, "*|I terminal or net conflict"));
                }
                if node != tap {
                    // A C-only instance can spell the terminal as its tap
                    // instead of the owner used by the folded capacitors.
                    let alias = cell
                        .rc
                        .names
                        .get(tap)
                        .and_then(|id| cell.rc.aliases.get(id));
                    if node != net || alias != Some(&pin.node) {
                        return Err(fail(6, "*|I terminal or net conflict"));
                    }
                    lumped.push((i, node));
                }
                // SPICE binds global ground before X port substitution, so a
                // non-ground tap here would leave its wire disconnected.
                if formal.is_some_and(crate::front::is_spice_ground)
                    && !crate::front::is_spice_ground(tap)
                {
                    return Err(fail(6, "cannot rebind ground formal to a tap"));
                }
                consumed.insert((pin.instance.as_str(), pin.terminal.as_str()));
            } else if tap != net
                || labels.any(|label| cell.rc.names.contains_key(&format!("{}:{label}", d.name)))
            {
                let label = formal
                    .or_else(|| terminals.first().copied())
                    .unwrap_or(&number);
                return Err(fail(6, &format!("missing *|I {}:{label}", d.name)));
            }
        }
        if !lumped.is_empty() {
            // Replace only terminal spans. Keep expressions and model fields
            // verbatim even if they contain the same token.
            let spans: Vec<_> = crate::front::comma_fields(split(&line.text).1)?
                .into_iter()
                .filter(|s| !s.eq_ignore_ascii_case("params:"))
                .flat_map(crate::front::terminal_fields)
                .take(d.nodes.len())
                .map(|s| line.text.substr_range(s).unwrap())
                .collect();
            for (i, node) in lumped.into_iter().rev() {
                line.text.replace_range(spans[i], node);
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
    Ok(passives)
}

struct MatchedScope {
    index: usize,
    defs: Vec<(usize, usize)>,
    masters: BTreeMap<String, Option<usize>>,
    chain: Vec<(usize, usize)>,
}
impl MatchedScope {
    fn ports(&self, lines: &[SpiceLine], scope: usize) -> Result<Vec<String>> {
        let (_, args) = split(&lines[self.defs[scope].0].text);
        Ok(header(&args[subckt_name(args).len()..])?.0)
    }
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
    // Definitions and calls must be unique and unconditional to be used
    // on a selected path. Keep unavailable entries to detect ambiguities.
    let mut masters = BTreeMap::new();
    let mut calls = BTreeMap::new();
    let mut deferred = BTreeSet::new();
    let mut depth = 0usize;
    for (i, line) in lines.iter().enumerate() {
        let (cmd, args) = split(&line.text);
        let cmd = cmd.to_ascii_lowercase();
        match cmd.as_str() {
            // Local includes are expanded when the wrapper is instantiated.
            // Only scopes we rewrite need a fully visible body here.
            ".lib" | ".inc" | ".include" if scope != 0 => {
                deferred.insert(scope);
            }
            ".alter" | ".lib" | ".inc" | ".include" => return Err(bad()),
            ".if" => {
                // Replacement removes the device body, so its branch choices
                // must be unambiguous. Other cells keep their guards intact.
                if scope != 0 && masters.get(target) == Some(&Some(scope)) {
                    return Err(bad());
                }
                depth += 1;
            }
            ".endif" => depth = depth.checked_sub(1).ok_or_else(bad)?,
            ".subckt" => {
                if scope != 0 {
                    return Err(bad());
                }
                scope = definitions.len();
                definitions.push((i, lines.len()));
                masters
                    .entry(subckt_name(args).to_ascii_lowercase())
                    .and_modify(|slot| *slot = None)
                    .or_insert((depth == 0).then_some(scope));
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
            _ if cmd.starts_with('x') => {
                if req.inst.is_none()
                    && depth > 0
                    && header(args).is_ok_and(|(pos, _)| pos.last().is_some_and(|s| s == target))
                {
                    return Err(bad());
                }
                let call = (depth == 0).then_some(i);
                // Different branches can reuse the same local instance name.
                if let Some(previous) = calls.insert((scope, cmd), call) {
                    if previous.is_some() || call.is_some() {
                        return Err(bad());
                    }
                }
            }
            _ => (),
        }
    }
    if scope != 0 || depth != 0 {
        return Err(bad());
    }
    let index = masters.get(target).copied().flatten().ok_or_else(bad)?;
    let mut chain = Vec::new();
    if let Some(inst) = &req.inst {
        for part in inst.split('.') {
            let i = calls
                .get(&(scope, part.to_string()))
                .copied()
                .flatten()
                .ok_or_else(bad)?;
            let (pos, _) = header(split(&lines[i].text).1).map_err(|_| bad())?;
            scope = pos
                .last()
                .and_then(|name| masters.get(name))
                .copied()
                .flatten()
                .ok_or_else(bad)?;
            chain.push((scope, i));
        }
        if scope != index {
            return Err(bad());
        }
    }
    if deferred.contains(&index) || chain.iter().any(|(scope, _)| deferred.contains(scope)) {
        return Err(bad());
    }
    Ok(MatchedScope {
        index,
        defs: definitions,
        masters,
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
        let matched = match_scope(lines, req, &cell)?;
        let (start, end) = matched.defs[matched.index];
        let ports = matched.ports(lines, matched.index)?;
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
        let passives = check_ownership(req, &mut cell, lines, &matched)?;
        let MatchedScope { defs, chain, .. } = matched;
        let mut replacement: Vec<_> = body
            .iter()
            .filter(|l| l.text.starts_with('.'))
            .cloned()
            .collect();
        let mut paths = BTreeSet::new();
        cell.rc.protect_probes(cards, flags, Some(&mut paths));
        cards.stitched.probe_paths.extend(paths);
        if flags.contains_key("--collapse-shorts") {
            cell.rc.collapse(cards, flags);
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
        if !passives.is_empty() {
            cards.stitched.passives.insert(owner.clone(), passives);
        }
        cards.stitched.wires.insert(owner, cell.rc.resistor_owners);
        cards.inputs.insert(zams_api::clean_canonicalize(path)?);
    }
    Ok(())
}
