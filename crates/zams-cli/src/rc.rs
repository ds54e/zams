//! Streaming RC-only DSPF and IEEE SPEF import. Node names are interned
//! once, including expanded SPEF name-map references.
mod budget;
#[cfg(test)]
mod pex;
mod pins;
pub(crate) mod slice;
pub(crate) mod stitch;
pub(crate) use pins::PinBindings;
mod provenance;
mod reduction;
mod rom;
pub(crate) use provenance::{ParasiticProvenance, Selection, WireMap};

use crate::{expr::scalar, Result};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet, HashMap},
    path::Path,
    sync::Arc,
};
use zams_solve::{CircuitBuilder, Node};

// Keep escaped separators out of path splitting and node identity until
// binding to SPICE. A slash can also be a legacy path separator when a
// different divider is declared. Neither marker is legal in the input.
const LITERAL_SLASH: char = '\0';
const LITERAL_DIVIDER: char = '\x01';

fn protected(c: char, divider: char) -> Option<char> {
    match c {
        '/' => Some(LITERAL_SLASH),
        _ if c == divider => Some(LITERAL_DIVIDER),
        _ => None,
    }
}

fn literal(name: &str, divider: char) -> Cow<'_, str> {
    if !name.contains([LITERAL_SLASH, LITERAL_DIVIDER]) {
        return name.into();
    }
    name.chars()
        .map(|c| match c {
            LITERAL_SLASH => '/',
            LITERAL_DIVIDER => divider,
            _ => c,
        })
        .collect::<String>()
        .into()
}

enum Import<'a> {
    Parasitics,
    Island,
    Sensitivity,
    Wire,
    Inspect,
    Rom,
    Sprim(&'a mut Vec<(u32, u32, f64)>),
    Reduce(Option<&'a str>),
}

// Extraction token to the selected host terminal's solver spelling.
type HostReturns<'a> = BTreeMap<&'a str, Cow<'a, str>>;

#[derive(Clone, Copy)]
enum BranchId {
    Short(usize),
    Resistor(usize),
    Capacitor(usize),
}

// Only sensitivity needs to retain device identifiers on large imports.
#[derive(Default)]
struct SensLabels {
    resistors: Vec<(String, usize)>,
    capacitors: Vec<(String, usize)>,
}

impl SensLabels {
    fn push(&mut self, resistor: bool, name: String, line: u64) -> Result<()> {
        let labels = if resistor {
            &mut self.resistors
        } else {
            &mut self.capacitors
        };
        labels.push((name, usize::try_from(line)?));
        Ok(())
    }
}

// SPEF folding removes mirrored couplings and branches bypassed by shorts.
// Keep net boundaries and optional sensitivity labels aligned with live branches.
fn retain_branches<T>(
    branches: &mut Vec<(u32, u32, f64)>,
    owners: &mut [(usize, T)],
    mut labels: Option<&mut Vec<(String, usize)>>,
    mut keep: impl FnMut(&mut (u32, u32, f64)) -> bool,
) {
    let mut owners = owners.iter_mut().peekable();
    let mut index = 0;
    let mut retained = 0;
    branches.retain_mut(|branch| {
        while let Some((start, _)) = owners.next_if(|(start, _)| *start == index) {
            *start = retained;
        }
        let live = keep(branch);
        if live {
            if let Some(labels) = &mut labels {
                labels.swap(index, retained);
            }
            retained += 1;
        }
        index += 1;
        live
    });
    for (start, _) in owners {
        *start = retained;
    }
    if let Some(labels) = labels {
        labels.truncate(retained);
    }
}

pub(crate) struct SensTerminal<'a> {
    pub spice: &'a str,
    pub hierarchical_path: Option<&'a str>,
}

pub(crate) enum SensBranch<'a> {
    Short(&'a str, &'a str),
    Named {
        name: String,
        line: usize,
        p: SensTerminal<'a>,
        n: SensTerminal<'a>,
        value: f64,
    },
}

#[derive(Default)]
struct DefinedNets(HashMap<String, u64>);
impl DefinedNets {
    fn define(&mut self, tag: &str, name: &str, line: u64) -> Result<()> {
        if let Some(first) = self.0.get(name) {
            return Err(format!(
                "duplicate {tag} {name} at line {line}, first defined at line {first}"
            )
            .into());
        }
        self.0.insert(name.to_owned(), line);
        Ok(())
    }
}

// A coupling can involve two independent instance scopes. Their cumulative
// multipliers are known only after elaborating the current sweep point.
#[derive(Clone, Default, PartialEq)]
struct CapScopes(Vec<Arc<str>>);

fn net_scope(name: &str, divider: char) -> Option<Arc<str>> {
    let path = pins::hierarchy_path(name, divider);
    path.rsplit_once('.').map(|(scope, _)| scope.into())
}

impl CapScopes {
    // Drop ancestors, including when a parent multiplier is larger. Compare
    // complete path components so X1 and X10 remain independent.
    fn include(&mut self, scope: &Arc<str>) {
        let encloses = |a: &str, b: &str| {
            b.strip_prefix(a)
                .is_some_and(|tail| tail.is_empty() || tail.starts_with('.'))
        };
        if !self.0.iter().any(|s| encloses(scope, s)) {
            self.0.retain(|s| !encloses(s, scope));
            self.0.push(scope.clone());
            self.0.sort_unstable();
        }
    }

    fn multiplier(&self, multipliers: &BTreeMap<String, f64>) -> Result<f64> {
        let scale = |scope: &str| multipliers.get(scope).copied().unwrap_or(1.);
        let Some((first, rest)) = self.0.split_first() else {
            return Ok(1.);
        };
        let m = scale(first);
        for peer in rest {
            if m != scale(peer) {
                return Err(format!(
                    "ambiguous SPEF coupling between unrelated scopes {first} (m={m}) and {peer} (m={})",
                    scale(peer)
                ).into());
            }
        }
        Ok(m)
    }
}

#[derive(Default)]
pub struct Network {
    defined: DefinedNets,
    island: Option<String>,
    ignored_devices: bool,
    resistor_owners: Vec<(usize, String)>,
    capacitor_owners: Vec<(usize, CapScopes)>,
    labels: Option<SensLabels>,
    pub(crate) wires: Option<WireMap>,
    names: std::sync::Arc<zams_solve::NameArena>,
    // Keep metadata-only *N declarations out of the electrical name arena.
    // Wire imports move sites with live IDs into the provenance index.
    coordinates: HashMap<String, [f64; 2]>,
    ports: BTreeSet<u32>,
    inout_ports: BTreeSet<u32>,
    hierarchical_owners: BTreeSet<String>,
    formal_ports: Option<Vec<u32>>,
    dspf_ground: Option<String>,
    spef_grounds: BTreeSet<String>,
    // Only cases with a different set of host returns need a separate graph.
    pub(crate) alter_returns: BTreeMap<usize, Arc<Network>>,
    pub(crate) alter_sens_rc: Option<Arc<crate::deck::SensRc>>,
    detached: BTreeSet<String>,
    dspf: Option<reduction::Dspf>,
    divider: Option<char>,
    delimiter: Option<char>,
    aliases: HashMap<u32, u32>,
    name_bytes: usize,
    pins: Vec<pins::Pin>,
    // Decoded deck tokens for the few keys containing protected separators.
    literal_names: HashMap<u32, String>,
    circuit_aliases: HashMap<u32, String>,
    pub(crate) flat_ports: Vec<String>,
    boundary_shorts: Vec<(u32, u32)>,
    resistors: Vec<(u32, u32, f64)>,
    capacitors: Vec<(u32, u32, f64)>,
    // Enable identity-based streams only when a noise reduction is installed.
    noise_ticer: bool,
}
fn find(parent: &mut [u32], mut id: u32) -> u32 {
    while parent[id as usize] != id {
        let next = parent[id as usize];
        parent[id as usize] = parent[next as usize];
        id = parent[id as usize];
    }
    id
}

// Keep a spanning forest of ideal ties. Use the bound solver nodes because
// aliases and different extractions can give one terminal several source IDs.
#[derive(Default)]
pub(crate) struct PortTies {
    parent: BTreeMap<Node, Node>,
}

impl PortTies {
    fn root(&mut self, mut node: Node) -> Node {
        while let Some(&next) = self.parent.get(&node) {
            let Some(&grandparent) = self.parent.get(&next) else {
                return next;
            };
            self.parent.insert(node, grandparent);
            node = grandparent;
        }
        node
    }

    pub(crate) fn stamp(&mut self, builder: &mut CircuitBuilder, p: Node, n: Node) {
        let (a, b) = (self.root(p), self.root(n));
        if a != b {
            self.parent.insert(a, b);
            builder.voltage(p, n, zams_solve::Source::Dc(0.));
        }
    }
}

impl Network {
    fn delimiter(&self) -> char {
        self.delimiter.unwrap_or(':')
    }

    pub(crate) fn arena(&self) -> std::sync::Arc<zams_solve::NameArena> {
        self.names.clone()
    }
    fn id(&mut self, name: &str) -> Result<u32> {
        let name = if name.eq_ignore_ascii_case("gnd") {
            "0"
        } else {
            name
        };
        self.intern(name)
    }
    fn intern(&mut self, name: &str) -> Result<u32> {
        // Most mixed-case endpoints are short and have already been interned.
        // ASCII folding preserves UTF-8, including non-ASCII path components.
        let mut lower;
        let name = if name.bytes().any(|b| b.is_ascii_uppercase()) {
            lower = [0u8; 128];
            if let Some(buf) = lower.get_mut(..name.len()) {
                buf.copy_from_slice(name.as_bytes());
                buf.make_ascii_lowercase();
                Cow::Borrowed(std::str::from_utf8(buf)?)
            } else {
                Cow::Owned(name.to_ascii_lowercase())
            }
        } else {
            Cow::Borrowed(name)
        };
        if let Some(&i) = self.names.get(name.as_ref()) {
            return Ok(i);
        }
        let id = std::sync::Arc::make_mut(&mut self.names).intern(&name)?;
        self.name_bytes = self.name_bytes.saturating_add(name.len());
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
            && name.contains([divider, '/'])
            && self.hierarchical_owners.insert(name.into())
        {
            self.name_bytes = self.name_bytes.saturating_add(name.len());
        }
    }
    fn extraction_names(&self) -> Vec<&str> {
        let mut names = vec![""; self.names.len()];
        for (name, id) in self.names.iter() {
            names[id as usize] = name;
        }
        names
    }
    fn ordered_names(&self) -> Vec<&str> {
        let mut names = self.extraction_names();
        for (&id, name) in &self.literal_names {
            names[id as usize] = name;
        }
        names
    }
    // Flat ports and bound terminals are literal SPICE components. Other
    // extraction nodes may already be qualified paths into the host circuit.
    pub(crate) fn circuit_names(&self) -> Vec<&str> {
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
    // Resolve only the ranked wires. Building labels for the entire
    // extraction would defeat the bounded top-k sweep.
    pub(crate) fn resistor_label(&self, i: usize) -> String {
        let (p, n, _) = self.resistors[i];
        let pin = |id| {
            self.circuit_aliases
                .get(&id)
                .or_else(|| self.literal_names.get(&id))
                .map_or_else(|| self.names.name(id), String::as_str)
        };
        format!("parasitic.R{i}({}/{})", pin(p), pin(n))
    }
    // Use the same bound names and live branches as stamp(), including
    // ideal boundary ties that survived short collapse.
    pub(crate) fn passive_links(&self) -> impl Iterator<Item = (char, &str, &str)> {
        let names = self.circuit_names();
        let ties = self.boundary_shorts.iter().map(|&(p, n)| ('v', p, n));
        let resistors = self.resistors.iter().map(|&(p, n, _)| ('r', p, n));
        let capacitors = self
            .capacitors
            .iter()
            .filter(|&&(_, _, c)| c != 0.)
            .map(|&(p, n, _)| ('c', p, n));
        ties.chain(resistors)
            .chain(capacitors)
            .filter(|&(_, p, n)| p != n)
            .map(move |(kind, p, n)| (kind, names[p as usize], names[n as usize]))
    }
    pub(crate) fn same_stamps(&self, other: &Self) -> bool {
        self.boundary_shorts == other.boundary_shorts
            && self.resistors == other.resistors
            && self.capacitors == other.capacitors
            && self.circuit_names() == other.circuit_names()
    }

    fn begin_net(&mut self, name: &str, divider: char) {
        self.resistor_owners
            .push((self.resistors.len(), name.into()));
        // Flat nets need no capacitor metadata except to end a scaled range.
        let mut scopes = CapScopes::default();
        if name.starts_with('x') {
            scopes.0.extend(net_scope(name, divider));
        }
        if !scopes.0.is_empty()
            || self
                .capacitor_owners
                .last()
                .is_some_and(|(_, s)| !s.0.is_empty())
        {
            self.capacitor_owners.push((self.capacitors.len(), scopes));
        }
    }

    // Keep the original values for EMIR's per-wire currents. Both
    // conductance and capacitance are proportional to the copy count.
    fn branch_multipliers<'a>(
        &'a self,
        resistor: bool,
        multipliers: &'a BTreeMap<String, f64>,
    ) -> impl Iterator<Item = Result<((u32, u32, f64), f64)>> + 'a {
        let branches = if resistor {
            &self.resistors
        } else {
            &self.capacitors
        };
        let mut resistors = self.resistor_owners.iter().peekable();
        let mut capacitors = self.capacitor_owners.iter().peekable();
        let mut m = 1.;
        branches.iter().enumerate().map(move |(i, &branch)| {
            if multipliers.is_empty() {
                return Ok((branch, 1.));
            }
            // Several boundaries can coincide after short collapse.
            if resistor {
                while let Some((_, name)) = resistors.next_if(|(start, _)| *start == i) {
                    let path = pins::hierarchy_path(name, self.divider.unwrap_or('/'));
                    m = path
                        .rsplit_once('.')
                        .and_then(|(scope, _)| multipliers.get(scope))
                        .copied()
                        .unwrap_or(1.);
                }
            } else {
                let mut live = None;
                while let Some((_, scopes)) = capacitors.next_if(|(start, _)| *start == i) {
                    live = Some(scopes);
                }
                if let Some(scopes) = live {
                    m = scopes.multiplier(multipliers)?;
                }
            }
            Ok((branch, m))
        })
    }

    fn scaled_value(value: f64, scale: f64) -> Result<f64> {
        let scaled = value * scale;
        if !scaled.is_finite() || (value != 0. && scaled == 0.) {
            return Err("unrepresentable parasitic RC value after instance multiplication".into());
        }
        Ok(scaled)
    }

    // SensRc emits the nonzero branches in this same R/C order, with
    // collision-free names. Differentiate in the original file units.
    pub(crate) fn scale_sens_lines(
        &self,
        lines: &mut [zams_solve::SpiceLine],
        rf: &mut crate::rf::Deck,
    ) -> Result<()> {
        if rf.parasitic_multipliers.is_empty() {
            return Ok(());
        }
        let mut lines = lines.iter_mut();
        for resistor in [true, false] {
            let nominals = if resistor {
                &mut rf.resistor_nominals
            } else {
                &mut rf.sensitivity_nominals
            };
            for branch in self.branch_multipliers(resistor, &rf.parasitic_multipliers) {
                let ((_, _, value), m) = branch?;
                let scale = if resistor { m.recip() } else { m };
                if value == 0. {
                    continue;
                }
                let line = lines.next().ok_or("missing parasitic sensitivity card")?;
                if scale != 1. {
                    let scaled = Self::scaled_value(value, scale)?;
                    let (terminals, _) = line.text.rsplit_once(' ').ok_or("missing RC value")?;
                    let name = crate::cards::split(terminals).0;
                    nominals.insert(name.into(), (value, scale));
                    line.text = format!("{terminals} {scaled:e}");
                }
            }
        }
        Ok(())
    }

    pub fn stamp(&self, b: &mut CircuitBuilder) -> Result<std::ops::Range<usize>> {
        self.stamp_scaled(b, &BTreeMap::new())
    }

    pub(crate) fn stamp_scaled(
        &self,
        b: &mut CircuitBuilder,
        multipliers: &BTreeMap<String, f64>,
    ) -> Result<std::ops::Range<usize>> {
        let start = b.resistor_count();
        b.reserve_rc(
            self.names.len(),
            self.resistors.len(),
            self.capacitors.len(),
        );
        b.share_names(self.names.clone());
        // Preserve node allocation order for existing checkpoint layouts.
        // A metadata-only port does not add an unknown to the host circuit.
        let mut used = vec![false; self.names.len()];
        for &(p, n, _) in self.resistors.iter().chain(&self.capacitors) {
            used[p as usize] = true;
            used[n as usize] = true;
        }
        for &(p, n) in &self.boundary_shorts {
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
        let mut ties = PortTies::default();
        for &(p, n) in &self.boundary_shorts {
            ties.stamp(b, nodes[p as usize], nodes[n as usize]);
        }
        for branch in self.branch_multipliers(true, multipliers) {
            let ((p, n, r), m) = branch?;
            let r = Self::scaled_value(r, m.recip())?;
            let (p, n) = (nodes[p as usize], nodes[n as usize]);
            if r == 0. && p == n {
                continue;
            }
            // Use the R-card current equation for stiff wires even when a
            // junction is hidden behind its model's series resistance.
            if (0.0..=1e-6).contains(&r) {
                b.spice_resistor(p, n, r);
            } else {
                b.resistor(p, n, r);
            }
        }
        if self.noise_ticer {
            b.bind_ticer_noise_streams(start)?;
        }
        for branch in self.branch_multipliers(false, multipliers) {
            let ((p, n, c), m) = branch?;
            let c = Self::scaled_value(c, m)?;
            if c != 0. {
                b.capacitor(nodes[p as usize], nodes[n as usize], c);
            }
        }
        Ok(start..b.resistor_count())
    }
    pub(crate) fn has_sens_labels(&self) -> bool {
        self.labels.is_some()
    }

    pub(crate) fn take_sens_branches(&mut self) -> Option<impl Iterator<Item = SensBranch<'_>>> {
        let labels = self.labels.take()?;
        let names = self.ordered_names();
        let aliases = &self.circuit_aliases;
        let solver_name = |id: u32| aliases.get(&id).map_or(names[id as usize], String::as_str);
        let shorts: Vec<_> = self
            .boundary_shorts
            .iter()
            .map(|&(p, n)| SensBranch::Short(solver_name(p), solver_name(n)))
            .collect();
        // Only a dot in the solver spelling separates path components.
        // Keep the original card tokens distinct even when both X1.mid
        // and X1/mid occur in the same extraction.
        let terminal = move |id: u32| {
            let spice = names[id as usize];
            let path = aliases.get(&id).map_or(spice, String::as_str);
            SensTerminal {
                // Flat aliases, including partial taps bound to zero, are
                // the primitive's actual terminals. Keep a distinct literal
                // for hierarchical ties and encoded SPICE names.
                spice: if path.contains(['.', '%']) {
                    spice
                } else {
                    path
                },
                hierarchical_path: path.contains('.').then_some(path),
            }
        };
        let finite = self
            .resistors
            .iter()
            .zip(labels.resistors)
            .chain(self.capacitors.iter().zip(labels.capacitors))
            .filter(|((_, _, value), _)| *value != 0.)
            .map(move |(&(p, n, value), (name, line))| SensBranch::Named {
                name,
                line,
                p: terminal(p),
                n: terminal(n),
                value,
            });
        Some(shorts.into_iter().chain(finite))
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
        self.write_branches(out, &names, "V__zams_parasitic_")
    }
    fn branches(&self) -> impl Iterator<Item = BranchId> {
        (0..self.boundary_shorts.len())
            .map(BranchId::Short)
            .chain((0..self.resistors.len()).map(BranchId::Resistor))
            .chain((0..self.capacitors.len()).map(BranchId::Capacitor))
    }
    fn write_branches(
        &self,
        mut out: impl std::io::Write,
        names: &[impl std::fmt::Display],
        short_prefix: &str,
    ) -> Result<()> {
        for branch in self.branches() {
            self.write_branch(&mut out, names, short_prefix, branch)?;
        }
        Ok(())
    }
    fn write_branch(
        &self,
        mut out: impl std::io::Write,
        names: &[impl std::fmt::Display],
        short_prefix: &str,
        branch: BranchId,
    ) -> Result<()> {
        let (kind, i, (p, n, x)) = match branch {
            BranchId::Short(i) => {
                let (p, n) = self.boundary_shorts[i];
                writeln!(
                    out,
                    "{short_prefix}{i} {} {} 0",
                    names[p as usize], names[n as usize]
                )?;
                return Ok(());
            }
            BranchId::Resistor(i) => ("R", i, self.resistors[i]),
            BranchId::Capacitor(i) => ("C", i, self.capacitors[i]),
        };
        writeln!(
            out,
            "{kind}__zams_parasitic_{i} {} {} {x:e}",
            names[p as usize], names[n as usize]
        )?;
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
        Self::read(path, Import::Parasitics)
    }
    pub(crate) fn load_island(path: &Path, name: &str) -> Result<Self> {
        let mut net = Self::read(path, Import::Island)?;
        net.island = Some(name.into());
        Ok(net)
    }
    pub(crate) fn load_for_sens(path: &Path) -> Result<Self> {
        Self::read(path, Import::Sensitivity)
    }
    fn read(path: &Path, import: Import<'_>) -> Result<Self> {
        Self::read_with_returns(path, import, &HostReturns::new())
    }
    fn read_with_returns(
        path: &Path,
        mut import: Import<'_>,
        driven: &HostReturns<'_>,
    ) -> Result<Self> {
        let reduction = matches!(import, Import::Reduce(_));
        let rom = matches!(import, Import::Rom | Import::Sprim(_));
        let export = reduction || rom;
        let method = if rom { "ROM" } else { "TICER" };
        if export && path.metadata()?.len() > 1 << 30 {
            return Err(format!(
                "{}:1: {method} extraction exceeds input memory budget",
                path.display()
            )
            .into());
        }
        let mut spef = path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("spef"));
        let mut reader = crate::source_text::SourceText::load(path)?;
        let mut net = Self {
            wires: matches!(import, Import::Wire | Import::Reduce(_)).then(|| WireMap::new(path)),
            labels: matches!(import, Import::Sensitivity).then(SensLabels::default),
            // Only export needs to retain the input record layout.
            dspf: reduction.then(reduction::Dspf::new),
            ..Self::default()
        };
        let mut spef_state = Spef::default();
        let mut lexer = SpefLexer::default();
        let mut record = SpefRecord::default();
        let mut line = String::new();
        let mut count = 0u64;
        let mut dspf_state = DspfState::default();
        let mut branch = PendingRc::default();
        let mut instances = false;
        let mut formals = Vec::new();
        let mut possible_title = None;
        let mut saw_end = false;
        let mut subckt_seen = false;
        let mut port_continuation = false;
        loop {
            line.clear();
            // Bound a single allocation before parsing or expanding a name-map
            // reference. Normal import retains its streaming behavior.
            let len = reader
                .read_line(&mut line, if export { 1024 * 1024 + 1 } else { u64::MAX })
                .map_err(|e| format!("{}:{}: {e}", path.display(), count + 1))?;
            if len == 0 {
                branch.flush(path, &mut net)?;
                break;
            }
            count += 1;
            if export && len > 1024 * 1024 {
                return Err(format!(
                    "{}:{count}: {method} input line exceeds memory budget",
                    path.display()
                )
                .into());
            }
            if export
                && (net.name_bytes > 1 << 30
                    || net.names.len()
                        + formals.len()
                        + net.boundary_shorts.len()
                        + net.resistors.len()
                        + net.capacitors.len()
                        + match &import {
                            Import::Sprim(branches) => branches.len(),
                            _ => 0,
                        }
                        + net.pins.len()
                        + net.dspf.as_ref().map_or(0, |d| d.records)
                        + net.hierarchical_owners.len()
                        + spef_state.names.len()
                        + net.coordinates.len()
                        + spef_state.shorts.len()
                        > zams_solve::ticer::MAX_RECORDS)
            {
                return Err(format!(
                    "{}:{count}: {method} extraction exceeds graph memory budget",
                    path.display()
                )
                .into());
            }
            let s = line.trim();
            if let Some(wires) = &mut net.wires {
                if let Some(record) = s.strip_prefix("*%wire ") {
                    wires.archive.push_str(record);
                    wires.archive.push('\n');
                    continue;
                }
                if let Some(comment) = s.strip_prefix("* ") {
                    wires.annotate(count + 1, comment);
                }
            }
            // A SPICE file may have a free-text title. Keep headerless
            // RC cards, directives and DSPF annotations on the first line.
            if count == 1
                && (export || matches!(import, Import::Inspect))
                && path.extension().is_some_and(|ext| {
                    ["sp", "spi", "spice", "cir", "ckt"]
                        .iter()
                        .any(|x| ext.eq_ignore_ascii_case(x))
                })
            {
                // In SPRIM a SPICE title can look exactly like an L card.
                if matches!(import, Import::Sprim(_)) && s.starts_with(['L', 'l']) {
                    continue;
                }
                match spice_first_line(s, rom) {
                    FirstLine::Title => continue,
                    FirstLine::Ambiguous => {
                        possible_title = Some(s.to_owned());
                        continue;
                    }
                    FirstLine::Card => (),
                }
            }
            // A block comment may precede the signature in a .pex file,
            // including on the same line as *SPEF.
            let mut rest = s;
            if !spef {
                rest = lexer.skip_comments(rest, count, net.wires.as_mut());
                if rest.is_empty() {
                    continue;
                }
                // Delay each RC card until we see whether it continues. Keep
                // the two physical line buffers on the ordinary ASCII path.
                if !instances && rest.len() == s.len() && dspf_branch(s).is_some() && plain_dspf(s)
                {
                    branch.flush(path, &mut net)?;
                    port_continuation = false;
                    branch.line = count;
                    branch.plain = true;
                    std::mem::swap(&mut branch.text, &mut line);
                    continue;
                }
                spef = rest
                    .split(|c: char| c.is_whitespace() || c == '/')
                    .next()
                    .is_some_and(|word| word.eq_ignore_ascii_case("*SPEF"));
                // SPEF short folding can remove branches. Never apply it to
                // an existing DSPF layout that references the original indices.
                if spef
                    && (subckt_seen
                        || !branch.text.is_empty()
                        || !net.names.is_empty()
                        || dspf_state.owner.is_some()
                        || net.dspf_ground.is_some()
                        || net.divider.is_some()
                        || net.delimiter.is_some())
                {
                    return Err(format!(
                        "{}:{count}: unexpected *SPEF after DSPF records",
                        path.display()
                    )
                    .into());
                }
            }
            if s.contains([LITERAL_SLASH, LITERAL_DIVIDER]) {
                let reason = if spef && s.contains(LITERAL_SLASH) {
                    "invalid NUL in SPEF"
                } else {
                    "invalid control character in extraction"
                };
                return Err(format!("{}:{count}: {reason}", path.display()).into());
            }
            if spef {
                while let Some((token, start)) =
                    lexer.next(&mut rest, count, &spef_state, net.wires.as_mut())
                {
                    record.push(&token, start, &mut spef_state, &mut net, path)?;
                }
                if lexer
                    .quoted
                    .as_ref()
                    .is_some_and(|(_, text)| text.len() > 1 << 20)
                {
                    return Err(format!(
                        "{}:{count}: SPEF string exceeds memory budget",
                        path.display()
                    )
                    .into());
                }
                continue;
            }
            // Section markers can be SPICE comments. Their text must never
            // start a block comment that consumes subsequent extraction cards.
            if rest.starts_with('*') && !rest.starts_with("*|") {
                if dspf_instance_header(rest) {
                    branch.flush(path, &mut net)?;
                    instances = true;
                    port_continuation = false;
                }
                continue;
            }
            let tail = rest.strip_prefix('+').filter(|_| !branch.text.is_empty());
            let record = dspf_record(
                tail.unwrap_or(rest),
                &mut lexer.block,
                count,
                net.divider.unwrap_or('/'),
                net.wires.as_mut(),
                tail.map(|_| branch.continuation()),
            );
            lexer.escaped |= record.contains([LITERAL_SLASH, LITERAL_DIVIDER]);
            let s = record.as_ref();
            if tail.is_some() {
                let limit = if export {
                    1024 * 1024
                } else {
                    crate::source_text::MAX_DATA_BYTES as usize
                };
                if branch.text.len() + 1 + s.len() > limit {
                    return Err(format!(
                        "{}:{count}: RC card exceeds memory budget",
                        path.display()
                    )
                    .into());
                }
                branch.append(s);
                continue;
            }
            if s.trim().is_empty() {
                continue;
            }
            branch.flush(path, &mut net)?;
            let cmd = s.split_whitespace().next().unwrap_or("");
            saw_end |= cmd.eq_ignore_ascii_case(".end");
            // The host deck already supplies the devices in the DSPF
            // instance section, including any R and C instances.
            if dspf_instance_header(s) {
                instances = true;
                port_continuation = false;
                continue;
            }
            // Ground is file-wide, even between two ignored device cards.
            // Standalone ROMs have no host supplying omitted devices. Parse
            // every instance here, including RC, and reject non-RC cards.
            if instances && !rom && !cmd.eq_ignore_ascii_case("*|GROUND_NET") {
                if !["*|NET", ".ends", ".subckt"]
                    .iter()
                    .any(|tag| cmd.eq_ignore_ascii_case(tag))
                {
                    net.ignored_devices |= cmd.starts_with(['M', 'm', 'X', 'x']);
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
                let mut fields = s.split_whitespace();
                if fields.nth(1).is_none() {
                    return Err(format!(
                        "{}:{count}: missing DSPF subcircuit name",
                        path.display()
                    )
                    .into());
                }
                formals.extend(fields.map(|name| (name.to_owned(), count)));
                continue;
            }
            if let Some(rest) = s.strip_prefix('+').filter(|_| port_continuation) {
                formals.extend(rest.split_whitespace().map(|name| (name.to_owned(), count)));
                continue;
            }
            if !s.is_empty() && !s.starts_with('*') {
                port_continuation = false;
            }
            if let Import::Sprim(branches) = &mut import {
                if cmd.starts_with(['L', 'l']) {
                    let mut fields = s.split_whitespace().skip(1);
                    let [Some(a), Some(b), Some(value), None] =
                        std::array::from_fn(|_| fields.next())
                    else {
                        return Err(format!(
                            "{}:{count}: expected Lname p n henrys",
                            path.display()
                        )
                        .into());
                    };
                    let henrys = scalar(value)
                        .ok()
                        .filter(|&v| v > 0. && v.is_normal())
                        .ok_or_else(|| {
                            format!("{}:{count}: invalid inductance {value}", path.display())
                        })?;
                    branches.push((net.intern(a)?, net.intern(b)?, henrys));
                    continue;
                }
            }
            if dspf_branch(cmd).is_some() {
                branch.line = count;
                branch.plain = false;
                branch.text.push_str(s);
            } else {
                dspf(s, &mut dspf_state, &mut net, count)
                    .map_err(|e| format!("{}:{count}: {e}", path.display()))?;
            }
        }
        // A bare parameter can resemble prose. If neither terminal occurs
        // in the circuit, prefer a heading. For a valid numeric RC card
        // ("RC ladder stage 3"), also require a complete deck.
        if let Some(card) = possible_title.filter(|line| {
            let mut fields = line.split_whitespace().skip(1);
            let connected = fields
                .by_ref()
                .take(2)
                .any(|name| net.names.contains_key(&name.to_ascii_lowercase()));
            net.names.is_empty()
                || connected
                || (!saw_end && fields.next().is_some_and(|value| scalar(value).is_ok()))
        }) {
            dspf(&card, &mut dspf_state, &mut net, 1)
                .map_err(|e| format!("{}:1: {e}", path.display()))?;
        }
        if let Some(start) = lexer.block {
            let format = if spef { "SPEF" } else { "DSPF" };
            return Err(format!(
                "{}:{start}: unterminated {format} block comment",
                path.display()
            )
            .into());
        }
        if spef {
            if let Some((start, _)) = lexer.quoted {
                return Err(format!(
                    "{}:{start}: unterminated quoted SPEF metadata",
                    path.display()
                )
                .into());
            }
            if record.len != 0 {
                record.consume(record.len, &mut spef_state, &mut net, path)?;
            }
            if spef_state.inside_net {
                return Err(format!("{}:{count}: missing *END", path.display()).into());
            }
        }
        if net.capacitors.is_empty()
            && net.resistors.is_empty()
            && !matches!(&import, Import::Sprim(branches) if !branches.is_empty())
            && net.boundary_shorts.is_empty()
            && spef_state.shorts.is_empty()
            // A host deck can still bind the formals of a fully reduced subcircuit.
            && (formals.is_empty() || !matches!(import, Import::Parasitics | Import::Island | Import::Sensitivity | Import::Wire))
        {
            return Err(format!("{}:{}: no RC records", path.display(), count.max(1)).into());
        }
        let mut ordered = Vec::with_capacity(formals.len());
        // A formal may also have a *|P annotation. Check uniqueness within
        // the positional list independently, including continuation lines.
        let mut seen = BTreeSet::new();
        for (name, line) in formals {
            let id = net.intern(&name)?;
            // Recognize the common reference without changing allocation
            // order. A *|GROUND_NET formal can still be a local return.
            let ground = name == "0"
                || (name.eq_ignore_ascii_case("gnd") && net.dspf_ground.as_deref() != Some("gnd"));
            if !seen.insert((!ground).then_some(id)) {
                let name = literal(net.names.name(id), net.divider.unwrap_or('/'));
                return Err(format!(
                    "{}:{line}: duplicate DSPF formal pin {name}",
                    path.display()
                )
                .into());
            }
            net.ports.insert(id);
            ordered.push(id);
        }
        net.formal_ports = subckt_seen.then_some(ordered);
        if !spef {
            dspf_state.finish_net(&mut net)?;
            if let Some((&name, terminal)) = driven.first_key_value() {
                if net.dspf_ground.as_deref() != Some(name) {
                    return Err("DSPF ground changed during import".into());
                }
                net.dspf_ground = None;
                if let Some(&id) = net.names.get(name) {
                    net.circuit_aliases.insert(id, terminal.to_string());
                }
            }
            net.resolve_ground(reduction)?;
        }
        // A partial extraction can reach a host net only through a branch
        // in another net's block. With an explicit divider, give that net
        // the same path as a declared owner. Keep pin and tap names literal.
        if spef {
            net.divider = spef_state.divider;
            net.delimiter = spef_state.delimiter;
        }
        if let Some(divider) = net.divider.filter(|_| !export) {
            let delimiter = net.delimiter();
            for (name, id) in net.arena().iter() {
                if name.starts_with('x') && !name.contains(delimiter) && !net.ports.contains(&id) {
                    net.record_owner(name, divider);
                }
            }
        }
        if spef {
            net.divider = Some(spef_state.divider.unwrap_or('/'));
        }
        // Explicit terminals participate in SPEF root selection just like
        // *PORTS and *P records, even for an unannotated short-only net.
        if let Import::Reduce(Some(ports)) = import {
            net.add_reduction_ports(ports)?;
        }
        if spef {
            if let Some(mut layout) = net.dspf.take() {
                layout.spef_annotations(&net);
                net.dspf = Some(layout);
            }
            spef_state.match_couplings(&mut net);
            if !export {
                net.resolve_spef_grounds(driven)?;
            }
            spef_state.merge_shorts(&mut net);
            net.resolve_aliases(true);
        }
        if !matches!(
            import,
            Import::Wire | Import::Island | Import::Parasitics | Import::Sensitivity
        ) {
            net.defined = DefinedNets::default();
        }
        // Without a divider, only explicit ports and taps establish literal
        // names. An unannotated DSPF short can still target a solver path.
        if reduction || net.divider.is_some() {
            net.ports
                .extend(net.boundary_shorts.iter().flat_map(|&(p, n)| [p, n]));
        }
        if !export
            && (lexer.escaped
                || !net.pins.is_empty()
                || !net.hierarchical_owners.is_empty()
                || !net.ports.is_empty())
        {
            net.map_pin_names()?;
        }
        if spef {
            // The same token can denote a literal port in one .alter and a
            // child node in another. Keep the spelling used for selection.
            for (&name, terminal) in driven {
                net.circuit_aliases
                    .insert(net.names[name], terminal.to_string());
            }
        }
        if !export && !net.pins.is_empty() {
            net.index_detached_roots();
        }
        if let Some(mut map) = net.wires.take() {
            net.coordinates.retain(|name, xy| {
                if let Some(&node) = net.names.get(name) {
                    map.coordinates.insert(node, *xy);
                    return false;
                }
                true
            });
            net.coordinates.shrink_to_fit();
            map.finish(&net);
            if !reduction {
                map.restore(&net)
                    .map_err(|e| format!("{}: invalid wire provenance: {e}", path.display()))?;
            }
            net.wires = Some(map);
        }
        Ok(net)
    }

    // Ground aliases have already been folded into the branch indices when
    // the host (including its includes) becomes available. Only the exceptional
    // case of a host return needs to retain the original endpoints.
    pub(crate) fn bind_ground(
        &mut self,
        path: &Path,
        cards: &crate::cards::Cards,
        flags: &BTreeMap<String, String>,
    ) -> Result<()> {
        let import = || {
            if self.island.is_some() {
                Import::Island
            } else if self.wires.is_some() {
                Import::Wire
            } else if cards.sens_rc.is_some() {
                Import::Sensitivity
            } else {
                Import::Parasitics
            }
        };
        let mut driven = HostReturns::new();
        let mut alternates = BTreeMap::new();
        if let Some(ground) = self.dspf_ground.as_deref() {
            let source = flags.get("--source").map(String::as_str);
            if !crate::front::is_spice_ground(ground)
                && Self::driven_return(ground, cards, source, &self.pins)?
            {
                driven.insert(ground, zams_solve::escape_spice_name(ground));
            }
        }
        let taps = self.partial_taps();
        let mut targets = BTreeMap::new();
        if !self.spef_grounds.is_empty() || !taps.is_empty() {
            // Even a passive host terminal (e.g. a resistive return to
            // ground) takes precedence. Model and parameter names do not.
            let template = crate::front::Template::new(cards, 0)?;
            let divider = self.divider.unwrap_or('/');
            let mut variants = BTreeMap::new();
            for (index, (ordinal, case)) in template.cases().enumerate() {
                let host = case.elaborate(0, &mut BTreeSet::new())?.0;
                let nodes = host.terminal_names()?;
                let mut returns = if self.dspf_ground.is_some() {
                    driven.clone()
                } else {
                    HostReturns::new()
                };
                for name in &self.spef_grounds {
                    let path = pins::hierarchy_path(name, divider);
                    let flat = zams_solve::escape_spice_name(name);
                    if nodes.contains_key(&path) {
                        returns.insert(name, path);
                    } else if nodes.contains_key(&flat) {
                        returns.insert(name, flat);
                    }
                }
                let endpoints = self.tap_targets(path, &taps, &nodes)?;
                if index == 0 {
                    driven = returns;
                    targets = endpoints;
                } else if returns != driven || endpoints != targets {
                    variants
                        .entry((returns, endpoints))
                        .or_insert_with(Vec::new)
                        .push(ordinal);
                }
            }
            // A union would leave a floating plate in cases without the
            // terminal. Share the prepared import only within each group.
            for ((returns, endpoints), ordinals) in variants {
                let mut net = Self::read_with_returns(path, import(), &returns)?;
                net.island.clone_from(&self.island);
                net.bind_partial_taps(endpoints)?;
                net.prepare_import(path, flags, cards)?;
                net.alter_sens_rc = crate::deck::SensRc::from_network(path, &mut net).map(Arc::new);
                let net = Arc::new(net);
                for ordinal in ordinals {
                    alternates.insert(ordinal, net.clone());
                }
            }
        }
        if !driven.is_empty() {
            let mut rebound = Self::read_with_returns(path, import(), &driven)?;
            rebound.island = self.island.take();
            *self = rebound;
        }
        self.bind_partial_taps(targets)?;
        self.alter_returns = alternates;
        Ok(())
    }

    // Top-level actuals and explicitly global returns can reach the
    // extracted node. An X pin has no direction in a SPICE header.
    fn driven_return(
        ground: &str,
        cards: &crate::cards::Cards,
        source: Option<&str>,
        top_level_pins: &[pins::Pin],
    ) -> Result<bool> {
        use crate::cards::{lowercase, positional_pair, split};
        use crate::front::is_spice_ground;

        let top = || {
            let mut at_root = crate::cards::top_level();
            cards
                .lines
                .iter()
                .flat_map(|line| cards.stream_line(line))
                .map(|(text, _)| split(text))
                .filter(move |(cmd, _)| at_root(cmd))
        };
        let children = crate::front::global_node_devices(&cards.lines, ground)?;
        // A literal zero is a ground tie only if it stays zero. Do not
        // collapse swept, behavioral or time-dependent sources at their bias.
        let swept: BTreeSet<_> = top()
            .filter(|(cmd, _)| {
                [".dc", ".step", ".tf"]
                    .iter()
                    .any(|tag| cmd.eq_ignore_ascii_case(tag))
            })
            .flat_map(|(_, args)| args.split_whitespace())
            .chain(source)
            .filter_map(|name| {
                if name.starts_with(['V', 'v']) {
                    return Some((0, lowercase(name)));
                }
                let (path, leaf) = name.rsplit_once('.')?;
                let scope = children.hierarchy.scope(&lowercase(path))?;
                Some((scope, lowercase(leaf)))
            })
            .collect();
        // A load terminal moved onto a DSPF tap no longer leads directly
        // from the named return to the supply on the far side of the load.
        let tapped: BTreeSet<_> = top_level_pins
            .iter()
            .filter(|pin| pin.net == ground)
            .map(|pin| pin.instance.as_str())
            .collect();
        let mut ids = HashMap::new();
        let mut parent = Vec::new();
        let mut id = |scope: usize, node: &str, parent: &mut Vec<u32>| -> Result<u32> {
            let next = u32::try_from(parent.len())?;
            let scope = if node.eq_ignore_ascii_case(ground) {
                0
            } else {
                scope
            };
            Ok(*ids
                .entry((scope, node.to_ascii_lowercase()))
                .or_insert_with(|| {
                    parent.push(next);
                    next
                }))
        };
        let root = id(0, ground, &mut parent)?;
        let mut driven = Vec::new();
        let children = children.devices.into_iter().flat_map(|(scope, line)| {
            cards
                .stream_line(line)
                .map(move |(text, _)| (scope, split(text)))
        });
        for (scope, (cmd, args)) in top().map(|card| (0, card)).chain(children) {
            let Some(kind) = cmd.as_bytes().first().map(u8::to_ascii_lowercase) else {
                continue;
            };
            if kind == b'x' {
                let (mut pins, _) = crate::front::header(args)?;
                pins.pop(); // cell name
                if pins.iter().any(|pin| pin == ground) {
                    driven.push(root);
                }
                continue;
            }
            if !matches!(kind, b'v' | b'e' | b'h' | b'b' | b'r' | b'l') {
                continue;
            }
            let (p, n, tail) = if args.starts_with('(') {
                let fields = crate::front::comma_fields(args)?;
                let group = *fields.first().ok_or("missing source terminals")?;
                let mut pins = crate::front::terminal_fields(group);
                (
                    pins.next().unwrap_or_default(),
                    pins.next().unwrap_or_default(),
                    args[group.len()..].trim_start(),
                )
            } else {
                positional_pair(args)
            };
            if kind == b'b' && !tail.starts_with(['v', 'V']) {
                continue; // current contribution
            }
            let zero = kind == b'v'
                && !swept.contains(&(scope, lowercase(cmd)))
                && fixed_zero_voltage(tail);
            if matches!(kind, b'r' | b'l') || zero {
                if zero
                    && ((p.eq_ignore_ascii_case(ground) && is_spice_ground(n))
                        || (n.eq_ignore_ascii_case(ground) && is_spice_ground(p)))
                {
                    return Ok(false);
                }
                // Never walk through node zero to an unrelated supply.
                if is_spice_ground(p)
                    || is_spice_ground(n)
                    || (scope == 0 && tapped.contains(lowercase(cmd).as_ref()))
                {
                    continue;
                }
                let a = id(scope, p, &mut parent)?;
                let b = id(scope, n, &mut parent)?;
                let a = find(&mut parent, a);
                parent[a as usize] = find(&mut parent, b);
            } else {
                for node in [p, n] {
                    if !is_spice_ground(node) {
                        driven.push(id(scope, node, &mut parent)?);
                    }
                }
            }
        }
        let root = find(&mut parent, root);
        Ok(driven.into_iter().any(|i| find(&mut parent, i) == root))
    }

    // Match mirrored couplings by their original endpoints first. Keep
    // unused header names out of the arena and flatten lumped pin aliases
    // so both the pin and its owner resolve directly to node zero.
    fn resolve_spef_grounds(&mut self, driven: &HostReturns<'_>) -> Result<()> {
        // A host return is an explicit boundary, including through shorts.
        for &name in driven.keys() {
            let id = self
                .names
                .get(name)
                .ok_or("SPEF ground changed during import")?;
            self.ports.insert(*id);
        }
        self.spef_grounds
            .retain(|name| !driven.contains_key(name.as_str()) && self.names.contains_key(name));
        if self.spef_grounds.is_empty() {
            return Ok(());
        }
        let zero = self.id("0")?;
        for target in self.aliases.values_mut() {
            if self.spef_grounds.contains(self.names.name(*target)) {
                *target = zero;
            }
        }
        for name in &self.spef_grounds {
            self.aliases.insert(self.names[name], zero);
        }
        Ok(())
    }

    // Wait for the entire subcircuit header and all ground declarations.
    // A named formal return stays local only when exporting a subcircuit.
    fn resolve_ground(&mut self, reduction: bool) -> Result<()> {
        // A capacitive pin can alias its owner, never a different named
        // net or a ground terminal. Check after reading late declarations.
        if !self.aliases.is_empty() {
            for pin in &self.pins {
                if let Some(&root) = self.aliases.get(&pin.node) {
                    let tap = self.names.name(pin.node);
                    if crate::front::is_spice_ground(tap)
                        || self.dspf_ground.as_deref() == Some(tap)
                        || self.defined.0.contains_key(tap)
                        || self.names.name(root) != pin.net
                    {
                        return Err(format!("conflicting DSPF pin {tap} on net {}", pin.net).into());
                    }
                }
            }
        }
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
                std::sync::Arc::make_mut(&mut self.names).rename(id, "0")?;
            } else {
                let zero = self.id("0")?;
                for target in self.aliases.values_mut() {
                    if *target == id {
                        *target = zero;
                    }
                }
                self.aliases.insert(id, zero);
            }
        }
        self.dspf_ground = ground;
        self.resolve_aliases(false);
        // Reduction still needs the original branch indices for net ownership.
        if !reduction {
            self.boundary_shorts.retain(|(p, n)| p != n);
        }
        Ok(())
    }
}

// Only literal, constant voltage ties can stand in for node zero.
// Extra waveform or expression fields keep the source in the circuit.
fn fixed_zero_voltage(tail: &str) -> bool {
    use crate::cards::positional;
    let zero = |value: &str| scalar(value).is_ok_and(|v| v == 0.);
    let (first, rest) = positional(tail);
    let (bias, rest) = if first.eq_ignore_ascii_case("dc") {
        positional(rest)
    } else {
        (first, rest)
    };
    if !zero(bias) {
        return false;
    }
    if rest.is_empty() {
        return true;
    }
    let (ac, rest) = positional(rest);
    let (magnitude, phase) = positional(rest);
    ac.eq_ignore_ascii_case("ac") && zero(magnitude) && (phase.is_empty() || scalar(phase).is_ok())
}

enum FirstLine {
    Card,
    Title,
    Ambiguous,
}

// Keep expressions and unsupported devices on the ordinary parser's
// diagnostic path. The RC reader evaluates only literal scalar values.
fn spice_first_line(line: &str, rom: bool) -> FirstLine {
    let mut fields = line.split_whitespace();
    let name = fields.next().unwrap_or_default();
    if rom && name.eq_ignore_ascii_case(".title") {
        return FirstLine::Title;
    }
    if line.starts_with(['*', '.', '/', '+']) {
        return FirstLine::Card;
    }
    // Export must never discard a possible device as prose. A source
    // can omit its value, and a MOS card can consist entirely of words.
    if rom
        && name.starts_with(['v', 'V', 'i', 'I'])
        && (fields.clone().nth(1).is_some() || line.contains('('))
    {
        return FirstLine::Card;
    }
    let (Some(p), Some(n), Some(value)) = (fields.next(), fields.next(), fields.next()) else {
        return if name.starts_with(['x', 'X'])
            || name
                .get(1..)
                .is_some_and(|suffix| suffix.parse::<usize>().is_ok())
        {
            FirstLine::Card
        } else if rom
            && name.starts_with(['r', 'R', 'c', 'C'])
            && line.split_whitespace().count() == 3
        {
            // A three-word title such as "RC bus model" can also be a
            // named device missing its value. Check the terminals below.
            FirstLine::Ambiguous
        } else {
            FirstLine::Title
        };
    };
    if rom && name.starts_with(|c: char| c.is_ascii_alphabetic()) {
        return FirstLine::Card;
    }
    // A device initial alone is weak evidence. Plain words can also
    // be node and parameter names, so check the apparent terminals against
    // the rest of the deck. Numeric and expression values stay on line one.
    let word = |s: &str| {
        s.split('-')
            .all(|part| !part.is_empty() && part.chars().all(|c| c.is_ascii_alphabetic()))
    };
    if word(name)
        && word(p)
        && word(n)
        && word(value)
        && value.parse::<f64>().is_err()
        && !["dc", "ac", "pulse", "pwl", "sin"]
            .iter()
            .any(|key| value.eq_ignore_ascii_case(key))
        && fields.clone().all(word)
    {
        return FirstLine::Ambiguous;
    }
    if name.eq_ignore_ascii_case("rc") && word(p) && word(n) && value.parse::<u32>().is_ok() {
        return match fields.next() {
            Some(extra) if word(extra) => FirstLine::Title,
            None => FirstLine::Ambiguous,
            _ => FirstLine::Card,
        };
    }
    if name.starts_with([
        'r', 'R', 'c', 'C', 'l', 'L', 'v', 'V', 'i', 'I', 'x', 'X', 'e', 'E', 'b', 'B',
    ]) || name.as_bytes().get(1).is_some_and(u8::is_ascii_digit)
        || value.contains('=')
        || value.starts_with(['{', '\'', '"', '(', '+', '-', '.'])
        || value.starts_with(|c: char| c.is_ascii_digit())
    {
        FirstLine::Card
    } else {
        FirstLine::Title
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

// Doubled slashes can be part of a name. An attached // after a net
// capacitance, a closing pin delimiter or an RC value starts a comment.
fn dspf_name_field(prefix: &str, field: usize, rc: bool) -> bool {
    if rc {
        return field < 4;
    }
    let tag = prefix
        .split(|c: char| c.is_whitespace() || c == '(')
        .next()
        .unwrap_or_default();
    if tag.eq_ignore_ascii_case("*|NET") || tag.eq_ignore_ascii_case("*|GROUND_NET") {
        field == 2
    } else if tag.eq_ignore_ascii_case("*|I") || tag.eq_ignore_ascii_case("*|P") {
        !prefix.ends_with(')')
    } else {
        tag.eq_ignore_ascii_case(".subckt") || tag == "+"
    }
}

// Decode names and strip comments in one pass for headers, annotations and RC cards.
fn dspf_record<'a>(
    s: &'a str,
    block: &mut Option<u64>,
    line: u64,
    divider: char,
    mut wires: Option<&mut WireMap>,
    prior_rc: Option<(u64, usize)>,
) -> Cow<'a, str> {
    let mut decoded = String::new();
    let mut start = 0;
    let mut end = s.len();
    let mut chars = s.chars();
    // Comment markers in a wrapped terminal name are still part of the name.
    let (origin, mut fields) = prior_rc.unwrap_or((line, 0));
    let rc = prior_rc.is_some() || dspf_branch(s).is_some();
    let mut in_field = false;
    while let Some(c) = chars.next() {
        let rest = chars.as_str();
        let i = s.len() - rest.len() - c.len_utf8();
        match c {
            '/' if rest.starts_with('/') => {
                if in_field && dspf_name_field(&s[..i], fields, rc) {
                    chars.next();
                    continue;
                }
                end = i;
                break;
            }
            '/' if rest.starts_with('*') => {
                decoded.push_str(&s[start..i]);
                decoded.push(' ');
                if let Some(map) = &mut wires {
                    map.annotate(origin, rest[1..].split("*/").next().unwrap());
                }
                let Some((_, tail)) = rest[1..].split_once("*/") else {
                    *block = Some(line);
                    return Cow::Owned(decoded);
                };
                start = s.len() - tail.len();
                chars = tail.chars();
                in_field = false;
                continue;
            }
            '\\' if rest.starts_with(['$', ';', '\\', '[', ']']) => {
                decoded.push_str(&s[start..i]);
                start = i + 1;
                chars.next();
            }
            '\\' if rest.starts_with(['/', divider]) => {
                let separator = chars.next().unwrap();
                decoded.push_str(&s[start..i]);
                decoded.push(protected(separator, divider).unwrap());
                start = i + 1 + separator.len_utf8();
            }
            // A dollar may be embedded in a name, but after an RC value
            // it begins a comment even without intervening whitespace.
            '$' if in_field && (fields < 4 || !rc) => (),
            ';' | '$' => {
                end = i;
                break;
            }
            _ => (),
        }
        if c.is_whitespace() {
            in_field = false;
        } else if !in_field {
            fields += 1;
            in_field = true;
        }
    }
    if let Some(map) = wires.filter(|_| end < s.len()) {
        let comment = &s[end..];
        map.annotate(
            origin + u64::from(end == 0 && prior_rc.is_none()),
            comment.strip_prefix("//").unwrap_or(&comment[1..]),
        );
    }
    if start == 0 {
        Cow::Borrowed(&s[..end])
    } else {
        decoded.push_str(&s[start..end]);
        Cow::Owned(decoded)
    }
}

#[derive(Default)]
struct DspfState {
    owner: Option<String>,
    ports: BTreeSet<u32>,
    pin_start: usize,
    resistor_start: usize,
    short_start: usize,
    capacitor_start: usize,
}

impl DspfState {
    // Both import paths resolve these aliases with the ground aliases, after
    // all RC endpoints have been read. A resistive net still needs connected
    // taps, and a floating return cannot acquire a DC path from a capacitor.
    fn finish_net(&self, net: &mut Network) -> Result<()> {
        let Some(owner) = &self.owner else {
            return Ok(());
        };
        if net.pins.len() > self.pin_start
            && net.capacitors.len() > self.capacitor_start
            && net.resistors.len() == self.resistor_start
            && net.boundary_shorts.len() == self.short_start
            && !crate::front::is_spice_ground(owner)
        {
            let root = net.intern(owner)?;
            for pin in &net.pins[self.pin_start..] {
                if pin.node != root {
                    net.aliases.insert(pin.node, root);
                }
            }
        }
        Ok(())
    }
}

fn dspf(s: &str, state: &mut DspfState, net: &mut Network, line: u64) -> Result<()> {
    let mut w = s.split_whitespace();
    let Some(cmd) = w.next() else { return Ok(()) };
    if cmd.eq_ignore_ascii_case("*|DIVIDER") || cmd.eq_ignore_ascii_case("*|DELIMITER") {
        let (field, kind) = if cmd.eq_ignore_ascii_case("*|DIVIDER") {
            (&mut net.divider, "divider")
        } else {
            (&mut net.delimiter, "delimiter")
        };
        let invalid = || format!("invalid DSPF {kind}");
        let token = w.next().ok_or_else(|| format!("missing DSPF {kind}"))?;
        let value = match token.strip_prefix('"') {
            Some(quoted) => quoted.strip_suffix('"').ok_or_else(invalid)?,
            None => token,
        };
        *field = Some(value.parse().map_err(|_| invalid())?);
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
        state.finish_net(net)?;
        let owner_name = w.next().ok_or("missing DSPF net name")?;
        if let Some(map) = &mut net.wires {
            map.owner = owner_name.into();
        }
        let name = owner_name.to_ascii_lowercase();
        net.defined.define("*|NET", &name, line)?;
        if let Some(divider) = net.divider {
            net.record_owner(&name, divider);
        }
        let cap = w.next().unwrap_or("0");
        let value = scalar(cap)?;
        if value < 0. || underflowed(cap, value) {
            return Err(format!("invalid parasitic RC value {cap:?}").into());
        }
        if let Some(layout) = &mut net.dspf {
            net.name_bytes = net.name_bytes.saturating_add(name.len() + cap.len());
            layout.begin(&name, cap);
        }
        net.begin_net(&name, net.divider.unwrap_or('/'));
        state.owner = Some(name);
        state.pin_start = net.pins.len();
        state.resistor_start = net.resistors.len();
        state.short_start = net.boundary_shorts.len();
        state.capacitor_start = net.capacitors.len();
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
        let instance = tag.eq_ignore_ascii_case("*|I");
        if instance {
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
                net: state
                    .owner
                    .clone()
                    .ok_or("DSPF instance pin outside *|NET")?,
            });
        } else if !state.ports.insert(id) {
            return Err(format!("duplicate DSPF port {name}").into());
        } else if let Some(map) = &mut net.wires {
            map.port_owners.push((id, map.owner.clone(), line));
        }
        if let Some(layout) = &mut net.dspf {
            let fields = fields.collect::<Vec<_>>().join(" ");
            net.name_bytes = net.name_bytes.saturating_add(fields.len());
            if instance {
                layout.pin(net.pins.len() - 1, fields);
            } else {
                layout.port(id, fields);
            }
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
    let r = dspf_branch(cmd).ok_or_else(|| format!("expected RC card, got {cmd}"))?;
    dspf_rc(r, std::iter::once(cmd).chain(w), net, line)
}

fn dspf_branch(s: &str) -> Option<bool> {
    match s.as_bytes().first()? {
        b'R' | b'r' => Some(true),
        b'C' | b'c' => Some(false),
        _ => None,
    }
}

fn plain_dspf(s: &str) -> bool {
    // Vertical tab is whitespace for split_whitespace but not split_ascii_whitespace.
    !s.contains("/*")
        && !s.contains("//")
        && s.bytes()
            .all(|b| b.is_ascii() && !matches!(b, b'\\' | b';' | b'$' | 0 | 1 | 0x0b))
}

#[derive(Default)]
struct PendingRc {
    text: String,
    line: u64,
    plain: bool,
    fields: usize,
}

impl PendingRc {
    // Only wrapped cards need a field count. Stop counting at the value
    // and scan each fragment once, even with many continuation lines.
    fn continuation(&mut self) -> (u64, usize) {
        if self.fields == 0 {
            self.fields = self.text.split_whitespace().take(4).count();
        }
        (self.line, self.fields)
    }

    fn append(&mut self, tail: &str) {
        self.fields += tail.split_whitespace().take(4 - self.fields).count();
        self.text.push(' ');
        self.text.push_str(tail);
        self.plain = false;
    }

    fn flush(&mut self, path: &Path, net: &mut Network) -> Result<()> {
        if self.text.is_empty() {
            return Ok(());
        }
        let s = self.text.trim();
        let r = dspf_branch(s).unwrap();
        if self.plain {
            dspf_rc(r, s.split_ascii_whitespace(), net, self.line)
        } else {
            dspf_rc(r, s.split_whitespace(), net, self.line)
        }
        .map_err(|e| format!("{}:{}: {e}", path.display(), self.line))?;
        self.text.clear();
        self.fields = 0;
        Ok(())
    }
}

// Reduced DSPF encodes ideal port ties separately from finite resistors.
// Only our explicit zero marker bypasses the ordinary resistance checks.
const BOUNDARY_SHORT: &str = "R__zams_short_";

#[derive(Default)]
struct Geometry {
    width: Option<f64>,
    length: Option<f64>,
    layer: Option<String>,
}
fn geometry<'a>(fields: impl Iterator<Item = &'a str>) -> Result<Geometry> {
    let mut g = Geometry::default();
    for field in fields {
        let (key, value) = field.split_once('=').ok_or("unexpected RC fields")?;
        match key.to_ascii_lowercase().as_str() {
            "w" | "width" if g.width.is_none() => g.width = Some(scalar(value)?),
            "l" | "length" if g.length.is_none() => g.length = Some(scalar(value)?),
            "layer" if g.layer.is_none() && !value.is_empty() => g.layer = Some(value.into()),
            _ => return Err(format!("unexpected RC field {field}").into()),
        }
    }
    Ok(g)
}

fn dspf_rc<'a>(
    r: bool,
    mut w: impl Iterator<Item = &'a str>,
    net: &mut Network,
    line: u64,
) -> Result<()> {
    let name = w.next().ok_or("missing RC name")?;
    let p = w.next().ok_or("missing terminal")?;
    let n = w.next().ok_or("missing terminal")?;
    let raw = w.next().ok_or("missing RC value")?;
    let raw = match raw.split_once('=') {
        Some((key, value)) if key.eq_ignore_ascii_case(if r { "r" } else { "c" }) => value,
        _ => raw,
    };
    let x = scalar(raw)?;
    if underflowed(raw, x) {
        return Err(format!("invalid parasitic RC value {raw:?}").into());
    }
    let geometry = geometry(w)?;
    let p = net.intern(p)?;
    let n = net.intern(n)?;
    let short = raw == "0"
        && name
            .strip_prefix(BOUNDARY_SHORT)
            .is_some_and(|index| !index.is_empty() && index.bytes().all(|b| b.is_ascii_digit()));
    if let Some(layout) = &mut net.dspf {
        layout.branch(if short {
            BranchId::Short(net.boundary_shorts.len())
        } else if r {
            BranchId::Resistor(net.resistors.len())
        } else {
            BranchId::Capacitor(net.capacitors.len())
        });
    }
    if let Some(map) = &mut net.wires {
        map.record(r, (p, n, x), name, line, geometry, short);
    }
    if short {
        net.boundary_shorts.push((p, n));
        return Ok(());
    }
    net.add(r, p, n, x)?;
    if let Some(labels) = &mut net.labels {
        labels.push(r, name.into(), line)?;
    }
    Ok(())
}

#[derive(Default)]
struct SpefLexer {
    token_line: u64,
    escaped: bool,
    block: Option<u64>,
    quoted: Option<(u64, String)>,
}

impl SpefLexer {
    fn skip_comments<'a>(
        &mut self,
        mut rest: &'a str,
        line: u64,
        mut wires: Option<&mut WireMap>,
    ) -> &'a str {
        loop {
            if self.block.is_some() {
                let Some((_, tail)) = rest.split_once("*/") else {
                    return "";
                };
                rest = tail;
                self.block = None;
            }
            rest = rest.trim_start();
            let target = line + u64::from(self.token_line != line);
            if let Some(comment) = rest.strip_prefix("//") {
                if let Some(map) = wires {
                    map.annotate(target, comment);
                }
                return "";
            }
            let Some(tail) = rest.strip_prefix("/*") else {
                return rest;
            };
            if let Some(map) = &mut wires {
                map.annotate(target, tail.split("*/").next().unwrap());
            }
            self.block = Some(line);
            rest = tail;
        }
    }

    // Return tokens borrowed from the input line except for a quoted string
    // spanning lines. Comments separate tokens even without surrounding spaces.
    fn next<'a>(
        &mut self,
        rest: &mut &'a str,
        line: u64,
        spef: &Spef,
        wires: Option<&mut WireMap>,
    ) -> Option<(Cow<'a, str>, u64)> {
        if self.quoted.is_none() {
            *rest = self.skip_comments(rest, line, wires);
            if rest.is_empty() {
                return None;
            }
        }
        self.token_line = line;
        let mut quoted = self.quoted.is_some();
        let mut chars = rest.char_indices();
        let mut end = rest.len();
        while let Some((i, c)) = chars.next() {
            match c {
                '\\' => {
                    self.escaped = true;
                    chars.next();
                }
                '"' => quoted = !quoted,
                _ if quoted => {}
                '/' => {
                    let tail = chars.as_str();
                    if tail.starts_with('/') || (tail.starts_with('*') && !spef.mapped_path(tail)) {
                        end = i;
                        break;
                    }
                }
                _ if c.is_whitespace() => {
                    end = i;
                    break;
                }
                _ => {}
            }
        }
        let (token, tail) = rest.split_at(end);
        *rest = tail;
        if quoted {
            let (_, text) = self.quoted.get_or_insert_with(|| (line, String::new()));
            text.push_str(token);
            text.push('\n');
            return None;
        }
        if let Some((start, mut text)) = self.quoted.take() {
            text.push_str(token);
            Some((Cow::Owned(text), start))
        } else {
            Some((Cow::Borrowed(token), line))
        }
    }
}

fn spef_keyword(token: &str) -> bool {
    token.starts_with('*') && !token.as_bytes().get(1).is_some_and(u8::is_ascii_digit)
}

// Reuse field storage across physical lines. Numeric CAP records can require
// lookahead because a fourth field may be the index of the next record.
#[derive(Default)]
struct SpefRecord {
    fields: Vec<(String, u64)>,
    len: usize,
    bytes: usize,
    previous_cap_line: Option<u64>,
    scratch: [String; 2],
}

impl SpefRecord {
    // Keep an invalid numeric value (including NaN) in the ambiguous
    // layout search. Treating it unconditionally as a node can consume
    // the next capacitor's index as the value of a fictitious coupling.
    fn ambiguous_cap(&self) -> bool {
        let third = &self.fields[2].0;
        self.fields[3].0.parse::<u64>().is_ok()
            && (third.parse::<f64>().is_ok()
                || (third.contains(':') && spef_value(third, 1., false).is_ok()))
    }

    // A lone integer can start a truncated record if the preceding
    // three fields already account for the whole net. Otherwise allow
    // wrapped couplings even when the declared total was rounded.
    fn possible_truncation(&self, spef: &Spef) -> bool {
        self.fields[2].1 != self.fields[3].1
            && self.ambiguous_cap()
            && spef_value(&self.fields[2].0, spef.c.unwrap_or(1.), false)
                .ok()
                .is_none_or(|c| (spef.cap_sum + c - spef.cap_total).abs() <= 1e-12 * spef.cap_total)
    }

    // A keyword starts a card, except for the optional *D_NET routing
    // attribute. Within a section use its field counts, not line breaks.
    fn complete_len(&self, spef: &Spef, next: &str) -> usize {
        let section = &spef.section;
        if self.len == 0 {
            return 0;
        }
        let cmd = self.fields[0].0.as_str();
        if spef_keyword(next) {
            return if cmd == "*D_NET" && self.len == 3 && next.eq_ignore_ascii_case("*V") {
                0
            } else {
                self.len
            };
        }
        match cmd {
            "*NAME_MAP" | "*PORTS" | "*CAP" | "*RES" | "*DEFINE" | "*POWER_NETS"
            | "*GROUND_NETS" => self.len,
            "*C" | "*S" if *section == Section::Ports && self.len == 3 => 3,
            "*L" | "*D" if *section == Section::Ports && self.len == 2 => 2,
            _ if spef_keyword(cmd) => 0,
            _ => match section {
                Section::Names | Section::Ports if self.len == 2 => 2,
                Section::Metadata | Section::Ground => 1,
                // Stream unambiguous caps. When both widths are possible,
                // defer the suffix until the next section keyword.
                Section::Cap if self.len == 4 => {
                    if !self.ambiguous_cap() {
                        4
                    } else if next.parse::<u64>().is_err() {
                        3
                    } else {
                        0
                    }
                }
                Section::Res if self.len >= 4 && !next.contains('=') => self.len,
                _ => 0,
            },
        }
    }

    // Rank complete suffixes once. A rounded *D_NET total may be
    // inconclusive, so keep physical lines and consecutive IDs as tie breakers.
    fn cap_widths(&self, spef: &Spef) -> Vec<usize> {
        let fields = &self.fields[..self.len];
        let index = |i: usize| fields[i].0.parse::<u64>().ok();
        let value = |i: usize| spef_value(&fields[i].0, spef.c.unwrap_or(1.), false).ok();
        #[derive(Clone, Copy, Default)]
        struct Suffix {
            consecutive: usize,
            breaks: usize,
            width: usize,
            sum: f64,
        }
        impl Suffix {
            fn rank(self) -> (usize, usize, usize) {
                (self.consecutive, self.breaks, self.width)
            }
        }
        let complete_line = |start: usize, end: usize| {
            fields[start].1 == fields[end - 1].1
                && (end == self.len || fields[end - 1].1 != fields[end].1)
        };
        let mut best = vec![None; self.len + 1];
        best[self.len] = Some(Suffix::default());
        for i in (0..self.len).rev() {
            let Some(id) = index(i) else { continue };
            let at_start = if i == 0 {
                self.previous_cap_line != Some(fields[i].1)
            } else {
                fields[i - 1].1 != fields[i].1
            };
            for width in [3, 4] {
                let j = i + width;
                let Some(&Some(mut layout)) = best.get(j) else {
                    continue;
                };
                let Some(cap) = value(j - 1) else { continue };
                layout.width = width;
                layout.sum += cap;
                if j < self.len {
                    layout.consecutive += usize::from(id.checked_add(1) == index(j));
                    layout.breaks += usize::from(fields[j - 1].1 != fields[j].1);
                }
                // A pair of complete physical records takes precedence over
                // index guesses. Inspect at most four fields on each line.
                let physical = at_start
                    && complete_line(i, j)
                    && [3, 4].into_iter().any(|n| {
                        j + n <= self.len
                            && complete_line(j, j + n)
                            && value(j + n - 1).is_some()
                            && best[j + n].is_some()
                    });
                if physical || best[i].is_none_or(|old| layout.rank() > old.rank()) {
                    best[i] = Some(layout);
                }
                if physical {
                    break;
                }
            }
        }

        // A suffix sum can identify a wrapped value even when the following
        // records admit many splits. Use it only to order alternatives: the
        // final check sums in file order, including previously streamed cards.
        // Bound backtracking on all-numeric input, independent of scan length.
        let mut widths = Vec::new();
        let mut pending = vec![(0, spef.cap_sum, 0, 0)];
        let tolerance = 1e-12 * spef.cap_total;
        for _ in 0..self.len.saturating_mul(16).max(4096) {
            let Some((i, sum, depth, width)) = pending.pop() else {
                break;
            };
            widths.truncate(depth);
            if width != 0 {
                widths.push(width);
            }
            if i == self.len {
                if (sum - spef.cap_total).abs() <= tolerance {
                    return widths;
                }
                continue;
            }
            let Some(layout) = best[i] else { break };
            let mut choices = [3, 4].map(|width| {
                let j = i + width;
                let tail = best.get(j)?.as_ref()?;
                let prefix = sum + value(j - 1)?;
                let matches = (prefix + tail.sum - spef.cap_total).abs() <= tolerance;
                (prefix <= spef.cap_total + tolerance).then_some((
                    matches,
                    width == layout.width,
                    width,
                    prefix,
                ))
            });
            // Push the strongest candidate last so the stack visits it first.
            choices.sort_unstable_by_key(|choice| {
                choice.map(|(matches, preferred, ..)| (matches, preferred))
            });
            for (_, _, width, prefix) in choices.into_iter().flatten() {
                pending.push((i + width, prefix, widths.len(), width));
            }
        }
        // A rounded total need not match even a complete set of physical
        // records. Keep requiring an exact match for packed or wrapped data,
        // including a possible dangling index on a line of its own.
        widths.clear();
        let mut complete_lines = self.previous_cap_line != Some(fields[0].1);
        let mut sum = spef.cap_sum;
        let mut i = 0;
        while i < self.len {
            let Some(layout) = best[i] else {
                return Vec::new();
            };
            widths.push(layout.width);
            complete_lines &= complete_line(i, i + layout.width);
            i += layout.width;
            sum += value(i - 1).unwrap();
        }
        if !sum.is_finite() || (!complete_lines && (sum - spef.cap_total).abs() > tolerance) {
            return Vec::new();
        }
        widths
    }

    fn push(
        &mut self,
        token: &str,
        line: u64,
        spef: &mut Spef,
        net: &mut Network,
        path: &Path,
    ) -> Result<()> {
        loop {
            let complete = self.complete_len(spef, token);
            if complete == 0 {
                break;
            }
            self.consume(complete, spef, net, path)?;
        }
        self.bytes += token.len() + 1;
        // Bound ambiguous CAP lookahead before allocating layout tables.
        if self.bytes > 1 << 20 {
            return Err(format!(
                "{}:{line}: SPEF record exceeds memory budget",
                path.display()
            )
            .into());
        }
        if self.len == self.fields.len() {
            self.fields.push((String::new(), 0));
        }
        let (field, start) = &mut self.fields[self.len];
        field.clear();
        field.push_str(token);
        if self.len == 0 && spef_keyword(token) {
            field.make_ascii_uppercase();
        }
        *start = line;
        self.len += 1;
        Ok(())
    }

    fn consume(
        &mut self,
        count: usize,
        spef: &mut Spef,
        net: &mut Network,
        path: &Path,
    ) -> Result<()> {
        if spef.section == Section::Cap
            && !spef_keyword(&self.fields[0].0)
            && (count > 4 || (count == 4 && self.possible_truncation(spef)))
        {
            let widths = self.cap_widths(spef);
            if widths.is_empty() {
                return Err(format!(
                    "{}:{}: invalid SPEF CAP records",
                    path.display(),
                    self.fields[0].1
                )
                .into());
            }
            let mut start = 0;
            for width in widths {
                let card = &self.fields[start..start + width];
                spef.card(card, net, &mut self.scratch)
                    .map_err(|e| format!("{}:{}: {e}", path.display(), card[0].1))?;
                start += width;
            }
        } else {
            spef.card(&self.fields[..count], net, &mut self.scratch)
                .map_err(|e| format!("{}:{}: {e}", path.display(), self.fields[0].1))?;
        }
        // The section header can share a line with the first complete cap.
        self.previous_cap_line = (spef.section == Section::Cap && self.fields[0].0 != "*CAP")
            .then_some(self.fields[count - 1].1);
        self.bytes = 0;
        if count < self.len {
            self.fields[..self.len].rotate_left(count);
            self.bytes = self.fields[..self.len - count]
                .iter()
                .map(|(field, _)| field.len() + 1)
                .sum();
        }
        self.len -= count;
        Ok(())
    }
}

#[derive(Default, PartialEq)]
enum Section {
    #[default]
    Header,
    Names,
    Metadata,
    Ground,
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
    // *C is a separate card, potentially after other pin attributes. Do
    // not intern *N names here: that would change electrical node order.
    coordinate_node: String,
    cap_total: f64,
    cap_sum: f64,
    divider: Option<char>,
    delimiter: Option<char>,
    bus: Option<[char; 2]>,
    net_index: u64,
    pin_start: usize,
    resistor_start: usize,
    short_start: usize,
    shorts: Vec<(u32, u32)>,
    short_owners: BTreeSet<u32>,
    // Capacitor index and declaring *D_NET, in file order. A later *CONN
    // can identify either endpoint as a lumped pin.
    couplings: Vec<(usize, u64)>,
    section: Section,
    // A map entry can contain a complete pin, including escaped delimiters.
    names: HashMap<String, (String, Option<usize>)>,
    instance_pins: BTreeSet<u32>,
    port_connections: BTreeSet<u32>,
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

// Only a zero significand requests an ideal short or exact reduction.
fn underflowed(s: &str, value: f64) -> bool {
    value == 0.
        && s.bytes()
            .take_while(|b| !matches!(b, b'e' | b'E'))
            .any(|b| matches!(b, b'1'..=b'9'))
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
            || underflowed(s, raw)
            || (resistance && value != 0. && !value.recip().is_finite())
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

fn spef_bidirectional(direction: Option<&str>) -> Result<bool> {
    match direction {
        Some("B" | "b") => Ok(true),
        Some("I" | "i" | "O" | "o") => Ok(false),
        _ => Err("expected SPEF pin direction I, O or B".into()),
    }
}

fn spef_xy<'a>(mut fields: impl Iterator<Item = &'a str>) -> Result<[f64; 2]> {
    let error = "expected two finite SPEF coordinates";
    let mut next = || {
        fields
            .next()
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite())
            .ok_or(error)
    };
    let xy = [next()?, next()?];
    if fields.next().is_some() {
        return Err(error.into());
    }
    Ok(xy)
}

impl Spef {
    // After a slash within a token, *12:A may be a mapped path component.
    // A closing marker before the next comment makes /*12 ...*/ a comment
    // even if *12 is defined. At a line break only keep a bare known map ID.
    fn mapped_path(&self, tail: &str) -> bool {
        let suffix = tail[1..].trim_start_matches(|c: char| c.is_ascii_digit());
        let digits_end = tail.len() - suffix.len();
        if digits_end == 1 {
            return false;
        }
        let marker = suffix
            .as_bytes()
            .windows(2)
            .find(|pair| matches!(*pair, b"*/" | b"/*" | b"//"));
        if marker == Some(b"*/") {
            return false;
        }
        self.names.contains_key(&tail[..digits_end])
            || suffix.starts_with(self.delimiter.unwrap_or(':'))
            || suffix.starts_with('/')
    }

    // A path may mix literal and mapped components, including a mapped
    // terminal with a bit suffix. Never reinterpret text from the map as
    // another reference. Keep the common single-reference case borrowed.
    fn name<'a>(&'a self, s: &'a str, scratch: &'a mut String) -> Result<&'a str> {
        if !s.contains(['*', '\\']) {
            return Ok(s);
        }
        self.expand(s, scratch).map(|(name, _)| name)
    }

    // Track the last explicit pin separator in the expanded spelling. A
    // delimiter escaped in the input or inside a mapped terminal is literal.
    fn expand<'a>(
        &'a self,
        s: &'a str,
        expanded: &'a mut String,
    ) -> Result<(&'a str, Option<usize>)> {
        let delimiter = self.delimiter.unwrap_or(':');
        let divider = self.divider.unwrap_or('/');
        let mut pin = None;
        expanded.clear();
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
                    return Ok((name.as_str(), *mapped_pin));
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
                expanded.push_str(&s[start..i]);
                if let Some(marker) = protected(escaped, divider) {
                    // Preserve the distinction through map expansion, pin
                    // splitting, duplicate checks and node interning.
                    expanded.push(marker);
                    start = j + escaped.len_utf8();
                } else {
                    // A backslash quotes the next character, including '$'
                    // in generated instance names. Decode it exactly once.
                    start = j;
                }
            } else if c == delimiter {
                pin = Some(expanded.len() + (i - start));
            } else if c == divider || c == '/' {
                // The terminal separator belongs after the last path component.
                pin = None;
            }
            component = c == delimiter || c == divider || c == '/';
        }
        let name = if start == 0 {
            s
        } else {
            expanded.push_str(&s[start..]);
            expanded.as_str()
        };
        Ok((name, pin))
    }

    fn card(
        &mut self,
        fields: &[(String, u64)],
        net: &mut Network,
        [scratch, other]: &mut [String; 2],
    ) -> Result<()> {
        let mut w = fields.iter().map(|(s, _)| s.as_str());
        let cmd = w.next().unwrap();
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
                let owner = self.name(w.next().ok_or("missing *D_NET name")?, scratch)?;
                if let Some(map) = &mut net.wires {
                    map.owner = owner.into();
                }
                self.owner = owner.to_ascii_lowercase();
                net.begin_net(&self.owner, self.divider.unwrap_or('/'));
                net.defined.define("*D_NET", &self.owner, fields[0].1)?;
                self.cap_total = spef_value(
                    w.next().ok_or("missing *D_NET total capacitance")?,
                    self.c.unwrap_or(1.),
                    false,
                )?;
                self.cap_sum = 0.;
                if let Some(attribute) = w.next() {
                    if !attribute.eq_ignore_ascii_case("*V") || w.len() != 1 {
                        return Err("unexpected *D_NET fields".into());
                    }
                }
                net.record_owner(&self.owner, self.divider.unwrap_or('/'));
                self.pin_start = net.pins.len();
                self.resistor_start = net.resistors.len();
                self.short_start = self.shorts.len();
                self.net_index += 1;
                self.inside_net = true;
                self.section = Section::Other;
            }
            "*END" => {
                if !self.inside_net {
                    return Err("unexpected *END".into());
                }
                if net.resistors.len() == self.resistor_start
                    && self.shorts.len() == self.short_start
                    && net.pins.len() > self.pin_start
                {
                    let owner = net.id(&self.owner)?;
                    for pin in &net.pins[self.pin_start..] {
                        net.aliases.insert(pin.node, owner);
                    }
                }
                if self.shorts.len() != self.short_start {
                    if let Some(&id) = net.names.get(&self.owner) {
                        self.short_owners.insert(id);
                    }
                }
                self.inside_net = false;
                self.section = Section::Other;
            }
            "*CAP" | "*RES" if !self.inside_net => return Err("RC section outside *D_NET".into()),
            "*CAP" => self.section = Section::Cap,
            "*RES" => self.section = Section::Res,
            "*CONN" if !self.inside_net => return Err("*CONN outside *D_NET".into()),
            "*CONN" | "*PORTS" => {
                self.coordinate_node.clear();
                self.section = if cmd == "*CONN" {
                    Section::Conn
                } else {
                    Section::Ports
                };
            }
            "*GROUND_NETS" => self.section = Section::Ground,
            "*DEFINE" | "*POWER_NETS" => {
                self.section = Section::Metadata;
            }
            // These attributes are metadata, but a truncated card must not
            // swallow malformed records before the next section keyword.
            "*C" if matches!(self.section, Section::Conn | Section::Ports) => {
                let xy = spef_xy(w)?;
                if self.coordinate_node.is_empty() {
                    return Err("SPEF coordinates without a node".into());
                }
                // A local *CONN location takes precedence over *PORTS.
                // A missing *C never erases a previously declared point.
                let name = std::mem::take(&mut self.coordinate_node);
                let bytes = name.len();
                if net.coordinates.insert(name, xy).is_none() {
                    net.name_bytes = net.name_bytes.saturating_add(bytes);
                }
            }
            "*L" if matches!(self.section, Section::Conn | Section::Ports) => {
                let load = w.next().ok_or("missing SPEF load capacitance")?;
                spef_value(load, self.c.unwrap_or(1.), false)?;
                if w.next().is_some() {
                    return Err("unexpected SPEF load fields".into());
                }
            }
            "*D" if matches!(self.section, Section::Conn | Section::Ports) => {
                self.name(w.next().ok_or("missing SPEF driver")?, scratch)?;
                if w.next().is_some() {
                    return Err("unexpected SPEF driver fields".into());
                }
            }
            "*S" if matches!(self.section, Section::Conn | Section::Ports) => {
                if !matches!(w.len(), 2 | 4) {
                    return Err("invalid SPEF slew attribute".into());
                }
                for value in w {
                    spef_value(value, 1., false)?;
                }
            }
            "*I" | "*P" if self.section == Section::Conn => {
                let raw_pin = w.next().ok_or("missing SPEF pin")?;
                let (name, split) = self.expand(raw_pin, scratch)?;
                let node = net.id(name)?;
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
                } else if !self.port_connections.insert(node) {
                    return Err(format!("duplicate SPEF port connection {raw_pin}").into());
                } else if let Some(map) = &mut net.wires {
                    map.port_owners
                        .push((node, self.owner.clone(), fields[0].1));
                }
                let bidirectional = spef_bidirectional(w.next())?;
                if cmd == "*P" {
                    // Local connection metadata takes precedence over *PORTS.
                    if bidirectional {
                        net.inout_ports.insert(node);
                    } else {
                        net.inout_ports.remove(&node);
                    }
                }
                if w.next().is_some() {
                    return Err(format!("unexpected SPEF {cmd} fields").into());
                }
                net.names.name(node).clone_into(&mut self.coordinate_node);
            }
            "*I" | "*P" => return Err(format!("{cmd} outside SPEF *CONN").into()),
            "*N" if self.section == Section::Conn => {
                let name = self.name(w.next().ok_or("missing SPEF coordinate node")?, scratch)?;
                if w.next().is_some() {
                    return Err("unexpected SPEF coordinate node fields".into());
                }
                let mut node = name.to_ascii_lowercase();
                if node == "gnd" {
                    node = "0".into();
                }
                self.coordinate_node = node;
            }
            _ if self.section == Section::Ports && !spef_keyword(cmd) => {
                let id = net.id(self.name(cmd, scratch)?)?;
                if spef_bidirectional(w.next())? {
                    net.inout_ports.insert(id);
                }
                if !net.ports.insert(id) {
                    return Err(format!("duplicate SPEF port {cmd}").into());
                }
                net.names.name(id).clone_into(&mut self.coordinate_node);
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
                let (name, pin) = self.expand(raw, scratch)?;
                net.name_bytes = net.name_bytes.saturating_add(name.len());
                if self
                    .names
                    .insert(cmd.into(), (name.to_owned(), pin))
                    .is_some()
                {
                    return Err(format!("duplicate SPEF name {cmd}").into());
                }
            }
            _ if matches!(self.section, Section::Cap | Section::Res) && !cmd.starts_with('*') => {
                let r = self.section == Section::Res;
                cmd.parse::<u64>().map_err(|_| "invalid SPEF RC index")?;
                let p = self.name(w.next().ok_or("missing RC node")?, scratch)?;
                let second = w.next().ok_or("missing RC value")?;
                let last = w.next();
                let coupled = !r && last.is_some();
                let (n, v) = match last {
                    Some(v) => (self.name(second, other)?, v),
                    None if !r => ("0", second),
                    _ => return Err("missing resistance".into()),
                };
                let geometry = if r {
                    geometry(w)?
                } else {
                    if w.next().is_some() {
                        return Err("unexpected SPEF RC fields".into());
                    }
                    Geometry::default()
                };
                let scale = (if r { self.r } else { self.c }).ok_or("missing SPEF RC unit")?;
                let value = spef_value(v, scale, r)?;
                let (p, n) = (net.id(p)?, net.id(n)?);
                // The file total includes couplings even when they were
                // already stamped for the other incident net.
                if !r {
                    self.cap_sum += value;
                }
                if let Some(map) = &mut net.wires {
                    map.record(r, (p, n, value), cmd, fields[0].1, geometry, false);
                }
                if r && value == 0. {
                    self.shorts.push((p, n));
                    return Ok(());
                }
                if coupled {
                    self.couplings.push((net.capacitors.len(), self.net_index));
                }
                net.add(r, p, n, value)?;
                if let Some(labels) = &mut net.labels {
                    // Segment numbers are local to each *D_NET and RC section.
                    let kind = if r { 'r' } else { 'c' };
                    labels.push(
                        r,
                        format!("{kind}_spef_{}_{cmd}", self.net_index),
                        fields[0].1,
                    )?;
                }
            }
            _ if self.section == Section::Ground && !spef_keyword(cmd) => {
                let name = self.name(cmd, scratch)?;
                if !crate::front::is_spice_ground(name)
                    && net.spef_grounds.insert(name.to_ascii_lowercase())
                {
                    net.name_bytes = net.name_bytes.saturating_add(name.len());
                }
            }
            _ if self.section == Section::Metadata && !spef_keyword(cmd) => {
                if !cmd.starts_with('"') {
                    self.name(cmd, scratch)?;
                }
            }
            "*SPEF" | "*DESIGN" | "*DATE" | "*VENDOR" | "*PROGRAM" | "*VERSION"
            | "*DESIGN_FLOW" | "*T_UNIT" | "*L_UNIT"
                if self.section == Section::Header => {}
            _ => return Err(format!("unexpected or unsupported SPEF record {cmd}").into()),
        }
        Ok(())
    }

    // Resolve both incident nets before dropping mirrors. A single record on a
    // shared supply may name a child net directly, through a pin, or at a tap.
    fn coupling_scopes(&self, net: &mut Network) {
        if net.hierarchical_owners.is_empty() {
            return;
        }
        let divider = self.divider.unwrap_or('/');
        let delimiter = self.delimiter.unwrap_or(':');
        let canonical = Network::canonical_node(&net.aliases);
        let scopes: HashMap<_, _> = net
            .hierarchical_owners
            .iter()
            .filter_map(|name| Some((name.as_str(), net_scope(name, divider)?)))
            .collect();
        // A resistor terminal can be a shared rail. Infer ownership only
        // for unambiguous taps, and prefer declarations and pin bindings.
        let mut taps = HashMap::new();
        for (i, (start, name)) in net.resistor_owners.iter().enumerate() {
            let scope = scopes.get(name.as_str());
            let end = net
                .resistor_owners
                .get(i + 1)
                .map_or(net.resistors.len(), |o| o.0);
            for &(a, b, _) in &net.resistors[*start..end] {
                for node in [a, b] {
                    let owner = taps.entry(node).or_insert(scope);
                    if *owner != scope {
                        *owner = None;
                    }
                }
            }
        }
        for pin in &net.pins {
            taps.insert(pin.node, scopes.get(pin.net.as_str()));
        }
        let pair = |i: usize| {
            let (a, b, _) = net.capacitors[i];
            let (a, b) = (canonical(a), canonical(b));
            (a.min(b), a.max(b))
        };
        let mut incident = HashMap::<_, CapScopes>::new();
        for &(i, owner) in &self.couplings {
            let key = pair(i);
            // Each *D_NET starts a range even when it contains no resistors.
            let name = &net.resistor_owners[owner as usize - 1].1;
            if let Some(scope) = scopes.get(name.as_str()) {
                incident.entry(key).or_default().include(scope);
            }
            for node in [key.0, key.1] {
                let raw = net.names.name(node);
                let root = raw.split_once(delimiter).map_or(raw, |(net, _)| net);
                let scope = if raw == "0" || net.defined.0.contains_key(raw) {
                    scopes.get(raw)
                } else {
                    scopes
                        .get(root)
                        .or_else(|| taps.get(&node).copied().flatten())
                };
                if let Some(scope) = scope {
                    incident.entry(key).or_default().include(scope);
                }
            }
        }
        let mut ranges = std::mem::take(&mut net.capacitor_owners)
            .into_iter()
            .peekable();
        let mut couplings = self.couplings.iter().peekable();
        let mut local = CapScopes::default();
        for i in 0..net.capacitors.len() {
            while let Some((_, scopes)) = ranges.next_if(|(start, _)| *start == i) {
                local = scopes;
            }
            let scopes = couplings
                .next_if(|(index, _)| *index == i)
                .and_then(|_| incident.get(&pair(i)))
                .unwrap_or(&local);
            if net
                .capacitor_owners
                .last()
                .map_or(!scopes.0.is_empty(), |(_, prev)| prev != scopes)
            {
                net.capacitor_owners.push((i, scopes.clone()));
            }
        }
    }

    fn match_couplings(&mut self, net: &mut Network) {
        if self.couplings.is_empty() {
            return;
        }
        self.coupling_scopes(net);
        // Equal parallel capacitors have distinct ordinals within a net.
        // Keep the first occurrence of each ordinal across incident nets.
        // Ground caps have no coupling index and never consume an ordinal.
        let mut counts = HashMap::new();
        let mut records = self.couplings.drain(..).peekable();
        let mut index = 0;
        let canonical = Network::canonical_node(&net.aliases);
        let labels = net.labels.as_mut().map(|l| &mut l.capacitors);
        retain_branches(
            &mut net.capacitors,
            &mut net.capacitor_owners,
            labels,
            |&mut (p, n, value)| {
                let record = records.next_if(|&(i, _)| i == index);
                index += 1;
                let Some((_, owner)) = record else {
                    return true;
                };
                let (p, n) = (canonical(p), canonical(n));
                let key = (p.min(n), p.max(n), value.to_bits());
                let (last, ordinal, kept) = counts.entry(key).or_insert((owner, 0usize, 0usize));
                if *last != owner {
                    *last = owner;
                    *ordinal = 0;
                }
                *ordinal += 1;
                if *ordinal <= *kept {
                    if let Some(map) = &mut net.wires {
                        map.mirror(index - 1);
                    }
                    return false;
                }
                *kept = *ordinal;
                true
            },
        );
    }

    // Resolve shorts after coupling deduplication and all declarations.
    // The root is chosen by a total order independent of union direction.
    fn merge_shorts(&mut self, net: &mut Network) {
        if self.shorts.is_empty() {
            return;
        }
        // Keep lumped owners and external port spellings ahead of internal
        // taps. Ground wins even if it was interned last.
        self.short_owners.extend(net.aliases.values().copied());
        let ground = net.names.get("0").copied();
        let external = |id| net.ports.contains(&id) && !self.instance_pins.contains(&id);
        let priority = |id| {
            (
                Some(id) != ground,
                !external(id),
                !self.short_owners.contains(&id),
                self.instance_pins.contains(&id),
                id,
            )
        };
        let mut parent: Vec<u32> = (0..net.names.len()).map(|i| i as u32).collect();
        for (a, b) in net.aliases.drain().chain(self.shorts.iter().copied()) {
            let p = find(&mut parent, a);
            let n = find(&mut parent, b);
            if priority(p) < priority(n) {
                parent[n as usize] = p;
            } else {
                parent[p as usize] = n;
            }
        }
        for i in 0..parent.len() {
            let id = i as u32;
            let canonical = find(&mut parent, id);
            if id != canonical {
                net.aliases.insert(id, canonical);
                // Pin bindings and RC endpoints are rewritten to the root,
                // but the host deck can still refer to each external port.
                // One branch per non-root port avoids loops from redundant shorts.
                if external(id) {
                    net.boundary_shorts.push((id, canonical));
                }
            }
        }
    }
}
pub fn run(args: Vec<String>) -> Result<()> {
    reduction::run(args)
}

impl Network {
    /// Collapse extraction taps only for reporting. The DC solve retains R.
    pub(crate) fn cap_owners(
        &self,
        schematic: &zams_solve::Circuit,
    ) -> Result<BTreeMap<String, String>> {
        let names = self.circuit_names();
        let mut parent: Vec<_> = (0..names.len() as u32).collect();
        let mut ids = BTreeMap::new();
        for (i, &name) in names.iter().enumerate() {
            if let Some(other) = ids.insert(name, i as u32) {
                parent[i] = other;
            }
        }
        for (p, n) in self
            .boundary_shorts
            .iter()
            .copied()
            .chain(self.resistors.iter().map(|&(p, n, _)| (p, n)))
        {
            let a = find(&mut parent, p);
            let b = find(&mut parent, n);
            parent[a as usize] = b;
        }
        let mut roots = BTreeMap::new();
        for (i, &name) in names.iter().enumerate() {
            if let Some(node) = schematic.node(name) {
                let root = find(&mut parent, i as u32);
                if let Some((old, first)) = roots.insert(root, (node, name)) {
                    if old != node {
                        return Err(format!(
                            "PEX resistance component joins schematic nets {first} and {name}"
                        )
                        .into());
                    }
                }
            }
        }
        for (i, &name) in names.iter().enumerate() {
            roots
                .entry(find(&mut parent, i as u32))
                .or_insert((zams_solve::GROUND, name));
        }
        Ok(names
            .iter()
            .enumerate()
            .map(|(i, &name)| (name.into(), roots[&find(&mut parent, i as u32)].1.into()))
            .collect())
    }

    pub(crate) fn capacitances(&self) -> impl Iterator<Item = (&str, &str, f64)> {
        let names = self.circuit_names();
        self.capacitors
            .iter()
            .map(move |&(p, n, c)| (names[p as usize], names[n as usize], c))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufWriter, Write};

    // Frozen outputs from e5fc8af9933f. Check the exported bytes as well as
    // internal IDs and pin boundaries that cannot be recovered from SPICE.
    fn fixture(ext: &str, input: &str, baseline: &str) -> Result<Network> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join(format!("fixture.{ext}"));
        std::fs::write(&path, input)?;
        let net = Network::load(&path)?;
        let mut spice = Vec::new();
        net.write_spice(&mut spice)?;
        assert_eq!(String::from_utf8(spice)?, baseline);
        Ok(net)
    }

    fn pin_fields(net: &Network) -> Vec<(u32, &str, &str, &str)> {
        net.pins
            .iter()
            .map(|p| {
                (
                    p.node,
                    p.instance.as_str(),
                    p.terminal.as_str(),
                    p.net.as_str(),
                )
            })
            .collect()
    }

    #[test]
    fn dspf_exact_baseline_parity() -> Result<()> {
        let net = fixture(
            "dspf",
            r"*|DIVIDER /
.SUBCKT cell IN
+ VSS Out
*|NET XU/ΣBus 0
*|P(IN I)
*|I(Tap\;A XU/R1 P)
R1   In	TAP\;a 2.5K ; inline
r2 tap\;A MID$1 3
C1 Mid$1 Vss 1.25f $ stray
C2 OUT 0 0
*|INSTANCE_SECTION
Rignored Vss OUT 22
*|GROUND_NET VSS
.ENDS",
            "R__zams_parasitic_0 in tap;a 2.5e3
R__zams_parasitic_1 tap;a mid$1 3e0
C__zams_parasitic_0 mid$1 0 1.25e-15
C__zams_parasitic_1 out 0 0e0
",
        )?;
        assert_eq!(
            net.ordered_names(),
            ["in", "tap;a", "mid$1", "vss", "out", "0"]
        );
        assert_eq!(net.ports, BTreeSet::from([0, 1, 4, 5]));
        assert_eq!(net.hierarchical_owners, BTreeSet::from(["xu/Σbus".into()]));
        assert_eq!(net.formal_ports, Some(vec![0, 5, 4]));
        assert_eq!(net.dspf_ground.as_deref(), Some("vss"));
        assert_eq!(net.divider, Some('/'));
        assert_eq!(net.aliases, HashMap::from([(3, 5)]));
        assert_eq!(net.name_bytes, 41);
        assert_eq!(pin_fields(&net), [(1, "xu/r1", "p", "xu/Σbus")]);
        assert!(net.circuit_aliases.is_empty());
        Ok(())
    }

    #[test]
    fn spef_ground_nets_use_zero_unless_the_host_has_a_terminal() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("rc.sp");
        let path = dir.0.join("caps.spef");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        std::fs::write(
            &path,
            "*C_UNIT 1 PF\n*NAME_MAP\n*1 VSS\n*GROUND_NETS *1\nVSSA\n\
             *POWER_NETS VDD\n*D_NET a 3\n*CAP\n1 a vss 1\n2 VSSA a 1\n3 a VDD 1\n*END",
        )?;
        for (extra, expected) in [
            (".param vss=1", "0"),
            ("Rret vss 0 1k", "vss"),
            ("Vret VSS 0 -1", "vss"),
        ] {
            std::fs::write(
                &host,
                format!("* RC\nV1 vdd 0 1\nR1 vdd a 1k\n{extra}\n.end"),
            )?;
            let deck = crate::deck::load_deck(&host, &flags)?;
            let caps = deck
                .parasitics
                .as_ref()
                .unwrap()
                .capacitances()
                .map(|(p, n, _)| (p, n))
                .collect::<Vec<_>>();
            assert_eq!(caps, [("a", expected), ("0", "a"), ("a", "vdd")]);
            let circuit = deck.circuit()?;
            assert_eq!(circuit.node("vss").is_some(), expected == "vss");
            circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
        }
        Ok(())
    }

    #[test]
    fn spef_ground_nets_preserve_hierarchical_return_resistance() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        let path = dir.0.join("return.spef");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        std::fs::write(
            &host,
            "* return\nV1 a 0 ac 1\n.subckt ret p\nRret vss 0 1k\n.ends\nX1 a ret\n\
             .alter literal return\n.subckt ret p\nRalt p 0 2k\n.ends\nRret X1/VSS 0 1k\n.end",
        )?;
        std::fs::write(
            &path,
            "*DIVIDER /\n*C_UNIT 1 PF\n*GROUND_NETS X1/VSS\n*D_NET a 1\n*CAP\n1 a X1/VSS 1\n*END",
        )?;
        let (cards, network) = crate::deck::load_inputs(&host, &flags, false, Some("ac"))?;
        let plan = crate::deck::DeckPlan::new(&cards, &flags, network)?;
        for (i, expected) in ["x1.vss", "x1/vss"].into_iter().enumerate() {
            let deck = plan.point(i, &Default::default())?;
            let caps = deck.parasitics.as_ref().unwrap().capacitances();
            assert!(caps.eq([("a", expected, 1e-12)]));
            let circuit = deck.circuit()?;
            assert!(circuit.node(expected).is_some());
            circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
        }
        Ok(())
    }

    #[test]
    fn spef_ground_nets_follow_alter_terminals_without_changing_the_base() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        let path = dir.0.join("return.spef");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        std::fs::write(
            &host,
            "* return\nV1 a 0 ac 1\n.temp 27 85\n.alter add return\nRret VSS 0 1k\n\
             .alter no return\n.param vss=1\n.end",
        )?;
        std::fs::write(
            &path,
            "*C_UNIT 1 PF\n*GROUND_NETS VSS\n*D_NET a 1\n*CAP\n1 a VSS 1\n*END",
        )?;
        for analysis in ["ac", "ac-sens"] {
            let (cards, network) = crate::deck::load_inputs(&host, &flags, false, Some(analysis))?;
            let plan = crate::deck::DeckPlan::new(&cards, &flags, network)?;
            for (i, expected) in ["0", "0", "vss", "vss", "0", "0"].into_iter().enumerate() {
                let deck = plan.point(i, &Default::default())?;
                if analysis == "ac-sens" {
                    let cap = deck.elements().iter().find(|e| e.kind == 'c').unwrap();
                    assert_eq!(cap.nodes, ["a", expected]);
                } else {
                    let caps = deck.parasitics.as_ref().unwrap().capacitances();
                    assert!(caps.eq([("a", expected, 1e-12)]));
                }
                let circuit = deck.circuit()?;
                assert_eq!(circuit.node("vss").is_some(), expected == "vss");
                circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
            }
        }
        Ok(())
    }

    #[test]
    fn spef_return_pin_binds_to_a_grounded_host_terminal() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("rc.sp");
        let path = dir.0.join("return.spef");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        std::fs::write(&host, "* return\nV1 mid 0 1\nR1 mid 0 1k\n.end")?;
        std::fs::write(
            &path,
            "*R_UNIT 1 OHM\n*GROUND_NETS VSS\n*D_NET VSS 0\n*CONN\n*I R1:n I\n\
             *RES\n1 VSS R1:n 10\n*END",
        )?;
        let circuit = crate::deck::load_deck(&host, &flags)?.circuit()?;
        let dc = circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
        assert!((dc[circuit.node("r1:n").unwrap().0] - 1. / 101.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn spef_exact_baseline_parity() -> Result<()> {
        let net = fixture(
            "spef",
            r"*SPEF
*DIVIDER |
*DELIMITER .
*BUS_DELIMITER [ ]
*R_UNIT 1 KOHM
*C_UNIT 1 FF
*NAME_MAP
*1 Xµ
*2 XLane.D\.N
*3 *1|*2
*4 A.B
*4294967296 DQ
*PORTS
*4294967296 I
*D_NET *4294967296 1:2:3
*CONN
*I *3 I
*I *1|X2.*4\[2\] O
*RES
1 *4294967296 *1|*2 1:1.25:2
2 *1|*2 *1|X2.*4\[2\] 0.5
*CAP
1 *3 1.5
2 *1|X2.*4\[2\] *1|NEXT.1 0.25
*END
*D_NET *1|NEXT 0
*CAP
1 *1|NEXT.1 *1|X2.*4\[2\] 0.25
2 *1|NEXT.1 GND 3
*END",
            "R__zams_parasitic_0 dq xµ|xlane.d.n 1.25e3
R__zams_parasitic_1 xµ|xlane.d.n xµ|x2.a.b[2] 5e2
C__zams_parasitic_0 xµ|xlane.d.n 0 1.5000000000000001e-15
C__zams_parasitic_1 xµ|x2.a.b[2] xµ|next.1 2.5e-16
C__zams_parasitic_2 xµ|next.1 0 3.0000000000000002e-15
",
        )?;
        assert_eq!(
            net.ordered_names(),
            ["dq", "xµ|xlane.d.n", "xµ|x2.a.b[2]", "0", "xµ|next.1"]
        );
        assert_eq!(net.ports, BTreeSet::from([0, 1, 2]));
        assert_eq!(net.hierarchical_owners, BTreeSet::from(["xµ|next".into()]));
        assert_eq!(net.formal_ports, None);
        assert_eq!(net.dspf_ground, None);
        assert_eq!(net.divider, Some('|'));
        assert!(net.aliases.is_empty());
        assert_eq!(net.name_bytes, 105);
        assert_eq!(
            pin_fields(&net),
            [(1, "xµ|xlane", "d.n", "dq"), (2, "xµ|x2", "a.b[2]", "dq")]
        );
        assert_eq!(
            net.circuit_aliases,
            HashMap::from([
                (1, "xµ|xlane%2ed%2en".into()),
                (2, "xµ|x2%2ea%2eb[2]".into())
            ])
        );
        Ok(())
    }

    #[test]
    fn spef_comments_preserve_quotes_and_mapped_paths() -> Result<()> {
        let net = fixture(
            "pex",
            r#"/* before the signature
Rignored x y 99
*/ *spef/* inline */"IEEE 1481-1998"
*DESIGN "a \"quoted\" // /* name"
*R_UNIT/* scale */1/* unit */OHM // /* not a block
*NAME_MAP
*1 Xtop
*2 Rload
*DEFINE *1 "a // cell
with /* markers */" /* ignore " and // */
*D_NET bus 0
*CONN
*I *1/*2:p I
*RES
1/*a*/bus /* multi
 *END
 */ *1/*2:p/*b*/5/*tail*/
*END"#,
            "R__zams_parasitic_0 bus xtop/rload:p 5e0\n",
        )?;
        assert_eq!(pin_fields(&net), [(0, "xtop/rload", "p", "bus")]);
        Ok(())
    }

    #[test]
    fn spef_numeric_comments_separate_tokens_without_hiding_mapped_paths() -> Result<()> {
        fixture(
            "spef",
            "*R_UNIT/*12 scale*/1/*42*/OHM
             *NAME_MAP *12 tap
             *D_NET bus 0 *RES
             1/*12 also a name*/bus/*99 across
             lines*/X/*12 5/*12 ohms*/
             2 X/*12/*123abc*/0 6/*77*/
             *END",
            "R__zams_parasitic_0 bus x/tap 5e0\n\
             R__zams_parasitic_1 x/tap 0 6e0\n",
        )?;
        Ok(())
    }

    #[test]
    fn spef_numeric_cap_records_preserve_physical_topology() -> Result<()> {
        for cards in [
            "*CAP 1 4 20 2\n2 4 3 7\n3 4 40 9\n*END",
            "*CAP\n1 4 20 2\n2 4 3 7\n3 4 40 9\n*END",
            "*CAP\n1 4 20 2.0\n2 4 3 7.0\n3 4 40 9.0\n*END",
        ] {
            let net = fixture(
                "spef",
                &format!("*C_UNIT 1 F\n*D_NET 4 18\n{cards}"),
                "C__zams_parasitic_0 4 20 2e0\nC__zams_parasitic_1 4 3 7e0\nC__zams_parasitic_2 4 40 9e0\n",
            )?;
            assert_eq!(net.ordered_names(), ["4", "20", "3", "40"]);
            assert_eq!(net.capacitors.len(), 3);
        }
        Ok(())
    }

    #[test]
    fn spef_complete_cap_lines_take_priority_over_consecutive_indices() -> Result<()> {
        for (first_node, cards) in [
            ("2", "*CAP\n1 2 20\n3 2 30 6\n*END"),
            ("10", "*CAP 1 10 20\n5 2 30 6 *END"),
            ("10", "*CAP\n1 10 20\n5 2 30 6 *END"),
        ] {
            let net = fixture(
                "spef",
                &format!("*C_UNIT 1 FF\n*D_NET {first_node} 26\n{cards}"),
                &format!(
                    "C__zams_parasitic_0 {first_node} 0 {:e}\nC__zams_parasitic_1 2 30 {:e}\n",
                    20. * 1e-15,
                    6. * 1e-15
                ),
            )?;
            assert_eq!(net.capacitors.iter().map(|c| c.2).sum::<f64>(), 26. * 1e-15);
        }
        Ok(())
    }

    #[test]
    fn spef_total_disambiguates_wrapped_integer_coupling_values() -> Result<()> {
        for cards in [
            "*CAP 1 10 20\n5 2 30 6\n*END",
            "*CAP\n1 10 20\n5 2 30 6 *END",
            "*CAP 1 10 20\n5 8 30 6 *END",
        ] {
            let net = fixture(
                "spef",
                &format!("*C_UNIT 1 F\n*D_NET n 11\n{cards}"),
                "C__zams_parasitic_0 10 20 5e0\nC__zams_parasitic_1 30 0 6e0\n",
            )?;
            assert_eq!(net.capacitors.iter().map(|c| c.2).sum::<f64>(), 11.);
        }
        fixture(
            "spef",
            "*C_UNIT 1 FF *D_NET n 13 *CAP 1 a b 2\n2 10 20\n5 3 30 6 *END",
            &format!(
                "C__zams_parasitic_0 a b {:e}\nC__zams_parasitic_1 10 20 {:e}\nC__zams_parasitic_2 30 0 {:e}\n",
                2. * 1e-15, 5. * 1e-15, 6. * 1e-15
            ),
        )?;
        Ok(())
    }

    #[test]
    fn spef_wrapped_coupling_uses_total_through_section_boundary() -> Result<()> {
        let net = fixture(
            "spef",
            "*C_UNIT 1 F *R_UNIT 1 OHM *D_NET n 45 *CAP
             1 10 20
             5 2 30 6
             3 40 7
             4 50 8
             5 60 9
             6 70 10 *RES 1 10 30 2 *END",
            "R__zams_parasitic_0 10 30 2e0\n\
             C__zams_parasitic_0 10 20 5e0\n\
             C__zams_parasitic_1 30 0 6e0\n\
             C__zams_parasitic_2 40 0 7e0\n\
             C__zams_parasitic_3 50 0 8e0\n\
             C__zams_parasitic_4 60 0 9e0\n\
             C__zams_parasitic_5 70 0 1e1\n",
        )?;
        assert_eq!(net.names.len(), 8);
        assert_eq!(net.capacitors.len(), 6);
        assert_eq!(net.capacitors.iter().map(|c| c.2).sum::<f64>(), 45.);
        Ok(())
    }

    #[test]
    fn spef_exhaustive_layout_search_rejects_wrong_total() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("short.spef");
        // The only possible totals are 20 + 6 and 5 + 6.
        std::fs::write(&path, "*C_UNIT 1 F *D_NET n 12 *CAP 1 10 20 5 2 30 6 *END")?;
        let err = Network::load(&path).err().unwrap();
        assert!(
            err.to_string().contains("invalid SPEF CAP records"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn spef_exhausted_layout_search_rejects_wrong_total() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("ambiguous.spef");
        // Every 3/4-field split is valid, but even all triples fall short.
        let caps = "1 2 1 ".repeat(40);
        std::fs::write(&path, format!("*C_UNIT 1 F *D_NET n 100 *CAP {caps} *END"))?;
        let err = Network::load(&path).err().unwrap();
        assert!(
            err.to_string().contains("invalid SPEF CAP records"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn spef_buffered_cap_lookahead_obeys_record_budget() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("large.spef");
        let node = "a".repeat(1 << 19);
        let caps = format!("1 2 1 2 3 1 3 {node} 1 4 {node} 1");
        std::fs::write(&path, format!("*C_UNIT 1 F *D_NET n 4 *CAP {caps} *END"))?;
        let err = Network::load(&path).err().unwrap();
        assert!(
            err.to_string()
                .contains("SPEF record exceeds memory budget"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn spef_wrapped_value_precedes_long_numeric_suffix() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("numeric.spef");
        let mut text = String::from("*C_UNIT 1 F *D_NET n 1004 *CAP 1 10 20\n5 2 30 1\n");
        for i in 3..=1000 {
            text.push_str(&format!("{i} 30 1\n"));
        }
        text.push_str("*END");
        std::fs::write(&path, text)?;
        let net = Network::load(&path)?;
        assert_eq!(net.capacitors.len(), 1000);
        assert_eq!(net.ordered_names(), ["10", "20", "30", "0"]);
        assert_eq!(net.capacitors[0], (0, 1, 5.));
        Ok(())
    }

    #[test]
    fn spef_numeric_cap_nodes_can_cross_lines() -> Result<()> {
        for cards in ["1 10 5\n2\n20 6", "1 10 5 2 20 6", "1 10 5\n8\n20 6"] {
            fixture(
                "spef",
                &format!("*C_UNIT 1 F *D_NET n 11 *CAP {cards} *END"),
                "C__zams_parasitic_0 10 0 5e0\n\
                 C__zams_parasitic_1 20 0 6e0\n",
            )?;
        }
        for cards in [
            "1 10 20\n5.0 2 30 6",
            "\n1 10 20\n5.0 2 30 6",
            "1 10 20 5\n2\n30 6",
            "1 10 20 5 2 30 6",
        ] {
            fixture(
                "spef",
                &format!("*C_UNIT 1 F *D_NET n 11 *CAP {cards} *END"),
                "C__zams_parasitic_0 10 20 5e0\n\
                 C__zams_parasitic_1 30 0 6e0\n",
            )?;
        }
        fixture(
            "spef",
            "*C_UNIT 1 F *D_NET n 15 *CAP 1 1 5 2 2 4 3 3 3 4 4 2 5 5 1 6 6 0 *END",
            "C__zams_parasitic_0 1 0 5e0\n\
             C__zams_parasitic_1 2 0 4e0\n\
             C__zams_parasitic_2 3 0 3e0\n\
             C__zams_parasitic_3 4 0 2e0\n\
             C__zams_parasitic_4 5 0 1e0\n\
             C__zams_parasitic_5 6 0 0e0\n",
        )?;
        fixture(
            "spef",
            "*C_UNIT 1 F *D_NET n 11 *CAP 1 10 20\n2 2 30 40 9 *END",
            "C__zams_parasitic_0 10 20 2e0\n\
             C__zams_parasitic_1 30 40 9e0\n",
        )?;
        Ok(())
    }

    #[test]
    fn spef_unclosed_block_reports_opening_line() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("comment.spef");
        std::fs::write(
            &file,
            "*R_UNIT 1 OHM\n*D_NET n 0 *RES 1 n m 1 *END /*\nmore",
        )?;
        let err = Network::load(&file).err().expect("unclosed comment");
        assert!(
            err.to_string()
                .contains(":2: unterminated SPEF block comment"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn spef_free_format_records_cross_lines() -> Result<()> {
        let net = fixture(
            "spef",
            "*SPEF\n\"IEEE 1481-1998\" *R_UNIT\n1\nKOHM *C_UNIT 1\nF
*DIVIDER\n/ *BUS_DELIMITER [\n] *DELIMITER\n:
*NAME_MAP *1\nA *2 B *3\nRload
*PORTS *1\nI *C 0\n1 *2 O
*D_NET\n*1\n6 *V\n1 *CONN *P\n*1 I *I\n*3:p\nI *C\n3 7 *D load
*CAP 1\n*1\n1:2:3 2 *1\n*2\n3
3 *3:p // ground cap
1
*RES 1 *1\n*3:p\n1 2\n*3:p *2\n2 *END",
            "R__zams_parasitic_0 a rload:p 1e3\n\
             R__zams_parasitic_1 rload:p b 2e3\n\
             C__zams_parasitic_0 a 0 2e0\n\
             C__zams_parasitic_1 a b 3e0\n\
             C__zams_parasitic_2 rload:p 0 1e0\n",
        )?;
        assert_eq!(pin_fields(&net), [(2, "rload", "p", "a")]);
        assert_eq!(net.ports, BTreeSet::from([0, 1, 2]));
        Ok(())
    }

    #[test]
    fn spef_shorts_merge_transitively_before_stamping() -> Result<()> {
        for shorts in [
            "2 x y 0\n3 y Rload:p 0:0:1\n4 in x 0\n5 y in 0",
            "2 in y 0\n3 x in 0\n4 Rload:p y 0:0:1\n5 y x 0",
        ] {
            let net = fixture(
                "spef",
                &format!(
                    "*R_UNIT 1 OHM *C_UNIT 1 F
*D_NET in 6
*CONN *I Rload:p I *P in I
*CAP
1 x 1
2 y Rload:p 2
3 x out 3
*RES
1 y out 10
{shorts}
6 x in 20
7 out ret 30
8 ret GND 0
*END
*D_NET out 3 *CAP 1 out x 3 *END"
                ),
                "R__zams_parasitic_0 in out 1e1\n\
                 R__zams_parasitic_1 out 0 3e1\n\
                 C__zams_parasitic_0 in 0 1e0\n\
                 C__zams_parasitic_1 in out 3e0\n",
            )?;
            let input = net.names["in"];
            for node in ["rload:p", "x", "y"] {
                assert_eq!(net.aliases[&net.names[node]], input);
            }
            assert_eq!(net.aliases[&net.names["ret"]], net.names["0"]);
            assert_eq!(net.ports, BTreeSet::from([input]));
            assert_eq!(pin_fields(&net), [(input, "rload", "p", "in")]);
            let mut builder = CircuitBuilder::new();
            net.stamp(&mut builder)?;
            builder.build()?;
        }
        Ok(())
    }

    #[test]
    fn spef_external_shorts_drive_host_ports_and_ground() -> Result<()> {
        use zams_solve::{linear::Backend, Source, GROUND};

        // There are no finite RC branches left after merging. The host
        // connections must still see both the short and the grounded port.
        let net = fixture(
            "spef",
            "*R_UNIT 1 OHM *PORTS in I out.v O
             *D_NET in 0 *CONN *P ret B
             *RES 1 in mid 0 2 mid out.v 0 3 out.v in 0
             4 ret GND 0 5 0 ret 0 *END",
            "V__zams_parasitic_0 out.v in 0\n\
             V__zams_parasitic_1 ret 0 0\n",
        )?;
        let mut builder = CircuitBuilder::new();
        let input = builder.node("in");
        let out = builder.node("out%2ev");
        let ret = builder.node("ret");
        builder.voltage(input, GROUND, Source::Dc(2.));
        builder.resistor(out, ret, 1000.);
        builder.resistor(ret, GROUND, 1000.);
        net.stamp(&mut builder)?;
        let circuit = builder.build()?;
        assert!(circuit.node("mid").is_none());
        circuit.set_osdi_workers(1);
        let serial = circuit.dc(0., &Backend::Auto)?;
        assert_eq!(serial[out.0], 2.);
        assert_eq!(serial[ret.0], 0.);
        circuit.set_osdi_workers(20);
        let parallel = circuit.dc(0., &Backend::Auto)?;
        assert!(serial
            .iter()
            .map(|x| x.to_bits())
            .eq(parallel.iter().map(|x| x.to_bits())));
        Ok(())
    }

    #[test]
    fn capacitance_underflow_is_distinct_from_explicit_zero() -> Result<()> {
        for token in [
            "1e-999",
            "-1e-999:1:2",
            "0:1e-999:2",
            "0:0:1e-999",
            "1e-310",
        ] {
            assert!(spef_value(token, 1e-15, false).is_err(), "{token}");
        }
        assert_eq!(spef_value("0:0.00e-999:1", 1e-15, false)?, 0.);
        let mut net = Network::default();
        let mut state = DspfState::default();
        assert!(dspf("C1 a b 1e-999", &mut state, &mut net, 1).is_err());
        dspf("C2 a b 0e-999", &mut state, &mut net, 1)?;
        assert_eq!(net.capacitors.len(), 1);
        Ok(())
    }

    #[test]
    fn spef_routing_attribute_takes_one_field() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("routing.spef");
        for suffix in ["", " 1", " 1 extra"] {
            std::fs::write(
                &path,
                format!("*R_UNIT 1 OHM\n*D_NET N 0 *V{suffix}\n*RES 1 N M 5\n*END"),
            )?;
            let result = Network::load(&path);
            if suffix == " 1" {
                assert_eq!(result?.resistors.len(), 1);
            } else {
                let err = result.err().expect("invalid routing attribute");
                assert!(
                    err.to_string().contains(":2: unexpected *D_NET fields"),
                    "{err}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn spef_only_exact_zero_resistances_are_shorts() -> Result<()> {
        for invalid in ["-1", "1e-999", "-1e-999", "1e-320", "0:0:NaN", "0:0:1k"] {
            assert!(spef_value(invalid, 1., true).is_err(), "{invalid}");
        }
        assert_eq!(spef_value("0:0.0e-20:1", 1., true)?, 0.);
        assert_eq!(spef_value("0:1:2", 1., true)?, 1.);
        let mut net = Network::default();
        assert!(dspf("R1 a b 0", &mut DspfState::default(), &mut net, 1).is_err());
        Ok(())
    }

    #[test]
    fn spef_coupling_resolves_nested_scopes_and_equal_peers() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("nested.spef");
        std::fs::write(
            &path,
            "*DIVIDER | *DELIMITER : *C_UNIT 1 FF *R_UNIT 1 OHM
            *D_NET x1|n 30 *CAP 1 x1|n tap 10 2 x1|n x10|n 10 3 x1|n 10 *END
            *D_NET x1|x2|n 10 *RES 1 x1|x2|n tap 10 *END
            *D_NET x10|n 10 *END",
        )?;
        let net = Network::load(&path)?;
        let mut m = BTreeMap::from([("x1".into(), 4.), ("x1.x2".into(), 2.), ("x10".into(), 4.)]);
        let scales = |m: &BTreeMap<String, f64>| {
            net.branch_multipliers(false, m)
                .map(|branch| branch.map(|(_, m)| m))
                .collect::<Result<Vec<_>>>()
        };
        assert_eq!(scales(&m)?, [2., 4., 4.]);
        m.remove("x10");
        assert!(scales(&m).unwrap_err().to_string().contains("x10 (m=1)"));
        Ok(())
    }

    #[test]
    fn spef_matches_late_pin_mirrors_before_shorting_distinct_taps() -> Result<()> {
        fixture(
            "spef",
            "*C_UNIT 1 F *R_UNIT 1 OHM
             *D_NET a 11 *CONN *I X1:p I
             *CAP 1 X1:p X2:n 2 2 a 4 3 a b 2 4 a tap 3 *END
             *D_NET b 13 *CONN *I X2:n I
             *CAP 1 b a 2 2 X2:n a 2 3 b X1:p 2 4 b a 3 5 b 4 *END
             *D_NET wire 0 *RES 1 tap b 0 *END",
            "C__zams_parasitic_0 a b 2e0\n\
             C__zams_parasitic_1 a 0 4e0\n\
             C__zams_parasitic_2 a b 2e0\n\
             C__zams_parasitic_3 a b 3e0\n\
             C__zams_parasitic_4 b a 2e0\n\
             C__zams_parasitic_5 b a 3e0\n\
             C__zams_parasitic_6 b 0 4e0\n",
        )?;
        Ok(())
    }

    #[test]
    fn spef_shorts_compose_with_late_lumped_aliases() -> Result<()> {
        let net = fixture(
            "spef",
            "*R_UNIT 1 OHM *D_NET n 0 *RES 1 tap X1:p 0 2 other tap 5 *END
             *D_NET wire 0 *CONN *I X1:p I *END",
            "R__zams_parasitic_0 other wire 5e0\n",
        )?;
        assert_eq!(net.pins[0].node, net.names["wire"]);
        let net = fixture(
            "spef",
            "*R_UNIT 1 OHM *D_NET n 0 *RES 1 a b 0 2 b 0 0 *END",
            "",
        )?;
        assert_eq!(net.aliases[&net.names["a"]], net.names["0"]);
        assert_eq!(net.aliases[&net.names["b"]], net.names["0"]);
        Ok(())
    }

    #[test]
    fn dspf_short_and_long_names_share_ids_across_scanners() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("mixed.dspf");
        let a = "A".repeat(128);
        let b = "B".repeat(129);
        std::fs::write(
            &path,
            format!(
                "r1\t{a}  {b} 1k\nC1 {}\x0b{} 2f\nR2 µZ µz 3",
                b.to_ascii_lowercase(),
                a.to_ascii_lowercase()
            ),
        )?;
        let net = Network::load(&path)?;
        assert_eq!(net.resistors, [(0, 1, 1000.), (2, 2, 3.)]);
        assert_eq!(net.capacitors, [(1, 0, 2e-15)]);
        assert_eq!(net.names["µz"], 2);
        assert_eq!(net.name_bytes, 128 + 129 + "µz".len());
        Ok(())
    }

    #[test]
    fn spef_scratch_preserves_expansion_limit_and_pin_offsets() -> Result<()> {
        let mut spef = Spef::default();
        let mut scratch = String::new();
        spef.names
            .insert("*1".into(), ("X".repeat((1 << 20) - 2), None));
        assert_eq!(spef.expand("A/*1", &mut scratch)?.0.len(), 1 << 20);
        assert_eq!(
            spef.expand("AB/*1", &mut scratch).unwrap_err().to_string(),
            "expanded SPEF name exceeds memory budget"
        );
        // A mapped pin carries its byte offset even when a later colon is literal.
        spef.names
            .insert("*2".into(), ("µ:A:B".into(), Some("µ".len())));
        assert_eq!(spef.expand("*2", &mut scratch)?, ("µ:A:B", Some(2)));
        assert_eq!(spef.expand("X/*2", &mut scratch)?, ("X/µ:A:B", Some(4)));
        assert_eq!(spef.expand("X:*2", &mut scratch)?, ("X:µ:A:B", Some(1)));
        assert_eq!(spef.expand("*2/Y", &mut scratch)?, ("µ:A:B/Y", None));
        Ok(())
    }

    #[test]
    fn spef_rc_rejects_spice_suffixes_in_every_corner() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("strict.spef");
        for value in ["1k", "1p:2:3", "1:2f:3", "1:2:3m"] {
            std::fs::write(
                &path,
                format!("*C_UNIT 1 FF\n*D_NET N 0\n*CAP\n1 N {value}\n*END"),
            )?;
            let err = Network::load(&path).err().expect("accepted SPICE suffix");
            assert!(err.to_string().contains(":4: invalid SPEF value"), "{err}");
        }
        Ok(())
    }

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
        let mut state = DspfState::default();
        for record in [
            "*|NET n 0",
            "*|P(n(2)) // external",
            "*|i(tap R1 P) // device (output)",
        ] {
            dspf(record, &mut state, &mut net, 1)?;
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
            let mut w = BufWriter::new(std::fs::File::create(&path).unwrap());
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
