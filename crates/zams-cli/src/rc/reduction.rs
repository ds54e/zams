use super::{underflowed, BranchId, Import, Network, LITERAL_DIVIDER, LITERAL_SLASH};
use crate::{expr::scalar, parse_flags, Result, Scratch};
use std::{
    borrow::Cow,
    collections::{BTreeMap, HashMap, HashSet},
    fs,
    io::{BufWriter, Write},
    path::Path,
};
use zams_solve::ticer::{reduce, Branch, Edge, Verification};

const INLINE_REDUCTION_RTOL: f64 = 1e-4;

const HELP: &str = "Usage: zams pdk rc --netlist FILE.dspf|FILE.spef [--reduce OUT.dspf [OPTIONS]]
Without --reduce, --subckt-out or --sprim-order, report node, resistor and capacitor counts.

  --reduce FILE.dspf  Write a port-preserving reduced extraction
  --ports A,B,...     Additional terminals to preserve (required for unannotated RC)
  --fmax HZ           Positive band edge (default 1e9 Hz)
  --rtol VALUE        Maximum row-relative port admittance error (>= 0, default 0.01)
  --threads N         Reduction workers, 1 through 20 (default 20)

Use --rtol 0 for exact structural reduction (mode=exact_structural).
This mode merges parallel branches and eliminates internal nodes only when
the measured relative error is zero at 0.001, 0.01, 0.1 and 1 times fmax.
Positive tolerances (mode=ticer) allow up to --rtol error at each check.
Above 512 signal ports, TICER checks each approximate pivot at fmax and
estimates global errors with 16 fixed voltage probes (verification=sampled16).
If no candidate passes, TICER keeps the original network with parallel
branches merged. The summary includes the worst checked error (max_relative_error).";

pub(super) fn escape(name: &str, divider: char) -> Cow<'_, str> {
    if !name.contains(['\\', '$', ';', LITERAL_DIVIDER, LITERAL_SLASH]) {
        return Cow::Borrowed(name);
    }
    let mut escaped = String::with_capacity(name.len());
    for c in name.chars() {
        if matches!(c, '\\' | '$' | ';' | LITERAL_DIVIDER | LITERAL_SLASH) {
            escaped.push('\\');
        }
        escaped.push(match c {
            LITERAL_SLASH => '/',
            LITERAL_DIVIDER => divider,
            _ => c,
        });
    }
    Cow::Owned(escaped)
}

// Group zero holds records preceding the first *|NET. Owner names are
// metadata, so declaring a net alone never allocates an electrical unknown.
#[derive(Default)]
pub(super) struct Dspf {
    groups: Vec<Net>,
    indices: HashMap<String, usize>,
    current: usize,
    pub(super) records: usize,
}

#[derive(Default)]
struct Net {
    name: String,
    capacitance: String,
    annotations: Vec<Annotation>,
    branches: Vec<BranchId>,
}

enum Annotation {
    // Keep the declared spelling even if a late ground declaration maps
    // the electrical endpoint to zero. Instance pins use the resolved node.
    Port(u32, String),
    Pin(usize, String),
}

impl Dspf {
    pub(super) fn new() -> Self {
        Self {
            groups: vec![Net::default()],
            ..Self::default()
        }
    }

    pub(super) fn begin(&mut self, name: &str, capacitance: &str) {
        if let Some(&index) = self.indices.get(name) {
            self.current = index;
            return;
        }
        self.current = self.groups.len();
        self.indices.insert(name.into(), self.current);
        self.groups.push(Net {
            name: name.into(),
            capacitance: capacitance.into(),
            ..Net::default()
        });
        self.records += 1;
    }

    pub(super) fn port(&mut self, node: u32, fields: String) {
        self.groups[self.current]
            .annotations
            .push(Annotation::Port(node, fields));
        self.records += 1;
    }

    pub(super) fn pin(&mut self, index: usize, fields: String) {
        self.groups[self.current]
            .annotations
            .push(Annotation::Pin(index, fields));
    }

    // Capture pin sites before short and lumped-pin resolution rewrites
    // the electrical node IDs. The archive is authoritative for presence.
    pub(super) fn spef_annotations(&mut self, n: &Network) {
        for owner in &n.hierarchical_owners {
            if n.names.contains_key(owner) {
                self.begin(owner, "0");
            }
        }
        for (i, pin) in n.pins.iter().enumerate() {
            self.begin(&pin.net, "0");
            let fields = match n.coordinates.get(n.names.name(pin.node)) {
                Some([x, y]) => format!("B 0 {x} {y}"),
                // Preserve the legacy v1 DSPF pin card. Never read its
                // padding as a measurement.
                None if n.coordinates.is_empty() => "B 0 0 0".into(),
                None => "B".into(),
            };
            self.pin(i, fields);
        }
    }

    pub(super) fn branch(&mut self, branch: BranchId) {
        if self.current != 0 {
            self.groups[self.current].branches.push(branch);
        }
    }

    fn write(&self, n: &Network, mut out: impl Write, names: &[Cow<'_, str>]) -> Result<()> {
        let divider = n.divider.unwrap_or('/');
        for group in &self.groups {
            if !group.name.is_empty() {
                writeln!(
                    out,
                    "*|NET {} {}",
                    escape(&group.name, divider),
                    escape(&group.capacitance, divider)
                )?;
            }
            for record in &group.annotations {
                let fields = match record {
                    Annotation::Port(node, fields) => {
                        write!(out, "*|P ({}", names[*node as usize])?;
                        fields
                    }
                    Annotation::Pin(index, fields) => {
                        let pin = &n.pins[*index];
                        write!(
                            out,
                            "*|I ({} {} {}",
                            names[pin.node as usize],
                            escape(&pin.instance, divider),
                            escape(&pin.terminal, divider)
                        )?;
                        fields
                    }
                };
                if !fields.is_empty() {
                    write!(out, " {}", escape(fields, divider))?;
                }
                writeln!(out, ")")?;
            }
            for &branch in &group.branches {
                n.write_branch(&mut out, names, super::BOUNDARY_SHORT, branch)?;
            }
        }
        Ok(())
    }
}

// Resolve ownership against the canonical graph, after ground aliases but
// before merging parallels. New fill edges inherit a non-ground endpoint.
#[derive(Default)]
struct Owners {
    edges: HashMap<(char, u32, u32), usize>,
    nodes: Vec<usize>,
}

impl Owners {
    fn collect(layout: &mut Dspf, n: &Network) -> Self {
        let mut owners = Self {
            nodes: vec![0; n.names.len()],
            ..Self::default()
        };
        let canonical = Network::canonical_node(&n.aliases);
        let ground = n.names.get("0").copied();
        for (index, group) in layout.groups.iter().enumerate().skip(1) {
            if let Some(&id) = n.names.get(&group.name) {
                owners.nodes[canonical(id) as usize] = index;
            }
            for annotation in &group.annotations {
                let id = match annotation {
                    Annotation::Port(id, _) => canonical(*id),
                    Annotation::Pin(i, _) => n.pins[*i].node,
                };
                owners.nodes[id as usize] = index;
            }
        }
        for (index, group) in layout.groups.iter_mut().enumerate().skip(1) {
            for branch in group.branches.drain(..) {
                let key @ (_, i, j) = branch.key(n);
                owners.edges.entry(key).or_insert(index);
                for id in [i, j] {
                    if owners.nodes[id as usize] == 0 {
                        owners.nodes[id as usize] = index;
                    }
                }
            }
        }
        if let Some(id) = ground {
            owners.nodes[id as usize] = 0;
        }
        owners
    }

    fn assign(self, layout: &mut Dspf, n: &Network) {
        for branch in n.branches() {
            let key @ (_, i, j) = branch.key(n);
            let owner = self.edges.get(&key).copied().unwrap_or_else(|| {
                let a = self.nodes[i as usize];
                if a != 0 {
                    a
                } else {
                    self.nodes[j as usize]
                }
            });
            layout.groups[owner].branches.push(branch);
        }
    }
}

impl BranchId {
    fn key(self, n: &Network) -> (char, u32, u32) {
        let (kind, (p, q)) = match self {
            Self::Short(i) => ('S', n.boundary_shorts[i]),
            Self::Resistor(i) => ('R', (n.resistors[i].0, n.resistors[i].1)),
            Self::Capacitor(i) => ('C', (n.capacitors[i].0, n.capacitors[i].1)),
        };
        (kind, p.min(q), p.max(q))
    }
}

impl Network {
    pub(super) fn reduction_port(&self, name: &str) -> Result<u32> {
        let name = if name.eq_ignore_ascii_case("gnd") && !self.names.contains_key("gnd") {
            "0"
        } else {
            name
        };
        // Accept the escaped extraction key or a flat SPICE spelling
        // when the corresponding hierarchy does not exist.
        let key = name.to_ascii_lowercase();
        let id = self
            .names
            .get(&key)
            .or_else(|| {
                let divider = self.divider.unwrap_or('/');
                let literal = if key.contains('\\') {
                    super::dspf_record(&key, &mut None, 0, divider, None, None).into_owned()
                } else {
                    key.chars()
                        .map(|c| super::protected(c, divider).unwrap_or(c))
                        .collect()
                };
                self.names.get(&literal)
            })
            .ok_or_else(|| format!("--ports: unknown reduction port {name}"))?;
        Ok(Self::canonical_node(&self.aliases)(*id))
    }

    pub(super) fn add_reduction_ports(&mut self, ports: &str) -> Result<()> {
        let mut exported: std::collections::BTreeSet<_> =
            self.formal_ports.iter().flatten().copied().collect();
        // An existing formal may be requested once. Distinct SPEF terminals
        // joined by an ideal short still need separate external spellings.
        let mut requested = HashSet::new();
        for name in ports.split(',') {
            let name = name.trim();
            let id = self.reduction_port(name)?;
            if !requested.insert(id) {
                return Err(format!("--ports: duplicate reduction port {name}").into());
            }
            self.ports.insert(id);
            if let Some(formals) = &mut self.formal_ports {
                if exported.insert(id) {
                    formals.push(id);
                }
            }
        }
        Ok(())
    }
}

impl Network {
    pub(crate) fn branch_count(&self) -> usize {
        self.resistors.len() + self.capacitors.len()
    }

    /// Build a separate stamping network for this point. Resolve extraction
    /// aliases before interning host nodes, and preserve the original network
    /// for hierarchy binding at subsequent sweep points.
    pub(crate) fn inline_reduction<'a>(
        extraction: Option<&Self>,
        multipliers: &BTreeMap<String, f64>,
        passives: impl Iterator<Item = (&'a zams_solve::SpiceElement, f64)>,
        protected: &HashSet<&str>,
        fmax: f64,
        workers: usize,
        rejected_clamps: Option<&mut usize>,
    ) -> Result<Option<(Self, usize)>> {
        let mut net = Self::default();
        let mut pending = HashSet::new();
        if let Some(rc) = extraction {
            let ids = rc
                .circuit_names()
                .into_iter()
                .map(|name| net.intern(name))
                .collect::<Result<Vec<_>>>()?;
            let id = |i: u32| ids[i as usize];
            pending.extend(rc.unbound_endpoints(|_| false).map(id));
            net.wires = rc
                .wires
                .as_ref()
                .map(|map| map.for_inline(&ids, rc, multipliers))
                .transpose()?;
            net.ports.extend(rc.ports.iter().copied().map(id));
            for pin in &rc.pins {
                net.ports.insert(id(pin.node));
                if let Some(&owner) = rc.names.get(&pin.net) {
                    net.ports.insert(id(owner));
                }
            }
            net.ports.extend(
                rc.hierarchical_owners
                    .iter()
                    .filter_map(|n| rc.names.get(n).copied())
                    .map(id),
            );
            for &(a, b) in &rc.boundary_shorts {
                net.ports.extend([id(a), id(b)]);
                net.boundary_shorts.push((id(a), id(b)));
            }
            // TICER mixes branches from different scopes, including host
            // passives. Apply each multiplier before building that graph.
            for resistor in [true, false] {
                for branch in rc.branch_multipliers(resistor, multipliers) {
                    let ((a, b, value), m) = branch?;
                    let scale = if resistor { m.recip() } else { m };
                    net.add(resistor, id(a), id(b), Self::scaled_value(value, scale)?)?;
                }
            }
        }
        for (e, value) in passives {
            let a = net.intern(&e.nodes[0])?;
            let b = net.intern(&e.nodes[1])?;
            pending.remove(&a);
            pending.remove(&b);
            net.add(e.kind == 'r', a, b, value)?;
        }
        // Only the builder can confirm contacts on devices outside this
        // passive graph. Keep the original extraction for that check.
        if !pending.is_empty() {
            return Ok(None);
        }
        net.reduce_for_stamp(protected, fmax, workers, rejected_clamps)
    }

    fn reduce_for_stamp(
        mut self,
        protected: &HashSet<&str>,
        fmax: f64,
        workers: usize,
        rejected_clamps: Option<&mut usize>,
    ) -> Result<Option<(Self, usize)>> {
        self.noise_ticer = rejected_clamps.is_some();
        let count = self.reduce_graph(protected, fmax, workers, rejected_clamps)?;
        Ok((count > 0).then_some((self, count)))
    }

    pub(super) fn apply_reduction(
        &mut self,
        protected: &HashSet<&str>,
        fmax: f64,
        workers: usize,
    ) -> Result<usize> {
        self.reduce_graph(protected, fmax, workers, None)
    }

    fn reduce_graph(
        &mut self,
        protected: &HashSet<&str>,
        fmax: f64,
        workers: usize,
        rejected_clamps: Option<&mut usize>,
    ) -> Result<usize> {
        let mut fixed = std::mem::take(&mut self.ports);
        let mut sum_g = vec![0.; self.names.len()];
        let mut edges = Vec::with_capacity(self.resistors.len() + self.capacitors.len());
        for &(a, b, r) in &self.resistors {
            if a != b {
                let g = r.recip();
                sum_g[a as usize] += g;
                sum_g[b as usize] += g;
                edges.push((a, b, Branch { g, c: 0. }));
            }
        }
        for &(a, b, c) in &self.capacitors {
            if a != b && c > 0. {
                edges.push((a, b, Branch { g: 0., c }));
            } else if c == 0. && self.wires.is_some() {
                // Preserve a wire tangent even when there is no forward stamp.
                fixed.extend([a, b]);
            }
        }
        let ground = self.names.get("0").copied();
        for (i, name) in self.circuit_names().into_iter().enumerate() {
            // Count only real incident conductance. Cap-only and floating
            // charge storage nodes must remain observable even at high fmax.
            if sum_g[i] < 1e-9 || crate::protected_node(protected, name) {
                fixed.insert(i as u32);
            }
        }
        if let Some(id) = ground {
            fixed.remove(&id);
        }
        if fixed.is_empty() || fixed.len() + usize::from(ground.is_some()) == self.names.len() {
            return Ok(0);
        }
        let ports: Vec<_> = fixed.into_iter().collect();
        let (result, pullback) = if self.wires.is_some() {
            let reduce = if rejected_clamps.is_some() {
                zams_solve::ticer::reduce_for_noise_with_pullback
            } else {
                zams_solve::ticer::reduce_with_pullback
            };
            let (result, tape) = reduce(
                self.names.len(),
                &edges,
                &ports,
                ground,
                fmax,
                INLINE_REDUCTION_RTOL,
                workers,
            )?;
            (result, Some(tape))
        } else {
            let reduce = if rejected_clamps.is_some() {
                zams_solve::ticer::reduce_for_noise
            } else {
                reduce
            };
            (
                reduce(
                    self.names.len(),
                    &edges,
                    &ports,
                    ground,
                    fmax,
                    INLINE_REDUCTION_RTOL,
                    workers,
                )?,
                None,
            )
        };
        if let Some(rejected) = rejected_clamps {
            *rejected = result.rejected_clamps;
        }
        if result.eliminated == 0 {
            return Ok(0);
        }
        // A fixed port can lose its last incident edge when an entire
        // dangling star disappears. Network::stamp allocates only live
        // endpoints, so retain the original in that case.
        let mut live = vec![false; self.names.len()];
        for &(a, b, _) in &result.edges {
            live[a as usize] = true;
            live[b as usize] = true;
        }
        let mut lost = vec![false; self.names.len()];
        for i in ports {
            lost[i as usize] = !live[i as usize];
        }
        if edges
            .iter()
            .any(|&(a, b, _)| lost[a as usize] || lost[b as usize])
        {
            return Ok(0);
        }
        if let (Some(map), Some(tape)) = (&mut self.wires, pullback) {
            // Zero capacitors do not enter TICER. Their endpoints were
            // protected, so seed the missing tangent directly.
            let pairs = result
                .edges
                .iter()
                .map(|&(i, j, _)| (i, j))
                .chain(
                    self.capacitors
                        .iter()
                        .filter(|b| b.2 == 0.)
                        .map(|&(i, j, _)| (i, j)),
                )
                .collect();
            map.reduction = Some((tape, pairs));
        }
        self.install_reduction(result.edges, &[])?;
        Ok(result.eliminated)
    }

    // Install in reducer order. Only exact DSPF export supplies a sorted
    // table of resistances that would change on a double reciprocal.
    fn install_reduction(
        &mut self,
        edges: Vec<Edge>,
        original_r: &[((u32, u32), f64)],
    ) -> Result<()> {
        self.resistors.clear();
        self.capacitors.clear();
        self.resistor_owners.clear();
        self.capacitor_owners.clear();
        for (i, j, b) in edges {
            if b.g > 0. {
                let r = original_r
                    .binary_search_by_key(&(i, j), |&(pair, _)| pair)
                    .ok()
                    .map(|index| original_r[index].1)
                    .filter(|r| r.recip() == b.g)
                    .unwrap_or_else(|| b.g.recip());
                self.add(true, i, j, r)?;
            }
            if b.c > 0. {
                self.add(false, i, j, b.c)?;
            }
        }
        Ok(())
    }
}

pub(super) fn merge_parallel(edges: &mut Vec<Edge>) {
    // TICER can return its input unchanged when no approximation passes
    // the port checks. Give that exact fallback the same undirected edges
    // as a successful reduction. Stable sorting preserves summation order.
    edges.retain(|&(i, j, b)| i != j && b != Branch::default());
    for (i, j, _) in edges.iter_mut() {
        if i > j {
            std::mem::swap(i, j);
        }
    }
    edges.sort_by_key(|&(i, j, _)| (i, j));
    edges.dedup_by(|(i, j, b), (p, q, sum)| {
        if i != p || j != q {
            return false;
        }
        sum.g += b.g;
        sum.c += b.c;
        true
    });
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    run_to(args, crate::outcome::stdout())
}

fn run_to(args: Vec<String>, mut report: impl Write) -> Result<()> {
    // Each TICER block, ROM column or frequency job uses one solver worker.
    // Report that count independently of the parallel job budget.
    if crate::outcome::json() {
        crate::outcome::report().threads = Some(1);
    }
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--reduce",
            "--ports",
            "--fmax",
            "--rtol",
            "--threads",
            "--subckt-out",
            "--touchstone-out",
            "--sprim-order",
            "--order",
            "--name",
            "--z0",
        ],
    )?
    else {
        writeln!(report, "{HELP}\n\n{}", super::rom::HELP)?;
        return Ok(());
    };
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let sprim = flags.contains_key("--sprim-order");
    if sprim {
        for flag in ["--reduce", "--subckt-out", "--order", "--name"] {
            if flags.contains_key(flag) {
                return Err(format!("--sprim-order conflicts with {flag}").into());
            }
        }
    }
    let rom = sprim || flags.contains_key("--subckt-out");
    if rom && flags.contains_key("--reduce") {
        return Err("--subckt-out and --reduce are mutually exclusive".into());
    }
    if !rom {
        for flag in ["--touchstone-out", "--order", "--name", "--z0"] {
            if flags.contains_key(flag) {
                return Err(format!("{flag} requires --subckt-out").into());
            }
        }
    }
    if !rom && !flags.contains_key("--reduce") {
        if let Some(option) = flags.keys().find(|key| *key != "--netlist") {
            return Err(format!("{option} requires --reduce or --subckt-out").into());
        }
        let n = Network::read(path, Import::Inspect).map_err(crate::outcome::input)?;
        // Aliases retain their spelling for lookup, but share an electrical node.
        let aliases = n.aliases.iter().filter(|(id, target)| id != target).count();
        writeln!(
            report,
            "nodes={} resistors={} capacitors={}",
            n.names.len() - aliases,
            n.resistors.len(),
            n.capacitors.len()
        )?;
        return Ok(());
    };
    let rtol = match flags.get("--rtol") {
        None if rom => 1e-4,
        None => 0.01,
        Some(raw) => {
            let value = scalar(raw).map_err(|e| format!("--rtol: {e}"))?;
            if rom && !(value > 0. && value < 1.) {
                return Err(
                    format!("--rtol requires 0 < rtol < 1 for RC export, got {raw}").into(),
                );
            }
            if value < 0. {
                return Err(
                    format!("--rtol requires a finite, nonnegative tolerance, got {raw}").into(),
                );
            }
            if underflowed(raw, value) {
                return Err(format!(
                    "--rtol {raw} underflows to zero, use --rtol 0 for exact structural reduction"
                )
                .into());
            }
            value.abs() // Print signed zero as rtol=0.
        }
    };
    let fmax = flags
        .get("--fmax")
        .map(|s| scalar(s).map_err(|e| format!("--fmax: {e}")))
        .transpose()?
        .unwrap_or(1e9);
    if fmax * 0.001 <= 0. || !(std::f64::consts::TAU * fmax).is_finite() {
        return Err(
            format!("--fmax requires a positive, finite frequency in range, got {fmax}").into(),
        );
    }
    let threads = match flags.get("--threads") {
        None => 20,
        Some(raw) => crate::integer(raw)
            .ok()
            .filter(|n| (1..=20).contains(n))
            .ok_or_else(|| format!("--threads requires an integer from 1 through 20, got {raw}"))?,
    };
    let ports = flags.get("--ports").map(String::as_str);
    if ports.is_some_and(|s| s.split(',').any(|name| name.trim().is_empty())) {
        return Err("--ports requires a comma-separated list of nonempty names".into());
    }
    if rom {
        return super::rom::run(&flags, path, fmax, rtol, threads, report);
    }
    let dest = super::rom::destination(&flags["--reduce"])?;
    let input = crate::source_text::canonicalize_input(path)
        .map_err(|e| crate::outcome::input(format!("{}: {e}", path.display())))?;
    if dest == input {
        return Err("reduction would overwrite the input".into());
    }
    if dest
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("spef"))
    {
        return Err("reduced output is DSPF, use a .dspf path".into());
    }
    let mut n = Network::read(path, Import::Reduce(ports)).map_err(crate::outcome::input)?;
    let mut layout = n.dspf.take().unwrap();
    let owners = (!layout.indices.is_empty()).then(|| Owners::collect(&mut layout, &n));
    // Ownership no longer refers to the input short indices.
    n.boundary_shorts.retain(|(p, n)| p != n);
    let mut edges = Vec::with_capacity(n.resistors.len() + n.capacitors.len());
    // A double reciprocal can change even an untouched resistor by one ULP.
    // Keep only those exceptions for exact export, keyed by undirected edge.
    let mut original_r = Vec::new();
    for (i, j, r) in std::mem::take(&mut n.resistors) {
        let g = r.recip();
        if rtol == 0. && g.recip() != r {
            original_r.push(((i.min(j), i.max(j)), r));
        }
        edges.push((i, j, Branch { g, c: 0. }));
    }
    original_r.sort_unstable_by_key(|&(pair, _)| pair);
    for (i, j, c) in std::mem::take(&mut n.capacitors) {
        edges.push((i, j, Branch { g: 0., c }));
    }
    merge_parallel(&mut edges);
    let ports: Vec<_> = n.ports.iter().copied().collect();
    // A hierarchical owner can also connect to a device left in the host
    // deck. Fix that node during elimination without exporting an extra port.
    let divider = n.divider.unwrap_or('/');
    for pin in &n.pins {
        if pin.internal_net(divider) {
            if let Some(&id) = n.names.get(&pin.net) {
                n.ports.insert(id);
            }
        }
    }
    // Owners without a pin or public port still connect to the host. Keep
    // their net declarations in the DSPF so reloading recovers the path.
    for owner in &n.hierarchical_owners {
        if let Some(&id) = n.names.get(owner) {
            n.ports.insert(id);
        }
    }
    let fixed: Vec<_> = std::mem::take(&mut n.ports).into_iter().collect();
    let reduced = reduce(
        n.names.len(),
        &edges,
        &fixed,
        n.names.get("0").copied(),
        fmax,
        rtol,
        threads,
    )?;
    n.install_reduction(reduced.edges, &original_r)?;
    let scratch = Scratch::in_dir(dest.parent().ok_or("missing output parent")?)?;
    let stage = scratch.0.join("reduced.dspf");
    let mut out = BufWriter::new(fs::File::create(&stage)?);
    let names: Vec<_> = n
        .ordered_names()
        .into_iter()
        .map(|name| escape(name, divider))
        .collect();
    // A protected non-slash divider in a formal needs its declaration
    // before the subcircuit header is decoded.
    let early_divider = n
        .names
        .iter()
        .any(|(name, _)| name.contains(LITERAL_DIVIDER));
    if early_divider {
        writeln!(out, "*|DIVIDER {}", escape(&divider.to_string(), divider))?;
    }
    write!(out, ".subckt extracted")?;
    for row in n.formal_ports.as_deref().unwrap_or(&ports).chunks(16) {
        writeln!(out)?;
        write!(out, "+")?;
        for &i in row {
            write!(out, " {}", names[i as usize])?;
        }
    }
    writeln!(out)?;
    // Keep extracted port spellings intact, including hierarchical pin names.
    if let Some(divider) = n.divider.filter(|_| !early_divider) {
        writeln!(out, "*|DIVIDER {}", escape(&divider.to_string(), divider))?;
    }
    if let Some(delimiter) = n.delimiter {
        writeln!(
            out,
            "*|DELIMITER {}",
            escape(&delimiter.to_string(), divider)
        )?;
    }
    // Pin owners retain the declared name even when RC endpoints map to 0.
    if let Some(ground) = &n.dspf_ground {
        writeln!(out, "*|GROUND_NET {}", escape(ground, divider))?;
    }
    if let Some(owners) = owners {
        owners.assign(&mut layout, &n);
    }
    layout.write(&n, &mut out, &names)?;
    if layout.indices.is_empty() {
        n.write_branches(&mut out, &names, super::BOUNDARY_SHORT)?;
    }
    if let Some(map) = &n.wires {
        map.write_archive(&mut out, &n, &fixed, fmax, rtol)?;
    }
    writeln!(out, ".ends")?;
    out.flush()?;
    drop(out);
    zams_cli::publish::replace_regular(&stage, &dest).map_err(crate::outcome::output)?;
    crate::outcome::artifact(&dest, &dest, true).map_err(crate::outcome::output)?;
    if reduced.eliminated == 0 {
        let _ = writeln!(
            std::io::stderr(),
            "warning: TICER eliminated 0 nodes at fmax={fmax:e} Hz, rtol={rtol}"
        );
    }
    let mut max_relative_error = reduced.max_pivot_error;
    for (hz, delta, relative) in reduced.delta_y {
        max_relative_error = max_relative_error.max(relative);
        writeln!(
            report,
            "frequency_hz={hz:e} delta_y_s={delta:e} relative_delta_y={relative:e}"
        )?;
    }
    let mode = if rtol == 0. {
        "exact_structural"
    } else {
        "ticer"
    };
    let verification = match reduced.verification {
        Verification::Exact => "",
        Verification::Sampled16 => " verification=sampled16",
    };
    writeln!(
        report,
        "eliminated={} resistors={} capacitors={} mode={mode} rtol={rtol} fmax_hz={fmax:e}{verification} max_relative_error={max_relative_error:e}",
        reduced.eliminated,
        n.resistors.len(),
        n.capacitors.len()
    )?;
    Ok(())
}

#[cfg(test)]
#[test]
fn explicit_ports_of_an_unannotated_short_survive_reduction() -> Result<()> {
    let scratch = Scratch::new()?;
    let src = scratch.0.join("input.spef");
    let dest = scratch.0.join("reduced.dspf");
    fs::write(
        &src,
        "*R_UNIT 1 OHM *D_NET a 0 *RES 1 a tap 0 2 tap b 0 *END",
    )?;
    run_to(
        vec![
            "--netlist".into(),
            src.display().to_string(),
            "--reduce".into(),
            dest.display().to_string(),
            "--ports".into(),
            "a,b".into(),
            "--rtol".into(),
            "0".into(),
        ],
        std::io::sink(),
    )?;
    let net = Network::load(&dest)?;
    let mut spice = Vec::new();
    net.write_spice(&mut spice)?;
    assert_eq!(spice, b"V__zams_parasitic_0 b a 0\n");
    assert_eq!(net.formal_ports, Some(vec![net.names["a"], net.names["b"]]));
    Ok(())
}

#[cfg(test)]
#[test]
fn dspf_names_round_trip_before_comments() {
    for name in [r"a$b", r"$top$1", r"x\$pin", r"n;1", r"n\\2"] {
        for comment in [" $ trailing", "; trailing"] {
            let line = format!("{}{comment}", escape(name, '/'));
            assert_eq!(
                super::dspf_record(&line, &mut None, 1, '/', None, None).trim(),
                name
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    fn args(src: &Path, dest: &Path, options: &[&str]) -> Vec<String> {
        let mut args = vec![
            "--netlist".into(),
            src.display().to_string(),
            "--reduce".into(),
            dest.display().to_string(),
        ];
        args.extend(options.iter().map(|s| s.to_string()));
        args
    }

    #[test]
    fn inline_ticer_keeps_high_impedance_and_cap_only_nodes() -> Result<()> {
        let mut net = Network::default();
        let [gnd, drive, mid, topp, topn, probe] =
            ["0", "in", "mid", "topp", "topn", "probe"].map(|s| net.id(s).unwrap());
        net.ports.insert(drive);
        net.add(true, drive, mid, 10.)?;
        net.add(true, mid, probe, 10.)?;
        net.add(true, drive, topp, 2e9)?;
        net.add(true, topp, topp, 1.)?; // A self-loop contributes no conductance.
        net.add(false, topp, gnd, 1e-21)?;
        net.add(false, topn, probe, 1e-12)?;
        net.add(false, topn, gnd, 1e-12)?;
        let fixed = HashSet::from(["probe"]);
        let (reduced, count) = net.reduce_for_stamp(&fixed, 1e6, 1, None)?.unwrap();
        assert_eq!(count, 1);
        let live: BTreeSet<_> = reduced
            .resistors
            .iter()
            .chain(&reduced.capacitors)
            .flat_map(|&(a, b, _)| [a, b])
            .collect();
        assert_eq!(live, BTreeSet::from([drive, probe, topp, topn, gnd]));
        Ok(())
    }

    #[test]
    fn explicit_ports_survive_aliases_without_changing_formals() -> Result<()> {
        let scratch = Scratch::new()?;
        let src = scratch.0.join("ports.dspf");
        let dest = scratch.0.join("out.dspf");
        fs::write(
            &src,
            r".subckt cell b a
*|NET BUS\$0 2p
*|P (T\;1 O 3f -0.0 4 tag\$1)
*|I (tap Rload 1 I 0 1 2)
R1 a T\;1 49
R2 T\;1 tap 2
*|NET return 0
*|P (VSS B 0 2 3)
R3 b VSS 4
*|GROUND_NET VSS
.ends",
        )?;
        for _ in 0..2 {
            run_to(args(&src, &dest, &["--rtol", "0"]), std::io::sink())?;
            let out = fs::read_to_string(&dest)?;
            assert!(out.starts_with(".subckt extracted\n+ b a\n"), "{out}");
            assert_eq!(out.matches("*|P ").count(), 2);
            assert!(
                out.contains(
                    r"*|NET bus\$0 2p
*|P (t\;1 O 3f -0.0 4 tag\$1)
*|I (tap rload 1 I 0 1 2)"
                ),
                "{out}"
            );
            assert!(out.contains("*|NET return 0\n*|P (vss B 0 2 3)"), "{out}");
            let reloaded = Network::load(&dest)?;
            assert!(reloaded.ports.contains(&reloaded.names["t;1"]));
            assert!(reloaded.ports.contains(&reloaded.names["0"]));
            assert_eq!(reloaded.resistors.len(), 3);
            fs::copy(&dest, &src)?;
        }
        Ok(())
    }

    #[test]
    fn grouped_nets_preserve_capacitance_pins_and_reduced_branches() -> Result<()> {
        let scratch = Scratch::new()?;
        let src = scratch.0.join("groups.dspf");
        let dest = scratch.0.join("out.dspf");
        fs::write(
            &src,
            ".subckt cell a b
*|DIVIDER /
*|NET z 7.50p
*|I (p M1 d I 0 0 1)
R1 a mid 1
R2 mid p 1
*|I (q M2 g O 0 0 2)
R4 q a 3
*|NET X1/hidden 1f
R3 X1/hidden 0 49
*|NET bare -0.0
C1 b 0 1p
*|NET unused 9f
.ends",
        )?;
        let reduce = |threads| -> Result<String> {
            run_to(
                args(&src, &dest, &["--rtol", "0", "--threads", threads]),
                std::io::sink(),
            )?;
            Ok(fs::read_to_string(&dest)?)
        };
        let out = reduce("1")?;
        assert_eq!(out, reduce("20")?);
        assert!(out.starts_with(".subckt extracted\n+ a b\n"));
        let groups: Vec<_> = out.split("*|NET ").skip(1).collect();
        assert_eq!(groups.len(), 4, "{out}");
        assert!(groups[0].starts_with("z 7.50p\n*|I (p m1 d I 0 0 1)\n*|I (q m2 g O 0 0 2)"));
        assert_eq!(groups[0].matches("R__").count(), 2, "{out}");
        assert!(!out.contains("mid"));
        assert!(groups[1].starts_with("x1/hidden 1f\nR__"));
        assert!(groups[2].starts_with("bare -0.0\nC__"));
        assert!(groups[3].starts_with("unused 9f\n"));
        let reloaded = Network::load(&dest)?;
        assert_eq!(reloaded.pins.len(), 2);
        assert_eq!(reloaded.resistors.len(), 3);
        assert_eq!(reloaded.capacitors.len(), 1);
        Ok(())
    }

    #[test]
    fn help_explains_zero_tolerance_and_the_scope_of_the_checks() -> Result<()> {
        let mut report = Vec::new();
        run_to(vec!["--help".into()], &mut report)?;
        let help = String::from_utf8(report)?.to_ascii_lowercase();
        for phrase in [
            "--rtol 0 for exact structural reduction",
            "default 0.01",
            "0.001, 0.01, 0.1 and 1 times fmax",
            "parallel branches",
        ] {
            assert!(help.contains(phrase), "{help}");
        }
        Ok(())
    }

    #[test]
    fn invalid_options_are_diagnosed_before_io() -> Result<()> {
        let scratch = Scratch::new()?;
        let src = scratch.0.join("missing.dspf");
        let dest = scratch.0.join("out.dspf");
        for (flag, value) in [
            ("--rtol", "-0.01"),
            ("--rtol", "-1m"),
            ("--rtol", "-1e-999"),
            ("--rtol", "1e-999"),
            ("--rtol", "NaN"),
            ("--rtol", "inf"),
            ("--fmax", "0"),
            ("--fmax", "1e308"),
            ("--threads", "0"),
            ("--threads", "21"),
            ("--ports", "a,,b"),
        ] {
            let mut report = Vec::new();
            let err = run_to(args(&src, &dest, &[flag, value]), &mut report)
                .unwrap_err()
                .to_string();
            assert!(err.contains(flag), "{flag} {value}: {err}");
            if flag == "--rtol" {
                assert!(err.contains(value), "{err}");
            }
            assert!(report.is_empty());
            assert!(!dest.exists());
        }
        Ok(())
    }

    #[test]
    fn invalid_extractions_are_located_and_leave_output_untouched() -> Result<()> {
        let scratch = Scratch::new()?;
        let dest = scratch.0.join("out.dspf");
        fs::write(&dest, "previous output")?;
        for (ext, input, line, reason) in [
            ("spef", "", 1, "no RC records"),
            ("dspf", "", 1, "no RC records"),
            ("spef", "// comment\n*PORTS a I\n", 2, "no RC records"),
            ("dspf", ".subckt cell a b\n.ends\n", 2, "no RC records"),
            (
                "dspf",
                "*|DSPF 1.0\n.subckt\nR1 a b 1",
                2,
                "missing DSPF subcircuit name",
            ),
            ("dspf", "*|NET a 0\nR1 a b 1\nC1 a 0", 3, "missing RC value"),
            (
                "dspf",
                "\nR1 a b -2 ; comment",
                2,
                "invalid parasitic RC value",
            ),
            (
                "spef",
                "*R_UNIT 1 OHM\n*D_NET a 0\n*RES\n1 a b bad\n*END",
                4,
                "invalid SPEF value",
            ),
            (
                "spef",
                "*R_UNIT 1 OHM\n*D_NET a 0\n*RES 1 a b 1",
                3,
                "missing *END",
            ),
        ] {
            let src = scratch.0.join(format!("input.{ext}"));
            fs::write(&src, input)?;
            for argv in [
                vec!["--netlist".into(), src.display().to_string()],
                args(&src, &dest, &["--rtol", "0"]),
            ] {
                let mut report = Vec::new();
                let err = run_to(argv, &mut report).unwrap_err().to_string();
                assert!(
                    err.starts_with(&format!("{}:{line}: {reason}", src.display())),
                    "{err}"
                );
                assert!(report.is_empty());
                assert_eq!(fs::read_to_string(&dest)?, "previous output");
            }
        }
        Ok(())
    }

    #[test]
    fn unreadable_records_identify_the_physical_line() -> Result<()> {
        let scratch = Scratch::new()?;
        let dest = scratch.0.join("out.dspf");
        for ext in ["spef", "dspf"] {
            let src = scratch.0.join(format!("bad.{ext}"));
            fs::write(&src, b"\n\n\xff\n")?;
            let err = run_to(args(&src, &dest, &[]), std::io::sink()).unwrap_err();
            assert!(
                err.to_string()
                    .starts_with(&format!("{}:3:", src.display())),
                "{err}"
            );
            assert!(!dest.exists());
        }
        Ok(())
    }

    #[test]
    fn exact_reduction_is_bit_identical_across_workers() -> Result<()> {
        use std::fmt::Write as _;
        let scratch = Scratch::new()?;
        let dest = scratch.0.join("out.dspf");
        // Fill 20 TICER blocks. Each path contributes exactly 0.5 S.
        // The separate 49-ohm branch would lose one ULP on a double reciprocal.
        let mut dspf = String::from(".subckt mesh a b c\nRkeep c 0 49\nCkeep c 0 1p\n");
        let mut spef = String::from(
            "*R_UNIT 1 OHM *C_UNIT 1 PF *PORTS a I b O c B\n\
             *D_NET c 1 *CAP 1 c 1 *RES 1 c 0 49 *END\n*D_NET a 0 *RES\n",
        );
        for i in 0..20480 {
            writeln!(dspf, "Ra{i} a x{i} 1\nRb{i} x{i} b 1")?;
            writeln!(spef, "{} a x{i} 1\n{} x{i} b 1", 2 * i + 1, 2 * i + 2)?;
        }
        dspf.push_str(".ends\n");
        spef.push_str("*END\n");
        for (ext, input) in [("dspf", dspf), ("spef", spef)] {
            let src = scratch.0.join(format!("mesh.{ext}"));
            fs::write(&src, input)?;
            let reduce = |workers| -> Result<_> {
                let mut report = Vec::new();
                run_to(
                    args(&src, &dest, &["--rtol", "0", "--threads", workers]),
                    &mut report,
                )?;
                Ok((String::from_utf8(report)?, fs::read_to_string(&dest)?))
            };
            let serial = reduce("1")?;
            assert_eq!(serial, reduce("20")?);
            let (report, _) = serial;
            assert_eq!(
                report.matches("delta_y_s=0e0 relative_delta_y=0e0").count(),
                4,
                "{report}"
            );
            assert!(
                report.ends_with(
                    "eliminated=20480 resistors=2 capacitors=1 mode=exact_structural \
                 rtol=0 fmax_hz=1e9 max_relative_error=0e0\n"
                ),
                "{report}"
            );
            let net = Network::load(&dest)?;
            let mut values: Vec<_> = net.resistors.iter().map(|r| r.2.to_bits()).collect();
            values.sort_unstable();
            assert_eq!(values, [(1.0_f64 / 10240.).to_bits(), 49_f64.to_bits()]);
            assert_eq!(net.capacitors[0].2.to_bits(), 1e-12_f64.to_bits());
        }
        Ok(())
    }

    #[test]
    fn blind_star_matches_exact_decisions_across_probe_threshold() -> Result<()> {
        use std::fmt::Write as _;
        let scratch = Scratch::new()?;
        let src = scratch.0.join("blind.sp");
        let dest = scratch.0.join("out.dspf");
        // Every probe satisfies s0 + s16 = s266 + s286. The four-arm
        // star's error vanishes on those drives despite a ~5% entry error.
        let c = 0.0999 / (std::f64::consts::TAU * 1e9);
        for ports in [300, 512, 513, 600, 1600] {
            let mut deck = String::from(".subckt net");
            for i in 0..ports {
                if i % 16 == 0 {
                    deck.push_str("\n+");
                }
                write!(deck, " p{i:04}")?;
            }
            deck.push('\n');
            for i in 0..ports {
                if matches!(i, 0 | 16 | 266 | 286) {
                    writeln!(deck, "Cg{i} p{i:04} 0 1e-30")?;
                } else {
                    writeln!(deck, "Rg{i} p{i:04} 0 1")?;
                }
            }
            writeln!(deck, "Ca p0000 zm {0:e}\nCb p0016 zm {0:e}", c / 2.)?;
            writeln!(deck, "Rc p0266 zm 2\nRd p0286 zm 2")?;
            writeln!(deck, "Ccd p0266 p0286 {:e}\n.ends", c / 4. * 1.0000001)?;
            fs::write(&src, deck)?;
            for (tol, expected) in [("0.01", 0), ("0.5", 1)] {
                let run = |threads| -> Result<_> {
                    let mut report = Vec::new();
                    run_to(
                        args(
                            &src,
                            &dest,
                            &["--rtol", tol, "--fmax", "1G", "--threads", threads],
                        ),
                        &mut report,
                    )?;
                    Ok((String::from_utf8(report)?, fs::read_to_string(&dest)?))
                };
                let result = run("1")?;
                if ports == 600 {
                    for threads in ["4", "8"] {
                        assert_eq!(result, run(threads)?);
                    }
                }
                let (report, output) = result;
                let summary = report.lines().last().unwrap();
                assert!(
                    summary.starts_with(&format!("eliminated={expected} ")),
                    "{ports}: {summary}"
                );
                assert_eq!(
                    summary.contains("verification=sampled16"),
                    ports > 512,
                    "{summary}"
                );
                assert_eq!(output.contains(" zm "), expected == 0);
                if expected == 1 {
                    let rel: f64 = summary
                        .split_once("max_relative_error=")
                        .unwrap()
                        .1
                        .parse()?;
                    assert!((0.049..0.051).contains(&rel), "{ports}: {summary}");
                } else {
                    assert!(summary.ends_with("max_relative_error=0e0"), "{summary}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn default_tolerance_reports_the_largest_checked_error() -> Result<()> {
        let scratch = Scratch::new()?;
        let src = scratch.0.join("input.dspf");
        let dest = scratch.0.join("out.dspf");
        fs::write(&src, ".subckt cell a\nR1 a x 1\nC1 x 0 1p\n.ends")?;
        let mut report = Vec::new();
        run_to(args(&src, &dest, &[]), &mut report)?;
        let report = String::from_utf8(report)?;
        let mut lines = report.lines();
        let summary = lines.next_back().unwrap();
        assert!(summary.contains("mode=ticer rtol=0.01"), "{report}");
        let errors = lines.map(|line| {
            line.split_once("relative_delta_y=")
                .unwrap()
                .1
                .parse::<f64>()
                .unwrap()
        });
        let worst = errors.fold(0.0, f64::max);
        assert!(worst > 0. && worst <= 0.01, "{report}");
        assert!(
            summary.ends_with(&format!("max_relative_error={worst:e}")),
            "{report}"
        );
        Ok(())
    }

    #[test]
    fn sprim_two_port_line_keeps_reciprocity_across_orders() -> Result<()> {
        use std::fmt::Write as _;
        use zams_solve::passive::touchstone64;

        let scratch = Scratch::new()?;
        let src = scratch.0.join("line200.sp");
        let dest = scratch.0.join("line.s2p");
        let mut deck = String::from("* uniform RLC line: 20 ohm, 2.5 nH, 0.5 pF in total\n");
        for i in 0..200 {
            let next = i + 1;
            writeln!(
                deck,
                "R{i} n{i} m{i} 0.1\nL{i} m{i} n{next} 1.25e-11\nC{i} n{next} 0 2.5e-15"
            )?;
        }
        deck.push_str("Rload n200 0 1k\n.end\n");
        fs::write(&src, deck)?;

        for order in ["2", "3", "4", "5", "6", "8", "10", "16"] {
            let run = |threads: &str| -> Result<_> {
                let mut report = Vec::new();
                run_to(
                    vec![
                        "--netlist".into(),
                        src.display().to_string(),
                        "--ports".into(),
                        "n0,n200".into(),
                        "--fmax".into(),
                        "10g".into(),
                        "--sprim-order".into(),
                        order.into(),
                        "--rtol".into(),
                        if order == "2" { "3e-6" } else { "1e-9" }.into(),
                        "--threads".into(),
                        threads.into(),
                        "--touchstone-out".into(),
                        dest.display().to_string(),
                    ],
                    &mut report,
                )?;
                Ok((String::from_utf8(report)?, fs::read_to_string(&dest)?))
            };
            let result = run("1")?;
            assert_eq!(result, run("4")?, "order {order}");
            let (summary, text) = result;
            assert!(summary.contains("full_states=601") && summary.contains("passive=true"));
            let data = touchstone64::parse_touchstone(&text, Some(2))?;
            assert_eq!(data.samples().len(), 101);
            assert!(touchstone64::check_reciprocity(&data, 1e-12).reciprocal);
            assert!(touchstone64::check_passivity(&data, 0.).max_sigma < 1.);
            // At DC only the series 20 Ω and the shunt 1 kΩ remain.
            let through = 2. / (2. + 20. / 50. + 70. / 1000.);
            assert!((data.samples()[0].s[1].re - through).abs() < 1e-11);
        }
        Ok(())
    }
}
