//! Incremental transient analysis of titled SPICE decks.
//!
//! The unit of reuse is an elaborated instance or a connected group of flat
//! primitives. Only a voltage sense pin or an ideal grounded voltage source
//! permits a one-way cut. Solve the entire affected cone together on the
//! backward Euler mesh, including source corners. Replaying a cut as a voltage
//! source keeps the original SPICE device laws on both sides. If the drive or
//! response fails the mesh checks, use adaptive integration without reuse.
//!
//! [cold_spice_netlist] builds an immutable baseline. [run_netlist_delta] also
//! accepts a previous result's trajectory. Only publish reuse after checking
//! the consumed voltages and every row of the original edited MNA system.
//! For decks with storage, compare both trajectories with independent Gear-2
//! replays to detect accumulated backward Euler damping. Both methods can
//! damp growing modes too fast for this mesh. The certificate covers the
//! discrete equations. The error estimates cannot guarantee a global
//! integration error bound or uniqueness of the solution.

pub use crate::delta_eco::{Certificate, DeltaConfig, DeltaRegime};
use crate::{
    delta_eco::{Block as EcoBlock, Device, MerkleNetlist},
    error, escape_spice_name,
    expr::{number, stamp_number},
    fingerprint::Digest,
    BranchPool, Circuit, CircuitBuilder, Config, DeckModelCache, Method, ModelCard, Node, Result,
    Simulator, Source, SpiceDeck, SpiceElement, SpiceTemplate, GROUND,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct NetlistEcoDiff {
    /// Qualified instance paths or flat component IDs, in lexical order.
    pub changed_blocks: Vec<String>,
    pub added_or_removed_blocks: Vec<String>,
    /// Same local stamps, including receivers in the affected cone.
    pub unchanged_blocks: Vec<String>,
    /// Reachable blocks still present in the edited deck.
    pub affected_cone: Vec<String>,
    pub topology_changed: bool,
    pub analysis_changed: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DeltaFallbackReason {
    AnalysisChanged,
    TopologyIncompatible,
    CacheMismatch,
    GlobalDriveChanged,
    Feedback,
    BlockSolve,
    Verification,
}

#[derive(Debug)]
pub struct NetlistDeltaRun {
    pub diff: NetlistEcoDiff,
    pub regime: DeltaRegime,
    pub fallback_reason: Option<DeltaFallbackReason>,
    pub fallback_detail: Option<String>,
    pub trajectory: NetlistTrajectory,
    /// Present only on a certified composite, including an unchanged deck.
    pub certificate: Option<Certificate>,
    pub reused_blocks: Vec<String>,
    /// Blocks solved per grid interval for the edit, including failed speculation
    /// and one full grid for a cold fallback. Excludes baseline construction, DC,
    /// residual checks and the full-deck Gear-2 verification replay. This counts
    /// partition work only and does not measure total solve cost or speedup.
    pub block_steps: usize,
}

// Keep the canonical data alongside the Merkle words. A hash collision must
// never authorize reuse. Stable key sorting retains coincident assignments.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Model {
    kind: String,
    numeric: Vec<(String, u64)>,
    strings: Vec<(String, String)>,
    hash: u64,
}

impl Model {
    fn new(card: &ModelCard) -> Self {
        let mut numeric: Vec<_> = card
            .numeric
            .iter()
            .map(|(k, v)| (k.clone(), v.to_bits()))
            .collect();
        numeric.sort_by(|a, b| a.0.cmp(&b.0));
        let mut strings = card.strings.clone();
        strings.sort_by(|a, b| a.0.cmp(&b.0));
        let mut h = Digest::new();
        h.bytes(card.model_type.as_bytes());
        h.word(numeric.len() as u64);
        for (k, v) in &numeric {
            h.bytes(k.as_bytes());
            h.word(*v);
        }
        for (k, v) in &strings {
            h.bytes(k.as_bytes());
            h.bytes(v.as_bytes());
        }
        Self {
            kind: card.model_type.clone(),
            numeric,
            strings,
            hash: h.0,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Field {
    Number(u64),
    Text(String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Stamp {
    kind: char,
    pins: Vec<String>,
    fields: Vec<Field>,
    model: Option<Arc<Model>>,
    hash: u64,
}

impl Stamp {
    fn new(deck: &SpiceDeck, ordinal: usize, models: &BTreeMap<String, Arc<Model>>) -> Self {
        let e = &deck.elements()[ordinal];
        let args = e.args.as_slice();
        let table = matches!(args, [key, _, _, _] if key == "table");
        let cap_ic = e.kind == 'c'
            && (deck.capacitor_ic.contains_key(&e.name)
                || args.iter().skip(1).step_by(2).any(|key| key == "ic"));
        let mut pins = e.nodes.clone();
        // TABLE laws and capacitor initial voltages depend on V(p) - V(n).
        if matches!(e.kind, 'r' | 'c') && !table && !cap_ic {
            pins.sort();
        }
        let model = match (e.kind, args) {
            // Hierarchy expansion rewrites W control/model to model/control.
            ('w', [model, _, ..]) | ('s', [model] | [model, _]) => models.get(model),
            ('r', [model, ..]) if args.len() % 2 == 1 => models.get(model),
            ('c' | 'd' | 'm' | 'n' | 'j' | 'q' | 'o', [model, ..]) if !table => models.get(model),
            _ => None,
        }
        .cloned();
        let mut fields = vec![Field::Number(e.multiplier.to_bits())];
        if let Some((mag, phase)) = deck.ac_polar(ordinal) {
            fields.extend([Field::Number(mag.to_bits()), Field::Number(phase.to_bits())]);
        }
        // Only these bound suffixes contain assignments. Keep positional
        // values, model names, table axes and waveform knots in place.
        let params = fields.len()
            + match e.kind {
                'r' if !table => args.len() % 2,
                'c' | 'd' | 'm' | 'n' | 'j' if model.is_some() => 1,
                't' => 0,
                _ => args.len(),
            };
        let mut pwl = false;
        for (i, arg) in args.iter().enumerate() {
            pwl |= arg == "pwl" && matches!(e.kind, 'i' | 'v');
            let symbolic = i == 0 && (model.is_some() || matches!(e.kind, 'f' | 'h'))
                || (i == 1 && e.kind == 'w');
            // Raw linear stamps and PWL knots use historical coefficient rounding.
            let literal = i == 0 && matches!(e.kind, 'r' | 'c' | 'l');
            let value = if symbolic {
                None
            } else if literal || pwl {
                stamp_number(arg).ok()
            } else {
                number(arg).ok()
            };
            fields.push(match value {
                Some(x) => Field::Number(x.to_bits()),
                None => Field::Text(arg.to_owned()),
            });
        }
        let (pairs, tail) = fields[params..].as_chunks_mut::<2>();
        if tail.is_empty()
            && pairs
                .iter()
                .all(|pair| matches!(pair, [Field::Text(_), Field::Number(_)]))
        {
            pairs.sort_by(|a, b| a[0].cmp(&b[0]));
        }
        let mut h = Digest::new();
        h.word(e.kind as u64);
        h.word(pins.len() as u64);
        for pin in &pins {
            h.bytes(pin.as_bytes());
        }
        h.word(fields.len() as u64);
        for field in &fields {
            match field {
                Field::Number(v) => {
                    h.word(0);
                    h.word(*v);
                }
                Field::Text(v) => {
                    h.word(1);
                    h.bytes(v.as_bytes());
                }
            }
        }
        if let Some(m) = &model {
            h.word(m.hash);
        }
        Self {
            kind: e.kind,
            pins,
            fields,
            model,
            hash: h.0,
        }
    }

    fn same_topology(&self, other: &Self) -> bool {
        self.kind == other.kind
            && self.pins == other.pins
            && self.model.as_ref().map(|m| &m.kind) == other.model.as_ref().map(|m| &m.kind)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Block {
    stamps: BTreeMap<String, Stamp>,
    hash: u64,
}

impl Block {
    fn finish(&mut self) {
        let mut h = Digest::new();
        for (name, stamp) in &self.stamps {
            h.bytes(name.as_bytes());
            h.word(stamp.hash);
        }
        self.hash = h.0;
    }

    fn same_topology(&self, other: &Self) -> bool {
        self.stamps.len() == other.stamps.len()
            && self.stamps.iter().all(|(name, stamp)| {
                other
                    .stamps
                    .get(name)
                    .is_some_and(|s| stamp.same_topology(s))
            })
    }
}

type Names = BTreeSet<String>;

#[derive(Debug, Default, PartialEq, Eq)]
struct Graph {
    blocks: BTreeMap<String, Block>,
    // Element -> block, node -> KCL owner, block -> receiver blocks.
    owner: BTreeMap<String, String>,
    driver: BTreeMap<String, String>,
    edges: BTreeMap<String, Names>,
    // Grounded ideal rails and their branch orientation.
    rails: BTreeMap<String, (String, bool)>,
    compatible: bool,
}

fn senses(e: &SpiceElement, pin: usize, circuit: &Circuit) -> bool {
    match e.kind {
        'e' | 'g' | 's' => pin >= 2,
        // A MOS gate can feed displacement current back to its driver.
        'm' if pin == 1 => circuit.mos1_instance(&e.name).is_some_and(|m| {
            [m.cox, m.meyer_cox, m.cgso, m.cgdo, m.cgbo]
                .iter()
                .all(|&x| x == 0.)
        }),
        _ => false,
    }
}

impl Graph {
    fn new(deck: &SpiceDeck, circuit: &Circuit) -> Result<Self> {
        let mut g = Self {
            compatible: true,
            ..Self::default()
        };
        let elements = deck.elements();
        if elements.is_empty() {
            return Err(error("empty SPICE deck"));
        }
        for e in elements {
            g.compatible &= matches!(e.kind, 'r' | 'c' | 'v' | 'i' | 'g' | 'e' | 'd' | 'm' | 'l');
            if e.kind == 'v' && e.nodes.iter().any(|node| node == "0") {
                let positive = e.nodes[1] == "0";
                let rail = e.nodes[usize::from(!positive)].clone();
                g.compatible &= g.rails.insert(rail, (e.name.clone(), positive)).is_none();
            }
        }
        // Derive direction from electrical stamps, never from port position
        // in an X call, spelling of nets or declaration order.
        let mut writers = BTreeMap::<&str, Vec<usize>>::new();
        let mut outputs = vec![vec![]; elements.len()];
        for (i, e) in elements.iter().enumerate() {
            for (p, net) in e.nodes.iter().enumerate() {
                if net != "0"
                    && !senses(e, p, circuit)
                    && g.rails.get(net).is_none_or(|(source, _)| source == &e.name)
                {
                    writers.entry(net).or_default().push(i);
                    outputs[i].push(net.as_str());
                }
            }
        }
        // Flat cards connected by conducting terminals form a single block.
        // Keep hierarchical primitives with their innermost owning instance.
        let mut ids = vec![String::new(); elements.len()];
        for (i, e) in elements.iter().enumerate() {
            if let Some((instance, _)) = e.name.rsplit_once('.') {
                ids[i] = instance.to_owned();
            }
        }
        let mut visited = BTreeSet::new();
        for i in 0..elements.len() {
            if !ids[i].is_empty() {
                continue;
            }
            let mut group = vec![i];
            ids[i] = elements[i].name.clone();
            let mut pos = 0;
            while pos < group.len() {
                for net in &outputs[group[pos]] {
                    if !visited.insert(*net) {
                        continue;
                    }
                    for &j in &writers[net] {
                        if ids[j].is_empty() {
                            ids[j] = elements[i].name.clone();
                            group.push(j);
                        }
                    }
                }
                pos += 1;
            }
            let label = group
                .iter()
                .map(|&j| &elements[j].name)
                .min()
                .unwrap()
                .clone();
            for j in group {
                ids[j] = label.clone();
            }
        }
        // A shared KCL row creates reciprocal edges among its writers.
        // Connect them through one deterministic representative to avoid
        // a quadratic clique on high-fanout nets.
        for (net, sources) in writers {
            let first = sources.iter().map(|&i| &ids[i]).min().unwrap();
            for i in sources {
                if &ids[i] != first {
                    g.edges
                        .entry(ids[i].clone())
                        .or_default()
                        .insert(first.clone());
                }
            }
            g.driver.insert(net.to_owned(), first.clone());
        }
        let models = deck
            .models
            .iter()
            .map(|(name, model)| (name.clone(), Arc::new(Model::new(model))))
            .collect();
        for (i, e) in elements.iter().enumerate() {
            let id = &ids[i];
            let stamp = Stamp::new(deck, i, &models);
            if g.owner.insert(e.name.clone(), id.clone()).is_some() {
                return Err(error(format!("duplicate primitive {}", e.name)));
            }
            g.blocks
                .entry(id.clone())
                .or_default()
                .stamps
                .insert(e.name.clone(), stamp);
            for net in e.nodes.iter().filter(|n| n.as_str() != "0") {
                let Some(driver) = g.driver.get(net) else {
                    g.compatible = false;
                    continue;
                };
                if driver != id {
                    g.edges
                        .entry(driver.clone())
                        .or_default()
                        .insert(id.clone());
                }
            }
        }
        for block in g.blocks.values_mut() {
            block.finish();
        }
        Ok(g)
    }

    fn cyclic(&self, cone: &Names) -> bool {
        let mut degree: BTreeMap<_, _> = cone.iter().map(|id| (id, 0usize)).collect();
        for id in cone {
            for next in self.edges.get(id).into_iter().flatten() {
                if let Some(count) = degree.get_mut(next) {
                    *count += 1;
                }
            }
        }
        let mut ready: Vec<_> = degree
            .iter()
            .filter_map(|(&id, &n)| (n == 0).then_some(id))
            .collect();
        let mut done = 0;
        while let Some(id) = ready.pop() {
            done += 1;
            for next in self.edges.get(id).into_iter().flatten() {
                if let Some(count) = degree.get_mut(next) {
                    *count -= 1;
                    if *count == 0 {
                        ready.push(next);
                    }
                }
            }
        }
        done != cone.len()
    }
}

#[derive(Debug)]
struct Design {
    graph: Graph,
    // Preserve private timebase fields (including TMAX and the startup seed)
    // for the parser's own equality check. Referenced models live in Graph.
    analysis: SpiceDeck,
}

impl Design {
    fn same_analysis(&self, other: &Self) -> bool {
        self.analysis.same_non_element_state(&other.analysis)
            && self.analysis.frequency_lines == other.analysis.frequency_lines
    }

    fn diff(&self, new: &Self) -> NetlistEcoDiff {
        let old = &self.graph;
        let edited = &new.graph;
        let mut diff = NetlistEcoDiff {
            analysis_changed: !self.same_analysis(new),
            topology_changed: old.edges != edited.edges,
            ..NetlistEcoDiff::default()
        };
        let names: BTreeSet<_> = old.blocks.keys().chain(edited.blocks.keys()).collect();
        for id in names {
            match (old.blocks.get(id), edited.blocks.get(id)) {
                (Some(a), Some(b)) if a.hash == b.hash && a == b => {
                    diff.unchanged_blocks.push(id.clone())
                }
                (Some(a), Some(b)) => {
                    diff.changed_blocks.push(id.clone());
                    diff.topology_changed |= !a.same_topology(b);
                }
                _ => {
                    diff.added_or_removed_blocks.push(id.clone());
                    diff.topology_changed = true;
                }
            }
        }
        // Old fanout is needed when a driver or a connection was removed.
        let mut pending: Vec<_> = diff
            .changed_blocks
            .iter()
            .chain(&diff.added_or_removed_blocks)
            .cloned()
            .collect();
        let mut seen = Names::new();
        while let Some(id) = pending.pop() {
            if seen.insert(id.clone()) {
                for graph in [old, edited] {
                    if let Some(next) = graph.edges.get(&id) {
                        pending.extend(next.iter().cloned());
                    }
                }
            }
        }
        diff.affected_cone = seen
            .into_iter()
            .filter(|id| edited.blocks.contains_key(id))
            .collect();
        diff
    }
}

// SpiceTemplate::from_nominal_stream expects folded cards without the title.
// Retain the cards so a restricted build can use the very same declarations.
fn parse_cards(sp: &str) -> Result<(Vec<String>, SpiceTemplate)> {
    let mut lines: Vec<String> = vec![];
    for raw in sp.lines().skip(1) {
        let text = raw.split(';').next().unwrap().trim();
        if text.is_empty() || text.starts_with('*') {
            continue;
        }
        if let Some(tail) = text.strip_prefix('+') {
            let prev = lines
                .last_mut()
                .ok_or_else(|| error("unexpected continuation"))?;
            prev.push(' ');
            prev.push_str(tail);
        } else {
            lines.push(text.to_owned());
        }
    }
    let template = SpiceTemplate::from_nominal_stream(lines.iter().map(|line| (line, None)))?;
    Ok((lines, template))
}

fn build(
    template: SpiceTemplate,
    configure: impl FnOnce(&mut CircuitBuilder) -> Result<()>,
) -> Result<(Circuit, SpiceDeck)> {
    if template.grid().point_count() != 1 {
        return Err(error("delta requires a single SPICE analysis point"));
    }
    let mut c = CircuitBuilder::new().build()?;
    let mut parsed = None;
    let template = template.with_meyer_mos1();
    // The empty model cache only admits built-in devices. The callback sees
    // the exact expanded, parameter-bound cards used for this assembly.
    c.apply_parameters_with(&template, 0, &[], &DeckModelCache::default(), |deck, b| {
        parsed = Some(deck.clone());
        configure(b)
    })?;
    Ok((c, parsed.unwrap()))
}

fn frozen_tolerances(b: &mut CircuitBuilder) -> Result<()> {
    b.set_newton_tolerances(1e-11, 1e-15, 1e-12)
}

struct Input {
    design: Arc<Design>,
    lines: Vec<String>,
    circuit: Circuit,
    tolerances: [f64; 3],
}

impl Input {
    fn parse(sp: &str) -> Result<Self> {
        let (lines, template) = parse_cards(sp)?;
        Self::from_template(lines, template)
    }

    fn from_template(lines: Vec<String>, template: SpiceTemplate) -> Result<Self> {
        // Keep the deck's LTE budget separate from the tighter Newton solve.
        let mut tolerances = [0.; 3];
        let (circuit, mut analysis) = build(template, |b| {
            tolerances = b.newton_tolerances();
            frozen_tolerances(b)
        })?;
        let graph = Graph::new(&analysis, &circuit)?;
        analysis.models = Default::default();
        Ok(Self {
            design: Arc::new(Design { graph, analysis }),
            lines,
            circuit,
            tolerances,
        })
    }

    fn grid(&self) -> Result<(Config, Vec<f64>)> {
        let deck = &self.design.analysis;
        let mut cfg = deck.transient_config()?;
        let (print, stop) = deck.tran.ok_or_else(|| error("missing .tran"))?;
        let h = print.min(cfg.max_step);
        let count = stop / h;
        let rounded = count.round();
        let steps = if rounded > 0. && (rounded - count).abs() <= 2. * f64::EPSILON * count {
            rounded as usize
        } else {
            (count.ceil() as usize).max(1)
        };
        let mut times = Vec::new();
        times
            .try_reserve_exact(steps.saturating_add(1))
            .map_err(|_| error("delta grid too large"))?;
        times.extend((0..steps).map(|i| i as f64 * h));
        times.push(stop);
        // A small discrete residual cannot detect a missed pulse or the
        // numerical damping of an LC mode. Require at least two intervals
        // across each source segment and leave LC dynamics to LTE control.
        let has = |kind| deck.elements().iter().any(|e| e.kind == kind);
        if (!deck.options.contains_key("method") || cfg.method == Method::BackwardEuler)
            && 2. * h <= self.circuit.min_source_interval()
            && h <= self.circuit.max_source_step()
            && !(has('l') && has('c'))
            && !self.circuit.initial_source_jump()
            && self.circuit.before_source_jump(0., stop).is_none()
        {
            cfg.method = Method::BackwardEuler;
            cfg.adaptive = false;
            cfg.initial_step = h;
            cfg.max_step = h;
            // A decimal clock and a computed PULSE corner can round to
            // adjacent times. Prefer the actual corner to a tiny extra step.
            let mut last = 0.;
            while let Some(t) = self.circuit.next_break(last).filter(|&t| t < stop) {
                if t <= last {
                    return Err(error("non-increasing delta source corners"));
                }
                let i = (t / h).round() as usize;
                if i < steps && (times[i] - t).abs() <= 8. * f64::EPSILON * t {
                    times[i] = t;
                } else {
                    times.push(t);
                }
                last = t;
            }
            times.sort_unstable_by(f64::total_cmp);
        }
        if times.windows(2).any(|w| w[0] >= w[1])
            || (times.len() - 1)
                .checked_mul(self.design.graph.blocks.len())
                .is_none()
        {
            return Err(error("invalid delta grid"));
        }
        Ok((cfg, times))
    }
}

/// Diff effective cards, including resolved parameter expressions and local
/// model bindings. Analysis changes are reported separately from device edits.
pub fn diff_spice_netlists(base_sp: &str, edited_sp: &str) -> Result<NetlistEcoDiff> {
    let old = Input::parse(base_sp)?;
    let new = Input::parse(edited_sp)?;
    Ok(old.design.diff(&new.design))
}

type Wave = Arc<[f64]>;

#[derive(Debug, Clone, Default)]
struct Layout {
    nodes: BTreeMap<String, usize>,
    branches: BTreeMap<String, usize>,
}

impl Layout {
    fn new(c: &Circuit, deck: &SpiceDeck) -> Self {
        let mut layout = Self::default();
        for e in deck.elements() {
            for pin in &e.nodes {
                if let Some(node) = c.node(pin).filter(|&n| n != GROUND) {
                    layout.nodes.insert(pin.clone(), node.0);
                }
            }
            if let Some(row) = c.branch(&e.name) {
                layout.branches.insert(e.name.clone(), row.0);
            }
        }
        layout
    }

    fn complete(&self, c: &Circuit) -> bool {
        let rows: BTreeSet<_> = self
            .nodes
            .values()
            .chain(self.branches.values())
            .copied()
            .collect();
        rows.len() == self.nodes.len() + self.branches.len()
            && rows.into_iter().eq(0..c.initial().len())
    }
}

/// Rows are immutable, so the reused waveforms can share their original allocation.
#[derive(Clone, Debug)]
pub struct NetlistTrajectory {
    design: Arc<Design>,
    layout: Layout,
    times: Wave,
    rows: Vec<Wave>,
    frozen: bool,
}

impl NetlistTrajectory {
    pub fn times(&self) -> &[f64] {
        &self.times
    }

    pub fn voltage(&self, node: &str) -> Option<&[f64]> {
        self.layout
            .nodes
            .get(&node.to_ascii_lowercase())
            .map(|&i| self.rows[i].as_ref())
    }

    pub fn branch_current(&self, branch: &str) -> Option<&[f64]> {
        self.layout
            .branches
            .get(&branch.to_ascii_lowercase())
            .map(|&i| self.rows[i].as_ref())
    }

    pub fn block_hash(&self, name: &str) -> Option<u64> {
        self.design
            .graph
            .blocks
            .get(&name.to_ascii_lowercase())
            .map(|b| b.hash)
    }

    /// All blocks times the number of grid intervals, on the same basis as
    /// [NetlistDeltaRun::block_steps]. Adaptive substeps and verification are excluded.
    pub fn cold_block_steps(&self) -> usize {
        self.design.graph.blocks.len() * (self.times.len() - 1)
    }

    /// SHA-256 over length-prefixed times and every edited MNA row in solver order.
    /// All lengths and IEEE-754 bit patterns are little-endian u64 words.
    pub fn trajectory_sha256(&self) -> String {
        let mut bytes = vec![];
        for wave in std::iter::once(&self.times).chain(&self.rows) {
            bytes.extend_from_slice(&(wave.len() as u64).to_le_bytes());
            for v in wave.iter() {
                bytes.extend_from_slice(&v.to_le_bytes());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

fn transient(
    c: Circuit,
    cfg: Config,
    times: &[f64],
    frozen: bool,
    steps: &mut usize,
) -> Result<Vec<Wave>> {
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    let mut rows: Vec<_> = sim.x.iter().map(|&v| vec![v]).collect();
    if frozen {
        for &t in &times[1..] {
            *steps += 1;
            sim.frozen_adjoint_step(t, Method::BackwardEuler)?;
            for (row, &v) in rows.iter_mut().zip(sim.x.iter()) {
                row.push(v);
            }
        }
    } else {
        // Like sim, integrate through the stop and sample dense output.
        // Forcing a landing at every display point changes the LTE history.
        let stop = times[times.len() - 1];
        let mut next = 1;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            while next < times.len() && times[next] <= step.end {
                let u = (times[next] - step.start) / (step.end - step.start);
                for (i, row) in rows.iter_mut().enumerate() {
                    row.push(if times[next] == step.end {
                        sim.x[i]
                    } else {
                        step.node_at(Node(i), u)
                    });
                }
                next += 1;
            }
            sim.recycle_step(step);
        }
    }
    if rows
        .iter()
        .any(|row| row.len() != times.len() || !crate::linear::all_finite(row))
    {
        return Err(error("invalid delta trajectory"));
    }
    Ok(rows.into_iter().map(Wave::from).collect())
}

// Start a fresh history at DC and at each source corner. Even an unrelated
// clock can put a corner on every tick, so never spend a full tick repeating
// the candidate's Euler step. The substep evaluates the sources at its own
// endpoint and supplies the outgoing charge and flux history for Gear-2.
//
// For z = hλ the combined restart has R(z) = (496 + 225z)/((16-z)(31-15z)).
// Both poles are positive, |R(iw)| <= 1 and R tends to zero at infinity
// (L-stable). At small w the amplitude loss is w²/62 versus Euler's w²/2.
fn gear_replay_step(replay: &mut Simulator, end: f64) -> Result<()> {
    let start = replay.time;
    if start == 0. || replay.circuit.is_corner(start) {
        let sub_end = start + (end - start) / 16.;
        if !(start < sub_end && sub_end < end) {
            return Err(error("unrepresentable Gear-2 restart substep"));
        }
        let step = replay.frozen_adjoint_step(sub_end, Method::BackwardEuler)?;
        replay.recycle_step(step);
    }
    let step = replay.frozen_adjoint_step(end, Method::Gear2)?;
    replay.recycle_step(step);
    Ok(())
}

impl Input {
    fn check_lte(&self, cfg: &Config, times: &[f64], rows: &[Wave]) -> Result<()> {
        if !self.circuit.has_storage() {
            return Ok(());
        }
        let [reltol, abstol, vntol] = self.tolerances;
        let mut limits = Vec::with_capacity(rows.len());
        for (i, wave) in rows.iter().enumerate() {
            // All KVL rows (including inductors and controlled voltage
            // sources) have current unknowns, so their absolute floor is in A.
            let atol = if self.circuit.source_branch(i) {
                abstol
            } else {
                vntol
            };
            // Scale each row by its peak-to-peak excursion. A DC offset
            // must not buy a larger budget for damping the same signal.
            let (lo, hi) = wave
                .iter()
                .fold((wave[0], wave[0]), |(lo, hi), &v| (lo.min(v), hi.max(v)));
            let tol = atol + reltol * (hi - lo);
            // The former BE step-doubling test allowed 2 tolerances for
            // half the estimated error. Gear-2 estimates the full BE error.
            let limit = 4. * tol;
            if !limit.is_finite() {
                return Err(error(format!(
                    "invalid backward Euler tolerance at row {i}"
                )));
            }
            limits.push(limit);
            // Only charge and flux states are integrated. Algebraic rows
            // can follow a corner exactly even when their slope jumps.
            if !self.circuit.has_charge_storage(i) {
                continue;
            }
            // Each backward difference estimates the rate at the right
            // endpoint. Start at DC with zero rate. The difference from
            // trapezoidal integration is h² x'' / 2 to leading order, also
            // on unequal steps around source corners and at the final stop.
            let mut previous_rate = 0.;
            for k in 1..times.len() {
                let h = times[k] - times[k - 1];
                let rate = (wave[k] - wave[k - 1]) / h;
                let lte = 0.5 * h * (rate - previous_rate).abs();
                if !lte.is_finite() || lte > tol {
                    return Err(error(format!(
                        "backward Euler LTE {lte:e} exceeds {tol:e} at sample {k}, row {i}"
                    )));
                }
                previous_rate = rate;
            }
        }

        // Carry variable-step BDF2 from its own DC state. Only compare at
        // mesh points, never substituting a value from the candidate.
        let mut config = cfg.clone();
        config.method = Method::Gear2;
        let mut replay = Simulator::new(self.circuit.worker_clone()?, config, vec![], true)?;
        for (k, &end) in times.iter().enumerate().skip(1) {
            gear_replay_step(&mut replay, end)?;
            for (i, (&value, &limit)) in replay.x.iter().zip(&limits).enumerate() {
                let diff = (rows[i][k] - value).abs();
                if !diff.is_finite() || diff > limit {
                    return Err(error(format!(
                        "backward Euler / Gear-2 difference {diff:e} exceeds {limit:e} at sample {k}, row {i}"
                    )));
                }
            }
        }
        Ok(())
    }

    fn certifiable(&self, cfg: &Config, layout: &Layout) -> bool {
        let deck = &self.design.analysis;
        !cfg.adaptive
            && cfg.method == Method::BackwardEuler
            && !cfg.uic
            && deck.ic.is_empty()
            && deck.capacitor_ic.is_empty()
            // Model capacitors can carry inline ICs outside the deck override map.
            && self.circuit.capacitor_ics().is_empty()
            && self.design.graph.compatible
            && layout.complete(&self.circuit)
    }

    fn adaptive(&self, times: &[f64]) -> Result<Vec<Wave>> {
        // Newton tolerances also affect the adaptive step history.
        // Rebuild with the deck's own settings, just as sim does.
        let template =
            SpiceTemplate::from_nominal_stream(self.lines.iter().map(|line| (line, None)))?;
        let (c, deck) = build(template, |_| Ok(()))?;
        let mut config = deck.transient_config()?;
        config.spd_ldlt = c.sparse_rc_candidate();
        transient(c, config, times, false, &mut 0)
    }

    fn cold(&self) -> Result<NetlistTrajectory> {
        let (cfg, times) = self.grid()?;
        let layout = Layout::new(&self.circuit, &self.design.analysis);
        let fixed = || -> Result<Vec<Wave>> {
            let rows = transient(
                self.circuit.worker_clone()?,
                cfg.clone(),
                &times,
                true,
                &mut 0,
            )?;
            self.check_lte(&cfg, &times, &rows)?;
            Ok(rows)
        };
        let (rows, frozen) = match self.certifiable(&cfg, &layout).then(fixed) {
            Some(Ok(rows)) => (rows, true),
            // Never reuse a trajectory after a rejected step or error check.
            _ => (self.adaptive(&times)?, false),
        };
        Ok(NetlistTrajectory {
            design: self.design.clone(),
            layout,
            times: times.into(),
            rows,
            frozen,
        })
    }
}

/// Solve the complete deck, including all voltage-source currents. Retry
/// adaptively if the frozen trajectory fails the local or Gear-2 check.
/// The first line is the SPICE title. A transient analysis is required.
pub fn cold_spice_netlist(sp: &str) -> Result<NetlistTrajectory> {
    Input::parse(sp)?.cold()
}

// The current through a grounded ideal voltage source can change even though
// its voltage is prescribed. Eliminate just that branch by KCL and put the
// current back before independently evaluating the full residual.
struct Rail {
    voltage: usize,
    current: usize,
    positive: bool,
}

struct Candidate {
    trajectory: NetlistTrajectory,
    // (edited row, actual voltage observed inside the restricted solve).
    drives: Vec<(usize, Wave)>,
    rails: Vec<Rail>,
}

impl Input {
    // For ordinary RC and intrinsic MOS1 cones the approved delta_eco
    // device vocabulary is exact. Avoid re-elaborating the hierarchy and
    // solve just this joined cone. No guessed intrinsics, extra charge
    // stamps, shunts, or interpolation to another mesh are permitted.
    fn primitive_cone(
        &self,
        cone: &Names,
        cuts: &Names,
        base: &NetlistTrajectory,
    ) -> Option<(MerkleNetlist, Layout)> {
        let deck = &self.design.analysis;
        if deck.options.contains_key("rshunt")
            || deck.options.contains_key("cshunt")
            || base
                .times
                .iter()
                .enumerate()
                .any(|(i, &t)| t != i as f64 * base.times[1])
        {
            return None;
        }
        let graph = &self.design.graph;
        let mut layout = Layout::default();
        let mut local = |pin: &str| {
            if pin == "0" {
                return GROUND;
            }
            let next = layout.nodes.len();
            Node(*layout.nodes.entry(pin.to_owned()).or_insert(next))
        };
        let mut devices = vec![];
        for id in cone {
            for (name, stamp) in &graph.blocks[id].stamps {
                match (stamp.kind, stamp.pins.as_slice(), stamp.fields.as_slice()) {
                    (kind @ ('r' | 'c'), [p, n], [Field::Number(m), Field::Number(value)])
                        if stamp.model.is_none() && *m == 1_f64.to_bits() =>
                    {
                        let value = f64::from_bits(*value);
                        let (p, n) = (local(p), local(n));
                        devices.push(match kind {
                            'r' if value > 1e-6 => Device::Resistor(p, n, value),
                            'c' if value > 0. => Device::Capacitor(p, n, value),
                            _ => return None,
                        });
                    }
                    ('m', [d, g, s, b], _) => {
                        let mut mos = self.circuit.mos1_instance(name)?.clone();
                        // The netlist builder can stamp junction charges
                        // separately from the temperature-adjusted channel.
                        if stamp.model.as_ref()?.numeric.iter().any(|(key, _)| {
                            matches!(
                                key.as_str(),
                                "cj" | "cjsw" | "cbd" | "cbs" | "rd" | "rs" | "rsh"
                            )
                        }) || mos.meyer_cox != 0.
                        {
                            return None;
                        }
                        mos.terminals = [local(d), local(g), local(s), local(b)];
                        devices.push(Device::Mos1(Box::new(mos)));
                    }
                    _ => return None,
                }
            }
        }
        for pin in cuts {
            let points = base
                .times
                .iter()
                .copied()
                .zip(base.voltage(pin)?.iter().copied())
                .collect();
            devices.push(Device::Voltage(local(pin), GROUND, Source::Pwl(points)));
        }
        let block = EcoBlock {
            nodes: layout.nodes.len(),
            devices,
        };
        Some((MerkleNetlist::new(vec![block], vec![]).ok()?, layout))
    }

    fn restricted(
        &self,
        cone: &Names,
        cuts: &Names,
        base: &NetlistTrajectory,
    ) -> Result<(Circuit, Layout)> {
        let graph = &self.design.graph;
        let mut roots = BTreeMap::new();
        let mut selected = Names::new();
        for (name, id) in &graph.owner {
            let root = name.split('.').next().unwrap();
            let active = cone.contains(id);
            if roots
                .insert(root, active)
                .is_some_and(|prev| prev != active)
            {
                return Err(error("cannot split a nested instance call"));
            }
            if active {
                selected.insert(name.clone());
            }
        }
        // Filter only root primitive cards and X calls. Declarations,
        // continuations and bodies are elaborated by the same reader again.
        let mut depth = 0usize;
        let lines = self.lines.iter().filter_map(|line| {
            let cmd = line.split_whitespace().next()?.to_ascii_lowercase();
            match cmd.as_str() {
                ".subckt" => depth += 1,
                ".ends" => depth = depth.saturating_sub(1),
                _ if depth == 0 && roots.get(escape_spice_name(&cmd).as_ref()) == Some(&false) => {
                    return None
                }
                _ => {}
            }
            Some(line.as_str())
        });
        let template = SpiceTemplate::from_nominal_stream(lines.map(|line| (line, None)))?;
        let (c, mut local) = build(template, |b| {
            frozen_tolerances(b)?;
            for pin in cuts {
                let node = b
                    .existing_node(pin)
                    .ok_or_else(|| error(format!("unknown cut {pin}")))?;
                let v = base
                    .voltage(pin)
                    .ok_or_else(|| error(format!("missing cached drive {pin}")))?;
                let points = base.times.iter().copied().zip(v.iter().copied()).collect();
                b.voltage(node, GROUND, Source::Pwl(points));
            }
            Ok(())
        })?;
        // Never trust a source filter as a proof of the assembled subproblem.
        // Confirm exact membership, binding and model data before any solve.
        let models = local
            .models
            .iter()
            .map(|(k, m)| (k.clone(), Arc::new(Model::new(m))))
            .collect();
        for (i, e) in local.elements().iter().enumerate() {
            if !selected.remove(&e.name)
                || Stamp::new(&local, i, &models)
                    != graph.blocks[&graph.owner[&e.name]].stamps[&e.name]
            {
                return Err(error(format!("inconsistent restricted stamp {}", e.name)));
            }
        }
        local.models = Default::default();
        if !selected.is_empty() || !self.design.analysis.same_non_element_state(&local) {
            return Err(error("restricted deck changed analysis or lost stamps"));
        }
        let layout = Layout::new(&c, &local);
        Ok((c, layout))
    }

    fn compose(
        &self,
        cone: &Names,
        base: &NetlistTrajectory,
        config: &Config,
        layout: Layout,
        work: &mut usize,
    ) -> Result<Candidate> {
        let graph = &self.design.graph;
        let mut cuts = Names::new();
        for id in cone {
            for stamp in graph.blocks[id].stamps.values() {
                for pin in &stamp.pins {
                    if pin != "0" && !cone.contains(&graph.driver[pin]) {
                        cuts.insert(pin.clone());
                    }
                }
            }
        }
        let (local, solved) = if cone.is_empty() {
            (Layout::default(), vec![])
        } else if let Some((net, layout)) = self.primitive_cone(cone, &cuts, base) {
            let steps = base.times.len() - 1;
            *work = cone.len() * steps;
            let trace = net.cold(base.times[1], steps)?;
            let waves = (0..layout.nodes.len())
                .map(|i| Wave::from(trace.voltage(0, Node(i)).unwrap()))
                .collect();
            (layout, waves)
        } else {
            let (c, local) = self.restricted(cone, &cuts, base)?;
            let mut steps = 0;
            let solved = transient(c, config.clone(), &base.times, true, &mut steps);
            *work = steps * cone.len();
            (local, solved?)
        };
        let mut rows = vec![Wave::default(); self.circuit.initial().len()];
        let missing = || error("incomplete delta row mapping");
        for (name, &row) in &layout.nodes {
            rows[row] = if cone.contains(graph.driver.get(name).ok_or_else(missing)?) {
                solved[*local.nodes.get(name).ok_or_else(missing)?].clone()
            } else {
                base.rows[*base.layout.nodes.get(name).ok_or_else(missing)?].clone()
            };
        }
        for (name, &row) in &layout.branches {
            rows[row] = if cone.contains(&graph.owner[name]) {
                solved[*local.branches.get(name).ok_or_else(missing)?].clone()
            } else {
                base.rows[*base.layout.branches.get(name).ok_or_else(missing)?].clone()
            };
        }
        let mut drives = vec![];
        let mut rails = vec![];
        for pin in &cuts {
            let voltage = *layout.nodes.get(pin).ok_or_else(missing)?;
            drives.push((
                voltage,
                solved[*local.nodes.get(pin).ok_or_else(missing)?].clone(),
            ));
            if let Some((source, positive)) = graph.rails.get(pin) {
                let current = *layout.branches.get(source).ok_or_else(missing)?;
                rails.push(Rail {
                    voltage,
                    current,
                    positive: *positive,
                });
            }
        }
        let trajectory = NetlistTrajectory {
            design: self.design.clone(),
            layout,
            times: base.times.clone(),
            rows,
            frozen: false,
        };
        Ok(Candidate {
            trajectory,
            drives,
            rails,
        })
    }
}

struct Chunk {
    cert: Certificate,
    currents: Vec<Vec<f64>>,
}

impl Candidate {
    fn verify_chunk(
        &self,
        c: &Circuit,
        start: usize,
        end: usize,
        cfg: DeltaConfig,
    ) -> Result<Chunk> {
        let trace = &self.trajectory;
        let times = &trace.times;
        let kvl_tol_v = cfg.boundary_tol.min(1e-12);
        let kcl_tol_a = cfg.wf_tol.min(1e-12);
        let mut cert = Certificate::default();
        let mut currents = vec![Vec::new(); self.rails.len()];
        let mut x = c.initial();
        let load = |x: &mut [f64], k: usize| -> Result<()> {
            for (v, wave) in x.iter_mut().zip(&trace.rows) {
                *v = wave[k];
                if !v.is_finite() {
                    return Err(error("non-finite composite"));
                }
            }
            for rail in &self.rails {
                x[rail.current] = 0.;
            }
            Ok(())
        };
        // Reconstruct the preceding rail currents before taking the chunk's
        // initial charge. Only the extra seed uses zero ideal-source currents,
        // which carry no storage. Inductor currents always come from the trace.
        let first = start.saturating_sub(usize::from(!self.rails.is_empty()));
        let mut previous = if first == 0 {
            vec![]
        } else {
            load(&mut x, first - 1)?;
            c.charges_at(times[first - 1], &x)?
        };
        for k in first..end {
            load(&mut x, k)?;
            for (row, wave) in &self.drives {
                let error_v = (x[*row] - wave[k]).abs();
                cert.max_port_error_v = cert.max_port_error_v.max(error_v);
                if x[*row].to_bits() != wave[k].to_bits() {
                    return Err(error(format!(
                        "stale cut at sample {k}, row {row} (error {error_v:e} V)"
                    )));
                }
            }
            let residual = |x: &[f64]| -> Result<(Vec<f64>, Vec<f64>)> {
                let t = times[k];
                let q = c.charges_at(t, x)?;
                let mut r = if k == 0 {
                    c.dc_residual(t, x)?
                } else {
                    c.flow(t, x)?
                };
                if k > 0 {
                    let dt = t - times[k - 1];
                    for ((v, &now), &last) in r.iter_mut().zip(&q).zip(&previous) {
                        *v += (now - last) / dt;
                    }
                }
                Ok((r, q))
            };
            if !self.rails.is_empty() {
                let (r, _) = residual(&x)?;
                for (rail, out) in self.rails.iter().zip(&mut currents) {
                    let current = if rail.positive {
                        -r[rail.voltage]
                    } else {
                        r[rail.voltage]
                    };
                    x[rail.current] = current;
                    if k >= start {
                        out.push(current);
                    }
                }
                if k < start {
                    previous = c.charges_at(times[k], &x)?;
                    continue;
                }
            }
            let (r, q) = residual(&x)?;
            previous = q;
            for (row, v) in r.into_iter().enumerate() {
                let (max, tol) = if c.source_branch(row) {
                    (&mut cert.max_kvl_v, kvl_tol_v)
                } else {
                    (&mut cert.max_kcl_a, kcl_tol_a)
                };
                if !v.is_finite() || v.abs() > tol {
                    return Err(error(format!(
                        "edited residual {v:e} at sample {k}, row {row}"
                    )));
                }
                *max = max.max(v.abs());
            }
        }
        Ok(Chunk { cert, currents })
    }

    fn verify(mut self, c: &Circuit, cfg: DeltaConfig) -> Result<(NetlistTrajectory, Certificate)> {
        let n = self.trajectory.times.len();
        let lanes = cfg.workers.min(n);
        let split = |i: usize| (n / lanes) * i + i.min(n % lanes);
        // Exactly one indexed chunk per lane. Private workspaces keep device
        // evaluation parallel, and the reduction follows increasing time.
        let chunks = BranchPool::map_sweep(
            lanes,
            lanes,
            || c.worker_clone(),
            |worker, i| self.verify_chunk(worker, split(i), split(i + 1), cfg),
        )?;
        let mut cert = Certificate::default();
        for chunk in &chunks {
            cert.max_kcl_a = cert.max_kcl_a.max(chunk.cert.max_kcl_a);
            cert.max_kvl_v = cert.max_kvl_v.max(chunk.cert.max_kvl_v);
            cert.max_port_error_v = cert.max_port_error_v.max(chunk.cert.max_port_error_v);
        }
        for (i, rail) in self.rails.iter().enumerate() {
            self.trajectory.rows[rail.current] = chunks
                .iter()
                .flat_map(|ch| ch.currents[i].iter().copied())
                .collect();
        }
        Ok((self.trajectory, cert))
    }
}

impl Input {
    fn fallback(
        &self,
        diff: NetlistEcoDiff,
        reason: DeltaFallbackReason,
        detail: impl Into<String>,
        work: usize,
    ) -> Result<NetlistDeltaRun> {
        Ok(self.cold()?.into_fallback(diff, reason, detail, work))
    }
}

impl NetlistTrajectory {
    fn into_fallback(
        self,
        diff: NetlistEcoDiff,
        reason: DeltaFallbackReason,
        detail: impl Into<String>,
        work: usize,
    ) -> NetlistDeltaRun {
        NetlistDeltaRun {
            block_steps: work + self.cold_block_steps(),
            trajectory: self,
            diff,
            regime: DeltaRegime::ChaoticFallback1x,
            fallback_reason: Some(reason),
            fallback_detail: Some(detail.into()),
            certificate: None,
            reused_blocks: vec![],
        }
    }
}

/// Run a transient ECO on two SPICE texts. Pass a borrowed baseline to avoid
/// a cold base solve, or None to build it here. Both decks must parse.
/// Failure to elaborate a parsed base invalidates every block of the edited
/// deck. The edited analysis must always be valid.
///
/// For netlist certification, `boundary_tol` (V) and `wf_tol` (A) can tighten
/// the 1e-12 KVL and KCL limits respectively. Cut voltages must match bitwise.
/// Screen local charge and flux errors against the row tolerance, defined as
/// VNTOL for voltages or ABSTOL for currents plus RELTOL times that row's
/// peak-to-peak swing. On decks with storage, every row must also agree with
/// an independent Gear-2 replay within four row tolerances at each step.
/// A growing oscillation beyond the mesh resolution can be damped by both
/// backward Euler and Gear-2 and escape this check.
pub fn run_netlist_delta<'a>(
    base_sp: &str,
    edited_sp: &str,
    baseline_cache: impl Into<Option<&'a NetlistTrajectory>>,
    cfg: DeltaConfig,
) -> Result<NetlistDeltaRun> {
    use DeltaFallbackReason::*;
    if cfg.workers == 0
        || [
            cfg.boundary_tol,
            cfg.wf_tol,
            cfg.phase_tol,
            cfg.phase_amplitude_tol,
        ]
        .iter()
        .any(|v| !v.is_finite() || *v < 0.)
    {
        return Err(error("invalid delta controls"));
    }
    let edited = Input::parse(edited_sp)?;
    let new = &edited.design.graph;
    let (lines, template) = parse_cards(base_sp)?;
    let base = match Input::from_template(lines, template) {
        Ok(base) => base,
        Err(e) => {
            let all: Vec<_> = new.blocks.keys().cloned().collect();
            let diff = NetlistEcoDiff {
                topology_changed: true,
                added_or_removed_blocks: all.clone(),
                affected_cone: all,
                ..Default::default()
            };
            return edited.fallback(diff, TopologyIncompatible, e.to_string(), 0);
        }
    };
    let diff = base.design.diff(&edited.design);
    if diff.analysis_changed {
        return edited.fallback(
            diff,
            AnalysisChanged,
            "SPICE analysis or timebase changed",
            0,
        );
    }
    if diff.topology_changed || !new.compatible || !base.design.graph.compatible {
        return edited.fallback(
            diff,
            TopologyIncompatible,
            "incompatible SPICE partitions",
            0,
        );
    }
    for id in &diff.changed_blocks {
        let old = &base.design.graph.blocks[id];
        if new.blocks[id]
            .stamps
            .iter()
            .any(|(name, s)| s.kind == 'v' && old.stamps.get(name) != Some(s))
        {
            return edited.fallback(
                diff,
                GlobalDriveChanged,
                "independent voltage drive changed",
                0,
            );
        }
    }
    let cone: Names = diff.affected_cone.iter().cloned().collect();
    if new.cyclic(&cone) {
        return edited.fallback(
            diff,
            Feedback,
            "feedback crosses the affected partitions",
            0,
        );
    }
    if cone.len() == new.blocks.len() || (cfg.max_wf_sweeps == 0 && !cone.is_empty()) {
        return edited.fallback(diff, TopologyIncompatible, "no isolated reuse possible", 0);
    }
    let (config, times) = edited.grid()?;
    let layout = Layout::new(&edited.circuit, &edited.design.analysis);
    if !edited.certifiable(&config, &layout) {
        return edited.fallback(diff, AnalysisChanged, "edited deck cannot be certified", 0);
    }
    let cold;
    let cache = match baseline_cache.into() {
        Some(cache) => cache,
        None => {
            cold = match base.cold() {
                Ok(trace) => trace,
                Err(e) => return edited.fallback(diff, BlockSolve, e.to_string(), 0),
            };
            &cold
        }
    };
    if cache.design.graph != base.design.graph || !cache.design.same_analysis(&base.design) {
        return edited.fallback(diff, CacheMismatch, "cache belongs to another base", 0);
    }
    if times != cache.times.as_ref() {
        return edited.fallback(diff, CacheMismatch, "changed delta grid", 0);
    }
    if !cache.frozen {
        return edited.fallback(
            diff,
            AnalysisChanged,
            "baseline not on a certifiable mesh",
            0,
        );
    }
    let mut work = 0;
    let candidate = match edited.compose(&cone, cache, &config, layout, &mut work) {
        Ok(candidate) => candidate,
        Err(e) => return edited.fallback(diff, BlockSolve, e.to_string(), work),
    };
    let (mut trajectory, certificate) = match candidate.verify(&edited.circuit, cfg) {
        Ok(result) => result,
        Err(e) => return edited.fallback(diff, Verification, e.to_string(), work),
    };
    // The full MNA check restores shared rail currents before the replay.
    // On failure discard every speculative row and skip a second frozen solve.
    if let Err(e) = edited.check_lte(&config, &trajectory.times, &trajectory.rows) {
        trajectory.rows = edited.adaptive(&trajectory.times)?;
        return Ok(trajectory.into_fallback(diff, Verification, e.to_string(), work));
    }
    trajectory.frozen = true;
    Ok(NetlistDeltaRun {
        regime: DeltaRegime::SynchronousReuse,
        fallback_reason: None,
        fallback_detail: None,
        certificate: Some(certificate),
        reused_blocks: new
            .blocks
            .keys()
            .filter(|id| !cone.contains(*id))
            .cloned()
            .collect(),
        block_steps: work,
        trajectory,
        diff,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write;

    fn chain() -> String {
        let mut sp = String::from(
            "12 stage nonlinear cascade
.param load=1k cap=200f
.model clamp D (is=1p n=1)
.subckt cell in out r=1k c=200f
Gdrive 0 out in 0 1.15m
Rload out 0 {r}
Cload out 0 {c}
Dclip out 0 clamp
.ends
Vin n0 0 pulse(0 0.7 100p 80p 80p 1.5n 3n)
",
        );
        for i in 1..=12 {
            writeln!(sp, "X{i} n{} n{i} cell r={{load}} c={{cap}}", i - 1).unwrap();
        }
        // Resolve the 80 ps edges and their propagation through all stages.
        sp.push_str(".tran 20p 8n 0 80f\n.end\n");
        sp
    }

    fn edit(sp: &str) -> String {
        sp.replace("X10 n9 n10 cell r={load}", "X10 n9 n10 cell r=990")
            .replace(
                "X11 n10 n11 cell r={load} c={cap}",
                "X11 n10 n11 cell r={load} c=202f",
            )
    }

    fn max_error(a: &[f64], b: &[f64]) -> f64 {
        assert_eq!(a.len(), b.len());
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max)
    }

    fn same_bits(a: &[f64], b: &[f64]) {
        assert_eq!(a.len(), b.len());
        for (i, (x, y)) in a.iter().zip(b).enumerate() {
            assert_eq!(x.to_bits(), y.to_bits(), "sample {i}, {x} vs {y}");
        }
    }

    #[test]
    fn localized_nonlinear_subcircuit_eco() -> Result<()> {
        let sp = chain();
        let edited = edit(&sp);
        let baseline = cold_spice_netlist(&sp)?;
        let diff = diff_spice_netlists(&sp, &edited)?;
        assert_eq!(diff.changed_blocks, ["x10", "x11"]);
        assert_eq!(diff.affected_cone, ["x10", "x11", "x12"]);
        assert!(!diff.analysis_changed && !diff.topology_changed);
        let run = run_netlist_delta(&sp, &edited, &baseline, DeltaConfig::default())?;
        assert_eq!(run.diff, diff);
        assert_eq!(
            run.regime,
            DeltaRegime::SynchronousReuse,
            "{:?}",
            run.fallback_detail
        );
        let cold = cold_spice_netlist(&edited)?;
        let trace = &run.trajectory;
        same_bits(trace.times(), cold.times());
        let mut peak: f64 = 0.;
        for i in 0..=12 {
            let name = format!("n{i}");
            let delta = trace.voltage(&name).unwrap();
            let reference = cold.voltage(&name).unwrap();
            peak = peak.max(max_error(delta, reference));
            if i < 10 {
                same_bits(delta, reference);
                assert!(std::ptr::eq(delta, baseline.voltage(&name).unwrap()));
            }
        }
        let change = max_error(
            trace.voltage("n12").unwrap(),
            baseline.voltage("n12").unwrap(),
        );
        println!("12-stage ECO {}/{} block steps, peak error {peak:e} V, terminal change {change:e} V, {:?}",run.block_steps,cold.cold_block_steps(),run.certificate);
        assert!(change > 1e-3);
        assert!(peak <= 1e-12);
        assert_eq!(run.block_steps, 3 * (trace.times().len() - 1));
        assert!(3 * run.block_steps <= cold.cold_block_steps());
        Ok(())
    }

    fn check_fallback(
        base: &str,
        edited: &str,
        cache: &NetlistTrajectory,
        reason: DeltaFallbackReason,
    ) -> Result<NetlistDeltaRun> {
        let run = run_netlist_delta(base, edited, cache, DeltaConfig::default())?;
        let cold = cold_spice_netlist(edited)?;
        assert_eq!(run.regime, DeltaRegime::ChaoticFallback1x);
        assert_eq!(
            run.fallback_reason,
            Some(reason),
            "{:?}",
            run.fallback_detail
        );
        assert!(run.reused_blocks.is_empty() && run.certificate.is_none());
        if matches!(
            reason,
            DeltaFallbackReason::AnalysisChanged | DeltaFallbackReason::CacheMismatch
        ) {
            assert_eq!(run.block_steps, cold.cold_block_steps());
        }
        assert_eq!(run.trajectory.frozen, cold.frozen);
        assert_eq!(run.trajectory.trajectory_sha256(), cold.trajectory_sha256());
        assert_eq!(run.trajectory.rows.len(), cold.rows.len());
        for (actual, expected) in run.trajectory.rows.iter().zip(&cold.rows) {
            same_bits(actual, expected);
        }
        Ok(run)
    }

    #[test]
    fn cone_capacitor_ic_requires_ordinary_stepping() -> Result<()> {
        let sp = "capacitor startup
.model plate c(cap=1p)
Vdd supply 0 1
Rload supply out 1k
Cload 0 out plate
.tran 1n 8n";
        let edited = sp.replace("out plate", "out plate ic=0.25");
        let base = cold_spice_netlist(sp)?;
        assert!(base.frozen);
        let run = check_fallback(sp, &edited, &base, DeltaFallbackReason::AnalysisChanged)?;
        assert_eq!(run.diff.affected_cone, ["cload"]);
        assert!(!run.diff.analysis_changed && !run.diff.topology_changed);
        assert!(!run.trajectory.frozen);
        Ok(())
    }

    #[test]
    fn off_clock_source_corners_survive_frozen_reuse() -> Result<()> {
        let sp = "Ramp between display samples
V1 rail 0 PWL(0 0 2.5n 1 5n 0)
R1 rail out 1k
C1 out 0 1p
.tran 1n 6n 0 1.6p";
        let base = cold_spice_netlist(sp)?;
        let edited = sp.replace("1k", "2k");
        let run = parallel_reuse(sp, &edited, &base)?;
        let trace = &run.trajectory;
        // The peak falls midway between ticks 1562 and 1563.
        assert_eq!(trace.times()[1563], 2.5e-9);
        assert_eq!(trace.voltage("rail").unwrap()[1563], 1.);
        let cold = cold_spice_netlist(&edited)?;
        same_bits(trace.times(), cold.times());
        assert!(max_error(trace.voltage("out").unwrap(), cold.voltage("out").unwrap()) < 1e-12);
        Ok(())
    }

    #[test]
    fn first_step_lte_uses_deck_voltage_tolerances() -> Result<()> {
        // The first BE step moves 50 uV. Its 25 uV local error estimate
        // must be checked even without a third sample or with a DC bias.
        let sp = "One ramp step
I1 0 out PWL(0 1m 4n 1.0004m)
R1 out 0 1k
C1 out 0 1p
.tran 1n 1n";
        for deck in [sp, &sp.replace("1m 4n 1.0004m", "0 4n 400n")] {
            assert!(!cold_spice_netlist(deck)?.frozen);
            assert!(cold_spice_netlist(&format!("{deck}\n.options vntol=30u"))?.frozen);
        }
        Ok(())
    }

    #[test]
    fn gear_restarts_preserve_a_resolved_ring_and_damp_stiff_rc() -> Result<()> {
        let input = Input::parse(
            "Lossless ring and two RC loads driven by the same ramp
V1 a 0 PWL(0 0 100p 1)
G1 0 x a y 1m
G2 0 y x 0 1m
C1 x 0 1p
C2 y 0 1p
R1 a out 1k
C3 out 0 1p
R2 a stiff 10
C4 stiff 0 1f
V3 clk 0 PULSE(0 1 0 100p 100p 100p 400p)
R3 clk 0 1k
.tran 100p 10n",
        )?;
        // Exercise the replay directly, independently of the source-width gate.
        let mut cfg = input.design.analysis.transient_config()?;
        cfg.adaptive = false;
        cfg.method = Method::Gear2;
        let [x, y, out, stiff] =
            ["x", "y", "out", "stiff"].map(|n| input.circuit.node(n).unwrap().0);
        let mut replay = Simulator::new(input.circuit, cfg, vec![], true)?;
        let first = replay.circuit.next_break(0.).unwrap();
        gear_replay_step(&mut replay, first)?;
        // For h/RC = 0.1, the ramp is at 1/16 V for the Euler solve.
        // Its output is 1/2576 V, then the 15:1 BDF2 step gives 103/2093 V.
        assert!((replay.x[out] - 103. / 2093.).abs() < 1e-12);

        // After the ramp, (x, y-1) rotates by 0.1 radians per tick.
        let amplitude = |v: &[f64]| v[x].hypot(v[y] - 1.);
        let euler_loss = 1. - 1. / 1_f64.hypot(0.1);
        for _ in 1..100 {
            assert!(replay.circuit.is_corner(replay.time));
            let end = replay.circuit.next_break(replay.time).unwrap();
            let before = replay.x.clone();
            gear_replay_step(&mut replay, end)?;
            let loss = 1. - amplitude(&replay.x) / amplitude(&before);
            assert!(loss > 0. && 16. * loss < euler_loss, "loss {loss:e}");
            assert!(before[out] < replay.x[out] && replay.x[out] < 1.);
            // At h/RC = 10,000 the stiff transient dies out within a few ticks.
            assert!((1. - replay.x[stiff]).abs() <= 0.002 * (1. - before[stiff]).abs() + 1e-12);
        }
        Ok(())
    }

    #[test]
    fn gear_replay_uses_abstol_for_all_voltage_law_branches() -> Result<()> {
        let input = Input::parse(
            "Branch current tolerances
V1 in 0 1
E1 drive 0 in 0 1
L1 drive out 1u
R1 out 0 1k
H1 sense 0 V1 1k
R2 sense 0 1k
.options abstol=1p vntol=1u
.tran 1n 3n",
        )?;
        // H cards preclude partition reuse. Exercise the row check directly.
        let (cfg, times) = input.grid()?;
        let rows = transient(
            input.circuit.worker_clone()?,
            cfg.clone(),
            &times,
            true,
            &mut 0,
        )?;
        input.check_lte(&cfg, &times, &rows)?;
        for name in ["v1", "e1", "l1", "h1"] {
            let row = input.circuit.branch(name).unwrap().0;
            let mut shifted = rows.clone();
            // A constant 1 nA offset leaves the swing and local errors intact.
            for value in Arc::make_mut(&mut shifted[row]) {
                *value += 1e-9;
            }
            let err = input.check_lte(&cfg, &times, &shifted).unwrap_err();
            let detail = err.to_string();
            assert!(
                detail.contains("Gear-2 difference") && detail.ends_with(&format!("row {row}")),
                "{name}: {detail}"
            );
        }
        Ok(())
    }

    #[test]
    fn fast_edit_invalidates_a_resolved_frozen_grid() -> Result<()> {
        let sp = "Slow RC
V1 rail 0 PWL(0 0 2.5n 1 5n 0)
R1 rail out 2g
C1 out 0 1p
.tran 1n 6n";
        let base = cold_spice_netlist(sp)?;
        assert!(base.frozen);
        let edited = sp.replace("2g", "2k");
        let run = check_fallback(sp, &edited, &base, DeltaFallbackReason::Verification)?;
        assert!(run.fallback_detail.unwrap().contains("backward Euler LTE"));
        assert!(!run.trajectory.frozen);

        // At 10 ps every local estimate passes, but the accumulated
        // difference from Gear-2 still rejects the edit.
        let sp = sp.replace("1n 6n", "1n 6n 0 10p");
        let base = cold_spice_netlist(&sp)?;
        assert!(base.frozen);
        let edited = sp.replace("2g", "2k");
        let run = check_fallback(&sp, &edited, &base, DeltaFallbackReason::Verification)?;
        let detail = run.fallback_detail.unwrap();
        assert!(detail.contains("Gear-2 difference"), "{detail}");
        assert!(!run.trajectory.frozen);
        Ok(())
    }

    #[test]
    fn changed_cache_grid_rejects_empty_and_primitive_cones() -> Result<()> {
        let sp = "flat RC\nVdd supply 0 1\nRload supply out 1k\nCload out 0 1p\n.tran 1n 8n";
        let mut cache = cold_spice_netlist(sp)?;
        Arc::make_mut(&mut cache.times)[3] = cache.times[3].next_up();
        for edited in [sp, &sp.replace("1k", "2k")] {
            check_fallback(sp, edited, &cache, DeltaFallbackReason::CacheMismatch)?;
        }
        Ok(())
    }

    #[test]
    fn large_resize_preserves_cache_bits_and_full_cold_accuracy() -> Result<()> {
        // A larger shift can change the joined Newton iteration count and
        // thus the last bit of an otherwise independent upstream solution.
        let sp = chain();
        let edited = edit(&sp)
            .replace("r=990", "r=870")
            .replace("c=202f", "c=245f");
        let baseline = cold_spice_netlist(&sp)?;
        let cold = cold_spice_netlist(&edited)?;
        let run = run_netlist_delta(&sp, &edited, &baseline, Default::default())?;
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        let mut peak = 0_f64;
        for i in 0..=12 {
            let name = format!("n{i}");
            let v = run.trajectory.voltage(&name).unwrap();
            if i < 10 {
                same_bits(v, baseline.voltage(&name).unwrap());
            }
            peak = peak.max(max_error(v, cold.voltage(&name).unwrap()));
        }
        println!("Large resize peak cold error {peak:e} V");
        assert!(peak <= 1e-12);
        Ok(())
    }

    #[test]
    fn rail_and_global_feedback_fall_back_exactly() -> Result<()> {
        let rails = chain()
            .replace("Rload out 0", "Rload out rail")
            .replace(".param load", ".global rail\nVdd rail 0 0.12\n.param load");
        check_fallback(
            &rails,
            &rails.replace("0.12", "0.15"),
            &cold_spice_netlist(&rails)?,
            DeltaFallbackReason::GlobalDriveChanged,
        )?;
        let feedback = chain().replace(".tran", "Rfb n12 n1 100k\n.tran");
        check_fallback(
            &feedback,
            &feedback.replace("100k", "90k"),
            &cold_spice_netlist(&feedback)?,
            DeltaFallbackReason::Feedback,
        )?;
        Ok(())
    }

    #[test]
    fn canonical_parameters_models_and_connectivity() -> Result<()> {
        let sp = "bound cards
.param size=2k
.model dc d(is=1p n=1)
.model unused d(is=9p)
.subckt cell p r=3k
Rload p 0 {r}
Dclip p 0 dc
.ends
Xone a cell r={size}
Xtwo b cell
Rbias c 0 1k
.tran 1n 3n";
        let equal = sp
            .replace("2k", "2000")
            .replace("is=1p n=1", "n=1 is=1e-12")
            .replace("9p", "10p")
            .replace(
                "Rload p 0 {r}\nDclip p 0 dc",
                "DCLIP P 0 DC\nRLOAD 0 P {r} ; unchanged",
            );
        let d = diff_spice_netlists(sp, &equal)?;
        assert!(d.changed_blocks.is_empty() && d.affected_cone.is_empty());
        assert_eq!(d.unchanged_blocks, ["rbias", "xone", "xtwo"]);
        assert!(!d.topology_changed);
        let d = diff_spice_netlists(sp, &sp.replace("2k", "2.1k"))?;
        assert_eq!(d.changed_blocks, ["xone"]);
        let d = diff_spice_netlists(sp, &sp.replace("is=1p", "is=3p"))?;
        assert_eq!(d.changed_blocks, ["xone", "xtwo"]);
        assert!(!d.topology_changed);
        let d = diff_spice_netlists(
            sp,
            &sp.replace("Xone a", "Xone f").replace("Xtwo b", "Xnew b"),
        )?;
        assert!(d.topology_changed);
        assert_eq!(d.changed_blocks, ["xone"]);
        assert_eq!(d.added_or_removed_blocks, ["xnew", "xtwo"]);
        assert_eq!(d.affected_cone, ["xnew", "xone"]);
        Ok(())
    }

    #[test]
    fn pin_polarity_and_switch_model_are_part_of_the_diff() -> Result<()> {
        let sp = "oriented passives
.model plate c(cap=1p)
C1 a 0 plate ic=0.5 m=2
R1 a 0 TABLE (-1 0 1) (300) (100 200 400)
.tran 1n 8n";
        for name in ["C1", "R1"] {
            let edit = sp.replace(&format!("{name} a 0"), &format!("{name} 0 a"));
            let diff = diff_spice_netlists(sp, &edit)?;
            assert_eq!(diff.changed_blocks, ["c1"]);
            assert!(diff.topology_changed);
        }
        let reordered = sp.replace("ic=0.5 m=2", "m=2 ic=0.5");
        assert!(diff_spice_netlists(sp, &reordered)?
            .changed_blocks
            .is_empty());

        let sp = "current switch
.model contact csw(ron=8 roff=4k it=1m)
.model vsense csw(ron=6 roff=4k it=1m)
Vsense sense 0 0
W1 out 0 Vsense contact
.tran 1n 8n";
        let used = diff_spice_netlists(sp, &sp.replace("ron=8", "ron=9"))?;
        assert_eq!(used.changed_blocks, ["w1"]);
        let unused = diff_spice_netlists(sp, &sp.replace("ron=6", "ron=7"))?;
        assert!(unused.changed_blocks.is_empty());
        Ok(())
    }

    #[test]
    fn analysis_topology_parse_and_cache_mismatch_are_closed() -> Result<()> {
        let sp = "flat\nV1 a 0 1\nG1 0 b a 0 1m\nR1 b 0 1k\nC1 b 0 1p\n.tran 1n 7n\n.end";
        let cache = cold_spice_netlist(sp)?;
        let edited = sp.replace("1k", "2k");
        let ok = run_netlist_delta(sp, &edited, None, Default::default())?;
        assert_eq!(
            ok.regime,
            DeltaRegime::SynchronousReuse,
            "{:?}",
            ok.fallback_detail
        );
        assert_eq!(ok.block_steps, 7);
        let repeated = run_netlist_delta(&edited, &edited, &ok.trajectory, Default::default())?;
        assert_eq!(repeated.block_steps, 0);
        assert_eq!(repeated.regime, DeltaRegime::SynchronousReuse);
        check_fallback(
            sp,
            &sp.replace("7n", "7n 0 0.4n"),
            &cache,
            DeltaFallbackReason::AnalysisChanged,
        )?;
        check_fallback(
            sp,
            &sp.replace(".tran", "R2 b 0 3k\n.tran"),
            &cache,
            DeltaFallbackReason::TopologyIncompatible,
        )?;
        check_fallback(&edited, sp, &cache, DeltaFallbackReason::CacheMismatch)?;
        let bad = "bad input\nR1 a 0 {missing}\n.tran 1n 4n";
        check_fallback(bad, sp, &cache, DeltaFallbackReason::TopologyIncompatible)?;
        assert!(diff_spice_netlists(sp, bad).is_err());
        assert!(run_netlist_delta(sp, bad, &cache, Default::default()).is_err());
        Ok(())
    }

    #[test]
    fn mos_width_edit_rebinds_shared_supply_current() -> Result<()> {
        let sp = "level one
.model nch nmos(level=1 vto=0.35 kp=150u)
Vdd rail 0 1
Vin a 0 pulse(0 1 50p 80p 80p 2n 4n)
.subckt inv a y p w=2u
R1 p y 5k
M1 y a 0 0 nch
+ w={w} l=1u
C1 y 0 50f
.ends
Xhead a b rail inv
Xtail b y rail inv w=3u
.tran 20p 3n 0 0.125p";
        // Also exercise the opposite branch orientation with displacement
        // current flowing into the supply at chunk boundaries.
        let reversed = sp
            .replace("Vdd rail 0 1", "Vdd 0 rail -1")
            .replace("C1 y 0", "C1 y p");
        for sp in [sp, &reversed] {
            let edited = sp.replace("w=3u", "w=6u");
            let old = cold_spice_netlist(sp)?;
            let cold = cold_spice_netlist(&edited)?;
            let run = parallel_reuse(sp, &edited, &old)?;
            assert_eq!(run.diff.changed_blocks, ["xtail"]);
            assert_eq!(run.diff.affected_cone, ["xtail"]);
            let i = run.trajectory.branch_current("vdd").unwrap();
            assert!(max_error(i, old.branch_current("vdd").unwrap()) > 1e-6);
            assert!(max_error(i, cold.branch_current("vdd").unwrap()) <= 1e-12);
            assert!(
                max_error(
                    run.trajectory.voltage("y").unwrap(),
                    cold.voltage("y").unwrap()
                ) <= 1e-12
            );
        }
        let coupled = sp.replace("kp=150u", "kp=150u cgdo=1n");
        let edited = coupled.replace("w=3u", "w=6u");
        check_fallback(
            &coupled,
            &edited,
            &cold_spice_netlist(&coupled)?,
            DeltaFallbackReason::Feedback,
        )?;
        Ok(())
    }

    #[test]
    fn inductor_flux_and_controlled_voltage_survive_chunk_splits() -> Result<()> {
        let sp = "driven RL load
Vin in 0 pulse(0 1 50p 80p 80p 800p 1.6n)
Ebuf drive 0 in 0 0.75
Lfeed drive out 80n
Rload out 0 240
Iload out 0 200u
.tran 20p 3n 0 0.25p";
        let old = cold_spice_netlist(sp)?;
        let check = |edited: &str| -> Result<NetlistDeltaRun> {
            let cold = cold_spice_netlist(edited)?;
            let run = parallel_reuse(sp, edited, &old)?;
            assert_eq!(run.diff.affected_cone, ["ebuf"]);
            assert_eq!(run.reused_blocks, ["vin"]);
            let current = run.trajectory.branch_current("lfeed").unwrap();
            assert!(max_error(current, old.branch_current("lfeed").unwrap()) > 1e-4);
            assert!(current.windows(2).any(|w| (w[1] - w[0]).abs() > 1e-6));
            for (row, reference) in run.trajectory.rows.iter().zip(&cold.rows) {
                assert!(max_error(row, reference) <= 1e-12);
            }
            Ok(run)
        };
        check(&sp.replace("0.75", "0.5"))?;
        check(&sp.replace("200u", "400u"))?;
        let edited = sp.replace("80n", "120n");
        let run = check(&edited)?;
        let cert = run.certificate.unwrap();
        assert!(cert.max_kvl_v > 0. && cert.max_kcl_a > 0.);
        // Tighten each class independently just below its measured peak.
        for (boundary_tol, wf_tol) in [
            (cert.max_kvl_v.next_down(), cert.max_kcl_a),
            (cert.max_kvl_v, cert.max_kcl_a.next_down()),
        ] {
            let cfg = DeltaConfig {
                boundary_tol,
                wf_tol,
                ..Default::default()
            };
            let rejected = run_netlist_delta(sp, &edited, &old, cfg)?;
            assert_eq!(
                rejected.fallback_reason,
                Some(DeltaFallbackReason::Verification)
            );
            if boundary_tol < cert.max_kvl_v {
                let row = run.trajectory.layout.branches["lfeed"];
                assert!(rejected
                    .fallback_detail
                    .unwrap()
                    .ends_with(&format!("row {row}")));
            }
        }
        Ok(())
    }

    #[test]
    fn rejects_bad_cached_rows_and_one_bit_cut_errors() -> Result<()> {
        let sp = chain().replace("20p 8n", "20p 3n");
        let edited = edit(&sp);
        let old = cold_spice_netlist(&sp)?;
        let new = Input::parse(&edited)?;
        let cone = old
            .design
            .diff(&new.design)
            .affected_cone
            .into_iter()
            .collect();
        let layout = Layout::new(&new.circuit, &new.design.analysis);
        let mut candidate = new.compose(&cone, &old, &new.grid()?.0, layout, &mut 0)?;
        let drive = Arc::make_mut(&mut candidate.drives[0].1);
        let k = old.times.partition_point(|&t| t < 260e-12);
        drive[k] = drive[k].next_up();
        let cfg = DeltaConfig {
            workers: 4,
            ..Default::default()
        };
        let err = candidate.verify(&new.circuit, cfg).unwrap_err();
        assert!(err.to_string().contains("stale cut"), "{err}");
        for (row, k) in [
            (old.layout.nodes["n2"], 0),
            (old.layout.nodes["n4"], k),
            (old.layout.branches["vin"], old.times.len() - 1),
        ] {
            let mut bad = old.clone();
            Arc::make_mut(&mut bad.rows[row])[k] += 1e-7;
            let run = check_fallback(&sp, &edited, &bad, DeltaFallbackReason::Verification)?;
            let detail = run.fallback_detail.unwrap();
            assert!(detail.contains("edited residual"), "{detail}");
        }
        Ok(())
    }

    fn parallel_reuse(
        sp: &str,
        edited: &str,
        baseline: &NetlistTrajectory,
    ) -> Result<NetlistDeltaRun> {
        let solve = |workers| -> Result<NetlistDeltaRun> {
            let run = run_netlist_delta(
                sp,
                edited,
                baseline,
                DeltaConfig {
                    workers,
                    ..Default::default()
                },
            )?;
            assert_eq!(
                run.regime,
                DeltaRegime::SynchronousReuse,
                "{:?}",
                run.fallback_detail
            );
            Ok(run)
        };
        let bits =
            |c: Certificate| [c.max_kcl_a, c.max_kvl_v, c.max_port_error_v].map(f64::to_bits);
        let serial = solve(1)?;
        let cert = serial.certificate.unwrap();
        assert_eq!(cert.max_port_error_v, 0.);
        let hash = serial.trajectory.trajectory_sha256();
        for workers in [4, 8] {
            let run = solve(workers)?;
            assert_eq!(run.diff, serial.diff);
            assert_eq!(bits(run.certificate.unwrap()), bits(cert));
            assert_eq!(run.trajectory.trajectory_sha256(), hash);
            for (row, reference) in run.trajectory.rows.iter().zip(&serial.trajectory.rows) {
                same_bits(row, reference);
            }
        }
        println!(
            "{} 1/4/8T {cert:?} SHA-256 {hash}",
            sp.lines().next().unwrap()
        );
        Ok(serial)
    }

    #[test]
    fn parallel_full_residual_is_bit_exact() -> Result<()> {
        let sp = chain();
        parallel_reuse(&sp, &edit(&sp), &cold_spice_netlist(&sp)?)?;
        Ok(())
    }
}
