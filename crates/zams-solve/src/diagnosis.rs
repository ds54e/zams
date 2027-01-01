//! Startup and failure analysis of the original affine voltage laws. A branch-current
//! unknown is a public Node, so other devices can stamp its row. Such a row
//! no longer enforces the originating KVL in isolation.
use super::*;
use crate::sparse_lu::StructuralSingularity;
use std::{collections::BTreeSet, fmt, path::Path};

/// Physical source of an elaborated driver or node, with a one-based line number.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SourceLine {
    pub file: Arc<Path>,
    pub line: usize,
}

// Only diagnostics need an owned SourceLine per row.
#[derive(Clone, Debug, Default)]
pub(super) struct Locations {
    files: Vec<Arc<Path>>,
    rows: Vec<Option<(u32, u32)>>,
    map: std::sync::OnceLock<BTreeMap<Node, SourceLine>>,
}
impl Locations {
    fn lookup(&self, row: Node) -> Option<SourceLine> {
        if let Some(map) = self.map.get() {
            return map.get(&row).cloned();
        }
        let &(file, line) = self.rows.get(row.0)?.as_ref()?;
        Some(SourceLine {
            file: self.files[file as usize].clone(),
            line: line as usize,
        })
    }

    pub(super) fn record(&mut self, row: Node, source: SourceLine) {
        if let Some(map) = self.map.get_mut() {
            let entry = map.entry(row).or_insert_with(|| source.clone());
            if entry.file == source.file && source.line < entry.line {
                *entry = source;
            }
            return;
        }
        if self.rows.len() <= row.0 {
            self.rows.resize(row.0 + 1, None);
        }
        // The first physical reference still owns the diagnostic
        // even when a later card sorts before it numerically.
        if let Some((file, line)) = self.rows[row.0] {
            if self.files[file as usize] == source.file && source.line < line as usize {
                self.rows[row.0] = Some((file, source.line as u32));
            }
            return;
        }
        let Ok(line) = u32::try_from(source.line) else {
            self.materialize();
            self.map.get_mut().unwrap().entry(row).or_insert(source);
            return;
        };
        let file = if self.files.last() == Some(&source.file) {
            self.files.len() - 1
        } else {
            self.files.push(source.file);
            self.files.len() - 1
        };
        self.rows[row.0] = Some((file as u32, line));
    }
    fn materialize(&self) -> &BTreeMap<Node, SourceLine> {
        self.map.get_or_init(|| {
            self.rows
                .iter()
                .enumerate()
                .filter_map(|(i, &loc)| {
                    let (f, line) = loc?;
                    Some((
                        Node(i),
                        SourceLine {
                            file: self.files[f as usize].clone(),
                            line: line as usize,
                        },
                    ))
                })
                .collect()
        })
    }
}
impl std::ops::Deref for Locations {
    type Target = BTreeMap<Node, SourceLine>;
    fn deref(&self) -> &Self::Target {
        self.materialize()
    }
}

impl fmt::Display for SourceLine {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.file.display(), self.line)
    }
}

#[derive(Clone, Debug, Default)]
pub(super) struct Origins {
    pub unknowns: Locations,
    pub initial: BTreeMap<Node, SourceLine>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Kvl {
    pub row: Node,
    pub voltage_term: usize,
    // Includes controlled sources, excludes series resistor and inductor rows.
    pub is_voltage_source: bool,
    pub control_term: Option<usize>,
    pub source: Option<usize>,
}

impl Kvl {
    fn terms(&self) -> impl Iterator<Item = usize> {
        std::iter::once(self.voltage_term).chain(self.control_term)
    }
}

/// Which ideal constraints are active at the observation time.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConstraintAnalysis {
    Dc,
    /// DC initialization with the deck's explicit IC rows clamped.
    InitialDc,
    Transient,
    /// Charge-conserving jump projection at a discontinuity.
    Jump,
}

/// Independent topological and rank evidence at the initial operating point.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct InitialDcEvidence {
    /// Named and private voltage nodes with no possible DC reference, sorted by
    /// original node index. Even a weak positive shunt counts as a reference.
    /// Devices that may sense absolute voltage are treated conservatively.
    pub floating_nodes: Vec<Node>,
    /// First Hall witness in original MNA indices, including branch currents.
    /// A rank defect alone does not prove a missing voltage reference, and a
    /// floating resistive island can have a structurally full-rank pattern.
    pub structural_singularity: Option<StructuralSingularity>,
}

/// One original equation in a verified left-null-space witness.
/// Its law is the sum of the coefficient times each unknown, equal to rhs.
/// Repeated nodes retain the individual stamp contributions.
#[derive(Clone, Debug, PartialEq)]
pub struct ConflictTerm {
    pub row: Node,
    pub origin: String,
    pub location: Option<SourceLine>,
    /// Event assignment driving a transition at the observation time.
    pub writer: Option<SourceLine>,
    pub coefficients: Vec<(Node, f64)>,
    pub rhs: f64,
    pub weight: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct IdealConflict {
    pub terms: Vec<ConflictTerm>,
    /// Weighted sum of the original right-hand sides. The left side cancels exactly.
    /// Zero denotes a redundant DC transmission-line voltage law.
    pub contradiction: f64,
}

const LINE_LOOP: &str = "Tline DC short in parallel ideal voltage-source loop";

// Keep source strings and locations out of the elimination workspace.
enum Law {
    Voltage(Option<usize>),
    Contact(Node),
    Line,
    Initial,
}

struct Constraint {
    row: Node,
    law: Law,
    coefficients: Vec<(Node, f64)>,
    rhs: f64,
}

impl fmt::Display for IdealConflict {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.contradiction == 0. {
            write!(f, "{LINE_LOOP} (dependent rows) ")?;
        } else {
            write!(
                f,
                "ideal constraint conflict (0 = {}): ",
                self.contradiction
            )?;
        }
        for (i, term) in self.terms.iter().enumerate() {
            if i != 0 {
                write!(f, ", ")?;
            }
            write!(f, "{} * {} [row {}]", term.weight, term.origin, term.row.0)?;
            if let Some(source) = &term.location {
                write!(f, " at {source}")?;
            }
            if let Some(writer) = &term.writer {
                write!(f, " (target assigned at {writer})")?;
            }
        }
        Ok(())
    }
}

enum VoltageProjection {
    Startup,
    EventTrial,
    VoltageJump,
}

impl Circuit {
    /// Inspect full-strength ideal voltage laws, closed contacts and active IC
    /// clamps without evaluating devices or changing solver state. Returns the
    /// first verified witness. `None` also covers inconclusive elimination.
    pub fn ideal_constraint_conflict(
        &self,
        t: f64,
        analysis: ConstraintAnalysis,
    ) -> Option<IdealConflict> {
        self.constraint_conflict(
            t,
            analysis,
            DcTerms {
                clamp_ic: analysis == ConstraintAnalysis::InitialDc,
                ..DcTerms::CLEAN
            },
        )
    }

    #[cold]
    pub(super) fn diagnose_dc_failure(
        &self,
        t: f64,
        terms: DcTerms,
        cause: crate::api::AmsError,
    ) -> crate::api::AmsError {
        let analysis = if terms.clamp_ic {
            ConstraintAnalysis::InitialDc
        } else {
            ConstraintAnalysis::Dc
        };
        self.diagnose_failure(t, analysis, terms, cause)
    }

    #[cold]
    pub(crate) fn diagnose_transient_failure(
        &self,
        t: f64,
        cause: crate::api::AmsError,
    ) -> crate::api::AmsError {
        self.diagnose_failure(t, ConstraintAnalysis::Transient, DcTerms::CLEAN, cause)
    }

    #[cold]
    pub(super) fn diagnose_failure(
        &self,
        t: f64,
        analysis: ConstraintAnalysis,
        terms: DcTerms,
        cause: crate::api::AmsError,
    ) -> crate::api::AmsError {
        if is_fatal_osdi_error(&cause) {
            return cause;
        }
        let crate::api::AmsError::ProtocolViolation(mut message) = cause else {
            return cause;
        };
        if let Some(conflict) = self.constraint_conflict(t, analysis, terms) {
            if conflict.terms.iter().any(|term| {
                self.core
                    .tlines
                    .iter()
                    .any(|line| line.currents[0] == term.row)
            }) {
                let names = conflict
                    .terms
                    .iter()
                    .map(|term| term.origin.as_str())
                    .collect::<Vec<_>>()
                    .join(", ");
                message.push_str(&format!("; {LINE_LOOP} ({names})"));
            }
            if conflict.contradiction != 0. {
                message.push_str(&format!("; {conflict} at t={t}"));
            }
        }
        // The charge projection can omit branch currents recovered by
        // differentiated KCL. Its pattern cannot diagnose the full jump.
        if analysis == ConstraintAnalysis::Jump {
            return error(message);
        }
        // Linear passive charge closure replaces one redundant KCL row per
        // island; coupled closure certifies the same coordinate by charge.
        // The bare DC pattern lacks that row, so supply it to the matching.
        let held: Vec<Node> = self
            .charge_closure
            .iter()
            .filter(|_| terms.pending_charge_projection)
            .flat_map(|plan| plan.components.iter().map(|group| group.nodes[0]))
            .collect();
        if let Some(detail) = self.structural_singularity_with(analysis, &held) {
            if !message.contains(&detail.to_string()) {
                message.push_str(&format!("; {detail}"));
            }
            message.push_str(&format!(
                "; {}",
                self.structural_origins(&detail, analysis, t)
            ));
        }
        error(message)
    }

    /// Inspect startup after registering the initial port drives. Uses the
    /// active SPICE IC clamps and conductances at t=0 without solving or
    /// changing circuit state. Conflicting clamps return a constraint error.
    pub fn initial_dc_evidence(&self) -> Result<InitialDcEvidence> {
        let active = self.initial_dc_clamps()?;
        let clamps = active.as_deref().unwrap_or(&self.core.ic_nodes);
        Ok(InitialDcEvidence {
            floating_nodes: self.initial_dc_floating_nodes(clamps),
            structural_singularity: self
                .structural_witness(ConstraintAnalysis::InitialDc, clamps, &[])?,
        })
    }

    /// Find a group of columns with too few possible rows in the analysis
    /// pattern. Nonlinear entries use declared support across biases. For a
    /// jump this checks the charge projection before differentiated recovery.
    pub fn structural_singularity(
        &self,
        analysis: ConstraintAnalysis,
    ) -> Option<StructuralSingularity> {
        self.structural_singularity_with(analysis, &[])
    }

    fn structural_singularity_with(
        &self,
        analysis: ConstraintAnalysis,
        held: &[Node],
    ) -> Option<StructuralSingularity> {
        let active = if analysis == ConstraintAnalysis::InitialDc {
            self.initial_dc_clamps().ok().flatten()
        } else {
            None
        };
        let clamps = active.as_deref().unwrap_or(&self.core.ic_nodes);
        self.structural_witness(analysis, clamps, held)
            .ok()
            .flatten()
    }

    // A complete diagonal already matches every column, including every
    // requested clamp. Additional stamps and contact merges preserve it.
    fn structural_flow_pattern(&self, initial: bool) -> Option<Matrix> {
        let core = &self.core;
        if (0..core.g.dim()).all(|i| core.g.row(i).binary_search_by_key(&i, |e| e.0).is_ok()) {
            return None;
        }
        let mut pat = ContactStencils::new(core, &self.switches, &self.drivers)
            .flow_pattern(core, initial.then_some(self));
        core.stamp_device_flow_pattern(&mut pat);
        for &(keep, tie) in &core.shorts {
            merge_row(&mut pat, keep, tie);
            stamp(&mut pat, tie, tie, 1.);
            stamp(&mut pat, tie, keep, -1.);
        }
        Some(pat)
    }

    fn structural_witness(
        &self,
        analysis: ConstraintAnalysis,
        clamps: &[Node],
        held: &[Node],
    ) -> Result<Option<StructuralSingularity>> {
        use crate::sparse_lu::{match_columns, CscPattern};
        // Read symbolic support only. A device can have a zero derivative at
        // this iterate and a nonzero one at the solution.
        let csc = if analysis == ConstraintAnalysis::Jump {
            let w = self.workspace.lock().unwrap();
            CscPattern::from_matrix(&w.projection.matrix)
        } else {
            let initial = analysis == ConstraintAnalysis::InitialDc;
            let Some(mut pat) = self.structural_flow_pattern(initial) else {
                return Ok(None);
            };
            if initial {
                for &row in clamps {
                    pat.replace_row(row.0, vec![(row.0, 1.)]);
                }
            }
            for &row in held {
                pat.replace_row(row.0, vec![(row.0, 1.)]);
            }
            if analysis == ConstraintAnalysis::Transient {
                pat.add_scaled(&self.core.q.pat, 1.);
            }
            CscPattern::from_matrix(&pat)
        }?;
        Ok(match_columns(&csc.pattern).err())
    }

    // Resolve only the requested rows in one pass, keeping the first alias.
    fn branch_names(&self, rows: impl Iterator<Item = Node>) -> BTreeMap<Node, Option<&String>> {
        let mut names: BTreeMap<_, _> = rows.map(|row| (row, None)).collect();
        for (name, row) in &self.core.branches {
            if let Some(slot) = names.get_mut(row) {
                slot.get_or_insert(name);
            }
        }
        names
    }

    /// Resolve a Hall witness in original MNA coordinates. Branch currents point
    /// to the defining driver. Node voltages point to their first terminal use.
    pub fn structural_origins(
        &self,
        detail: &StructuralSingularity,
        analysis: ConstraintAnalysis,
        t: f64,
    ) -> String {
        let names = self.branch_names(detail.columns.iter().chain(&detail.rows).copied().map(Node));
        let describe = |indices: &[usize], rows: bool| {
            indices
                .iter()
                .map(|&index| {
                    let node = Node(index);
                    let branch = names[&node];
                    let transition = self
                        .transition_index(node)
                        .map(|i| (i, &self.transitions[i]));
                    let mut name = if let Some(name) = branch {
                        format!("i({name})")
                    } else if let Some((id, _)) = transition {
                        format!("transition {id}")
                    } else {
                        self.constraint_node_name(node)
                    };
                    let initial = rows && analysis == ConstraintAnalysis::InitialDc;
                    if let Some(loc) = self.core.origins.initial.get(&node).filter(|_| initial) {
                        name.push_str(&format!(" clamped at {loc}"));
                    } else if let Some(loc) = self.core.origins.unknowns.lookup(node) {
                        if branch.is_some() || transition.is_some() {
                            name.push_str(&format!(" at {loc}"));
                        } else {
                            name.push_str(&format!(" (terminal at {loc})"));
                        }
                    }
                    if let Some(writer) = transition.and_then(|(_, tr)| tr.writer_at(t)) {
                        name.push_str(&format!(" (target assigned at {writer})"));
                    }
                    name
                })
                .collect::<Vec<_>>()
                .join(", ")
        };
        format!(
            "columns [{}], rows [{}]",
            describe(&detail.columns, false),
            describe(&detail.rows, true)
        )
    }

    fn constraint_node_name(&self, n: Node) -> String {
        if n == GROUND {
            return "0".into();
        }
        self.core
            .names
            .iter()
            .find(|(_, node)| **node == n)
            .map_or_else(|| format!("unknown {}", n.0), |(name, _)| name.to_owned())
    }

    // Both tables follow allocation order of fresh MNA branch unknowns.
    pub(super) fn transition_index(&self, row: Node) -> Option<usize> {
        self.transitions
            .binary_search_by_key(&row, |tr| tr.branch)
            .ok()
    }

    // A user can stamp additional flow into a public branch row. Only
    // unmodified voltage laws can determine a startup voltage on their own.
    fn excluded_voltage_rows(&self) -> (BTreeSet<Node>, BTreeSet<Node>) {
        let core = &self.core;
        let kvl = |row| {
            if row == GROUND {
                return None;
            }
            core.kvl
                .binary_search_by_key(&row, |k| k.row)
                .ok()
                .map(|i| &core.kvl[i])
        };
        let line_voltage_rows: BTreeSet<_> =
            core.tlines.iter().map(|line| line.currents[0]).collect();
        let mut excluded = BTreeSet::new();
        for (i, &(p, n, _, _, _)) in core.linear_branches.iter().enumerate() {
            for row in [p, n] {
                if line_voltage_rows.contains(&row)
                    || kvl(row).is_some_and(|k| !k.terms().any(|term| term == i))
                {
                    excluded.insert(row);
                }
            }
        }
        for (i, &(p, n, _)) in core.sources.iter().enumerate() {
            for row in [p, n] {
                if line_voltage_rows.contains(&row) || kvl(row).is_some_and(|k| k.source != Some(i))
                {
                    excluded.insert(row);
                }
            }
        }
        for d in &core.devices {
            // Behavioral laws stamp only their output pair. Later terminals
            // can read a branch current without changing its voltage law.
            let nodes = d.0.nodes();
            if d.0.behavioral_source().is_some() {
                excluded.extend(nodes.iter().take(2));
            } else {
                excluded.extend(nodes);
            }
        }
        for d in &core.diodes {
            excluded.extend([d.p, d.n]);
        }
        for s in self.switches.iter() {
            excluded.extend([s.p, s.n]);
        }
        for d in self.drivers.iter() {
            excluded.extend([d.pad, d.vdd, d.vss]);
        }
        for p in &core.ports {
            excluded.extend(p.currents);
        }
        for SmoothCurrent(p, n, _) in &core.smooth {
            excluded.extend([p, n]);
        }
        for &(keep, tie) in &core.shorts {
            excluded.extend([keep, tie]);
        }
        (excluded, line_voltage_rows)
    }

    // A behavioral voltage source can use a zero-volt branch and stamp its
    // actual law into that row. Its placeholder cannot establish a supply.
    pub(super) fn startup_voltage_sources(&self) -> impl Iterator<Item = (&Kvl, usize)> {
        let core = &self.core;
        let mut exclusions = None;
        core.kvl.iter().filter_map(move |k| {
            let index = k.source?;
            if k.control_term.is_some()
                || !core.q.pat.row(k.row.0).is_empty()
                || self.osdi_node_name(k.row.0).is_some()
                || exclusions
                    .get_or_insert_with(|| self.excluded_voltage_rows().0)
                    .contains(&k.row)
            {
                return None;
            }
            Some((k, index))
        })
    }

    pub(super) fn uic_voltages(&self) -> impl Iterator<Item = Result<(Node, Node, f64)>> + '_ {
        let core = &self.core;
        self.startup_voltage_sources().map(move |(k, index)| {
            let (_, _, p, n, _) = core.linear_branches[k.voltage_term];
            let mut value = core.sources[index].2.value(0.);
            if let Some(i) = self.transition_index(k.row) {
                value += self.transitions[i].value(0.);
            }
            if !value.is_finite() {
                return Err(error(format!(
                    "non-finite initial source voltage for {}",
                    self.constraint_node_name(if p == GROUND { n } else { p })
                )));
            }
            Ok((p, n, value))
        })
    }

    /// An ideal source can transfer impulse charge between its terminals.
    /// Only a path to ground can change the component's total charge.
    pub(crate) fn uic_sources(&self) -> Result<UicSources> {
        self.projection_sources(VoltageProjection::Startup)
    }

    // A chain of independent sources can prescribe a plate voltage even
    // when its own source has no ground terminal. Floating source trees
    // still have a free common mode and must retain their total charge.
    pub(crate) fn prescribed_charge_rows(&self) -> Vec<bool> {
        // UIC also releases rows whose impulses cancel in a weighted
        // charge sum. Those rows can still carry state across a reset.
        let mut driven = vec![false; self.core.init.len()];
        for i in self.pinned_supply_branches().into_keys() {
            driven[i] = self.differential(i);
        }
        driven
    }

    pub(super) fn supply_branches(&self) -> impl Iterator<Item = (Node, Node, Node)> + '_ {
        let sources = self.startup_voltage_sources().map(|(law, _)| {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            (law.row, p, n)
        });
        sources.chain(self.ideal_jumpers())
    }

    // Each pinned rail maps to its branch current and the next node toward ground.
    pub(crate) fn pinned_supply_branches(&self) -> BTreeMap<usize, (usize, Node)> {
        // Orient each independent voltage tree toward ground. A change at
        // a pinned junction flows into its supply (possibly a zero-volt
        // meter), never sideways into another load on that rail.
        let mut edges = BTreeMap::<Node, Vec<_>>::new();
        for (row, p, n) in self.supply_branches() {
            edges.entry(p).or_default().push((n, row.0));
            edges.entry(n).or_default().push((p, row.0));
        }
        let mut pinned = BTreeMap::new();
        let mut pending = vec![GROUND];
        while let Some(node) = pending.pop() {
            for (next, branch) in edges.remove(&node).unwrap_or_default() {
                if edges.contains_key(&next) {
                    pinned.insert(next.0, (branch, node));
                    pending.push(next);
                }
            }
        }
        pinned
    }

    pub(crate) fn voltage_jump_sources(&self) -> Result<UicSources> {
        self.projection_sources(VoltageProjection::VoltageJump)
    }

    pub(super) fn uic_projection_sources(&self, event_trial: bool) -> Result<UicSources> {
        self.projection_sources(if event_trial {
            VoltageProjection::EventTrial
        } else {
            VoltageProjection::Startup
        })
    }

    // A behavioral voltage law stores ddt's argument on a private row.
    // Its KVL row can be empty in Q even when the output is a state.
    fn uic_derivative_feedback(&self, rates: &mut Vec<Derivative>) -> BTreeSet<Node> {
        let c = &self.core;
        let mut feedback = BTreeSet::new();
        if !c.q.derivatives.iter().any(|d| d.flux && d.gain != 0.) {
            return feedback;
        }
        let pinned = self.pinned_supply_branches();
        let mut currents = BTreeMap::<usize, Vec<usize>>::new();
        for i in 0..c.init.len() {
            if self.source_branch(i) {
                continue;
            }
            let mut branches = c.g.row(i).iter().filter_map(|&(j, v)| {
                (v != 0. && self.source_branch(j) && c.q.pat.row_is_empty(j)).then_some(j)
            });
            if let Some(&(supply, _)) = pinned.get(&i) {
                for other in branches.filter(|&j| j != supply) {
                    currents.entry(other).or_default().push(supply);
                }
            } else if c.q.pat.row_is_empty(i) {
                // Storage can supply the current at a free node. Without
                // storage, even a shunted junction couples series meters.
                if let Some(first) = branches.next() {
                    for other in branches {
                        currents.entry(first).or_default().push(other);
                        currents.entry(other).or_default().push(first);
                    }
                }
            }
        }
        for device in &c.devices {
            let dev = &device.0;
            let pins = dev.nodes();
            let [GROUND, row, ..] = *pins else { continue };
            let Some(indices) = c.q.derivative_outputs.get(&row.0) else {
                continue;
            };
            let Some(outputs) = self.voltage_source_pins(row.0) else {
                continue;
            };
            let mut affected = BTreeSet::new();
            let mut pending = vec![row.0];
            while let Some(branch) = pending.pop() {
                if affected.insert(branch) {
                    pending.extend(currents.get(&branch).into_iter().flatten().copied());
                }
            }
            let start = rates.len();
            for &index in indices {
                let d = c.q.derivatives[index];
                let Some(z) = pins.iter().position(|&n| n == d.state) else {
                    continue;
                };
                // Test only differentiated inputs. A feedforward ddt(v(in))
                // can drive a capacitor even if the outer law reads v(out).
                if pins.iter().enumerate().any(|(col, &pin)| {
                    pin != GROUND
                        && dev.resist_entry(z, col)
                        && (outputs.contains(&c.representative(pin)) || affected.contains(&pin.0))
                }) {
                    feedback.insert(row);
                    rates.truncate(start);
                    break;
                }
                if dev.has_affine_derivative_arguments()
                    && dev.is_time_invariant()
                    && outputs
                        .iter()
                        .any(|&p| p != GROUND && self.differential(p.0))
                {
                    rates.push(d);
                }
            }
        }
        feedback
    }

    fn projection_sources(&self, mode: VoltageProjection) -> Result<UicSources> {
        let event_trial = matches!(mode, VoltageProjection::EventTrial);
        let core = &self.core;
        if (core.kvl.is_empty() && !self.has_meyer_gates()) || core.q.pat.nnz() == 0 {
            return Ok(UicSources::default());
        }
        let ground = core.init.len();
        let mut sets = circuit_components::Components::new(ground + 1);
        let mut released = vec![false; ground];
        let mut holds = UicHolds::default();
        let mut rates = Vec::new();
        let mut connect = |p, n, hold: bool| {
            let [p, n] = [p, n].map(|node| core.representative(node));
            let [a, b] = [p, n].map(|pin| pin.0.min(ground));
            if hold {
                // A source law or a preceding hold already determines this
                // difference. Keep its KCL rows even if the .ic disagrees.
                if sets.root(a) == sets.root(b) {
                    return;
                }
                holds.branches.push((p, n));
            }
            sets.join(a, b);
            for i in [a, b] {
                if i != ground && (hold || self.differential(i)) {
                    released[i] = true;
                    if hold {
                        holds.nodes.insert(i);
                    }
                }
            }
        };
        if matches!(mode, VoltageProjection::VoltageJump) {
            // A transient event must never reapply startup IC holds.
            for (_, [p, n]) in self.impulse_branches() {
                connect(p, n, false);
            }
        } else {
            // An algebraic E, H or B output can transfer charge just like
            // an independent supply. Newton determines its voltage. Do not
            // connect its controls or release a branch carrying flux.
            let feedback = self.uic_derivative_feedback(&mut rates);
            for law in &core.kvl {
                if law.is_voltage_source
                    && core.q.pat.row(law.row.0).is_empty()
                    && !feedback.contains(&law.row)
                {
                    let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
                    connect(p, n, false);
                }
            }
        }
        if event_trial {
            let pair = |p: Node, n: Node| (p.min(n), p.max(n));
            let overrides: BTreeSet<_> = core
                .capacitor_ic
                .iter()
                .map(|ic| pair(ic.p, ic.n))
                .collect();
            for (p, n) in self.uic_event_branches() {
                if !overrides.contains(&pair(p, n)) {
                    connect(p, n, true);
                }
            }
            for &pin in &core.ic_nodes {
                if !self.differential(pin.0) {
                    connect(pin, GROUND, true);
                }
            }
        }
        // Startup defers Meyer history to its first finite interval. At
        // a voltage jump the rates instead transfer impulse charge between
        // the physical terminals, including gates without overlap storage.
        let meyer_jump = matches!(mode, VoltageProjection::VoltageJump) && self.has_meyer_gates();
        if !meyer_jump {
            for gate in self.meyer_gates() {
                for &rate in &gate.nodes[4..] {
                    connect(rate, GROUND, true);
                }
            }
        }
        if event_trial {
            holds.floating = floating_caps(ground, &holds.branches);
        }
        // Independent voltage laws alone need only the supernode sums
        // below. Current controls and private ddt outputs can transfer
        // charge beyond the terminals of those laws.
        let private_rate = !core.q.derivatives.is_empty()
            || core.layouts.iter().any(|layout| {
                layout.rows().iter().any(|&i| {
                    core.native_storage[i]
                        && self.differential(i)
                        && !core.q.pat.row(i).iter().any(|&(j, _)| j == i)
                })
            });
        if !event_trial
            && (meyer_jump
                || private_rate
                || ((core.controlled_sources != 0 || self.has_behavioral_sources())
                    && released
                        .iter()
                        .enumerate()
                        .any(|(i, &active)| active && !holds.nodes.contains(&i))))
        {
            // A column occurring in Q cannot carry an impulse. A rate
            // row can have storage even though its column does not.
            let mut impulse_columns = vec![true; ground];
            // Startup holds cannot carry impulses.
            for &i in &holds.nodes {
                impulse_columns[i] = false;
            }
            for i in 0..ground {
                for &(j, _) in core.q.pat.row(i) {
                    impulse_columns[j] = false;
                }
            }
            let workspace = self.workspace.lock().unwrap();
            for (i, active) in released.iter_mut().enumerate() {
                *active = holds.nodes.contains(&i)
                    || (self.differential(i)
                        && workspace
                            .matrix
                            .row(i)
                            .iter()
                            .any(|&(j, _)| impulse_columns[j]));
            }
            return Ok(UicSources {
                holds,
                impulse_columns,
                rates,
                released,
                ..Default::default()
            });
        }
        let grounded = sets.root(ground);
        let mut floating = BTreeMap::<_, Vec<_>>::new();
        for (i, &active) in released.iter().enumerate() {
            if active {
                let root = sets.root(i);
                if root != grounded {
                    floating.entry(root).or_default().push(i);
                }
            }
        }
        // With just one storage row the ordinary nodal equation is the sum.
        floating.retain(|_, rows| {
            if rows.len() == 1 {
                released[rows[0]] = false;
                return false;
            }
            true
        });
        if !released.contains(&true) {
            return Ok(UicSources::default());
        }
        Ok(UicSources {
            implicit_start: event_trial,
            holds,
            impulse_columns: Vec::new(),
            rates,
            released,
            supernodes: floating.into_values().collect(),
        })
    }

    pub(super) fn initial_dc_clamps(&self) -> Result<Option<Arc<[Node]>>> {
        let core = &self.core;
        if core.ic_nodes.is_empty()
            || (core.kvl.is_empty() && core.layouts.is_empty() && core.auxiliary_rows.is_empty())
        {
            return Ok(None);
        }
        // A voltage clamp replaces KCL by its diagonal. A matching using
        // that edge remains valid after replacement. Consider all voltages
        // together before eliminating linear dependencies. Only the full
        // pattern can tell which end of an ammeter needs its KCL row.
        let mut deferred = BTreeSet::new();
        if let Some(mut pattern) = self.structural_flow_pattern(true) {
            let mut candidates = Vec::new();
            for &Node(i) in &core.ic_nodes {
                if core.current_rows[i] {
                    pattern.replace_row(i, vec![(i, 1.)]);
                } else {
                    candidates.push(i);
                }
            }
            // If even the union is singular, no clamp selection repairs it.
            // Leave the requested rows in place for the ordinary diagnosis.
            if let Some(rows) = crate::sparse_lu::match_with_diagonals(&mut pattern, &candidates)? {
                deferred.extend(candidates.into_iter().filter(|&i| rows[i] != i).map(Node));
            }
        }
        if let Some(conflict) = self.check_constraints(
            0.,
            ConstraintAnalysis::InitialDc,
            DcTerms {
                clamp_ic: true,
                ..DcTerms::CLEAN
            },
            Some(&mut deferred),
        ) {
            return Err(error(format!("{conflict} at t=0")));
        }
        Ok((!deferred.is_empty()).then(|| {
            core.ic_nodes
                .iter()
                .copied()
                .filter(|node| !deferred.contains(node))
                .collect()
        }))
    }

    pub(crate) fn check_initial_voltages(&self, x: &[f64]) -> Result<()> {
        if let Some(active) = &self.active_clamps {
            let [reltol, _, vntol] = self.initial_dc_tolerances();
            for &node in &self.core.ic_nodes {
                let requested = self.core.init[node.0];
                let actual = x[node.0];
                let mismatch = requested - actual;
                if mismatch.abs() > vntol + reltol * actual.abs().max(requested.abs())
                    && !active.contains(&node)
                {
                    let name = self.constraint_node_name(node);
                    let loc = self
                        .core
                        .origins
                        .initial
                        .get(&node)
                        .map_or_else(String::new, |s| format!(" at {s}"));
                    return Err(error(format!(
                        "ideal constraint conflict (0 = {mismatch}): initial condition {name}{loc} requests {requested} V, driven to {actual} V at t=0"
                    )));
                }
            }
        }
        Ok(())
    }

    fn constraint_conflict(
        &self,
        t: f64,
        analysis: ConstraintAnalysis,
        terms: DcTerms,
    ) -> Option<IdealConflict> {
        self.check_constraints(t, analysis, terms, None)
    }

    fn check_constraints(
        &self,
        t: f64,
        analysis: ConstraintAnalysis,
        terms: DcTerms,
        startup: Option<&mut BTreeSet<Node>>,
    ) -> Option<IdealConflict> {
        #[cfg(test)]
        ANALYSES.with(|count| count.set(count.get() + 1));
        if !t.is_finite() {
            return None;
        }
        let core = &self.core;
        if core.kvl.is_empty() && core.tlines.is_empty() && core.shorts.is_empty() {
            // Distinct IC rows alone are independent.
            return None;
        }
        let (excluded, line_voltage_rows) = self.excluded_voltage_rows();
        let clamped: BTreeSet<_> = core
            .ic_nodes
            .iter()
            .copied()
            .filter(|_| terms.clamp_ic)
            .collect();
        let mut rows = Vec::with_capacity(core.kvl.len() + clamped.len());
        for k in &core.kvl {
            if clamped.contains(&k.row)
                || excluded.contains(&k.row)
                || (matches!(
                    analysis,
                    ConstraintAnalysis::Transient | ConstraintAnalysis::Jump
                ) && !core.q.pat.row(k.row.0).is_empty())
                || self.osdi_node_name(k.row.0).is_some()
            {
                continue;
            }
            let mut coefficients = Vec::new();
            for index in k.terms() {
                let (_, _, p, n, gain) = core.linear_branches[index];
                coefficients.extend([(p, gain), (n, -gain)]);
            }
            coefficients.retain(|&(n, _)| n != GROUND);
            let mut rhs = k.source.map_or(0., |i| {
                terms.source_value(i, core, t, analysis != ConstraintAnalysis::Dc)
            });
            let transition = self.transition_index(k.row);
            // The first bias precedes initial_step and guard assignments.
            // Only a diagnostic of a specific state can use its live target.
            if transition.is_some() && startup.is_some() {
                continue;
            }
            if let Some(i) = transition {
                rhs += terms.alpha * self.transitions[i].value(t);
            }
            rows.push(Constraint {
                row: k.row,
                law: Law::Voltage(transition),
                coefficients,
                rhs,
            });
        }
        for &(keep, tie) in &core.shorts {
            if !clamped.contains(&tie) {
                let mut coefficients = vec![(tie, 1.)];
                if keep != GROUND {
                    coefficients.push((keep, -1.));
                }
                rows.push(Constraint {
                    row: tie,
                    law: Law::Contact(keep),
                    coefficients,
                    rhs: 0.,
                });
            }
        }
        if matches!(
            analysis,
            ConstraintAnalysis::Dc | ConstraintAnalysis::InitialDc
        ) {
            for line in &core.tlines {
                let row = line.currents[0];
                if excluded.contains(&row)
                    || clamped.contains(&row)
                    || self.osdi_node_name(row.0).is_some()
                {
                    continue;
                }
                let coefficients = line.dc_terms()[..4]
                    .iter()
                    .filter(|(_, n, _)| *n != GROUND)
                    .map(|&(_, n, g)| (n, g))
                    .collect();
                rows.push(Constraint {
                    row,
                    law: Law::Line,
                    coefficients,
                    rhs: 0.,
                });
            }
        }
        let first_ic = rows.len();
        for row in clamped {
            rows.push(Constraint {
                row,
                law: Law::Initial,
                coefficients: vec![(row, 1.)],
                rhs: core.init[row.0],
            });
        }
        // Keep deferred rows for conflict witnesses, but never let one
        // displace a structurally viable clamp from the linear basis.
        if let Some(deferred) = startup.as_deref().filter(|set| !set.is_empty()) {
            rows[first_ic..].sort_by_key(|ic| deferred.contains(&ic.row));
        }
        let (weights, contradiction) = find_conflict(
            &rows,
            &line_voltage_rows,
            first_ic,
            startup.unwrap_or(&mut BTreeSet::new()),
        )?;
        let names = self.branch_names(weights.keys().map(|&i| rows[i].row));
        let mut terms = Vec::with_capacity(weights.len());
        for (i, weight) in weights {
            let c = &mut rows[i];
            let row = c.row;
            let branch = names[&row].cloned();
            let mut writer = None;
            let (origin, location) = match c.law {
                Law::Voltage(transition) => {
                    writer = transition
                        .and_then(|i| self.transitions[i].writer_at(t))
                        .cloned();
                    let name = branch.unwrap_or_else(|| {
                        transition
                            .map_or_else(|| format!("KVL {}", row.0), |i| format!("transition {i}"))
                    });
                    (name, core.origins.unknowns.lookup(row))
                }
                Law::Line => (
                    branch.unwrap_or_else(|| format!("Tline row {}", row.0)),
                    core.origins.unknowns.lookup(row),
                ),
                Law::Contact(keep) => (
                    format!(
                        "contact {} to {}",
                        self.constraint_node_name(row),
                        self.constraint_node_name(keep)
                    ),
                    None,
                ),
                Law::Initial => (
                    format!("initial condition {}", self.constraint_node_name(row)),
                    core.origins.initial.get(&row).cloned(),
                ),
            };
            terms.push(ConflictTerm {
                row,
                origin,
                location,
                writer,
                coefficients: std::mem::take(&mut c.coefficients),
                rhs: c.rhs,
                weight,
            });
        }
        Some(IdealConflict {
            terms,
            contradiction,
        })
    }
}

type SparseRow = BTreeMap<usize, f64>;

// Fraction-free row elimination carries the same operations on an identity
// matrix. A vanishing coefficient row proposes a left-null vector.
fn eliminate(row: &mut SparseRow, basis: &SparseRow, scale: f64, factor: f64) {
    for value in row.values_mut() {
        *value *= scale;
    }
    for (&i, &v) in basis {
        *row.entry(i).or_default() -= factor * v;
    }
    row.retain(|_, v| *v != 0.);
}

fn find_conflict(
    rows: &[Constraint],
    line_rows: &BTreeSet<Node>,
    first_ic: usize,
    redundant: &mut BTreeSet<Node>,
) -> Option<(SparseRow, f64)> {
    let mut basis: BTreeMap<usize, (SparseRow, SparseRow)> = BTreeMap::new();
    for (i, original) in rows.iter().enumerate() {
        let mut row = SparseRow::new();
        for &(n, a) in &original.coefficients {
            *row.entry(n.0).or_default() += a;
        }
        row.retain(|_, v| *v != 0.);
        let mut weights = BTreeMap::from([(i, 1.)]);
        loop {
            let Some((&j, &a)) = row.first_key_value() else {
                let Some((rhs, tol)) = verify(rows, &weights) else {
                    break;
                };
                if rhs.abs() <= tol {
                    // ICs come last. When earlier equations already fix the
                    // voltage, retain KCL to determine the source current.
                    if i >= first_ic && weights.contains_key(&i) {
                        redundant.insert(original.row);
                        break;
                    }
                    if !weights.keys().any(|&i| line_rows.contains(&rows[i].row)) {
                        break;
                    }
                }
                return Some((weights, rhs));
            };
            let Some((pivot, combination)) = basis.get(&j) else {
                basis.insert(j, (row, weights));
                break;
            };
            eliminate(&mut weights, combination, pivot[&j], a);
            eliminate(&mut row, pivot, pivot[&j], a);
            // Force progress even if a proposed multiplier overflowed. Exact
            // verification below independently rejects invalid candidates.
            row.remove(&j);
        }
    }
    None
}

// A finite IEEE double is an integer times a power of two. Accumulating
// products by their binary exponents lets us prove cancellation even for
// overlapping terminals, extreme gains, and nearly dependent rows.
fn dyadic(v: f64) -> Option<(i128, i32)> {
    if !v.is_finite() {
        return None;
    }
    let bits = v.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32;
    let mut mantissa = i128::from(bits & ((1 << 52) - 1));
    if exponent != 0 {
        mantissa += 1 << 52;
    }
    Some((
        if v.is_sign_negative() {
            -mantissa
        } else {
            mantissa
        },
        exponent.max(1) - 1075,
    ))
}

fn exact_zero(bins: BTreeMap<i32, i128>) -> bool {
    let mut carry = 0_i128;
    // Lower bins must divide exactly by the scale of the next bin.
    let mut previous = 0;
    for (exponent, value) in bins {
        if carry != 0 {
            let shift = (exponent - previous) as u32;
            if shift > carry.trailing_zeros() {
                return false;
            }
            carry >>= shift;
        }
        let Some(sum) = carry.checked_add(value) else {
            return false;
        };
        carry = sum;
        previous = exponent;
    }
    carry == 0
}

// For an exact left-null vector return the RHS mismatch and its roundoff bound.
fn verify(rows: &[Constraint], weights: &SparseRow) -> Option<(f64, f64)> {
    let mut lhs = BTreeMap::<Node, BTreeMap<i32, i128>>::new();
    let mut rhs = 0.;
    let mut magnitude = 0.;
    for (&i, &w) in weights {
        let (wm, we) = dyadic(w)?;
        for &(node, a) in &rows[i].coefficients {
            let (am, ae) = dyadic(a)?;
            let bin = lhs.entry(node).or_default().entry(we + ae).or_default();
            *bin = bin.checked_add(wm * am)?;
        }
        let product = w * rows[i].rhs;
        magnitude += product.abs();
        rhs += product;
        if !magnitude.is_finite() {
            return None;
        }
    }
    // Require separation from accumulated RHS roundoff, including underflow.
    let tol = (weights.len() as f64 + 2.) * (f64::EPSILON * magnitude + f64::from_bits(1));
    if !rhs.is_finite() || !lhs.into_values().all(exact_zero) {
        return None;
    }
    Some((rhs, tol))
}

#[cfg(test)]
thread_local! {
    static ANALYSES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sensing_source_current_preserves_capacitive_drive() -> Result<()> {
        struct Sense([Node; 3]);
        impl DeviceEval for Sense {
            fn behavioral_source(&self) -> Option<&str> {
                Some("B1")
            }
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
                s.clear(3);
                s.f[0] = p.x[2];
                s.f[1] = -p.x[2];
                s.jf[2] = 1.;
                s.jf[5] = -1.;
                Default::default()
            }
        }

        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let output = b.node("out");
        let ramp = Source::Pwl(vec![(0., 0.), (1., 1.), (2., 1.)]);
        let drive = b.named_voltage("V1", input, GROUND, ramp, Default::default())?;
        b.capacitor(input, GROUND, 1.);
        let law = b.dependent_voltage("B1", output, GROUND)?;
        b.device(Box::new(Sense([GROUND, law, drive])));
        let c = b.build()?;
        let supplies: Vec<_> = c.startup_voltage_sources().map(|(k, _)| k.row).collect();
        assert_eq!(supplies, [drive]);
        assert_eq!(c.capacitive_drives(), [0]);
        assert!(c.capacitive_source_corner(1.));
        Ok(())
    }

    #[test]
    fn deferred_ic_checks_the_settled_switch_bias() -> Result<()> {
        for initial in [0.5, 0.75] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("rail");
            let sense = b.node("sense");
            let out = b.node("out");
            b.voltage(rail, GROUND, Source::Dc(1.));
            b.resistor(rail, sense, 1e3);
            b.switch(Switch {
                p: sense,
                n: GROUND,
                control: Some((rail, GROUND)),
                ron: 1e3,
                roff: 3e3,
                threshold: 0.5,
                hysteresis: 0.,
                on: false,
            });
            b.vcvs(out, GROUND, sense, GROUND, 1.);
            b.spice_ic(out, initial);
            let mut c = b.build()?;
            let mut cache = crate::DcopCache::new();
            let first = cache.initial_dc(&mut c, &Backend::Auto)?;
            assert!((first[out.0] - 0.75).abs() < 1e-12);
            cache.attach(&mut c);
            let sim = crate::Simulator::new(c, crate::Config::default(), vec![], true);
            if initial == 0.5 {
                assert!((sim?.voltage(out) - 0.5).abs() < 1e-12);
            } else {
                assert!(sim
                    .unwrap_err()
                    .to_string()
                    .contains("initial condition out"));
            }
        }
        Ok(())
    }

    #[test]
    fn deferred_ic_waits_for_the_initial_logic_drive() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let pad = b.node("pad");
        let out = b.node("out");
        b.voltage(rail, GROUND, Source::Dc(1.));
        b.resistor(pad, GROUND, 1e3);
        let driver = b.l2e(SsL2e::new(
            rail,
            pad,
            GROUND,
            1e3,
            crate::api::Coupling::Lumped,
        ));
        b.vcvs(out, GROUND, pad, GROUND, 1.);
        b.spice_ic(out, 0.5);
        let mut c = b.build()?;
        let first = crate::DcopCache::new().initial_dc(&mut c, &Backend::Auto)?;
        assert_eq!(first[out.0], 0.);
        c.driver_mut(driver).drive(0., crate::Logic::High, 6, 6);
        let sim = crate::Simulator::new(c, crate::Config::default(), vec![], true)?;
        assert!((sim.voltage(out) - 0.5).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn deferred_ic_waits_for_an_initial_vams_guard() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let enable = b.node("enable");
        let out = b.node("out");
        b.voltage(enable, GROUND, Source::Dc(1.));
        let drive = b.transition_voltage(out, GROUND, 0., 0., 0., 0.)?;
        b.spice_ic(out, 1.);
        let mut guard = crate::cross(
            enable,
            crate::Threshold::Absolute {
                low: 0.5,
                high: 0.5,
            },
            0,
            0,
            crate::api::AmsDriverHandle {
                net: crate::api::AmsSignalId(0),
                ordinal: 0,
            },
        )
        .vams_event(crate::vams::EventKind::Above, 0.)?;
        guard.drive_transition(drive, 1.)?;
        let sim = crate::Simulator::new(b.build()?, crate::Config::default(), vec![guard], true)?;
        assert_eq!(sim.voltage(out), 1.);
        Ok(())
    }

    #[test]
    fn transient_failure_uses_the_failed_substage_after_ic_release() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let x = b.node("out");
        b.voltage(x, GROUND, Source::Dc(0.));
        let ramp = b.voltage(x, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        // Clamping this source's current replaces its KVL during initialization.
        b.spice_ic(ramp, 0.);
        let config = crate::Config {
            adaptive: false,
            method: crate::Method::TrBdf2,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = crate::Simulator::new(b.build()?, config, vec![], true)?;
        let msg = sim.step(1.).unwrap_err().to_string();
        assert!(
            msg.contains(&format!("ideal constraint conflict (0 = {})", crate::GAMMA)),
            "{msg}"
        );
        assert!(msg.contains(&format!("at t={}", crate::GAMMA)), "{msg}");
        Ok(())
    }

    #[test]
    fn successful_adaptive_retry_skips_diagnosis() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        // Backward Euler has an exactly singular G + C/h only at h = 1.
        b.vccs(x, GROUND, x, GROUND, -1.);
        b.capacitor(x, GROUND, 1.);
        let cfg = crate::Config {
            method: crate::Method::BackwardEuler,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let before = ANALYSES.get();
        let mut sim = crate::Simulator::new(b.build()?, cfg, vec![], true)?;
        sim.step(1.)?;
        assert_eq!(sim.stats.rejected, 1);
        assert_eq!(sim.stats.rejection_reasons.newton, 1);
        assert_eq!(sim.time, 0.25);
        assert_eq!(ANALYSES.get(), before);
        Ok(())
    }

    #[test]
    fn successful_dc_jump_and_transient_steps_skip_diagnosis() -> Result<()> {
        let c = crate::parse_netlist("V1 x 0 1\nR1 x pad 10\nC1 pad 0 1n")?;
        let before = ANALYSES.get();
        let x = c.dc(0., &Backend::Auto)?;
        c.solve_consistent_ic_at_jump(0., &x, &Backend::Auto)?;
        let mut sim = crate::Simulator::new(c, crate::Config::default(), vec![], true)?;
        sim.advance(1e-9)?;
        assert_eq!(ANALYSES.get(), before);
        let conflict = crate::parse_netlist("V1 x 0 1\nV2 x 0 2")?;
        assert!(conflict.dc(0., &Backend::Auto).is_err());
        assert_eq!(ANALYSES.get(), before + 1);
        Ok(())
    }
}
