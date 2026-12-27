//! Transient campaigns with a shared reset and arbitrarily many fork levels.
//!
//! Every node ends at an exact solver stop. A cold comparison must use the
//! same stops and change drives at the same accepted endpoints. The waveform
//! has one settled sample per timestamp, including zero. At a fork the parent
//! retains its endpoint and each outgoing path uses its own right limit.
//! Watches observe this same grid in absolute seconds, starting at zero.
//! Drive changes use [Simulator::set_norton_drive], including its charge
//! projection. A change to a load parameter can be expressed as a new
//! conductance and an injection as a new current on a predeclared port.

use crate::{
    api::AmsError, disk_io::Encoder, error, snap_fork::CanonicalSnapshot, BranchPool, Circuit,
    Config, Result, Simulator, SsE2l,
};
pub use crate::{snap_fork::Scenario, watch_abort::WatchSpec};
use std::{collections::BTreeMap, sync::Arc};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the shared portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

pub type NodeId = u64;

/// One interval, starting at the parent's end (zero for the root).
#[derive(Clone, Debug)]
pub struct ForkNode {
    pub id: NodeId,
    pub parent: Option<NodeId>,
    pub t_end: f64,
    /// Applied once on entry. A Norton target persists into descendants
    /// unless released within this interval or replaced by another target.
    pub scenario: Scenario,
    /// The horizon is this node's end. Earlier samples initialize crossing
    /// and hold history. Failure is acted on from entry onwards, including
    /// at the last sample. Satisfaction never truncates the waveform.
    pub watch: Option<WatchSpec>,
}

/// Declare one rooted tree in any order. All leaves run to the common stop.
#[derive(Clone, Debug)]
pub struct ForkTreePlan {
    pub t_stop: f64,
    pub nodes: Vec<ForkNode>,
}

impl ForkTreePlan {
    // Each ID has at most one incoming edge. Removing reachable edges from
    // the root leaves exactly the components containing cycles, even if a
    // disconnected component also has terminal nodes. No recursion on depth.
    fn levels(&self, circuit: &Circuit) -> Result<Vec<Vec<&ForkNode>>> {
        if !self.t_stop.is_finite() || self.t_stop <= 0. {
            return Err(AmsError::InvalidTime("invalid fork tree stop"));
        }
        let mut by_id = BTreeMap::new();
        for node in &self.nodes {
            if by_id.insert(node.id, node).is_some() {
                return Err(error(format!("duplicate fork node {}", node.id)));
            }
        }
        let mut children = BTreeMap::<_, Vec<_>>::new();
        let mut level = Vec::new();
        for &node in by_id.values() {
            if let Some(parent) = node.parent {
                if !by_id.contains_key(&parent) {
                    return Err(error(format!("missing fork parent {parent}")));
                }
                children.entry(parent).or_default().push(node);
            } else {
                level.push(node);
            }
        }
        if level.len() != 1 {
            return Err(error("fork tree requires one root"));
        }
        let mut levels = Vec::new();
        let mut initial = None;
        while !level.is_empty() {
            let mut next = Vec::new();
            for node in &level {
                let start = node.parent.map_or(0., |id| by_id[&id].t_end);
                if !(start < node.t_end && node.t_end <= self.t_stop) {
                    return Err(AmsError::InvalidTime("invalid fork tree interval"));
                }
                if let Some(branches) = children.remove(&node.id) {
                    next.extend(branches);
                } else if node.t_end != self.t_stop {
                    return Err(AmsError::InvalidTime("fork leaf must reach the stop"));
                }
                if let Scenario::Norton {
                    port,
                    conductance,
                    current,
                    release,
                } = node.scenario
                {
                    if port.0 >= circuit.norton_ports().len() {
                        return Err(error("unknown Norton port"));
                    }
                    crate::circuit::canonical_norton_drive(conductance, current)?;
                    if release.is_some_and(|t| !(start < t && t <= node.t_end)) {
                        return Err(AmsError::InvalidTime("invalid fork pulse release"));
                    }
                }
                if let Some(spec) = &node.watch {
                    // Check every probe, even on a branch that may be pruned.
                    let state = initial.get_or_insert_with(|| circuit.initial());
                    spec.compile(node.t_end)?.observe(0., state)?;
                }
            }
            levels.push(level);
            level = next;
        }
        if !children.is_empty() {
            return Err(error("cycle in fork tree"));
        }
        Ok(levels)
    }
}

/// Clause indices follow [crate::watch_abort::CompiledWatch::violated_clause].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ForkStatus {
    Complete,
    Aborted {
        violated_clause: usize,
    },
    AbortedByAncestor {
        ancestor: NodeId,
        violated_clause: usize,
    },
}

type Sample = (f64, Arc<[f64]>);

#[derive(Debug)]
pub struct NodeRun {
    pub id: NodeId,
    pub parent: Option<NodeId>,
    pub is_leaf: bool,
    pub status: ForkStatus,
    /// Last time actually reached, inherited on pruned paths.
    pub end_time: f64,
    /// Accepted steps in this interval alone. Zero for a pruned node.
    pub steps_executed: u64,
    /// Cumulative counts from the cold start, including any shared work.
    pub accepted_steps: u64,
    pub rejected_steps: u64,
    pub trajectory_hash: Option<u64>,
    // Store each step's starting sample once. The endpoint stays separate
    // until the next drive is known, including for the rolling digest.
    segment: Vec<Sample>,
    endpoint: Arc<[f64]>,
    prefix_hash: [u8; 32],
}

impl NodeRun {
    fn pruned(&self, node: &ForkNode, is_leaf: bool) -> Result<Self> {
        let status = match self.status {
            ForkStatus::Complete => return Err(error("missing parent snapshot")),
            ForkStatus::Aborted { violated_clause } => ForkStatus::AbortedByAncestor {
                ancestor: self.id,
                violated_clause,
            },
            inherited @ ForkStatus::AbortedByAncestor { .. } => inherited,
        };
        Ok(Self {
            id: node.id,
            parent: node.parent,
            is_leaf,
            status,
            end_time: self.end_time,
            steps_executed: 0,
            accepted_steps: self.accepted_steps,
            rejected_steps: self.rejected_steps,
            trajectory_hash: self.trajectory_hash,
            segment: Vec::new(),
            endpoint: self.endpoint.clone(),
            prefix_hash: self.prefix_hash,
        })
    }

    /// SHA-256 chain over the complete path through the actual endpoint.
    pub fn waveform_sha256(&self) -> [u8; 32] {
        hash_samples(self.prefix_hash, [(self.end_time, self.endpoint.as_ref())])
    }
}

/// Runs are indexed by stable IDs, independent of declaration and worker order.
#[derive(Debug)]
pub struct ForkTreeReport {
    pub total_steps_executed: u128,
    /// Sum over independent root-to-leaf runs with the same abort policy.
    pub naive_flat_steps: u128,
    /// Lowercase SHA-256 over the leaf IDs, cumulative counts, outcomes
    /// and waveform hashes in ID order.
    pub campaign_sha256: String,
    nodes: BTreeMap<NodeId, NodeRun>,
}

impl ForkTreeReport {
    pub fn nodes(&self) -> &BTreeMap<NodeId, NodeRun> {
        &self.nodes
    }

    pub fn leaves(&self) -> impl Iterator<Item = &NodeRun> {
        self.nodes.values().filter(|n| n.is_leaf)
    }

    /// Borrow the entire path in time order, even for an aborted path.
    /// Only a list of segment references proportional to depth is allocated.
    pub fn samples(&self, id: NodeId) -> Result<impl Iterator<Item = (f64, &[f64])>> {
        let run = self
            .nodes
            .get(&id)
            .ok_or_else(|| error("unknown fork node"))?;
        Ok(prefix(&self.nodes, Some(id))
            .chain(std::iter::once((run.end_time, run.endpoint.as_ref()))))
    }
}

fn prefix(
    nodes: &BTreeMap<NodeId, NodeRun>,
    mut id: Option<NodeId>,
) -> impl Iterator<Item = (f64, &[f64])> {
    let mut segments = Vec::new();
    while let Some(i) = id {
        let run = &nodes[&i];
        segments.push(run.segment.as_slice());
        id = run.parent;
    }
    segments
        .into_iter()
        .rev()
        .flatten()
        .map(|(t, x)| (*t, x.as_ref()))
}

// h_i = SHA256(h_{i-1} || time || row count || rows). Every number is a
// little-endian 64-bit word. Hashing each accepted sample once lets a child
// continue the digest without re-reading or flattening any shared waveform.
fn hash_samples<'a>(
    mut hash: [u8; 32],
    samples: impl IntoIterator<Item = (f64, &'a [f64])>,
) -> [u8; 32] {
    let mut bytes = Encoder(Vec::new());
    for (time, state) in samples {
        bytes.0.clear();
        bytes.0.extend_from_slice(&hash);
        bytes.float(time);
        bytes.floats(state);
        hash = portable_sha::sha256_bytes(&bytes.0);
    }
    hash
}

// Bind outcomes in ascending leaf ID order. Physical work and the worker
// count are deliberately absent so a cold campaign has the same digest.
fn campaign_digest(nodes: &BTreeMap<NodeId, NodeRun>) -> String {
    let mut bytes = Encoder(b"zams.fork-tree/1".to_vec());
    for run in nodes.values().filter(|r| r.is_leaf) {
        bytes.word(run.id);
        bytes.word(run.accepted_steps);
        bytes.word(run.rejected_steps);
        match run.status {
            ForkStatus::Complete => bytes.word(0),
            ForkStatus::Aborted { violated_clause } => {
                bytes.word(1);
                bytes.word(violated_clause as u64);
            }
            ForkStatus::AbortedByAncestor {
                ancestor,
                violated_clause,
            } => {
                bytes.word(2);
                bytes.word(ancestor);
                bytes.word(violated_clause as u64);
            }
        }
        bytes.0.extend_from_slice(&run.waveform_sha256());
    }
    portable_sha::hex(&portable_sha::sha256_bytes(&bytes.0))
}

struct Executed {
    run: NodeRun,
    snapshot: Option<Arc<CanonicalSnapshot>>,
}

fn execute(
    mut sim: Simulator,
    node: &ForkNode,
    is_leaf: bool,
    nodes: &BTreeMap<NodeId, NodeRun>,
) -> Result<Executed> {
    let before = sim.stats.accepted;
    let mut release = None;
    if let Scenario::Norton {
        port,
        conductance,
        current,
        release: end,
    } = node.scenario
    {
        release = end.map(|t| (t, port, sim.circuit.norton_drives[port.0].target));
        sim.set_norton_drive(port, conductance, current)?;
    }
    let mut watch = node
        .watch
        .as_ref()
        .map(|w| w.compile(node.t_end))
        .transpose()?;
    if let Some(w) = &mut watch {
        for (t, x) in prefix(nodes, node.parent) {
            w.observe(t, x)?;
        }
    }

    let mut segment = Vec::new();
    let mut last = None;
    let status = loop {
        if let Some((t, port, (g, j))) = release {
            if sim.time == t {
                sim.set_norton_drive(port, g, j)?;
                release = None;
            }
        }
        if is_leaf && sim.time == node.t_end {
            sim.finish_transient()?;
        }
        if let Some(w) = &mut watch {
            w.observe(sim.time, &sim.x)?;
            if let Some(violated_clause) = w.violated_clause() {
                break ForkStatus::Aborted { violated_clause };
            }
        }
        if sim.time == node.t_end {
            break ForkStatus::Complete;
        }
        segment.push((sim.time, sim.x.clone()));
        let limit = release.map_or(node.t_end, |(t, ..)| t);
        let (step, _) = sim.step(limit)?;
        if !(step.start < step.end && step.end == sim.time && sim.time <= limit) {
            return Err(AmsError::InvalidTime("invalid fork tree step"));
        }
        if !is_leaf && sim.time == node.t_end {
            last = Some(step);
        } else {
            sim.recycle_step(step);
        }
    };
    sim.finish_flight_record();
    let snapshot = if !is_leaf && status == ForkStatus::Complete {
        Some(CanonicalSnapshot::capture(&sim, last.as_ref())?)
    } else {
        None
    };
    let seed = node.parent.map_or([0; 32], |id| nodes[&id].prefix_hash);
    let prefix_hash = hash_samples(seed, segment.iter().map(|(t, x)| (*t, x.as_ref())));
    let run = NodeRun {
        id: node.id,
        parent: node.parent,
        is_leaf,
        status,
        end_time: sim.time,
        steps_executed: sim.stats.accepted - before,
        accepted_steps: sim.stats.accepted,
        rejected_steps: sim.stats.rejected,
        trajectory_hash: sim.trajectory_digest(),
        segment,
        endpoint: sim.x,
        prefix_hash,
    };
    Ok(Executed { run, snapshot })
}

/// Solve the bias and root once. At each subsequent level only live nodes
/// get jobs. Siblings borrow the same accepted snapshot and fork private
/// Newton and device storage. Snapshots expire after the following level.
pub fn run_fork_tree(
    circuit: Circuit,
    config: Config,
    guards: Vec<SsE2l>,
    plan: &ForkTreePlan,
    workers: usize,
) -> Result<ForkTreeReport> {
    if workers == 0 {
        return Err(error("fork tree requires a worker"));
    }
    let levels = plan.levels(&circuit)?;
    let sim = Simulator::new(circuit, config, guards, true)?;
    if sim.circuit.reduced_preset.is_some() {
        // Bind all physical voltage rows before reduction can replace them.
        drop(sim.circuit.initial());
    }
    let mut nodes = BTreeMap::new();
    let root = levels[0][0];
    let mut completed = vec![execute(sim, root, root.t_end == plan.t_stop, &nodes)?];
    let mut remaining = levels.into_iter().skip(1);
    loop {
        let mut snapshots = BTreeMap::new();
        for Executed { run, snapshot } in completed {
            if let Some(mark) = snapshot {
                snapshots.insert(run.id, mark);
            }
            nodes.insert(run.id, run);
        }
        let Some(level) = remaining.next() else {
            break;
        };
        let mut jobs = Vec::new();
        for node in level {
            let parent = node.parent.ok_or_else(|| error("missing fork parent"))?;
            let is_leaf = node.t_end == plan.t_stop;
            if let Some(mark) = snapshots.get(&parent) {
                jobs.push((node, mark, is_leaf));
            } else {
                nodes.insert(node.id, nodes[&parent].pruned(node, is_leaf)?);
            }
        }
        completed = BranchPool::map_sweep(
            jobs.len(),
            workers,
            || Ok(()),
            |_, i| {
                let (node, mark, is_leaf) = jobs[i];
                execute(mark.fork()?, node, is_leaf, &nodes)
            },
        )?;
    }
    Ok(ForkTreeReport {
        total_steps_executed: nodes.values().map(|r| u128::from(r.steps_executed)).sum(),
        naive_flat_steps: nodes
            .values()
            .filter(|r| r.is_leaf)
            .map(|r| u128::from(r.accepted_steps))
            .sum(),
        campaign_sha256: campaign_digest(&nodes),
        nodes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Mos1, MosType, Node, NortonPortId, Source, GROUND};
    use std::collections::BTreeSet;

    const TICK: f64 = 1. / 1_073_741_824.;
    const RESET: f64 = 8. * TICK;
    const PREAMBLE: f64 = 12. * TICK;
    const RELEASE: f64 = 13. * TICK;
    const STOP: f64 = 14. * TICK;
    const OUT: Node = Node(0);
    const VDD: Node = Node(1);
    const MODES: [f64; 3] = [0.2, 0.6, 1.1];
    const ROOT: NodeId = 90;

    // A ramping supply powers a complementary pair. The first port drives
    // the capacitive gate through 500 ohms. The second loads the drain.
    fn cmos() -> Result<(Circuit, Config, NortonPortId, NortonPortId)> {
        let mut b = CircuitBuilder::new();
        assert_eq!(b.node("out"), OUT);
        assert_eq!(b.node("vdd"), VDD);
        let gate = b.node("gate");
        b.voltage(VDD, GROUND, Source::Pwl(vec![(0., 0.), (TICK, 1.2)]));
        b.mos1(Mos1::new(MosType::Pmos, OUT, gate, VDD, VDD));
        b.mos1(Mos1::new(MosType::Nmos, OUT, gate, GROUND, GROUND));
        b.resistor(gate, GROUND, 100e3);
        b.capacitor(gate, GROUND, 80e-15);
        b.resistor(OUT, GROUND, 100e3);
        b.capacitor(OUT, GROUND, 0.4e-12);
        let input = b.norton_port(gate, None, 0.05, 0.)?;
        let load = b.norton_port(OUT, None, 0.05, 0.)?;
        let cfg = Config {
            initial_step: TICK / 1024.,
            max_step: TICK / 32.,
            ..Config::default()
        };
        Ok((b.build()?, cfg, input, load))
    }

    fn power_up() -> WatchSpec {
        WatchSpec::MustCrossBy {
            probe: VDD,
            threshold: 0.9,
            rising: true,
            deadline: RESET,
        }
    }

    fn campaign(input: NortonPortId, load: NortonPortId) -> ForkTreePlan {
        let mut nodes = vec![ForkNode {
            id: ROOT,
            parent: None,
            t_end: RESET,
            scenario: Scenario::Continue,
            watch: None,
        }];
        for (m, voltage) in MODES.into_iter().enumerate() {
            let mode = 10 + m as u64;
            nodes.push(ForkNode {
                id: mode,
                parent: Some(ROOT),
                t_end: PREAMBLE,
                scenario: Scenario::Norton {
                    port: input,
                    conductance: 0.002,
                    current: voltage / 500.,
                    release: None,
                },
                watch: None,
            });
            for k in 0..8 {
                nodes.push(ForkNode {
                    id: 100 + 8 * m as u64 + k,
                    parent: Some(mode),
                    t_end: STOP,
                    scenario: Scenario::Norton {
                        port: load,
                        conductance: (k + 1) as f64 * 40e-6,
                        current: (k as f64 - 2.) * 10e-6,
                        release: (k % 2 == 1).then_some(RELEASE),
                    },
                    // A crossing during reset must remain visible to a leaf.
                    watch: (k == 0).then(power_up),
                });
            }
        }
        ForkTreePlan {
            t_stop: STOP,
            nodes,
        }
    }

    fn run(plan: &ForkTreePlan, workers: usize) -> Result<ForkTreeReport> {
        let (circuit, config, _, _) = cmos()?;
        run_fork_tree(circuit, config, vec![], plan, workers)
    }

    fn same_samples<'a, 'b>(
        mut actual: impl Iterator<Item = (f64, &'a [f64])>,
        expected: impl Iterator<Item = (f64, &'b [f64])>,
    ) {
        for (time, state) in expected {
            let (t, x) = actual.next().unwrap();
            assert_eq!(t.to_bits(), time.to_bits());
            assert_eq!(x.len(), state.len());
            for (row, (&a, &b)) in x.iter().zip(state).enumerate() {
                assert_eq!(
                    a.to_bits(),
                    b.to_bits(),
                    "t={time:e} row={row}: {a:e} vs {b:e}"
                );
            }
        }
        assert!(actual.next().is_none());
    }

    fn compare_workers(plan: &ForkTreePlan) -> Result<ForkTreeReport> {
        let serial = run(plan, 1)?;
        let mut reordered = plan.clone();
        reordered.nodes.reverse();
        let parallel = run(&reordered, 4)?;
        assert_eq!(serial.total_steps_executed, parallel.total_steps_executed);
        assert_eq!(serial.naive_flat_steps, parallel.naive_flat_steps);
        assert_eq!(serial.campaign_sha256, parallel.campaign_sha256);
        assert_eq!(serial.nodes().len(), plan.nodes.len());
        assert_eq!(parallel.nodes().len(), plan.nodes.len());
        assert_eq!(
            serial.total_steps_executed,
            serial
                .nodes()
                .values()
                .map(|n| n.segment.len() as u128)
                .sum::<u128>()
        );
        for (&id, a) in serial.nodes() {
            let b = &parallel.nodes()[&id];
            assert_eq!(a.status, b.status);
            assert_eq!(a.end_time.to_bits(), b.end_time.to_bits());
            assert_eq!(a.steps_executed, b.steps_executed);
            assert_eq!(a.steps_executed, a.segment.len() as u64);
            let before = a.parent.map_or(0, |p| serial.nodes()[&p].accepted_steps);
            assert_eq!(a.accepted_steps, before + a.steps_executed);
            assert_eq!(a.accepted_steps, b.accepted_steps);
            assert_eq!(a.rejected_steps, b.rejected_steps);
            assert_eq!(a.trajectory_hash, b.trajectory_hash);
            assert_eq!(a.waveform_sha256(), b.waveform_sha256());
            same_samples(serial.samples(id)?, parallel.samples(id)?);
        }
        Ok(serial)
    }

    // New assembly, DC solve and controller per path. Observe a low output
    // directly, independently of the tree and its compiled watches.
    fn cold_path(
        mode: usize,
        k: u64,
        check_after: Option<f64>,
    ) -> Result<(Simulator, Vec<Sample>)> {
        let (c, cfg, gate, out) = cmos()?;
        let mut cold = Simulator::new(c, cfg, vec![], true)?;
        let mut wave = vec![(cold.time, cold.x.clone())];
        let stops: &[f64] = if k.is_multiple_of(2) {
            &[RESET, PREAMBLE, STOP]
        } else {
            &[RESET, PREAMBLE, RELEASE, STOP]
        };
        for &stop in stops {
            while cold.time < stop {
                let (step, _) = cold.step(stop)?;
                cold.recycle_step(step);
                if cold.time == RESET {
                    cold.set_norton_drive(gate, 1. / 500., MODES[mode] / 500.)?;
                } else if cold.time == PREAMBLE {
                    cold.set_norton_drive(out, (k + 1) as f64 * 40e-6, (k as f64 - 2.) * 10e-6)?;
                } else if stop == RELEASE && cold.time == stop {
                    cold.set_norton_drive(out, 0., 0.)?;
                } else if cold.time == STOP {
                    cold.finish_transient()?;
                }
                wave.push((cold.time, cold.x.clone()));
                if check_after.is_some_and(|t| cold.time >= t && cold.voltage(OUT) < 1.) {
                    return Ok((cold, wave));
                }
            }
            assert_eq!(cold.time.to_bits(), stop.to_bits());
        }
        Ok((cold, wave))
    }

    fn certify_cold(report: &ForkTreeReport, watched: bool) -> Result<()> {
        assert_eq!(report.leaves().count(), 24);
        let mut distinct = BTreeSet::new();
        let mut cold_steps = 0u128;
        let mut digest = Encoder(b"zams.fork-tree/1".to_vec());
        for id in 100..124 {
            let mode = (id - 100) / 8;
            let leaf = &report.nodes()[&id];
            let after = match (watched, mode, id) {
                (true, 2, _) => Some(RESET + TICK),
                (true, _, 107) => Some(PREAMBLE),
                _ => None,
            };
            let (cold, wave) = cold_path(mode as usize, (id - 100) % 8, after)?;
            let samples = || wave.iter().map(|(t, x)| (*t, x.as_ref()));
            same_samples(report.samples(id)?, samples());
            assert_eq!(leaf.accepted_steps, cold.stats.accepted);
            assert_eq!(leaf.rejected_steps, cold.stats.rejected);
            assert!(cold.trajectory_digest().is_some());
            assert_eq!(leaf.trajectory_hash, cold.trajectory_digest());
            cold_steps += u128::from(cold.stats.accepted);
            let hash = hash_samples([0; 32], samples());
            assert_eq!(hash, leaf.waveform_sha256());
            digest.word(id);
            digest.word(cold.stats.accepted);
            digest.word(cold.stats.rejected);
            if cold.time < PREAMBLE {
                assert_eq!(
                    leaf.status,
                    ForkStatus::AbortedByAncestor {
                        ancestor: 12,
                        violated_clause: 1
                    }
                );
                digest.word(2);
                digest.word(12);
                digest.word(1);
            } else if cold.time < STOP {
                assert_eq!(leaf.status, ForkStatus::Aborted { violated_clause: 0 });
                digest.word(1);
                digest.word(0);
            } else {
                assert_eq!(leaf.status, ForkStatus::Complete);
                assert!(distinct.insert(hash));
                digest.word(0);
            }
            digest.0.extend_from_slice(&hash);
        }
        assert_eq!(
            report.campaign_sha256,
            portable_sha::hex(&portable_sha::sha256_bytes(&digest.0))
        );
        assert_eq!(cold_steps, report.naive_flat_steps);
        let actual = report.total_steps_executed;
        println!(
            "24 CMOS paths, watched={watched}, cold={cold_steps}, tree={actual}, campaign={}",
            report.campaign_sha256
        );
        assert!(100 * actual < 45 * cold_steps);
        Ok(())
    }

    #[test]
    fn cmos_reset_three_modes_and_24_corners_match_every_cold_bit() -> Result<()> {
        let (_, _, input, load) = cmos()?;
        let report = compare_workers(&campaign(input, load))?;
        assert!(report.nodes()[&10].endpoint[OUT.0] > 1.);
        assert!(report.nodes()[&12].endpoint[OUT.0] < 0.1);
        // Both levels of the prefix borrow the exact same waveform storage.
        let first = |id| report.samples(id).unwrap().next().unwrap().1;
        assert!(std::ptr::eq(first(100), first(123)));
        let mode = |id| {
            report
                .samples(id)
                .unwrap()
                .find(|(t, _)| *t == RESET)
                .unwrap()
                .1
        };
        assert!(std::ptr::eq(mode(100), mode(107)));
        certify_cold(&report, false)
    }

    #[test]
    fn abort_prunes_children_and_grandchildren_without_losing_the_original_clause() -> Result<()> {
        let (_, _, input, load) = cmos()?;
        let mut plan = campaign(input, load);
        let high = |after_t| WatchSpec::NoRailCollapse {
            probe: OUT,
            min_voltage: 1.,
            after_t,
        };
        for node in &mut plan.nodes {
            match node.id {
                12 => node.watch = Some(power_up().and(high(RESET + TICK))),
                107 => node.watch = Some(high(PREAMBLE)),
                116..=123 => node.parent = Some(13),
                _ => {}
            }
        }
        plan.nodes.push(ForkNode {
            id: 13,
            parent: Some(12),
            t_end: PREAMBLE + TICK / 2.,
            scenario: Scenario::Continue,
            watch: None,
        });
        let report = compare_workers(&plan)?;
        let failed = &report.nodes()[&12];
        assert_eq!(failed.status, ForkStatus::Aborted { violated_clause: 1 });
        assert!((RESET + TICK..PREAMBLE).contains(&failed.end_time));
        let leaf = &report.nodes()[&107];
        assert_eq!(leaf.status, ForkStatus::Aborted { violated_clause: 0 });
        assert!((PREAMBLE..RELEASE).contains(&leaf.end_time));
        for id in std::iter::once(13).chain(116..124) {
            let skipped = &report.nodes()[&id];
            assert_eq!(
                skipped.status,
                ForkStatus::AbortedByAncestor {
                    ancestor: 12,
                    violated_clause: 1
                }
            );
            assert_eq!(skipped.steps_executed, 0);
            assert_eq!(skipped.accepted_steps, failed.accepted_steps);
            assert!(Arc::ptr_eq(&skipped.endpoint, &failed.endpoint));
        }
        certify_cold(&report, true)
    }

    #[test]
    fn pulse_restores_inherited_target_at_fork_and_continuations_share_endpoints() -> Result<()> {
        let (c, cfg, gate, _) = cmos()?;
        let drive = |current, release| Scenario::Norton {
            port: gate,
            conductance: 0.002,
            current,
            release,
        };
        let node = |id, parent, t_end, scenario| ForkNode {
            id,
            parent,
            t_end,
            scenario,
            watch: None,
        };
        let plan = ForkTreePlan {
            t_stop: STOP,
            nodes: vec![
                node(1, None, RESET, drive(0.0004, None)),
                node(2, Some(1), PREAMBLE, drive(0.0022, Some(PREAMBLE))),
                node(3, Some(2), RELEASE, Scenario::Continue),
                node(4, Some(3), STOP, Scenario::Continue),
                node(5, Some(3), STOP, Scenario::Continue),
            ],
        };
        let report = compare_workers(&plan)?;
        let mut cold = Simulator::new(c, cfg, vec![], true)?;
        cold.set_norton_drive(gate, 0.002, 0.0004)?;
        cold.advance(RESET)?;
        cold.set_norton_drive(gate, 0.002, 0.0022)?;
        cold.advance(PREAMBLE)?;
        cold.set_norton_drive(gate, 0.002, 0.0004)?;
        cold.advance(RELEASE)?;
        cold.advance(STOP)?;
        cold.finish_transient()?;
        for id in 3..=5 {
            let child = &report.nodes()[&id];
            let parent = &report.nodes()[&child.parent.unwrap()];
            assert!(Arc::ptr_eq(&parent.endpoint, &child.segment[0].1));
            if child.is_leaf {
                assert_eq!(child.trajectory_hash, cold.trajectory_digest());
                assert_eq!(child.accepted_steps, cold.stats.accepted);
            }
        }
        same_samples(report.samples(4)?, report.samples(5)?);
        Ok(())
    }

    #[test]
    fn invalid_trees_fail_before_any_branch_can_be_pruned() -> Result<()> {
        let (_, _, input, load) = cmos()?;
        let plan = campaign(input, load);
        assert!(run(&plan, 0).is_err());
        let invalid = |edit: fn(&mut ForkTreePlan)| {
            let mut bad = plan.clone();
            edit(&mut bad);
            run(&bad, 4).unwrap_err()
        };
        invalid(|p| p.nodes.clear());
        invalid(|p| p.nodes.truncate(1));
        invalid(|p| p.nodes[1].parent = None);
        invalid(|p| p.nodes[1].parent = Some(99));
        invalid(|p| p.nodes[1].id = ROOT);
        invalid(|p| p.nodes[1].t_end = RESET);
        invalid(|p| p.nodes[1].t_end = RESET / 2.);
        invalid(|p| p.nodes[1].t_end = f64::NAN);
        invalid(|p| p.nodes[0].t_end = 0.);
        invalid(|p| p.t_stop = f64::INFINITY);
        invalid(|p| p.t_stop = PREAMBLE);
        let cycle = invalid(|p| p.nodes[1].parent = Some(100));
        assert_eq!(cycle, error("cycle in fork tree"));
        invalid(|p| p.nodes[1].parent = Some(10));
        invalid(|p| {
            p.nodes[0].watch = Some(WatchSpec::NoRailCollapse {
                probe: VDD,
                min_voltage: 1.,
                after_t: 0.,
            });
            p.nodes[2].watch = Some(WatchSpec::NoRailCollapse {
                probe: Node(999),
                min_voltage: 0.,
                after_t: 0.,
            });
        });
        invalid(|p| {
            if let Scenario::Norton { release, .. } = &mut p.nodes[2].scenario {
                *release = Some(PREAMBLE);
            }
        });
        Ok(())
    }
}
