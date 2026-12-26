//! Incremental transient solves for partitioned netlists.
//!
//! Block and local node ordinals are stable identities across edits. A directed
//! port is a transconductance, a reciprocal port is a physical resistor. Only
//! the receiver owns a directed stamp, so changes to a load cannot invalidate
//! an isolated driver. Device and port order within a block is immaterial.
//!
//! [MerkleNetlist::cold] solves one joined MNA system. [MerkleNetlist::delta]
//! uses Jacobi waveform relaxation on the same prescribed backward Euler mesh.
//! Each job gets the previous sweep's input voltages. Every accepted block
//! must have consumed the final drives bit for bit. Even a cache hit must
//! pass a new check of the joined DC and transient equations at every sample.
//! The certificate concerns the discrete equations on this mesh. It does not
//! bound time discretization error or prove uniqueness of a nonlinear solution.

use crate::{
    error, fingerprint::Digest, BranchPool, Circuit, CircuitBuilder, Config, DeviceEval, Method,
    Mos1, Node, Result, Simulator, Source, GROUND,
};
use std::{collections::BTreeSet, sync::Arc};

/// Terminals are local to the block. The two diode parameters are Is and Vt.
#[derive(Clone, Debug)]
pub enum Device {
    Resistor(Node, Node, f64),
    Capacitor(Node, Node, f64),
    Diode(Node, Node, f64, f64),
    Current(Node, Node, Source),
    Voltage(Node, Node, Source),
    Mos1(Box<Mos1>),
}

#[derive(Clone, Debug)]
pub struct Block {
    /// Voltage nodes Node(0)..Node(nodes-1), in addition to shared GROUND.
    pub nodes: usize,
    pub devices: Vec<Device>,
}

/// Block ordinal and local voltage node.
pub type Pin = (usize, Node);

#[derive(Clone, Copy, Debug)]
pub struct Port {
    from: Pin,
    to: Pin,
    value: f64,
    reciprocal: bool,
}

impl Port {
    /// Inject gm * V(from) amperes into to, with zero loading at from.
    pub fn directed(from: Pin, to: Pin, gm: f64) -> Self {
        Self {
            from,
            to,
            value: gm,
            reciprocal: false,
        }
    }

    /// One resistor between a and b. Both partitions see the other voltage.
    pub fn bidirectional(a: Pin, b: Pin, ohms: f64) -> Self {
        Self {
            from: a,
            to: b,
            value: ohms,
            reciprocal: true,
        }
    }

    fn receiver_node(self) -> usize {
        let (_, Node(index)) = self.to;
        index
    }

    fn key(self) -> [u64; 5] {
        let (block, node) = self.from;
        [
            block as u64,
            node.0 as u64,
            self.receiver_node() as u64,
            self.reciprocal as u64,
            self.value.to_bits(),
        ]
    }
}

impl Device {
    fn terminals(&self) -> [Node; 4] {
        match self {
            Self::Resistor(p, n, _)
            | Self::Capacitor(p, n, _)
            | Self::Diode(p, n, ..)
            | Self::Current(p, n, _)
            | Self::Voltage(p, n, _) => [*p, *n, GROUND, GROUND],
            Self::Mos1(m) => m.terminals,
        }
    }

    // Sort and stamp in the same canonical order. Preserve port polarity,
    // multiplicity, signed zeros and the order of coincident PWL knots.
    fn key(&self) -> Result<Vec<u64>> {
        let mut key = Vec::new();
        match self {
            Self::Resistor(_, _, r) => key.extend([0, r.to_bits()]),
            Self::Capacitor(_, _, c) => key.extend([1, c.to_bits()]),
            Self::Diode(_, _, is, vt) => {
                if !(*is > 0. && is.is_finite() && *vt > 0. && vt.is_finite()) {
                    return Err(error("invalid delta diode"));
                }
                key.extend([2, is.to_bits(), vt.to_bits()]);
            }
            Self::Current(_, _, s) | Self::Voltage(_, _, s) => {
                key.push(if matches!(self, Self::Current(..)) {
                    3
                } else {
                    4
                });
                s.resample_into(&[], &mut [])?;
                match s {
                    Source::Dc(v) => key.extend([0, v.to_bits()]),
                    Source::Pulse(p) => {
                        key.push(1);
                        key.extend(
                            [p.lo, p.hi, p.delay, p.rise, p.fall, p.width, p.period]
                                .map(f64::to_bits),
                        );
                    }
                    Source::Pwl(points)
                    | Source::RepeatingPwl(crate::RepeatingPwl { points, .. }) => {
                        if let Source::RepeatingPwl(p) = s {
                            key.extend([2, p.repeat as u64, p.period.to_bits()]);
                        } else {
                            key.push(3);
                        }
                        for (t, v) in points {
                            key.extend([t.to_bits(), v.to_bits()]);
                        }
                    }
                    Source::Analytic(w) => {
                        let mut h = Digest::new();
                        w.fingerprint(&mut h);
                        key.extend([4, h.0]);
                    }
                }
            }
            Self::Mos1(m) => {
                m.validate_parameters()?;
                key.extend([
                    5,
                    m.kind as u64,
                    m.nlev as u64,
                    m.tnom.map_or(u64::MAX, f64::to_bits),
                ]);
                key.extend(
                    [
                        m.vth,
                        m.kp,
                        m.phi,
                        m.gamma,
                        m.isat,
                        m.js,
                        m.ad,
                        m.asrc,
                        m.w,
                        m.l,
                        m.lambda,
                        m.cox,
                        m.kf,
                        m.af,
                        m.xqc,
                        m.cgso,
                        m.cgdo,
                        m.cgbo,
                        m.cj,
                        m.mj,
                        m.pb,
                        m.gmin,
                        m.multiplier,
                        m.meyer_cox,
                    ]
                    .map(f64::to_bits),
                );
            }
        }
        key.extend(
            self.terminals()
                .map(|n| if n == GROUND { u64::MAX } else { n.0 as u64 }),
        );
        Ok(key)
    }
}

#[derive(Debug)]
struct Partition {
    block: Block,
    inputs: Vec<Port>,
    // (receiver, input slot) for just the fanout of this block.
    fanout: Vec<(usize, usize)>,
    node_hashes: Vec<u64>,
    hash: u64,
    rows: usize,
}

impl Partition {
    fn new(mut block: Block, mut inputs: Vec<Port>) -> Result<Self> {
        if block.nodes == 0 {
            return Err(error("empty delta block"));
        }
        let mut nodes: Vec<_> = (0..block.nodes)
            .map(|i| {
                let mut h = Digest::new();
                h.word(i as u64);
                h
            })
            .collect();
        let mut rows = block.nodes;
        let mut devices = Vec::with_capacity(block.devices.len());
        for mut d in block.devices {
            match &mut d {
                Device::Resistor(a, b, _) | Device::Capacitor(a, b, _) if *a > *b => {
                    std::mem::swap(a, b)
                }
                Device::Voltage(..) => rows += 1,
                _ => {}
            }
            devices.push((d.key()?, d));
        }
        devices.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        for (key, device) in &devices {
            let mut leaf = Digest::new();
            leaf.words(key);
            let mut connected = false;
            for pin in device.terminals().into_iter().filter(|&p| p != GROUND) {
                let h = nodes
                    .get_mut(pin.0)
                    .ok_or_else(|| error("unknown delta terminal"))?;
                h.word(0);
                h.word(leaf.0);
                connected = true;
            }
            if !connected {
                return Err(error("delta device has no non-ground terminal"));
            }
        }
        block.devices = devices.into_iter().map(|(_, d)| d).collect();
        inputs.sort_unstable_by_key(|p| p.key());
        for port in &inputs {
            let h = &mut nodes[port.receiver_node()];
            h.word(1);
            h.words(&port.key());
        }
        let node_hashes: Vec<_> = nodes.into_iter().map(|h| h.0).collect();
        let mut hash = Digest::new();
        hash.words(&node_hashes);
        Ok(Self {
            block,
            inputs,
            fanout: Vec::new(),
            node_hashes,
            hash: hash.0,
            rows,
        })
    }
}

/// Immutable graph. Only local stamps are hashed, so cycles require no
/// recursive hashing and downstream propagation is distinct from an edit.
#[derive(Clone, Debug)]
pub struct MerkleNetlist {
    parts: Arc<[Partition]>,
    root: u64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct EcoDiff {
    /// Changed, added or removed ordinals. All other sets refer to the new graph.
    pub directly_edited_blocks: Vec<usize>,
    /// Immediate successors outside the edited set.
    pub fanout_boundary: Vec<usize>,
    /// Reachable blocks, including the edited blocks that still exist.
    pub downstream_cone: Vec<usize>,
    pub topologically_clean_blocks: Vec<usize>,
}

impl MerkleNetlist {
    pub fn new(blocks: Vec<Block>, ports: Vec<Port>) -> Result<Self> {
        if blocks.is_empty() {
            return Err(error("empty delta netlist"));
        }
        let mut inputs = vec![vec![]; blocks.len()];
        for p in ports {
            let valid = |(i, n): Pin| blocks.get(i).is_some_and(|b| n.0 < b.nodes);
            if !valid(p.from)
                || !valid(p.to)
                || p.from.0 == p.to.0
                || !p.value.is_finite()
                || p.value == 0.
                || (p.reciprocal && (p.value < 0. || !p.value.recip().is_finite()))
            {
                return Err(error("invalid delta interface port"));
            }
            inputs[p.to.0].push(p);
            if p.reciprocal {
                inputs[p.from.0].push(Port {
                    from: p.to,
                    to: p.from,
                    ..p
                });
            }
        }
        let mut parts = blocks
            .into_iter()
            .zip(inputs)
            .map(|(b, ports)| Partition::new(b, ports))
            .collect::<Result<Vec<_>>>()?;
        let mut root = Digest::new();
        root.bytes(b"delta/v1");
        root.word(parts.len() as u64);
        for i in 0..parts.len() {
            root.word(parts[i].hash);
            for slot in 0..parts[i].inputs.len() {
                let driver = parts[i].inputs[slot].from.0;
                parts[driver].fanout.push((i, slot));
            }
        }
        Ok(Self {
            parts: parts.into(),
            root: root.0,
        })
    }

    pub fn root_hash(&self) -> u64 {
        self.root
    }

    pub fn block_hash(&self, block: usize) -> Option<u64> {
        self.parts.get(block).map(|p| p.hash)
    }

    pub fn node_hashes(&self, block: usize) -> Option<&[u64]> {
        self.parts.get(block).map(|p| p.node_hashes.as_slice())
    }

    pub fn diff(&self, new: &Self) -> EcoDiff {
        let n = new.parts.len();
        let directly_edited_blocks: Vec<_> = (0..n.max(self.parts.len()))
            .filter(|&i| self.block_hash(i) != new.block_hash(i))
            .collect();
        let mut pending: Vec<_> = directly_edited_blocks
            .iter()
            .copied()
            .filter(|&i| i < n)
            .collect();
        let mut reached = vec![false; n];
        for &i in &pending {
            reached[i] = true;
        }
        let mut boundary = BTreeSet::new();
        let edited = pending.len();
        let mut cursor = 0;
        while cursor < pending.len() {
            for &(j, _) in &new.parts[pending[cursor]].fanout {
                if !reached[j] {
                    if cursor < edited {
                        boundary.insert(j);
                    }
                    reached[j] = true;
                    pending.push(j);
                }
            }
            cursor += 1;
        }
        let (downstream_cone, topologically_clean_blocks) = (0..n).partition(|&i| reached[i]);
        EcoDiff {
            directly_edited_blocks,
            fanout_boundary: boundary.into_iter().collect(),
            downstream_cone,
            topologically_clean_blocks,
        }
    }
}

type Wave = Arc<[f64]>;

#[derive(Clone, Debug, Default)]
struct BlockTrace {
    // Voltage rows followed by the currents through ideal voltage sources.
    rows: Vec<Wave>,
    // Retain the actual drives, including those from an earlier ECO. Replacing
    // them by the latest outputs here would make the port check tautological.
    inputs: Vec<Wave>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Certificate {
    pub max_kcl_a: f64,
    pub max_kvl_v: f64,
    /// Zero for certified traces since all consumed drives must match exactly.
    pub max_port_error_v: f64,
}

/// Immutable, verified cache. The old netlist and time grid travel with the
/// data, including when a delta result becomes the next baseline.
#[derive(Clone, Debug)]
pub struct BaselineTrajectory {
    net: MerkleNetlist,
    times: Wave,
    blocks: Vec<BlockTrace>,
    certificate: Certificate,
}

impl BaselineTrajectory {
    pub fn times(&self) -> &[f64] {
        &self.times
    }

    pub fn voltage(&self, block: usize, node: Node) -> Option<&[f64]> {
        (node.0 < self.net.parts.get(block)?.block.nodes)
            .then(|| self.blocks[block].rows[node.0].as_ref())
    }

    pub fn certificate(&self) -> Certificate {
        self.certificate
    }

    /// One block-solve step per partition per transient interval.
    /// Excludes DC initialization and certification.
    pub fn cold_block_steps(&self) -> usize {
        self.blocks.len() * (self.times.len() - 1)
    }

    pub fn waveform_hash(&self) -> u64 {
        let mut h = Digest::new();
        h.numbers(&self.times);
        for b in &self.blocks {
            h.word(b.rows.len() as u64);
            for row in &b.rows {
                h.numbers(row);
            }
        }
        h.0
    }
}

// All independent drives use their values on the same prescribed mesh,
// including t=0. This keeps local and joined source quadrature identical.
fn sampled(s: &Source, times: &[f64]) -> Result<Source> {
    if matches!(s, Source::Dc(_)) {
        return Ok(s.clone());
    }
    let mut values = vec![0.; times.len()];
    s.resample_into(times, &mut values)?;
    Ok(Source::Pwl(times.iter().copied().zip(values).collect()))
}

impl Partition {
    fn stamp(&self, b: &mut CircuitBuilder, id: usize, times: &[f64]) -> Result<Vec<Node>> {
        let nodes: Vec<_> = (0..self.block.nodes)
            .map(|j| b.node(&format!("b{id}.{j}")))
            .collect();
        let local = |n: Node| if n == GROUND { GROUND } else { nodes[n.0] };
        for d in &self.block.devices {
            let [p, n, ..] = d.terminals().map(local);
            match d {
                Device::Resistor(_, _, r) => b.resistor(p, n, *r),
                Device::Capacitor(_, _, c) => b.capacitor(p, n, *c),
                Device::Diode(_, _, is, vt) => b.diode(p, n, *is, *vt),
                Device::Current(_, _, s) => b.current(p, n, sampled(s, times)?),
                Device::Voltage(_, _, s) => {
                    b.voltage(p, n, sampled(s, times)?);
                }
                Device::Mos1(m) => {
                    let mut m = m.as_ref().clone();
                    m.terminals = m.terminals.map(local);
                    b.mos1(m);
                }
            }
        }
        Ok(nodes)
    }

    fn solve(
        &self,
        id: usize,
        times: &[f64],
        blocks: &[BlockTrace],
        work: &mut usize,
    ) -> Result<BlockTrace> {
        let mut b = CircuitBuilder::new();
        let nodes = self.stamp(&mut b, id, times)?;
        let mut inputs = Vec::with_capacity(self.inputs.len());
        for port in &self.inputs {
            let (src, node) = port.from;
            let v = &blocks[src].rows[node.0];
            let to = nodes[port.receiver_node()];
            let gm = if port.reciprocal {
                b.resistor(to, GROUND, port.value);
                port.value.recip()
            } else {
                port.value
            };
            let current = times
                .iter()
                .zip(v.iter())
                .map(|(&t, &x)| (t, gm * x))
                .collect();
            b.current(GROUND, to, Source::Pwl(current));
            inputs.push(v.clone());
        }
        let rows = transient(build(b, self.rows)?, times, work)?;
        Ok(BlockTrace { rows, inputs })
    }
}

fn build(mut b: CircuitBuilder, rows: usize) -> Result<Circuit> {
    b.set_newton_tolerances(1e-11, 1e-15, 1e-12)?;
    let c = b.build()?;
    // Refuse implicit branch transformations that would invalidate row ownership.
    if c.initial().len() != rows {
        return Err(error("delta circuit has unowned MNA rows"));
    }
    Ok(c)
}

fn transient(c: Circuit, times: &[f64], work: &mut usize) -> Result<Vec<Wave>> {
    let config = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: times[1],
        max_step: times[1],
        ..Config::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true)?;
    let mut rows: Vec<_> = (0..sim.x.len())
        .map(|_| Vec::with_capacity(times.len()))
        .collect();
    for &t in times {
        if t != 0. {
            *work += 1;
            // Use the solver's frozen-grid replay so a shortened step can
            // never masquerade as an endpoint on the common mesh.
            sim.frozen_adjoint_step(t, Method::BackwardEuler)?;
        }
        for (row, &v) in rows.iter_mut().zip(sim.x.iter()) {
            if !v.is_finite() {
                return Err(error("non-finite delta solution"));
            }
            row.push(v);
        }
    }
    Ok(rows.into_iter().map(Wave::from).collect())
}

fn discrepancy(a: &[f64], b: &[f64]) -> f64 {
    if a.len() != b.len() {
        return f64::INFINITY;
    }
    let mut peak: f64 = 0.;
    for (x, y) in a.iter().zip(b) {
        let diff = (x - y).abs();
        if !diff.is_finite() {
            return f64::INFINITY;
        }
        peak = peak.max(diff);
    }
    peak
}

// Cold traces share drives with their sources. Recomputed traces may have
// identical samples in different allocations, including the sign of zero.
fn same_drive(a: &Wave, b: &Wave) -> bool {
    Arc::ptr_eq(a, b)
        || a.iter()
            .map(|x| x.to_bits())
            .eq(b.iter().map(|x| x.to_bits()))
}

const KCL_TOL_A: f64 = 1e-12;
const KVL_TOL_V: f64 = 1e-10;

impl MerkleNetlist {
    fn joined(&self, times: &[f64]) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let nodes = self
            .parts
            .iter()
            .enumerate()
            .map(|(i, part)| part.stamp(&mut b, i, times))
            .collect::<Result<Vec<_>>>()?;
        for (i, part) in self.parts.iter().enumerate() {
            for port in &part.inputs {
                let (src, node) = port.from;
                let from = nodes[src][node.0];
                let to = nodes[i][port.receiver_node()];
                if !port.reciprocal {
                    b.vccs(GROUND, to, from, GROUND, port.value);
                } else if src < i {
                    // Stamp the physical branch once, independently of the
                    // two local Norton equivalents used during relaxation.
                    b.resistor(from, to, port.value);
                }
            }
        }
        build(b, self.parts.iter().map(|p| p.rows).sum())
    }

    /// Solve all partitions together, from DC through steps * step_s seconds.
    pub fn cold(&self, step_s: f64, steps: usize) -> Result<BaselineTrajectory> {
        if steps == 0
            || !step_s.is_finite()
            || step_s <= 0.
            || !(step_s * steps as f64).is_finite()
            || steps.checked_mul(self.parts.len()).is_none()
        {
            return Err(error("invalid delta grid"));
        }
        let mut times = Vec::new();
        times
            .try_reserve_exact(steps.saturating_add(1))
            .map_err(|_| error("delta grid too large"))?;
        times.extend((0..=steps).map(|i| i as f64 * step_s));
        self.cold_on(times.into())
    }

    fn cold_on(&self, times: Wave) -> Result<BaselineTrajectory> {
        let c = self.joined(&times)?;
        let mut rows = transient(c.clone(), &times, &mut 0)?.into_iter();
        let mut blocks: Vec<_> = self
            .parts
            .iter()
            .map(|p| BlockTrace {
                rows: rows.by_ref().take(p.rows).collect(),
                inputs: vec![],
            })
            .collect();
        for (i, p) in self.parts.iter().enumerate() {
            blocks[i].inputs = p
                .inputs
                .iter()
                .map(|port| {
                    let (src, node) = port.from;
                    blocks[src].rows[node.0].clone()
                })
                .collect();
        }
        self.certify(&c, times, blocks)
    }

    fn certify(
        &self,
        c: &Circuit,
        times: Wave,
        blocks: Vec<BlockTrace>,
    ) -> Result<BaselineTrajectory> {
        let mut cert = Certificate::default();
        if blocks.len() != self.parts.len()
            || self.parts.iter().zip(&blocks).any(|(part, block)| {
                block.rows.len() != part.rows
                    || block.inputs.len() != part.inputs.len()
                    || block.rows.iter().any(|row| row.len() != times.len())
            })
        {
            return Err(error("incorrect delta trajectory layout"));
        }
        for (i, (part, block)) in self.parts.iter().zip(&blocks).enumerate() {
            for (slot, (p, drive)) in part.inputs.iter().zip(&block.inputs).enumerate() {
                let (src, node) = p.from;
                let actual = &blocks[src].rows[node.0];
                // A sub-pA residual can hide a large voltage error at high
                // impedance, even when the receiver ran in this sweep.
                if !same_drive(drive, actual) {
                    return Err(error(format!(
                        "stale delta interface at block {i}, input {slot}"
                    )));
                }
            }
        }

        // Re-evaluate the *joined* device laws with no cached terminal
        // currents, tangent, or charge history. Include all voltage-source
        // branch currents in x and distinguish KCL from KVL residuals.
        let rows: Vec<_> = blocks.iter().flat_map(|b| &b.rows).collect();
        let mut x = c.initial();
        let mut previous_q = Vec::new();
        for (k, &t) in times.iter().enumerate() {
            for (v, row) in x.iter_mut().zip(&rows) {
                *v = row[k];
                if !v.is_finite() {
                    return Err(error("non-finite delta candidate"));
                }
            }
            let q = c.charges_at(t, &x)?;
            let mut r = if k == 0 {
                c.dc_residual(t, &x)?
            } else {
                c.flow(t, &x)?
            };
            if k != 0 {
                let dt = t - times[k - 1];
                for ((f, &now), &last) in r.iter_mut().zip(&q).zip(&previous_q) {
                    *f += (now - last) / dt;
                }
            }
            previous_q = q;
            let mut start = 0;
            for part in self.parts.iter() {
                for (j, v) in r[start..start + part.rows].iter().enumerate() {
                    let (peak, tol) = if j < part.block.nodes {
                        (&mut cert.max_kcl_a, KCL_TOL_A)
                    } else {
                        (&mut cert.max_kvl_v, KVL_TOL_V)
                    };
                    if !v.is_finite() || v.abs() > tol {
                        return Err(error(format!(
                            "delta residual {v:e} at sample {k}, row {}",
                            start + j
                        )));
                    }
                    *peak = peak.max(v.abs());
                }
                start += part.rows;
            }
        }
        Ok(BaselineTrajectory {
            net: self.clone(),
            times,
            blocks,
            certificate: cert,
        })
    }
}

#[derive(Clone, Copy, Debug)]
pub struct DeltaConfig {
    pub workers: usize,
    /// Retained for compatibility. Any bit change wakes a cached receiver.
    pub boundary_tol: f64,
    /// Retained for compatibility. Solved receivers also require exact drives.
    pub wf_tol: f64,
    pub max_wf_sweeps: usize,
    /// Minimum absolute shift in seconds.
    pub phase_tol: f64,
    /// Maximum voltage error after phase registration.
    pub phase_amplitude_tol: f64,
}

impl Default for DeltaConfig {
    fn default() -> Self {
        Self {
            workers: 1,
            boundary_tol: 1e-10,
            wf_tol: 1e-11,
            max_wf_sweeps: 32,
            phase_tol: 1e-12,
            phase_amplitude_tol: 1e-5,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DeltaRegime {
    SynchronousReuse,
    /// A positive shift means the new waveform lags the old one.
    PhaseRegistered {
        shift_s: f64,
    },
    ChaoticFallback1x,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FallbackReason {
    SweepLimit,
    BlockSolve,
    Verification,
}

#[derive(Debug)]
pub struct DeltaRun {
    pub trajectory: BaselineTrajectory,
    pub diff: EcoDiff,
    pub regime: DeltaRegime,
    pub fallback_reason: Option<FallbackReason>,
    /// First failing block (in sweep order) and its error, or the certification error.
    pub fallback_detail: Option<String>,
    /// Block ordinals in each speculative sweep, including discarded work.
    pub sweeps: Vec<Vec<usize>>,
    pub reused_blocks: Vec<usize>,
    /// Transient block-solve steps only, including discarded work and any
    /// cold fallback. Excludes DC initialization and certification.
    pub block_steps: usize,
}

// Estimate the signed principal shift from repeated mid-level crossings,
// then check the *entire* overlapping interval, including falling edges.
// A constant, a lone edge or a drifting period is insufficient evidence.
fn phase_shift(old: &[f64], new: &[f64], dt: f64, cfg: DeltaConfig) -> Option<f64> {
    let raw = discrepancy(old, new);
    if raw <= cfg.phase_amplitude_tol {
        return None;
    }
    let low = old.iter().copied().fold(f64::INFINITY, f64::min);
    let high = old.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if high - low <= cfg.phase_amplitude_tol {
        return None;
    }
    let level = 0.5 * (low + high);
    let crossings = |x: &[f64]| -> Option<Vec<f64>> {
        let edges: Vec<_> = x
            .windows(2)
            .enumerate()
            .filter(|(_, w)| w[0] <= level && level < w[1])
            .map(|(i, w)| i as f64 + (level - w[0]) / (w[1] - w[0]))
            .collect();
        if edges.len() < 3 {
            return None;
        }
        let period = (edges[edges.len() - 1] - edges[0]) / (edges.len() - 1) as f64;
        edges
            .windows(2)
            .all(|w| (w[1] - w[0] - period).abs() <= 1.)
            .then_some(edges)
    };
    let a = crossings(old)?;
    let b = crossings(new)?;
    let center = b[b.len() / 2];
    let lag = a
        .iter()
        .map(|t| center - t)
        .min_by(|x, y| x.abs().total_cmp(&y.abs()))?;
    let shift = lag * dt;
    if shift.abs() <= cfg.phase_tol || lag.abs() > (old.len() - 1) as f64 / 3. {
        return None;
    }
    for (i, &v) in new.iter().enumerate() {
        let pos = i as f64 - lag;
        if !(0. ..=(old.len() - 1) as f64).contains(&pos) {
            continue;
        }
        let j = pos as usize;
        let y = old[j] + (pos - j as f64) * (old[(j + 1).min(old.len() - 1)] - old[j]);
        let err = (v - y).abs();
        if !err.is_finite() || err > cfg.phase_amplitude_tol || err >= 0.1 * raw {
            return None;
        }
    }
    Some(shift)
}

impl BaselineTrajectory {
    // Registration is diagnostic. Only inspect fully recomputed and
    // certified traces, and never publish a translated cache entry.
    fn classify(&self, base: &Self, solved: &[bool], cfg: DeltaConfig) -> DeltaRegime {
        for (i, &active) in solved.iter().enumerate() {
            if !active {
                continue;
            }
            for j in 0..self.net.parts[i].block.nodes {
                let Some(old) = base.voltage(i, Node(j)) else {
                    continue;
                };
                if let Some(shift_s) = phase_shift(old, &self.blocks[i].rows[j], self.times[1], cfg)
                {
                    return DeltaRegime::PhaseRegistered { shift_s };
                }
            }
        }
        DeltaRegime::SynchronousReuse
    }
}

impl MerkleNetlist {
    // Until a block runs, its consumed drive is the certified baseline.
    // Afterwards it is the snapshot from that block's most recent solve.
    fn next_front(&self, front: &[usize], blocks: &[BlockTrace]) -> Vec<usize> {
        let mut next = BTreeSet::new();
        for &i in front {
            for &(j, slot) in &self.parts[i].fanout {
                let (_, node) = self.parts[j].inputs[slot].from;
                if !same_drive(&blocks[i].rows[node.0], &blocks[j].inputs[slot]) {
                    next.insert(j);
                }
            }
        }
        next.into_iter().collect()
    }

    /// Start with only the edited blocks. Each sweep reads a frozen snapshot,
    /// and publication follows block order, independent of job completion.
    pub fn delta(&self, base: &BaselineTrajectory, cfg: DeltaConfig) -> Result<DeltaRun> {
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
        let diff = base.net.diff(self);
        let mut front: Vec<_> = diff
            .directly_edited_blocks
            .iter()
            .copied()
            .filter(|&i| i < self.parts.len())
            .collect();
        let mut blocks = base.blocks.clone();
        blocks.resize_with(self.parts.len(), BlockTrace::default);
        // Existing voltages seed simultaneous edits. A newly added pin must
        // never read an old branch current as its initial boundary voltage.
        for &i in &front {
            let old_nodes = base.net.parts.get(i).map_or(0, |p| p.block.nodes);
            blocks[i].rows.truncate(old_nodes);
            blocks[i].rows.resize_with(self.parts[i].block.nodes, || {
                vec![0.; base.times.len()].into()
            });
        }

        let mut solved = vec![false; self.parts.len()];
        let mut sweeps = vec![];
        let mut block_steps = 0;
        let mut fallback = None;
        while !front.is_empty() {
            if sweeps.len() == cfg.max_wf_sweeps {
                fallback = Some((FallbackReason::SweepLimit, None));
                break;
            }
            let jobs = BranchPool::map_sweep(
                front.len(),
                cfg.workers,
                || Ok(()),
                |_, j| {
                    let i = front[j];
                    let mut work = 0;
                    let result = self.parts[i].solve(i, &base.times, &blocks, &mut work);
                    Ok((result, work))
                },
            )?;
            for (&i, (result, work)) in front.iter().zip(jobs) {
                block_steps += work;
                match result {
                    Ok(trace) => {
                        blocks[i] = trace;
                        solved[i] = true;
                    }
                    Err(e) => {
                        fallback.get_or_insert_with(|| {
                            (FallbackReason::BlockSolve, Some(format!("block {i}: {e}")))
                        });
                    }
                }
            }
            if fallback.is_some() {
                sweeps.push(front);
                break;
            }
            let next = self.next_front(&front, &blocks);
            sweeps.push(front);
            front = next;
        }
        let (reason, fallback_detail) = if let Some(failure) = fallback {
            failure
        } else {
            let c = self.joined(&base.times)?;
            match self.certify(&c, base.times.clone(), blocks) {
                Ok(trajectory) => {
                    let regime = trajectory.classify(base, &solved, cfg);
                    return Ok(DeltaRun {
                        trajectory,
                        diff,
                        regime,
                        sweeps,
                        block_steps,
                        fallback_reason: None,
                        fallback_detail: None,
                        reused_blocks: (0..solved.len()).filter(|&i| !solved[i]).collect(),
                    });
                }
                Err(e) => (FallbackReason::Verification, Some(e.to_string())),
            }
        };
        let trajectory = self.cold_on(base.times.clone())?;
        block_steps += trajectory.cold_block_steps();
        Ok(DeltaRun {
            trajectory,
            diff,
            regime: DeltaRegime::ChaoticFallback1x,
            sweeps,
            block_steps,
            fallback_reason: Some(reason),
            fallback_detail,
            reused_blocks: vec![],
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PulseWaveform;
    use std::time::Instant;
    use Device::*;

    const V: Node = Node(0);
    const DT: f64 = 2e-11;
    const STEPS: usize = 320;

    fn single(device: Device) -> Block {
        Block {
            nodes: 1,
            devices: vec![device],
        }
    }

    fn load(r: f64) -> Block {
        Block {
            nodes: 1,
            devices: vec![
                Resistor(V, GROUND, r),
                Capacitor(V, GROUND, 0.2e-12),
                Diode(V, GROUND, 1e-12, 0.026),
            ],
        }
    }

    fn driver(delay: usize) -> Block {
        let mut b = load(1000.);
        b.devices.push(Current(
            GROUND,
            V,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 0.8e-3,
                delay: delay as f64 * DT,
                rise: 4. * DT,
                fall: 4. * DT,
                width: 23. * DT,
                period: 64. * DT,
            }),
        ));
        b
    }

    fn link(i: usize, j: usize) -> Port {
        Port::directed((i, V), (j, V), 1.15e-3)
    }

    fn chain(n: usize, r: f64, feedback: bool) -> Result<MerkleNetlist> {
        let mut blocks = vec![load(1000.); n];
        blocks[0] = driver(5);
        blocks[n - 2] = load(r);
        let mut ports: Vec<_> = (1..n).map(|i| link(i - 1, i)).collect();
        if feedback {
            ports.push(Port::directed((n - 1, V), (0, V), -3e-3));
        }
        MerkleNetlist::new(blocks, ports)
    }

    fn max_error(a: &BaselineTrajectory, b: &BaselineTrajectory) -> f64 {
        assert_eq!(a.times(), b.times());
        assert_eq!(a.net.root_hash(), b.net.root_hash());
        a.net
            .parts
            .iter()
            .enumerate()
            .flat_map(|(i, part)| {
                (0..part.block.nodes).map(move |j| {
                    discrepancy(
                        a.voltage(i, Node(j)).unwrap(),
                        b.voltage(i, Node(j)).unwrap(),
                    )
                })
            })
            .fold(0., f64::max)
    }

    #[test]
    fn localized_nonlinear_eco_matches_joined_cold() -> Result<()> {
        let old = chain(16, 1000., false)?;
        let new = chain(16, 870., false)?;
        let base = old.cold(DT, STEPS)?;
        let start = Instant::now();
        let run = new.delta(&base, DeltaConfig::default())?;
        let delta_time = start.elapsed();
        let start = Instant::now();
        let cold = new.cold(DT, STEPS)?;
        let cold_time = start.elapsed();
        assert_eq!(run.diff.directly_edited_blocks, [14]);
        assert_eq!(run.diff.fanout_boundary, [15]);
        assert_eq!(run.diff.downstream_cone, [14, 15]);
        assert_eq!(
            run.diff.topologically_clean_blocks,
            (0..14).collect::<Vec<_>>()
        );
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert_eq!(run.reused_blocks, run.diff.topologically_clean_blocks);
        assert_eq!(run.sweeps, [vec![14], vec![15]]);
        assert_eq!(run.block_steps, 2 * STEPS);
        assert!(3 * run.block_steps <= cold.cold_block_steps());
        let err = max_error(&run.trajectory, &cold);
        let change = discrepancy(base.voltage(15, V).unwrap(), cold.voltage(15, V).unwrap());
        println!(
            "localized ECO: delta/cold {} / {} block-solve steps only (excludes DC and certification), \
             wall clock including certification: cold {cold_time:?}, delta {delta_time:?}, \
             max error {err:e} V, terminal change {change:e} V, {:?}",
            run.block_steps, cold.cold_block_steps(), run.trajectory.certificate()
        );
        assert!(change > 1e-3);
        assert!(err <= 1e-12);
        for &i in &run.reused_blocks {
            let reused = run.trajectory.voltage(i, V).unwrap();
            assert!(std::ptr::eq(reused, base.voltage(i, V).unwrap()));
            for (k, (x, y)) in reused.iter().zip(cold.voltage(i, V).unwrap()).enumerate() {
                assert_eq!(x.to_bits(), y.to_bits(), "block {i} sample {k}");
            }
        }
        Ok(())
    }

    #[test]
    fn global_feedback_discards_all_speculation() -> Result<()> {
        let base = chain(4, 1000., false)?.cold(DT, STEPS)?;
        let new = chain(4, 1100., true)?;
        let cfg = DeltaConfig {
            max_wf_sweeps: 10,
            ..Default::default()
        };
        let run = new.delta(&base, cfg)?;
        println!(
            "feedback: {:?}, {:?}, sweeps {:?}",
            run.regime, run.fallback_reason, run.sweeps
        );
        assert_eq!(run.diff.directly_edited_blocks, [0, 2]);
        assert_eq!(run.diff.downstream_cone, [0, 1, 2, 3]);
        assert_eq!(run.sweeps[0], [0, 2]);
        assert_eq!(run.sweeps[1], [1, 3]);
        assert_eq!(run.sweeps.len(), cfg.max_wf_sweeps);
        assert_eq!(run.fallback_reason, Some(FallbackReason::SweepLimit));
        assert_eq!(run.regime, DeltaRegime::ChaoticFallback1x);
        assert!(run.reused_blocks.is_empty());
        let cold = new.cold(DT, STEPS)?;
        assert_eq!(run.trajectory.waveform_hash(), cold.waveform_hash());
        let discarded: usize = run.sweeps.iter().map(Vec::len).sum();
        assert_eq!(run.block_steps, cold.cold_block_steps() + discarded * STEPS);
        Ok(())
    }

    #[test]
    fn periodic_receiver_registers_signed_delay_after_recompute() -> Result<()> {
        let net = |d| MerkleNetlist::new(vec![load(1000.), driver(d)], vec![link(1, 0)]);
        let base = net(8)?.cold(DT, STEPS)?;
        for d in [3, 13] {
            let new = net(d)?;
            let run = new.delta(&base, DeltaConfig::default())?;
            assert_eq!(run.sweeps, [vec![1], vec![0]]);
            let DeltaRegime::PhaseRegistered { shift_s } = run.regime else {
                panic!("unexpected regime {:?}", run.regime);
            };
            assert_eq!(
                phase_shift(
                    base.voltage(0, V).unwrap(),
                    run.trajectory.voltage(0, V).unwrap(),
                    DT,
                    DeltaConfig::default()
                ),
                Some(shift_s)
            );
            println!("periodic receiver: shift {shift_s:e} s");
            assert!((shift_s - (d as f64 - 8.) * DT).abs() < 1e-6 * DT);
            assert!(run.reused_blocks.is_empty());
            assert!(max_error(&run.trajectory, &new.cold(DT, STEPS)?) <= 1e-6);
        }
        Ok(())
    }

    #[test]
    fn d1_parallel_fanout_is_bit_exact() -> Result<()> {
        let net = |delay| {
            let mut blocks = vec![driver(delay)];
            blocks.extend((1..=9).map(|i| load(850. + 25. * i as f64)));
            MerkleNetlist::new(blocks, (1..=8).map(|i| link(0, i)).rev().collect())
        };
        let mut reference = None;
        for workers in [1, 4, 8] {
            let old = net(4)?;
            let new = net(9)?;
            let base = old.cold(DT, STEPS)?;
            let run = new.delta(
                &base,
                DeltaConfig {
                    workers,
                    ..Default::default()
                },
            )?;
            let DeltaRegime::PhaseRegistered { shift_s } = run.regime else {
                panic!("unexpected regime {:?}", run.regime);
            };
            assert_eq!(run.sweeps[1].len(), 8);
            assert_eq!(run.reused_blocks, [9]);
            let hash = run.trajectory.waveform_hash();
            println!(
                "D1 {workers}T: {hash:016x}, {} block-solve steps (excludes DC and certification), {:?}",
                run.block_steps, run.regime
            );
            let result = (
                old.root_hash(),
                new.root_hash(),
                run.diff,
                run.sweeps,
                shift_s.to_bits(),
                run.block_steps,
                hash,
            );
            assert_eq!(reference.get_or_insert_with(|| result.clone()), &result);
        }
        Ok(())
    }

    #[test]
    fn canonical_device_port_and_stimulus_bits() -> Result<()> {
        let net = |zero, reverse, target| {
            let mut first = driver(5);
            first.nodes = 2;
            first.devices.push(Resistor(Node(1), GROUND, 2000.));
            first
                .devices
                .push(Current(Node(1), GROUND, Source::Dc(zero)));
            let a = (1, V);
            let b = (2, V);
            let mut ports = vec![
                Port::directed((0, target), a, 1e-3),
                if reverse {
                    Port::bidirectional(b, a, 5e3)
                } else {
                    Port::bidirectional(a, b, 5e3)
                },
            ];
            if reverse {
                ports.reverse();
                first.devices.reverse();
                for d in &mut first.devices {
                    if let Resistor(p, n, _) | Capacitor(p, n, _) = d {
                        std::mem::swap(p, n);
                    }
                }
            }
            MerkleNetlist::new(vec![first, load(900.), load(800.)], ports)
        };
        let old = net(0., false, V)?;
        let permuted = net(0., true, V)?;
        assert_eq!(old.root_hash(), permuted.root_hash());
        assert_eq!(old.node_hashes(0), permuted.node_hashes(0));
        let base = old.cold(DT, 32)?;
        let hit = permuted.delta(&base, DeltaConfig::default())?;
        assert!(hit.diff.directly_edited_blocks.is_empty());
        assert_eq!(hit.block_steps, 0);
        assert_eq!(hit.reused_blocks, [0, 1, 2]);
        assert_eq!(base.waveform_hash(), hit.trajectory.waveform_hash());
        let signed = net(-0., false, V)?;
        assert_ne!(old.root_hash(), signed.root_hash());
        assert_eq!(old.diff(&signed).directly_edited_blocks, [0]);
        assert_eq!(
            old.node_hashes(0).unwrap()[0],
            signed.node_hashes(0).unwrap()[0]
        );
        assert_ne!(
            old.node_hashes(0).unwrap()[1],
            signed.node_hashes(0).unwrap()[1]
        );
        let rewire = old.diff(&net(0., false, Node(1))?);
        assert_eq!(rewire.directly_edited_blocks, [1]);
        assert_eq!(rewire.downstream_cone, [1, 2]);
        assert_eq!(rewire.topologically_clean_blocks, [0]);
        Ok(())
    }

    #[test]
    fn weak_reciprocal_port_relaxes_and_reuses_isolated_block() -> Result<()> {
        let net = |r| {
            MerkleNetlist::new(
                vec![driver(2), load(r), load(700.)],
                vec![Port::bidirectional((0, V), (1, V), 5000.)],
            )
        };
        let base = net(1000.)?.cold(DT, 80)?;
        let new = net(1500.)?;
        let run = new.delta(&base, DeltaConfig::default())?;
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert_eq!(run.diff.directly_edited_blocks, [1]);
        assert_eq!(run.diff.downstream_cone, [0, 1]);
        assert_eq!(run.reused_blocks, [2]);
        assert!(run.sweeps.len() > 2);
        assert_eq!(run.sweeps[..3], [vec![1], vec![0], vec![1]]);
        assert!(run.trajectory.certificate().max_port_error_v <= DeltaConfig::default().wf_tol);
        assert!(max_error(&run.trajectory, &new.cold(DT, 80)?) < 1e-6);
        Ok(())
    }

    #[test]
    fn stale_ports_and_interior_samples_cannot_be_certified() -> Result<()> {
        let old = chain(4, 1000., false)?;
        let base = old.cold(DT, 80)?;
        let new = chain(4, 750., false)?;
        // Even permissive settings must wake the last receiver.
        let loose = DeltaConfig {
            boundary_tol: 1.,
            wf_tol: 1.,
            ..Default::default()
        };
        let run = new.delta(&base, loose)?;
        assert_eq!(run.sweeps, [vec![2], vec![3]]);
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert!(max_error(&run.trajectory, &new.cold(DT, 80)?) <= 1e-12);

        // Corrupt only the sign of a cached zero. The joined residual would
        // still pass, so certification must independently check drive bits.
        let mut stale = base.clone();
        let drive = Arc::make_mut(&mut stale.blocks[3].inputs[0]);
        assert_eq!(drive[0], 0.);
        drive[0] = -drive[0];
        let rejected = old.delta(&stale, loose)?;
        assert!(rejected.sweeps.is_empty());
        assert_eq!(rejected.fallback_reason, Some(FallbackReason::Verification));
        assert_eq!(rejected.regime, DeltaRegime::ChaoticFallback1x);
        assert!(rejected.reused_blocks.is_empty());
        assert_eq!(
            rejected.fallback_detail.as_deref(),
            Some("stale delta interface at block 3, input 0")
        );
        assert_eq!(rejected.trajectory.waveform_hash(), base.waveform_hash());

        stale.blocks[3].inputs.clear();
        let rejected = old.delta(&stale, loose)?;
        assert_eq!(
            rejected.fallback_detail.as_deref(),
            Some("incorrect delta trajectory layout")
        );

        // With no edits or outward ports a stale internal state would pass
        // a boundary-only check and an endpoint-only check.
        for k in [0, 37] {
            let mut stale = base.clone();
            Arc::make_mut(&mut stale.blocks[3].rows[0])[k] += 1e-4;
            let run = old.delta(&stale, DeltaConfig::default())?;
            assert!(run.sweeps.is_empty());
            assert_eq!(run.fallback_reason, Some(FallbackReason::Verification));
            assert!(run
                .fallback_detail
                .unwrap()
                .contains(&format!("sample {k},")));
            assert_eq!(run.trajectory.waveform_hash(), base.waveform_hash());
        }
        Ok(())
    }

    #[test]
    fn singular_local_solve_reports_failing_block() -> Result<()> {
        // Only the joined feedback loop determines block 0's voltage.
        let net = |bias| {
            MerkleNetlist::new(
                vec![
                    single(Current(GROUND, V, Source::Dc(bias))),
                    single(Resistor(V, GROUND, 1.)),
                ],
                vec![
                    Port::directed((0, V), (1, V), -1.),
                    Port::directed((1, V), (0, V), 1.),
                ],
            )
        };
        let base = net(0.)?.cold(DT, 4)?;
        let new = net(1.)?;
        let run = new.delta(&base, DeltaConfig::default())?;
        assert_eq!(run.fallback_reason, Some(FallbackReason::BlockSolve));
        let detail = run.fallback_detail.unwrap();
        assert!(detail.starts_with("block 0: "), "{detail}");
        assert_eq!(
            run.trajectory.waveform_hash(),
            new.cold(DT, 4)?.waveform_hash()
        );
        Ok(())
    }

    #[test]
    fn attenuating_chain_wakes_below_boundary_tol() -> Result<()> {
        let net = |r| {
            let pulse = Source::Pwl(vec![(0., 0.), (DT, 1.), (2. * DT, 0.)]);
            let mut blocks = vec![single(Resistor(V, GROUND, 1.)); 5];
            blocks[0] = single(Voltage(V, GROUND, pulse));
            blocks[1] = single(Resistor(V, GROUND, r));
            let ports = (1..5)
                .map(|i| Port::directed((i - 1, V), (i, V), 1e-3))
                .collect();
            MerkleNetlist::new(blocks, ports)
        };
        let base = net(1.)?.cold(DT, 4)?;
        let new = net(1.05)?;
        let cold = new.cold(DT, 4)?;
        let change = |i| discrepancy(base.voltage(i, V).unwrap(), cold.voltage(i, V).unwrap());
        let cfg = DeltaConfig::default();
        assert!(change(2) > cfg.boundary_tol);
        assert!(change(3) > 0. && change(3) <= cfg.boundary_tol);
        assert!(change(4) > 0.);
        let run = new.delta(&base, cfg)?;
        assert_eq!(run.sweeps, [vec![1], vec![2], vec![3], vec![4]]);
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert_eq!(run.fallback_reason, None);
        assert_eq!(run.reused_blocks, [0]);
        assert_eq!(run.block_steps, 4 * 4);
        assert!(max_error(&run.trajectory, &cold) < change(4) * 1e-6);
        Ok(())
    }

    #[test]
    fn solved_high_impedance_receiver_revisits_tiny_changed_drive() -> Result<()> {
        // A -> B moves B by only 5 pV. C first sees the old B in the same
        // sweep. The missing 0.5 pA then costs 0.5 mV across 1 Gohm.
        for (gm_ac, expected_v) in [(1e-6, 0.505e-3), (1e-3, 5.5e-3)] {
            let net = |bias| {
                MerkleNetlist::new(
                    vec![
                        single(Voltage(V, GROUND, Source::Dc(bias))),
                        single(Resistor(V, GROUND, 1.)),
                        single(Resistor(V, GROUND, 1e9)),
                    ],
                    vec![
                        Port::directed((0, V), (1, V), 1e-3),
                        Port::directed((0, V), (2, V), gm_ac),
                        Port::directed((1, V), (2, V), 0.1),
                    ],
                )
            };
            let base = net(0.)?.cold(DT, 4)?;
            let new = net(5e-9)?;
            let run = new.delta(&base, DeltaConfig::default())?;
            for &v in run.trajectory.voltage(2, V).unwrap() {
                assert!(
                    (v - expected_v).abs() <= 1e-12,
                    "gm_ac={gm_ac:e}, C={v:e} V"
                );
            }
            assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
            assert_eq!(run.sweeps, [vec![0], vec![1, 2], vec![2]]);
            assert!(max_error(&run.trajectory, &new.cold(DT, 4)?) <= 1e-12);
        }
        Ok(())
    }

    #[test]
    fn tiny_input_at_high_impedance_cannot_license_exact_reuse() -> Result<()> {
        // Even a 0.5 pA residual (below the KCL limit) represents 0.5 mV here.
        let net = |bias| {
            MerkleNetlist::new(
                vec![
                    single(Voltage(V, GROUND, Source::Dc(bias))),
                    single(Resistor(V, GROUND, 1e9)),
                ],
                vec![Port::directed((0, V), (1, V), 0.1)],
            )
        };
        let base = net(0.)?.cold(DT, 4)?;
        let new = net(5e-12)?;
        let run = new.delta(&base, DeltaConfig::default())?;
        assert_eq!(run.sweeps, [vec![0], vec![1]]);
        assert_eq!(run.fallback_reason, None);
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert!(run.reused_blocks.is_empty());
        assert!((run.trajectory.voltage(1, V).unwrap()[0] - 0.5e-3).abs() <= 1e-12);
        assert_eq!(
            run.trajectory.waveform_hash(),
            new.cold(DT, 4)?.waveform_hash()
        );
        Ok(())
    }

    #[test]
    fn clean_port_stops_front_inside_reachable_cone() -> Result<()> {
        let net = |bias| {
            MerkleNetlist::new(
                vec![
                    Block {
                        nodes: 2,
                        devices: vec![
                            Voltage(V, GROUND, Source::Dc(bias)),
                            Voltage(Node(1), GROUND, Source::Dc(0.3)),
                        ],
                    },
                    load(1000.),
                    load(1000.),
                ],
                vec![link(0, 1), Port::directed((0, Node(1)), (2, V), 1e-3)],
            )
        };
        let base = net(0.2)?.cold(DT, 16)?;
        let new = net(0.4)?;
        let run = new.delta(&base, DeltaConfig::default())?;
        assert_eq!(run.diff.downstream_cone, [0, 1, 2]);
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert_eq!(run.sweeps, [vec![0], vec![1]]);
        assert_eq!(run.reused_blocks, [2]);
        assert!(max_error(&run.trajectory, &new.cold(DT, 16)?) < 1e-6);
        Ok(())
    }

    #[test]
    fn mos_voltage_branch_and_added_block_obey_joined_equations() -> Result<()> {
        let net = |kp, append| {
            let gate = Node(1);
            let rail = Node(2);
            let mut mos = crate::Mos1::new(crate::MosType::Nmos, V, gate, GROUND, GROUND);
            mos.kp = kp;
            let stage = Block {
                nodes: 3,
                devices: vec![
                    Voltage(rail, GROUND, Source::Dc(1.2)),
                    Resistor(rail, V, 1000.),
                    Resistor(gate, GROUND, 1800.),
                    Capacitor(V, GROUND, 0.1e-12),
                    Mos1(Box::new(mos)),
                ],
            };
            let mut blocks = vec![driver(2), stage];
            let mut ports = vec![Port::directed((0, V), (1, gate), 1e-3)];
            if append {
                blocks.push(load(1000.));
                ports.push(link(1, 2));
            }
            MerkleNetlist::new(blocks, ports)
        };
        let base = net(1e-4, false)?.cold(DT, 80)?;
        let new = net(1.2e-4, true)?;
        let run = new.delta(&base, DeltaConfig::default())?;
        assert_eq!(run.diff.directly_edited_blocks, [1, 2]);
        assert_eq!(run.regime, DeltaRegime::SynchronousReuse);
        assert_eq!(run.sweeps, [vec![1, 2], vec![2]]);
        assert!(max_error(&run.trajectory, &new.cold(DT, 80)?) < 1e-6);
        let back = base.net.delta(&run.trajectory, DeltaConfig::default())?;
        assert_eq!(back.sweeps, [vec![1]]);
        assert!(max_error(&back.trajectory, &base) < 1e-6);
        Ok(())
    }
}
