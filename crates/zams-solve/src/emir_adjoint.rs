//! Dynamic supply drop and wire RMS on the accepted transient mesh.
//!
//! The time grid and switching waveforms are fixed. The initial DC solution
//! is differentiated. Monitor step zero is DC, and steps 1..=N are accepted
//! endpoints. Internal TR-BDF2 stages carry derivatives but no quadrature mass.
//!
//! One backward traversal shares the stage factorization across a block of
//! right-hand sides (one per active drop and monitored current). The solve
//! count is O(1) in the number of design parameters. Reading the local R/C/L
//! stamps and writing the gradients still take linear work per output.

use crate::adjoint::{check_adjoint_start, step_linearize, PencilLu};
use crate::linear::{all_finite, parallel, Matrix};
use crate::{error, voltage, Circuit, DenseStep, Method, Node, Result, Simulator, GAMMA, GROUND};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// Physical values in the assembled network, in extraction order. Parallel
/// wires are separate parameters even if their terminals and values coincide.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Parameter {
    /// Metal segment between two potentials, either of which may be ground.
    Wire { p: Node, n: Node, ohms: f64 },
    /// Existing decoupling capacitor, including a non-ground return.
    Decap { p: Node, n: Node, farads: f64 },
    /// MNA branch returned by [crate::CircuitBuilder::inductor] or [Circuit::branch].
    /// Mutual coupling coefficients K are held fixed when changing L.
    Package { branch: Node },
}

#[derive(Clone, Copy, Debug)]
pub struct EmirRequest<'a> {
    /// Fixed reference supply in volts.
    pub vdd: f64,
    pub nodes: &'a [Node],
    pub parameters: &'a [Parameter],
    /// Indices into parameters. Only wire resistors are valid here.
    pub rms_wires: &'a [usize],
    /// Absolute distance from the global maximum in volts.
    pub tie_tol: f64,
    /// Combined wire and decap ranking length for each output. Zero omits rankings.
    pub top_k: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Culprit {
    pub parameter_index: usize,
    /// Signed p dJ/dp. Negate for a fractional width increase at R ∝ 1/width.
    pub fractional_impact: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Gradient {
    /// Signed derivatives per ohm, farad or henry in request order.
    pub derivatives: Vec<f64>,
    /// Wire and decap impacts by decreasing magnitude, then extraction order.
    pub culprits: Vec<Culprit>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Hotspot {
    pub node: Node,
    pub step: usize,
    pub time: f64,
    pub drop_v: f64,
    pub gradient: Gradient,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Peak {
    Unique(Hotspot),
    /// In step order, then monitor order. These gradients generate the
    /// Clarke hull for exact ties. A positive tolerance also admits near ties.
    TieBundle(Vec<Hotspot>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct WireRms {
    pub parameter_index: usize,
    pub rms_a: f64,
    pub gradient: Gradient,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Work {
    pub accepted_steps: usize,
    /// Number of implicit equations on the tape, including the DC solve.
    pub recorded_stages: usize,
    /// Number of stage visits in reverse, independent of the parameter count.
    pub reverse_stages: usize,
    /// Individual right-hand sides solved across all stage visits.
    pub transpose_solves: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct EmirReport {
    /// Maximum signed Vdd - Vnode in volts, even for near ties.
    pub peak_ir_drop: f64,
    pub peak: Peak,
    /// In rms_wires order.
    pub wires: Vec<WireRms>,
    pub work: Work,
}

impl Gradient {
    fn new(derivatives: Vec<f64>, parameters: &[Parameter], top_k: usize) -> Result<Self> {
        if !all_finite(&derivatives) {
            return Err(error("non-finite EM/IR derivative"));
        }
        let mut culprits = Vec::new();
        for (i, &parameter) in parameters.iter().enumerate() {
            let nominal = match parameter {
                Parameter::Wire { ohms, .. } => ohms,
                Parameter::Decap { farads, .. } => farads,
                Parameter::Package { .. } => continue,
            };
            let fractional_impact = nominal * derivatives[i];
            if !fractional_impact.is_finite() {
                return Err(error("non-finite EM/IR fractional impact"));
            }
            culprits.push(Culprit {
                parameter_index: i,
                fractional_impact,
            });
        }
        let rank = |a: &Culprit, b: &Culprit| {
            b.fractional_impact
                .abs()
                .total_cmp(&a.fractional_impact.abs())
                .then(a.parameter_index.cmp(&b.parameter_index))
        };
        if top_k < culprits.len() {
            culprits.select_nth_unstable_by(top_k, rank);
            culprits.truncate(top_k);
        }
        culprits.sort_unstable_by(rank);
        Ok(Self {
            derivatives,
            culprits,
        })
    }
}

type Pair = (Node, Node);

fn difference(x: &[f64], (p, n): Pair) -> f64 {
    voltage(x, p) - voltage(x, n)
}

#[derive(Clone, Copy)]
struct Wire {
    pins: Pair,
    ohms: f64,
    // Like emir::WireTrace, use the direct current for a stiff series link.
    series: Option<Node>,
}

impl Wire {
    fn seed(self, di: f64, rhs: &mut [f64]) {
        if let Some(row) = self.series {
            rhs[row.0] = di;
        } else {
            seed_voltage(self.pins, di / self.ohms, rhs);
        }
    }

    fn current(self, x: &[f64]) -> f64 {
        match self.series {
            Some(row) => x[row.0],
            None => difference(x, self.pins) / self.ohms,
        }
    }
}

fn seed_voltage((p, n): Pair, weight: f64, rhs: &mut [f64]) {
    if p != GROUND {
        rhs[p.0] += weight;
    }
    if n != GROUND {
        rhs[n.0] -= weight;
    }
}

enum Stamp {
    Wire(Wire),
    Decap(Pair),
    Package {
        branch: Node,
        mutual: Vec<(Node, f64)>,
    },
}

fn validate(sim: &Simulator, stop: f64, request: &EmirRequest<'_>) -> Result<()> {
    check_adjoint_start(sim)?;
    if sim.time != 0.
        || !sim.at_initial_dc()
        || !all_finite(&sim.x)
        || !(stop.is_finite() && stop > 0.)
    {
        return Err(error(
            "EM/IR adjoint requires a positive horizon from initial DC",
        ));
    }
    let c = &sim.circuit;
    if sim.config.osdi_workers == 0
        || sim.config.white_noise_seed.is_some()
        || sim.config.tral.is_some()
        || c.tral.is_some()
        || !c.periodic_memoryless()
        || !c.supports_adjoint()
        || c.has_meyer_gates()
        || c.initial_source_jump()
        || c.floating_jump.is_some()
    {
        return Err(error(
            "EM/IR adjoint requires deterministic memoryless stages without jumps",
        ));
    }
    if !request.vdd.is_finite() || !(request.tie_tol.is_finite() && request.tie_tol >= 0.) {
        return Err(error("invalid EM/IR supply or tie tolerance"));
    }
    if request.nodes.is_empty() || request.rms_wires.is_empty() {
        return Err(error("EM/IR requires node and wire monitors"));
    }
    let mut nodes = BTreeSet::new();
    for &node in request.nodes {
        if !potential(c, node) || !nodes.insert(node) {
            return Err(error("invalid or duplicate EM/IR monitor node"));
        }
    }
    let mut wires = BTreeSet::new();
    for &i in request.rms_wires {
        if !matches!(request.parameters.get(i), Some(Parameter::Wire { .. })) || !wires.insert(i) {
            return Err(error("invalid or duplicate RMS wire index"));
        }
    }
    Ok(())
}

fn potential(c: &Circuit, node: Node) -> bool {
    node.0 < c.physical_unknowns() && !c.source_branch(node.0) && !c.is_osdi_flow_unknown(node.0)
}

// Match against individual passive stamps, never the summed Jacobian. In
// particular, consuming a conductance twice requires two parallel segments.
fn bind(c: &Circuit, parameters: &[Parameter], q: &Matrix) -> Result<Vec<Stamp>> {
    let parts = c.passive_linear_decomposition();
    if parts.active.shorts != 0 {
        return Err(error("EM/IR adjoint requires unreduced wire terminals"));
    }
    let mut conductances = BTreeMap::new();
    for (i, j, g) in parts.g_lin {
        if c.source_branch(i) || c.source_branch(j) || (i == j) != (g > 0.) {
            continue;
        }
        // Each off-diagonal cancels its own diagonal when counting shunts.
        *conductances
            .entry((Node(i), GROUND, g.abs().to_bits()))
            .or_insert(0_isize) += if i == j { 1 } else { -1 };
        if i < j {
            *conductances
                .entry((Node(i), Node(j), (-g).to_bits()))
                .or_default() += 1;
        }
    }
    let mut caps = BTreeMap::new();
    for &(p, n, value) in c.fixed_capacitors() {
        *caps
            .entry((p.min(n), p.max(n), value.to_bits()))
            .or_insert(0_isize) += 1;
    }
    let stiff = c.stiff_currents();
    let inductors: BTreeSet<_> = c.inductor_branches().collect();
    // A parallel winding can replace a KVL row by an algebraic flux
    // constraint involving another winding. Even the tree L then changes it.
    if parameters
        .iter()
        .any(|p| matches!(p, Parameter::Package { .. }))
        && inductors.iter().any(|&Node(i)| {
            let l = -q.get(i, i);
            !(l.is_finite() && l > 0.)
        })
    {
        return Err(error("EM/IR requires independent inductor flux equations"));
    }
    let mut seen = BTreeSet::new();
    let pins = |p, n, value: f64| {
        if p == n
            || ![p, n].iter().all(|&v| v == GROUND || potential(c, v))
            || !(value.is_finite() && value > 0.)
        {
            return Err(error("invalid EM/IR terminal pair or passive value"));
        }
        Ok((p.min(n), p.max(n), value.to_bits()))
    };
    let mut stamps = Vec::with_capacity(parameters.len());
    for &parameter in parameters {
        stamps.push(match parameter {
            Parameter::Wire { p, n, ohms } => {
                let (a, b, bits) = pins(p, n, ohms)?;
                let series = stiff
                    .get(&(p, n, bits))
                    .or_else(|| stiff.get(&(n, p, bits)))
                    .copied();
                if let Some(row) = series {
                    if !seen.insert(row) {
                        return Err(error("ambiguous stiff EM/IR wire"));
                    }
                } else {
                    let count = conductances
                        .entry((a, b, ohms.recip().to_bits()))
                        .or_default();
                    *count -= 1;
                    if *count < 0 {
                        return Err(error("EM/IR wire does not match an assembled resistor"));
                    }
                }
                Stamp::Wire(Wire {
                    pins: (p, n),
                    ohms,
                    series,
                })
            }
            Parameter::Decap { p, n, farads } => {
                let count = caps.entry(pins(p, n, farads)?).or_default();
                *count -= 1;
                if *count < 0 {
                    return Err(error("EM/IR decap does not match an assembled capacitor"));
                }
                Stamp::Decap((p, n))
            }
            Parameter::Package { branch } => {
                if !inductors.contains(&branch) || !seen.insert(branch) {
                    return Err(error("invalid or duplicate EM/IR inductor branch"));
                }
                let i = branch.0;
                let l = -q.get(i, i);
                let mut mutual = Vec::new();
                for &(j, v) in q.row(i) {
                    if i != j && v != 0. {
                        if !inductors.contains(&Node(j)) || q.get(j, i) != v {
                            return Err(error("unsupported EM/IR flux coupling"));
                        }
                        // Q_ij = -M and dM/dL_i = M/(2 L_i) at fixed K.
                        mutual.push((Node(j), -0.5 * v / l));
                    }
                }
                Stamp::Package { branch, mutual }
            }
        });
    }
    Ok(stamps)
}

// Stage residual F + flow*F_prev + alpha*(Q - Q_prev)
//                - back*(Q_prev - Q_older). A Gear parent is always an
// accepted endpoint, even if the previous interval used TR-BDF2.
struct Stage {
    time: f64,
    x: Arc<[f64]>,
    step: Option<usize>,
    weight: f64,
    alpha: f64,
    flow: f64,
    back: f64,
    older: usize,
}

fn record(
    dc: Arc<[f64]>,
    stop: f64,
    steps: impl Iterator<Item = Result<DenseStep>>,
) -> Result<Vec<Stage>> {
    let dim = dc.len();
    let mut stages = vec![Stage {
        time: 0.,
        x: dc,
        step: Some(0),
        weight: 0.,
        alpha: 0.,
        flow: 0.,
        back: 0.,
        older: 0,
    }];
    let mut older = 0;
    for (k, step) in steps.enumerate() {
        let left = stages.len() - 1;
        let s = step?;
        let h = s.end - s.start;
        if s.start != stages[left].time
            || s.first != stages[left].x
            || s.last.len() != dim
            || !(h.is_finite() && h > 0.)
            || !all_finite(&s.last)
        {
            return Err(error(
                "EM/IR cannot differentiate a jump or invalid accepted state",
            ));
        }
        let half_weight = 0.5 * (h / stop);
        stages[left].weight += half_weight;
        let (alpha, flow, back, parent) = match s.method {
            Method::BackwardEuler => (1. / h, 0., 0., left),
            Method::Trapezoidal | Method::SpiceTrap => (2. / h, 1., 0., left),
            Method::Gear2 => {
                let prior_h = s.start - stages[older].time;
                if prior_h <= 0. {
                    return Err(error("missing EM/IR Gear history"));
                }
                let (alpha, back) = crate::integrate::gear_coefficients(h, prior_h);
                (alpha, 0., back, older)
            }
            Method::TrBdf2 => {
                let alpha = 2. / (GAMMA * h);
                let w = 1. / (GAMMA * (2. - GAMMA));
                if !all_finite(&s.stage) || s.stage.len() != dim {
                    return Err(error("invalid EM/IR TR-BDF2 stage"));
                }
                stages.push(Stage {
                    time: s.start + GAMMA * h,
                    x: s.stage.into(),
                    step: None,
                    weight: 0.,
                    alpha,
                    flow: 1.,
                    back: 0.,
                    older: left,
                });
                (alpha, 0., alpha * (w - 1.), left)
            }
        };
        if !alpha.is_finite() || !back.is_finite() {
            return Err(error("non-finite EM/IR history coefficient"));
        }
        stages.push(Stage {
            time: s.end,
            x: s.last,
            step: Some(k + 1),
            weight: half_weight,
            alpha,
            flow,
            back,
            older: parent,
        });
        older = left;
    }
    Ok(stages)
}

#[derive(Clone, Copy)]
enum Objective {
    Drop {
        node: Node,
        step: usize,
        time: f64,
        drop_v: f64,
    },
    Rms {
        index: usize,
        wire: Wire,
        rms: f64,
    },
}

fn objectives(
    stages: &[Stage],
    request: &EmirRequest<'_>,
    stamps: &[Stamp],
) -> Result<(f64, Vec<Objective>)> {
    let endpoints = || stages.iter().filter_map(|s| Some((s.step?, s)));
    let drops = || {
        endpoints().flat_map(|(step, s)| {
            request
                .nodes
                .iter()
                .map(move |&node| (step, s.time, node, request.vdd - s.x[node.0]))
        })
    };
    let mut peak = f64::NEG_INFINITY;
    for (_, _, _, drop_v) in drops() {
        if !drop_v.is_finite() {
            return Err(error("non-finite IR drop"));
        }
        peak = peak.max(drop_v);
    }
    let mut objectives = Vec::new();
    for (step, time, node, drop_v) in drops() {
        if peak - drop_v <= request.tie_tol {
            objectives.push(Objective::Drop {
                node,
                step,
                time,
                drop_v,
            });
        }
    }
    for &index in request.rms_wires {
        let Stamp::Wire(wire) = stamps[index] else {
            return Err(error("RMS monitor must select a wire"));
        };
        // Weighted Euclidean norm avoids squaring large or tiny currents.
        let rms = endpoints().fold(0_f64, |norm, (_, s)| {
            norm.hypot(s.weight.sqrt() * wire.current(&s.x))
        });
        if !(rms.is_finite() && rms > 0.) {
            return Err(error("zero or non-finite wire RMS has no regular gradient"));
        }
        objectives.push(Objective::Rms { index, wire, rms });
    }
    Ok((peak, objectives))
}

impl Objective {
    fn seed(self, stage: &Stage, rhs: &mut [f64]) {
        match self {
            Self::Drop { node, step, .. } if stage.step == Some(step) => rhs[node.0] = -1.,
            Self::Rms { wire, rms, .. } if stage.step.is_some() => {
                let di = stage.weight * (wire.current(&stage.x) / rms);
                wire.seed(di, rhs);
            }
            _ => {}
        }
    }
}

// One RHS per scalar output. Delaying the history products until reaching
// their parent lets all RHS use the same unlimited transient Jacobians.
struct Column {
    rhs: Vec<f64>,
    work: Vec<f64>,
    // Weights of F_x, Q_x and a Q_x contribution to the older endpoint.
    history: Vec<[f64; 3]>,
    derivatives: Vec<f64>,
}

impl Column {
    fn new(n: usize, parameters: usize) -> Self {
        Self {
            rhs: vec![0.; n],
            work: vec![0.; n],
            history: vec![[0.; 3]; n],
            derivatives: vec![0.; parameters],
        }
    }

    fn add_history(&mut self, g: &Matrix, q: &Matrix) {
        for (i, &[flow, charge, _]) in self.history.iter().enumerate() {
            if flow != 0. {
                for &(j, v) in g.row(i) {
                    self.rhs[j] += flow * v;
                }
            }
            if charge != 0. {
                for &(j, v) in q.row(i) {
                    self.rhs[j] += charge * v;
                }
            }
        }
    }

    fn propagate(&mut self, stage: &Stage, previous: &Stage) {
        for ([flow, charge, older], &lambda) in self.history.iter_mut().zip(&self.rhs) {
            *flow = -stage.flow * lambda;
            *charge = (stage.alpha + stage.back) * lambda;
            // A Gear contribution can skip both an endpoint and its TR stage.
            // Retain it until the next accepted parent is reached.
            if previous.step.is_some() {
                *charge += std::mem::take(older);
            }
            *older -= stage.back * lambda;
        }
    }

    fn contract(&mut self, stamps: &[Stamp], stage: &Stage, previous: &Stage, older: &Stage) {
        let lambda = &self.rhs;
        // Apply the stencil to voltage/current differences before the large
        // time coefficients multiply them. A constant bias cancels exactly.
        let rate = |pins| {
            let prev = difference(&previous.x, pins);
            stage.alpha * (difference(&stage.x, pins) - prev)
                - stage.back * (prev - difference(&older.x, pins))
        };
        for (d, stamp) in self.derivatives.iter_mut().zip(stamps) {
            // -lambda^T d(residual)/dp at fixed stage biases.
            *d += match *stamp {
                Stamp::Wire(wire) => {
                    let i = wire.current(&stage.x) + stage.flow * wire.current(&previous.x);
                    match wire.series {
                        // Vp - Vn - R I = 0 already includes the self term.
                        Some(row) => lambda[row.0] * i,
                        None => difference(lambda, wire.pins) * i / wire.ohms,
                    }
                }
                Stamp::Decap(pins) => -difference(lambda, pins) * rate(pins),
                Stamp::Package { branch, ref mutual } => {
                    let di = rate((branch, GROUND));
                    let mut partial = lambda[branch.0] * di;
                    for &(other, dm) in mutual {
                        partial +=
                            dm * (lambda[branch.0] * rate((other, GROUND)) + lambda[other.0] * di);
                    }
                    partial
                }
            };
        }
    }
}

fn reverse(
    c: &Circuit,
    initial: &(Matrix, Matrix),
    stages: &[Stage],
    stamps: &[Stamp],
    workers: usize,
    columns: &mut [Column],
    seed: impl Fn(usize, usize, &mut Column) + Sync,
) -> Result<Work> {
    let mut work = Work {
        accepted_steps: stages.iter().filter(|s| s.step.is_some()).count() - 1,
        recorded_stages: stages.len(),
        ..Work::default()
    };

    let fixed = c.is_purely_linear_for_lu_reuse();
    let mut pool = PencilLu::new();
    let mut last_alpha = None;
    for (k, stage) in stages.iter().enumerate().rev() {
        let previous = &stages[k.saturating_sub(1)];
        let sampled;
        let (g, q) = if fixed || k == 0 {
            initial
        } else {
            sampled = c.transient_jacobians(stage.time, &stage.x)?;
            &sampled
        };
        // At entry the history uses transient laws, but the implicit
        // equation is the DC operating point, including fixed IC rows.
        let dc;
        let lu = if k == 0 {
            let (f, q) = c.jacobians(stage.time, &stage.x)?;
            dc = step_linearize(&f, &q, 0., c.dc_clamps())?;
            &dc
        } else if fixed && last_alpha == Some(stage.alpha) {
            pool.last().unwrap()
        } else {
            last_alpha = Some(stage.alpha);
            pool.factor(g, q, stage.alpha)?
        };
        parallel(columns, workers, 1, |j, col| {
            col.rhs.fill(0.);
            seed(j, k, col);
            col.add_history(g, q);
            lu.solve_transpose(&mut col.rhs, &mut col.work);
            if !all_finite(&col.rhs) {
                return Err(error("non-finite EM/IR adjoint"));
            }
            if k == 0 {
                for &node in c.dc_clamps() {
                    col.rhs[node.0] = 0.;
                }
            } else {
                col.propagate(stage, previous);
            }
            col.contract(stamps, stage, previous, &stages[stage.older]);
            Ok(())
        })?;
        work.reverse_stages += 1;
        work.transpose_solves += columns.len();
    }

    Ok(work)
}

/// A scalar objective on an already measured grid. Weights are dJ/dV or
/// dJ/dI in implicit stage order (DC, then TR-BDF2 interiors and endpoints).
/// The current is positive from p to n. A Joule objective can also depend
/// explicitly on the measured wire's resistance at fixed current.
pub enum GridObjective {
    Voltage {
        p: Node,
        n: Node,
        weights: Vec<f64>,
    },
    Current {
        index: usize,
        weights: Vec<f64>,
        direct: f64,
    },
}

/// Differentiate a linear grid on the exact accepted mesh used for EM
/// grading. An empty mesh selects DC. All outputs share one reverse pass.
pub fn grid_gradients(
    c: &Circuit,
    dc: &[f64],
    steps: Vec<DenseStep>,
    parameters: &[Parameter],
    outputs: &[GridObjective],
    workers: usize,
) -> Result<(Vec<Gradient>, Work)> {
    c.check_wire_adjoint()?;
    if workers == 0
        || outputs.is_empty()
        || parameters.is_empty()
        || !c.is_purely_linear_for_lu_reuse()
        || dc.len() != c.physical_unknowns()
        || !all_finite(dc)
        || !c.dc_clamps().is_empty()
        || !steps.is_empty() && c.initial_source_jump()
        || steps
            .iter()
            .any(|s| c.before_source_jump(s.start, s.end).is_some())
    {
        return Err(error(
            "EM/IR grid adjoint requires linear stages from unclamped DC without jumps",
        ));
    }
    let stop = steps.last().map_or(0., |s| s.end);
    let stages = record(dc.into(), stop, steps.into_iter().map(Ok))?;
    let initial = c.transient_jacobians(0., dc)?;
    let stamps = bind(c, parameters, &initial.1)?;
    let mut columns = Vec::with_capacity(outputs.len());
    for output in outputs {
        let mut col = Column::new(dc.len(), stamps.len());
        let weights = match output {
            GridObjective::Voltage { p, n, weights }
                if p != n && [*p, *n].into_iter().all(|v| v == GROUND || potential(c, v)) =>
            {
                weights
            }
            GridObjective::Current {
                index,
                weights,
                direct,
            } if matches!(stamps.get(*index), Some(Stamp::Wire(_))) && direct.is_finite() => {
                col.derivatives[*index] = *direct;
                weights
            }
            _ => return Err(error("invalid EM/IR grid readout")),
        };
        if weights.len() != stages.len() || !all_finite(weights) {
            return Err(error("invalid EM/IR grid weights"));
        }
        columns.push(col);
    }
    let work = reverse(
        c,
        &initial,
        &stages,
        &stamps,
        workers,
        &mut columns,
        |j, k, col| match &outputs[j] {
            GridObjective::Voltage { p, n, weights } => {
                seed_voltage((*p, *n), weights[k], &mut col.rhs)
            }
            GridObjective::Current { index, weights, .. } => {
                if let Stamp::Wire(wire) = stamps[*index] {
                    let di = weights[k];
                    wire.seed(di, &mut col.rhs);
                    if wire.series.is_none() {
                        col.derivatives[*index] -= di * wire.current(&stages[k].x) / wire.ohms;
                    }
                }
            }
        },
    )?;
    let gradients = columns
        .into_iter()
        .map(|col| Gradient::new(col.derivatives, parameters, parameters.len()))
        .collect::<Result<_>>()?;
    Ok((gradients, work))
}

/// Advance a fresh DC-initialized simulator to stop (seconds), then
/// differentiate on that exact trajectory. The simulator's worker count
/// applies to independent objective columns. Smooth nonlinear loads and
/// prescribed switching waveforms are supported. Topology changes, jump
/// projections, stochastic stages and zero RMS fail closed. As with
/// [crate::adjoint::AdjointTape::record], an error during recording can leave time advanced.
pub fn analyze(sim: &mut Simulator, stop: f64, request: &EmirRequest<'_>) -> Result<EmirReport> {
    validate(sim, stop, request)?;
    // Sampling unlimited Jacobians must not disturb the forward Newton
    // workspace, including the caches used if the caller continues the run.
    let c = sim.circuit.worker_without_probes(&[])?;
    let initial = c.transient_jacobians(sim.time, &sim.x)?;
    let stamps = bind(&c, request.parameters, &initial.1)?;
    let circuit = sim.circuit.clone();
    let dc = sim.x.clone();
    let steps = std::iter::from_fn(|| {
        (sim.time < stop).then(|| {
            let (s, _) = sim.step(stop)?;
            if !sim.circuit.same_devices(&circuit)
                || sim.circuit.floating_jump.is_some()
                || sim.circuit.active_spans().is_some()
                || circuit.before_source_jump(s.start, s.end).is_some()
                || s.last != sim.x
            {
                return Err(error(
                    "EM/IR cannot differentiate a jump or invalid accepted state",
                ));
            }
            Ok(s)
        })
    });
    let stages = record(dc, stop, steps)?;
    let (peak_ir_drop, objectives) = objectives(&stages, request, &stamps)?;
    let mut columns: Vec<_> = objectives
        .iter()
        .map(|&obj| {
            let mut col = Column::new(sim.x.len(), stamps.len());
            if let Objective::Rms { index, wire, rms } = obj {
                if wire.series.is_none() {
                    // The explicit current term integrates to -RMS/R.
                    col.derivatives[index] = -rms / wire.ohms;
                }
            }
            col
        })
        .collect();
    let work = reverse(
        &c,
        &initial,
        &stages,
        &stamps,
        sim.config.osdi_workers,
        &mut columns,
        |j, k, col| objectives[j].seed(&stages[k], &mut col.rhs),
    )?;

    let mut active = Vec::new();
    let mut wires = Vec::new();
    for (obj, col) in objectives.into_iter().zip(columns) {
        let gradient = Gradient::new(col.derivatives, request.parameters, request.top_k)?;
        match obj {
            Objective::Drop {
                node,
                step,
                time,
                drop_v,
            } => {
                active.push(Hotspot {
                    node,
                    step,
                    time,
                    drop_v,
                    gradient,
                });
            }
            Objective::Rms { index, rms, .. } => {
                wires.push(WireRms {
                    parameter_index: index,
                    rms_a: rms,
                    gradient,
                });
            }
        }
    }
    let peak = if active.len() == 1 {
        Peak::Unique(active.pop().unwrap())
    } else {
        Peak::TieBundle(active)
    };
    Ok(EmirReport {
        peak_ir_drop,
        peak,
        wires,
        work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adjoint::{AdjointTape, TransientParameter};
    use crate::{parse_netlist, CircuitBuilder, Config, Source};

    const DT: f64 = 1. / (1_u64 << 36) as f64;
    const STOP: f64 = 96.5 * DT;
    const AXES: usize = 24 + 16 + 2;

    fn config(method: Method, osdi_workers: usize) -> Config {
        Config {
            method,
            osdi_workers,
            adaptive: false,
            initial_step: DT,
            max_step: DT,
            atol: 1e-14,
            rtol: 1e-12,
            ..Config::default()
        }
    }

    fn nominal() -> [f64; AXES] {
        std::array::from_fn(|i| match i {
            0..24 => 0.48 + 0.061 * ((i * 7) % 13) as f64,
            24..40 => (24. + 3.7 * ((i * 11) % 17) as f64) * 1e-12,
            40 => 1.3e-10,
            _ => 2.1e-10,
        })
    }

    // Two coupled package feeds, all 24 Manhattan edges and 16 grounded
    // decaps. Offset switching edges force unequal accepted step lengths.
    fn grid(
        values: &[f64; AXES],
        workers: usize,
    ) -> Result<(Simulator, [Node; 16], Vec<Parameter>)> {
        let mut b = CircuitBuilder::new();
        let supply = b.node("supply");
        b.voltage(supply, GROUND, Source::Dc(1.));
        let nodes = std::array::from_fn(|i| b.node(&format!("v{i}")));
        let mut params = Vec::new();
        for i in 0..16 {
            for j in [i + 1, i + 4] {
                if j >= 16 || (j == i + 1 && j % 4 == 0) {
                    continue;
                }
                let (p, n, ohms) = (nodes[i], nodes[j], values[params.len()]);
                b.resistor(p, n, ohms);
                params.push(Parameter::Wire { p, n, ohms });
            }
        }
        for (i, &p) in nodes.iter().enumerate() {
            let farads = values[24 + i];
            b.capacitor(p, GROUND, farads);
            params.push(Parameter::Decap {
                p,
                n: GROUND,
                farads,
            });
            b.current(p, GROUND, Source::Dc(0.0007 * (1 + i % 5) as f64));
        }
        let a = b.inductor(supply, nodes[0], values[40]);
        let z = b.inductor(supply, nodes[3], values[41]);
        b.mutual_inductance("kfeeds", (a, z), (values[40], values[41]), 0.23);
        params.extend([a, z].map(|branch| Parameter::Package { branch }));
        for (i, shift, load) in [(15, 0., 0.049), (12, 4.5, 0.021), (6, 8.25, 0.028)] {
            b.current(
                nodes[i],
                GROUND,
                Source::Pwl(vec![
                    (0., 0.),
                    ((5. + shift) * DT, 0.),
                    ((12.25 + shift) * DT, load),
                    ((32. + shift) * DT, load),
                    ((42. + shift) * DT, 0.),
                    ((63. + shift) * DT, 0.),
                    ((77. + shift) * DT, 0.4 * load),
                ]),
            );
        }
        b.diode(nodes[14], GROUND, 1e-8, 0.075);
        let c = b.build()?;
        assert!(c.traits().nonlinear());
        let sim = Simulator::new(c, config(Method::TrBdf2, workers), vec![], true)?;
        Ok((sim, nodes, params))
    }

    struct Observation {
        location: (Node, usize),
        peak: f64,
        rms: f64,
        times: Vec<u64>,
    }

    // Independent forward-only oracle. Integrate the two squared endpoint
    // currents of each interval directly, with the perturbed physical R.
    fn observe(sim: &mut Simulator, nodes: &[Node], ohms: f64) -> Result<Observation> {
        let mut obs = Observation {
            location: (GROUND, 0),
            peak: f64::NEG_INFINITY,
            rms: 0.,
            times: vec![],
        };
        let mut integral = 0.;
        loop {
            let current = (sim.voltage(nodes[0]) - sim.voltage(nodes[1])) / ohms;
            for &node in nodes {
                let drop_v = 1. - sim.voltage(node);
                if drop_v > obs.peak {
                    obs.peak = drop_v;
                    obs.location = (node, obs.times.len());
                }
            }
            obs.times.push(sim.time.to_bits());
            if sim.time == STOP {
                break;
            }
            let start = sim.time;
            sim.step(STOP)?;
            let next = (sim.voltage(nodes[0]) - sim.voltage(nodes[1])) / ohms;
            let h = sim.time - start;
            integral += 0.5 * h * (current * current + next * next);
        }
        obs.rms = (integral / STOP).sqrt();
        Ok(obs)
    }

    fn state_bits(sim: &Simulator) -> (u64, Vec<u64>) {
        (
            sim.trajectory_digest().unwrap(),
            sim.x.iter().map(|x| x.to_bits()).collect(),
        )
    }

    #[test]
    fn coupled_grid_peak_and_rms_two_step_central_fd() -> Result<()> {
        let values = nominal();
        let (mut sim, nodes, params) = grid(&values, 1)?;
        let request = EmirRequest {
            vdd: 1.,
            nodes: &nodes,
            parameters: &params,
            rms_wires: &[0],
            tie_tol: 0.,
            top_k: 5,
        };
        let report = analyze(&mut sim, STOP, &request)?;
        let Peak::Unique(hot) = &report.peak else {
            panic!("expected isolated peak")
        };
        let rms = &report.wires[0];
        let (mut plain, _, _) = grid(&values, 1)?;
        let reference = observe(&mut plain, &nodes, values[0])?;
        assert_eq!(state_bits(&sim), state_bits(&plain));
        assert_eq!(hot.drop_v, reference.peak);
        assert_eq!(report.peak_ir_drop, reference.peak);
        assert_eq!((hot.node, hot.step), reference.location);
        assert!(hot.step > 0 && hot.time < STOP);
        assert_eq!(hot.time.to_bits(), reference.times[hot.step]);
        assert!((rms.rms_a / reference.rms - 1.).abs() < 2e-14);
        for gradient in [&hot.gradient, &rms.gradient] {
            assert_eq!(gradient.derivatives.len(), AXES);
            let mut ranked: Vec<_> = (0..40)
                .map(|i| Culprit {
                    parameter_index: i,
                    fractional_impact: values[i] * gradient.derivatives[i],
                })
                .collect();
            ranked.sort_by(|a, b| {
                b.fractional_impact
                    .abs()
                    .total_cmp(&a.fractional_impact.abs())
            });
            assert_eq!(gradient.culprits, ranked[..request.top_k]);
        }
        let (mut threaded, _, _) = grid(&values, 4)?;
        assert_eq!(analyze(&mut threaded, STOP, &request)?, report);
        assert_eq!(state_bits(&threaded), state_bits(&plain));
        let work = report.work;
        assert_eq!(work.accepted_steps + 1, reference.times.len());
        assert_eq!(work.recorded_stages, 2 * work.accepted_steps + 1);
        assert_eq!(work.reverse_stages, work.recorded_stages);
        assert_eq!(work.transpose_solves, 2 * work.reverse_stages);
        let (mut small, _, _) = grid(&values, 1)?;
        let one = analyze(
            &mut small,
            STOP,
            &EmirRequest {
                parameters: &params[..1],
                ..request
            },
        )?;
        assert_eq!(one.work, work);
        assert_eq!(
            one.wires[0].gradient.derivatives[0],
            rms.gradient.derivatives[0]
        );

        let mut runs = 0;
        for rel in [4e-4, 2e-4] {
            let mut worst = [0_f64; 2];
            for i in 0..AXES {
                let mut sample = |scale| -> Result<_> {
                    let mut point = values;
                    point[i] *= scale;
                    let (mut sim, nodes, _) = grid(&point, 1)?;
                    let obs = observe(&mut sim, &nodes, point[0])?;
                    assert_eq!(obs.times, reference.times);
                    assert_eq!(obs.location, reference.location);
                    runs += 1;
                    Ok((point[i], [obs.peak, obs.rms]))
                };
                let (lo, minus) = sample(1. - rel)?;
                let (hi, plus) = sample(1. + rel)?;
                for (j, gradient) in [&hot.gradient, &rms.gradient].iter().enumerate() {
                    let fd = (plus[j] - minus[j]) / (hi - lo);
                    let adj = gradient.derivatives[i];
                    let error = ((adj - fd) / fd).abs();
                    assert!(error <= 1e-6,
                        "axis {i}, output {j}, h={rel:e}: adj={adj:e}, fd={fd:e}, relative error={error:e}");
                    worst[j] = worst[j].max(error);
                }
            }
            println!(
                "{AXES} R/C/L parameters, h={rel:e}, max relative error peak={:e} RMS={:e}",
                worst[0], worst[1]
            );
        }
        assert_eq!(runs, 4 * AXES);
        println!("one reverse sweep {work:?}, {runs} perturbed forward runs");
        Ok(())
    }

    #[test]
    fn parallel_wires_explicit_self_term_and_time_ties() -> Result<()> {
        let c = parse_netlist("Vs pad 0 1\nRa pad a 2\nRb pad a 2\nIload a 0 0.125")?;
        let p = c.node("pad").unwrap();
        let n = c.node("a").unwrap();
        let mut sim = Simulator::new(c, config(Method::BackwardEuler, 1), vec![], true)?;
        let request = EmirRequest {
            vdd: 1.,
            nodes: &[n],
            parameters: &[Parameter::Wire { p, n, ohms: 2. }; 2],
            rms_wires: &[0, 1],
            tie_tol: 0.,
            top_k: 1,
        };
        let report = analyze(&mut sim, 2. * DT, &request)?;
        let Peak::TieBundle(hotspots) = report.peak else {
            panic!("a constant drop must tie at every endpoint");
        };
        assert_eq!(hotspots.len(), report.work.accepted_steps + 1);
        for (step, hotspot) in hotspots.iter().enumerate() {
            assert_eq!(hotspot.step, step);
            assert_eq!(hotspot.drop_v, 0.125);
            assert_eq!(hotspot.gradient.derivatives, [0.03125; 2]);
            assert_eq!(
                hotspot.gradient.culprits,
                [Culprit {
                    parameter_index: 0,
                    fractional_impact: 0.0625,
                }]
            );
        }
        // The implicit voltage term is identical for the two resistors.
        // Only the measured one's explicit term changes the sign.
        for wire in report.wires {
            assert!((wire.rms_a - 0.0625).abs() < 1e-15);
            for (i, &d) in wire.gradient.derivatives.iter().enumerate() {
                let expected = if i == wire.parameter_index {
                    -0.015625
                } else {
                    0.015625
                };
                assert!((d - expected).abs() < 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn stiff_wire_uses_kvl_current_without_double_counting() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let (p, n) = (b.node("pad"), b.node("load"));
        b.voltage(p, GROUND, Source::Dc(1.));
        b.probe_stiff_links();
        let ohms = 2_f64.powi(-22);
        b.resistor(p, n, ohms);
        b.current(
            n,
            GROUND,
            Source::Pwl(vec![(0., 0.125), (DT, 0.25), (2. * DT, 0.0625)]),
        );
        let mut sim = Simulator::new(b.build()?, config(Method::BackwardEuler, 1), vec![], true)?;
        assert_eq!(sim.circuit.stiff_currents().len(), 1);
        let request = EmirRequest {
            vdd: 1.,
            nodes: &[n],
            parameters: &[Parameter::Wire { p, n, ohms }],
            rms_wires: &[0],
            tie_tol: 0.,
            top_k: 0,
        };
        let report = analyze(&mut sim, 2. * DT, &request)?;
        let Peak::Unique(hot) = report.peak else {
            panic!("expected a single peak")
        };
        assert_eq!(hot.step, 1);
        assert_eq!(hot.gradient.derivatives, [0.25]);
        assert!(hot.gradient.culprits.is_empty());
        assert_eq!(report.wires[0].gradient.derivatives, [0.]);
        Ok(())
    }

    fn mirror() -> Result<(Circuit, [Node; 2], [Parameter; 8])> {
        let c = parse_netlist(
            "Vdd pad 0 1
             La pad u 2e-10
             Lb pad v 2e-10
             Ra u a 0.8
             Rb v b 0.8
             Rt u v 1.2
             Rx a b 1.2
             Ca a 0 8e-11
             Cb b 0 8e-11
             Ia a 0 PWL(0 0.003 1e-10 0.003 2e-10 0.04 5e-10 0.04 6e-10 0.003)
             Ib b 0 PWL(0 0.003 1e-10 0.003 2e-10 0.04 5e-10 0.04 6e-10 0.003)",
        )?;
        let [a, b, u, v] = ["a", "b", "u", "v"].map(|s| c.node(s).unwrap());
        let params = [
            Parameter::Wire {
                p: u,
                n: a,
                ohms: 0.8,
            },
            Parameter::Wire {
                p: v,
                n: b,
                ohms: 0.8,
            },
            Parameter::Wire {
                p: u,
                n: v,
                ohms: 1.2,
            },
            Parameter::Wire {
                p: a,
                n: b,
                ohms: 1.2,
            },
            Parameter::Decap {
                p: a,
                n: GROUND,
                farads: 8e-11,
            },
            Parameter::Decap {
                p: b,
                n: GROUND,
                farads: 8e-11,
            },
            Parameter::Package {
                branch: c.branch("la").unwrap(),
            },
            Parameter::Package {
                branch: c.branch("lb").unwrap(),
            },
        ];
        Ok((c, [a, b], params))
    }

    fn gradient_bits(gradient: &Gradient) -> Vec<u64> {
        gradient
            .derivatives
            .iter()
            .map(|x| x.to_bits())
            .chain(
                gradient
                    .culprits
                    .iter()
                    .flat_map(|c| [c.parameter_index as u64, c.fractional_impact.to_bits()]),
            )
            .collect()
    }

    #[test]
    fn mirror_clarke_bundle_d1_and_guards() -> Result<()> {
        let (c, nodes, parameters) = mirror()?;
        let request = EmirRequest {
            vdd: 1.,
            nodes: &nodes,
            parameters: &parameters,
            rms_wires: &[0, 1],
            tie_tol: 1e-12,
            top_k: 3,
        };
        let axes = ["ra", "rb", "rt", "rx", "ca", "cb", "la", "lb"]
            .map(|s| TransientParameter::Primitive(s.into()));
        for method in [
            Method::Trapezoidal,
            Method::TrBdf2,
            Method::Gear2,
            Method::SpiceTrap,
            Method::BackwardEuler,
        ] {
            let new_sim =
                |workers| Simulator::new(c.clone(), config(method, workers), vec![], true);
            let mut plain = new_sim(1)?;
            while plain.time < STOP {
                plain.step(STOP)?;
            }
            let run = |workers| -> Result<_> {
                let mut sim = new_sim(workers)?;
                let result = analyze(&mut sim, STOP, &request)?;
                assert_eq!(state_bits(&sim), state_bits(&plain));
                Ok(result)
            };
            let single = run(1)?;
            let multi = run(4)?;
            assert_eq!(single, multi);
            assert_eq!(single.peak_ir_drop.to_bits(), multi.peak_ir_drop.to_bits());
            let (Peak::TieBundle(a), Peak::TieBundle(b)) = (&single.peak, &multi.peak) else {
                panic!("missing tie on {method:?}");
            };
            assert_eq!(a.len(), 2);
            assert_eq!([a[0].node, a[1].node], nodes);
            assert_eq!(a[0].step, a[1].step);
            assert_eq!(single.wires.len(), 2);
            assert_eq!(
                single.work.transpose_solves,
                4 * single.work.recorded_stages
            );
            let mut baseline = new_sim(1)?;
            let tape = AdjointTape::record(&mut baseline, STOP)?;
            for (hot, other) in a.iter().zip(b) {
                assert_eq!(hot.time.to_bits(), other.time.to_bits());
                assert_eq!(hot.drop_v.to_bits(), other.drop_v.to_bits());
                assert_eq!(gradient_bits(&hot.gradient), gradient_bits(&other.gradient));
                assert_eq!(hot.gradient.culprits.len(), 3);
                let (_, reference) = tape.objective_gradient(
                    crate::adjoint::TransientObjective::Sample {
                        node: hot.node,
                        time: hot.time,
                    },
                    &axes,
                    1,
                )?;
                for (d, expected) in hot.gradient.derivatives.iter().zip(reference) {
                    assert!(
                        ((d + expected.derivative) * expected.nominal).abs() < 1e-11,
                        "{method:?} d={d} expected {expected:?}"
                    );
                }
            }
            assert!((a[0].gradient.derivatives[0] - a[1].gradient.derivatives[0]).abs() > 1e-5);
            for (wire, other) in single.wires.iter().zip(&multi.wires) {
                assert_eq!(wire.rms_a.to_bits(), other.rms_a.to_bits());
                assert_eq!(
                    gradient_bits(&wire.gradient),
                    gradient_bits(&other.gradient)
                );
            }
        }

        let mut sim = Simulator::new(c, config(Method::TrBdf2, 1), vec![], true)?;
        for invalid in [
            EmirRequest {
                nodes: &[],
                ..request
            },
            EmirRequest {
                nodes: &[GROUND],
                ..request
            },
            EmirRequest {
                rms_wires: &[],
                ..request
            },
            EmirRequest {
                rms_wires: &[4],
                ..request
            },
            EmirRequest {
                rms_wires: &[usize::MAX],
                ..request
            },
            EmirRequest {
                tie_tol: f64::NAN,
                ..request
            },
            EmirRequest {
                tie_tol: -1.,
                ..request
            },
        ] {
            assert!(analyze(&mut sim, STOP, &invalid).is_err());
        }
        assert!(analyze(&mut sim, 0., &request).is_err());
        sim.config.white_noise_seed = Some(42);
        assert!(analyze(&mut sim, STOP, &request).is_err());
        assert_eq!(sim.time, 0.);
        println!(
            "mirror bundle agrees with scalar adjoints on five methods, 1T == 4T, forward 0 ULP"
        );
        Ok(())
    }
}
