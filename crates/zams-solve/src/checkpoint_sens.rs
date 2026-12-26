//! Accepted-grid scalar adjoints for smooth cx/ax transients.
//!
//! Adaptive runs contract all requested columns in one reverse sweep.
//! The tape retains scalar grid metadata, periodic checkpoints and a window
//! of at most B steps. After B windows, binomial replay refills free slots.
//! For fixed grids [CheckpointSchedule::new] preserves the original
//! accumulation order for bitwise compatibility with AdjointTape. A binomial
//! reverse sweep saves adjoint boundaries, then a chronological sweep
//! contracts stamps in exactly the full tape's addition order. Larger
//! intervals regenerate groups of boundaries with the same snapshot slots.
//! Only one stage factorization is live.

use super::sens::{diode_partials, Device};
use super::{Source, GROUND};
use crate::adjoint::{
    step_linearize, Measurement, Midpoint, PencilLu, ScopedParam, TransientParameter,
};
pub use crate::adjoint::{CrossingDirection, TransientObjective};
use crate::{
    error, voltage, Circuit, DcMismatchDerivative, DenseStep, DeviceEval, EvalPoint, LocalStamp,
    Method, Mos1, MosType, Node, ReducedPreset, Result, SimSnapshot, Simulator, GAMMA,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::{mem::size_of, ops::Range, sync::Arc};
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};
use zams_osdi::{OsdiError, ParamScope};

/// Griewank's binomial schedule over replay windows. The entry snapshot
/// counts towards the budget. For N accepted steps, aim for B >= ceil(sqrt(N))
/// so B checkpoints can cover all B-step windows without nested replay.
/// One slot works, but requires quadratic work
/// even for a single reverse sweep. For a known grid of W > B windows
/// and B slots, the reverse sweep replays t W - C(B+t,t-1) full windows,
/// with t the smallest integer satisfying C(B+t,B) >= W. Chronological
/// contraction adds a forward pass and, for W > 2B, boundary regeneration.
#[derive(Clone, Copy, Debug)]
pub struct CheckpointSchedule {
    max_checkpoints: usize,
    single_pass: bool,
}

// beta(s,t) = C(s+t,s). Stop as soon as any representable horizon fits.
fn beta(s: usize, t: usize) -> usize {
    let mut value = 1u128;
    for i in 1..=s.min(t) {
        value = value.saturating_mul(s.max(t) as u128 + i as u128) / i as u128;
        if value >= usize::MAX as u128 {
            return usize::MAX;
        }
    }
    value as usize
}

// Left subtree reuses the slot, right subtree consumes one. For an
// incomplete binomial tree fill the left to beta(s,t-1), leaving at least
// beta(s-1,t-1) for the right. This minimizes k + P(k,s) + P(n-k,s-1).
fn split(n: usize, s: usize) -> usize {
    debug_assert!(n > 1 && s > 1);
    if n <= s.saturating_add(1) {
        return 1;
    }
    // Most trees need only the second level. Avoid a horizon-wide
    // search (and repeated saturated binomial products) in that case.
    if n <= beta(s, 2) {
        return (s + 1).min(n - s);
    }
    let (mut lo, mut hi) = (2, n - 1);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if beta(s, mid) < n {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    beta(s, lo).min(n - beta(s - 1, lo))
}

// Rightmost path in the tree. A restored prefix generates a new path in
// the freed slots. No per-step action list or recursive call stack.
fn next_mark(start: usize, end: usize, width: usize, slots: usize) -> usize {
    let windows = (end - start).div_ceil(width);
    if windows <= 1 || slots <= 1 {
        end
    } else {
        start + split(windows, slots) * width
    }
}

impl CheckpointSchedule {
    pub fn new(max_checkpoints: usize) -> Result<Self> {
        if max_checkpoints == 0 {
            return Err(error("at least one checkpoint is required"));
        }
        Ok(Self {
            max_checkpoints,
            single_pass: false,
        })
    }

    /// Contract in reverse order even for fixed-step simulations. Adaptive
    /// runs always use this algorithm, including every-step recordings.
    pub fn single_sweep(max_checkpoints: usize) -> Result<Self> {
        Ok(Self {
            single_pass: true,
            ..Self::new(max_checkpoints)?
        })
    }

    pub fn max_checkpoints(self) -> usize {
        self.max_checkpoints
    }

    fn forward(
        self,
        sim: &mut Simulator,
        stop: f64,
        objective: &mut Measurement,
    ) -> Result<Forward> {
        let circuit = sim.circuit.clone();
        let budget = self.max_checkpoints;
        // A breakpoint, shortened step or retry can invalidate this hint.
        // Always schedule replay against the actual accepted count.
        let h = sim.config.initial_step.min(sim.config.max_step);
        let hint = (((stop - sim.time) / h).ceil() as usize).max(1);
        let width = if self.single_pass {
            budget
        } else {
            hint.div_ceil(budget).clamp(1, budget)
        };
        let mut marks: Vec<Mark> = Vec::new();
        let mut peak = 0;
        let mut frames = Vec::new();
        let mut grid = Vec::new();
        let mut prior = [None; 2];
        let mut next = 0;
        while sim.time < stop {
            let index = grid.len();
            if self.single_pass && index == budget {
                marks.truncate(1);
            } else if index == budget {
                // The full tape no longer fits. Keep only the planned path.
                let mut slots = budget;
                marks.retain(|m| {
                    if m.index != next || m.index >= hint {
                        return false;
                    }
                    next = next_mark(m.index, hint, width, slots);
                    slots -= 1;
                    true
                });
            }
            let periodic = if self.single_pass {
                index.is_multiple_of(budget)
            } else {
                index == next && index < hint
            };
            if index < budget || (periodic && marks.len() < budget) {
                marks.push(Mark {
                    index,
                    state: sim.snapshot()?,
                    prior,
                });
                peak = peak.max(marks.len());
                if index >= budget && !self.single_pass {
                    next = next_mark(index, hint, width, budget - marks.len() + 1);
                }
            }
            // Retire the previous window before constructing any new frame.
            if index.is_multiple_of(budget) {
                frames.clear();
            }
            let (frame, record) = Frame::advance(sim, stop, &mut prior)?;
            grid.push(record);
            objective.observe_step(sim, &frame.step, frame.previous.as_ref().map(|p| p.0))?;
            // Keep the final window for a binomial sweep, even if a
            // source breakpoint changes the predicted last step.
            frames.push(frame);
            if !circuit.same_devices(&sim.circuit) {
                return Err(error("switch jump inside checkpointed adjoint interval"));
            }
        }
        let index = grid.len();
        if self.single_pass && index.div_ceil(budget) > budget {
            // Periodic marks cover only a prefix. Reclaim their slots for
            // binomial splits over the actual horizon.
            marks.truncate(1);
        } else if index > budget && !self.single_pass {
            let actual_width = index.div_ceil(budget).min(budget);
            // A partial last window has the same tree as a full one.
            if width != actual_width || index.div_ceil(width) != hint.div_ceil(width) {
                marks.truncate(1);
            }
            if index.div_ceil(budget) <= budget {
                // All window starts fit. Replay each exactly once in
                // each direction, as in the original two-pass schedule.
                frames.clear();
            }
        }
        Ok(Forward {
            grid,
            peak,
            marks,
            frames,
            prior,
        })
    }
}

struct Forward {
    grid: Vec<AcceptedStep>,
    peak: usize,
    marks: Vec<Mark>,
    frames: Vec<Frame>,
    prior: [Option<f64>; 2],
}

struct Mark {
    index: usize,
    state: Arc<SimSnapshot>,
    // The two previous accepted times seed even Gear's older parent
    // before the first history term is added, including across restores.
    prior: [Option<f64>; 2],
}

/// Scalar replay metadata. No state vectors or numeric factors are stored here.
#[derive(Debug)]
pub struct AcceptedStep {
    pub start: f64,
    pub end: f64,
    pub dt: f64,
    pub method: Method,
    pub order: u8,
    pub breakpoint: bool,
    pub events: Vec<crate::Crossing>,
    digest: u64,
}

impl AcceptedStep {
    fn verify(&self, other: &Self) -> Result<()> {
        if self.start != other.start
            || self.end != other.end
            || self.method != other.method
            || self.breakpoint != other.breakpoint
            || self.digest != other.digest
            || self.events.len() != other.events.len()
            || self.events.iter().zip(&other.events).any(|(a, b)| {
                (a.time.to_bits(), a.part, a.slot, a.driver, a.value)
                    != (b.time.to_bits(), b.part, b.slot, b.driver, b.value)
            })
        {
            return Err(error(format!(
                "checkpoint replay diverged at t={}",
                self.end
            )));
        }
        Ok(())
    }
}

/// Scalar result and high-water marks for this invocation.
#[derive(Debug)]
pub struct CheckpointSensitivity {
    /// Objective value in volts, volt-seconds (integral) or seconds (crossing).
    pub voltage: f64,
    /// Nominal values and signed objective derivatives in request order.
    pub gradients: Vec<DcMismatchDerivative>,
    pub forward_steps: usize,
    configured_method: Method,
    adaptive: bool,
    /// Chronological schedule, including any method changes on retries.
    pub grid: Vec<AcceptedStep>,
    /// Implicit transient stages visited by the backward sweep.
    pub reverse_stages: usize,
    pub replayed_steps: usize,
    pub peak_checkpoints: usize,
    /// Maximum steps retained in a single forward or replay window.
    pub peak_buffered_steps: usize,
    /// Maximum steps buffered during replay alone. Zero for a full tape.
    pub peak_replay_window: usize,
    /// Upper bound on the logical payload of the buffered steps and stage
    /// weights. Shared state vectors are counted separately for each use.
    pub window_bytes: usize,
    /// Peak logical bytes for snapshot headers and their x, q, qdot vectors.
    /// Counts shared vectors in full. Excludes device-private data, controller
    /// history, allocator overhead and temporary linear solver workspaces.
    pub checkpoint_bytes: usize,
    /// Maximum number of stored adjoint boundaries, including nested splits.
    /// Each stores two right-hand sides and two pairs of F/Q weights per row.
    pub peak_boundaries: usize,
    /// Peak logical payload of the saved adjoint boundary vectors in bytes.
    pub boundary_bytes: usize,
}

impl CheckpointSensitivity {
    /// Evaluate a perturbed circuit on the recorded mesh without adaptive
    /// decisions. Consumes the simulator because this is an objective-only
    /// replay, without controller, probe or guard updates.
    pub fn replay_objective(
        &self,
        mut sim: Simulator,
        objective: TransientObjective,
    ) -> Result<f64> {
        let stop = self
            .grid
            .last()
            .ok_or_else(|| error("empty frozen grid"))?
            .end;
        let mut measurement = Measurement::new(objective, sim.time, stop, sim.x.len())?;
        if sim.config.method != self.configured_method || sim.config.adaptive != self.adaptive {
            return Err(error("incompatible frozen-grid integration configuration"));
        }
        sim.circuit.check_checkpointed_adjoint()?;
        sim.prepare_adjoint_replay()?;
        for record in &self.grid {
            if sim.time != record.start
                || record.end <= record.start
                || record.dt != record.end - record.start
                || record.breakpoint != sim.circuit.is_corner(record.end)
            {
                return Err(error("incompatible frozen grid or source breakpoint"));
            }
            let prior = sim.previous_charge_sample().map(|s| s.time);
            let step = sim.frozen_adjoint_step(record.end, record.method)?;
            measurement.observe_step(&sim, &step, prior)?;
        }
        measurement.value()
    }

    /// Measured scalar in the units of [TransientObjective].
    pub fn value(&self) -> f64 {
        self.voltage
    }
}

#[derive(Clone, Default)]
struct Pullback {
    rhs: Vec<f64>,
    weights: Vec<(f64, f64)>,
}

type Jacobians = (crate::linear::Matrix, crate::linear::Matrix);

// Reuse symbolic analysis for every topology. Numeric reuse is valid only
// when both Jacobians are constant and the integration coefficient matches
// exactly (in particular, the two stages of one passive TR-BDF2 step).
struct StageSolver {
    pool: PencilLu,
    constant: Option<Arc<Jacobians>>,
    last_alpha: Option<f64>,
    // Adjacent frames in a window share the very same accepted endpoint.
    left: Option<(f64, Arc<[f64]>, Arc<Jacobians>)>,
    work: Vec<f64>,
}
impl StageSolver {
    fn new(sim: &Simulator) -> Result<Self> {
        let c = &sim.circuit;
        Ok(Self {
            pool: PencilLu::new(),
            constant: c
                .core
                .passive_rlc
                .then(|| c.transient_jacobians(sim.time, &sim.x))
                .transpose()?
                .map(Arc::new),
            last_alpha: None,
            left: None,
            work: vec![0.; sim.x.len()],
        })
    }

    fn solve(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        alpha: f64,
        rhs: &mut [f64],
        assembled: Option<&Jacobians>,
    ) -> Result<()> {
        if !alpha.is_finite() || rhs.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite checkpointed adjoint RHS or coefficient"));
        }
        let lu = if let Some((f, q)) = self.constant.as_deref() {
            if self.last_alpha == Some(alpha) {
                self.pool
                    .last()
                    .expect("a matching coefficient has a factorization")
            } else {
                let lu = self.pool.factor(f, q, alpha)?;
                self.last_alpha = Some(alpha);
                lu
            }
        } else if let Some((f, q)) = assembled {
            self.pool.factor(f, q, alpha)?
        } else {
            let (f, q) = circuit.transient_jacobians(t, x)?;
            self.pool.factor(&f, &q, alpha)?
        };
        lu.solve_transpose(rhs, &mut self.work);
        Ok(())
    }
}

impl Pullback {
    fn zero(n: usize) -> Self {
        Self {
            rhs: vec![0.; n],
            weights: vec![(0., 0.); n],
        }
    }

    // Keep the operation order of AdjointTape::reverse and ::derivatives.
    fn solve(
        &mut self,
        solver: &mut StageSolver,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        alpha: f64,
        assembled: Option<&Jacobians>,
    ) -> Result<()> {
        debug_assert_eq!(self.rhs.len(), self.weights.len());
        solver.solve(circuit, t, x, alpha, &mut self.rhs, assembled)?;
        for (&l, w) in self.rhs.iter().zip(&mut self.weights) {
            w.0 -= l;
            w.1 -= alpha * l;
            if !l.is_finite() || !w.0.is_finite() || !w.1.is_finite() {
                return Err(error("non-finite checkpointed adjoint"));
            }
        }
        Ok(())
    }

    fn history(&mut self, (f, q): &Jacobians, lambda: &[f64], charge: f64, flow: f64) {
        // A fresh history overwrites every row. Keep the explicit zero
        // operands for the same signed-zero behavior as the accumulated case.
        if self.weights.is_empty() {
            self.weights
                .extend(lambda.iter().map(|&l| (0. - flow * l, 0. + charge * l)));
        } else {
            for (w, &l) in self.weights.iter_mut().zip(lambda) {
                w.0 -= flow * l;
                w.1 += charge * l;
            }
        }
        for (i, &l) in lambda.iter().enumerate() {
            for &(j, v) in q.row(i) {
                self.rhs[j] += charge * v * l;
            }
            if flow != 0. {
                for &(j, v) in f.row(i) {
                    self.rhs[j] -= flow * v * l;
                }
            }
        }
    }
}

// Gear can send a contribution past the left endpoint of a replay window.
#[derive(Clone, Default)]
struct Boundary {
    current: Pullback,
    older: Pullback,
}

// Keep only the two live RHS workspaces and the weight vectors needed
// by one contraction. No frame or state survives retirement of the window.
#[derive(Default)]
struct Tape {
    samples: Vec<Sample>,
    weights: Vec<Vec<(f64, f64)>>,
    end_rhs: Vec<f64>,
    mid_rhs: Vec<f64>,
}

impl Tape {
    fn blank(&mut self, n: usize, middle: bool) -> Pullback {
        let mut rhs = std::mem::take(if middle {
            &mut self.mid_rhs
        } else {
            &mut self.end_rhs
        });
        rhs.clear();
        rhs.resize(n, 0.);
        Pullback {
            rhs,
            weights: self.weights.pop().unwrap_or_default(),
        }
    }

    fn clear(&mut self) {
        self.weights.extend(self.samples.drain(..).map(|mut s| {
            s.weights.clear();
            s.weights
        }));
    }
}

// Move the dense stage directly out of its frame. Converting its Vec
// to an Arc would allocate and copy the state at every TR-BDF2 midpoint.
enum SampleState {
    Dc(Arc<[f64]>),
    Endpoint(Arc<[f64]>),
    Stage(Vec<f64>),
}

impl std::ops::Deref for SampleState {
    type Target = [f64];

    fn deref(&self) -> &[f64] {
        match self {
            Self::Dc(x) | Self::Endpoint(x) => x,
            Self::Stage(x) => x,
        }
    }
}

struct Sample {
    t: f64,
    x: SampleState,
    ramp_start: Option<f64>,
    weights: Vec<(f64, f64)>,
}

impl Sample {
    fn flags(&self) -> u32 {
        match self.x {
            SampleState::Dc(_) => ANALYSIS_DC | ANALYSIS_STATIC,
            _ => ANALYSIS_TRAN,
        }
    }

    fn weight(&self, row: Node) -> (f64, f64) {
        if row == GROUND {
            (0., 0.)
        } else {
            self.weights[row.0]
        }
    }

    fn pair(&self, (p, n): (Node, Node), df: f64, dq: f64) -> f64 {
        let (fp, qp) = self.weight(p);
        let (fn_, qn) = self.weight(n);
        (fp - fn_) * df + (qp - qn) * dq
    }
}

// Resolve names and prepare local stamps once, before advancing the simulator.
// Each worker owns a whole parameter, including its running sum and scratch.
// In particular, neither the rows of a stamp nor the samples in a window are
// reduced to a subtotal before being added to the preceding window.
type Contraction = dyn FnMut(&Sample, &mut f64) -> Result<()> + Send;
struct Column {
    single_stamp: bool,
    value: DcMismatchDerivative,
    add: Box<Contraction>,
}

// Group routed linear stamps once. Coupled windings can own several
// stamps, and repeated requests for a parameter share the same slice.
type LinearColumn = (f64, Arc<[super::sens::Stamp]>);
struct Catalog<'a> {
    linear: HashMap<String, Option<LinearColumn>>,
    nonlinear: HashMap<String, Option<(&'a str, &'a Device)>>,
}
impl<'a> Catalog<'a> {
    fn new(c: &'a Circuit, params: &[TransientParameter]) -> Result<Self> {
        let requested: HashSet<_> = params
            .iter()
            .filter_map(|p| match p {
                TransientParameter::Primitive(name) => Some(name.to_ascii_lowercase()),
                TransientParameter::Osdi(_) => None,
            })
            .collect();
        let mut nonlinear = HashMap::new();
        let devices = c.core.sens_devices.iter().filter(|(name, d)| {
            if matches!(d, Device::Mos1(..) | Device::Diode { .. }) {
                nonlinear
                    .entry(name.to_ascii_lowercase())
                    .and_modify(|v| *v = None)
                    .or_insert(Some((name.as_str(), d)));
            }
            match d {
                Device::Inductor(_) | Device::Mutual { .. } => true,
                Device::Resistor(..)
                | Device::DiodeSeries(..)
                | Device::Capacitor(_)
                | Device::Gain { .. } => requested.contains(&name.to_ascii_lowercase()),
                _ => false,
            }
        });
        let parts = c.hb_linear_partials(devices)?;
        let mut groups: Vec<Vec<_>> = parts.labels.iter().map(|_| Vec::new()).collect();
        for stamp in parts.stamps {
            groups[stamp.param].push(stamp);
        }
        let mut linear = HashMap::new();
        for ((key, value), stamps) in parts.labels.into_iter().zip(groups) {
            linear
                .entry(key.to_ascii_lowercase())
                .and_modify(|v| *v = None)
                .or_insert(Some((value, stamps.into())));
        }
        Ok(Self { linear, nonlinear })
    }
}

impl Column {
    fn new(
        nominal: f64,
        add: impl FnMut(&Sample, &mut f64) -> Result<()> + Send + 'static,
    ) -> Self {
        Self {
            single_stamp: false,
            value: DcMismatchDerivative {
                nominal,
                derivative: 0.,
            },
            add: Box::new(add),
        }
    }

    fn single_stamp(mut self, single: bool) -> Self {
        self.single_stamp = single;
        self
    }

    fn mos1(
        c: &Circuit,
        name: &str,
        mos: &Arc<Mos1>,
        gate: Option<&Arc<crate::device::MeyerGate>>,
        axis: &str,
        instance: Mos1Instance,
        stamps: &super::sens::Mos1Stamps,
    ) -> Result<Self> {
        let unknown = || {
            error(format!(
                "unknown or unsupported transient parameter {name}.{axis}"
            ))
        };
        crate::device::positive_parameter(name, "m", instance.copies)?;
        let partial = MosPartial::new(mos, gate.map(Arc::as_ref), axis, instance.copies)
            .ok_or_else(unknown)?;
        let gate = gate.map(|gate| {
            (
                gate.clone(),
                gate.nodes.map(|n| c.residual_row(n)),
                axis.to_owned(),
            )
        });
        let rows = mos.terminals.map(|node| c.residual_row(node));
        let mut stamp = LocalStamp::default();
        // R_eff = R_card / m. Differentiate either G_eff * (Vp - Vn)
        // or the stiff branch equation Vp - Vn - R_eff * I = 0.
        let mut series = Vec::new();
        if axis == "m" {
            for index in stamps.series.clone() {
                let (p, n, r) = c.core.resistors[index];
                let (p, n, gain) = match c.core.resistor_branches.get(&index) {
                    Some(&branch) => (branch, GROUND, r / instance.copies),
                    None => (p, n, r.recip() / instance.copies),
                };
                series.push((p, n, gain, (c.residual_row(p), c.residual_row(n))));
            }
        }
        let mut junctions = Vec::new();
        if axis == "m" && instance.junctions > 0 {
            // SPICE stamps area and sidewall charges immediately before
            // their MOS. Use the original laws, including temperature.
            let end = stamps.channel;
            let start = end.checked_sub(instance.junctions).ok_or_else(unknown)?;
            for device in &c.core.devices[start..end] {
                let law = device.0.clone();
                let &[p, n] = law.nodes() else {
                    return Err(error("invalid MOS1 junction stamp"));
                };
                let [d, _, s, b] = mos.terminals;
                let (bulk, pin) = if mos.kind == MosType::Nmos {
                    (p, n)
                } else {
                    (n, p)
                };
                if bulk != b || (pin != d && pin != s) || law.has_nonlinear_resist() {
                    return Err(error(format!("invalid MOS1 junction for {name}")));
                }
                let rows = (c.residual_row(p), c.residual_row(n));
                junctions.push((law, p, n, rows));
            }
        }
        Ok(Self::new(partial.nominal, move |s, sum| {
            partial.evaluate(s.t, &s.x, s.flags(), &mut stamp);
            for (i, &row) in rows.iter().enumerate() {
                let (wf, wq) = s.weight(row);
                *sum += wf * stamp.f[i] + wq * stamp.q[i];
            }
            if let Some((gate, rows, axis)) = &gate {
                gate.partial(axis, &s.x, &mut stamp);
                for (i, &row) in rows.iter().enumerate() {
                    let (wf, wq) = s.weight(row);
                    *sum += wf * stamp.f[i] + wq * stamp.q[i];
                }
            }
            for &(p, n, gain, rows) in &series {
                *sum += s.pair(rows, gain * (voltage(&s.x, p) - voltage(&s.x, n)), 0.);
            }
            for (law, p, n, rows) in &junctions {
                law.evaluate(
                    &EvalPoint {
                        x: &[voltage(&s.x, *p), voltage(&s.x, *n)],
                        time: s.t,
                        init_lim: false,
                        enable_lim: false,
                        tran: s.flags() & ANALYSIS_TRAN != 0,
                    },
                    &mut stamp,
                );
                let q = stamp
                    .q
                    .first()
                    .ok_or_else(|| error("missing MOS1 junction charge"))?;
                *sum += s.pair(*rows, 0., q / partial.nominal);
            }
            Ok(())
        }))
    }

    fn prepare(
        c: &Circuit,
        catalog: &Catalog,
        param: &TransientParameter,
        mos1: &BTreeMap<String, Mos1Instance>,
    ) -> Result<Self> {
        let name = match param {
            TransientParameter::Primitive(name) => name,
            TransientParameter::Osdi(spec) => {
                let mut stencil = c.transient_stencil(spec)?;
                let rows = stencil.rows().to_vec();
                if rows.iter().any(|&i| i as usize >= c.core.init.len()) {
                    return Err(error(format!(
                        "invalid transient scatter mapping for osdi[{}].{}",
                        spec.instance, spec.name
                    )));
                }
                let dest: Vec<_> = rows
                    .iter()
                    .map(|&i| c.residual_row(Node(i as usize)))
                    .collect();
                let mut local = vec![0.; rows.len()];
                return Ok(Self::new(stencil.value, move |s, sum| {
                    for (v, &i) in local.iter_mut().zip(&rows) {
                        *v = s.x[i as usize];
                    }
                    for (&row, (df, dq)) in
                        dest.iter()
                            .zip(stencil.checked_partial(&local, s.t, s.flags())?)
                    {
                        let (wf, wq) = s.weight(row);
                        *sum += wf * df + wq * dq;
                    }
                    Ok(())
                }));
            }
        };
        let key = name.to_ascii_lowercase();
        if let Some(axis) = c.thermal_axis(&key) {
            return Ok(Self::new(axis.r, move |s, sum| {
                *sum += s.pair(axis.rows, axis.residual(&s.x), 0.);
                Ok(())
            }));
        }
        let unknown = || error(format!("unknown or unsupported transient parameter {name}"));
        let ambiguous = || error(format!("ambiguous transient parameter {name}"));
        let (base, axis) = key.rsplit_once('.').unwrap_or(("", ""));
        let axis = if axis == "vth0" { "vto" } else { axis };
        let sources = &c.core.named_sources;
        let exact = sources.get(&key);
        let bare = matches!(axis, "dc" | "offset" | "lo" | "hi")
            .then(|| sources.get(base))
            .flatten();
        if exact.is_some() && bare.is_some() {
            return Err(ambiguous());
        }
        if let Some(src) = exact.or(bare) {
            let (p, n, ref source) = c.core.sources[src.index];
            let rows = (c.residual_row(p), c.residual_row(n));
            if let (None, Source::Pulse(pulse), "lo" | "hi") = (exact, source, axis) {
                // Interpolate the unit level using the source's own corner times.
                let mut unit = *pulse;
                unit.lo = f64::from(axis == "lo");
                unit.hi = 1. - unit.lo;
                let nominal = if axis == "lo" { pulse.lo } else { pulse.hi };
                let unit = Source::Pulse(unit);
                let corrected = c.euler_ramp_plate(p, n);
                return Ok(Self::new(nominal, move |s, sum| {
                    let correction = s
                        .ramp_start
                        .filter(|_| corrected)
                        .map_or(0., |t| -0.5 * unit.slope(t) * (s.t - t));
                    *sum += s.pair(rows, -unit.value(s.t), 0.) - s.pair(rows, correction, 0.);
                    Ok(())
                }));
            }
            // Delegate DC and SIN name aliases and bias validation to the tape.
            let nominal = c.transient_derivative(param, std::iter::empty())?.nominal;
            return Ok(Self::new(nominal, move |s, sum| {
                *sum += s.pair(rows, -1., 0.);
                Ok(())
            })
            .single_stamp(true));
        }

        if let Some(entry) = catalog.nonlinear.get(base).filter(|_| axis != "rs") {
            let (name, device) = entry.ok_or_else(ambiguous)?;
            match device {
                Device::Mos1(mos, gate, stamps) => {
                    let instance = mos1.get(name).copied().unwrap_or(Mos1Instance {
                        copies: mos.multiplier,
                        junctions: stamps.junctions,
                    });
                    return Self::mos1(c, name, mos, gate.as_ref(), axis, instance, stamps);
                }
                &Device::Diode { index, cap } => {
                    let d = c.core.diodes[index].clone();
                    let (i, (_, nominal, _)) = diode_partials(&d, 0., cap)
                        .enumerate()
                        .find(|(_, p)| p.0 == axis)
                        .ok_or_else(unknown)?;
                    let rows = (c.residual_row(d.p), c.residual_row(d.n));
                    return Ok(Self::new(nominal, move |s, sum| {
                        let dv = voltage(&s.x, d.p) - voltage(&s.x, d.n);
                        let (_, _, part) = diode_partials(&d, dv, cap)
                            .nth(i)
                            .ok_or_else(|| error("missing diode partial"))?;
                        *sum += s.pair(rows, -part.rhs, part.q);
                        Ok(())
                    }));
                }
                _ => return Err(unknown()),
            }
        }

        let &(nominal, ref stamps) = catalog
            .linear
            .get(&key)
            .ok_or_else(unknown)?
            .as_ref()
            .ok_or_else(ambiguous)?;
        let single = stamps.len() == 1;
        let stamps = stamps.clone();
        Ok(Self::new(nominal, move |s, sum| {
            for stamp in stamps.iter() {
                let v = voltage(&s.x, stamp.control.0) - voltage(&s.x, stamp.control.1);
                *sum += s.pair(stamp.rows, stamp.g * v, stamp.c * v);
            }
            Ok(())
        })
        .single_stamp(single))
    }
}

/// The MOS1 stamp already includes the instance multiplier. A front end
/// retaining the original card can supply it to recover per-copy parameters.
#[derive(Clone, Copy, Debug)]
pub struct Mos1Instance {
    pub copies: f64,
    /// Number of separate SPICE area and sidewall charge stamps.
    pub junctions: usize,
}

impl Default for Mos1Instance {
    fn default() -> Self {
        Self {
            copies: 1.,
            junctions: 0,
        }
    }
}

impl Circuit {
    /// MOS1 sensitivity names in assembly order, including positional names
    /// allocated by CircuitBuilder::mos1 for front ends with external labels.
    pub fn transient_mos1_names(&self) -> impl Iterator<Item = &str> {
        self.transient_mos1_instances().map(|(name, _)| name)
    }

    /// Assembly-order labels and whether the device has a SPICE TOX axis.
    pub fn transient_mos1_instances(&self) -> impl Iterator<Item = (&str, bool)> {
        self.core.sens_devices.iter().filter_map(|(name, d)| {
            if let Device::Mos1(_, gate, ..) = d {
                Some((name.as_str(), gate.is_some()))
            } else {
                None
            }
        })
    }

    /// Continuous geometry and multiplicity coordinates in native units.
    /// Use the actual assembly recipe (after scaling and model routing) and
    /// descriptor IDs so that aliases do not generate duplicate columns.
    pub fn transient_osdi_parameters(&self, instance: usize) -> Result<Vec<ScopedParam>> {
        let (recipe, _) = self
            .core
            .recipes
            .get(instance)
            .ok_or_else(|| error(format!("unknown OSDI instance {instance}")))?;
        let mut arena = recipe.build()?;
        let mut seen = Vec::new();
        let mut params = Vec::new();
        for axis in [
            "w", "l", "nf", "m", "$mfactor", "mult", "ad", "as", "pd", "ps", "nrd", "nrs", "sa",
            "sb", "sd",
        ] {
            // Berkeley's NF can be declared real but only accepts integers.
            if axis == "nf"
                && (recipe.model.eq_ignore_ascii_case("bsim4_ecl")
                    || recipe.model.eq_ignore_ascii_case("bsim4va"))
            {
                continue;
            }
            let id = match arena.real_instance_param_id(axis) {
                Ok(id) => id,
                Err(OsdiError::UnknownParam(_) | OsdiError::UnsupportedFeature(_)) => continue,
                Err(e) => return Err(crate::native_error(e)),
            };
            if seen.contains(&id) {
                continue;
            }
            let value = match recipe
                .instance
                .iter()
                .rev()
                .find(|(key, _)| arena.real_instance_param_id(key).ok() == Some(id))
            {
                Some((_, v)) => *v,
                None if matches!(axis, "w" | "l" | "m" | "$mfactor" | "mult") => arena
                    .get_real_param(ParamScope::Instance, axis)
                    .map_err(crate::native_error)?,
                None => continue,
            };
            // Never straddle a zero geometry boundary or enable a disabled
            // parasitic. The stencil independently checks nominal equivalence.
            if value.is_finite() && value > 0. {
                seen.push(id);
                params.push(ScopedParam {
                    instance,
                    name: axis.into(),
                    scope: ParamScope::Instance,
                    step: value * f64::EPSILON.cbrt(),
                });
            }
        }
        Ok(params)
    }

    /// Validate smooth replay before even attempting the initial DC solve.
    pub fn check_checkpointed_adjoint(&self) -> Result<()> {
        self.check_wire_adjoint()?;
        if !self.switches.is_empty() {
            return Err(error(
                "checkpointed adjoint does not support switches or hysteresis",
            ));
        }
        if matches!(self.reduced_preset, Some(ReducedPreset::Mx { .. })) {
            return Err(error("checkpointed adjoint does not support --preset mx"));
        }
        if !self.supports_adjoint() || self.has_delay_history() {
            return Err(error(
                "checkpointed adjoint requires memoryless devices without delay history",
            ));
        }
        if let Some((i, (recipe, _))) = self
            .core
            .recipes
            .iter()
            .enumerate()
            .find(|(_, (_, report))| !report.periodic_memoryless())
        {
            return Err(error(format!(
                "checkpointed adjoint requires memoryless OSDI devices: osdi[{i}] ({}) has hidden state or cannot replay",
                recipe.model
            )));
        }
        if self.tral.is_some() {
            return Err(error("checkpointed adjoint does not support TRAL"));
        }
        Ok(())
    }
}

struct Frame {
    prior: [Option<f64>; 2],
    step: DenseStep,
    previous: Option<(f64, Arc<[f64]>)>,
    ramp: bool,
}

impl Frame {
    fn advance(
        sim: &mut Simulator,
        stop: f64,
        times: &mut [Option<f64>; 2],
    ) -> Result<(Self, AcceptedStep)> {
        let previous = sim.previous_charge_sample().map(|s| (s.time, s.x.clone()));
        let (step, events) = sim.step(stop)?;
        let dt = step.end - step.start;
        if !dt.is_finite() || dt <= 0. {
            return Err(error("invalid step in checkpointed transient"));
        }
        if !Arc::ptr_eq(&sim.x, &step.last) && sim.x != step.last {
            return Err(error(
                "non-differentiable event projection inside transient adjoint",
            ));
        }
        let record = AcceptedStep {
            start: step.start,
            end: step.end,
            dt,
            method: step.method,
            order: if step.method == Method::BackwardEuler {
                1
            } else {
                2
            },
            breakpoint: sim.circuit.is_corner(step.end),
            events,
            digest: sim.trajectory_digest().unwrap_or_else(|| {
                crate::integrate::hash_state(crate::FNV_OFFSET, step.end, &step.last)
            }),
        };
        let prior = *times;
        *times = [Some(step.start), prior[0]];
        Ok((
            Self {
                ramp: sim.config.method == Method::BackwardEuler
                    && sim.config.adaptive
                    && sim.circuit.drivers.is_empty(),
                step,
                previous,
                prior,
            },
            record,
        ))
    }
}

impl Boundary {
    fn reverse_step(
        &mut self,
        solver: &mut StageSolver,
        circuit: &Circuit,
        frame: Frame,
        index: usize,
        tape: &mut Tape,
        objective: &Measurement,
    ) -> Result<()> {
        let mut step = frame.step;
        let h = step.end - step.start;
        let previous_h = frame.previous.as_ref().map(|(t, _)| step.start - t);
        let (alpha, back) = match step.method {
            Method::TrBdf2 => (2. / (GAMMA * h), 0.),
            Method::BackwardEuler => (1. / h, 0.),
            Method::Trapezoidal | Method::SpiceTrap => (2. / h, 0.),
            Method::Gear2 => crate::integrate::gear_coefficients(
                h,
                previous_h.ok_or_else(|| error("missing Gear history"))?,
            ),
        };
        let n = step.first.len();
        let left = std::mem::replace(&mut self.older, tape.blank(n, false));
        let mut end = std::mem::replace(&mut self.current, left);
        if let Some(t) = frame.prior[0] {
            objective.seed(frame.prior[1], t, Some(step.start), &mut self.older.rhs);
        }
        let cached = solver
            .left
            .take()
            .filter(|(t, x, _)| t.to_bits() == step.end.to_bits() && Arc::ptr_eq(x, &step.last));
        end.solve(
            solver,
            circuit,
            step.end,
            &step.last,
            alpha,
            cached.as_ref().map(|(_, _, m)| m.as_ref()),
        )?;
        drop(cached);
        tape.samples.push(Sample {
            t: step.end,
            x: SampleState::Endpoint(step.last),
            ramp_start: frame.ramp.then_some(step.start),
            weights: end.weights,
        });
        let left = match &solver.constant {
            Some(m) => m.clone(),
            None => Arc::new(circuit.transient_jacobians(step.start, &step.first)?),
        };
        let seed = objective.stage_seed(step.start);
        // Trap and adaptive Euler have a separate half-step from the left
        // endpoint. Only the crossing step needs this extra transpose solve.
        if let Some((node, weight, Midpoint::Half { alpha, flow })) = seed {
            let t = step.start + 0.5 * h;
            let mut half = tape.blank(n, true);
            half.weights.resize(n, (0., 0.));
            half.rhs[node.0] = weight;
            half.solve(solver, circuit, t, &step.stage, alpha, None)?;
            self.current.history(&left, &half.rhs, alpha, flow);
            tape.mid_rhs = half.rhs;
            tape.samples.push(Sample {
                t,
                x: SampleState::Stage(std::mem::take(&mut step.stage)),
                ramp_start: frame.ramp.then_some(step.start),
                weights: half.weights,
            });
        }
        match step.method {
            Method::TrBdf2 => {
                let weight = 1. / (GAMMA * (2. - GAMMA));
                self.current
                    .history(&left, &end.rhs, alpha * (1. - weight), 0.);
                let t = step.start + GAMMA * h;
                let mut middle = tape.blank(n, true);
                if let Some((node, weight, _)) = seed {
                    middle.rhs[node.0] = weight;
                }
                let mid = solver
                    .constant
                    .is_none()
                    .then(|| circuit.transient_jacobians(t, &step.stage))
                    .transpose()?;
                let matrices = solver.constant.as_deref().or(mid.as_ref()).unwrap();
                middle.history(matrices, &end.rhs, alpha * weight, 0.);
                middle.solve(solver, circuit, t, &step.stage, alpha, mid.as_ref())?;
                self.current.history(&left, &middle.rhs, alpha, 1.);
                tape.mid_rhs = middle.rhs;
                tape.samples.push(Sample {
                    t,
                    x: SampleState::Stage(step.stage),
                    ramp_start: None,
                    weights: middle.weights,
                });
            }
            Method::Gear2 => {
                // An older state outside the requested interval is fixed.
                if index != 0 {
                    let (t, x) = frame
                        .previous
                        .ok_or_else(|| error("missing Gear history"))?;
                    let old;
                    let matrices = if let Some(m) = solver.constant.as_deref() {
                        m
                    } else {
                        old = circuit.transient_jacobians(t, &x)?;
                        &old
                    };
                    self.older.history(matrices, &end.rhs, -back, 0.);
                }
                self.current.history(&left, &end.rhs, alpha + back, 0.);
            }
            Method::BackwardEuler => self.current.history(&left, &end.rhs, alpha, 0.),
            Method::Trapezoidal | Method::SpiceTrap => {
                self.current.history(&left, &end.rhs, alpha, 1.)
            }
        }
        tape.end_rhs = end.rhs;
        if solver.constant.is_none() && circuit.core.recipes.is_empty() {
            solver.left = Some((step.start, step.first, left));
        }
        Ok(())
    }
}

struct Sweep<'a> {
    solver: StageSolver,
    single_pass: bool,
    sim: &'a mut Simulator,
    stop: f64,
    budget: usize,
    objective: Measurement,
    single_stamps: bool,
    columns: Vec<Column>,
    result: CheckpointSensitivity,
}

impl Sweep<'_> {
    fn contract(&mut self, samples: &[Sample]) -> Result<()> {
        let workers = self.sim.config.osdi_workers;
        // A single linear stamp is just a few scalar operations. Budget
        // lanes by sample visits, keeping expensive device columns independent.
        let grain = if self.single_stamps {
            128usize.div_ceil(samples.len().max(1))
        } else {
            1
        };
        crate::linear::parallel(&mut self.columns, workers, grain, |_, column| {
            for sample in samples {
                (column.add)(sample, &mut column.value.derivative)?;
            }
            if !column.value.nominal.is_finite() || !column.value.derivative.is_finite() {
                return Err(error("non-finite transient parameter gradient"));
            }
            Ok(())
        })?;
        Ok(())
    }

    fn initial(&mut self, t: f64, x: Arc<[f64]>, mut initial: Pullback, dc: bool) -> Result<()> {
        if initial.rhs.iter().any(|v| !v.is_finite())
            || initial
                .weights
                .iter()
                .any(|(f, q)| !f.is_finite() || !q.is_finite())
        {
            return Err(error("non-finite checkpointed adjoint at entry"));
        }
        if dc {
            let circuit = &self.sim.circuit;
            let (f, q) = circuit.jacobians(t, &x)?;
            step_linearize(&f, &q, 0., &[])?
                .solve_transpose(&mut initial.rhs, &mut self.solver.work);
            if initial.rhs.iter().any(|v| !v.is_finite()) {
                return Err(error("non-finite initial DC adjoint"));
            }
            self.contract(&[Sample {
                t,
                x: SampleState::Dc(x.clone()),
                ramp_start: None,
                weights: initial.rhs.into_iter().map(|l| (-l, 0.)).collect(),
            }])?;
        }
        self.contract(&[Sample {
            t,
            x: SampleState::Endpoint(x),
            ramp_start: None,
            weights: initial.weights,
        }])
    }

    fn replay(
        &mut self,
        range: Range<usize>,
        prior: &mut [Option<f64>; 2],
        frames: &mut Vec<Frame>,
    ) -> Result<()> {
        debug_assert!(frames.is_empty() && range.len() <= self.budget);
        self.result.peak_replay_window = self.result.peak_replay_window.max(range.len());
        self.result.replayed_steps += range.len();
        for i in range {
            frames.push(self.recompute(i, prior)?);
        }
        Ok(())
    }

    fn recompute(&mut self, i: usize, prior: &mut [Option<f64>; 2]) -> Result<Frame> {
        // Restore the entire controller to reproduce Newton seeds and retries.
        // Never allow a newly selected grid or event path into the sweep.
        let (frame, record) = Frame::advance(self.sim, self.stop, prior)?;
        self.result.grid[i].verify(&record)?;
        Ok(frame)
    }

    // Check the state itself even when the host disabled trajectory hashing.
    fn check_replay(&self, time: f64, x: &[f64], digest: u64) -> Result<()> {
        if self.sim.time != time
            || self.sim.trajectory_hash != digest
            || self.sim.x.len() != x.len()
            || self
                .sim
                .x
                .iter()
                .zip(x)
                .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            return Err(error("checkpoint replay diverged from forward trajectory"));
        }
        Ok(())
    }

    // Save right-hand seeds for chronological contraction. For more than
    // 2B windows, subdivide again on demand, reusing all B snapshot slots.
    fn reverse(
        &mut self,
        pass: &mut Pass,
        mut seed: Boundary,
        pending: &mut Vec<(usize, Boundary)>,
    ) -> Result<Boundary> {
        let start = pass.marks[0].index;
        let width = pass.width;
        let mut end = pass.end;
        let windows = (end - start).div_ceil(width);
        let available = self.budget.saturating_mul(2) - pending.len();
        debug_assert!(available >= 2);
        let group = if windows <= available {
            1
        } else if available == 2 {
            windows - 1
        } else {
            windows.div_ceil(self.budget.min(available - 1))
        };
        let tape = &mut pass.tape;
        let batch = if self.sim.config.osdi_workers == 1 {
            1
        } else {
            32
        };
        for i in (0..windows).rev() {
            if !self.single_pass && (windows - 1 - i).is_multiple_of(group) {
                // A subdivision ends here. Transfer the last seed instead of
                // copying four vectors immediately before dropping them.
                let done = i < group && pass.subdivide;
                let saved = if done {
                    std::mem::take(&mut seed)
                } else {
                    seed.clone()
                };
                pending.push((end, saved));
                self.result.peak_boundaries = self.result.peak_boundaries.max(pending.len());
                if done {
                    break;
                }
            }
            let left = start + i * width;
            if pass.frames.is_empty() {
                // Release the expired snapshot before allocating replacements.
                // Keep just its endpoint to verify this replay.
                let expected = pass
                    .marks
                    .pop_if(|m| m.index == end)
                    .map(|m| (m.state.time, m.state.x.clone(), m.state.trajectory_hash));
                let mark = pass.marks.last().unwrap();
                self.sim.restore(&mark.state)?;
                let mut prior = mark.prior;
                let mut cursor = mark.index;
                while cursor < left {
                    let next =
                        next_mark(cursor, end, width, self.budget - pass.marks.len() + 1).min(left);
                    self.result.replayed_steps += next - cursor;
                    for k in cursor..next {
                        self.recompute(k, &mut prior)?;
                    }
                    if pass.marks.len() < self.budget {
                        pass.marks.push(Mark {
                            index: next,
                            state: self.sim.snapshot()?,
                            prior,
                        });
                        self.result.peak_checkpoints =
                            self.result.peak_checkpoints.max(pass.marks.len());
                    }
                    cursor = next;
                }
                self.replay(left..end, &mut prior, &mut pass.frames)?;
                if let Some((t, x, hash)) = expected {
                    self.check_replay(t, &x, hash)?;
                }
            }
            debug_assert_eq!(pass.frames.len(), end - left);
            for (k, frame) in (left..end).rev().zip(pass.frames.drain(..).rev()) {
                seed.reverse_step(
                    &mut self.solver,
                    &self.sim.circuit,
                    frame,
                    k,
                    tape,
                    &self.objective,
                )?;
                // Amortize dispatch across a bounded run of consecutive
                // samples. Each column still sees the exact reverse order.
                if !self.single_pass || k == left || tape.samples.len() >= batch {
                    self.result.reverse_stages += tape.samples.len();
                    if self.single_pass {
                        self.contract(&tape.samples)?;
                    }
                    tape.clear();
                }
            }
            self.solver.left = None;
            end = left;
        }
        self.sim.restore(&pass.marks[0].state)?;
        pass.marks.clear();
        Ok(seed)
    }

    // Two-pass schedules contract each window in chronological order.
    fn window_samples(
        &mut self,
        seed: &mut Boundary,
        start: usize,
        frames: &mut Vec<Frame>,
        tape: &mut Tape,
    ) -> Result<()> {
        for (i, frame) in frames.drain(..).enumerate().rev() {
            seed.reverse_step(
                &mut self.solver,
                &self.sim.circuit,
                frame,
                start + i,
                tape,
                &self.objective,
            )?;
        }
        self.solver.left = None;
        self.result.reverse_stages += tape.samples.len();
        tape.samples.reverse();
        Ok(())
    }

    fn segmented(&mut self, mut pass: Pass, boundary: Boundary, dc: bool) -> Result<()> {
        let terminal = self.sim.x.clone();
        let digest = self.sim.trajectory_hash;
        let width = pass.width;
        let mut pending = Vec::new();
        let initial = self.reverse(&mut pass, boundary, &mut pending)?;
        self.initial(self.sim.time, self.sim.x.clone(), initial.current, dc)?;
        let mut start = 0;
        let mut prior = [None; 2];
        while let Some((end, mut seed)) = pending.pop() {
            if end - start > width {
                pass.marks.push(Mark {
                    index: start,
                    state: self.sim.snapshot()?,
                    prior,
                });
                pass.end = end;
                pass.subdivide = true;
                self.reverse(&mut pass, seed, &mut pending)?;
                continue;
            }
            self.replay(start..end, &mut prior, &mut pass.frames)?;
            self.window_samples(&mut seed, start, &mut pass.frames, &mut pass.tape)?;
            self.contract(&pass.tape.samples)?;
            pass.tape.clear();
            start = end;
        }
        self.check_replay(self.stop, &terminal, digest)
    }
}

struct Pass {
    marks: Vec<Mark>,
    end: usize,
    width: usize,
    frames: Vec<Frame>,
    tape: Tape,
    subdivide: bool,
}

/// Advance `sim` to `stop` and differentiate the terminal voltage on the
/// accepted grid. Uses `sim.config.osdi_workers` for independent parameter
/// columns. The entry DC solve is differentiated. Taping disables native
/// bypass and Newton chord reuse. Adaptive runs freeze the accepted path. DC
/// startup with active `.ic` clamps is rejected before advancing. A
/// mid-trajectory entry holds its state and pre-interval history fixed.
///
/// Parameters follow [TransientParameter], including named R, C, V.dc, I.dc,
/// SIN .offset, PULSE .lo and .hi, diode axes, scoped memoryless OSDI
/// parameters and MOS1 .w, .l, .m, .kp, .lambda, .cox, .cgso, .cgdo, .cgbo,
/// .vto or .vth0 (signed) and .vth (polarity normalized). MOS model axes refer to
/// the individual device's temperature-adjusted values. The .m axis uses
/// the assembled multiplier, including SPICE series and junction stamps.
/// Use [checkpointed_transient_sensitivity_with_mos1] for front ends
/// that fold the multiplier into model coefficients.
pub fn checkpointed_transient_sensitivity(
    sim: &mut Simulator,
    stop: f64,
    output: Node,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
) -> Result<CheckpointSensitivity> {
    checkpointed_transient_sensitivity_with_mos1(
        sim,
        stop,
        output,
        params,
        schedule,
        &BTreeMap::new(),
    )
}

/// As [checkpointed_transient_sensitivity], with original multipliers and
/// junction counts keyed by the assembled MOS1 sensitivity names.
pub fn checkpointed_transient_sensitivity_with_mos1(
    sim: &mut Simulator,
    stop: f64,
    output: Node,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
    mos1: &BTreeMap<String, Mos1Instance>,
) -> Result<CheckpointSensitivity> {
    checkpointed_objective_sensitivity_with_mos1(
        sim,
        stop,
        TransientObjective::Terminal(output),
        params,
        schedule,
        mos1,
    )
}

/// As [checkpointed_transient_sensitivity], for any scalar transient objective.
/// [CheckpointSensitivity::voltage] holds the value in the objective's units.
pub fn checkpointed_objective_sensitivity(
    sim: &mut Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
) -> Result<CheckpointSensitivity> {
    checkpointed_objective_sensitivity_with_mos1(
        sim,
        stop,
        objective,
        params,
        schedule,
        &BTreeMap::new(),
    )
}

/// As [checkpointed_objective_sensitivity], with original MOS1 card data.
pub fn checkpointed_objective_sensitivity_with_mos1(
    sim: &mut Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
    mos1: &BTreeMap<String, Mos1Instance>,
) -> Result<CheckpointSensitivity> {
    let n = sim.x.len();
    if !sim.time.is_finite() || !stop.is_finite() || stop <= sim.time {
        return Err(error(
            "invalid checkpointed interval: expected finite start < stop",
        ));
    }
    let mut objective = Measurement::new(objective, sim.time, stop, n)?;
    if sim.config.osdi_workers == 0 {
        return Err(error("invalid checkpointed output or worker count"));
    }

    crate::adjoint::check_adjoint_start(sim)?;
    let dc = sim.at_initial_dc();
    // The reverse pass has no derivative for the projection at clamp release.
    if dc && !sim.circuit.dc_clamps().is_empty() {
        return Err(error(
            "checkpointed adjoint does not support .ic clamp release at DC startup",
        ));
    }
    sim.circuit.check_checkpointed_adjoint()?;
    if sim.config.white_noise_seed.is_some() || sim.config.tral.is_some() {
        return Err(error("checkpointed adjoint does not support noise or TRAL"));
    }
    if !dc && sim.adjoint_dc_bias().is_some() {
        return Err(error(
            "checkpointed adjoint does not support projected startup",
        ));
    }

    let catalog = Catalog::new(&sim.circuit, params)?;
    let columns = params
        .iter()
        .map(|p| Column::prepare(&sim.circuit, &catalog, p, mos1))
        .collect::<Result<Vec<_>>>()?;
    drop(catalog);
    sim.prepare_adjoint_replay()?;
    let schedule = CheckpointSchedule {
        single_pass: schedule.single_pass || sim.config.adaptive,
        ..schedule
    };
    let Forward {
        grid,
        peak,
        marks,
        prior,
        mut frames,
    } = schedule.forward(sim, stop, &mut objective)?;
    let steps = grid.len();
    if marks.is_empty() {
        return Err(error("missing initial checkpoint for transient adjoint"));
    }
    let state_bytes = size_of_val(sim.x.as_ref());
    let budget = schedule.max_checkpoints;
    let result = CheckpointSensitivity {
        voltage: objective.value()?,
        gradients: Vec::new(),
        forward_steps: steps,
        configured_method: sim.config.method,
        adaptive: sim.config.adaptive,
        grid,
        reverse_stages: 0,
        replayed_steps: 0,
        peak_checkpoints: peak,
        // The first window fills in lockstep with the initial snapshot grid.
        // Later windows never exceed that high-water mark. A frame holds up
        // to four states (older, left, stage, end). Each of two samples can
        // hold its state plus two weights per unknown.
        peak_buffered_steps: peak,
        peak_replay_window: 0,
        window_bytes: peak * (size_of::<Frame>() + 2 * size_of::<Sample>() + 10 * state_bytes),
        checkpoint_bytes: peak
            * (size_of::<SimSnapshot>()
                + state_bytes
                + size_of_val(sim.accepted_charge())
                + size_of_val(sim.accepted_qdot())),
        peak_boundaries: 0,
        boundary_bytes: 0,
    };
    // Keep the accepted caller state in place. The reverse workspace
    // starts from the entry mark and uses the same B snapshot slots.
    let mut replay;
    let sim = if schedule.single_pass {
        replay = sim.replay(&marks[0].state)?;
        &mut replay
    } else {
        sim
    };
    let mut sweep = Sweep {
        single_pass: schedule.single_pass,
        solver: StageSolver::new(sim)?,
        sim,
        stop,
        budget,
        objective,
        single_stamps: columns.iter().all(|c| c.single_stamp),
        columns,
        result,
    };
    let mut boundary = Boundary {
        current: Pullback::zero(n),
        older: Pullback::zero(n),
    };
    sweep
        .objective
        .seed(prior[0], stop, None, &mut boundary.current.rhs);
    if let Some(t) = prior[0] {
        sweep
            .objective
            .seed(prior[1], t, Some(stop), &mut boundary.older.rhs);
    }
    if sweep.single_pass {
        // Contract immediately in reverse order, independent of the window
        // width, including when every step fits in the first window.
        let initial = sweep.reverse(
            &mut Pass {
                marks,
                end: steps,
                width: budget.min(steps),
                frames,
                tape: Tape::default(),
                subdivide: false,
            },
            boundary,
            &mut Vec::new(),
        )?;
        sweep.initial(sweep.sim.time, sweep.sim.x.clone(), initial.current, dc)?;
    } else if steps > budget {
        let width = steps.div_ceil(budget).min(budget);
        sweep.segmented(
            Pass {
                marks,
                end: steps,
                width,
                frames,
                tape: Tape::default(),
                subdivide: false,
            },
            boundary,
            dc,
        )?;
    } else {
        let mut tape = Tape::default();
        sweep.window_samples(&mut boundary, 0, &mut frames, &mut tape)?;
        sweep.initial(
            marks[0].state.time,
            marks[0].state.x.clone(),
            boundary.current,
            dc,
        )?;
        sweep.contract(&tape.samples)?;
    }
    sweep.result.boundary_bytes = sweep.result.peak_boundaries * 6 * state_bytes;
    sweep.result.gradients = sweep
        .columns
        .into_iter()
        .map(|column| column.value)
        .collect();
    Ok(sweep.result)
}

// Reuse MOS1's unlimited device evaluator. These are local partials at a
// fixed bias, including the intrinsic charge derivatives.
pub(crate) struct MosPartial {
    pub(crate) nominal: f64,
    model: Mos1,
    gate_scale: Option<f64>,
    modulation: bool,
    multiplier: bool,
}

impl MosPartial {
    pub(crate) fn new(
        mos: &Mos1,
        gate: Option<&crate::device::MeyerGate>,
        axis: &str,
        copies: f64,
    ) -> Option<Self> {
        let mut model = mos.clone();
        let mut gate_scale = None;
        let sign = if mos.kind == MosType::Pmos { -1. } else { 1. };
        // SPICE keeps per-copy coefficients and Mos1::evaluate scales the
        // entire stamp. Only front ends that folded m into the coefficients
        // (leaving the stamp multiplier at unity) need it here too.
        let folded = if mos.multiplier == 1. { copies } else { 1. };
        // Remove junction and overlap terms independent of the channel.
        model.gmin = 0.;
        model.isat = 0.;
        model.js = 0.;
        model.cj = 0.;
        model.cgdo = 0.;
        model.cgso = 0.;
        model.cgbo = 0.;
        let nominal = match axis {
            "m" => {
                model = mos.clone();
                model.gmin = 0.;
                copies
            }
            "w" | "l" => {
                let (_, value, partial) =
                    mos.geometry_partials().into_iter().find(|p| p.0 == axis)?;
                model = partial;
                value
            }
            "tox" | "cox" if gate.is_some() => {
                // The differential gate stamp owns the oxide derivatives,
                // including the process-derived channel terms for TOX.
                model.kp = 0.;
                model.cox = 0.;
                if axis == "tox" {
                    gate?.oxide.tox
                } else {
                    gate?.model.cox
                }
            }
            "cox" | "cgdo" | "cgso" | "cgbo" => {
                // Each capacitance coefficient scales only its own charge.
                model.kp = 0.;
                model.cox = folded * f64::from(axis == "cox");
                model.cgdo = folded * f64::from(axis == "cgdo");
                model.cgso = folded * f64::from(axis == "cgso");
                model.cgbo = folded * f64::from(axis == "cgbo");
                (match axis {
                    "cox" => mos.cox,
                    "cgdo" => mos.cgdo,
                    "cgso" => mos.cgso,
                    _ => mos.cgbo,
                }) / folded
            }
            "kp" => {
                model.kp = folded;
                model.cox = 0.;
                mos.kp / folded
            }
            "lambda" => {
                model.lambda = 0.;
                model.cox = 0.;
                mos.lambda
            }
            // Threshold enters every channel overdrive with the opposite
            // sign to the polarity-normalized gate potential.
            "vth" | "vto" | "vt0" => {
                let polarity = if axis == "vth" { 1. } else { sign };
                gate_scale = Some(-sign * polarity);
                mos.vth * polarity
            }
            _ => return None,
        };
        Some(Self {
            nominal,
            model,
            gate_scale,
            modulation: axis == "lambda",
            multiplier: axis == "m",
        })
    }

    pub(crate) fn evaluate(&self, t: f64, x: &[f64], flags: u32, stamp: &mut LocalStamp) {
        let local = self.model.terminals.map(|node| voltage(x, node));
        self.model.evaluate(
            &EvalPoint {
                x: &local,
                time: t,
                init_lim: false,
                enable_lim: false,
                tran: flags & ANALYSIS_TRAN != 0,
            },
            stamp,
        );
        if self.multiplier {
            for v in stamp.f.iter_mut().chain(&mut stamp.q) {
                *v /= self.nominal;
            }
        } else if let Some(scale) = self.gate_scale {
            for i in 0..4 {
                stamp.f[i] = scale * stamp.jf[i * 4 + 1];
                stamp.q[i] = scale * stamp.jq[i * 4 + 1];
            }
        } else if self.modulation {
            for f in &mut stamp.f {
                *f *= (local[0] - local[2]).abs();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{beta, split};

    #[test]
    fn rejects_nonfinite_rhs_before_factorization() -> crate::Result<()> {
        let c = crate::parse_netlist("R1 out 0 1k\nC1 out 0 1p")?;
        let sim = crate::Simulator::new(c, crate::Config::default(), vec![], true)?;
        let mut solver = super::StageSolver::new(&sim)?;
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut seed = super::Pullback::zero(sim.x.len());
            seed.rhs[0] = v;
            let err = seed
                .solve(&mut solver, &sim.circuit, 0., &sim.x, 1., None)
                .unwrap_err();
            assert!(err.to_string().contains("RHS"));
            assert!(solver.pool.last().is_none());
        }
        Ok(())
    }

    #[test]
    fn binomial_split_attains_minimum_for_partial_trees() {
        // Independent dynamic program over every legal split, including
        // incomplete levels and the single-slot triangular base case.
        let mut fewer = [0; 101];
        for (n, cost) in fewer.iter_mut().enumerate().skip(1) {
            *cost = n * (n - 1) / 2;
        }
        for slots in 2..=12 {
            let mut best = [0; 101];
            for n in 2..best.len() {
                best[n] = (1..n).map(|k| k + best[k] + fewer[n - k]).min().unwrap();
                let k = split(n, slots);
                assert_eq!(k + best[k] + fewer[n - k], best[n], "n={n}, slots={slots}");
            }
            fewer = best;
        }
        assert_eq!(beta(0, usize::MAX), 1);
        assert_eq!(beta(usize::MAX, usize::MAX), usize::MAX);
    }
}
