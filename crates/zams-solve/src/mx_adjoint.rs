//! Discrete adjoints of accepted `mx` transients.
//!
//! Pass the assembled circuit and simulator used for the waveform. The derivative
//! is with respect to the assembled parameters, at fixed accepted times, methods
//! and source corners. It includes the initial operating point. It does not
//! differentiate topology reduction, the LTE controller or Newton iterations.
//!
//! `mx` normally selects liberal SpiceTrap with reduced Newton, a step ladder,
//! Euler restarts and temporary Gear damping. The CLI also requests certified
//! TRAL where available. Only native devices can actually use affine latency.
//! Neither recording nor replay changes any of these settings. In particular,
//! `prepare_adjoint_replay` would change the trajectory by disabling optimizations.

use super::sens::{diode_partials, Device};
use crate::adjoint::{Measurement, Midpoint, PencilLu, TransientObjective, TransientParameter};
use crate::api::AmsError;
use crate::checkpoint_sens::MosPartial;
use crate::{
    hash_state, voltage, Circuit, Crossing, DcMismatchDerivative, DenseStep, LocalStamp, Method,
    Node, ReducedPreset, SimSnapshot, Simulator, FNV_OFFSET, GAMMA, GROUND,
};
use std::{
    collections::{HashMap, HashSet},
    fmt,
    sync::Arc,
};
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};

/// The entry snapshot counts against the Revolve budget.
#[derive(Clone, Copy, Debug)]
pub enum Storage {
    Direct,
    Revolve { checkpoints: usize },
}

#[derive(Debug)]
pub enum MxError {
    Invalid(&'static str),
    Unsupported(&'static str),
    Nonsmooth { time: f64, reason: &'static str },
    ReplayMismatch { step: usize, time: f64 },
    Solver(AmsError),
}

impl From<AmsError> for MxError {
    fn from(e: AmsError) -> Self {
        Self::Solver(e)
    }
}

impl fmt::Display for MxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(msg) => write!(f, "invalid mx adjoint request ({msg})"),
            Self::Unsupported(msg) => write!(f, "mx adjoint does not support {msg}"),
            Self::Nonsmooth { time, reason } => {
                write!(f, "non-smooth mx path at t={time:e} ({reason})")
            }
            Self::ReplayMismatch { step, time } => {
                write!(f, "mx replay diverged at step {step}, t={time:e}")
            }
            Self::Solver(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for MxError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Solver(e) => Some(e),
            _ => None,
        }
    }
}

type Result<T> = std::result::Result<T, MxError>;

/// Replay metadata only. The digest covers the dense sample and the accepted
/// state and charge history, even with trajectory observation disabled.
#[derive(Debug)]
pub struct AcceptedStep {
    pub start: f64,
    pub end: f64,
    pub method: Method,
    pub breakpoint: bool,
    pub events: Vec<Crossing>,
    pub digest: u64,
    prior: Option<f64>,
    rejected: u64,
    lte: u64,
}

impl AcceptedStep {
    fn matches(&self, other: &Self) -> bool {
        self.start.to_bits() == other.start.to_bits()
            && self.end.to_bits() == other.end.to_bits()
            && self.prior.map(f64::to_bits) == other.prior.map(f64::to_bits)
            && self.method == other.method
            && self.breakpoint == other.breakpoint
            && self.rejected == other.rejected
            && self.lte == other.lte
            && self.digest == other.digest
            && self.events.len() == other.events.len()
            && self.events.iter().zip(&other.events).all(|(a, b)| {
                (a.time.to_bits(), a.part, a.slot, a.driver, a.value)
                    == (b.time.to_bits(), b.part, b.slot, b.driver, b.value)
            })
    }
}

/// Signed derivatives in request order and actual storage and solve counts.
#[derive(Debug)]
pub struct Sensitivity {
    pub value: f64,
    pub gradients: Vec<DcMismatchDerivative>,
    pub grid: Vec<AcceptedStep>,
    pub reverse_stages: usize,
    pub replayed_steps: usize,
    pub peak_checkpoints: usize,
    pub peak_buffered_steps: usize,
}

fn validate(sim: &Simulator, stop: f64, objective: TransientObjective) -> Result<()> {
    use MxError::{Invalid, Unsupported};
    let c = &sim.circuit;
    if !(sim.time.is_finite() && stop.is_finite() && stop > sim.time && sim.config.osdi_workers > 0)
    {
        return Err(Invalid("interval or worker count"));
    }
    if !matches!(c.reduced_preset, Some(ReducedPreset::Mx { .. })) {
        return Err(Invalid("expected an mx simulator"));
    }
    if sim.config.white_noise_seed.is_some() || sim.config.noise_fmax.is_some() {
        return Err(Unsupported("transient noise"));
    }
    if !sim.at_initial_dc() || !c.dc_clamps().is_empty() {
        return Err(Unsupported(
            "projected startup, clamp release or non-DC entry",
        ));
    }
    crate::adjoint::check_adjoint_start(sim)?;
    if !c.supports_adjoint() || !c.periodic_memoryless() {
        return Err(Unsupported("hidden device state or delay history"));
    }
    if c.switches.iter().any(|s| s.discrete_control().is_some())
        || sim
            .guards
            .iter()
            .any(|g| g.invasive || !g.actions().is_empty())
        || !c.event_bindings.is_empty()
    {
        return Err(Unsupported("discrete switches or invasive events"));
    }
    if c.has_adapter_bypass() || c.checkpoint_osdi_bypass() || c.core.large_limiter_bank() {
        return Err(Unsupported("native bypass anchors"));
    }
    if c.projects_floating_kcl() || !c.feedthrough_rows().is_empty() || c.modal_rc.is_some() {
        return Err(Unsupported("projected charge equations"));
    }
    // A prescribed plate current may be replaced after the solve. The
    // integrator only does this for branches with no downstream consumers.
    if sim.config.method == Method::SpiceTrap && sim.config.adaptive && c.drivers.is_empty() {
        use TransientObjective::*;
        let reads = |i| match objective {
            Terminal(n)
            | Sample { node: n, .. }
            | Integral { node: n, .. }
            | Average { node: n, .. }
            | Crossing { node: n, .. } => n.0 == i,
            Differential { p, n } => p.0 == i || n.0 == i,
        };
        if c.prescribed_plates().iter().any(|p| reads(p.branch)) {
            return Err(Unsupported("recovered plate-current objective"));
        }
    }
    Ok(())
}

struct Frame {
    step: DenseStep,
    // Driven bridges preserve small algebraic residuals in SpiceTrap
    // history for bitwise replay. Only a direct tape retains these rows.
    bridge_rows: Vec<usize>,
}

// The very same call advances both the live trajectory and a restored mark.
// Retrying to a recorded end time instead would alter break and LTE decisions.
fn advance(sim: &mut Simulator, stop: f64) -> Result<(Frame, AcceptedStep)> {
    let prior = sim.previous_charge_sample().map(|s| s.time);
    let left = sim.x.clone();
    let circuit = sim.circuit.clone();
    let guards = sim.guards.clone();
    let mut bridge_rows = Vec::new();
    let mut at_limit = false;
    if sim.config.method == Method::SpiceTrap
        && !circuit.drivers.is_empty()
        && !circuit.traits().osdi
    {
        for (i, &d) in sim.accepted_qdot().iter().enumerate() {
            if !circuit.trap_storage(i) {
                let limit = circuit.flow_atol(i).min(1e-12);
                at_limit |= (d.abs() - limit).abs() <= 16. * f64::EPSILON * limit;
                if d.abs() <= limit {
                    bridge_rows.push(i);
                }
            }
        }
    }
    let (step, events) = sim.step(stop)?;
    let time = step.end;
    let nonsmooth = |reason| MxError::Nonsmooth { time, reason };
    if !time.is_finite() || time <= step.start || time > stop {
        return Err(MxError::Invalid("invalid accepted time"));
    }
    if !circuit.same_devices(&sim.circuit)
        || !Arc::ptr_eq(&left, &step.first)
        || !Arc::ptr_eq(&sim.x, &step.last)
        || circuit.before_source_jump(step.start, time).is_some()
        || sim.circuit.floating_jump.is_some()
    {
        return Err(nonsmooth("topology change or event projection"));
    }
    if sim.circuit.active_spans().is_some() {
        return Err(MxError::Unsupported("modal RC replacement"));
    }
    if sim.circuit.tral.is_some() {
        let stats = sim.tral_stats();
        if stats.latent_hits != 0 || stats.wake_events != 0 || stats.defect_wakes != 0 {
            return Err(nonsmooth("native latency or wake transition"));
        }
    }
    if guards.iter().any(|g| g.grazing(&step, sim.config.atol)) {
        return Err(nonsmooth("grazing receiver threshold"));
    }
    if step.method == Method::SpiceTrap && at_limit {
        return Err(nonsmooth(
            "bridge residual at the SpiceTrap history threshold",
        ));
    }
    if sim.config.adaptive && (sim.stats.last_lte - 1.).abs() <= 16. * f64::EPSILON {
        return Err(nonsmooth("LTE acceptance boundary"));
    }
    let digest = hash_state(FNV_OFFSET, step.middle, &step.stage);
    let digest = hash_state(digest, time, &step.last);
    let digest = hash_state(digest, step.start, sim.accepted_charge());
    let digest = hash_state(digest, time, sim.accepted_qdot());
    let record = AcceptedStep {
        start: step.start,
        end: time,
        method: step.method,
        breakpoint: circuit.is_corner(time),
        events,
        digest,
        prior,
        rejected: sim.stats.rejected,
        lte: sim.stats.last_lte.to_bits(),
    };
    Ok((Frame { step, bridge_rows }, record))
}

// Incoming cotangents of F and Q are accumulated before restamping the
// parent. A Gear contribution can go past the next endpoint, even across a
// restore. Neither a parent bias nor a Jacobian has to live in a checkpoint.
type Weights = [(f64, f64)];

struct Sample<'a> {
    time: f64,
    x: &'a [f64],
    flags: u32,
    weights: &'a Weights,
}

impl Sample<'_> {
    fn row(&self, n: Node, df: f64, dq: f64) -> f64 {
        if n == GROUND {
            return 0.;
        }
        let (f, q) = self.weights[n.0];
        f * df + q * dq
    }

    fn local(&self, rows: &[Node], stamp: &LocalStamp) -> f64 {
        rows.iter()
            .enumerate()
            .map(|(i, &r)| self.row(r, stamp.f[i], stamp.q[i]))
            .sum()
    }
}

type Partial<'a> = Box<dyn FnMut(&Sample) -> crate::Result<f64> + 'a>;

struct Column<'a> {
    gradient: DcMismatchDerivative,
    partial: Partial<'a>,
}

impl<'a> Column<'a> {
    fn new(nominal: f64, partial: impl FnMut(&Sample) -> crate::Result<f64> + 'a) -> Self {
        Self {
            gradient: DcMismatchDerivative {
                nominal,
                derivative: 0.,
            },
            partial: Box::new(partial),
        }
    }

    // Scan the assembled device table once, even when differentiating
    // thousands of loads. Include both windings for mutual inductances.
    fn prepare(c: &'a Circuit, params: &'a [TransientParameter]) -> crate::Result<Vec<Self>> {
        let names: HashSet<_> = params
            .iter()
            .filter_map(|p| match p {
                TransientParameter::Primitive(name) => Some(name.to_ascii_lowercase()),
                TransientParameter::Osdi(_) => None,
            })
            .collect();
        let mut nonlinear = HashMap::new();
        let parts =
            c.hb_linear_partials(c.core.sens_devices.iter().filter(|(name, d)| match d {
                Device::Mos1(..) | Device::Diode { .. } => {
                    nonlinear
                        .entry(name.to_ascii_lowercase())
                        .and_modify(|v| *v = None)
                        .or_insert(Some(d));
                    false
                }
                Device::Inductor(_) | Device::Mutual { .. } => true,
                Device::Resistor(..)
                | Device::Capacitor(_)
                | Device::DiodeSeries(..)
                | Device::Gain { .. } => names.contains(&name.to_ascii_lowercase()),
                _ => false,
            }))?;
        let mut groups: Vec<Vec<_>> = parts.labels.iter().map(|_| Vec::new()).collect();
        for stamp in parts.stamps {
            groups[stamp.param].push(stamp);
        }
        let mut linear = HashMap::new();
        for ((key, nominal), stamps) in parts.labels.into_iter().zip(groups) {
            linear
                .entry(key.to_ascii_lowercase())
                .and_modify(|v| *v = None)
                .or_insert(Some((nominal, Arc::<[super::sens::Stamp]>::from(stamps))));
        }
        params
            .iter()
            .map(|param| {
                if let TransientParameter::Primitive(name) = param {
                    let key = name.to_ascii_lowercase();
                    let (base, axis) = key.rsplit_once('.').unwrap_or(("", ""));
                    let ambiguous = || crate::error(format!("ambiguous mx parameter {name}"));
                    if let Some(entry) = nonlinear.get(base).filter(|_| axis != "rs") {
                        if linear.contains_key(&key) {
                            return Err(ambiguous());
                        }
                        return Self::nonlinear(c, entry.ok_or_else(ambiguous)?, name, axis);
                    }
                    if let Some(entry) = linear.get(&key) {
                        let (nominal, stamps) = entry.as_ref().ok_or_else(ambiguous)?;
                        let stamps = stamps.clone();
                        return Ok(Self::new(*nominal, move |s| {
                            Ok(stamps
                                .iter()
                                .map(|st| {
                                    let v = voltage(s.x, st.control.0) - voltage(s.x, st.control.1);
                                    s.row(st.rows.0, st.g * v, st.c * v)
                                        - s.row(st.rows.1, st.g * v, st.c * v)
                                })
                                .sum())
                        }));
                    }
                }
                // Delegate source aliases and scoped native parameters to the
                // common transient implementation.
                let nominal = c.transient_derivative(param, std::iter::empty())?.nominal;
                Ok(Self::new(nominal, move |s| {
                    let sample = (s.time, s.x, s.flags, s.weights);
                    Ok(c.transient_derivative(param, std::iter::once(sample))?
                        .derivative)
                }))
            })
            .collect()
    }

    fn nonlinear(
        c: &'a Circuit,
        device: &'a Device,
        name: &str,
        axis: &str,
    ) -> crate::Result<Self> {
        let axis = if axis == "vth0" { "vto" } else { axis };
        let unknown = || crate::error(format!("unsupported mx parameter {name}"));
        match device {
            Device::Mos1(mos, gate, _) => {
                // A multiplier also scales extrinsic series and junction stamps.
                if axis == "m" {
                    return Err(unknown());
                }
                let model = MosPartial::new(mos, gate.as_deref(), axis, mos.multiplier)
                    .ok_or_else(unknown)?;
                let rows = mos.terminals.map(|n| c.residual_row(n));
                let gate = gate
                    .as_ref()
                    .map(|g| (g, g.nodes.map(|n| c.residual_row(n))));
                let axis = axis.to_owned();
                let mut stamp = LocalStamp::default();
                Ok(Self::new(model.nominal, move |s| {
                    model.evaluate(s.time, s.x, s.flags, &mut stamp);
                    let mut d = s.local(&rows, &stamp);
                    if let Some((g, nodes)) = &gate {
                        g.partial(&axis, s.x, &mut stamp);
                        d += s.local(nodes, &stamp);
                    }
                    Ok(d)
                }))
            }
            &Device::Diode { index, cap } => {
                let d = &c.core.diodes[index];
                let (i, (_, nominal, _)) = diode_partials(d, 0., cap)
                    .enumerate()
                    .find(|(_, p)| p.0 == axis)
                    .ok_or_else(unknown)?;
                let (p, n) = (c.residual_row(d.p), c.residual_row(d.n));
                Ok(Self::new(nominal, move |s| {
                    let v = voltage(s.x, d.p) - voltage(s.x, d.n);
                    let (_, _, part) = diode_partials(d, v, cap)
                        .nth(i)
                        .ok_or_else(|| crate::error("missing mx diode stamp"))?;
                    Ok(s.row(p, -part.rhs, part.q) - s.row(n, -part.rhs, part.q))
                }))
            }
            _ => Err(unknown()),
        }
    }
}

struct Sweep<'a> {
    circuit: &'a Circuit,
    columns: Vec<Column<'a>>,
    objective: Measurement,
    lu: PencilLu,
    work: Vec<f64>,
    lambda: Vec<f64>,
    current: Vec<(f64, f64)>,
    older: Vec<(f64, f64)>,
    middle: Vec<(f64, f64)>,
    stages: usize,
}

fn contract(columns: &mut [Column], sample: Sample) -> Result<()> {
    for column in columns {
        column.gradient.derivative += (column.partial)(&sample)?;
        if !column.gradient.derivative.is_finite() || !column.gradient.nominal.is_finite() {
            return Err(crate::error("non-finite mx parameter derivative").into());
        }
    }
    Ok(())
}

impl Sweep<'_> {
    fn solve(
        &mut self,
        f: &crate::linear::Matrix,
        q: &crate::linear::Matrix,
        alpha: f64,
    ) -> Result<()> {
        if !alpha.is_finite() || !crate::linear::all_finite(&self.lambda) {
            return Err(crate::error("non-finite mx adjoint right hand side").into());
        }
        self.lu
            .factor(f, q, alpha)?
            .solve_transpose(&mut self.lambda, &mut self.work);
        if !crate::linear::all_finite(&self.lambda) {
            return Err(crate::error("non-finite mx adjoint solve").into());
        }
        Ok(())
    }

    // At a transient bias, accumulate Fx^T * wF + Qx^T * wQ into the
    // objective seed. The initial DC equation has its own static stamp.
    fn stage(&mut self, time: f64, x: &[f64], alpha: Option<f64>) -> Result<()> {
        let (f, q) = self.circuit.transient_jacobians(time, x)?;
        for (i, &(wf, wq)) in self.current.iter().enumerate() {
            for &(j, v) in f.row(i) {
                self.lambda[j] += wf * v;
            }
            for &(j, v) in q.row(i) {
                self.lambda[j] += wq * v;
            }
        }
        if let Some(alpha) = alpha {
            self.solve(&f, &q, alpha)?;
            self.stages += 1;
            for ((wf, wq), &l) in self.current.iter_mut().zip(&self.lambda) {
                *wf -= l;
                *wq -= alpha * l;
            }
        }
        contract(
            &mut self.columns,
            Sample {
                time,
                x,
                flags: ANALYSIS_TRAN,
                weights: &self.current,
            },
        )?;
        if alpha.is_none() {
            let (f, q) = self.circuit.jacobians(time, x)?;
            self.solve(&f, &q, 0.)?;
            for (w, &l) in self.current.iter_mut().zip(&self.lambda) {
                *w = (-l, 0.);
            }
            contract(
                &mut self.columns,
                Sample {
                    time,
                    x,
                    flags: ANALYSIS_DC | ANALYSIS_STATIC,
                    weights: &self.current,
                },
            )?;
        }
        Ok(())
    }

    fn reverse(&mut self, frame: &Frame, record: &AcceptedStep, next: Option<f64>) -> Result<()> {
        use Method::*;
        let step = &frame.step;
        let h = step.end - step.start;
        let (alpha, back) = match step.method {
            TrBdf2 => (2. / (GAMMA * h), 0.),
            BackwardEuler => (1. / h, 0.),
            Trapezoidal | SpiceTrap => (2. / h, 0.),
            Gear2 => {
                let t = record
                    .prior
                    .filter(|&t| t < step.start)
                    .ok_or(MxError::Invalid("missing Gear history"))?;
                crate::integrate::gear_coefficients(h, step.start - t)
            }
        };
        self.lambda.fill(0.);
        self.objective
            .seed(Some(step.start), step.end, next, &mut self.lambda);
        self.stage(step.end, &step.last, Some(alpha))?;

        // Retire the endpoint. Gear's older parent already has a slot,
        // which becomes the left endpoint of the next reverse step.
        std::mem::swap(&mut self.current, &mut self.older);
        let seed = self.objective.stage_seed(step.start);
        let middle = match step.method {
            TrBdf2 => {
                let weight = 1. / (GAMMA * (2. - GAMMA));
                for (i, &l) in self.lambda.iter().enumerate() {
                    self.current[i].1 += alpha * (1. - weight) * l;
                    self.middle[i] = (0., alpha * weight * l);
                }
                Some((GAMMA, alpha, 1.))
            }
            Gear2 => {
                for (i, &l) in self.lambda.iter().enumerate() {
                    self.current[i].1 += (alpha + back) * l;
                    self.older[i] = (0., -back * l);
                }
                return Ok(());
            }
            method => {
                for (i, &l) in self.lambda.iter().enumerate() {
                    // SpiceTrap clears the left KCL residual on algebraic
                    // rows. Trapezoidal and the TR stage use every row.
                    if method == Trapezoidal
                        || (method == SpiceTrap && self.circuit.trap_storage(i))
                    {
                        self.current[i].0 -= l;
                    }
                    self.current[i].1 += alpha * l;
                }
                if method == SpiceTrap {
                    for &i in &frame.bridge_rows {
                        self.current[i].0 -= self.lambda[i];
                    }
                }
                if let Some((_, _, Midpoint::Half { alpha, flow })) = seed {
                    self.middle.fill((0., 0.));
                    Some((0.5, alpha, flow))
                } else {
                    None
                }
            }
        };
        self.older.fill((0., 0.));
        if let Some((frac, alpha, flow)) = middle {
            std::mem::swap(&mut self.current, &mut self.middle);
            self.lambda.fill(0.);
            if let Some((node, weight, _)) = seed {
                self.lambda[node.0] = weight;
            }
            self.stage(step.start + frac * h, &step.stage, Some(alpha))?;
            std::mem::swap(&mut self.current, &mut self.middle);
            for ((wf, wq), &l) in self.current.iter_mut().zip(&self.lambda) {
                *wf -= flow * l;
                *wq += alpha * l;
            }
        }
        Ok(())
    }
}

// Number of steps coverable by s slots and t recomputation levels. Stop
// before overflow, including for arbitrarily large budgets from a caller.
fn capacity(s: usize, t: usize) -> usize {
    let mut n = 1u128;
    for i in 1..=s.min(t) {
        n = n.saturating_mul(s.max(t) as u128 + i as u128) / i as u128;
        if n >= usize::MAX as u128 {
            return usize::MAX;
        }
    }
    n as usize
}

// Choose the left subtree of the smallest binomial tree covering n
// steps. For a partially filled tree, leave at least C(s+t-2,s-1)
// steps on the right so that neither subtree needs another level.
fn split(n: usize, slots: usize) -> usize {
    if n <= 1 || slots == 1 {
        return n;
    }
    if slots >= n - 1 {
        return 1;
    }
    let (mut lo, mut hi) = (1, n - 1);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if capacity(slots, mid) < n {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    capacity(slots, lo).min(n - capacity(slots - 1, lo))
}

// The adaptive horizon is known only after the forward pass. Traverse
// the right spine of its binomial tree, freeing the deepest slot as soon
// as its step is reversed. Only one DenseStep is live during replay.
fn revolve(
    sim: &mut Simulator,
    entry: Arc<SimSnapshot>,
    budget: usize,
    grid: &[AcceptedStep],
    sweep: &mut Sweep,
) -> Result<(usize, usize)> {
    let mut marks = vec![(0, entry)];
    let mut peak = 1;
    let mut replayed = 0;
    let stop = grid[grid.len() - 1].end;
    for end in (1..=grid.len()).rev() {
        let &(start, ref state) = marks.last().ok_or(MxError::Invalid("empty replay stack"))?;
        sim.restore(state)?;
        let mut next = start + split(end - start, budget - marks.len() + 1);
        for (i, record) in grid.iter().enumerate().take(end).skip(start) {
            if i == next {
                marks.push((i, sim.snapshot()?));
                peak = peak.max(marks.len());
                next = i + split(end - i, budget - marks.len() + 1);
            }
            let (frame, actual) = advance(sim, stop)?;
            replayed += 1;
            if !record.matches(&actual) {
                return Err(MxError::ReplayMismatch {
                    step: i,
                    time: record.end,
                });
            }
            if i + 1 == end {
                sweep.reverse(&frame, record, grid.get(end).map(|s| s.end))?;
            }
        }
        if marks.last().is_some_and(|m| m.0 == end - 1) {
            marks.pop();
        }
    }
    Ok((peak, replayed))
}

/// Advance an mx simulator from its unclamped DC bias and differentiate a
/// scalar objective. Both storage modes visit stages in the same reverse
/// order. Replay has a private simulator and leaves the caller at `stop`.
///
/// Smooth source corners and passive receiver observations are allowed.
/// An unmodeled projection, native affine history or invasive event fails
/// closed. An error after stepping can leave the simulator partially advanced.
///
/// Parameter names refer to the assembled circuit. Supported axes include
/// R, C, MOS1 .w, .l, .vto (signed), .kp and diode .is.
pub fn sensitivity(
    sim: &mut Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    storage: Storage,
) -> Result<Sensitivity> {
    validate(sim, stop, objective)?;
    let n = sim.x.len();
    let mut measurement = Measurement::new(objective, sim.time, stop, n)?;
    let circuit = sim.circuit.worker_clone()?;
    let columns = Column::prepare(&circuit, params)?;
    let initial = sim.x.clone();
    let entry = match storage {
        Storage::Direct => None,
        Storage::Revolve { checkpoints: 0 } => return Err(MxError::Invalid("zero checkpoints")),
        Storage::Revolve { checkpoints } => Some((checkpoints, sim.snapshot()?)),
    };
    let mut grid = Vec::new();
    let mut tape = Vec::new();
    sim.with_mx_defect_governor(|sim| -> Result<()> {
        while sim.time < stop {
            let (frame, record) = advance(sim, stop)?;
            measurement.observe_step(sim, &frame.step, record.prior)?;
            grid.push(record);
            if entry.is_none() {
                tape.push(frame);
            }
        }
        Ok(())
    })?;
    let value = measurement.value()?;
    let mut sweep = Sweep {
        circuit: &circuit,
        columns,
        objective: measurement,
        lu: PencilLu::new(),
        work: vec![0.; n],
        lambda: vec![0.; n],
        current: vec![(0., 0.); n],
        older: vec![(0., 0.); n],
        middle: vec![(0., 0.); n],
        stages: 0,
    };
    let peak_buffered_steps = tape.len().max(1);
    let (peak_checkpoints, replayed_steps) = if let Some((budget, state)) = entry {
        let mut replay = sim.replay(&state)?;
        replay.with_mx_defect_governor(|sim| revolve(sim, state, budget, &grid, &mut sweep))?
    } else {
        for (i, frame) in tape.iter().enumerate().rev() {
            sweep.reverse(frame, &grid[i], grid.get(i + 1).map(|r| r.end))?;
        }
        (0, 0)
    };
    let first = &grid[0];
    sweep.lambda.fill(0.);
    sweep
        .objective
        .seed(None, first.start, Some(first.end), &mut sweep.lambda);
    sweep.stage(first.start, &initial, None)?;
    Ok(Sensitivity {
        value,
        gradients: sweep.columns.into_iter().map(|c| c.gradient).collect(),
        grid,
        reverse_stages: sweep.stages,
        peak_checkpoints,
        peak_buffered_steps,
        replayed_steps,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{api, parse_netlist, parse_spice_str, ErrPreset, SsE2l, Threshold, TralConfig};
    use TransientObjective::Terminal;

    // Mn1 alone uses nx, so varying a model parameter changes exactly
    // the assembled instance named by the adjoint. Dclamp has both stored
    // diffusion charge and a conducting DC operating point.
    const NAMES: [&str; 7] = [
        "Rload",
        "Cload",
        "Mn1.w",
        "Mn1.l",
        "Mn1.vto",
        "Mn1.kp",
        "Dclamp.is",
    ];
    const NOMINAL: [f64; 7] = [6200., 40e-15, 2.2e-6, 0.5e-6, 0.38, 160e-6, 2e-14];
    const STOP: f64 = 610e-12;

    fn chain([r, c, w, l, vt, kp, is]: [f64; 7], workers: usize) -> crate::Result<Simulator> {
        let deck = format!(
            ".options reltol=2.5e-4 v_bypass=1e-4 method=trap errpreset=liberal
Vdd vdd 0 1.2
Vin in 0 PWL(0 0 100p 0 420p 1.2 820p 1.2 1140p 0)
Mn1 a in 0 0 nx W={w:e} L={l:e}
Mp1 a in vdd vdd pd W=4u L=0.5u
C1 a 0 20f
Mn2 b a 0 0 nd W=2u L=0.5u
Mp2 b a vdd vdd pd W=4u L=0.5u
C2 b 0 25f
Mn3 out b 0 0 nd W=2u L=0.5u
Mp3 out b vdd vdd pd W=4u L=0.5u
Rload out 0 {r:e}
Cload out 0 {c:e}
Dclamp out 0 dlim
.model nx nmos (level=1 vto={vt:e} kp={kp:e} lambda=0.04 cgso=2e-10 cgdo=2e-10)
.model nd nmos (level=1 vto=0.4 kp=170u lambda=0.04)
.model pd pmos (level=1 vto=-0.4 kp=85u lambda=0.04)
.model dlim D(is={is:e} tt=1.5p cjo=3f)
.tran 3p 610p"
        );
        let mut circuit = parse_netlist(&deck)?;
        let mut config =
            parse_spice_str(&format!("chain\n{deck}\n.end"), None)?.transient_config()?;
        // Match sim's default mx expansion on a deck without reducible
        // parasitics or parallel devices. Keep the TRAL request intact.
        circuit.tighten_initial_dc();
        circuit.set_adapter_mode(api::AdapterMode::Mx)?;
        circuit.set_reduced_preset(Some(ReducedPreset::Mx {
            reference_max_step: 4. * config.max_step,
        }));
        config.max_step *= 6.;
        config.reduced_newton = true;
        config.reduced_step_control = true;
        config.step_ladder = true;
        config.osdi_workers = workers;
        config.tral = Some(TralConfig {
            certify: true,
            rho_v: 2.5e-4,
            ..Default::default()
        });
        let out = circuit.node("out").unwrap();
        let receiver = SsE2l::new(
            out,
            Threshold::Absolute {
                low: 0.3,
                high: 0.4,
            },
            0,
            0,
            api::AmsDriverHandle {
                net: api::AmsSignalId(1),
                ordinal: 0,
            },
        );
        Simulator::new(circuit, config, vec![receiver], true)
    }

    fn solve(workers: usize, storage: Storage) -> Result<(Simulator, Sensitivity)> {
        let mut sim = chain(NOMINAL, workers)?;
        let y = sim.circuit.node("out").unwrap();
        let params = NAMES.map(|s| TransientParameter::Primitive(s.into()));
        let result = sensitivity(&mut sim, STOP, Terminal(y), &params, storage)?;
        Ok((sim, result))
    }

    // Reparse, solve DC and run the adaptive controller independently for
    // each perturbation. Do not prescribe step sizes or replay a tape.
    fn voltage_at_stop(values: [f64; 7], grid: &[AcceptedStep]) -> crate::Result<f64> {
        let mut sim = chain(values, 1)?;
        let out = sim.circuit.node("out").unwrap();
        sim.with_mx_defect_governor(|sim| {
            for step in grid {
                let (s, events) = sim.step(STOP)?;
                assert_eq!(
                    (s.end.to_bits(), s.method),
                    (step.end.to_bits(), step.method)
                );
                assert_eq!(events.len(), step.events.len());
            }
            assert_eq!(sim.time, STOP);
            Ok(sim.voltage(out))
        })
    }

    fn relative(a: f64, b: f64) -> f64 {
        assert!(a.is_finite() && b.is_finite() && b != 0.);
        (a - b).abs() / b.abs()
    }

    #[test]
    fn inverter_chain_two_scale_central_differences() -> Result<()> {
        let (_, direct) = solve(1, Storage::Direct)?;
        let (_, replay) = solve(1, Storage::Revolve { checkpoints: 3 })?;
        assert_eq!(direct.replayed_steps, 0);
        assert_eq!(direct.peak_buffered_steps, direct.grid.len());
        assert_eq!(replay.peak_checkpoints, 3);
        assert_eq!(replay.peak_buffered_steps, 1);
        // C(3+6,3) < 94 <= C(3+7,3). One full replay plus the
        // binomial recomputation cost 7*94 - C(3+7,6).
        assert_eq!(replay.replayed_steps, 94 + 7 * 94 - 210);
        assert_eq!(direct.value.to_bits(), replay.value.to_bits());
        assert_eq!(direct.reverse_stages, direct.grid.len());
        for method in [Method::BackwardEuler, Method::SpiceTrap, Method::Gear2] {
            assert!(direct.grid.iter().any(|r| r.method == method));
        }
        assert!(direct.grid.iter().any(|r| !r.events.is_empty()));
        for (i, &p) in NOMINAL.iter().enumerate() {
            let fd = |h: f64| -> crate::Result<f64> {
                let at = |delta| {
                    let mut values = NOMINAL;
                    values[i] += delta;
                    voltage_at_stop(values, &direct.grid)
                };
                Ok((at(h)? - at(-h)?) / (2. * h))
            };
            let h = p * 1e-4;
            let (wide, fine) = (fd(h)?, fd(h / 2.)?);
            let d = direct.gradients[i];
            let r = replay.gradients[i];
            assert_eq!(d.derivative.to_bits(), r.derivative.to_bits());
            assert!(relative(d.nominal, p) < 1e-14);
            let error = relative(d.derivative, fine).max(relative(r.derivative, wide));
            println!(
                "{}  direct={:e}  revolve={:e}  h={wide:e}  h/2={fine:e}  relative={error:e}",
                NAMES[i], d.derivative, r.derivative
            );
            assert!(relative(wide, fine) <= 1e-6 && error <= 1e-6);
        }
        Ok(())
    }

    #[test]
    fn v44_forward_hash_and_worker_determinism() -> Result<()> {
        // REBASELINE-2 for V44 with canonical MNA ordering and shared device kernels.
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        const REBASELINE_2: u64 = 0x1620_efc3_223d_09ca;
        let (one, reference) = solve(1, Storage::Direct)?;
        let expected = one.trajectory_digest();
        assert!(expected.is_some());
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        assert_eq!(expected, Some(REBASELINE_2));
        assert_eq!(one.config.method, Method::SpiceTrap);
        assert_eq!(one.config.errpreset, ErrPreset::Liberal);
        assert_eq!(one.circuit.newton_tolerances()[0], 2.5e-4);
        assert!(one.config.tral.unwrap().certify);
        assert!(one.stats.lte_rejected > 0);
        assert_eq!(reference.grid.len(), 94);
        let mut events = reference.grid.iter().flat_map(|step| &step.events);
        let crossing = events.next().unwrap();
        assert_eq!(crossing.value, crate::Logic::Low);
        assert!((crossing.time * 1e12 - 583.0482596694843).abs() <= 0.05);
        assert!(events.next().is_none());
        for workers in [1, 4, 8] {
            let mut plain = chain(NOMINAL, workers)?;
            plain.with_mx_defect_governor(|sim| -> crate::Result<()> {
                while sim.time < STOP {
                    sim.step(STOP)?;
                }
                Ok(())
            })?;
            assert_eq!(plain.trajectory_digest(), expected);
            for storage in [Storage::Direct, Storage::Revolve { checkpoints: 4 }] {
                let (sim, r) = solve(workers, storage)?;
                assert_eq!(sim.trajectory_digest(), expected);
                assert_eq!(r.value.to_bits(), reference.value.to_bits());
                assert_eq!(sim.stats.accepted, plain.stats.accepted);
                assert_eq!(sim.stats.rejection_reasons, plain.stats.rejection_reasons);
                assert_eq!(r.grid.len(), reference.grid.len());
                assert!(r
                    .grid
                    .iter()
                    .zip(&reference.grid)
                    .all(|(a, b)| a.matches(b)));
                for (a, b) in r.gradients.iter().zip(&reference.gradients) {
                    assert_eq!(a.derivative.to_bits(), b.derivative.to_bits());
                }
            }
        }
        println!("V44 mx 1T, 4T and 8T waveform {:#018x}", expected.unwrap());
        Ok(())
    }

    #[test]
    fn one_slot_and_full_budget_use_the_same_reverse_order() -> Result<()> {
        let (_, one) = solve(1, Storage::Revolve { checkpoints: 1 })?;
        let (_, all) = solve(
            1,
            Storage::Revolve {
                checkpoints: usize::MAX,
            },
        )?;
        let n = one.grid.len();
        assert_eq!(one.peak_checkpoints, 1);
        assert_eq!(all.peak_checkpoints, n);
        assert_eq!(one.replayed_steps, n * (n + 1) / 2);
        assert_eq!(all.replayed_steps, 2 * n - 1);
        for (a, b) in one.gradients.iter().zip(&all.gradients) {
            assert_eq!(a.derivative.to_bits(), b.derivative.to_bits());
        }
        assert!(matches!(
            solve(1, Storage::Revolve { checkpoints: 0 }),
            Err(MxError::Invalid(_))
        ));
        Ok(())
    }

    #[test]
    fn dense_crossing_and_method_overrides() -> Result<()> {
        use crate::adjoint::CrossingDirection;
        const END: f64 = 1.25e-9;
        for method in [
            Method::SpiceTrap,
            Method::Gear2,
            Method::TrBdf2,
            Method::Trapezoidal,
            Method::BackwardEuler,
        ] {
            let make = |r: f64| -> crate::Result<_> {
                let mut c = parse_netlist(&format!(
                    "Vin in 0 PWL(0 0 100p 0 1.5n 1)\nR1 in out {r:e}\nC1 out 0 1p"
                ))?;
                c.tighten_initial_dc();
                c.set_reduced_preset(Some(ReducedPreset::Mx {
                    reference_max_step: 2e-11,
                }));
                Simulator::new(
                    c,
                    crate::Config {
                        method,
                        errpreset: ErrPreset::Liberal,
                        reduced_newton: true,
                        reduced_step_control: true,
                        step_ladder: true,
                        rtol: 2.5e-4,
                        atol: 1e-6,
                        max_step: 3e-11,
                        initial_step: 3e-11,
                        observe_trajectory_hash: false,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )
            };
            let mut sim = make(1000.)?;
            let node = sim.circuit.node("out").unwrap();
            let objective = TransientObjective::Crossing {
                node,
                threshold: 0.21,
                direction: CrossingDirection::Rising,
            };
            let r = sensitivity(
                &mut sim,
                END,
                objective,
                &[TransientParameter::Primitive("R1".into())],
                Storage::Revolve { checkpoints: 2 },
            )?;
            if method == Method::Gear2 {
                // The first step leaving a source corner is self-starting.
                assert!(r
                    .grid
                    .windows(2)
                    .any(|s| s[0].breakpoint && s[1].method == Method::TrBdf2));
            }
            // Locate the edge independently on the dense polynomial.
            let edge = |resistance| -> crate::Result<f64> {
                let mut sim = make(resistance)?;
                for record in &r.grid {
                    let (step, _) = sim.step(END)?;
                    assert_eq!(
                        (step.end.to_bits(), step.method),
                        (record.end.to_bits(), record.method)
                    );
                    if step.last[node.0] >= 0.21 {
                        let (mut lo, mut hi) = (0., 1.);
                        for _ in 0..55 {
                            let mid = 0.5 * (lo + hi);
                            if step.node_at(node, mid) < 0.21 {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        return Ok(step.time_at(hi));
                    }
                }
                Err(crate::error("missing RC crossing"))
            };
            let fd = (edge(1000.01)? - edge(999.99)?) / 0.02;
            assert!(relative(r.gradients[0].derivative, fd) < 1e-6, "{method:?}");
        }
        Ok(())
    }

    #[test]
    fn fails_closed_at_invasive_or_grazing_events() -> Result<()> {
        for storage in [Storage::Direct, Storage::Revolve { checkpoints: 2 }] {
            let mut sim = chain(NOMINAL, 1)?;
            let y = Terminal(sim.circuit.node("out").unwrap());
            sim.guards[0].invasive = true;
            assert!(matches!(
                sensitivity(&mut sim, STOP, y, &[], storage),
                Err(MxError::Unsupported(_))
            ));
            assert_eq!(sim.time, 0.);
            // A stationary contact need not publish a crossing.
            sim.guards[0].invasive = false;
            sim.guards[0].pad = sim.circuit.node("in").unwrap();
            sim.guards[0].threshold = Threshold::Absolute { low: 0., high: 0. };
            assert!(matches!(
                sensitivity(&mut sim, STOP, y, &[], storage),
                Err(MxError::Nonsmooth {
                    reason: "grazing receiver threshold",
                    ..
                })
            ));
        }
        Ok(())
    }
}
