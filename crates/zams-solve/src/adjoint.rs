//! Discrete transient sensitivities on smooth intervals and fixed event paths.
//! Step sizes and source breakpoints are held fixed. Devices
//! must have smooth, memoryless f(t,x), q(t,x) with unlimited bias
//! Jacobians sampled in the corresponding analysis (e.g. MOS1 and quasi-static PSP103).
//! Positive charge flows from ground **into** the selected KCL node.

use crate::checkpoint_sens::{AnchorAdjoints, TralStage, TralStep, TralTrace};
use crate::linear::{Csc, Matrix};
use crate::sparse_lu::{CscPattern, GpLu};
use crate::DcMismatchDerivative;
use crate::{error, Circuit, Method, Node, Result, Simulator, GAMMA};
pub use crate::{
    DcMismatchParameter as TransientParameter, DcMismatchProjection as TransientMismatch,
};
use std::borrow::Cow;
use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;
pub use zams_osdi::ParamScope;

mod cell;
mod compat;
mod crossing;
pub mod danskin_mpp;
pub mod dwr_estimator;
mod heatmap;
mod lu;
pub(crate) use lu::{AdjointLu, AdjointPool};
mod noise;
pub use noise::{NoiseOptions, TransientNoise};
mod screening;
pub use cell::Monodromy;
pub(crate) use cell::Tone;
pub use cell::{
    CellError, CellPath, CellTape, DefectEvaluator, ErrorLedger, Event, GuardId, LedgerWindow,
    TiePolicy, Uncertified,
};
pub(crate) use compat::{factor, LuTemplatePool, PencilLu};
pub(crate) use crossing::{checked_slew, step_roots};
pub use crossing::{CrossingDirection, CrossingSpec, TimingSensitivity};
pub(crate) use screening::normal_tail;
pub use screening::{
    RareEventBoundary, RareEventGradient, RareEventScreen, YieldEstimate, YieldLimit,
};

/// Samples and windows use linear interpolation of accepted endpoints.
/// Threshold crossings use the integrator's dense output.
/// Times are absolute seconds. Windows must be contained in the recorded interval.
#[derive(Clone, Copy, Debug)]
pub enum TransientObjective {
    Terminal(Node),
    /// Voltage at an absolute time on the accepted endpoint interpolant.
    Sample {
        node: Node,
        time: f64,
    },
    Differential {
        p: Node,
        n: Node,
    },
    /// Unnormalized area in volt-seconds.
    Integral {
        node: Node,
        t1: f64,
        t2: f64,
    },
    /// Integral divided by the window duration.
    Average {
        node: Node,
        t1: f64,
        t2: f64,
    },
    /// First simple edge inside the interval. A kink at the threshold is ambiguous.
    Crossing {
        node: Node,
        threshold: f64,
        direction: CrossingDirection,
    },
}

// How the simulator obtained the interior sample of a DenseStep.
#[derive(Clone, Copy)]
pub(crate) enum Midpoint {
    TrBdf2,
    Half { alpha: f64, flow: f64 },
    History(f64),
    Chord,
}

impl Midpoint {
    fn new(sim: &Simulator, step: &crate::DenseStep, prior: Option<f64>) -> Result<Self> {
        let h = step.end - step.start;
        Ok(if sim.linear_midpoint(step) {
            Self::Chord
        } else {
            match step.method {
                Method::TrBdf2 => Self::TrBdf2,
                Method::BackwardEuler => Self::Half {
                    alpha: 2. / h,
                    flow: 0.,
                },
                Method::Trapezoidal => Self::Half {
                    alpha: 4. / h,
                    flow: 1.,
                },
                Method::Gear2 | Method::SpiceTrap => {
                    Self::History(prior.ok_or_else(|| error("missing dense midpoint history"))?)
                }
            }
        })
    }
}

struct CrossingSeed {
    start: f64,
    end: f64,
    older: Option<(f64, f64)>,
    weights: [f64; 3],
    midpoint: Midpoint,
}

/// Streaming value and linearization. Only the first matching bracket needs
/// to survive the forward pass. Window weights are local to adjacent steps.
pub(crate) struct Measurement {
    objective: TransientObjective,
    value: f64,
    crossing: Option<CrossingSeed>,
    knot_slope: Option<f64>,
    previous_secant: Option<(f64, f64)>,
    span: crossing::CrossingSpan,
}

impl Measurement {
    pub(crate) fn new(
        objective: TransientObjective,
        start: f64,
        stop: f64,
        size: usize,
    ) -> Result<Self> {
        use TransientObjective::*;
        let valid = |node: Node| node.0 < size;
        let ok = match objective {
            Terminal(node) => valid(node),
            Sample { node, time } => valid(node) && start <= time && time <= stop,
            Differential { p, n } => valid(p) && (valid(n) || n == crate::GROUND),
            Integral { node, t1, t2 } | Average { node, t1, t2 } => {
                valid(node) && start <= t1 && t1 < t2 && t2 <= stop && (t2 - t1).is_finite()
            }
            Crossing {
                node, threshold, ..
            } => valid(node) && threshold.is_finite(),
        };
        if !ok {
            return Err(error(
                "invalid transient objective node, time window or threshold",
            ));
        }
        Ok(Self {
            objective,
            value: 0.,
            crossing: None,
            knot_slope: None,
            previous_secant: None,
            span: Default::default(),
        })
    }

    // Integrate each linear basis function over the clipped step. Compute
    // both distances directly to retain precision near either endpoint.
    fn quadrature(&self, a: f64, b: f64) -> [f64; 2] {
        use TransientObjective::*;
        let (t1, t2, scale) = match self.objective {
            Integral { t1, t2, .. } => (t1, t2, 1.),
            Average { t1, t2, .. } => (t1, t2, t2 - t1),
            _ => unreachable!(),
        };
        let (lo, hi) = (a.max(t1), b.min(t2));
        if lo >= hi {
            return [0.; 2];
        }
        let area = 0.5 * ((hi - lo) / scale);
        [
            area * (((b - lo) + (b - hi)) / (b - a)),
            area * (((lo - a) + (hi - a)) / (b - a)),
        ]
    }

    fn observe(
        &mut self,
        a: f64,
        x: &[f64],
        b: f64,
        y: &[f64],
        interior: (&[f64], Midpoint),
        atol: f64,
    ) -> Result<()> {
        use TransientObjective::*;
        match self.objective {
            Terminal(node) => self.value = y[node.0],
            Sample { node, time } => {
                if a <= time && time <= b {
                    self.value =
                        ((b - time) / (b - a)) * x[node.0] + ((time - a) / (b - a)) * y[node.0];
                }
            }
            Differential { p, n } => self.value = y[p.0] - crate::voltage(y, n),
            Integral { node, .. } | Average { node, .. } => {
                let [left, right] = self.quadrature(a, b);
                self.value += left * x[node.0] + right * y[node.0];
            }
            Crossing {
                node,
                threshold,
                direction,
            } => {
                let (stage, midpoint) = interior;
                let values = [x, stage, y].map(|s| s[node.0] - threshold);
                self.observe_crossing(a, b, values, midpoint, direction, atol)?;
            }
        }
        Ok(())
    }

    pub(crate) fn observe_step(
        &mut self,
        sim: &Simulator,
        step: &crate::DenseStep,
        prior: Option<f64>,
    ) -> Result<()> {
        let mid = Midpoint::new(sim, step, prior)?;
        self.observe(
            step.start,
            &step.first,
            step.end,
            &step.last,
            (&step.stage, mid),
            sim.config.atol,
        )
    }

    pub(crate) fn stage_seed(&self, start: f64) -> Option<(Node, f64, Midpoint)> {
        let seed = self.crossing.as_ref()?;
        let TransientObjective::Crossing { node, .. } = self.objective else {
            unreachable!()
        };
        (start == seed.start && seed.weights[1] != 0.).then_some((
            node,
            seed.weights[1],
            seed.midpoint,
        ))
    }

    pub(crate) fn value(&self) -> Result<f64> {
        self.span.finish()?;
        if self.knot_slope.is_some() {
            return Err(crate::api::AmsError::CrossingUnresolved(
                "non-differentiable crossing at the end of the observation interval",
            ));
        }
        if matches!(self.objective, TransientObjective::Crossing { .. }) && self.crossing.is_none()
        {
            return Err(crate::api::AmsError::CrossingUnresolved(
                "no matching threshold crossing in transient interval",
            ));
        }
        if !self.value.is_finite() {
            return Err(error("non-finite transient objective"));
        }
        Ok(self.value)
    }

    // Seed before *any* history terms, including a two-step Gear contribution.
    pub(crate) fn seed(&self, prev: Option<f64>, t: f64, next: Option<f64>, rhs: &mut [f64]) {
        use TransientObjective::*;
        match self.objective {
            Terminal(node) if next.is_none() => rhs[node.0] = 1.,
            Sample { node, time } => {
                rhs[node.0] = if t == time {
                    1.
                } else if t < time {
                    next.filter(|&b| time < b)
                        .map_or(0., |b| (b - time) / (b - t))
                } else {
                    prev.filter(|&a| a < time)
                        .map_or(0., |a| (time - a) / (t - a))
                };
            }
            Differential { p, n } if next.is_none() => {
                rhs[p.0] = 1.;
                if n != crate::GROUND {
                    rhs[n.0] -= 1.;
                }
            }
            Integral { node, .. } | Average { node, .. } => {
                rhs[node.0] = prev.map_or(0., |a| self.quadrature(a, t)[1])
                    + next.map_or(0., |b| self.quadrature(t, b)[0]);
            }
            Crossing { node, .. } => {
                if let Some(seed) = &self.crossing {
                    if t == seed.start {
                        rhs[node.0] = seed.weights[0];
                    } else if t == seed.end {
                        rhs[node.0] = seed.weights[2];
                    } else if let Some((_, w)) = seed.older.filter(|&(time, _)| t == time) {
                        rhs[node.0] = w;
                    }
                }
            }
            _ => {}
        }
    }
}

struct Bias<M = Matrix> {
    t: f64,
    x: Arc<[f64]>,
    f: M,
    q: M,
}

impl Bias<Arc<Matrix>> {
    fn sample(c: &Circuit, t: f64, x: Arc<[f64]>, fixed: Option<&Self>) -> Result<Self> {
        if !t.is_finite() || x.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite adjoint bias"));
        }
        let (f, q) = if let Some(first) = fixed {
            (first.f.clone(), first.q.clone())
        } else {
            let (f, q) = c.transient_jacobians(t, &x)?;
            (Arc::new(f), Arc::new(q))
        };
        Ok(Self { t, x, f, q })
    }
}

/// Factor the implicit stage Jacobian dF/dx + alpha dQ/dx. The same sparse
/// factors solve forward tangent and transposed adjoint systems. Pass the
/// sampled transient Jacobians for a dynamic stage, or DC clamps on entry.
pub fn step_linearize(flow: &Matrix, charge: &Matrix, alpha: f64, clamps: &[Node]) -> Result<GpLu> {
    let mut stage = StageCsc::new();
    stage.assemble(flow, charge, alpha, clamps)?;
    // Preserve the concrete return type used by phase noise and replay.
    compat::factor_fresh(&stage.pattern, &stage.values)
}

// Matrix rows are sorted and unique. Match Matrix::add: ignore each zero
// stamp (including underflow after scaling), but keep a slot if two nonzero
// stamps cancel. Add flow first, with exactly one rounding of alpha * q.
fn stage_row(
    flow: &[(usize, f64)],
    charge: &[(usize, f64)],
    alpha: f64,
    mut emit: impl FnMut(usize, f64),
) {
    let mut q = charge
        .iter()
        .map(|&(j, v)| (j, alpha * v))
        .filter(|&(_, v)| v != 0.)
        .peekable();
    for &(j, f) in flow {
        if f == 0. {
            continue;
        }
        while let Some((k, v)) = q.next_if(|&(k, _)| k < j) {
            emit(k, v);
        }
        let value = match q.next_if(|&(k, _)| k == j) {
            Some((_, v)) => f + v,
            None => f,
        };
        emit(j, value);
    }
    for (j, v) in q {
        emit(j, v);
    }
}

pub(crate) struct StageCsc {
    pattern: CscPattern,
    values: Vec<f64>,
    clamped: Vec<bool>,
}

impl StageCsc {
    pub(crate) fn new() -> Self {
        Self {
            pattern: CscPattern {
                n: 0,
                col_ptr: vec![],
                row_idx: vec![],
            },
            values: vec![],
            clamped: vec![],
        }
    }

    // Floquet steps use the same zero-stamp and cancellation rules as
    // step_linearize, with no DC clamps.
    pub(crate) fn pencil(
        &mut self,
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
    ) -> Result<(&CscPattern, &[f64])> {
        self.assemble(flow, charge, alpha, &[])?;
        Ok((&self.pattern, &self.values))
    }

    fn assemble(
        &mut self,
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
        clamps: &[Node],
    ) -> Result<()> {
        let n = flow.dim();
        if charge.dim() != n || !alpha.is_finite() || clamps.iter().any(|r| r.0 >= n) {
            return Err(error("invalid stage linearization"));
        }
        self.clamped.clear();
        if !clamps.is_empty() {
            self.clamped.resize(n, false);
            for node in clamps {
                self.clamped[node.0] = true;
            }
        }
        let clamped = |i: usize| !clamps.is_empty() && self.clamped[i];
        let CscPattern {
            n: dim,
            col_ptr,
            row_idx,
        } = &mut self.pattern;
        *dim = n;
        col_ptr.clear();
        col_ptr.resize(n + 1, 0);
        for i in 0..n {
            if clamped(i) {
                col_ptr[i + 1] += 1;
            } else {
                stage_row(flow.row(i), charge.row(i), alpha, |j, _| {
                    col_ptr[j + 1] += 1
                });
            }
        }
        for j in 0..n {
            col_ptr[j + 1] += col_ptr[j];
        }
        row_idx.resize(col_ptr[n], 0);
        self.values.resize(col_ptr[n], 0.);
        // Scatter in increasing row order, using column starts as cursors.
        for i in 0..n {
            let mut write = |j: usize, v| {
                let slot = col_ptr[j];
                col_ptr[j] += 1;
                row_idx[slot] = i;
                self.values[slot] = v;
            };
            if clamped(i) {
                write(i, 1.);
            } else {
                stage_row(flow.row(i), charge.row(i), alpha, write);
            }
        }
        col_ptr.rotate_right(1);
        col_ptr[0] = 0;
        Ok(())
    }
}

fn same_pattern(a: &CscPattern, b: &CscPattern) -> bool {
    a.n == b.n && a.col_ptr == b.col_ptr && a.row_idx == b.row_idx
}

// Projections and integration stages can alternate patterns. Keep a bounded
// set of immutable plans, never the numerical pivots of an earlier stage.
type Templates<T> = VecDeque<(Arc<CscPattern>, T)>;

fn template<'a, T>(
    templates: &'a mut Templates<T>,
    pattern: &CscPattern,
    analyze: impl FnOnce(&CscPattern) -> Result<T>,
) -> Result<&'a (Arc<CscPattern>, T)> {
    if let Some(i) = templates.iter().position(|(p, _)| same_pattern(p, pattern)) {
        return Ok(&templates[i]);
    }
    let plan = analyze(pattern)?;
    if templates.len() == 4 {
        templates.pop_front();
    }
    templates.push_back((Arc::new(pattern.clone()), plan));
    Ok(templates.back().unwrap())
}

fn matrix_csc(a: &Matrix) -> (CscPattern, Vec<f64>) {
    let csc = Csc::from(a);
    let pattern = CscPattern {
        n: a.dim(),
        col_ptr: csc.offsets,
        row_idx: csc.row_indices,
    };
    (pattern, csc.values)
}

// A stage residual is f_k + alpha*q_k - I_k minus the sum over
// its parents of (charge*q_j - flow*(f_j - I_j)).
struct History {
    parent: usize,
    charge: f64,
    flow: f64,
}

impl History {
    // The integrator keeps the incoming charge but takes the TR flow
    // from the projected right limit. Its state and parameter weights
    // must both follow that same split.
    fn propagate(
        &self,
        parent: &Bias<Arc<Matrix>>,
        lambda: &[f64],
        rhs: &mut [f64],
        weights: Option<&mut [(f64, f64)]>,
        jumps: &mut JumpAdjoints,
    ) {
        let mut flow = self.flow;
        if flow != 0. {
            if let Some(jump) = jumps.points.get_mut(&self.parent) {
                for (i, &l) in lambda.iter().enumerate() {
                    jump.weights[i].0 -= flow * l;
                    for &(j, g) in jump.post.f.row(i) {
                        jump.rhs[j] -= flow * g * l;
                    }
                }
                flow = 0.;
            }
        }
        if let Some(w) = weights {
            for (v, &l) in w.iter_mut().zip(lambda) {
                v.0 -= flow * l;
                v.1 += self.charge * l;
            }
        }
        Self { flow, ..*self }.pullback(parent, lambda, rhs);
    }

    fn pullback(&self, parent: &Bias<Arc<Matrix>>, lambda: &[f64], rhs: &mut [f64]) {
        for (i, &l) in lambda.iter().enumerate() {
            for &(j, v) in parent.q.row(i) {
                rhs[j] += self.charge * v * l;
            }
            if self.flow != 0. {
                for &(j, v) in parent.f.row(i) {
                    rhs[j] -= self.flow * v * l;
                }
            }
        }
    }
}

pub(crate) fn stationary_tr_bdf2(step: &crate::DenseStep) -> bool {
    step.method == Method::TrBdf2
        && step.first.as_ref() == step.stage.as_slice()
        && step.first == step.last
}

// The forward BDF stage forms alpha * (left + weight * (middle - left)).
// At a stationary step the difference vanishes. Use complementary weights
// there so the adjoint of a settled branch current cancels a constant charge
// exactly. Preserve the established rounding for moving trajectories.
pub(crate) fn tr_bdf2_history_weights(alpha: f64, stationary: bool) -> (f64, f64) {
    let weight = 1. / (GAMMA * (2. - GAMMA));
    let middle = alpha * weight;
    let left = if stationary {
        alpha - middle
    } else {
        alpha * (1. - weight)
    };
    (left, middle)
}

// Gear indexes [older, left, end]. Other methods index [left, (TR stage), end].
fn stage_history(
    method: Method,
    h: f64,
    stage: usize,
    older_h: Option<f64>,
    stationary: bool,
) -> (f64, Vec<History>) {
    let single_parent = |alpha, flow| {
        (
            alpha,
            vec![History {
                parent: 0,
                charge: alpha,
                flow,
            }],
        )
    };
    if method == Method::TrBdf2 {
        let alpha = 2. / (GAMMA * h);
        if stage == 1 {
            return single_parent(alpha, 1.);
        }
        let (left, middle) = tr_bdf2_history_weights(alpha, stationary);
        (
            alpha,
            vec![
                History {
                    parent: 0,
                    charge: left,
                    flow: 0.,
                },
                History {
                    parent: 1,
                    charge: middle,
                    flow: 0.,
                },
            ],
        )
    } else if method == Method::Gear2 {
        let (alpha, back) = crate::integrate::gear_coefficients(
            h,
            older_h.expect("Gear2 has two accepted charge samples"),
        );
        (
            alpha,
            vec![
                History {
                    parent: 0,
                    charge: -back,
                    flow: 0.,
                },
                History {
                    parent: 1,
                    charge: alpha + back,
                    flow: 0.,
                },
            ],
        )
    } else if method == Method::BackwardEuler {
        single_parent(1. / h, 0.)
    } else {
        single_parent(2. / h, 1.)
    }
}

struct Stage {
    step: usize,
    tral: TralStage,
    alpha: f64,
    lu: Arc<AdjointLu>,
    history: Vec<History>,
}

/// One accepted simulator step. The endpoint indexes the heatmap samples;
/// TR-BDF2 also has an implicit stage immediately before this endpoint.
#[derive(Clone, Copy, Debug)]
pub struct AdjointStep {
    pub endpoint: usize,
    pub h: f64,
    pub method: Method,
}

/// A scalar real instance parameter in OSDI insertion order. The absolute
/// central-difference half-step is expressed in native parameter units.
#[derive(Clone, Debug)]
pub struct ParamSpec {
    pub instance: usize,
    pub name: String,
    pub step: f64,
}

/// A scalar real parameter of one OSDI instance, in insertion order.
/// Model scope perturbs a private copy of that instance's model card.
#[derive(Clone, Debug)]
pub struct ScopedParam {
    pub instance: usize,
    pub scope: ParamScope,
    pub name: String,
    /// Absolute central-difference half-step in native parameter units.
    pub step: f64,
}

impl From<&ParamSpec> for ScopedParam {
    fn from(p: &ParamSpec) -> Self {
        Self {
            instance: p.instance,
            scope: ParamScope::Instance,
            name: p.name.clone(),
            step: p.step,
        }
    }
}

struct InitialDc {
    x: Arc<[f64]>,
    lu: AdjointLu,
    // dQ/dx at 0- for a tape beginning after a startup projection.
    pre_charge: Option<Matrix>,
}

struct ProjectionAdjoint {
    pre_weights: Vec<(f64, f64)>,
    flux: Option<StartupSample>,
    slope: Option<StartupSample>,
}

// Keep the incoming endpoint at its public sample index. Each outgoing
// limit has an independent RHS until all its children have been visited.
struct JumpPoint {
    post: Bias<Arc<Matrix>>,
    rhs: Vec<f64>,
    weights: Vec<(f64, f64)>,
    response: Option<ProjectionAdjoint>,
}

#[derive(Default)]
struct JumpAdjoints {
    points: BTreeMap<usize, JumpPoint>,
    need_flux: bool,
    need_slope: bool,
}

pub(crate) enum StartupPartial {
    Constant,
    Linear,
    Nonlinear(Vec<(usize, f64)>),
}

#[derive(Clone)]
struct StartupSample {
    x: Vec<f64>,
    weights: Vec<(f64, f64)>,
}

impl StartupSample {
    // Differentiate the parameter stamp along the outgoing state velocity.
    // Only nonlinear stamps need a pair of probes at the projected bias.
    fn probes(&self, partial: StartupPartial, bias: &[f64]) -> Cow<'_, [Self]> {
        let direction = match partial {
            StartupPartial::Constant => return Cow::Borrowed(&[]),
            StartupPartial::Linear => return Cow::Borrowed(std::slice::from_ref(self)),
            StartupPartial::Nonlinear(direction) => direction,
        };
        let norm = direction.iter().fold(0_f64, |m, (_, v)| m.max(v.abs()));
        if norm == 0. {
            return Cow::Borrowed(&[]);
        }
        let step = f64::EPSILON.cbrt() / norm;
        let probe = |h: f64| {
            let mut x = bias.to_vec();
            for &(i, v) in &direction {
                x[i] = bias[i] + h * v;
            }
            let weights = self
                .weights
                .iter()
                .map(|&(f, q)| (f / (2. * h), q / (2. * h)))
                .collect();
            Self { x, weights }
        };
        Cow::Owned(vec![probe(step), probe(-step)])
    }
}

// The independent Euler or trapezoidal half-step contributes a direct
// residual sample and a history term at the left endpoint.
struct HalfStep<'a> {
    step: usize,
    tral: &'a TralStage,
    history: History,
    time: f64,
    x: &'a [f64],
    lambda: Vec<f64>,
}

/// Reusable factors for linear stage and terminal objectives on the recorded interval.
pub struct AdjointTape {
    circuit: Circuit,
    atol: f64,
    initial_dc: Option<InitialDc>,
    biases: Vec<Bias<Arc<Matrix>>>,
    stages: Vec<Stage>,
    steps: Vec<AdjointStep>,
    // TR-BDF2 already stores the stage in biases. Keep other dense samples
    // separate so they do not change the public stage or heatmap indexing.
    dense: Vec<(Midpoint, Vec<f64>, TralStage)>,
    // At a source corner the outgoing dense step can start on a different
    // algebraic solution from the preceding endpoint at the same time.
    outgoing: BTreeMap<usize, Arc<[f64]>>,
    injectable: Vec<bool>,
}

// Jump-local charge groups are absent from the static projection. Reject
// the tape before factoring that projection or propagating its transpose.
fn check_jump(circuit: &Circuit, since: f64) -> Result<()> {
    if circuit.floating_jump.is_some_and(|t| t >= since) {
        return Err(crate::api::AmsError::FloatingChargeGroupAdjoint);
    }
    Ok(())
}

// The UIC charge projection can depend on the differentiated parameters.
// Neither reverse pass differentiates that projection at startup.
pub(crate) fn check_adjoint_start(sim: &Simulator) -> Result<()> {
    sim.circuit.check_wire_adjoint()?;
    if sim.time == 0. && sim.config.uic {
        return Err(error("adjoint does not support UIC startup at t=0"));
    }
    Ok(())
}

// Keep forward-only observations on exactly the same accepted steps as
// a recording, including the final landing and smooth-interval checks.
pub(crate) struct AdjointSteps {
    trace: TralTrace,
    stop: f64,
    count: usize,
}

impl AdjointSteps {
    pub(crate) fn new(sim: &Simulator, strobe: f64) -> Result<Self> {
        check_adjoint_start(sim)?;
        Self::from_bias(sim, strobe)
    }

    fn from_bias(sim: &Simulator, strobe: f64) -> Result<Self> {
        check_jump(&sim.circuit, sim.time)?;
        if !sim.circuit.supports_adjoint() {
            return Err(error("device does not support ADJOINT recording"));
        }
        if sim.config.white_noise_seed.is_some() {
            return Err(error("adjoint requires deterministic stages"));
        }
        if !strobe.is_finite() || strobe <= sim.time || !sim.circuit.periodic_memoryless() {
            return Err(error(
                "adjoint requires a forward interval and devices without hidden state",
            ));
        }
        Ok(Self {
            trace: TralTrace::new(sim)?,
            stop: strobe,
            count: 0,
        })
    }

    pub(crate) fn advance(
        &mut self,
        sim: &mut Simulator,
        circuit: &Circuit,
    ) -> Result<(crate::DenseStep, TralStep)> {
        self.advance_to(sim, circuit, self.stop)
    }

    pub(crate) fn advance_to(
        &mut self,
        sim: &mut Simulator,
        circuit: &Circuit,
        strobe: f64,
    ) -> Result<(crate::DenseStep, TralStep)> {
        // An adaptive run can spend thousands of steps at the hard cap.
        // If accumulated rounding would leave an extra step at the
        // strobe, divide the remaining interval before forming dQ/dt.
        // Both steps still obey LTE, breakpoints and the maximum step.
        let h = sim.config.max_step;
        let tail = strobe - (sim.time + h);
        let roundoff = (self.count as f64 + 1.) * f64::EPSILON * strobe;
        let limit = if sim.config.adaptive
            && tail > 0.
            && tail <= roundoff.min(0.25 * h)
            && 0.5 * h >= sim.config.min_step
        {
            sim.time.midpoint(strobe)
        } else {
            strobe
        };
        let (step, _, tral) = self.trace.advance(sim, limit)?;
        check_jump(&sim.circuit, step.start)?;
        if !sim.circuit.same_devices(circuit) {
            return Err(error("switch jump inside adjoint interval"));
        }
        self.count += 1;
        Ok((step, tral))
    }
}

impl AdjointTape {
    /// Advance from the simulator's current time to an exact strobe endpoint.
    /// Fixed linear stages share factors for identical integration coefficients.
    /// A switch jump ends the smooth interval and yields an error.
    /// TRAL differentiates the accepted grid and sequence of affine anchors.
    /// Uncertified TRAL rejects latent anchors at entry before advancing.
    /// Recording fails on a grazing radius, an ambiguous wake within a
    /// step, or a latent device whose anchor predates the recording.
    pub fn record(sim: &mut Simulator, strobe: f64) -> Result<Self> {
        let steps = AdjointSteps::new(sim, strobe)?;
        Self::record_with_stops(sim, &[strobe], steps)
    }

    // A single continuous tape across increasing, exact landing times.
    // Keep the current stop through any shorter steps the controller takes.
    fn record_with_stops(
        sim: &mut Simulator,
        mut stops: &[f64],
        mut steps: AdjointSteps,
    ) -> Result<Self> {
        // Unlimited probes must not evict an accepted native image or train
        // the forward worker's caches between two latent steps.
        let circuit = if sim.circuit.tral_enabled() {
            sim.circuit.worker_clone()?
        } else {
            sim.circuit.clone()
        };
        let start = Bias::sample(&circuit, sim.time, sim.x.clone(), None)?;
        // Only the RHS may change. In particular, nonlinear flags alone do
        // not exclude time-dependent device Jacobians. Never reuse the DC LU.
        let fixed = sim.circuit.is_purely_linear_for_lu_reuse();
        #[cfg(test)]
        let fixed = fixed && !tests::BASELINE.get();
        let mut factors = std::collections::BTreeMap::new();
        let mut injectable: Vec<_> = (0..sim.x.len())
            .map(|i| {
                i < sim.circuit.physical_unknowns()
                    && !sim.circuit.source_branch(i)
                    && !sim.circuit.is_osdi_flow_unknown(i)
            })
            .collect();
        // A grounded ideal voltage source has a KVL row fixing a single
        // potential. A floating source between two free nodes does not.
        for i in 0..sim.x.len() {
            if sim.circuit.source_branch(i) && start.q.row(i).iter().all(|&(_, v)| v == 0.) {
                let mut terms = start.f.row(i).iter().filter(|&&(_, v)| v != 0.);
                if let (Some(&(node, _)), None) = (terms.next(), terms.next()) {
                    injectable[node] = false;
                }
            }
        }
        // The DC initialization is another implicit equation on the tape. An
        // explicit IC replaces its KCL row with a parameter-independent clamp.
        let mut pool = AdjointPool::new(sim.config.osdi_workers);
        let initial_dc = if let Some(x) = sim.adjoint_dc_bias() {
            let projected = !sim.at_initial_dc();
            // Keep the accepted startup bias, including the selected DC branch.
            let x = x.clone();
            let (f, q) = circuit.jacobians(start.t, &x)?;
            Some(InitialDc {
                x,
                lu: pool.linearize(&f, &q, 0., sim.circuit.dc_clamps())?,
                pre_charge: projected.then_some(q),
            })
        } else {
            None
        };
        let mut tape = Self {
            initial_dc,
            circuit,
            atol: sim.config.atol,
            biases: vec![start],
            stages: vec![],
            steps: vec![],
            dense: vec![],
            outgoing: Default::default(),
            injectable,
        };
        while let Some(&strobe) = stops.first() {
            let circuit = sim.circuit.clone();
            let prior = sim.previous_charge_sample().map(|s| s.time);
            let previous_h = prior.map(|t| sim.time - t);
            let (step, tral) = steps.advance_to(sim, &circuit, strobe)?;
            if step.end == strobe {
                stops = &stops[1..];
            }
            let parent = tape.biases.len() - 1;
            let h = step.end - step.start;
            let kind = Midpoint::new(sim, &step, prior)?;
            let stationary = stationary_tr_bdf2(&step);
            if !Arc::ptr_eq(&step.first, &tape.biases[parent].x) {
                tape.outgoing.insert(tape.steps.len(), step.first);
            }
            let middle = if step.method == Method::TrBdf2 {
                tape.dense.push((kind, Vec::new(), TralStage::default()));
                Some((step.start + GAMMA * h, step.stage.into(), tral.middle))
            } else {
                tape.dense.push((kind, step.stage, tral.middle));
                None
            };
            for (i, (t, x, tral)) in middle
                .into_iter()
                .chain([(step.end, step.last, tral.end)])
                .enumerate()
            {
                let (alpha, mut history) =
                    stage_history(step.method, h, i + 1, previous_h, stationary);
                if step.method == Method::Gear2 {
                    history[1].parent = parent;
                    if tape.steps.is_empty() {
                        // On entry inside a transient, the prior accepted charge is fixed.
                        history.remove(0);
                    } else {
                        history[0].parent =
                            tape.steps.iter().rev().nth(1).map_or(0, |s| s.endpoint);
                    }
                } else {
                    for term in &mut history {
                        term.parent += parent;
                    }
                }
                let probe = if circuit.tral_enabled() {
                    &tape.circuit
                } else {
                    &circuit
                };
                let bias = Bias::sample(probe, t, x, fixed.then_some(&tape.biases[0]))?;
                let key = alpha.to_bits();
                let lu = match factors.get(&key) {
                    Some(lu) => Arc::clone(lu),
                    None => {
                        let lu = if tral.is_empty() {
                            pool.linearize(&bias.f, &bias.q, alpha, &[])?
                        } else {
                            let mut matrices = ((*bias.f).clone(), (*bias.q).clone());
                            tral.patch(&mut matrices);
                            pool.linearize(&matrices.0, &matrices.1, alpha, &[])?
                        };
                        let lu = Arc::new(lu);
                        if fixed {
                            factors.insert(key, lu.clone());
                        }
                        lu
                    }
                };
                tape.stages.push(Stage {
                    step: tape.steps.len() + 1,
                    tral,
                    alpha,
                    lu,
                    history,
                });
                tape.biases.push(bias);
            }
            tape.steps.push(AdjointStep {
                endpoint: tape.biases.len() - 1,
                h,
                method: step.method,
            });
        }
        Ok(tape)
    }

    /// Initial sample, followed by every implicit stage in chronological order.
    /// TR-BDF2 includes both its intermediate stage and its endpoint.
    pub fn samples(&self) -> impl ExactSizeIterator<Item = (f64, &[f64])> {
        self.biases.iter().map(|b| (b.t, b.x.as_ref()))
    }

    /// Inspect one recorded factor in [Self::samples] order. Index zero
    /// selects the optional startup DC factor. No replay or scratch is needed.
    pub fn factor_plan(&self, sample: usize) -> Option<crate::sparse_lu::LuPlanMetadata> {
        let lu = if sample == 0 {
            &self.initial_dc.as_ref()?.lu
        } else {
            &self.stages.get(sample - 1)?.lu
        };
        Some(lu.plan_metadata())
    }

    fn half_step(&self, i: usize, parent: usize, alpha: f64, flow: f64) -> HalfStep<'_> {
        let (_, x, tral) = &self.dense[i];
        HalfStep {
            step: i + 1,
            tral,
            history: History {
                parent,
                charge: alpha,
                flow,
            },
            time: self.biases[parent].t + 0.5 * self.steps[i].h,
            x,
            lambda: vec![0.; self.injectable.len()],
        }
    }

    fn jump_adjoints(&self) -> Result<JumpAdjoints> {
        let mut jumps = JumpAdjoints::default();
        if self.outgoing.is_empty() || !self.circuit.has_inductors() {
            return Ok(jumps);
        }
        let projected_dc = self
            .initial_dc
            .as_ref()
            .is_some_and(|dc| dc.pre_charge.is_some());
        let fixed = self.circuit.is_purely_linear_for_lu_reuse();
        for (&step, x) in &self.outgoing {
            let parent = self.steps[..step].last().map_or(0, |s| s.endpoint);
            let pre = &self.biases[parent];
            // An explicit sim.jump() before recording already has its
            // own projection from the saved DC state onto sample zero.
            if (parent == 0 && projected_dc && *x == pre.x)
                || !self.circuit.storage_source_corner(pre.t, false)
            {
                continue;
            }
            jumps.points.insert(
                parent,
                JumpPoint {
                    post: Bias::sample(&self.circuit, pre.t, x.clone(), fixed.then_some(pre))?,
                    rhs: vec![0.; x.len()],
                    weights: vec![(0., 0.); x.len()],
                    response: None,
                },
            );
        }
        Ok(jumps)
    }

    /// Value and parameter derivatives on the recorded grid. Crossings
    /// use the dense output of each accepted integration method.
    pub fn objective_gradient(
        &self,
        objective: TransientObjective,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<(f64, Vec<DcMismatchDerivative>)> {
        let n = self.injectable.len();
        let mut measurement = Measurement::new(
            objective,
            self.biases[0].t,
            self.biases.last().unwrap().t,
            n,
        )?;
        // The streaming measurement has only one state per boundary.
        // Use the tape's two limits for inductive crossing objectives.
        if let TransientObjective::Crossing {
            node,
            threshold,
            direction,
        } = objective
        {
            if !self.outgoing.is_empty() && self.circuit.has_inductors() {
                let edge = CrossingSpec::new(node, threshold, direction);
                let result = self.crossing_gradient(&edge, params, workers)?;
                return Ok((result.time, result.parameters));
            }
        }
        let mut left = &self.biases[0];
        for (step, (kind, stage, _)) in self.steps.iter().zip(&self.dense) {
            let right = &self.biases[step.endpoint];
            let mid: &[f64] = if step.method == Method::TrBdf2 {
                &self.biases[step.endpoint - 1].x
            } else {
                stage
            };
            measurement.observe(left.t, &left.x, right.t, &right.x, (mid, *kind), self.atol)?;
            left = right;
        }
        let value = measurement.value()?;
        if let TransientObjective::Crossing {
            node,
            threshold,
            direction,
        } = objective
        {
            for (&step, outgoing) in &self.outgoing {
                let parent = self.steps[..step].last().map_or(0, |s| s.endpoint);
                let incoming = &self.biases[parent];
                if incoming.t >= value {
                    break;
                }
                let left = incoming.x[node.0];
                let right = outgoing[node.0];
                if (direction != CrossingDirection::Falling
                    && left < threshold
                    && right >= threshold)
                    || (direction != CrossingDirection::Rising
                        && left > threshold
                        && right <= threshold)
                {
                    return Err(crate::api::AmsError::CrossingUnresolved(
                        "threshold crossing at a source projection requires paired forward solves",
                    ));
                }
            }
        }
        if params.is_empty() && workers > 0 {
            return Ok((value, Vec::new()));
        }
        let mut storage = vec![0.; n * self.biases.len()];
        let mut rhs: Vec<_> = storage.chunks_exact_mut(n).collect();
        let mut prev = None;
        let mut half = None;
        for (i, k) in std::iter::once(0)
            .chain(self.steps.iter().map(|s| s.endpoint))
            .enumerate()
        {
            let t = self.biases[k].t;
            let next = self.steps.get(i).map(|s| self.biases[s.endpoint].t);
            measurement.seed(prev, t, next, rhs[k]);
            if let Some((node, weight, kind)) = measurement.stage_seed(t) {
                match kind {
                    Midpoint::TrBdf2 => rhs[k + 1][node.0] = weight,
                    Midpoint::Half { alpha, flow } => {
                        let mut s = self.half_step(i, k, alpha, flow);
                        s.lambda[node.0] = weight;
                        half = Some(s);
                    }
                    _ => unreachable!(),
                }
            }
            prev = Some(t);
        }
        Ok((
            value,
            self.derivatives_with_halves(rhs, params, workers, half, self.jump_adjoints()?)?,
        ))
    }

    fn terminal_weights(&self, objective: &[f64]) -> Result<Vec<Vec<f64>>> {
        let n = self.injectable.len();
        if objective.len() != n || !objective.iter().all(|v| v.is_finite()) {
            return Err(error("invalid adjoint terminal objective"));
        }
        let mut rhs = vec![vec![0.; n]; self.biases.len()];
        rhs.last_mut().unwrap().copy_from_slice(objective);
        Ok(rhs)
    }

    fn reverse<R: AsMut<[f64]>>(
        &self,
        rhs: Vec<R>,
        visit: impl FnMut(usize, &Stage, &[f64]),
    ) -> Result<R> {
        self.reverse_with_jumps(rhs, visit, self.jump_adjoints()?)
    }

    fn reverse_with_jumps<R: AsMut<[f64]>>(
        &self,
        rhs: Vec<R>,
        visit: impl FnMut(usize, &Stage, &[f64]),
        mut jumps: JumpAdjoints,
    ) -> Result<R> {
        // Heatmaps and noise also need the history weights on dormant stages.
        let mut storage = self
            .circuit
            .tral_enabled()
            .then(|| vec![(0., 0.); self.injectable.len() * self.biases.len()]);
        let mut weights = storage.as_mut().map(|s| {
            s.chunks_exact_mut(self.injectable.len().max(1))
                .collect::<Vec<_>>()
        });
        self.reverse_weighted(
            rhs,
            visit,
            weights.as_deref_mut(),
            AnchorAdjoints::default(),
            &mut jumps,
        )
    }

    fn reverse_weighted<R: AsMut<[f64]>>(
        &self,
        mut rhs: Vec<R>,
        mut visit: impl FnMut(usize, &Stage, &[f64]),
        mut weights: Option<&mut [&mut [(f64, f64)]]>,
        mut pending: AnchorAdjoints,
        jumps: &mut JumpAdjoints,
    ) -> Result<R> {
        let terminal_current = rhs.last_mut().is_some_and(|seed| {
            let seed = seed.as_mut();
            self.circuit.branch_rows().any(|row| seed[row.0] != 0.)
        });
        let mut work = vec![0.; self.injectable.len()];
        for (k, stage) in self.stages.iter().enumerate().rev() {
            let (parents, tail) = rhs.split_at_mut(k + 1);
            let lambda = tail[0].as_mut();
            if self.steps[stage.step - 1].endpoint == k + 1 {
                pending.apply(stage.step, lambda);
            }
            if let Some(w) = &weights {
                stage.tral.history(w[k + 1], lambda);
            }
            stage
                .lu
                .solve_transpose(lambda, &mut work)
                .map_err(|e| error(format!("adjoint at stage {}: {e}", k + 1)))?;
            if let Some(w) = &mut weights {
                for (v, &l) in w[k + 1].iter_mut().zip(lambda.iter()) {
                    v.0 -= l;
                    v.1 -= stage.alpha * l;
                }
                let affine = stage.tral.solve_weights(lambda, stage.alpha);
                stage.tral.propagate(
                    stage.step,
                    affine.as_deref().unwrap_or(w[k + 1]),
                    &mut pending,
                );
            }
            visit(k + 1, stage, lambda);
            for (i, hist) in stage.history.iter().enumerate() {
                // A terminal branch current directly observes dQ/dt. Derive
                // the left coefficient from the rounded middle coefficient
                // so constant charge cancels at short steps. Keep the usual
                // rounding for voltage seeds and all earlier state updates.
                let mut history = History { ..*hist };
                if terminal_current
                    && k + 1 == self.stages.len()
                    && i == 0
                    && stage.history.len() == 2
                    && self.steps[stage.step - 1].method == Method::TrBdf2
                {
                    history.charge = stage.alpha - stage.history[1].charge;
                }
                history.propagate(
                    &self.biases[hist.parent],
                    lambda,
                    parents[hist.parent].as_mut(),
                    weights.as_mut().map(|w| &mut *w[hist.parent]),
                    jumps,
                );
            }
            if let Some(jump) = jumps.points.get_mut(&k) {
                if jump.rhs.iter().any(|&v| v != 0.) {
                    let response = self.reverse_projection(
                        &jump.post,
                        &mut jump.rhs,
                        &self.biases[k].q,
                        &mut jump.weights,
                        jumps.need_flux,
                        jumps.need_slope,
                    )?;
                    for (v, &l) in parents[k].as_mut().iter_mut().zip(&jump.rhs) {
                        *v += l;
                    }
                    if let Some(w) = &mut weights {
                        for (v, &(_, q)) in w[k].iter_mut().zip(&response.pre_weights) {
                            v.1 += q;
                        }
                    }
                    jump.response = Some(response);
                }
            }
        }
        Ok(rhs.swap_remove(0))
    }

    /// Derivatives of a linear terminal objective on the accepted mesh, in
    /// parameter order. A tape starting at its original DC operating point
    /// includes the DC sensitivity. After an inductive startup jump, stored
    /// charge carries the DC sensitivity through the projection. Algebraic
    /// partials use the projected state. Differentiated constraints and
    /// flux partials also use the outgoing state slopes.
    /// Other initial states are held fixed.
    /// One reverse sweep is shared by all parameters. Each worker contracts
    /// local residual differences in chronological order using no new factors.
    pub fn param_gradient(
        &self,
        objective: &[f64],
        params: &[ParamSpec],
        workers: usize,
    ) -> Result<Vec<f64>> {
        self.osdi_gradient(objective, params.iter().map(ScopedParam::from), workers)
    }

    /// As in [`Self::param_gradient`], with per-device model or instance scope.
    pub fn param_gradient_scoped(
        &self,
        objective: &[f64],
        params: &[ScopedParam],
        workers: usize,
    ) -> Result<Vec<f64>> {
        self.osdi_gradient(objective, params.iter().cloned(), workers)
    }

    fn osdi_gradient(
        &self,
        objective: &[f64],
        params: impl Iterator<Item = ScopedParam>,
        workers: usize,
    ) -> Result<Vec<f64>> {
        let params: Vec<_> = params.map(TransientParameter::Osdi).collect();
        Ok(self
            .derivatives(self.terminal_weights(objective)?, &params, workers)?
            .into_iter()
            .map(|p| p.derivative)
            .collect())
    }

    /// Physical derivatives of J = sum_k w_kᵀ x_k in request order. Supply one
    /// row of state weights per entry of [Self::samples], including the initial
    /// state. Primitive axes include R, C, L, K, controlled gains, V.dc, I.dc, D.is,
    /// D.vt, D.rs and active depletion parameters D.cjo, D.vj, D.m.
    pub fn stage_gradient(
        &self,
        objective: &[Vec<f64>],
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<Vec<DcMismatchDerivative>> {
        if objective.len() != self.biases.len()
            || objective
                .iter()
                .any(|w| w.len() != self.injectable.len() || w.iter().any(|v| !v.is_finite()))
        {
            return Err(error("invalid adjoint stage objective"));
        }
        if params.is_empty() && workers > 0 {
            return Ok(Vec::new());
        }
        let mut storage = objective.concat();
        let rhs = storage
            .chunks_exact_mut(self.injectable.len().max(1))
            .collect();
        self.derivatives_with_halves(rhs, params, workers, None, self.jump_adjoints()?)
    }

    fn stage_output(&self, objective: &[Vec<f64>]) -> f64 {
        self.samples()
            .zip(objective)
            .flat_map(|((_, x), w)| x.iter().zip(w).map(|(x, w)| x * w))
            .sum()
    }

    /// Project stage-objective derivatives onto sparse draw columns (parameter
    /// index, signed loading in card units), optionally with correlated draws.
    pub fn mismatch_projected(
        &self,
        objective: &[Vec<f64>],
        params: &[TransientParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
        workers: usize,
    ) -> Result<TransientMismatch> {
        TransientMismatch::project(params.len(), draws, correlation, || {
            let parameters = self.stage_gradient(objective, params, workers)?;
            Ok((self.stage_output(objective), parameters))
        })
    }

    // The projected KVL rows satisfy Vp - Vn + Q_L i' = 0. Recover
    // the outgoing slopes together so mutual fluxes are included too.
    // Contract dQ_L/dp with i' using the ordinary primitive charge stamps.
    fn startup_flux(&self, first: &Bias<Arc<Matrix>>, rate: &[f64]) -> Result<StartupSample> {
        let n = rate.len();
        let branches: Vec<_> = self.circuit.inductor_branches().map(|b| b.0).collect();
        let mut local = vec![usize::MAX; n];
        for (k, &i) in branches.iter().enumerate() {
            local[i] = k;
        }
        let count = branches.len();
        let mut equations = Vec::with_capacity(count);
        for &i in &branches {
            let inductance = first
                .q
                .row(i)
                .iter()
                .filter(|&&(j, _)| local[j] != usize::MAX)
                .map(|&(j, q)| (local[j], -q))
                .collect();
            let voltage = first.f.row(i).iter().map(|&(j, g)| g * first.x[j]).sum();
            equations.push((inductance, voltage, 0.));
        }
        let rates = crate::linear::constrained_solution(equations, count, 0..count, true)?;
        let mut slopes = vec![0.; n];
        let mut weights = vec![(0., 0.); n];
        for (i, slope) in branches.into_iter().zip(rates) {
            slopes[i] = slope;
            weights[i].1 = -rate[i];
        }
        Ok(StartupSample { x: slopes, weights })
    }

    // Solve for x and x' together as in the forward jump. The projection
    // alone can be singular, with free rates even when x is unique.
    fn startup_slope(
        &self,
        first: &Bias<Arc<Matrix>>,
        differential: &[usize],
        rate: &[f64],
    ) -> Result<Option<StartupSample>> {
        let mut weights: Vec<_> = rate.iter().map(|&r| (-r, 0.)).collect();
        for &i in differential {
            weights[i] = (0., -rate[i]);
        }
        // Winding fluxes use the direct KVL solve above.
        for branch in self.circuit.inductor_branches() {
            weights[branch.0].1 = 0.;
        }
        for group in self.circuit.floating_charge_groups() {
            for &i in &group[1..] {
                weights[i].0 -= rate[group[0]];
            }
        }
        if weights.iter().all(|&w| w == (0., 0.)) {
            return Ok(None);
        }

        let x = self.circuit.startup_rates(first.t, &first.x)?;
        Ok(Some(StartupSample { x, weights }))
    }

    // Transpose the outgoing DAE and its consistency constraints at t+:
    //   F_d dx + Q_d dx' = -df_d - dQ_d x',    F_a dx' = -dF_a x',
    //   Q_d dx = dq_minus - dq_plus,            F_a dx = -df_a.
    // The first block of multipliers fixes the rate response. The second
    // can have free gauges (e.g. forced current and flux continuity impose
    // the same current). Keep a consistent solution for both blocks.
    fn reverse_projection(
        &self,
        first: &Bias<Arc<Matrix>>,
        initial: &mut [f64],
        pre_charge: &Matrix,
        post_weights: &mut [(f64, f64)],
        need_flux: bool,
        need_slope: bool,
    ) -> Result<ProjectionAdjoint> {
        let n = initial.len();
        check_jump(&self.circuit, first.t)?;
        let (p, differential) = self.circuit.jump_linearization(first.t, &first.x)?;
        let solve = |rate_scale: f64| {
            let mut equations = vec![(std::collections::BTreeMap::new(), 0., 0.); 2 * n];
            for i in 0..n {
                equations[i].1 = initial[i];
                // P contains charge rows and independent algebraic rows,
                // including summed KCL for floating capacitor groups.
                for &(j, v) in p.row(i) {
                    equations[j].0.insert(n + i, v);
                    equations[n + j].0.insert(i, rate_scale * v);
                }
            }
            for &i in &differential {
                for &(j, g) in first.f.row(i) {
                    equations[j].0.insert(i, g);
                }
            }
            crate::linear::constrained_state_and_rates(equations, n, true)
        };
        // Pivoting on flow terms can lose femtofarad charge coefficients.
        // On failure, scale the homogeneous Pᵀ rate = 0 rows by an exact
        // power of two that brings 1 fF near unity. This changes neither
        // the multipliers nor the uniqueness and residual checks.
        let lambda = solve(1.)
            .or_else(|_| solve(2_f64.powi(50)))
            .map_err(|e| error(format!("inductive projection adjoint at {}: {e}", first.t)))?;
        let (rate, projection) = lambda.split_at(n);
        let mut flow = projection.to_vec();
        let mut pre_weights = vec![(0., 0.); n];
        initial.fill(0.);
        for &i in &differential {
            flow[i] = rate[i];
            // Q(t+) - Q(t-) = 0. Transfer the continuity multiplier
            // through Q_x(t-) to the preceding endpoint or DC solution.
            let mu = projection[i];
            post_weights[i].1 -= mu;
            pre_weights[i].1 = mu;
            for &(j, q) in pre_charge.row(i) {
                initial[j] += q * mu;
            }
        }
        for group in self.circuit.floating_charge_groups() {
            for &i in &group[1..] {
                flow[i] += projection[group[0]];
            }
        }
        for (w, l) in post_weights.iter_mut().zip(flow) {
            w.0 -= l;
        }
        Ok(ProjectionAdjoint {
            pre_weights,
            flux: need_flux
                .then(|| self.startup_flux(first, rate))
                .transpose()?,
            slope: if need_slope {
                self.startup_slope(first, &differential, rate)?
            } else {
                None
            },
        })
    }

    fn derivatives(
        &self,
        objective: Vec<Vec<f64>>,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<Vec<DcMismatchDerivative>> {
        self.derivatives_with_halves(objective, params, workers, None, self.jump_adjoints()?)
    }

    fn derivatives_with_halves<'a, R: AsMut<[f64]>>(
        &self,
        mut objective: Vec<R>,
        params: &[TransientParameter],
        workers: usize,
        halves: impl IntoIterator<Item = HalfStep<'a>>,
        mut jumps: JumpAdjoints,
    ) -> Result<Vec<DcMismatchDerivative>> {
        use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};
        if workers == 0 {
            return Err(error("parameter gradient needs at least one worker"));
        }
        if params.is_empty() {
            return Ok(Vec::new());
        }
        let n = self.injectable.len();
        if n == 0 {
            return Err(error("empty adjoint state"));
        }
        let mut storage = vec![(0., 0.); n * self.biases.len()];
        let mut weights: Vec<_> = storage.chunks_exact_mut(n).collect();
        let mut pending = AnchorAdjoints::default();
        let mut auxiliary = Vec::new();
        // Independent dense solves have no children. Seed their anchors and
        // left-endpoint history before reverse_weighted corrects each parent.
        let mut work = Vec::new();
        let mut pool = AdjointPool::new(workers);
        for mut s in halves {
            let mut matrices = self.circuit.transient_jacobians(s.time, s.x)?;
            s.tral.patch(&mut matrices);
            let (f, q) = matrices;
            pool.linearize(&f, &q, s.history.charge, &[])?
                .solve_transpose(&mut s.lambda, &mut work)?;
            let i = s.history.parent;
            s.history.propagate(
                &self.biases[i],
                &s.lambda,
                objective[i].as_mut(),
                Some(weights[i]),
                &mut jumps,
            );
            let residual = s
                .lambda
                .iter()
                .map(|&l| (-l, -s.history.charge * l))
                .collect::<Vec<_>>();
            s.tral.propagate(s.step, &residual, &mut pending);
            auxiliary.push((s, residual));
        }
        let mut affine = std::collections::BTreeMap::new();
        let native_params = params
            .iter()
            .any(|p| matches!(p, TransientParameter::Osdi(_)));
        let inductive = |p: &TransientParameter| matches!(p, TransientParameter::Primitive(name) if self.circuit.inductive_parameter(name));
        jumps.need_flux = params.iter().any(inductive);
        jumps.need_slope = params.iter().any(|p| !inductive(p));
        let mut initial = self.reverse_weighted(
            objective,
            |i, stage, lambda| {
                if native_params {
                    if let Some(own) = stage.tral.solve_weights(lambda, stage.alpha) {
                        affine.insert(i, own);
                    }
                }
            },
            Some(&mut weights),
            pending,
            &mut jumps,
        )?;
        let initial = initial.as_mut();
        let startup = self
            .initial_dc
            .as_ref()
            .and_then(|dc| dc.pre_charge.as_ref())
            .map(|q| {
                self.reverse_projection(
                    &self.biases[0],
                    initial,
                    q,
                    weights[0],
                    jumps.need_flux,
                    jumps.need_slope,
                )
            })
            .transpose()?;
        let dc_weights = if let Some(dc) = &self.initial_dc {
            dc.lu.solve_transpose(initial, &mut work)?;
            for node in self.circuit.dc_clamps() {
                initial[node.0] = 0.;
            }
            Some((
                dc.x.as_ref(),
                initial.iter().map(|&l| (-l, 0.)).collect::<Vec<_>>(),
            ))
        } else {
            None
        };
        let t = self.biases[0].t;
        let dc = dc_weights
            .as_ref()
            .map(|&(x, ref w)| (t, x, ANALYSIS_DC | ANALYSIS_STATIC, w.as_slice()));
        let pre = dc
            .zip(startup.as_ref())
            .map(|((_, x, ..), s)| (t, x, ANALYSIS_TRAN, s.pre_weights.as_slice()));
        // Materialize the chronological view once, inserting each half-step
        // immediately after its parent, regardless of the delay's sign.
        let mut samples = Vec::with_capacity(self.biases.len() + 2 + auxiliary.len());
        samples.extend(dc.map(|s| (s, None)));
        samples.extend(pre.map(|s| (s, None)));
        let mut projections = Vec::new();
        if let Some(s) = &startup {
            projections.push((&self.biases[0], s));
        }
        for (i, ((t, x), w)) in self.samples().zip(weights).enumerate() {
            let tral = i
                .checked_sub(1)
                .map(|k| (&self.stages[k].tral, affine.get(&i).map(Vec::as_slice)));
            samples.push(((t, x, ANALYSIS_TRAN, &*w), tral));
            if let Some(jump) = jumps.points.get(&i) {
                samples.push(((t, &jump.post.x, ANALYSIS_TRAN, &jump.weights), None));
                if let Some(s) = &jump.response {
                    projections.push((&jump.post, s));
                }
            }
            for (s, residual) in auxiliary.iter().filter(|(s, _)| s.history.parent == i) {
                samples.push((
                    (s.time, s.x, ANALYSIS_TRAN, residual.as_slice()),
                    Some((s.tral, None)),
                ));
            }
        }
        let mut result = vec![DcMismatchDerivative::default(); params.len()];
        crate::linear::parallel(&mut result, workers, 1, |index, value| {
            let param = &params[index];
            let probes: Vec<_> = projections
                .iter()
                .map(|(post, s)| {
                    let samples = if inductive(param) {
                        Cow::Borrowed(s.flux.as_slice())
                    } else if let Some(slope) = &s.slope {
                        let partial = self.circuit.startup_partial(param, &slope.x);
                        slope.probes(partial, &post.x)
                    } else {
                        Cow::Borrowed(&[][..])
                    };
                    (post.t, samples)
                })
                .collect();
            let slopes = probes.iter().flat_map(|&(time, ref probes)| {
                probes
                    .iter()
                    .map(move |s| (time, s.x.as_slice(), ANALYSIS_TRAN, s.weights.as_slice()))
            });
            let samples = slopes.map(|s| (s, None)).chain(samples.iter().copied());
            if let TransientParameter::Osdi(spec) = param {
                if self.circuit.tral_enabled() {
                    let mut column =
                        crate::checkpoint_sens::NativeColumn::new(&self.circuit, spec)?;
                    for ((time, x, flags, w), stage) in samples {
                        column.add(x, time, flags, w, stage, &mut value.derivative)?;
                    }
                    value.nominal = column.nominal();
                    return Ok(());
                }
            }
            *value = self
                .circuit
                .transient_derivative(param, samples.map(|(s, _)| s))?;
            Ok(())
        })?;
        Ok(result)
    }

    /// One transposed solve per implicit stage, including the intermediate
    /// TR-BDF2 stage. No Newton solve, restamping, or refactorization.
    pub fn backward(&self, objective: &[f64]) -> Result<AdjointHeatmap> {
        let n = self.injectable.len();
        let mut current = vec![vec![0.; n]; self.biases.len()];
        self.reverse(self.terminal_weights(objective)?, |k, stage, lambda| {
            for (i, &l) in lambda.iter().enumerate() {
                current[k][i] += l;
                for hist in &stage.history {
                    if hist.flow != 0. {
                        current[hist.parent][i] += hist.flow * l;
                    }
                }
            }
        })?;
        let samples = self
            .biases
            .iter()
            .enumerate()
            .zip(current)
            .map(|((i, b), mut values)| {
                let left = self.biases[i.saturating_sub(1)].t;
                let right = self.biases[(i + 1).min(self.biases.len() - 1)].t;
                let area = (right - left) * 0.5;
                if !area.is_finite() || area <= 0. {
                    return Err(error("invalid adjoint sample area"));
                }
                for value in &mut values {
                    *value /= area;
                    if !value.is_finite() {
                        return Err(error("non-finite adjoint sensitivity"));
                    }
                }
                Ok(AdjointSample {
                    time: b.t,
                    state: b.x.clone(),
                    lambda: values,
                    area,
                })
            })
            .collect::<Result<_>>()?;
        Ok(AdjointHeatmap {
            samples,
            steps: self.steps.clone(),
            injectable: self.injectable.clone(),
        })
    }
}

/// A unit-area PWL hat at this sample, zero at both adjacent samples (one-sided
/// at the ends). Scaling the sampled-current derivative by its hat area gives
/// V/C on a nonuniform mesh, including the two incident trapezoidal residuals.
pub struct AdjointSample {
    pub time: f64,
    pub state: Arc<[f64]>,
    pub lambda: Vec<f64>,
    area: f64,
}

impl AdjointSample {
    fn sensitivity(&self, node: Node) -> Result<f64> {
        self.lambda
            .get(node.0)
            .copied()
            .ok_or_else(|| error("missing adjoint sensitivity"))
    }
}

/// Time-ordered KCL sensitivities, including the initial sample and all stages.
pub struct AdjointHeatmap {
    pub steps: Vec<AdjointStep>,
    pub samples: Vec<AdjointSample>,
    injectable: Vec<bool>,
}

#[derive(Clone, Copy, Debug)]
pub struct Candidate {
    pub node: Node,
    /// Time of peak current, in seconds.
    pub t_inj: f64,
    /// Terminal objective change per coulomb flowing into the node.
    pub signed_lambda: f64,
}

impl AdjointHeatmap {
    fn pulse_centers(&self, width: f64) -> impl Iterator<Item = (&AdjointSample, f64)> {
        let first = self.samples.first().map_or(0., |s| s.time) + width * 0.5;
        let last = self.samples.last().map_or(0., |s| s.time) - width * 0.5;
        self.samples.iter().filter_map(move |sample| {
            if first > last || !first.is_finite() || !last.is_finite() {
                return None;
            }
            // Repeated step additions drift from the exact strobe. Use the
            // integrator's endpoint snap tolerance, bounded by local spacing,
            // and return the legal center for the replayed PWL pulse.
            let center = sample.time.clamp(first, last);
            let tol = (1024. * f64::EPSILON * center.abs()).min(0.25 * sample.area);
            ((sample.time - center).abs() <= tol).then_some((sample, center))
        })
    }

    /// Peak sampled |lambda| per distinct netlist node, restricted to centers
    /// where a pulse of the given width fits entirely on the recorded tape.
    pub fn top_node_peaks(
        &self,
        nodes: &[Node],
        width: f64,
        limit: usize,
    ) -> Result<Vec<Candidate>> {
        if !(width.is_finite() && width > 0.) {
            return Err(error("invalid adjoint pulse width"));
        }
        let mut peaks = Vec::new();
        for node in nodes
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>()
        {
            if self.injectable.get(node.0) != Some(&true) {
                continue;
            }
            let mut peak = 0.0_f64;
            let mut t_inj = 0.;
            for (sample, center) in self.pulse_centers(width) {
                let value = sample.sensitivity(node)?;
                if !value.is_finite() {
                    return Err(error("non-finite adjoint sensitivity"));
                }
                if value.abs() > peak.abs() {
                    peak = value;
                    t_inj = center;
                }
            }
            if peak != 0. {
                peaks.push(Candidate {
                    node,
                    t_inj,
                    signed_lambda: peak,
                });
            }
        }
        peaks.sort_by(|a, b| b.signed_lambda.abs().total_cmp(&a.signed_lambda.abs()));
        peaks.truncate(limit);
        Ok(peaks)
    }

    /// Gradient for a symmetric triangle of the specified full width. Its
    /// sampled currents are weighted exactly as in the forward stage equations.
    pub fn triangle_sensitivity(&self, node: Node, center: f64, width: f64) -> Result<f64> {
        if node.0 >= self.injectable.len()
            || !(width > 0. && width.is_finite() && center.is_finite())
        {
            return Err(error("invalid adjoint pulse"));
        }
        let half = width * 0.5;
        let begin = self.samples.partition_point(|s| s.time <= center - half);
        let sum = self.samples[begin..]
            .iter()
            .take_while(|s| s.time < center + half)
            .map(|s| {
                Ok((1. - (s.time - center).abs() / half) * s.area / half * s.sensitivity(node)?)
            })
            .sum::<Result<f64>>()?;
        if !sum.is_finite() {
            return Err(error("non-finite adjoint pulse sensitivity"));
        }
        Ok(sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse_lu::SparseLuBackend;
    use crate::{parse_netlist, Config};

    #[test]
    fn tr_bdf2_constant_charge_has_zero_stage_derivative() {
        for h in [1., 2., 1e-9, 1e-12] {
            let (alpha, history) = stage_history(Method::TrBdf2, h, 2, None, true);
            assert_eq!(history[0].charge + history[1].charge, alpha);
        }
    }

    // Keep the original assembly and independent analysis as a test oracle.
    thread_local! {
        pub(super) static BASELINE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }

    pub(super) fn baseline_matrix(
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
        clamps: &[Node],
    ) -> Matrix {
        let mut a = Matrix::new(flow.dim());
        for i in 0..flow.dim() {
            for &(j, v) in flow.row(i) {
                a.add(i, j, v);
            }
            for &(j, v) in charge.row(i) {
                a.add(i, j, alpha * v);
            }
        }
        for node in clamps {
            a.replace_row(node.0, vec![(node.0, 1.)]);
        }
        a
    }

    // A serial recording or reverse sweep stays on one worker. Use twenty
    // independent cases so even small circuits exercise the full worker count.
    pub(super) fn four_way(trace: fn(usize, usize) -> Result<Vec<u64>>) -> Result<()> {
        let run = |workers, baseline| -> Result<_> {
            let mut results = vec![vec![]; 20];
            crate::linear::parallel(&mut results, workers, 1, |i, words| {
                let previous = BASELINE.replace(baseline);
                let result = trace(i, workers);
                BASELINE.set(previous);
                *words = result?;
                assert!(!words.is_empty());
                Ok(())
            })?;
            Ok(results)
        };
        let baseline = run(1, true)?;
        for (name, actual) in [
            ("baseline 20T", run(20, true)?),
            ("candidate 1T", run(1, false)?),
            ("candidate 20T", run(20, false)?),
        ] {
            for (i, (reference, result)) in baseline.iter().zip(actual).enumerate() {
                assert_eq!(*reference, result, "{name}, case {i}");
            }
        }
        Ok(())
    }

    #[test]
    fn direct_csc_matches_zero_stamps_cancellation_and_clamps() -> Result<()> {
        let mut f = Matrix::new(4);
        let mut q = Matrix::new(4);
        f.replace_row(0, vec![(0, 1.), (1, -0.), (2, 2.)]);
        f.replace_row(2, vec![(1, 4.), (3, 0.)]);
        q.replace_row(0, vec![(0, -2.), (1, -0.), (3, f64::from_bits(1))]);
        q.replace_row(1, vec![(0, -f64::from_bits(1)), (2, -3.)]);
        q.replace_row(2, vec![(0, 1.), (1, 0.), (2, -4.)]);
        f.freeze();
        q.freeze();
        let mut stage = StageCsc::new();
        for alpha in [0.5, -0., -1., f64::MIN_POSITIVE] {
            for clamps in [&[][..], &[Node(3), Node(0), Node(3)]] {
                // Poison retained slots, including on equal-size pattern changes.
                stage.pattern.col_ptr.fill(usize::MAX);
                stage.pattern.row_idx.fill(usize::MAX);
                stage.values.fill(f64::NAN);
                stage.assemble(&f, &q, alpha, clamps)?;
                let expected = Csc::from(&baseline_matrix(&f, &q, alpha, clamps));
                assert_eq!(stage.pattern.n, f.dim());
                assert_eq!(stage.pattern.col_ptr, expected.offsets);
                assert_eq!(stage.pattern.row_idx, expected.row_indices);
                assert_eq!(
                    stage.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                    expected
                        .values
                        .into_iter()
                        .map(f64::to_bits)
                        .collect::<Vec<_>>()
                );
            }
        }
        assert!(step_linearize(&f, &q, f64::INFINITY, &[]).is_err());
        assert!(step_linearize(&f, &q, 1., &[Node(4)]).is_err());
        assert!(step_linearize(&f, &Matrix::new(3), 1., &[]).is_err());
        Ok(())
    }

    #[test]
    fn nonsymmetric_stage_matches_dense_and_gp_in_both_directions() -> Result<()> {
        use crate::linear::{solve, Backend};
        let c = parse_netlist(
            "Vin in 0 0.5\nR1 in x 2\nR2 x out 4\nR3 out 0 1\n\
             G1 out 0 x 0 0.75\nC1 x 0 0.25\nC2 out x 0.125",
        )?;
        let (g, q) = c.transient_jacobians(0., &c.dc(0., &Backend::Auto)?)?;
        let out = c.node("out").unwrap();
        let x = c.node("x").unwrap();
        assert_ne!(g.get(out.0, x.0), g.get(x.0, out.0));
        let mut reference = None;
        for workers in [1, 4, 8] {
            let mut pool = AdjointPool::new(workers);
            let mut bits = Vec::new();
            for (alpha, clamps) in [(3., &[][..]), (0., &[x][..])] {
                let lu = pool.linearize(&g, &q, alpha, clamps)?;
                let gp = step_linearize(&g, &q, alpha, clamps)?;
                let a = baseline_matrix(&g, &q, alpha, clamps);
                let at = a.transpose()?;
                let mut results = vec![vec![]; 16];
                crate::linear::parallel(&mut results, workers, 1, |i, words| {
                    let b = [0.25, -1.5, (i + 1) as f64 / 3., 0.75];
                    let mut work = vec![f64::NAN; b.len()];
                    for transpose in [false, true, true, false] {
                        let dense = solve(if transpose { &at } else { &a }, &b, &Backend::Auto)?.0;
                        let mut oracle = b;
                        let mut actual = b;
                        if transpose {
                            gp.solve_transpose(&mut oracle, &mut work[..b.len()]);
                            work.fill(f64::NAN);
                            lu.solve_transpose(&mut actual, &mut work)?;
                        } else {
                            gp.solve(&mut oracle, &mut work[..b.len()]);
                            work.fill(f64::NAN);
                            lu.solve(&mut actual, &mut work)?;
                        }
                        for ((v, d), old) in actual.into_iter().zip(dense).zip(oracle) {
                            assert!((v - d).abs() < 1e-12 && (v - old).abs() < 1e-12);
                        }
                        words.extend(actual.map(f64::to_bits));
                    }
                    assert_eq!(&words[..4], &words[12..]);
                    assert_eq!(&words[4..8], &words[8..12]);
                    Ok(())
                })?;
                bits.extend(results);
            }
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn parallel_adjoint_stage_is_bitwise_deterministic() -> Result<()> {
        // One broad level of independent nonsymmetric blocks. Both the
        // factor and forward solve exceed HELIX's serial cutoffs.
        const WIDTH: usize = 9;
        let n = 1024 * WIDTH;
        let mut g = Matrix::new(n);
        for i in 0..n {
            let first = i / WIDTH * WIDTH;
            g.add(i, i, 4.);
            for j in first..first + WIDTH {
                g.add(i, j, (i as f64 - j as f64) / 32.);
            }
        }
        let q = Matrix::new(n);
        let target: Vec<_> = (0..n).map(|i| (i % 23) as f64 - 11.).collect();
        let b = g.product(&target);
        let bt = g.transpose()?.product(&target);
        let mut reference = None;
        for workers in [1, 4, 8] {
            let lu = AdjointPool::new(workers).linearize(&g, &q, 0., &[])?;
            let stats = lu.helix.stats();
            assert!(lu.helix.has_unscaled_input() && !lu.helix.is_compact());
            assert!(stats.nnz_l + stats.nnz_u - n > 1 << 16);
            let (mut x, mut xt) = (b.clone(), bt.clone());
            let mut work = vec![f64::NAN; n];
            lu.solve(&mut x, &mut work)?;
            work.fill(f64::NAN);
            lu.solve_transpose(&mut xt, &mut work)?;
            for result in [&x, &xt] {
                assert!(result
                    .iter()
                    .zip(&target)
                    .all(|(v, t)| (v - t).abs() < 1e-12));
            }
            let bits: Vec<_> = x.into_iter().chain(xt).map(f64::to_bits).collect();
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn pivoted_near_singular_transpose_reuses_and_recovers() -> Result<()> {
        // The lower coupling reverses the order of the diagonal blocks.
        // Neither diagonal of the first block is an acceptable static pivot.
        let mut g = Matrix::new(4);
        let tiny = 2_f64.powi(-30);
        for (i, row) in [
            [tiny, 1., 0., 0.],
            [2., tiny, 0., 0.],
            [0.25, 0., 1., 1.],
            [0., 0., 1., 1. + tiny],
        ]
        .into_iter()
        .enumerate()
        {
            for (j, v) in row.into_iter().enumerate() {
                g.add(i, j, v);
            }
        }
        let mut q = Matrix::new(4);
        q.add(0, 0, 4.);
        q.add(1, 1, 4.);
        let mut pool = AdjointPool::new(4);
        let mut cached = None;
        let mut work = Vec::new();
        for alpha in [0., 0., 1., 0.] {
            let lu = pool.reuse(&g, &q, alpha, cached.take())?;
            let repeated = pool.reuse(&g, &q, alpha, Some(lu.clone()))?;
            assert!(Arc::ptr_eq(&lu, &repeated));
            assert_eq!(lu.helix.has_unscaled_input(), alpha != 0.);
            let gp = step_linearize(&g, &q, alpha, &[])?;
            if alpha == 0. {
                // The exact half-ulp response rounds to zero. Even the best
                // representable solution leaves a one-bit residual.
                let mut rhs = [f64::from_bits(1), 0., 0., 0.];
                let mut reference = rhs;
                gp.solve_transpose(&mut reference, &mut [0.; 4]);
                lu.solve_transpose(&mut rhs, &mut work)?;
                assert_eq!(rhs, reference);
                assert_eq!(rhs, [0.; 4]);
            }
            let a = baseline_matrix(&g, &q, alpha, &[]);
            for transpose in [true, false] {
                let target = [2., -3., 5., -7.];
                let mut rhs = if transpose {
                    a.transpose()?.product(&target)
                } else {
                    a.product(&target)
                };
                let mut old = rhs.clone();
                if transpose {
                    lu.solve_transpose(&mut rhs, &mut work)?;
                    gp.solve_transpose(&mut old, &mut [0.; 4]);
                } else {
                    lu.solve(&mut rhs, &mut work)?;
                    gp.solve(&mut old, &mut [0.; 4]);
                }
                for ((v, expected), reference) in rhs.into_iter().zip(target).zip(old) {
                    relative(v, expected, 1e-12);
                    relative(v, reference, 1e-12);
                }
            }
            assert!(lu.solve_transpose(&mut [f64::NAN; 4], &mut work).is_err());
            cached = Some(lu);
        }

        // A nonzero residual is not required to diagnose rank loss.
        g.add(3, 3, -tiny);
        assert!(pool.reuse(&g, &q, 0., cached).is_err());
        g.add(3, 3, f64::NAN);
        assert!(pool.linearize(&g, &q, 0., &[]).is_err());
        // The last pivot can round to a nonzero value (1 - 49 * (1/49)).
        let mut dependent = Matrix::new(2);
        for j in 0..2 {
            dependent.add(0, j, 49.);
            dependent.add(1, j, 1.);
        }
        assert!(AdjointLu::factor(&dependent).is_err());
        Ok(())
    }

    #[test]
    fn balanced_differential_adjoint_accepts_quiet_common_mode_rows() -> Result<()> {
        // The two outputs drive the same feedback path. Their differential
        // seed cancels at a and b, so the row -lambda_a + 2 lambda_b = 0
        // sees only rounding noise in both its residual and its scale.
        let c = parse_netlist(
            "R1 a b 1\nR2 b 0 1\nRp p a 1\nRn n a 1\nRd p n 1\n\
             G1 b 0 a 0 5\nGp b 0 p 0 1\nGn b 0 n 0 1",
        )?;
        let (g, q) = c.transient_jacobians(0., &c.dc(0., &crate::linear::Backend::Auto)?)?;
        let lu = AdjointPool::new(1).linearize(&g, &q, 0., &[])?;
        assert!(lu.helix.stats().min_pivot_ratio < 1.);
        let mut lambda = vec![0.; g.dim()];
        lambda[c.node("p").unwrap().0] = 1.;
        lambda[c.node("n").unwrap().0] = -1.;
        lu.solve_transpose(&mut lambda, &mut Vec::new())?;
        for (name, expected) in [("p", 1. / 3.), ("n", -1. / 3.), ("a", 0.), ("b", 0.)] {
            assert!((lambda[c.node(name).unwrap().0] - expected).abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn transient_and_monodromy_finite_differences_and_thread_parity() -> Result<()> {
        use crate::floquet::Boundary;

        // Both the initial-voltage and transconductance perturbations are
        // linear on this fixed mesh. Central differences have no step bias.
        let make = |workers, initial: f64, gain: f64| {
            let c = parse_netlist(&format!(
                "R1 a 0 2\nC1 a 0 1\nR2 b 0 4\nC2 b 0 0.5\n\
                 G1 0 b a 0 {gain}\n.ic v(a)={initial} v(b)=0.125"
            ))?;
            let config = Config {
                method: Method::BackwardEuler,
                initial_step: 0.125,
                max_step: 0.125,
                adaptive: false,
                osdi_workers: workers,
                ..Default::default()
            };
            Simulator::new(c, config, vec![], false)
        };
        let value = |initial, gain| -> Result<_> {
            let mut sim = make(1, initial, gain)?;
            sim.advance(1.)?;
            Ok(sim.voltage(sim.circuit.node("b").unwrap()))
        };
        let h = 1. / 256.;
        let dx = (value(1. + h, 0.75)? - value(1. - h, 0.75)?) / (2. * h);
        let dg = (value(1., 0.75 + h)? - value(1., 0.75 - h)?) / (2. * h);
        let mut reference = None;
        for workers in [1, 4, 8] {
            let mut sim = make(workers, 1., 0.75)?;
            let a = sim.circuit.node("a").unwrap();
            let b = sim.circuit.node("b").unwrap();
            let tape = AdjointTape::record(&mut sim, 1.)?;
            let params = [TransientParameter::Primitive("g1".into())];
            let (_, gradient) =
                tape.objective_gradient(TransientObjective::Terminal(b), &params, workers)?;
            relative(gradient[0].derivative, dg, 1e-10);
            let mut seed = vec![0.; sim.x.len()];
            let mut direction = seed.clone();
            seed[b.0] = 1.;
            direction[a.0] = 1.;
            let mut sim = make(workers, 1., 0.75)?;
            let cell = CellTape::record(&mut sim, 1., &[], |_, _| vec![]).unwrap();
            let mono = cell.monodromy(Boundary::Periodic).unwrap();
            let forward = mono.apply(&direction).unwrap();
            let dual = mono.apply_transpose(&seed).unwrap();
            let backward = cell.backward(&seed, cell.path()).unwrap();
            for v in [forward[b.0], dual[a.0], backward[a.0]] {
                relative(v, dx, 1e-10);
            }

            // Independent GP Euler recurrence, with a fresh factor at
            // each endpoint. The gain stamps -v(a) in residual row b.
            let mut oracle = seed.clone();
            let mut slope = 0.;
            let mut work = vec![0.; seed.len()];
            for pair in tape.biases.windows(2).rev() {
                let right = &pair[1];
                let alpha = 1. / (right.t - pair[0].t);
                step_linearize(&right.f, &right.q, alpha, &[])?
                    .solve_transpose(&mut oracle, &mut work);
                slope += oracle[b.0] * right.x[a.0];
                for (i, v) in oracle.iter_mut().enumerate() {
                    *v *= alpha * pair[0].q.get(i, i);
                }
            }
            relative(gradient[0].derivative, slope, 1e-10);
            relative(dual[a.0], oracle[a.0], 1e-10);
            let repeated = mono.apply_transpose(&seed).unwrap();
            assert!(dual
                .iter()
                .zip(repeated)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            let mut bits = vec![gradient[0].derivative.to_bits()];
            for v in [forward, dual, backward] {
                bits.extend(v.into_iter().map(f64::to_bits));
            }
            for sample in tape.backward(&seed)?.samples {
                bits.extend(sample.lambda.into_iter().map(f64::to_bits));
            }
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    #[test]
    fn lu_pool_four_way_zero_ulp() -> Result<()> {
        four_way(|case, _| {
            let mut pool = AdjointPool::new(1);
            let mut compat = LuTemplatePool::new();
            let mut bits = vec![];
            let mut q = Matrix::new(4);
            q.add(0, 0, 1.);
            // Relative to the first pattern, the second differs only in
            // row_idx and the third only in col_ptr. Change values on a
            // hit, evict the oldest template, then revisit that pattern.
            for (k, (i, j)) in [(1, 0), (2, 0), (1, 2), (3, 2), (1, 0), (1, 3), (1, 0)]
                .into_iter()
                .enumerate()
            {
                let mut f = Matrix::new(4);
                for d in 0..4 {
                    f.add(d, d, 1. + d as f64);
                }
                f.add(i, j, 2. + case as f64 / 8.);
                let alpha = if k == 4 { -0.99 } else { 0.25 };
                let lu = pool.linearize(&f, &q, alpha, &[])?;
                let gp = if BASELINE.get() {
                    factor(&baseline_matrix(&f, &q, alpha, &[]))?
                } else {
                    compat.linearize(&f, &q, alpha, &[])?
                };
                for stats in [lu.helix.stats(), gp.stats()] {
                    assert_eq!(stats.factor_calls, 1);
                    assert_eq!(stats.refactor_calls, 0);
                }
                if !BASELINE.get() {
                    assert_eq!(pool.templates.len(), (k + 1).min(4));
                    assert_eq!(compat.templates.len(), pool.templates.len());
                    for ((a, _), (b, _)) in pool.templates.iter().zip(&compat.templates) {
                        assert!(same_pattern(a, b));
                    }
                    if k == 5 {
                        assert_eq!(pool.templates.front().unwrap().0.row_idx, [0, 2, 1, 2, 3]);
                    }
                }
                let mut rhs = [0.25, -3., -0., case as f64];
                let mut old = rhs;
                let mut work = vec![0.; 4];
                lu.solve(&mut rhs, &mut work)?;
                bits.extend(rhs.map(f64::to_bits));
                lu.solve_transpose(&mut rhs, &mut work)?;
                bits.extend(rhs.map(f64::to_bits));
                gp.solve(&mut old, &mut work[..4]);
                bits.extend(old.map(f64::to_bits));
                gp.solve_transpose(&mut old, &mut work[..4]);
                bits.extend(old.map(f64::to_bits));
            }
            Ok(bits)
        })
    }

    #[test]
    fn numeric_failure_does_not_poison_a_template() -> Result<()> {
        let mut pool = AdjointPool::new(1);
        let mut compat = LuTemplatePool::new();
        let mut f = Matrix::new(1);
        let mut q = Matrix::new(1);
        f.add(0, 0, 1.);
        q.add(0, 0, -1.);
        let first = pool.linearize(&f, &q, 0., &[])?;
        let old_first = compat.linearize(&f, &q, 0., &[])?;
        assert!(pool.linearize(&f, &q, 1., &[]).is_err());
        assert!(compat.linearize(&f, &q, 1., &[]).is_err());
        let last = pool.linearize(&f, &q, 0.5, &[])?;
        let old_last = compat.linearize(&f, &q, 0.5, &[])?;
        assert_eq!(pool.templates.len(), 1);
        assert_eq!(compat.templates.len(), 1);
        for (lu, gp, expected) in [(first, old_first, 1.0_f64), (last, old_last, 2.)] {
            let mut rhs = [1.];
            lu.solve(&mut rhs, &mut Vec::new())?;
            assert_eq!(rhs[0].to_bits(), expected.to_bits());
            let mut old = [1.];
            gp.solve(&mut old, &mut [0.]);
            assert_eq!(old[0].to_bits(), expected.to_bits());
        }
        Ok(())
    }

    #[test]
    fn backward_rejects_overflow_without_poisoning_the_tape() -> Result<()> {
        let run = |osdi_workers| -> Result<_> {
            let circuit = parse_netlist("* single resistor\nR1 out 0 2")?;
            let config = Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, 1.)?;
            for weight in [f64::MAX, f64::MAX / 2.] {
                assert!(tape.backward(&[weight]).is_err());
            }
            let heat = tape.backward(&[1.])?;
            assert_eq!(heat.samples[1].lambda[0], 4.);
            Ok(heat
                .samples
                .iter()
                .map(|s| s.lambda[0].to_bits())
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn adjoint_tape_four_way_zero_ulp() -> Result<()> {
        four_way(|case, osdi_workers| {
            let circuit = parse_netlist(
                "* RC ladder
V1 in 0 1
R1 in a 1k
C1 a 0 1p
R2 a out 2k
C2 out 0 2p
.ic v(out)=0.125",
            )?;
            let out = circuit.node("out").unwrap();
            let method = [
                Method::BackwardEuler,
                Method::Trapezoidal,
                Method::SpiceTrap,
                Method::Gear2,
                Method::TrBdf2,
            ][case % 5];
            let h = (case + 10) as f64 * 1e-12;
            let config = Config {
                method,
                adaptive: false,
                initial_step: h,
                max_step: h,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, 8.75 * h)?;
            let mut objective = vec![-0.; sim.x.len()];
            objective[out.0] = 1.;
            let heatmap = tape.backward(&objective)?;
            let mut bits = vec![];
            for sample in heatmap.samples {
                bits.extend([sample.time.to_bits(), sample.area.to_bits()]);
                bits.extend(
                    sample
                        .state
                        .iter()
                        .chain(&sample.lambda)
                        .map(|v| v.to_bits()),
                );
            }
            let params = ["r1", "c1", "r2", "c2", "v1"]
                .map(|name| TransientParameter::Primitive(name.into()));
            let weights = vec![objective; tape.samples().len()];
            for p in tape.stage_gradient(&weights, &params, 1)? {
                bits.extend([p.nominal.to_bits(), p.derivative.to_bits()]);
            }
            Ok(bits)
        })
    }

    #[test]
    fn transient_mismatch_gain_and_mutual_axes() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let [input, out, p, s] = ["in", "out", "p", "s"].map(|n| b.node(n));
        b.voltage(input, GROUND, Source::Dc(0.5));
        b.vccs(GROUND, out, input, GROUND, 0.002);
        b.record_sens_gain("G1", (GROUND, out), (input, GROUND), 0.002, false)?;
        b.resistor(out, GROUND, 1000.);
        // At k=0 no nominal flux stamp is needed. The open secondary
        // still has dV/dk = sqrt(L1 L2) dIprimary/dt = 2 V.
        b.named_current(
            "ip",
            GROUND,
            p,
            Source::Pwl(vec![(0., 0.), (1e-6, 1.)]),
            crate::Complex64::new(1., 0.),
        )?;
        let a = b.inductor(p, GROUND, 1e-6);
        b.record_sens_primitive("l1", 'l', None);
        let d = b.inductor(s, GROUND, 4e-6);
        b.record_sens_primitive("l2", 'l', None);
        b.record_sens_mutual("K1", (a, d), (1e-6, 4e-6), 0.);
        let c = b.build()?;
        let params = ["g1", "k1"].map(|name| TransientParameter::Primitive(name.into()));
        let draws = [[(0, 1e-4)], [(1, 0.05)]];
        let run = |osdi_workers| -> Result<_> {
            c.set_osdi_workers(osdi_workers);
            // At omega = 1 Mrad/s a unit AC current gives dV/dk = 2j.
            let ac = c.ac_mismatch(
                &[1e6 / std::f64::consts::TAU],
                (s, GROUND),
                &[crate::AcMismatchParameter::Primitive("k1".into())],
                &[[(0, 0.05)]],
                None,
                &crate::linear::Backend::Auto,
            )?;
            assert!((ac.points[0].rms - 0.1).abs() < 1e-12);
            let dc = c.dc_mismatch_projected(
                (out, GROUND),
                &params[..1],
                &draws[..1],
                None,
                &crate::linear::Backend::Auto,
            )?;
            assert!((dc.variance.sqrt() - 0.05).abs() < 1e-12);
            let config = Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 1e-8,
                max_step: 1e-8,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, 2e-8)?;
            let mut objective: Vec<_> = tape.samples().map(|(_, x)| vec![0.; x.len()]).collect();
            let last = objective.last_mut().unwrap();
            last[out.0] = 1.;
            last[s.0] = 1.;
            let result =
                tape.mismatch_projected(&objective, &params, &draws, None, osdi_workers)?;
            let g = result.parameters[0].derivative;
            let k = result.parameters[1].derivative;
            assert!(
                (g - 500.).abs() < 1e-10 && (k - 2.).abs() < 1e-10,
                "{g} {k}"
            );
            assert!((result.variance - 0.0125).abs() < 1e-12);
            Ok([ac.points[0].rms, dc.variance, g, k, result.variance].map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn parallel_rl_startup_weights_follow_inductances() -> Result<()> {
        let c = parse_netlist(
            "* parallel branches with unequal DC resistances
Iin feed 0 PWL(0 0 1u 0.1)
L1 feed a 1u
R1 a 0 1
L2 feed b 1u
R2 b 0 3",
        )?;
        let feed = c.node("feed").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 1e-8,
                max_step: 1e-8,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            sim.jump()?;
            assert!((sim.voltage(feed) + 0.05).abs() < 1e-12);
            let tape = AdjointTape::record(&mut sim, 1e-8)?;
            let mut objective: Vec<_> = tape.samples().map(|(_, x)| vec![0.; x.len()]).collect();
            objective[0][feed.0] = 1.;
            let params = ["l1", "l2"].map(|name| TransientParameter::Primitive(name.into()));
            let gradient = tape.stage_gradient(&objective, &params, osdi_workers)?;
            // V = I' L1 L2 / (L1 + L2), so both sensitivities are I'/4.
            for g in &gradient {
                assert!((g.derivative + 25_000.).abs() < 1e-8, "{}", g.derivative);
            }
            Ok(gradient
                .iter()
                .map(|g| g.derivative.to_bits())
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn projected_feed_voltage_includes_startup_inductance_derivative() -> Result<()> {
        let c = parse_netlist(
            "* outgoing current slope is -100 kA/s
Iin feed 0 PWL(0 0 1u 0.1)
L1 feed out 1u
R1 out 0 19",
        )?;
        let feed = c.node("feed").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 1e-8,
                max_step: 1e-8,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            sim.jump()?;
            assert!((sim.voltage(feed) + 0.1).abs() < 1e-12);
            let tape = AdjointTape::record(&mut sim, 1e-8)?;
            let mut objective: Vec<_> = tape.samples().map(|(_, x)| vec![0.; x.len()]).collect();
            objective[0][feed.0] = 1.;
            let params = ["l1", "r1"].map(|name| TransientParameter::Primitive(name.into()));
            let gradient = tape.stage_gradient(&objective, &params, osdi_workers)?;
            let dl = gradient[0].derivative;
            assert!((dl + 1e5).abs() < 1e-8, "{dl}");
            assert_eq!(gradient[1].derivative, 0.);
            Ok(dl.to_bits())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn ramp_controlled_vccs_includes_startup_gain_slope() -> Result<()> {
        let c = parse_netlist(
            "* Vfeed(0+) = L g Vctrl'(0+)
Vctrl ctrl 0 PWL(0 0 1u 2)
G1 0 feed ctrl 0 3m
L1 feed 0 4u",
        )?;
        let feed = c.node("feed").unwrap();
        let mut sim = startup_simulator(c, 1e-8)?;
        sim.jump()?;
        relative(sim.voltage(feed), 4e-6 * 3e-3 * 2e6, 1e-12);
        let saved = sim.adjoint_dc_bias().unwrap().clone();
        let tape = AdjointTape::record(&mut sim, 1e-8)?;
        assert!(Arc::ptr_eq(&tape.initial_dc.as_ref().unwrap().x, &saved));
        let mut weights = vec![vec![0.; sim.x.len()]; tape.samples().len()];
        weights[0][feed.0] = 1.;
        let params = ["g1", "l1"].map(|name| TransientParameter::Primitive(name.into()));
        let gradient = tape.stage_gradient(&weights, &params, 1)?;
        relative(gradient[0].derivative, 4e-6 * 2e6, 1e-12);
        relative(gradient[1].derivative, 3e-3 * 2e6, 1e-12);
        Ok(())
    }

    #[test]
    fn startup_gain_slope_survives_dc_offset_on_picosecond_step() -> Result<()> {
        let c = parse_netlist(
            "* Vfeed(0+) = L g Vctrl'(0+)
Vctrl ctrl 0 PWL(0 1 1 2)
G1 0 feed ctrl 0 3m
L1 feed 0 4u",
        )?;
        let feed = c.node("feed").unwrap();
        let mut sim = startup_simulator(c, 1e-12)?;
        sim.jump()?;
        relative(sim.voltage(feed), 4e-6 * 3e-3, 1e-12);
        let tape = AdjointTape::record(&mut sim, 1e-12)?;
        let mut weights = vec![vec![0.; sim.x.len()]; tape.samples().len()];
        weights[0][feed.0] = 1.;
        let gain = TransientParameter::Primitive("g1".into());
        let gradient = tape.stage_gradient(&weights, &[gain], 1)?;
        relative(gradient[0].derivative, 4e-6, 1e-12);
        Ok(())
    }

    #[test]
    fn startup_ramp_derivatives_ignore_unrelated_fast_rates() -> Result<()> {
        let c = parse_netlist(
            "* A global directional step would round the 1 V/s ramp away
Vctrl ctrl 0 PWL(0 1 1 2)
G1 0 feed ctrl 0 3m
L1 feed 0 4u
D1 0 ctrl dm
.model dm D(IS=1e-14 CJO=1p VJ=1 M=0.5)
Vfast fast 0 PWL(0 0 1p 1)",
        )?;
        let feed = c.node("feed").unwrap();
        let branch = c.branch("vctrl").unwrap();
        let mut sim = startup_simulator(c, 1e-12)?;
        sim.jump()?;
        relative(sim.voltage(feed), 4e-6 * 3e-3, 1e-12);
        let tape = AdjointTape::record(&mut sim, 1e-12)?;
        let mut weights = vec![vec![0.; sim.x.len()]; tape.samples().len()];
        weights[0][feed.0] = 1.;
        weights[0][branch.0] = 1.;
        // Vfeed = L g Vctrl', Ictrl includes -Cjo Vctrl' / sqrt(1 + Vctrl/Vj).
        let params = ["g1", "d1.cjo"].map(|name| TransientParameter::Primitive(name.into()));
        let gradient = tape.stage_gradient(&weights, &params, 2)?;
        relative(gradient[0].derivative, 4e-6, 1e-12);
        relative(
            gradient[1].derivative,
            -std::f64::consts::FRAC_1_SQRT_2,
            1e-8,
        );
        Ok(())
    }

    #[test]
    fn inductive_trigger_keeps_the_reference_dc_sensitivity() -> Result<()> {
        let c = parse_netlist(
            "* forced inductor current and independently biased reference
Iin 0 feed SIN(0 1m 100k)
L1 feed out 1m
R1 out 0 19
Vbias bias 0 0.1
Rbias bias ref 1k
Cref ref 0 1u
Vramp ramp 0 PWL(0 0 10u 1)",
        )?;
        let feed = c.node("feed").unwrap();
        let trigger = CrossingSpec::new(feed, 0., CrossingDirection::Falling);
        let mut target = CrossingSpec::new(c.node("ramp").unwrap(), 0.5, CrossingDirection::Rising);
        target.terms.push((c.node("ref").unwrap(), -1.));
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 1e-7,
                max_step: 1e-7,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            assert_eq!(sim.voltage(feed), 0.);
            sim.jump()?;
            assert!((sim.voltage(feed) - 0.2 * std::f64::consts::PI).abs() < 1e-12);
            let tape = AdjointTape::record(&mut sim, 1e-5)?;
            let params = ["vbias", "r1"].map(|p| TransientParameter::Primitive(p.into()));
            let delay = tape.delay_gradient(&trigger, &target, &params, osdi_workers)?;
            // The RC remains at Vbias throughout. The 1 V / 10 us ramp
            // therefore crosses the moving target 10 us later per volt.
            let bias = delay.parameters[0].derivative;
            assert!((bias - 1e-5).abs() < 1e-15, "{bias:e}");
            let omega = std::f64::consts::TAU * 1e5;
            let reactance = omega * 1e-3;
            let expected = -reactance / (19_f64.powi(2) + reactance.powi(2)) / omega;
            let trigger_sensitivity = delay.parameters[1].derivative;
            assert!((trigger_sensitivity / expected - 1.).abs() < 1e-3);
            Ok([delay.time, bias, trigger_sensitivity].map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn startup_simulator(c: Circuit, step: f64) -> Result<Simulator> {
        Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: step,
                max_step: step,
                atol: 1e-12,
                rtol: 1e-9,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    fn relative(actual: f64, expected: f64, tol: f64) {
        let err = ((actual - expected) / expected).abs();
        assert!(
            err < tol,
            "got {actual:e}, expected {expected:e}, relative error {err:e}"
        );
    }

    #[test]
    fn fixed_inductor_ramp_matches_both_voltage_limits_from_time_zero() -> Result<()> {
        let c = parse_netlist(
            "* triangular current with a plateau
I1 0 e PWL(0 0 2u 2m 4u 2m 6u 0)
L1 e x 100u
R1 x 0 500",
        )?;
        let e = c.node("e").unwrap();
        let x = c.node("x").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 1e-6,
                max_step: 1e-6,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            assert_eq!(sim.voltage(e), 0.);
            let mut bits = Vec::new();
            while sim.time < 6e-6 {
                let (s, _) = sim.step(6e-6)?;
                assert_eq!(s.method, Method::TrBdf2);
                let slope = if s.start < 2e-6 {
                    1.
                } else if s.start < 4e-6 {
                    0.
                } else {
                    -1.
                };
                // Vx = R i, Ve = Vx + L di/dt. Include the first TR stage
                // without an explicit sim.jump() to catch a doubled L di/dt.
                for (u, y) in [(0., &*s.first), (GAMMA, &*s.stage), (1., &*s.last)] {
                    let t = (s.start + u * (s.end - s.start)) * 1e6;
                    let vx = 0.5 * t.min(2.).min(6. - t);
                    let ve = vx + 0.1 * slope;
                    assert!((y[x.0] - vx).abs() < 1e-12, "{t} us: {y:?}");
                    assert!((y[e.0] - ve).abs() < 1e-12, "{t} us: {y:?}");
                    bits.extend(y.iter().map(|v| v.to_bits()));
                }
            }
            Ok(bits)
        };
        let one = run(1)?;
        assert_eq!(one, run(4)?);
        assert_eq!(one, run(8)?);
        Ok(())
    }

    #[test]
    fn inductor_corner_adjoint_matches_gate_and_drain_central_differences() -> Result<()> {
        let run =
            |[l, width]: [f64; 2], osdi_workers, params: &[TransientParameter]| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* forced current jumps the gate from 0 to 0.5 V at 1 us
I1 0 g PWL(0 0 1u 0 2u 1m)
L1 g x {l}
R1 x 0 500
Vdd dd 0 1.8
M1 d g 0 0 n W={width} L=1u
.model n NMOS(level=1 kp=130u vto=0.36 lambda=0.04)
R2 dd d 1k
C1 d 0 200p"
                ))?;
                let gate = CrossingSpec::new(c.node("g").unwrap(), 0.55, CrossingDirection::Rising);
                let d = c.node("d").unwrap();
                let mut sim = startup_simulator(c, 0.25e-6)?;
                sim.config.osdi_workers = osdi_workers;
                let tape = AdjointTape::record(&mut sim, 1.25e-6)?;
                let time = tape.crossing_gradient(&gate, params, osdi_workers)?;
                let (drain, grad) =
                    tape.objective_gradient(TransientObjective::Terminal(d), params, osdi_workers)?;
                Ok(([time.time, drain], [time.parameters, grad]))
            };
        let nominal = [500e-6, 10e-6];
        let params = ["l1", "m1.w"].map(|p| TransientParameter::Primitive(p.into()));
        let (values, gradients) = run(nominal, 1, &params)?;
        relative(values[0], 1.1e-6, 1e-12);
        for i in 0..2 {
            let mut hi = nominal;
            let mut lo = nominal;
            hi[i] *= 1. + 1e-5;
            lo[i] *= 1. - 1e-5;
            let (plus, _) = run(hi, 1, &[])?;
            let (minus, _) = run(lo, 1, &[])?;
            for j in 0..2 {
                let fd = (plus[j] - minus[j]) / (hi[i] - lo[i]);
                let adj = gradients[j][i].derivative;
                println!("observable={j} axis={i} adjoint={adj:e} central={fd:e}");
                if i == 1 && j == 0 {
                    assert_eq!((adj, fd), (0., 0.));
                } else {
                    relative(adj, fd, 1e-6);
                }
            }
        }
        for workers in [4, 8] {
            let (v, g) = run(nominal, workers, &params)?;
            assert_eq!(v.map(f64::to_bits), values.map(f64::to_bits));
            for (a, b) in g.iter().flatten().zip(gradients.iter().flatten()) {
                assert_eq!(a.derivative.to_bits(), b.derivative.to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn tranmatch_inductive_jump_with_charging_capacitor_matches_finite_differences() -> Result<()> {
        for load in [
            "R2 out held 1MEG\nC2 held 0 1f",
            // The isolated G2/C2 node has no DC path. Initialize its
            // charge explicitly and let it charge freely after the jump.
            "G2 0 held a 0 1m\nC2 held 0 1p\n.ic v(held)=0",
            "G2 0 held a 0 1m\nR2 held 0 1k\nC2 held 0 1p",
        ] {
            let measure = |[r, g, l]: [f64; 3], params: &[TransientParameter]| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* inductive drive with a charging load in the same component
Iin 0 a SIN(0 1m 25MEG)
L1 a 0 {l}
G1 0 out a 0 {g}
R1 out 0 {r}
{load}"
                ))?;
                let out = c.node("out").unwrap();
                let held = c.node("held").unwrap();
                let mut sim = startup_simulator(c, 5e-10)?;
                sim.jump()?;
                assert!(sim.voltage(out) > 0.1569);
                assert_eq!(sim.voltage(held), 0.);
                let tape = AdjointTape::record(&mut sim, 5e-10)?;
                assert!(sim.voltage(held) > 0.);
                let grid: Vec<_> = tape.samples().map(|(t, _)| t.to_bits()).collect();
                let target = CrossingSpec::new(out, 0.1569, CrossingDirection::Falling);
                Ok((grid, tape.crossing_gradient(&target, params, 1)?))
            };
            let nominal = [1e3, 1e-3, 1e-6];
            let params = ["r1", "g1", "l1"].map(|name| TransientParameter::Primitive(name.into()));
            let (grid, center) = measure(nominal, &params)?;
            for (i, axis) in center.parameters.iter().enumerate() {
                let mut lo = nominal;
                let mut hi = nominal;
                lo[i] *= 1. - 1e-7;
                hi[i] *= 1. + 1e-7;
                let (lo_grid, left) = measure(lo, &[])?;
                let (hi_grid, right) = measure(hi, &[])?;
                assert_eq!(grid, lo_grid);
                assert_eq!(grid, hi_grid);
                relative(
                    axis.derivative,
                    (right.time - left.time) / (hi[i] - lo[i]),
                    1e-6,
                );
            }
        }
        Ok(())
    }

    #[test]
    fn tranmatch_startup_separates_load_jump_from_stored_dc_bias() -> Result<()> {
        let c = parse_netlist(
            "* DC bias charges C2 through R2 before the inductive jump
Iin 0 a PWL(0 0 10n 1m)
L1 a 0 1u
G1 0 out a 0 1m
Ibias 0 out 50u
R1 out 0 1k
R2 out held 1k
C2 held 0 1p",
        )?;
        let out = c.node("out").unwrap();
        let held = c.node("held").unwrap();
        let mut sim = startup_simulator(c, 1e-10)?;
        sim.jump()?;
        relative(sim.voltage(held), 0.05, 1e-12);
        relative(sim.voltage(out), 0.1, 1e-12);
        let tape = AdjointTape::record(&mut sim, 1e-10)?;
        let mut weights = vec![vec![0.; sim.x.len()]; tape.samples().len()];
        weights[0][out.0] = 1.;
        // Vout(0+) = Ibias R1 + G1 Va (R1 || R2). The initial C2
        // voltage tracks Ibias R1 independently of its capacitance.
        let params = ["ibias", "r1", "r2", "g1", "c2"]
            .map(|name| TransientParameter::Primitive(name.into()));
        let gradient = tape.stage_gradient(&weights, &params, 1)?;
        for (axis, expected) in gradient.iter().zip([1e3, 75e-6, 25e-6, 50.]) {
            relative(axis.derivative, expected, 1e-12);
        }
        assert_eq!(gradient[4].derivative, 0.);
        Ok(())
    }
}
