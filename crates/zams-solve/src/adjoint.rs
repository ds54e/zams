//! Discrete transient sensitivities on smooth intervals and fixed event paths.
//! Step sizes and source breakpoints are held fixed. Devices
//! must have smooth, memoryless f(t,x), q(t,x) with unlimited bias
//! Jacobians sampled in the corresponding analysis (e.g. MOS1 and quasi-static PSP103).
//! Positive charge flows from ground **into** the selected KCL node.

use crate::checkpoint_sens::{AnchorAdjoints, TralStage, TralTrace};
use crate::linear::{Csc, Matrix};
use crate::sparse_lu::{CscPattern, GpLu, SparseLuBackend};
use crate::DcMismatchDerivative;
use crate::{error, Circuit, Method, Node, Result, Simulator, GAMMA};
pub use crate::{
    DcMismatchParameter as TransientParameter, DcMismatchProjection as TransientMismatch,
};
use std::borrow::Cow;
use std::collections::VecDeque;
use std::sync::Arc;
pub use zams_osdi::ParamScope;

mod cell;
mod crossing;
pub mod danskin_mpp;
pub mod dwr_estimator;
mod heatmap;
mod noise;
pub use noise::{NoiseOptions, TransientNoise};
mod screening;
pub use cell::Monodromy;
pub(crate) use cell::Tone;
pub use cell::{
    CellError, CellPath, CellTape, DefectEvaluator, ErrorLedger, Event, GuardId, LedgerWindow,
    TiePolicy, Uncertified,
};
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
    factor_fresh(&stage.pattern, &stage.values)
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

// A streaming sweep only needs the most recent numeric factors.
pub(crate) struct PencilLu {
    stage: StageCsc,
    cached: Option<(CscPattern, GpLu)>,
}

impl PencilLu {
    pub(crate) fn new() -> Self {
        Self {
            stage: StageCsc::new(),
            cached: None,
        }
    }

    pub(crate) fn last(&self) -> Option<&GpLu> {
        self.cached.as_ref().map(|(_, lu)| lu)
    }

    pub(crate) fn factor(&mut self, g: &Matrix, c: &Matrix, alpha: f64) -> Result<&GpLu> {
        let (pattern, values) = self.stage.pencil(g, c, alpha)?;
        // Zero crossings (including underflow in alpha*C) can change the
        // actual pattern even if the Jacobian stencils are frozen.
        if self.cached.as_ref().is_none_or(|(p, _)| {
            p.n != pattern.n || p.col_ptr != pattern.col_ptr || p.row_idx != pattern.row_idx
        }) {
            // Release the previous fill storage before allocating its replacement.
            self.cached = None;
            self.cached = Some((pattern.clone(), GpLu::analyze(pattern)?));
        }
        let (_, lu) = self.cached.as_mut().unwrap();
        // Reuse the numeric buffers, but search for fresh pivots at every phase.
        lu.factor(values)?;
        Ok(lu)
    }
}

// One pool per recording or reverse sweep. Templates never hold a numeric
// factorization. Each returned stage owns its pivots and numeric workspace.
pub(crate) struct LuTemplatePool {
    templates: VecDeque<(CscPattern, GpLu)>,
    stage: StageCsc,
}

impl LuTemplatePool {
    pub(crate) fn new() -> Self {
        Self {
            templates: VecDeque::new(),
            stage: StageCsc::new(),
        }
    }

    pub(crate) fn linearize(
        &mut self,
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
        clamps: &[Node],
    ) -> Result<GpLu> {
        #[cfg(test)]
        if tests::BASELINE.get() {
            return factor(&tests::baseline_matrix(flow, charge, alpha, clamps));
        }
        self.stage.assemble(flow, charge, alpha, clamps)?;
        Self::factor(&mut self.templates, &self.stage.pattern, &self.stage.values)
    }

    fn factor_matrix(&mut self, a: &Matrix) -> Result<GpLu> {
        #[cfg(test)]
        if tests::BASELINE.get() {
            return factor(a);
        }
        // Projections already have their final pattern, including explicit zeros.
        let (pattern, values) = matrix_csc(a);
        Self::factor(&mut self.templates, &pattern, &values)
    }

    fn factor(
        templates: &mut VecDeque<(CscPattern, GpLu)>,
        pattern: &CscPattern,
        values: &[f64],
    ) -> Result<GpLu> {
        const SLOTS: usize = 4;
        let template = match templates.iter().find(|(p, _)| {
            p.n == pattern.n && p.col_ptr == pattern.col_ptr && p.row_idx == pattern.row_idx
        }) {
            Some((_, lu)) => lu,
            None => {
                let lu = GpLu::analyze(pattern)?;
                if templates.len() == SLOTS {
                    templates.pop_front();
                }
                templates.push_back((pattern.clone(), lu));
                &templates.back().unwrap().1
            }
        };
        let mut lu = template.new_workspace()?;
        lu.factor(values)?;
        Ok(lu)
    }

    fn initial_dc(&mut self, c: &Circuit, t: f64, x: &[f64]) -> Result<GpLu> {
        let (f, q) = c.jacobians(t, x)?;
        self.linearize(&f, &q, 0., c.dc_clamps())
    }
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

fn factor_fresh(pattern: &CscPattern, values: &[f64]) -> Result<GpLu> {
    let mut lu = GpLu::analyze(pattern)?;
    lu.factor(values)?;
    Ok(lu)
}

pub(crate) fn factor(a: &Matrix) -> Result<GpLu> {
    let (pattern, values) = matrix_csc(a);
    factor_fresh(&pattern, &values)
}

// A stage residual is f_k + alpha*q_k - I_k minus the sum over
// its parents of (charge*q_j - flow*(f_j - I_j)).
struct History {
    parent: usize,
    charge: f64,
    flow: f64,
}

impl History {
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

// Gear indexes [older, left, end]. Other methods index [left, (TR stage), end].
fn stage_history(
    method: Method,
    h: f64,
    stage: usize,
    older_h: Option<f64>,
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
        let weight = 1. / (GAMMA * (2. - GAMMA));
        (
            alpha,
            vec![
                History {
                    parent: 0,
                    charge: alpha * (1. - weight),
                    flow: 0.,
                },
                History {
                    parent: 1,
                    charge: alpha * weight,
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
    lu: Arc<GpLu>,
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
    lu: GpLu,
    // dQ/dx at 0- for a tape beginning after a startup projection.
    pre_charge: Option<Matrix>,
}

struct StartupAdjoint {
    pre_weights: Vec<(f64, f64)>,
    flux: Option<StartupSample>,
    slope: Option<StartupSample>,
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

impl AdjointTape {
    /// Advance from the simulator's current time to an exact strobe endpoint.
    /// Fixed linear stages share factors for identical integration coefficients.
    /// A switch jump ends the smooth interval and yields an error.
    /// TRAL differentiates the accepted grid and sequence of affine anchors.
    /// Uncertified TRAL rejects latent anchors at entry before advancing.
    /// Recording fails on a grazing radius, an ambiguous wake within a
    /// step, or a latent device whose anchor predates the recording.
    pub fn record(sim: &mut Simulator, strobe: f64) -> Result<Self> {
        check_jump(&sim.circuit, sim.time)?;
        check_adjoint_start(sim)?;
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
        let mut trace = TralTrace::new(sim)?;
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
        let mut pool = LuTemplatePool::new();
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
            injectable,
        };
        while sim.time < strobe {
            let circuit = sim.circuit.clone();
            let prior = sim.previous_charge_sample().map(|s| s.time);
            let previous_h = prior.map(|t| sim.time - t);
            // An adaptive run can spend thousands of steps at the hard cap.
            // If accumulated rounding would leave an extra step at the
            // strobe, divide the remaining interval before forming dQ/dt.
            // Both steps still obey LTE, breakpoints and the maximum step.
            let h = sim.config.max_step;
            let tail = strobe - (sim.time + h);
            let roundoff = (tape.steps.len() as f64 + 1.) * f64::EPSILON * strobe;
            let limit = if sim.config.adaptive
                && tail > 0.
                && tail <= roundoff.min(0.25 * h)
                && 0.5 * h >= sim.config.min_step
            {
                sim.time.midpoint(strobe)
            } else {
                strobe
            };
            let (step, _, tral) = trace.advance(sim, limit)?;
            check_jump(&sim.circuit, step.start)?;
            if !sim.circuit.same_devices(&circuit) {
                return Err(error("switch jump inside adjoint interval"));
            }
            let parent = tape.biases.len() - 1;
            let h = step.end - step.start;
            let kind = Midpoint::new(sim, &step, prior)?;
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
                let (alpha, mut history) = stage_history(step.method, h, i + 1, previous_h);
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
        if sample == 0 {
            self.initial_dc.as_ref()?.lu.plan_metadata()
        } else {
            self.stages.get(sample - 1)?.lu.plan_metadata()
        }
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
            self.derivatives_with_halves(rhs, params, workers, half)?,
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
        )
    }

    fn reverse_weighted<R: AsMut<[f64]>>(
        &self,
        mut rhs: Vec<R>,
        mut visit: impl FnMut(usize, &Stage, &[f64]),
        mut weights: Option<&mut [&mut [(f64, f64)]]>,
        mut pending: AnchorAdjoints,
    ) -> Result<R> {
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
            stage.lu.solve_transpose(lambda, &mut work);
            if !crate::linear::all_finite(lambda) {
                return Err(error(format!("non-finite adjoint at stage {}", k + 1)));
            }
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
                for h in &stage.history {
                    for (v, &l) in w[h.parent].iter_mut().zip(lambda.iter()) {
                        v.0 -= h.flow * l;
                        v.1 += h.charge * l;
                    }
                }
            }
            visit(k + 1, stage, lambda);
            for hist in &stage.history {
                hist.pullback(
                    &self.biases[hist.parent],
                    lambda,
                    parents[hist.parent].as_mut(),
                );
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
        self.derivatives_with_halves(rhs, params, workers, None)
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
    fn startup_flux(&self, rate: &[f64]) -> Result<StartupSample> {
        let n = rate.len();
        let first = &self.biases[0];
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
    fn startup_slope(&self, differential: &[usize], rate: &[f64]) -> Result<Option<StartupSample>> {
        let first = &self.biases[0];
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

    // Transpose the outgoing DAE and its consistency constraints at 0+:
    //   F_d dx + Q_d dx' = -df_d - dQ_d x',    F_a dx' = -dF_a x',
    //   Q_d dx = dq_minus - dq_plus,            F_a dx = -df_a.
    // The first block of multipliers fixes the rate response. The second
    // can have free gauges (e.g. forced current and flux continuity impose
    // the same current). Keep a consistent solution for both blocks.
    fn reverse_startup(
        &self,
        initial: &mut [f64],
        pre_charge: &Matrix,
        post_weights: &mut [(f64, f64)],
        need_flux: bool,
        need_slope: bool,
    ) -> Result<StartupAdjoint> {
        let first = &self.biases[0];
        let n = initial.len();
        check_jump(&self.circuit, first.t)?;
        let (p, differential) = self.circuit.jump_linearization(first.t, &first.x)?;
        let mut equations = vec![(std::collections::BTreeMap::new(), 0., 0.); 2 * n];
        for i in 0..n {
            equations[i].1 = initial[i];
            // P contains charge rows and independent algebraic rows,
            // including summed KCL for floating capacitor groups.
            for &(j, v) in p.row(i) {
                equations[j].0.insert(n + i, v);
                equations[n + j].0.insert(i, v);
            }
        }
        for &i in &differential {
            for &(j, g) in first.f.row(i) {
                equations[j].0.insert(i, g);
            }
        }
        let lambda = crate::linear::constrained_state_and_rates(equations, n, true)
            .map_err(|e| error(format!("inductive startup adjoint: {e}")))?;
        let (rate, projection) = lambda.split_at(n);
        let mut flow = projection.to_vec();
        let mut pre_weights = vec![(0., 0.); n];
        initial.fill(0.);
        for &i in &differential {
            flow[i] = rate[i];
            // Q(0+) - Q(0-) = 0. Only the 0- side depends on the DC
            // solution, through Q_x(0-)^T times the continuity multiplier.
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
        Ok(StartupAdjoint {
            pre_weights,
            flux: need_flux.then(|| self.startup_flux(rate)).transpose()?,
            slope: if need_slope {
                self.startup_slope(&differential, rate)?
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
        self.derivatives_with_halves(objective, params, workers, None)
    }

    fn derivatives_with_halves<'a, R: AsMut<[f64]>>(
        &self,
        mut objective: Vec<R>,
        params: &[TransientParameter],
        workers: usize,
        halves: impl IntoIterator<Item = HalfStep<'a>>,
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
        for mut s in halves {
            let mut matrices = self.circuit.transient_jacobians(s.time, s.x)?;
            s.tral.patch(&mut matrices);
            let (f, q) = matrices;
            step_linearize(&f, &q, s.history.charge, &[])?
                .solve_transpose(&mut s.lambda, &mut vec![0.; n]);
            if !crate::linear::all_finite(&s.lambda) {
                return Err(error("non-finite dense half-step adjoint"));
            }
            let i = s.history.parent;
            s.history
                .pullback(&self.biases[i], &s.lambda, objective[i].as_mut());
            for (w, &l) in weights[i].iter_mut().zip(&s.lambda) {
                w.0 -= s.history.flow * l;
                w.1 += s.history.charge * l;
            }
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
        )?;
        let initial = initial.as_mut();
        let inductive = |p: &TransientParameter| matches!(p, TransientParameter::Primitive(name) if self.circuit.inductive_parameter(name));
        let startup = self
            .initial_dc
            .as_ref()
            .and_then(|dc| dc.pre_charge.as_ref())
            .map(|q| {
                self.reverse_startup(
                    initial,
                    q,
                    weights[0],
                    params.iter().any(inductive),
                    params.iter().any(|p| !inductive(p)),
                )
            })
            .transpose()?;
        let dc_weights = if let Some(dc) = &self.initial_dc {
            dc.lu.solve_transpose(initial, &mut vec![0.; n]);
            if !crate::linear::all_finite(initial) {
                return Err(error("non-finite initial DC adjoint"));
            }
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
        for (i, ((t, x), w)) in self.samples().zip(weights).enumerate() {
            let tral = i
                .checked_sub(1)
                .map(|k| (&self.stages[k].tral, affine.get(&i).map(Vec::as_slice)));
            samples.push(((t, x, ANALYSIS_TRAN, &*w), tral));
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
            let probes = match &startup {
                Some(s) if inductive(param) => Cow::Borrowed(s.flux.as_slice()),
                Some(StartupAdjoint {
                    slope: Some(slope), ..
                }) => {
                    let partial = self.circuit.startup_partial(param, &slope.x);
                    slope.probes(partial, &self.biases[0].x)
                }
                _ => Cow::Borrowed(&[][..]),
            };
            let slopes = probes
                .iter()
                .map(|s| (t, s.x.as_slice(), ANALYSIS_TRAN, s.weights.as_slice()));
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
    use crate::{parse_netlist, Config};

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
                stage.assemble(&f, &q, alpha, clamps)?;
                let expected = Csc::from(&baseline_matrix(&f, &q, alpha, clamps));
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
    fn lu_pool_four_way_zero_ulp() -> Result<()> {
        four_way(|case, _| {
            let mut pool = LuTemplatePool::new();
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
                assert_eq!(lu.stats().factor_calls, 1);
                assert_eq!(lu.stats().refactor_calls, 0);
                if !BASELINE.get() {
                    assert_eq!(pool.templates.len(), (k + 1).min(4));
                    if k == 5 {
                        assert_eq!(pool.templates.front().unwrap().0.row_idx, [0, 2, 1, 2, 3]);
                    }
                }
                let mut rhs = [0.25, -3., -0., case as f64];
                let mut work = [0.; 4];
                lu.solve(&mut rhs, &mut work);
                bits.extend(rhs.map(f64::to_bits));
                lu.solve_transpose(&mut rhs, &mut work);
                bits.extend(rhs.map(f64::to_bits));
            }
            Ok(bits)
        })
    }

    #[test]
    fn numeric_failure_does_not_poison_a_template() -> Result<()> {
        let mut pool = LuTemplatePool::new();
        let mut f = Matrix::new(1);
        let mut q = Matrix::new(1);
        f.add(0, 0, 1.);
        q.add(0, 0, -1.);
        let first = pool.linearize(&f, &q, 0., &[])?;
        assert!(pool.linearize(&f, &q, 1., &[]).is_err());
        let last = pool.linearize(&f, &q, 0.5, &[])?;
        assert_eq!(pool.templates.len(), 1);
        for (lu, expected) in [(first, 1.0_f64), (last, 2.)] {
            let mut rhs = [1.];
            lu.solve(&mut rhs, &mut [0.]);
            assert_eq!(rhs[0].to_bits(), expected.to_bits());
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
