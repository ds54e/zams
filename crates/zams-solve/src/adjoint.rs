//! Discrete transient sensitivities on smooth intervals and fixed event paths.
//! Step sizes and source breakpoints are held fixed. Devices
//! must have smooth, memoryless f(t,x), q(t,x) with unlimited bias
//! Jacobians sampled in the corresponding analysis (e.g. MOS1 and quasi-static PSP103).
//! Positive charge flows from ground **into** the selected KCL node.

use crate::linear::{Csc, Matrix};
use crate::sparse_lu::{CscPattern, GpLu, SparseLuBackend};
use crate::DcMismatchDerivative;
use crate::{error, Circuit, Method, Node, Result, Simulator, GAMMA};
pub use crate::{
    DcMismatchParameter as TransientParameter, DcMismatchProjection as TransientMismatch,
};
use std::collections::VecDeque;
use std::sync::Arc;
pub use zams_osdi::ParamScope;

mod cell;
mod crossing;
mod heatmap;
mod screening;
pub use cell::Monodromy;
pub use cell::{
    CellError, CellPath, CellTape, DefectEvaluator, ErrorLedger, Event, GuardId, LedgerWindow,
    Uncertified,
};
pub use crossing::{CrossingDirection, CrossingSpec, TimingSensitivity};
pub use screening::{
    RareEventBoundary, RareEventGradient, RareEventScreen, YieldEstimate, YieldLimit,
};

struct Bias {
    t: f64,
    x: Arc<[f64]>,
    f: Matrix,
    q: Matrix,
}

impl Bias {
    fn sample(c: &Circuit, t: f64, x: Arc<[f64]>) -> Result<Self> {
        if !t.is_finite() || x.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite adjoint bias"));
        }
        let (f, q) = c.transient_jacobians(t, &x)?;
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

// One pool per recording or reverse sweep. Templates never hold a numeric
// factorization. Each returned stage owns its pivots and numeric workspace.
struct LuTemplatePool {
    templates: VecDeque<(CscPattern, GpLu)>,
    stage: StageCsc,
}

impl LuTemplatePool {
    fn new() -> Self {
        Self {
            templates: VecDeque::new(),
            stage: StageCsc::new(),
        }
    }

    fn linearize(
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
    alpha: f64,
    lu: GpLu,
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
    projected: bool,
}

struct StartupFlux {
    slopes: Vec<f64>,
    weights: Vec<(f64, f64)>,
}

/// Reusable factors for linear stage and terminal objectives on the recorded interval.
pub struct AdjointTape {
    circuit: Circuit,
    atol: f64,
    initial_dc: Option<InitialDc>,
    biases: Vec<Bias>,
    stages: Vec<Stage>,
    steps: Vec<AdjointStep>,
    injectable: Vec<bool>,
}

impl AdjointTape {
    /// Advance from the simulator's current time to an exact strobe endpoint.
    /// Each accepted implicit stage is factored once at its converged state.
    /// A switch jump ends the smooth interval and yields an error.
    pub fn record(sim: &mut Simulator, strobe: f64) -> Result<Self> {
        if !sim.circuit.supports_adjoint() {
            return Err(error("device does not support ADJOINT recording"));
        }
        if sim.config.white_noise_seed.is_some() {
            return Err(error("adjoint requires deterministic stages"));
        }
        if sim.config.tral.is_some() || sim.circuit.tral.is_some() {
            return Err(error("adjoint recording does not support TRAL=on"));
        }
        if !strobe.is_finite() || strobe <= sim.time || !sim.circuit.periodic_memoryless() {
            return Err(error(
                "adjoint requires a forward interval and devices without hidden state",
            ));
        }
        let start = Bias::sample(&sim.circuit, sim.time, sim.x.clone())?;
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
        let initial_dc = sim
            .adjoint_dc_bias()
            .map(|x| -> Result<_> {
                Ok(InitialDc {
                    x: x.clone(),
                    projected: !sim.at_initial_dc(),
                    lu: pool.initial_dc(&sim.circuit, start.t, x)?,
                })
            })
            .transpose()?;
        let mut tape = Self {
            initial_dc,
            circuit: sim.circuit.clone(),
            atol: sim.config.atol,
            biases: vec![start],
            stages: vec![],
            steps: vec![],
            injectable,
        };
        while sim.time < strobe {
            let circuit = sim.circuit.clone();
            let previous_h = sim.previous_charge_sample().map(|s| sim.time - s.time);
            let (step, _) = sim.step(strobe)?;
            if !sim.circuit.same_devices(&circuit) {
                return Err(error("switch jump inside adjoint interval"));
            }
            let parent = tape.biases.len() - 1;
            let h = step.end - step.start;
            let middle = (step.method == Method::TrBdf2)
                .then(|| (step.start + GAMMA * h, step.stage.into()));
            for (i, (t, x)) in middle
                .into_iter()
                .chain([(step.end, step.last)])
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
                let bias = Bias::sample(&circuit, t, x)?;
                tape.stages.push(Stage {
                    alpha,
                    lu: pool.linearize(&bias.f, &bias.q, alpha, &[])?,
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

    fn terminal_weights(&self, objective: &[f64]) -> Result<Vec<Vec<f64>>> {
        let n = self.injectable.len();
        if objective.len() != n || !objective.iter().all(|v| v.is_finite()) {
            return Err(error("invalid adjoint terminal objective"));
        }
        let mut rhs = vec![vec![0.; n]; self.biases.len()];
        rhs.last_mut().unwrap().copy_from_slice(objective);
        Ok(rhs)
    }

    fn reverse(
        &self,
        mut rhs: Vec<Vec<f64>>,
        mut visit: impl FnMut(usize, &Stage, &[f64]),
    ) -> Result<Vec<f64>> {
        let mut work = vec![0.; self.injectable.len()];
        for (k, stage) in self.stages.iter().enumerate().rev() {
            let (parents, tail) = rhs.split_at_mut(k + 1);
            let lambda = &mut tail[0];
            stage.lu.solve_transpose(lambda, &mut work);
            if lambda.iter().any(|v| !v.is_finite()) {
                return Err(error(format!("non-finite adjoint at stage {}", k + 1)));
            }
            visit(k + 1, stage, lambda);
            for hist in &stage.history {
                let parent = &self.biases[hist.parent];
                for (i, &l) in lambda.iter().enumerate() {
                    for &(j, v) in parent.q.row(i) {
                        parents[hist.parent][j] += hist.charge * v * l;
                    }
                    if hist.flow != 0. {
                        for &(j, v) in parent.f.row(i) {
                            parents[hist.parent][j] -= hist.flow * v * l;
                        }
                    }
                }
            }
        }
        Ok(rhs.swap_remove(0))
    }

    /// Derivatives of a linear terminal objective on the accepted mesh, in
    /// parameter order. A tape starting at its original DC operating point
    /// includes the DC sensitivity. An inductive startup projection retains
    /// this sensitivity and includes the explicit flux derivative at the
    /// outgoing current slope.
    /// Other initial states are held fixed.
    /// One reverse sweep is shared by all parameters. Each worker contracts
    /// local residual differences in chronological order using no new factors.
    pub fn param_gradient(
        &self,
        objective: &[f64],
        params: &[ParamSpec],
        workers: usize,
    ) -> Result<Vec<f64>> {
        let params: Vec<_> = params.iter().map(ScopedParam::from).collect();
        self.param_gradient_scoped(objective, &params, workers)
    }

    /// As in [`Self::param_gradient`], with per-device model or instance scope.
    pub fn param_gradient_scoped(
        &self,
        objective: &[f64],
        params: &[ScopedParam],
        workers: usize,
    ) -> Result<Vec<f64>> {
        let params: Vec<_> = params
            .iter()
            .cloned()
            .map(TransientParameter::Osdi)
            .collect();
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
        self.derivatives(objective.to_vec(), params, workers)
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
    fn startup_flux(&self, initial: &[f64]) -> Result<StartupFlux> {
        let n = initial.len();
        let first = &self.biases[0];
        let branches: Vec<_> = self.circuit.inductor_branches().map(|b| b.0).collect();
        let mut local = vec![usize::MAX; n];
        for (k, &i) in branches.iter().enumerate() {
            local[i] = k;
        }
        let mut inductance = Matrix::new(branches.len());
        let mut voltage = Vec::with_capacity(branches.len());
        for (k, &i) in branches.iter().enumerate() {
            for &(j, q) in first.q.row(i) {
                if local[j] != usize::MAX {
                    inductance.add(k, local[j], -q);
                }
            }
            voltage.push(first.f.row(i).iter().map(|&(j, g)| g * first.x[j]).sum());
        }
        let (rates, _) =
            crate::linear::solve(&inductance, &voltage, &crate::linear::Backend::Auto)?;
        // A flux perturbation drives the outgoing DAE, with currents
        // fixed by charge continuity and their slopes by differentiated
        // KCL. Transpose the coupled equations for state and slope:
        //   F dx + Q dx' = -dQ i',   Q_d dx = 0,   F_a dx' = 0.
        // The DC transpose alone would split the weights according to
        // resistance even when the slope split is purely inductive.
        let (projection, differential) = self.circuit.jump_linearization(first.t, &first.x)?;
        let mut equations = vec![(std::collections::BTreeMap::new(), 0., 0.); 2 * n];
        let mut next = n;
        let start = 2 * n - branches.len();
        for i in 0..n {
            equations[i].1 = initial[i];
            // Eliminate redundant KCL and projection multipliers first
            // so free gauges cannot obscure the unique KVL weights.
            let column = if local[i] == usize::MAX {
                next += 1;
                next - 1
            } else {
                start + local[i]
            };
            for &(j, g) in first.f.row(i) {
                equations[j].0.insert(column, g);
            }
            for &(j, q) in first.q.row(i) {
                equations[n + j].0.insert(column, q);
            }
            let offset = if differential.binary_search(&i).is_ok() {
                0
            } else {
                n
            };
            for &(j, v) in projection.row(i) {
                equations[offset + j].0.insert(i, v);
            }
        }
        let lambda = crate::linear::constrained_solution(equations, 2 * n, start..2 * n, true)
            .map_err(|e| error(format!("inductive startup adjoint: {e}")))?;
        let mut slopes = vec![0.; n];
        let mut weights = vec![(0., 0.); n];
        for ((i, rate), l) in branches.into_iter().zip(rates).zip(lambda) {
            slopes[i] = rate;
            weights[i].1 = -l;
        }
        Ok(StartupFlux { slopes, weights })
    }

    fn derivatives(
        &self,
        objective: Vec<Vec<f64>>,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<Vec<DcMismatchDerivative>> {
        use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};
        if workers == 0 {
            return Err(error("parameter gradient needs at least one worker"));
        }
        let n = self.injectable.len();
        let mut weights = vec![vec![(0., 0.); n]; self.biases.len()];
        let mut initial = self.reverse(objective, |k, stage, lambda| {
            for (i, &l) in lambda.iter().enumerate() {
                weights[k][i].0 -= l;
                weights[k][i].1 -= stage.alpha * l;
                for h in &stage.history {
                    weights[h.parent][i].0 -= h.flow * l;
                    weights[h.parent][i].1 += h.charge * l;
                }
            }
        })?;
        let inductive = |p: &TransientParameter| matches!(p, TransientParameter::Primitive(name) if self.circuit.inductive_parameter(name));
        let startup = self
            .initial_dc
            .as_ref()
            .filter(|dc| dc.projected)
            .filter(|_| params.iter().any(inductive))
            .map(|_| self.startup_flux(&initial))
            .transpose()?;
        let dc_weights = self.initial_dc.as_ref().map(|dc| {
            // A forced inductor current adds L di/dt to the feed voltage.
            // The offset can be nonzero even when the feed still tracks its
            // DC bias one-for-one. Pass the full initial adjoint through DC.
            dc.lu.solve_transpose(&mut initial, &mut vec![0.; n]);
            for node in self.circuit.dc_clamps() {
                initial[node.0] = 0.;
            }
            (
                dc.x.as_ref(),
                initial.into_iter().map(|l| (-l, 0.)).collect::<Vec<_>>(),
            )
        });
        let mut result = vec![DcMismatchDerivative::default(); params.len()];
        crate::linear::parallel(&mut result, workers, 1, |index, value| {
            let first = &self.biases[0];
            let dc = dc_weights
                .as_ref()
                .map(|&(x, ref w)| (first.t, x, ANALYSIS_DC | ANALYSIS_STATIC, w.as_slice()));
            let flux = startup
                .as_ref()
                .filter(|_| inductive(&params[index]))
                .map(|s| {
                    (
                        first.t,
                        s.slopes.as_slice(),
                        ANALYSIS_TRAN,
                        s.weights.as_slice(),
                    )
                });
            let tran = self
                .samples()
                .zip(&weights)
                .map(|((t, x), w)| (t, x, ANALYSIS_TRAN, w.as_slice()));
            *value = self
                .circuit
                .transient_derivative(&params[index], dc.into_iter().chain(flux).chain(tran))?;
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
}
