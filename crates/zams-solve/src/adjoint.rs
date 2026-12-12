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
use std::sync::Arc;
pub use zams_osdi::ParamScope;

mod cell;
mod crossing;
pub use cell::Monodromy;
pub use cell::{
    CellError, CellPath, CellTape, DefectEvaluator, ErrorLedger, Event, GuardId, LedgerWindow,
    Uncertified,
};
pub use crossing::{CrossingDirection, CrossingSpec, TimingSensitivity};

struct Bias {
    t: f64,
    x: Arc<[f64]>,
    f: Matrix,
    q: Matrix,
}

impl Bias {
    fn sample(c: &Circuit, t: f64, x: Arc<[f64]>) -> Result<Self> {
        let (f, q) = c.transient_jacobians(t, &x)?;
        Ok(Self { t, x, f, q })
    }
}
/// Factor the implicit stage Jacobian dF/dx + alpha dQ/dx. The same sparse
/// factors solve forward tangent and transposed adjoint systems. Pass the
/// sampled transient Jacobians for a dynamic stage, or DC clamps on entry.
pub fn step_linearize(flow: &Matrix, charge: &Matrix, alpha: f64, clamps: &[Node]) -> Result<GpLu> {
    let n = flow.dim();
    if charge.dim() != n || !alpha.is_finite() || clamps.iter().any(|r| r.0 >= n) {
        return Err(error("invalid stage linearization"));
    }
    let mut a = Matrix::new(n);
    for i in 0..n {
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
    factor(&a)
}

fn linearize_initial_dc(c: &Circuit, t: f64, x: &[f64]) -> Result<GpLu> {
    let (f, q) = c.jacobians(t, x)?;
    step_linearize(&f, &q, 0., c.dc_clamps())
}

pub(crate) fn factor(a: &Matrix) -> Result<GpLu> {
    let csc = Csc::from(a);
    let pattern = CscPattern {
        n: a.dim(),
        col_ptr: csc.offsets,
        row_idx: csc.row_indices,
    };
    let mut lu = GpLu::analyze(&pattern)?;
    lu.factor(&csc.values)?;
    Ok(lu)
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

/// Reusable factors for linear stage and terminal objectives on the recorded interval.
pub struct AdjointTape {
    circuit: Circuit,
    atol: f64,
    initial_dc: Option<GpLu>,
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
        let initial_dc = sim
            .at_initial_dc()
            .then(|| linearize_initial_dc(&sim.circuit, start.t, &start.x))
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
                tape.push(Bias::sample(&circuit, t, x)?, alpha, history)?;
            }
            tape.steps.push(AdjointStep {
                endpoint: tape.biases.len() - 1,
                h,
                method: step.method,
            });
        }
        Ok(tape)
    }

    fn push(&mut self, bias: Bias, alpha: f64, history: Vec<History>) -> Result<()> {
        self.stages.push(Stage {
            alpha,
            lu: step_linearize(&bias.f, &bias.q, alpha, &[])?,
            history,
        });
        self.biases.push(bias);
        Ok(())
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
    ) -> Vec<f64> {
        let mut work = vec![0.; self.injectable.len()];
        for (k, stage) in self.stages.iter().enumerate().rev() {
            let (parents, tail) = rhs.split_at_mut(k + 1);
            let lambda = &mut tail[0];
            stage.lu.solve_transpose(lambda, &mut work);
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
        rhs.swap_remove(0)
    }

    /// Derivatives of a linear terminal objective on the accepted mesh, in
    /// parameter order. A tape starting at its original DC operating point
    /// includes the DC sensitivity. Other initial states are held fixed.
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
    /// state. Primitive axes use flattened names R, C, L, V.dc, I.dc or D.is,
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
            let output = self
                .samples()
                .zip(objective)
                .flat_map(|((_, x), w)| x.iter().zip(w).map(|(x, w)| x * w))
                .sum();
            Ok((output, parameters))
        })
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
        });
        let dc_weights = self.initial_dc.as_ref().map(|dc| {
            dc.solve_transpose(&mut initial, &mut vec![0.; n]);
            for node in self.circuit.dc_clamps() {
                initial[node.0] = 0.;
            }
            initial.into_iter().map(|l| (-l, 0.)).collect::<Vec<_>>()
        });
        let mut result = vec![DcMismatchDerivative::default(); params.len()];
        crate::linear::parallel(&mut result, workers, 1, |index, value| {
            let first = &self.biases[0];
            let dc = dc_weights.as_ref().map(|w| {
                (
                    first.t,
                    first.x.as_ref(),
                    ANALYSIS_DC | ANALYSIS_STATIC,
                    w.as_slice(),
                )
            });
            let tran = self
                .samples()
                .zip(&weights)
                .map(|((t, x), w)| (t, x, ANALYSIS_TRAN, w.as_slice()));
            *value = self
                .circuit
                .transient_derivative(&params[index], dc.into_iter().chain(tran))?;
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
        });
        let samples = self
            .biases
            .iter()
            .enumerate()
            .zip(current)
            .map(|((i, b), mut values)| {
                let left = self.biases[i.saturating_sub(1)].t;
                let right = self.biases[(i + 1).min(self.biases.len() - 1)].t;
                let area = (right - left) * 0.5;
                for value in &mut values {
                    *value /= area;
                }
                AdjointSample {
                    time: b.t,
                    state: b.x.clone(),
                    lambda: values,
                    area,
                }
            })
            .collect();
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
        let start = self.samples[0].time;
        let end = self.samples.last().unwrap().time;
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
            for sample in &self.samples {
                if sample.time - width * 0.5 < start || sample.time + width * 0.5 > end {
                    continue;
                }
                let value = sample.lambda[node.0];
                if !value.is_finite() {
                    return Err(error("non-finite adjoint sensitivity"));
                }
                if value.abs() > peak.abs() {
                    peak = value;
                    t_inj = sample.time;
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
        Ok(self.samples[begin..]
            .iter()
            .take_while(|s| s.time < center + half)
            .map(|s| (1. - (s.time - center).abs() / half) * s.area / half * s.lambda[node.0])
            .sum())
    }

    /// Rank physically accessible nodes and mesh phases for complete triangular
    /// pulses. Pass netlist terminal nodes to exclude private compact-model rows.
    /// Clamped potentials, branch currents and numerical zeros are discarded.
    pub fn top_candidates(
        &self,
        nodes: &[Node],
        width: f64,
        limit: usize,
    ) -> Result<Vec<Candidate>> {
        if !(width.is_finite() && width > 0.) {
            return Err(error("invalid adjoint pulse width"));
        }
        let start = self.samples[0].time;
        let end = self.samples.last().unwrap().time;
        let mut candidates = Vec::new();
        for sample in &self.samples {
            let t = sample.time;
            if t - width * 0.5 < start || t + width * 0.5 > end {
                continue;
            }
            for &node in nodes {
                if self.injectable.get(node.0) != Some(&true) {
                    continue;
                }
                let signed_lambda = self.triangle_sensitivity(node, t, width)?;
                candidates.push(Candidate {
                    node,
                    t_inj: t,
                    signed_lambda,
                });
            }
        }
        candidates.sort_by(|a, b| b.signed_lambda.abs().total_cmp(&a.signed_lambda.abs()));
        if let Some(first) = candidates.first() {
            let floor = first.signed_lambda.abs() * 1e-12;
            candidates.retain(|c| c.signed_lambda.abs() > floor);
        }
        candidates.truncate(limit);
        Ok(candidates)
    }
}
