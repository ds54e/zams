//! Continuous box-constrained design optimization. The initial design and
//! every exploratory or line-search trial are evaluated exactly once. Only
//! the acquisition function uses a surrogate. Coordinates and reported
//! derivatives are in the caller's units, including for the stopping test.
//!
//! Use [OptimizeTarget::Minimize] with [Objective::checkpointed] for a scalar
//! transient, applying the objective and parameter chain rules in the callback.
//! [OptimizeTarget::SixSigmaBeta] maximizes the nearest FORM distance. As in
//! [danskin_mpp], finite starts do not certify discovery of all failure modes.

use crate::adjoint::danskin_mpp::{
    self, Culprit, LimitState, MppConfig, MppMode, MppRegime, MppReport,
};
use crate::adjoint::{normal_tail, TransientObjective, TransientParameter};
use crate::checkpoint_sens::checkpointed_objective_sensitivity;
use crate::linear::{all_finite, amg_pcg::Cholesky, parallel_indexed_jobs, Matrix};
use crate::{error, CheckpointSchedule, Result, Simulator};
use std::sync::atomic::{AtomicUsize, Ordering};

#[derive(Debug, Clone)]
pub struct Objective {
    pub value: f64,
    /// In design order, before box scaling.
    pub gradient: Vec<f64>,
}

impl Objective {
    /// One transient, checkpoint replay and one reverse sweep for all
    /// physical axes. The accepted time grid is held fixed.
    pub fn checkpointed(
        sim: &mut Simulator,
        stop: f64,
        objective: TransientObjective,
        params: &[TransientParameter],
        schedule: CheckpointSchedule,
    ) -> Result<Self> {
        let tape = checkpointed_objective_sensitivity(sim, stop, objective, params, schedule)?;
        Ok(Self::from_tape(&tape))
    }

    fn from_tape(tape: &crate::CheckpointSensitivity) -> Self {
        Self {
            value: tape.value(),
            gradient: tape.gradients.iter().map(|g| g.derivative).collect(),
        }
    }
}

pub type DesignObjective<'a> = dyn FnMut(&[f64]) -> Result<Objective> + 'a;
pub type Margin<'a> = dyn Fn(&[f64], &[f64]) -> Result<LimitState> + Sync + 'a;
pub type Margins<'a> = dyn Fn(&[f64], &[f64]) -> Result<Vec<LimitState>> + Sync + 'a;

pub enum OptimizeTarget<'a> {
    Minimize(&'a mut DesignObjective<'a>),
    /// The callback takes independent normal draws followed by the design.
    /// The start must be nominally safe. Later designs failing that check
    /// are rejected. Singular Breitung curvature still aborts the search.
    /// Competing modes retain the MFIS recommendation.
    SixSigmaBeta {
        dimension: usize,
        config: &'a MppConfig,
        limit_state: &'a Margin<'a>,
    },
    /// Maximize the minimum beta over limits returned in a fixed order.
    /// Share axis probes and, through six draws, all signed corners.
    /// Violated probes bound each limit's distance even in cutoff.
    /// Above six draws an unresolved flat limit is an error.
    SixSigmaLimits {
        dimension: usize,
        config: &'a MppConfig,
        limit_states: &'a Margins<'a>,
    },
}

#[derive(Clone, Debug)]
pub struct GradEnhancedDbo {
    /// Additional Halton points after the supplied initial design.
    pub initial_points: usize,
    /// Maximum number of exact evaluations selected by expected improvement.
    pub ei_points: usize,
    pub candidates_per_point: usize,
    /// RBF length in fractions of a box width.
    pub length_scale: f64,
    /// Parallel candidate scoring. Ties are resolved in Halton order.
    pub workers: usize,
}

impl Default for GradEnhancedDbo {
    fn default() -> Self {
        Self {
            initial_points: 3,
            ei_points: 5,
            candidates_per_point: 256,
            length_scale: 0.5,
            workers: 1,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ActiveSetSqp {
    pub tolerance: f64,
    pub max_iterations: usize,
    /// Maximum displacement on each axis as a fraction of its range.
    pub trust_radius: f64,
}

impl Default for ActiveSetSqp {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            max_iterations: 100,
            trust_radius: 0.25,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct DesignOptimizer {
    pub global: GradEnhancedDbo,
    pub local: ActiveSetSqp,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Stage {
    Initial,
    Halton,
    ExpectedImprovement {
        ei: f64,
    },
    Sqp {
        iteration: usize,
        step_length: f64,
        accepted: bool,
    },
}

#[derive(Clone, Debug)]
pub struct Trial {
    pub stage: Stage,
    pub design: Vec<f64>,
    /// Original objective, or positive beta in yield mode.
    pub objective: f64,
    /// Original derivative or a box-aware Clarke combination for a tie.
    pub gradient: Vec<f64>,
    /// Infinity norm of the unit projected gradient step in design units.
    pub kkt_residual: f64,
    /// One scalar callback, or all limit-state probes including curvature.
    pub circuit_evaluations: usize,
    pub mpp: Option<MppReport>,
}

#[derive(Clone, Debug)]
pub struct OptimizationReport {
    pub best: Trial,
    /// False if local refinement stalled or failed to certify stationarity.
    pub converged: bool,
    /// Attempted designs, including backtracks and infeasible nominal MPP probes.
    pub evaluations: usize,
    /// Includes all probes of designs rejected before beta could be computed.
    pub circuit_evaluations: usize,
    pub trace: Vec<Trial>,
    /// Decreasing |p_i * derivative_i|, taking the worst active MPP per axis.
    pub culprits: Vec<Culprit>,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(x, y)| x * y).sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0., |r, &v| r.hypot(v))
}

fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| a - b).collect()
}

fn limits(p: &[f64], bounds: &[[f64; 2]]) -> Vec<[f64; 2]> {
    p.iter()
        .zip(bounds)
        .map(|(x, [l, u])| [l - x, u - x])
        .collect()
}

impl Trial {
    // All internal models minimize. Keep the report in the original sign.
    fn sign(&self) -> f64 {
        if self.mpp.is_some() {
            -1.
        } else {
            1.
        }
    }

    fn cost(&self) -> f64 {
        self.sign() * self.objective
    }

    fn bundle(&self) -> Option<&[MppMode]> {
        self.mpp
            .as_ref()
            .filter(|r| r.regime == MppRegime::MultiMppSubgradient)
            .map(|r| r.subgradient_bundle.as_slice())
    }
}

fn best(trace: &[Trial]) -> &Trial {
    trace
        .iter()
        .min_by(|a, b| {
            a.cost()
                .total_cmp(&b.cost())
                .then_with(|| a.kkt_residual.total_cmp(&b.kkt_residual))
        })
        .unwrap()
}

struct Search<'a, 'b> {
    target: OptimizeTarget<'a>,
    bounds: &'b [[f64; 2]],
    trace: Vec<Trial>,
    rejected_designs: usize,
    rejected_probes: usize,
    budget: usize,
    stalled: bool,
}

impl<'a, 'b> Search<'a, 'b> {
    fn new(target: OptimizeTarget<'a>, bounds: &'b [[f64; 2]], budget: usize) -> Self {
        Self {
            target,
            bounds,
            trace: Vec::new(),
            rejected_designs: 0,
            rejected_probes: 0,
            budget,
            stalled: false,
        }
    }

    fn evaluations(&self) -> usize {
        self.trace.len() + self.rejected_designs
    }

    // Record a completed objective before any model update can fail.
    // A rejected nominal probe has no beta or gradient to put in the GP.
    fn evaluate(&mut self, design: Vec<f64>, stage: Stage) -> Result<Option<&mut Trial>> {
        // Charge a design once, before its scalar callback or inner MPP search.
        // Rejected nominal probes consume a slot even though they have no beta.
        if self.evaluations() >= self.budget {
            self.stalled = true;
            return Ok(None);
        }
        let box_step = limits(&design, self.bounds);
        let (objective, gradient, mpp, circuit_evaluations) = match &mut self.target {
            OptimizeTarget::Minimize(evaluate) => {
                let f = evaluate(&design)?;
                (f.value, f.gradient, None, 1)
            }
            target => {
                let single;
                let (dimension, config, states): (_, _, &Margins<'_>) = match target {
                    OptimizeTarget::SixSigmaBeta {
                        dimension,
                        config,
                        limit_state,
                    } => {
                        single = |u: &[f64], p: &[f64]| Ok(vec![limit_state(u, p)?]);
                        (*dimension, *config, &single)
                    }
                    OptimizeTarget::SixSigmaLimits {
                        dimension,
                        config,
                        limit_states,
                    } => (*dimension, *config, *limit_states),
                    OptimizeTarget::Minimize(_) => unreachable!(),
                };
                let calls = AtomicUsize::new(0);
                let report = danskin_mpp::evaluate_limits(&design, dimension, config, |u, p| {
                    // Count a failed outer corner as well as its inward retry.
                    calls.fetch_add(1, Ordering::Relaxed);
                    states(u, p)
                });
                let calls = calls.into_inner();
                // A failed nominal check or a trial with no measured
                // boundary supplies no beta for the GP or SQP derivative.
                // Keep the last measured design and charge every probe.
                let report = match report {
                    Err(e)
                        if stage != Stage::Initial
                            && ((calls == 1
                                && e == error(
                                    "MPP search requires a strictly safe nominal design",
                                ))
                                || e == error(danskin_mpp::NO_MPP_BOUNDARY)) =>
                    {
                        self.rejected_designs += 1;
                        self.rejected_probes += calls;
                        return Ok(None);
                    }
                    result => result?,
                };
                let gradient = match report.regime {
                    MppRegime::Smooth => report
                        .grad_beta_wrt_p
                        .clone()
                        .ok_or_else(|| error("missing Danskin gradient"))?,
                    MppRegime::MultiMppSubgradient => {
                        // Nearby modes constrain the step, but only tied modes
                        // can certify stationarity. Allow MPP solve roundoff.
                        let modes = &report.subgradient_bundle;
                        let tied =
                            modes.partition_point(|m| m.beta - report.beta <= config.tolerance);
                        clarke_gradient(&modes[..tied], &vec![1.; design.len()], &box_step)
                            .unwrap_or_else(|_| {
                                // The closest mode is still a valid generator,
                                // but its projection cannot certify the tie.
                                self.stalled = true;
                                modes[0].grad_beta_wrt_p.clone()
                            })
                    }
                    MppRegime::SingularCurvatureFallback { min_factor } => {
                        // No design gradient is available, so the caller won't
                        // receive the report's sampling recommendation.
                        return Err(error(format!(
                            "singular Breitung factor {min_factor}. Check yield with importance sampling."
                        )));
                    }
                };
                (report.beta, gradient, Some(report), calls)
            }
        };
        if !objective.is_finite() || gradient.len() != design.len() || !all_finite(&gradient) {
            return Err(error("invalid objective or design gradient"));
        }
        let sign = if mpp.is_some() { -1. } else { 1. };
        // Project the displacement to avoid subtracting nearly equal large designs.
        let kkt_residual = gradient
            .iter()
            .zip(&box_step)
            .map(|(g, [l, u])| (-sign * g).clamp(*l, *u).abs())
            .fold(0., f64::max);
        self.trace.push(Trial {
            stage,
            design,
            objective,
            gradient,
            kkt_residual,
            circuit_evaluations,
            mpp,
        });
        Ok(self.trace.last_mut())
    }
}

impl DesignOptimizer {
    /// Start at a feasible point. Set both global point counts to zero for
    /// local refinement alone. Invalid oracle data fails the run. Numerical
    /// model failures preserve the exact evaluations already in the trace.
    pub fn optimize(
        &self,
        initial: &[f64],
        bounds: &[[f64; 2]],
        target: OptimizeTarget<'_>,
    ) -> Result<OptimizationReport> {
        self.optimize_with_budget(initial, bounds, target, usize::MAX)
    }

    /// Limit design attempts across exploration and local line searches.
    /// Return the best exact observation if the budget interrupts refinement.
    pub fn optimize_with_budget(
        &self,
        initial: &[f64],
        bounds: &[[f64; 2]],
        target: OptimizeTarget<'_>,
        budget: usize,
    ) -> Result<OptimizationReport> {
        let global = &self.global;
        let local = &self.local;
        if budget == 0
            || initial.is_empty()
            || initial.len() != bounds.len()
            || !initial
                .iter()
                .zip(bounds)
                .all(|(&x, &[l, u])| l < u && (u - l).is_finite() && (l..=u).contains(&x))
            || global.workers == 0
            || global.ei_points > 0 && global.candidates_per_point == 0
            || !(global.length_scale > 0. && global.length_scale.is_finite())
            || !(local.tolerance > 0. && local.tolerance.is_finite())
            || !(local.trust_radius > 0. && local.trust_radius <= 1.)
        {
            return Err(error(
                "invalid design bounds, starting point or optimizer settings",
            ));
        }

        let mut search = Search::new(target, bounds, budget);
        search.evaluate(initial.to_vec(), Stage::Initial)?;
        global.explore(&mut search)?;
        local.polish(&mut search)?;
        let evaluations = search.evaluations();
        let trace = search.trace;
        let best = best(&trace).clone();
        let culprits = if let Some(report) = &best.mpp {
            report.culprits.clone()
        } else {
            let mut ranking = Vec::new();
            for (parameter_index, (p, g)) in best.design.iter().zip(&best.gradient).enumerate() {
                let score = (p * g).abs();
                if !score.is_finite() {
                    return Err(error("non-finite design culprit score"));
                }
                ranking.push(Culprit {
                    parameter_index,
                    score,
                });
            }
            ranking.sort_by(|a, b| {
                b.score
                    .total_cmp(&a.score)
                    .then_with(|| a.parameter_index.cmp(&b.parameter_index))
            });
            ranking
        };
        Ok(OptimizationReport {
            converged: !search.stalled && best.kkt_residual <= local.tolerance,
            best,
            evaluations,
            circuit_evaluations: search.rejected_probes
                + trace.iter().map(|t| t.circuit_evaluations).sum::<usize>(),
            trace,
            culprits,
        })
    }
}

// RBF in length-scale coordinates. Row/column zero denotes a value,
// 1..=d the corresponding partial with respect to the first/second site.
struct Rbf {
    delta: Vec<f64>,
    k: f64,
}

impl Rbf {
    fn new(x: &[f64], y: &[f64], bounds: &[[f64; 2]], length: f64) -> Self {
        let delta: Vec<_> = x
            .iter()
            .zip(y)
            .zip(bounds)
            .map(|((x, y), [l, u])| ((x - y) / (u - l)) / length)
            .collect();
        Self {
            k: (-0.5 * dot(&delta, &delta)).exp(),
            delta,
        }
    }

    fn covariance(&self, i: usize, j: usize) -> f64 {
        let r = &self.delta;
        self.k
            * match (i, j) {
                (0, 0) => 1.,
                (0, j) => r[j - 1],
                (i, 0) => -r[i - 1],
                (i, j) => f64::from(i == j) - r[i - 1] * r[j - 1],
            }
    }
}

struct HermiteGp<'a> {
    sites: &'a [Trial],
    bounds: &'a [[f64; 2]],
    length: f64,
    scale: f64,
    factor: Cholesky,
    weights: Vec<f64>,
}

impl<'a> HermiteGp<'a> {
    fn fit(sites: &'a [Trial], bounds: &'a [[f64; 2]], length: f64) -> Result<Self> {
        // Center the prior at the best observed cost. A Clarke bundle has
        // no unique derivative, so condition on its value alone.
        let incumbent = best(sites).cost();
        let mut offsets = vec![0];
        let mut y = Vec::new();
        for t in sites {
            y.push(t.cost() - incumbent);
            if t.bundle().is_none() {
                y.extend(
                    t.gradient
                        .iter()
                        .zip(bounds)
                        .map(|(g, [l, u])| t.sign() * g * (u - l) * length),
                );
            }
            offsets.push(y.len());
        }
        if !all_finite(&y) {
            return Err(error("non-finite scaled GP observations"));
        }
        let scale = y
            .iter()
            .map(|t| t.abs())
            .fold(0., f64::max)
            .max(f64::MIN_POSITIVE);
        for v in &mut y {
            *v /= scale;
        }
        let mut gram = Matrix::new(y.len());
        for (i, x) in sites.iter().enumerate() {
            for (j, z) in sites[..=i].iter().enumerate() {
                let kernel = Rbf::new(&x.design, &z.design, bounds, length);
                for a in offsets[i]..offsets[i + 1] {
                    for b in offsets[j]..offsets[j + 1].min(a + 1) {
                        gram.add(a, b, kernel.covariance(a - offsets[i], b - offsets[j]));
                    }
                }
            }
        }
        // All observations have unit prior variance in these coordinates.
        for jitter in [1e-12, 1e-10, 1e-8, 1e-6] {
            for i in 0..y.len() {
                gram.add(i, i, jitter);
            }
            if let Ok(factor) = Cholesky::factor(&gram) {
                let mut weights = vec![0.; y.len()];
                factor.solve(&y, &mut weights);
                if all_finite(&weights) {
                    return Ok(Self {
                        sites,
                        bounds,
                        length,
                        scale,
                        factor,
                        weights,
                    });
                }
            }
        }
        Err(error("Hermite GP Cholesky failed"))
    }

    // Posterior cost relative to the incumbent and latent standard deviation.
    fn predict(&self, p: &[f64]) -> Result<(f64, f64)> {
        let mut k = Vec::with_capacity(self.weights.len());
        for t in self.sites {
            let kernel = Rbf::new(p, &t.design, self.bounds, self.length);
            k.push(kernel.k);
            if t.bundle().is_none() {
                k.extend((1..=p.len()).map(|j| kernel.covariance(0, j)));
            }
        }
        let mut inverse_k = vec![0.; k.len()];
        self.factor.solve(&k, &mut inverse_k);
        let mean = dot(&k, &self.weights) * self.scale;
        let variance = 1. - dot(&k, &inverse_k);
        if !mean.is_finite() || !variance.is_finite() || variance < 0. {
            return Err(error("invalid GP posterior"));
        }
        Ok((mean, variance.sqrt() * self.scale))
    }

    fn expected_improvement(&self, p: &[f64]) -> Result<f64> {
        let (mean, sigma) = self.predict(p)?;
        if sigma == 0. {
            return Ok((-mean).max(0.));
        }
        let z = -mean / sigma;
        let cdf = if z < 0. {
            normal_tail(-z)
        } else {
            1. - normal_tail(z)
        };
        let pdf = (-0.5 * z * z).exp() / (2. * std::f64::consts::PI).sqrt();
        let ei = sigma * pdf - mean * cdf;
        if !ei.is_finite() {
            return Err(error("non-finite expected improvement"));
        }
        Ok(ei.max(0.))
    }

    // Discard the whole pool on a bad posterior. A partial set of scores
    // could make the selection depend on which worker finished first.
    fn select(&self, pool: &[Vec<f64>], workers: usize) -> Option<(usize, f64)> {
        let mut scores = vec![0.; pool.len()];
        parallel_indexed_jobs(scores.iter_mut(), workers, |i, score| {
            *score = self.expected_improvement(&pool[i])?;
            Ok(())
        })
        .ok()?;
        scores
            .into_iter()
            .enumerate()
            .min_by(|a, b| b.1.total_cmp(&a.1))
    }
}

fn halton(mut index: usize, base: usize) -> f64 {
    let mut point = 0.;
    let mut weight = 1.;
    while index != 0 {
        weight /= base as f64;
        point += weight * (index % base) as f64;
        index /= base;
    }
    point
}

impl GradEnhancedDbo {
    fn explore(&self, search: &mut Search<'_, '_>) -> Result<()> {
        let bounds = search.bounds;
        let mut primes = Vec::new();
        for n in 2_usize.. {
            if primes.iter().all(|&q| !n.is_multiple_of(q)) {
                primes.push(n);
                if primes.len() == bounds.len() {
                    break;
                }
            }
        }
        let mut sequence = (1..).map(|k| {
            bounds
                .iter()
                .zip(&primes)
                .map(|(&[l, u], &base)| (l + (u - l) * halton(k, base)).clamp(l, u))
                .collect::<Vec<_>>()
        });
        for p in sequence.by_ref().take(self.initial_points) {
            if search.stalled {
                return Ok(());
            }
            if !search.trace.iter().any(|t| t.design == p) {
                search.evaluate(p, Stage::Halton)?;
            }
        }
        for _ in 0..self.ei_points {
            if search.stalled {
                break;
            }
            let Ok(gp) = HermiteGp::fit(&search.trace, bounds, self.length_scale) else {
                // Without another observation every refit would be identical.
                break;
            };
            let pool: Vec<_> = sequence
                .by_ref()
                .take(self.candidates_per_point)
                .filter(|p| !search.trace.iter().any(|t| t.design == *p))
                .collect();
            let Some((i, ei)) = gp.select(&pool, self.workers) else {
                continue;
            };
            search.evaluate(pool[i].clone(), Stage::ExpectedImprovement { ei })?;
        }
        Ok(())
    }
}

// As in dbeta's epigraph QP, maximize the worst linearized beta gain
// minus |s|²/2. For simplex weights w the primal step is the box projection
// of v = sum(w_i g_i). Transfer mass between two modes by exact dual line
// search. At a tie this selects a Clarke representative compatible with
// the active box faces, even when a plain average is not stationary.
fn clarke_gradient(modes: &[MppMode], scale: &[f64], limits: &[[f64; 2]]) -> Result<Vec<f64>> {
    let gradients: Vec<Vec<_>> = modes
        .iter()
        .map(|m| {
            m.grad_beta_wrt_p
                .iter()
                .zip(scale)
                .map(|(g, w)| g * w)
                .collect()
        })
        .collect();
    if gradients.is_empty() || !gradients.iter().all(|g| all_finite(g)) {
        return Err(error("invalid MPP gradient bundle"));
    }
    let mut weights = vec![0.; modes.len()];
    weights[0] = 1.;
    let mut v = gradients[0].clone();
    for _ in 0..512 {
        let step: Vec<_> = v
            .iter()
            .zip(limits)
            .map(|(x, [l, u])| x.clamp(*l, *u))
            .collect();
        let gains: Vec<_> = modes
            .iter()
            .zip(&gradients)
            .map(|(m, g)| (m.beta - modes[0].beta) + dot(g, &step))
            .collect();
        if !all_finite(&gains) {
            return Err(error("non-finite MPP model gain"));
        }
        let enter = (0..modes.len())
            .min_by(|&i, &j| gains[i].total_cmp(&gains[j]))
            .unwrap();
        let leave = (0..modes.len())
            .filter(|&i| weights[i] > 0.)
            .max_by(|&i, &j| gains[i].total_cmp(&gains[j]))
            .unwrap();
        if gains[leave] - gains[enter] <= 1e-13 * (1. + gains[enter].abs()) {
            return Ok(v);
        }
        let d = difference(&gradients[enter], &gradients[leave]);
        let derivative = |t: f64| {
            (modes[enter].beta - modes[leave].beta)
                + v.iter()
                    .zip(&d)
                    .zip(limits)
                    .map(|((v, d), [l, u])| d * (v + t * d).clamp(*l, *u))
                    .sum::<f64>()
        };
        let (mut lo, mut hi) = (0., weights[leave]);
        if derivative(hi) > 0. {
            for _ in 0..60 {
                let t = f64::midpoint(lo, hi);
                if derivative(t) > 0. {
                    hi = t;
                } else {
                    lo = t;
                }
            }
        }
        weights[leave] -= hi;
        weights[enter] += hi;
        for (x, dx) in v.iter_mut().zip(d) {
            *x = hi.mul_add(dx, *x);
        }
    }
    Err(error("Clarke bundle QP did not converge"))
}

fn identity(n: usize) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.; n]; n];
    for (i, row) in h.iter_mut().enumerate() {
        row[i] = 1.;
    }
    h
}

struct QpStep {
    step: Vec<f64>,
    converged: bool,
}

// Minimize g.s + s' H s / 2. Solve the free-face equations, advancing only
// to the first blocking bound. Every iterate is feasible, even at the cap.
fn box_qp(h: &[Vec<f64>], g: &[f64], limits: &[[f64; 2]], max_iterations: usize) -> Result<QpStep> {
    let n = g.len();
    let mut step = vec![0.; n];
    let mut active: Vec<_> = limits
        .iter()
        .zip(g)
        .map(|([l, u], g)| (*l == 0. && *g >= 0.) || (*u == 0. && *g <= 0.))
        .collect();
    let mut released = None;
    let eps = (n + 1) as f64 * f64::EPSILON;
    for _ in 0..max_iterations {
        let just_released = released.take();
        let free: Vec<_> = (0..n).filter(|&i| !active[i]).collect();
        if !free.is_empty() {
            let mut reduced = Matrix::new(free.len());
            let mut rhs = Vec::with_capacity(free.len());
            for (a, &i) in free.iter().enumerate() {
                for (b, &j) in free[..=a].iter().enumerate() {
                    reduced.add(a, b, h[i][j]);
                }
                rhs.push(
                    -g[i]
                        - (0..n)
                            .filter(|&j| active[j])
                            .map(|j| h[i][j] * step[j])
                            .sum::<f64>(),
                );
            }
            let mut solution = vec![0.; free.len()];
            Cholesky::factor(&reduced)
                .map_err(|_| error("SQP Hessian lost positive definiteness"))?
                .solve(&rhs, &mut solution);
            if !all_finite(&solution) {
                return Err(error("non-finite SQP direction"));
            }
            let mut fraction = 1.;
            let mut blocker = None;
            for (&i, &x) in free.iter().zip(&solution) {
                let [l, u] = limits[i];
                let bound = x.clamp(l, u);
                if x != bound {
                    let t = (bound - step[i]) / (x - step[i]);
                    // A rounded free solve can point back through the face
                    // we just left. Project it below without cycling at t=0.
                    if t == 0. && just_released == Some(i) {
                        continue;
                    }
                    if t <= fraction {
                        fraction = t;
                        blocker = Some((i, bound));
                    }
                }
            }
            for (&i, x) in free.iter().zip(solution) {
                let [l, u] = limits[i];
                step[i] = (step[i] + fraction * (x - step[i])).clamp(l, u);
            }
            if let Some((i, bound)) = blocker {
                step[i] = bound;
                active[i] = true;
                continue;
            }
        }
        // Account for cancellation in g_i + H_i.s at weakly active bounds.
        let step_norm = norm(&step);
        let mut largest = 0.;
        for i in 0..n {
            if active[i] {
                let multiplier = g[i] + dot(&h[i], &step);
                let violation = if step[i] == limits[i][0] {
                    -multiplier
                } else {
                    multiplier
                };
                if violation > largest && violation > eps * (g[i].abs() + norm(&h[i]) * step_norm) {
                    largest = violation;
                    released = Some(i);
                }
            }
        }
        let Some(i) = released else {
            return Ok(QpStep {
                step,
                converged: true,
            });
        };
        active[i] = false;
    }
    Ok(QpStep {
        step,
        converged: false,
    })
}

// Powell damping enforces s'y >= 0.2 s'Hs even across negative curvature.
fn damped_bfgs(h: &mut [Vec<f64>], s: &[f64], mut y: Vec<f64>) -> Result<()> {
    let hs: Vec<_> = h.iter().map(|row| dot(row, s)).collect();
    let shs = dot(s, &hs);
    let sy = dot(s, &y);
    if !(shs > 0. && shs.is_finite() && sy.is_finite()) {
        return Err(error("invalid SQP curvature"));
    }
    if sy < 0.2 * shs {
        let theta = 0.8 * shs / (shs - sy);
        for (v, b) in y.iter_mut().zip(&hs) {
            *v = theta * *v + (1. - theta) * b;
        }
    }
    let sy = dot(s, &y);
    if !(sy > 0. && sy.is_finite()) {
        return Err(error("invalid damped SQP curvature"));
    }
    for i in 0..h.len() {
        for j in 0..=i {
            h[i][j] += y[i] * y[j] / sy - hs[i] * hs[j] / shs;
            h[j][i] = h[i][j];
        }
        if !all_finite(&h[i]) {
            return Err(error("non-finite damped BFGS update"));
        }
    }
    Ok(())
}

// Use the realized displacement, including rounding at the bounds. At a
// mode switch test decrease against the entire linearized epigraph.
fn armijo(
    current: &Trial,
    step: &[f64],
    iteration: usize,
    search: &mut Search<'_, '_>,
) -> Result<Option<Trial>> {
    let mut alpha = 1.;
    for _ in 0..32 {
        if search.stalled {
            break;
        }
        let p: Vec<_> = current
            .design
            .iter()
            .zip(step)
            .zip(search.bounds)
            .map(|((x, d), [l, u])| (x + alpha * d * (u - l)).clamp(*l, *u))
            .collect();
        let delta = difference(&p, &current.design);
        let slope = if let Some(modes) = current.bundle() {
            modes
                .iter()
                .map(|m| (current.objective - m.beta) - dot(&m.grad_beta_wrt_p, &delta))
                .fold(f64::NEG_INFINITY, f64::max)
        } else {
            current.sign() * dot(&current.gradient, &delta)
        };
        if !slope.is_finite() {
            search.stalled = true;
            break;
        }
        if slope >= 0. {
            break;
        }
        let stage = |accepted| Stage::Sqp {
            iteration,
            step_length: alpha,
            accepted,
        };
        let Some(next) = search.evaluate(p, stage(false))? else {
            alpha *= 0.5;
            continue;
        };
        let change = next.cost() - current.cost();
        if change <= 1e-4 * slope {
            next.stage = stage(true);
            return Ok(Some(next.clone()));
        }
        // When the directional derivative changes sign, intersect the two
        // tangents to estimate where a response penalty became active.
        // This bisects a quadratic and avoids repeatedly crossing a steep
        // penalty. Keep the usual Armijo test and bound the contraction.
        let end_slope = dot(&next.gradient, &delta);
        let fraction = (end_slope - change) / (end_slope - slope);
        alpha *= if next.mpp.is_none() && end_slope > 0. && (0.0..1.).contains(&fraction) {
            fraction.clamp(0.01, 0.75)
        } else {
            0.5
        };
    }
    Ok(None)
}

impl ActiveSetSqp {
    fn polish(&self, search: &mut Search<'_, '_>) -> Result<()> {
        let bounds = search.bounds;
        let widths: Vec<_> = bounds.iter().map(|[l, u]| u - l).collect();
        let scaled = |t: &Trial| -> Vec<f64> {
            t.gradient
                .iter()
                .zip(&widths)
                .map(|(g, w)| t.sign() * g * w)
                .collect()
        };
        let mut current = best(&search.trace).clone();
        let mut h = identity(bounds.len());
        for iteration in 1..=self.max_iterations {
            if search.stalled || current.kkt_residual <= self.tolerance {
                break;
            }
            let mut trust = limits(&current.design, bounds);
            for ([l, u], w) in trust.iter_mut().zip(&widths) {
                *l = (*l / w).max(-self.trust_radius);
                *u = (*u / w).min(self.trust_radius);
            }
            let gradient = scaled(&current);
            if !all_finite(&gradient) {
                search.stalled = true;
                break;
            }
            let step = if let Some(modes) = current.bundle() {
                let Ok(v) = clarke_gradient(modes, &widths, &trust) else {
                    search.stalled = true;
                    break;
                };
                v.iter()
                    .zip(&trust)
                    .map(|(v, [l, u])| v.clamp(*l, *u))
                    .collect()
            } else {
                let Ok(QpStep {
                    step,
                    converged: true,
                }) = box_qp(&h, &gradient, &trust, 4 * bounds.len() + 4)
                else {
                    search.stalled = true;
                    break;
                };
                step
            };

            let Some(next) = armijo(&current, &step, iteration, search)? else {
                break;
            };
            if current.bundle().is_some() || next.bundle().is_some() {
                // There is no smooth secant across different active modes.
                h = identity(bounds.len());
            } else if next.kkt_residual > self.tolerance {
                let delta = difference(&next.design, &current.design);
                let s: Vec<_> = delta.iter().zip(&widths).map(|(d, w)| d / w).collect();
                if damped_bfgs(&mut h, &s, difference(&scaled(&next), &gradient)).is_err() {
                    search.stalled = true;
                    break;
                }
            }
            current = next;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, parse_netlist, CircuitBuilder, Config, Method, Source, GROUND};

    // Four CMOS inverters with separate interconnect resistors and load
    // capacitors. Size the device driving each transition (micrometres)
    // and each series resistance (kOhm) for a 750 mV strobe on the last rise.
    const STOP: f64 = 1.6e-9;
    const TARGET: f64 = 0.75;
    const START: [f64; 8] = [7., 14., 7., 14., 0.6, 0.6, 0.6, 0.6];
    const BOUNDS: [[f64; 2]; 8] = [
        [5., 10.],
        [10., 20.],
        [5., 10.],
        [10., 20.],
        [0.2, 1.],
        [0.2, 1.],
        [0.2, 1.],
        [0.2, 1.],
    ];
    const UNITS: [f64; 8] = [1e-6, 1e-6, 1e-6, 1e-6, 1e3, 1e3, 1e3, 1e3];

    fn chain(p: &[f64], workers: usize) -> Result<Simulator> {
        let c = parse_netlist(&format!(
            "* RC loaded buffer chain
Vdd dd 0 1.2
Vin in 0 PWL(0 0 0.1n 0 0.3n 1.2)
.model nch NMOS(level=1 kp=120u vto=0.4 lambda=0.03 cox=1m cgdo=0.05n)
.model pch PMOS(level=1 kp=60u vto=-0.4 lambda=0.03 cox=1m cgdo=0.05n)
Mn1 d1 in 0 0 nch W={}u L=1u
Mp1 d1 in dd dd pch W=14u L=1u
R1 d1 a {}k
C1 a 0 50f
Mn2 d2 a 0 0 nch W=7u L=1u
Mp2 d2 a dd dd pch W={}u L=1u
R2 d2 b {}k
C2 b 0 50f
Mn3 d3 b 0 0 nch W={}u L=1u
Mp3 d3 b dd dd pch W=14u L=1u
R3 d3 c {}k
C3 c 0 50f
Mn4 d4 c 0 0 nch W=7u L=1u
Mp4 d4 c dd dd pch W={}u L=1u
R4 d4 out {}k
C4 out 0 50f",
            p[0], p[4], p[1], p[5], p[2], p[6], p[3], p[7]
        ))?;
        Simulator::new(
            c,
            Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: STOP / 80.,
                max_step: STOP / 80.,
                osdi_workers: workers,
                atol: 1e-13,
                rtol: 1e-10,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    fn swing(p: &[f64], workers: usize, work: Option<&mut f64>) -> Result<Objective> {
        let mut sim = chain(p, workers)?;
        let out = sim.circuit.node("out").unwrap();
        let params = ["mn1.w", "mp2.w", "mn3.w", "mp4.w", "r1", "r2", "r3", "r4"]
            .map(|s| TransientParameter::Primitive(s.into()));
        let objective = TransientObjective::Terminal(out);
        let schedule = CheckpointSchedule::single_sweep(10)?;
        let mut y = if let Some(work) = work {
            let tape =
                checkpointed_objective_sensitivity(&mut sim, STOP, objective, &params, schedule)?;
            // Count a complete TR-BDF2 reverse sweep as one forward sweep,
            // plus actual checkpoint replay. This estimates solve work.
            assert_eq!(tape.reverse_stages, 2 * tape.forward_steps);
            *work += 2. + tape.replayed_steps as f64 / tape.forward_steps as f64;
            Objective::from_tape(&tape)
        } else {
            Objective::checkpointed(&mut sim, STOP, objective, &params, schedule)?
        };
        let residual = y.value - TARGET;
        y.value = 0.5 * residual * residual;
        for (g, unit) in y.gradient.iter_mut().zip(UNITS) {
            *g *= residual * unit;
        }
        Ok(y)
    }

    fn forward(p: &[f64]) -> Result<f64> {
        let mut sim = chain(p, 1)?;
        let out = sim.circuit.node("out").unwrap();
        while sim.time < STOP {
            sim.step(STOP)?;
        }
        Ok(0.5 * (sim.voltage(out) - TARGET).powi(2))
    }

    fn optimize_swing(
        mut opt: DesignOptimizer,
        workers: usize,
    ) -> Result<(OptimizationReport, f64)> {
        opt.global.workers = workers;
        opt.local.tolerance = 1e-7;
        let mut calls = 0;
        let mut work = 0.;
        let result = opt.optimize(
            &START,
            &BOUNDS,
            OptimizeTarget::Minimize(&mut |p| {
                calls += 1;
                swing(p, workers, Some(&mut work))
            }),
        )?;
        assert_eq!(calls, result.circuit_evaluations);
        assert_eq!(calls, result.trace.len());
        Ok((result, work))
    }

    fn local_only() -> DesignOptimizer {
        let mut opt = DesignOptimizer::default();
        opt.global.initial_points = 0;
        opt.global.ei_points = 0;
        opt
    }

    #[test]
    fn nonlinear_mos_rc_adjoint_vs_coordinate_fd() -> Result<()> {
        let (run, global_work) = optimize_swing(DesignOptimizer::default(), 1)?;
        let (local, local_work) = optimize_swing(local_only(), 1)?;
        assert!(local
            .trace
            .iter()
            .all(|t| matches!(t.stage, Stage::Initial | Stage::Sqp { .. })));
        assert_eq!(local.trace[0].gradient, run.trace[0].gradient);
        assert!(run.converged && run.best.kkt_residual <= 1e-6);
        assert!(run
            .trace
            .iter()
            .any(|t| matches!(t.stage, Stage::ExpectedImprovement { ei } if ei > 0.)));
        assert!(run
            .trace
            .iter()
            .any(|t| matches!(t.stage, Stage::Sqp { accepted: true, .. })));
        assert!(run.trace[0].objective > 1e-3);
        assert!(run.best.objective < 1e-10);
        assert_eq!(run.culprits.len(), 8);

        // Give the FD reference the same start, trust region, BFGS and
        // stopping test, without charging it for any global exploration.
        // Count actual forward transients, including every stencil solve.
        let mut solves = Vec::new();
        let mut fd = |p: &[f64]| -> Result<Objective> {
            let mut calls = 0;
            let mut solve = |p: &[f64]| {
                calls += 1;
                forward(p)
            };
            let value = solve(p)?;
            let mut gradient = Vec::new();
            for (i, &[l, u]) in BOUNDS.iter().enumerate() {
                let h = 1e-5 * (u - l);
                let mut q = p.to_vec();
                q[i] = (p[i] + h).min(u);
                let plus = if q[i] == p[i] { value } else { solve(&q)? };
                let right = q[i];
                q[i] = (p[i] - h).max(l);
                let minus = if q[i] == p[i] { value } else { solve(&q)? };
                gradient.push((plus - minus) / (right - q[i]));
            }
            solves.push(calls);
            Ok(Objective { value, gradient })
        };
        let mut opt = local_only();
        opt.local.tolerance = 1e-7;
        let baseline = opt.optimize(&START, &BOUNDS, OptimizeTarget::Minimize(&mut fd))?;
        assert_eq!(solves.len(), baseline.evaluations);
        let calls = solves.iter().sum::<usize>();
        for (&g, &expected) in run.trace[0]
            .gradient
            .iter()
            .zip(&baseline.trace[0].gradient)
        {
            assert!(
                expected.abs() > 1e-6 && (g / expected - 1.).abs() < 1e-4,
                "{g} vs {expected}"
            );
        }
        eprintln!(
            "MOS/RC search work counts each forward and reverse sweep plus measured checkpoint \
             replay. Each method excludes one independent endpoint check."
        );
        for (method, result, work) in [
            ("d-BO + adjoint SQP", &run, global_work),
            ("local adjoint SQP", &local, local_work),
            ("local coordinate FD", &baseline, calls as f64),
        ] {
            let best = &result.best;
            assert!(result.converged && best.objective < 1e-10);
            let f = swing(&best.design, 1, None)?;
            assert!((f.value - best.objective).abs() < 1e-14);
            for ((x, g), [l, u]) in best.design.iter().zip(f.gradient).zip(BOUNDS) {
                assert!(((x - g).clamp(l, u) - x).abs() <= 1e-6);
            }
            eprintln!(
                "MOS/RC 8D {method}, {} designs, {work:.3} forward equivalents, KKT {:.3e}, swing error {:.3e} V",
                result.evaluations, best.kkt_residual, (2. * best.objective).sqrt()
            );
        }
        // Also compare with FD deferring stencil work until acceptance.
        let deferred_fd = baseline
            .trace
            .iter()
            .zip(solves)
            .map(|(t, count)| match t.stage {
                Stage::Sqp {
                    accepted: false, ..
                } => 1,
                _ => count,
            })
            .sum::<usize>() as f64;
        assert!(local_work < deferred_fd && global_work < deferred_fd);
        Ok(())
    }

    // A reference fed through an output resistance into an uncertain load.
    // Independent 12 mV source error and 16 uA load error. Either side of
    // the 375..625 mV window can fail. The DC adjoint supplies both partials
    // at fixed draws, including the effect of the realized current on dV/dR.
    fn window(u: &[f64], p: &[f64]) -> Result<LimitState> {
        let mut b = CircuitBuilder::new();
        let input = b.node("ref");
        let out = b.node("out");
        b.named_voltage(
            "vref",
            input,
            GROUND,
            Source::Dc(p[0] + 0.012 * u[0]),
            Default::default(),
        )?;
        b.named_current(
            "iload",
            out,
            GROUND,
            Source::Dc(16e-6 * u[1]),
            Default::default(),
        )?;
        b.resistor(input, out, p[1] * 1e3);
        b.record_sens_primitive("rout", 'r', None);
        let params = ["vref", "iload", "rout"].map(|s| TransientParameter::Primitive(s.into()));
        let dc = b.build()?.dc_mismatch_projected(
            (out, GROUND),
            &params,
            &[[(0, 0.012)], [(1, 16e-6)]],
            None,
            &Backend::Sparse,
        )?;
        let sign = if dc.output <= 0.5 { 1. } else { -1. };
        Ok(LimitState {
            g: 0.125 - (dc.output - 0.5).abs(),
            grad_u: dc.factors.iter().map(|f| sign * f.sensitivity).collect(),
            grad_p: vec![
                sign * dc.parameters[0].derivative,
                sign * 1e3 * dc.parameters[2].derivative,
            ],
        })
    }

    #[test]
    fn six_sigma_dc_window_centers_using_clarke_bundle() -> Result<()> {
        let bounds = [[0.44, 0.56], [1., 1.8]];
        let calls = AtomicUsize::new(0);
        let cfg = MppConfig {
            workers: 4,
            ..Default::default()
        };
        let run = DesignOptimizer::default().optimize(
            &[0.46, 1.6],
            &bounds,
            OptimizeTarget::SixSigmaBeta {
                dimension: 2,
                config: &cfg,
                limit_state: &|u, p| {
                    calls.fetch_add(1, Ordering::Relaxed);
                    window(u, p)
                },
            },
        )?;
        assert_eq!(calls.into_inner(), run.circuit_evaluations);
        for t in &run.trace {
            for (p, [l, u]) in t.design.iter().zip(bounds) {
                assert!((l..=u).contains(p));
            }
            // Independent analytic oracle for this linear DC circuit.
            let sigma = 0.012_f64.hypot(0.016 * t.design[1]);
            assert!((t.objective - (0.125 - (t.design[0] - 0.5).abs()) / sigma).abs() < 1e-8);
            if t.bundle().is_none() {
                let sign = (0.5 - t.design[0]).signum();
                assert!((t.gradient[0] - sign / sigma).abs() < 1e-8);
                assert!(
                    (t.gradient[1] + t.objective * t.design[1] * (0.016 / sigma).powi(2)).abs()
                        < 1e-8
                );
            }
        }
        let start = &run.trace[0];
        let best = &run.best;
        eprintln!(
            "DC yield beta {:.6} -> {:.6}, {} designs, {} margin solves",
            start.objective, best.objective, run.evaluations, run.circuit_evaluations
        );
        assert!(run.converged && best.objective - start.objective >= 1.);
        assert!((best.objective - 6.25).abs() < 1e-5);
        assert_eq!(start.mpp.as_ref().unwrap().regime, MppRegime::Smooth);
        let mpp = best.mpp.as_ref().unwrap();
        assert_eq!(mpp.regime, MppRegime::MultiMppSubgradient);
        assert!(mpp.recommend_mfis && mpp.breitung_factor.is_none());
        assert_eq!(mpp.subgradient_bundle.len(), 2);
        assert!(best.gradient[0].abs() < 1e-6 && best.gradient[1] < 0.);
        assert_eq!(run.culprits, mpp.culprits);
        assert_eq!(run.culprits[0].parameter_index, 0);
        Ok(())
    }

    #[test]
    fn yield_rejects_infeasible_halton_ei_and_armijo_trials() -> Result<()> {
        // A narrow safe interval centered at 9/16. One candidate per EI
        // round makes the attempted designs follow Halton order exactly.
        let calls = AtomicUsize::new(0);
        let margin = |u: &[f64], p: &[f64]| {
            calls.fetch_add(1, Ordering::Relaxed);
            let d = p[0] - 0.5625;
            Ok(LimitState {
                g: 6.25 - 1024. * d * d - u[0],
                grad_u: vec![-1.],
                grad_p: vec![-2048. * d],
            })
        };
        let mut opt = DesignOptimizer::default();
        opt.global.initial_points = 2;
        opt.global.ei_points = 3;
        opt.global.candidates_per_point = 1;
        let config = MppConfig::default();
        let target = || OptimizeTarget::SixSigmaBeta {
            dimension: 1,
            config: &config,
            limit_state: &margin,
        };
        let run = opt.optimize(&[0.53125], &[[0., 1.]], target())?;
        assert!(run.converged && run.best.objective == 6.25);
        assert_eq!(run.best.design, [0.5625]);
        assert_eq!(calls.load(Ordering::Relaxed), run.circuit_evaluations);
        // Halton 1/4, EI 3/4 and 1/8, and the full and half steps fail the
        // nominal check. A feasible but non-improving quarter step remains.
        assert_eq!(
            run.circuit_evaluations,
            5 + run
                .trace
                .iter()
                .map(|t| t.circuit_evaluations)
                .sum::<usize>()
        );
        assert_eq!(
            run.trace.iter().map(|t| t.design[0]).collect::<Vec<_>>(),
            [0.53125, 0.5, 0.625, 0.59375, 0.5625]
        );
        assert!(matches!(
            run.trace[2].stage,
            Stage::ExpectedImprovement { .. }
        ));
        assert!(matches!(
            run.trace[3].stage,
            Stage::Sqp {
                accepted: false,
                ..
            }
        ));
        assert!(matches!(
            run.best.stage,
            Stage::Sqp {
                step_length: 0.125,
                accepted: true,
                ..
            }
        ));
        assert_eq!(run.evaluations, 10);
        calls.store(0, Ordering::Relaxed);
        let limited = opt.optimize_with_budget(&[0.53125], &[[0., 1.]], target(), 8)?;
        assert_eq!(limited.evaluations, 8);
        assert_eq!(limited.trace.len(), 3);
        assert_eq!(calls.load(Ordering::Relaxed), limited.circuit_evaluations);
        assert!(!limited.converged);
        assert!(opt.optimize(&[0.], &[[0., 1.]], target()).is_err());
        Ok(())
    }

    #[test]
    fn a_flat_trial_backtracks_and_counts_every_probe() -> Result<()> {
        let calls = AtomicUsize::new(0);
        let run = local_only().optimize_with_budget(
            &[0.],
            &[[0., 1.]],
            OptimizeTarget::SixSigmaLimits {
                dimension: 1,
                config: &MppConfig::default(),
                limit_states: &|u, p| {
                    calls.fetch_add(1, Ordering::Relaxed);
                    let slope = if p[0] < 0.2 { 1. } else { 0. };
                    Ok(vec![LimitState {
                        g: 5. + p[0] - slope * u[0],
                        grad_u: vec![-slope],
                        grad_p: vec![1.],
                    }])
                },
            },
            3,
        )?;
        assert_eq!(run.evaluations, 3);
        assert_eq!(run.trace.len(), 2);
        assert_eq!(run.best.objective, 5.125);
        assert_eq!(run.circuit_evaluations, calls.into_inner());
        Ok(())
    }

    #[test]
    fn near_tie_guides_the_step_but_cannot_certify_stationarity() -> Result<()> {
        let run = local_only().optimize(
            &[0.50000005, 1.],
            &[[0.44, 0.56], [1., 1.8]],
            OptimizeTarget::SixSigmaBeta {
                dimension: 2,
                config: &MppConfig::default(),
                limit_state: &window,
            },
        )?;
        assert!(run.trace[0].bundle().is_some());
        assert!(run.trace[0].kkt_residual > 0.05);
        assert!(run.converged && (run.best.design[0] - 0.5).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn breitung_guard_aborts_on_singular_curvature() {
        let failure = DesignOptimizer::default()
            .optimize(
                &[6.],
                &[[5., 7.]],
                OptimizeTarget::SixSigmaBeta {
                    dimension: 2,
                    config: &MppConfig::default(),
                    limit_state: &|u, p| {
                        Ok(LimitState {
                            g: p[0] - u[0] - u[1] * u[1] / 12.,
                            grad_u: vec![-1., -u[1] / 6.],
                            grad_p: vec![1.],
                        })
                    },
                },
            )
            .unwrap_err();
        let message = failure.to_string();
        assert!(
            message.contains("Breitung") && message.contains("importance sampling"),
            "{message}"
        );
    }

    #[test]
    fn transient_trace_bit_exact_1t_4t() -> Result<()> {
        let (a, work_a) = optimize_swing(DesignOptimizer::default(), 1)?;
        let (b, work_b) = optimize_swing(DesignOptimizer::default(), 4)?;
        assert_eq!(work_a, work_b);
        assert_eq!(a.evaluations, b.evaluations);
        assert_eq!(a.culprits, b.culprits);
        let bits = |t: &Trial| {
            t.design
                .iter()
                .chain(&t.gradient)
                .chain([&t.objective, &t.kkt_residual])
                .map(|v| v.to_bits())
                .collect::<Vec<_>>()
        };
        for (x, y) in a.trace.iter().zip(&b.trace).chain([(&a.best, &b.best)]) {
            assert_eq!(bits(x), bits(y));
            assert_eq!(x.stage, y.stage);
            assert_eq!(x.circuit_evaluations, y.circuit_evaluations);
        }
        Ok(())
    }

    #[test]
    fn invalid_bounds_and_bad_oracles_fail_closed() {
        let opt = DesignOptimizer::default();
        for b in [
            [0., f64::NAN],
            [1., -1.],
            [1., 1.],
            [-1., f64::INFINITY],
            [-2., -1.],
        ] {
            let result = opt.optimize(
                &[0.],
                &[b],
                OptimizeTarget::Minimize(&mut |_| panic!("invalid box reached oracle")),
            );
            assert!(result.is_err());
        }
        for (value, gradient) in [
            (0., vec![]),
            (f64::NAN, vec![1.]),
            (1., vec![f64::INFINITY]),
        ] {
            let result = opt.optimize(
                &[0.],
                &[[-1., 1.]],
                OptimizeTarget::Minimize(&mut |_| {
                    Ok(Objective {
                        value,
                        gradient: gradient.clone(),
                    })
                }),
            );
            assert!(result.is_err());
        }
    }

    #[test]
    fn hermite_posterior_interpolates_both_partials_on_unequal_ranges() -> Result<()> {
        let bounds = [[0., 8.], [-1., 1.]];
        let mut f = |x: &[f64]| {
            Ok(Objective {
                value: x[0] * x[1] + x[1].powi(2),
                gradient: vec![x[1], x[0] + 2. * x[1]],
            })
        };
        let mut search = Search::new(OptimizeTarget::Minimize(&mut f), &bounds, usize::MAX);
        for x in [[2., -0.5], [6., 0.4], [2., -0.5]] {
            search.evaluate(x.to_vec(), Stage::Halton)?;
        }
        let sites = search.trace;
        // Repeated observations make the unjittered matrix singular.
        let gp = HermiteGp::fit(&sites, &bounds, 0.4)?;
        for site in &sites {
            let (mean, sigma) = gp.predict(&site.design)?;
            assert!((mean + best(&sites).objective - site.objective).abs() < 1e-8);
            assert!(sigma < 1e-5);
            for (i, &g) in site.gradient.iter().enumerate() {
                let mut x = site.design.clone();
                x[i] += 1e-5;
                let plus = gp.predict(&x)?.0;
                x[i] -= 2e-5;
                let minus = gp.predict(&x)?.0;
                assert!(((plus - minus) / 2e-5 - g).abs() < 1e-6);
            }
        }
        Ok(())
    }

    #[test]
    fn gp_fit_and_scoring_failures_keep_exact_sites_and_allow_polish() -> Result<()> {
        let bounds = [[0., 1.]];
        for (points, length) in [(1, 1e-200), (0, f64::from_bits(1))] {
            let mut opt = DesignOptimizer::default();
            opt.global.initial_points = points;
            opt.global.length_scale = length;
            opt.global.candidates_per_point = 2;
            let run = opt.optimize(
                &[0.],
                &bounds,
                OptimizeTarget::Minimize(&mut |p| {
                    Ok(Objective {
                        value: 0.5 * (p[0] - 0.75).powi(2),
                        gradient: vec![p[0] - 0.75],
                    })
                }),
            )?;
            // Squared scaled distances overflow in the Gram matrix with
            // two sites, or in posterior scoring with just the initial site.
            let sites = &run.trace[..=points];
            if points == 1 {
                assert_eq!(sites[1].stage, Stage::Halton);
                assert!(
                    matches!(HermiteGp::fit(sites, &bounds, length), Err(e) if e == error("Hermite GP Cholesky failed"))
                );
            } else {
                assert!(HermiteGp::fit(sites, &bounds, length)?
                    .predict(&[0.5])
                    .is_err());
            }
            assert!(run.trace[points + 1..]
                .iter()
                .all(|t| matches!(t.stage, Stage::Sqp { .. })));
            assert!(run.converged && run.best.design == [0.75]);
        }
        Ok(())
    }

    #[test]
    fn negative_variance_skips_the_entire_ei_pool() -> Result<()> {
        let mut f = |_: &[f64]| {
            Ok(Objective {
                value: 0.,
                gradient: vec![1.],
            })
        };
        let mut search = Search::new(OptimizeTarget::Minimize(&mut f), &[[0., 1.]], usize::MAX);
        search.evaluate(vec![0.], Stage::Initial)?;
        let mut gp = HermiteGp::fit(&search.trace, search.bounds, 0.1)?;
        // Underestimate the variance at the training site. The resulting
        // posterior variance goes negative only for the nearby candidate.
        let mut gram = Matrix::new(2);
        gram.add(0, 0, 0.5);
        gram.add(1, 1, 1.);
        gp.factor = Cholesky::factor(&gram).unwrap();
        let pool = [vec![0.9], vec![0.01]];
        assert!(gp.predict(&pool[0]).is_ok() && gp.predict(&pool[1]).is_err());
        assert!(gp.select(&pool, 2).is_none());
        Ok(())
    }

    #[test]
    fn clarke_cap_keeps_exact_beta_without_certifying_stationarity() -> Result<()> {
        // Three equally near failure planes whose design gradients form
        // a thin triangle. Pairwise weight transfers converge very slowly.
        let gradients = [[1., 0.01], [-1., 0.01], [0., -0.01]];
        let bounds = [[-1., 1.], [-1., 2.]];
        let planes = |u: &[f64], p: &[f64]| {
            let margin = |i: usize| 6. + dot(&gradients[i], p) - u[i];
            let i = (0..3)
                .min_by(|&i, &j| margin(i).total_cmp(&margin(j)))
                .unwrap();
            let mut grad_u = vec![0.; 3];
            grad_u[i] = -1.;
            Ok(LimitState {
                g: margin(i),
                grad_u,
                grad_p: gradients[i].to_vec(),
            })
        };
        let config = MppConfig::default();
        let target = || OptimizeTarget::SixSigmaBeta {
            dimension: 3,
            config: &config,
            limit_state: &planes,
        };
        let run = DesignOptimizer::default().optimize(&[0.5, 0.], &bounds, target())?;
        assert!(!run.converged);
        assert_eq!(run.evaluations, 2);
        assert_eq!(run.trace[0].objective, 5.5);
        assert_eq!(run.best.objective, 6.);
        assert_eq!(run.best.stage, Stage::Halton);
        let modes = run.best.bundle().unwrap();
        assert_eq!(modes.len(), 3);
        assert_eq!(
            clarke_gradient(modes, &[1., 1.], &bounds).unwrap_err(),
            error("Clarke bundle QP did not converge")
        );

        // Offset the planes slightly so only the scaled SQP subproblem
        // sees all three modes. Its cap must preserve the initial design.
        let near = local_only().optimize(&[1e-7, 0.], &bounds, target())?;
        assert!(!near.converged && near.evaluations == 1);
        assert_eq!(near.best.design, [1e-7, 0.]);
        assert!(
            clarke_gradient(near.best.bundle().unwrap(), &[2., 3.], &[[-0.25, 0.25]; 2]).is_err()
        );
        Ok(())
    }

    #[test]
    fn failed_bfgs_keeps_the_accepted_improvement() -> Result<()> {
        let mut opt = local_only();
        // s'Hs underflows even though the actual decrease is representable.
        opt.local.trust_radius = 1e-170;
        let run = opt.optimize(
            &[0.],
            &[[0., 1.]],
            OptimizeTarget::Minimize(&mut |p| {
                Ok(Objective {
                    value: -p[0],
                    gradient: vec![-1.],
                })
            }),
        )?;
        assert!(!run.converged);
        assert_eq!(run.evaluations, 2);
        assert_eq!(run.best.objective, -opt.local.trust_radius);
        assert!(matches!(
            run.trace[1].stage,
            Stage::Sqp { accepted: true, .. }
        ));
        Ok(())
    }

    #[test]
    fn weakly_active_bound_does_not_cycle() -> Result<()> {
        // The exact solution (0, 1/2) has zero lower multiplier. Solving
        // on the face gives 1/2 + 1 ulp, while the full solve gives x < 0.
        let h = [vec![1., -2.], vec![-2., 6.]];
        let qp = box_qp(&h, &[1., -3.], &[[0., 1.]; 2], 1)?;
        assert!(qp.converged && qp.step[0] == 0.);
        assert!((qp.step[1] - 0.5).abs() <= f64::EPSILON);
        Ok(())
    }

    #[test]
    fn qp_releases_bound_and_armijo_records_rejections() -> Result<()> {
        // Axis zero points out at the start but coupling pulls it off the
        // lower face once axis one reaches its upper limit.
        let solve = |cap| {
            box_qp(
                &[vec![2., -1.], vec![-1., 2.]],
                &[0.2, -3.],
                &[[0., 1.]; 2],
                cap,
            )
        };
        let capped = solve(1)?;
        assert!(!capped.converged);
        assert_eq!(capped.step, [0., 1.]);
        let QpStep { step, converged } = solve(12)?;
        assert!(converged);
        assert!((step[0] - 0.4).abs() < 1e-12 && step[1] == 1.);
        let mut opt = local_only();
        let mut f = |x: &[f64]| {
            Ok(Objective {
                value: 50. * (x[0] - 0.05).powi(2),
                gradient: vec![100. * (x[0] - 0.05)],
            })
        };
        for n in [1, 2] {
            opt.local.max_iterations = n;
            let run = opt.optimize(&[0.02], &[[0., 1.]], OptimizeTarget::Minimize(&mut f))?;
            assert_eq!(run.converged, n == 2);
            assert!(matches!(
                run.trace[1].stage,
                Stage::Sqp {
                    accepted: false,
                    ..
                }
            ));
            assert_eq!(run.evaluations, 1 + 3 + n);
        }
        Ok(())
    }
}
