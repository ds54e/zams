//! Reliability-index sensitivities for a nominally safe design.
//!
//! The limit state is positive on the safe side. At a closest boundary point
//! `u = -beta * grad_u / ||grad_u||`, differentiating `g(u, p) = 0` eliminates
//! the motion of the optimizer and gives `d beta / dp = grad_p / ||grad_u||`.
//! Only the curvature calculation uses finite differences. FORM and Breitung
//! SORM are local probability estimates. Finite starts cannot certify that all
//! failure modes have been found.

use super::normal_tail;
use crate::dbeta::Surface;
use crate::linear::{all_finite, parallel_indexed_jobs, parallel_jobs, symmetric_jacobi};
use crate::{error, Result};

/// One evaluation of the margin and its partials, in the caller's axis order.
#[derive(Clone, Debug)]
pub struct LimitState {
    /// Failure means `g <= 0`.
    pub g: f64,
    /// Derivatives with respect to independent standard normal draws.
    pub grad_u: Vec<f64>,
    /// Derivatives at fixed draws, including design dependence of their loadings.
    pub grad_p: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct MppConfig {
    /// Probe both signs of every coordinate at this radius. Optimization
    /// also probes all signed corners through six draws.
    pub start_radius: f64,
    /// Optional additional seeds, e.g. known modes from a previous design.
    pub extra_starts: Vec<Vec<f64>>,
    pub max_iterations: usize,
    /// Absolute tolerance on the HL-RF step in standard deviations.
    pub tolerance: f64,
    /// Absolute distance from the best beta for including competing modes.
    pub delta_beta_tol: f64,
    /// Reject Breitung factors with `1 + beta * kappa <= curvature_floor`.
    pub curvature_floor: f64,
    /// Outer central-difference half-width in standard deviations.
    pub curvature_step: f64,
    /// Independent starts may run concurrently. Reductions retain seed order.
    pub workers: usize,
}

impl Default for MppConfig {
    fn default() -> Self {
        Self {
            start_radius: 6.,
            extra_starts: Vec::new(),
            max_iterations: 128,
            tolerance: 1e-10,
            delta_beta_tol: 1e-5,
            curvature_floor: 1e-6,
            curvature_step: 1e-3,
            workers: 1,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MppRegime {
    Smooth,
    MultiMppSubgradient,
    SingularCurvatureFallback { min_factor: f64 },
}

/// One generator of the subgradient bundle, with its shift for sampling.
#[derive(Clone, Debug)]
pub struct MppMode {
    pub u_star: Vec<f64>,
    pub beta: f64,
    pub grad_beta_wrt_p: Vec<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Culprit {
    pub parameter_index: usize,
    /// Largest absolute `p_i * d beta / dp_i` among the active modes.
    pub score: f64,
}

#[derive(Clone, Debug)]
pub struct MppReport {
    pub beta: f64,
    /// Closest shift, breaking exact beta ties by seed order.
    pub u_star: Vec<f64>,
    /// Direction from nominal toward failure, `u_star / beta`.
    pub alpha: Vec<f64>,
    /// Squared direction cosines of the closest shift, in draw order.
    pub grad_u_importance: Vec<f64>,
    /// Single-mode tail at beta, even when competing modes are present.
    pub pf_form: f64,
    /// Ordered tangent-space curvatures at the closest shift.
    pub principal_curvatures: Vec<f64>,
    /// Product of inverse square roots. Withheld on either fallback.
    pub breitung_factor: Option<f64>,
    pub pf_sorm_breitung: Option<f64>,
    pub regime: MppRegime,
    pub recommend_mfis: bool,
    /// A seed had no usable tangent.
    pub skipped_flat_start: bool,
    /// A search from a safe corner or sphere probe stalled.
    pub stalled_probe: bool,
    /// Indices of limits that stayed safe without a measured boundary, in input order.
    pub unsearched_limits: Vec<usize>,
    /// Available only for a regular, isolated MPP.
    pub grad_beta_wrt_p: Option<Vec<f64>>,
    /// Competing modes in increasing beta order, empty for an isolated MPP.
    /// Their gradients generate the Clarke hull at an exact tie. Near ties
    /// conservatively include every mode within `delta_beta_tol`.
    pub subgradient_bundle: Vec<MppMode>,
    /// Decreasing score, then increasing design index.
    pub culprits: Vec<Culprit>,
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0_f64, |r, &v| r.hypot(v))
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn distance(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).fold(0_f64, |r, (a, b)| r.hypot(a - b))
}

#[derive(Clone)]
struct Point {
    limit: usize,
    u: Vec<f64>,
    beta: f64,
    state: LimitState,
    normal: f64,
}

impl Point {
    // At the far edge of a failure band the margin increases outward.
    // The safe origin and the failure just inside bracket a nearer crossing.
    fn far_side(&self) -> bool {
        dot(&self.u, &self.state.grad_u) > 0.
    }

    // A changed margin with zero slope at both ends can bracket a
    // transition. Bisect back toward nominal to find a usable tangent.
    fn leave_plateau(
        &mut self,
        nominal: &LimitState,
        radius: f64,
        evaluate: &mut impl FnMut(Vec<f64>) -> Result<Point>,
    ) -> Result<Option<Point>> {
        let (mut lo, mut hi) = (0., 1.);
        let mut violated = None;
        for _ in 0..24 {
            let t = (lo + hi) * 0.5;
            let mid = evaluate(self.u.iter().map(|x| t * x).collect())?;
            // Each failed midpoint tightens hi, or becomes the search start.
            // Retain its ray even if that tangent projects somewhere else.
            if mid.state.g <= 0. {
                violated = Some(mid.clone());
            }
            if !nominal.flat_slope(mid.normal, radius) {
                *self = mid;
                break;
            }
            if mid.state.unchanged(nominal, mid.normal, radius) {
                lo = t;
            } else {
                hi = t;
            }
        }
        Ok(violated)
    }

    // The origin is strictly safe and this seed is violated. Keep the two
    // signs bracketed even if the ray crosses a flat region. Prefer the
    // violated endpoint, but a zero-margin plateau may only have a tangent
    // on the safe side.
    fn crossing(
        &self,
        nominal: &LimitState,
        cfg: &MppConfig,
        evaluate: &mut impl FnMut(Vec<f64>) -> Result<Point>,
    ) -> Result<(f64, Option<Point>)> {
        let (mut lo, mut hi) = (0., 1.);
        let mut safe = None;
        let mut failed = self.clone();
        for _ in 0..64 {
            let t = (lo + hi) * 0.5;
            if t == lo || t == hi || (hi - lo) * self.beta <= cfg.tolerance {
                break;
            }
            let mid = evaluate(self.u.iter().map(|x| t * x).collect())?;
            if mid.state.g > 0. {
                lo = t;
                safe = Some(mid);
            } else {
                hi = t;
                failed = mid;
            }
        }
        let bound = failed.beta;
        let start = [Some(failed), safe]
            .into_iter()
            .flatten()
            .find(|point| !nominal.flat_slope(point.normal, cfg.start_radius));
        Ok((bound, start))
    }

    // A violated corner is sqrt(dimension) times the axis radius. A closer
    // stationary point can still be beyond the crossing on this ray. Check
    // just inside the best distance before paying for a full bisection.
    fn check_violation(
        self,
        best: f64,
        nominal: &LimitState,
        cfg: &MppConfig,
        kind: SearchKind,
        max_radius: f64,
        evaluate: &mut impl FnMut(Vec<f64>) -> Result<Point>,
    ) -> Result<Option<Point>> {
        let (limit, beta) = (self.limit, self.beta);
        let mut violated = vec![self];
        let mut bound = best;
        let mut candidate = None;
        let mut restarts = 0;
        while let Some(mut failed) = violated.pop() {
            let inner = bound - cfg.tolerance;
            if inner <= 0. {
                break;
            }
            if inner < failed.beta {
                let t = inner / failed.beta;
                failed = evaluate(failed.u.iter().map(|x| t * x).collect())?;
                if failed.state.g > 0. {
                    continue;
                }
            }
            let (crossing, start) = failed.crossing(nominal, cfg, evaluate)?;
            if crossing + cfg.tolerance >= bound {
                continue;
            }
            bound = crossing;
            candidate = None;
            let Some(start) = start else { break };
            if restarts == cfg.max_iterations {
                break;
            }
            restarts += 1;
            // A restart can expose two distinct rays. Check both against
            // the tightest crossing before accepting a stationary point.
            let (result, failure) = search(start, nominal, cfg, kind, max_radius, evaluate)?;
            violated.extend(failure);
            if let SearchOutcome::Converged(point) = result {
                if point.far_side() {
                    violated.push(point);
                } else if point.beta <= bound + cfg.tolerance {
                    bound = bound.min(point.beta);
                    candidate = Some(point);
                }
            }
        }
        if bound == best || candidate.is_some() {
            return Ok(candidate);
        }
        Err(error(format!(
            "no converged MPP for limit {} within the violated probe at {beta} sigma (ray crossing at {bound} sigma)",
            limit + 1
        )))
    }

    // Orthogonal projection of the origin onto the current tangent plane.
    // The step combines the signed normal residual g / ||grad_u|| and the
    // tangential stationarity residual. A small margin alone is insufficient.
    fn step(&self) -> Result<Vec<f64>> {
        let n = &self.state.grad_u;
        let projection: f64 = self
            .u
            .iter()
            .zip(n)
            .map(|(u, g)| u * (g / self.normal))
            .sum();
        let target = projection - self.state.g / self.normal;
        let step: Vec<_> = self
            .u
            .iter()
            .zip(n)
            .map(|(u, g)| target * (g / self.normal) - u)
            .collect();
        if !all_finite(&step) {
            return Err(error("non-finite HL-RF projection"));
        }
        Ok(step)
    }

    fn mode(&self) -> Result<MppMode> {
        let surface = Surface::envelope(&self.u, &self.state.grad_u, &self.state.grad_p)?;
        if surface.beta() <= 0. {
            return Err(error("MPP normal does not point toward the safe origin"));
        }
        Ok(MppMode {
            u_star: self.u.clone(),
            beta: self.beta,
            grad_beta_wrt_p: surface.gradient().to_vec(),
        })
    }
}

// When HL-RF oscillates or contracts slowly, fit a scalar inverse Jacobian
// to the last secant. Near the MPP this estimates 1 / (1 + beta * kappa)
// along the dominant tangent. Limit extrapolated moves to one sigma.
fn relaxation(step: &[f64], next: &[f64], t: f64, next_length: f64) -> f64 {
    let mut cross = 0.;
    let mut square = 0.;
    for (a, b) in step.iter().zip(next) {
        let diff = a - b;
        cross += a * diff;
        square += diff * diff;
    }
    if cross > 0. && square > 0. && cross.is_finite() && square.is_finite() {
        (t * cross / square).clamp(1e-4, 1. / next_length.min(1.))
    } else {
        1.
    }
}

#[derive(Clone)]
enum SearchOutcome {
    Converged(Point),
    Cutoff,
    OutsideRadius,
    Unresolved,
}

// Globalized HL-RF. Backtrack against ||u||²/2 + c |g| with c chosen
// above the current multiplier estimate. Compute merit differences directly
// to resolve small steps at large beta.
fn search(
    mut point: Point,
    nominal: &LimitState,
    cfg: &MppConfig,
    kind: SearchKind,
    max_radius: f64,
    evaluate: &mut impl FnMut(Vec<f64>) -> Result<Point>,
) -> Result<(SearchOutcome, Option<Point>)> {
    let radius = point.beta.max(max_radius);
    let mut step = point.step()?;
    let mut t = 1.;
    let mut nearest_failure: Option<Point> = None;
    let min_fraction = 2_f64.powi(-24);
    // On a saturated output even the shortest backtrack can be hundreds
    // of sigma away. Expand along the projection from the probe scale
    // instead. A bracket supplies a new tangent, not a stationarity test.
    let mut fraction = cfg.start_radius / norm(&step);
    if kind == SearchKind::Standalone
        && point.state.g > 0.
        && fraction > 0.
        && fraction < min_fraction
    {
        while fraction < 1. {
            let trial = evaluate(
                point
                    .u
                    .iter()
                    .zip(&step)
                    .map(|(u, d)| u + fraction * d)
                    .collect(),
            )?;
            if trial.state.g <= 0. {
                let (_, start) = trial.crossing(nominal, cfg, evaluate)?;
                nearest_failure = Some(trial);
                if let Some(start) = start {
                    point = start;
                    step = point.step()?;
                }
                break;
            }
            fraction *= 2.;
        }
    }
    for iteration in 0..=cfg.max_iterations {
        let length = norm(&step);
        if length <= cfg.tolerance && point.beta > 0. {
            let nearest_failure = nearest_failure.filter(|f| f.u != point.u);
            return Ok((SearchOutcome::Converged(point), nearest_failure));
        }
        if iteration == cfg.max_iterations {
            break;
        }
        let residual = point.state.g.abs() / point.normal;
        let penalty = 2. * point.beta.max(residual).max(1.);
        let linear = dot(&point.u, &step);
        let slope = linear - penalty * residual;
        if !slope.is_finite() || !(length * length).is_finite() {
            return Err(error("non-finite HL-RF merit"));
        }
        // A nearly saturated scalar tail can project far past nominal
        // into the opposite tail. Recompute the tangent at the regular
        // origin and count backtracks from this shorter step.
        let mut min_t = min_fraction;
        if kind == SearchKind::Sorm
            && point.u.len() == 1
            && point.beta > cfg.tolerance
            && linear < 0.
            && t * length > 2. * point.beta
        {
            t = point.beta / length;
            min_t *= t;
        }
        let mut outside = false;
        loop {
            if t == 0. || t < min_t {
                let outcome = if outside {
                    SearchOutcome::OutsideRadius
                } else {
                    SearchOutcome::Unresolved
                };
                return Ok((outcome, nearest_failure));
            }
            let u = point
                .u
                .iter()
                .zip(&step)
                .map(|(u, d)| u + t * d)
                .collect::<Vec<_>>();
            let beta = norm(&u);
            outside = beta > radius;
            if outside {
                t *= 0.5;
                continue;
            }
            let trial = match evaluate(u) {
                // Distant projections can leave the circuit's operating range
                // even on the uncapped pass. Require solves inside the sphere.
                Err(_) if kind == SearchKind::Optimization && beta > cfg.start_radius => {
                    outside = true;
                    t *= 0.5;
                    continue;
                }
                result => result?,
            };
            // Even a rejected trial bounds the failure distance. Save its
            // ray before backtracking on a flat slope or a poor merit step.
            if trial.state.g <= 0. && nearest_failure.as_ref().is_none_or(|f| beta < f.beta) {
                nearest_failure = Some(trial.clone());
            }
            // A trial can enter cutoff. Backtrack before dividing by its normal.
            if nominal.flat_slope(trial.normal, cfg.start_radius) {
                t *= 0.5;
                continue;
            }
            let next = trial.step()?;
            let change = t * (linear + 0.5 * t * length * length)
                + penalty * ((trial.state.g.abs() - point.state.g.abs()) / point.normal);
            // Near a solution roundoff in |g| can dominate the decrease in
            // squared distance. Accept contraction of the full residual too.
            let next_length = norm(&next);
            let contraction = if length < 0.1 { 1. - 1e-4 } else { 0.5 };
            if change <= 1e-4 * t * slope || next_length <= contraction * length {
                t = if next_length > cfg.tolerance && (next_length > 0.5 * length || t < 1.) {
                    relaxation(&step, &next, t, next_length)
                } else {
                    1.
                };
                point = trial;
                step = next;
                break;
            }
            t *= 0.5;
        }
    }
    Ok((SearchOutcome::Unresolved, nearest_failure))
}

// A Householder reflection taking alpha to +/- e0 supplies an orthonormal
// tangent basis in its remaining columns. Choose the sign to avoid cancellation.
fn tangent_basis(alpha: &[f64]) -> Vec<Vec<f64>> {
    let mut v = alpha.to_vec();
    v[0] += 1_f64.copysign(alpha[0]);
    let scale = 2. / dot(&v, &v);
    (1..v.len())
        .map(|j| {
            let mut column: Vec<_> = v.iter().map(|x| -scale * v[j] * x).collect();
            column[j] += 1.;
            column
        })
        .collect()
}

fn curvatures(
    point: &Point,
    alpha: &[f64],
    h: f64,
    evaluate: &mut impl FnMut(Vec<f64>) -> Result<Point>,
) -> Result<Vec<f64>> {
    let basis = tangent_basis(alpha);
    let mut matrix = vec![vec![0.; basis.len()]; basis.len()];
    for (j, direction) in basis.iter().enumerate() {
        let mut shifted = |step: f64| {
            evaluate(
                point
                    .u
                    .iter()
                    .zip(direction)
                    .map(|(x, d)| x + step * d)
                    .collect(),
            )
        };
        // Apply the Hessian to one tangent by differencing exact normals.
        // Richardson extrapolation cancels the leading O(h²) truncation error.
        let mut central = |step: f64| -> Result<Vec<f64>> {
            let plus = shifted(step)?;
            let minus = shifted(-step)?;
            if plus.u == point.u || minus.u == point.u {
                return Err(error("MPP curvature perturbation rounded to zero"));
            }
            Ok(plus
                .state
                .grad_u
                .iter()
                .zip(&minus.state.grad_u)
                .map(|(a, b)| ((a - b) / point.normal) / (2. * step))
                .collect())
        };
        let coarse = central(h)?;
        let mut fine = central(h * 0.5)?;
        for (f, c) in fine.iter_mut().zip(coarse) {
            *f += (*f - c) / 3.;
        }
        // g decreases along alpha, so the signed shape operator is +H / ||grad_u||.
        for (i, tangent) in basis.iter().enumerate() {
            matrix[j][i] = dot(tangent, &fine);
        }
    }
    for i in 0..matrix.len() {
        if !all_finite(&matrix[i]) {
            return Err(error("non-finite MPP curvature"));
        }
        for j in 0..i {
            let value = matrix[i][j].midpoint(matrix[j][i]);
            matrix[i][j] = value;
            matrix[j][i] = value;
        }
    }
    symmetric_jacobi(&mut matrix).ok_or_else(|| error("MPP curvature eigensolve failed"))?;
    let mut values: Vec<_> = matrix.iter().enumerate().map(|(i, row)| row[i]).collect();
    if !all_finite(&values) {
        return Err(error("non-finite MPP principal curvature"));
    }
    values.sort_by(f64::total_cmp);
    Ok(values)
}

fn rank(p: &[f64], modes: &[MppMode]) -> Result<Vec<Culprit>> {
    let mut culprits = Vec::with_capacity(p.len());
    for (parameter_index, &value) in p.iter().enumerate() {
        let score = modes
            .iter()
            .map(|m| (value * m.grad_beta_wrt_p[parameter_index]).abs())
            .fold(0_f64, f64::max);
        if !score.is_finite() {
            return Err(error("non-finite MPP culprit score"));
        }
        culprits.push(Culprit {
            parameter_index,
            score,
        });
    }
    culprits.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| a.parameter_index.cmp(&b.parameter_index))
    });
    Ok(culprits)
}

impl MppConfig {
    fn validate(&self, dimension: usize, p: &[f64]) -> Result<()> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        if dimension == 0
            || p.is_empty()
            || !all_finite(p)
            || self.workers == 0
            || self.max_iterations == 0
            || !positive(self.start_radius)
            || !positive(self.tolerance)
            || !positive(self.curvature_step * 0.5)
            || !(2. * self.curvature_step).is_finite()
            || !(0.0..1.0).contains(&self.curvature_floor)
            || !self.delta_beta_tol.is_finite()
            || self.delta_beta_tol < 0.
            || self
                .extra_starts
                .iter()
                .any(|u| u.len() != dimension || !all_finite(u))
        {
            return Err(error("invalid MPP configuration, seeds or design"));
        }
        Ok(())
    }
}

/// Search for the nearest failure surface and evaluate its design sensitivities.
///
/// `limit_state(u, p)` must be deterministic and supply a finite nonzero draw
/// gradient at every probe. An invalid probe aborts the search. An unresolved
/// start prevents reporting a smooth result. On either fallback, use the
/// shifts for multi-fidelity importance sampling before relying on yield.
pub fn evaluate_with_grad_and_culprits(
    p: &[f64],
    dimension: usize,
    cfg: &MppConfig,
    limit_state: impl Fn(&[f64], &[f64]) -> Result<LimitState> + Sync,
) -> Result<MppReport> {
    // A standalone sensitivity or sampling proposal can require a distant
    // boundary even when its tail is negligible (e.g. a wide window).
    evaluate_mpp(p, dimension, cfg, SearchKind::Standalone, &|u, p| {
        let state = limit_state(u, p)?;
        // The standalone sensitivity API requires a regular surface everywhere.
        if state.grad_u.iter().all(|&d| d == 0.) {
            return Err(error("singular MPP gradient"));
        }
        Ok(vec![state])
    })
}

/// Locate an isolated SORM boundary, allowing saturated off-boundary probes.
/// A bounded draw can have zero numerical slope in the tails. Retain its
/// margin for ray bracketing and let the search backtrack on flat trials.
/// The nominal tangent and the failure surface must still be regular.
pub fn search_with_flat_probes(
    p: &[f64],
    dimension: usize,
    cfg: &MppConfig,
    limit_state: impl Fn(&[f64], &[f64]) -> Result<LimitState> + Sync,
) -> Result<MppReport> {
    evaluate_mpp(p, dimension, cfg, SearchKind::Sorm, &|u, p| {
        let state = limit_state(u, p)?;
        if (state.g == 0. || u.iter().all(|&x| x == 0.)) && state.grad_u.iter().all(|&d| d == 0.) {
            return Err(error("singular MPP gradient"));
        }
        Ok(vec![state])
    })
}

impl LimitState {
    fn normal(&self, dimension: usize, parameters: usize) -> Result<f64> {
        let normal = norm(&self.grad_u);
        if !self.g.is_finite()
            || self.grad_u.len() != dimension
            || self.grad_p.len() != parameters
            || !all_finite(&self.grad_u)
            || !all_finite(&self.grad_p)
            || !normal.is_finite()
        {
            return Err(error("invalid MPP margin or gradient"));
        }
        Ok(normal)
    }

    // Scale both the margin change and the linear excursion to the nominal
    // margin. An absolute floor in volts would hide small currents or delays.
    fn flat_tolerance(&self) -> f64 {
        1e-10 * self.g
    }

    fn flat_slope(&self, normal: f64, radius: f64) -> bool {
        normal * radius <= self.flat_tolerance()
    }

    fn unchanged(&self, nominal: &Self, normal: f64, radius: f64) -> bool {
        self.g > 0.
            && (self.g - nominal.g).abs() <= nominal.flat_tolerance()
            && nominal.flat_slope(normal, radius)
    }

    fn follows_tangent(&self, nominal: &Self, u: &[f64], radius: f64) -> bool {
        let predicted = nominal.g + dot(&nominal.grad_u, u);
        (self.g - predicted).abs() <= nominal.flat_tolerance()
            && nominal.flat_slope(distance(&self.grad_u, &nominal.grad_u), radius)
    }
}

fn axis_start(dimension: usize, index: usize, radius: f64) -> Vec<f64> {
    let mut u = vec![0.; dimension];
    u[index / 2] = if index.is_multiple_of(2) {
        radius
    } else {
        -radius
    };
    u
}

/// Largest number of independent draws for exhaustive signed corner probes.
pub const MAX_CORNER_DIMENSION: usize = 6;

#[derive(Clone, Copy, PartialEq)]
enum SearchKind {
    Standalone,
    Sorm,
    Optimization,
}

/// No finite beta or design derivative was identified for this trial.
pub const NO_MPP_BOUNDARY: &str = "no failure boundary found for any MPP limit";

#[derive(Clone)]
struct Start {
    point: Point,
    safe_probe: bool,
}

// Share each probe across all limits. In one dimension the two axis seeds
// already cover the corners.
fn initial_points(
    nominal: &[LimitState],
    normals: &[f64],
    dimension: usize,
    cfg: &MppConfig,
    kind: SearchKind,
    probe: impl Fn(&mut [f64], bool) -> Result<(f64, Vec<LimitState>)> + Sync,
) -> Result<Vec<Vec<Start>>> {
    let mut starts = vec![Vec::new(); nominal.len()];
    for (limit, (state, &normal)) in nominal.iter().zip(normals).enumerate() {
        if !state.flat_slope(normal, cfg.start_radius) {
            starts[limit].push(Start {
                point: Point {
                    limit,
                    u: vec![0.; dimension],
                    beta: 0.,
                    state: state.clone(),
                    normal,
                },
                safe_probe: false,
            });
        }
    }
    let corners =
        if kind == SearchKind::Optimization && (2..=MAX_CORNER_DIMENSION).contains(&dimension) {
            1 << dimension
        } else {
            0
        };
    let axes = |radius| (0..2 * dimension).map(move |i| axis_start(dimension, i, radius));
    let signed = |side: f64| {
        (0..corners).map(move |mask| {
            (0..dimension)
                .map(|j| if mask & (1 << j) == 0 { -side } else { side })
                .collect::<Vec<_>>()
        })
    };
    let batch = |starts: &mut [Vec<Start>],
                 draws: Vec<Vec<f64>>,
                 regular: usize,
                 optional: bool|
     -> Result<()> {
        let mut probes = vec![Vec::new(); draws.len()];
        parallel_indexed_jobs(
            draws.into_iter().zip(&mut probes),
            cfg.workers,
            |i, (mut u, points)| {
                let (beta, states) = match probe(&mut u, i >= regular && !optional) {
                    // Optional distant starts can leave the operating range.
                    Err(_) if optional => return Ok(()),
                    result => result?,
                };
                for (limit, state) in states.into_iter().enumerate() {
                    let normal = state.normal(dimension, nominal[limit].grad_p.len())?;
                    let origin = &nominal[limit];
                    let safe_probe = i >= regular && state.g > 0.;
                    // Leakage can mask a turn-on. A safe probe still deserves
                    // a search if its margin or slope leaves the nominal plane.
                    if origin.flat_slope(normals[limit], cfg.start_radius) {
                        if state.unchanged(origin, normal, cfg.start_radius) {
                            continue;
                        }
                    } else if safe_probe && state.follows_tangent(origin, &u, cfg.start_radius) {
                        continue;
                    }
                    points.push(Start {
                        point: Point {
                            limit,
                            u: u.clone(),
                            beta,
                            state,
                            normal,
                        },
                        safe_probe,
                    });
                }
                Ok(())
            },
        )?;
        // Retain seed order even when workers finish out of order.
        for start in probes.into_iter().flatten() {
            starts[start.point.limit].push(start);
        }
        Ok(())
    };
    let radius = cfg.start_radius;
    let draws = axes(radius)
        .chain(cfg.extra_starts.iter().cloned())
        .chain(signed(radius))
        .collect();
    batch(
        &mut starts,
        draws,
        2 * dimension + cfg.extra_starts.len(),
        false,
    )?;
    // A corner at sqrt(d) * R can overshoot a failure band even with a
    // nominal leakage slope. Share one more probe per direction at R.
    let sphere = |r: f64| signed(r / (dimension as f64).sqrt());
    if corners > 0 {
        batch(&mut starts, sphere(radius).collect(), 0, false)?;
    }
    // A design step can move the sole turn-on beyond R. Look farther
    // along the same directions, stopping as soon as a search is possible.
    if kind == SearchKind::Optimization && dimension <= MAX_CORNER_DIMENSION {
        for scale in [2., 4., 8.] {
            if starts.iter().any(|s| !s.is_empty()) {
                break;
            }
            let r = scale * radius;
            batch(&mut starts, axes(r).chain(sphere(r)).collect(), 0, true)?;
        }
    }
    Ok(starts)
}

#[derive(Default)]
struct Candidates {
    points: Vec<Point>,
    outside: bool,
    unresolved: bool,
    cutoff: bool,
    stalled_probe: bool,
}

fn search_starts(
    starts: &[Vec<Start>],
    nominal: &[LimitState],
    cfg: &MppConfig,
    kind: SearchKind,
    max_radius: f64,
    evaluate: &(impl Fn(usize, Vec<f64>, &mut [Option<Point>]) -> Result<Point> + Sync),
    violations: &mut Vec<Point>,
) -> Result<Candidates> {
    let mut found = Candidates::default();
    for (limit, seeds) in starts.iter().enumerate() {
        if seeds.is_empty() {
            continue;
        }
        let nominal = &nominal[limit];
        let flat = nominal.flat_slope(norm(&nominal.grad_u), cfg.start_radius);
        let mut results = vec![
            (
                SearchOutcome::Unresolved,
                None,
                None,
                vec![None; starts.len()]
            );
            seeds.len()
        ];
        parallel_jobs(
            seeds.iter().map(|s| s.point.clone()).zip(&mut results),
            cfg.workers,
            |(mut seed, (outcome, failure, midpoint, observations))| {
                let mut evaluate_limit = |u| evaluate(limit, u, observations);
                if flat && seed.state.g > 0. && nominal.flat_slope(seed.normal, cfg.start_radius) {
                    *midpoint =
                        seed.leave_plateau(nominal, cfg.start_radius, &mut evaluate_limit)?;
                }
                (*outcome, *failure) = if nominal.flat_slope(seed.normal, cfg.start_radius) {
                    (SearchOutcome::Cutoff, None)
                } else {
                    search(seed, nominal, cfg, kind, max_radius, &mut evaluate_limit)?
                };
                Ok(())
            },
        )?;
        let mut best = f64::INFINITY;
        let mut stalled = false;
        let mut outside = false;
        let mut violated = Vec::new();
        for (start, (result, failure, midpoint, observations)) in seeds.iter().zip(results) {
            let seed = &start.point;
            // A farther violation on a different ray can have the nearer
            // crossing. Keep each seed's observations in seed order.
            violations.extend(observations.into_iter().flatten());
            let unresolved = matches!(result, SearchOutcome::Unresolved);
            match result {
                SearchOutcome::Converged(point) if point.far_side() => {
                    violated.push((point, false));
                }
                SearchOutcome::Converged(point) => {
                    best = best.min(point.beta);
                    found.points.push(point);
                }
                SearchOutcome::OutsideRadius => outside = true,
                SearchOutcome::Cutoff => {
                    // Standalone callers also need to know about skipped tangents.
                    found.cutoff |= midpoint.is_none()
                        && (kind != SearchKind::Optimization || seed.state.g > 0.);
                }
                SearchOutcome::Unresolved => {}
            }
            if let Some(failed) = failure {
                violated.push((failed, false));
            }
            if let Some(mid) = midpoint {
                violated.push((mid, unresolved));
            } else if kind == SearchKind::Optimization && seed.state.g <= 0. {
                violated.push((seed.clone(), unresolved));
            } else if start.safe_probe {
                // A safe peak need not have a crossing. Any actual violation
                // seen during projection is still checked independently.
                found.stalled_probe |= unresolved;
            } else {
                stalled |= unresolved;
            }
        }
        if kind != SearchKind::Optimization {
            // A projection can cross nominal and converge on the wrong side.
            // Keep every failed start inside the best radius. Outside it,
            // check_violation probes just inside that radius, even if the
            // start overshot a failure band. Skip affine probes and rays
            // where the search already located a nearer crossing.
            for start in seeds {
                let seed = &start.point;
                let check = if seed.beta > best {
                    let covered =
                        found.points.iter().any(|p| {
                            p.limit == limit
                                && p.beta <= seed.beta
                                && seed.u.iter().zip(&p.u).all(|(s, u)| {
                                    (s * (p.beta / seed.beta) - u).abs() <= cfg.tolerance
                                })
                        });
                    !covered
                        && !seed
                            .state
                            .follows_tangent(nominal, &seed.u, cfg.start_radius)
                } else {
                    seed.state.g <= 0.
                };
                if check {
                    violated.push((seed.clone(), false));
                }
            }
        }
        // Check the tightest known bound first. Retain every direction,
        // including equal-radius corners, in seed order for ties.
        violated.sort_by(|(a, _), (b, _)| a.beta.total_cmp(&b.beta));
        let had_violation = !violated.is_empty();
        for (seed, unresolved) in violated {
            let mut observations = vec![None; starts.len()];
            let point = seed.check_violation(best, nominal, cfg, kind, max_radius, &mut |u| {
                evaluate(limit, u, &mut observations)
            })?;
            violations.extend(observations.into_iter().flatten());
            if let Some(point) = point {
                best = point.beta;
                found.points.push(point);
            } else {
                // A successful restart resolves only its own stalled start.
                stalled |= unresolved;
            }
        }
        if !best.is_finite() {
            if kind != SearchKind::Optimization || had_violation {
                return Err(error(format!("no converged MPP for limit {}", limit + 1)));
            }
            // A moving but always safe limit may have no root at all.
            // Other projections can still reveal a violation below.
            found.outside |= outside;
        } else {
            found.unresolved |= stalled;
        }
    }
    Ok(found)
}

pub(crate) fn evaluate_limits(
    p: &[f64],
    dimension: usize,
    cfg: &MppConfig,
    limit_states: impl Fn(&[f64], &[f64]) -> Result<Vec<LimitState>> + Sync,
) -> Result<MppReport> {
    evaluate_mpp(p, dimension, cfg, SearchKind::Optimization, &limit_states)
}

type LimitProbe<'a> = dyn Fn(&[f64], &[f64]) -> Result<Vec<LimitState>> + Sync + 'a;

// Hold each limit fixed through projection and line search. A violation
// bounds its distance from above, even if the probe has no usable tangent.
fn evaluate_mpp(
    p: &[f64],
    dimension: usize,
    cfg: &MppConfig,
    kind: SearchKind,
    limit_states: &LimitProbe<'_>,
) -> Result<MppReport> {
    cfg.validate(dimension, p)?;
    let nominal = limit_states(&vec![0.; dimension], p)?;
    if nominal.is_empty() {
        return Err(error("MPP search requires at least one limit"));
    }
    let normals = nominal
        .iter()
        .map(|s| s.normal(dimension, p.len()))
        .collect::<Result<Vec<_>>>()?;
    if nominal.iter().any(|s| s.g <= 0.) {
        return Err(error("MPP search requires a strictly safe nominal design"));
    }
    let probe = |u: &mut [f64], corner: bool| {
        let mut beta = norm(u);
        if !beta.is_finite() {
            return Err(error("non-finite MPP draw"));
        }
        let states = match limit_states(u, p) {
            // A corner can be outside the circuit's operating range.
            // Keep its direction and require a solve at the requested radius.
            Err(_) if corner && beta > cfg.start_radius => {
                let scale = (cfg.start_radius / beta).next_down();
                for x in u.iter_mut() {
                    *x *= scale;
                }
                beta = norm(u);
                limit_states(u, p)?
            }
            result => result?,
        };
        if states.len() != nominal.len() {
            return Err(error("inconsistent MPP limit count"));
        }
        Ok((beta, states))
    };
    let starts = initial_points(&nominal, &normals, dimension, cfg, kind, probe)?;
    if dimension > MAX_CORNER_DIMENSION {
        if let Some(i) = starts.iter().position(Vec::is_empty) {
            return Err(error(format!(
                "MPP limit {} remains flat after axis probes, cannot check corners above {MAX_CORNER_DIMENSION} random parameters",
                i + 1
            )));
        }
    }
    let evaluate =
        |limit: usize, mut u: Vec<f64>, observations: &mut [Option<Point>]| -> Result<Point> {
            let (beta, mut states) = probe(&mut u, false)?;
            for (i, state) in states.iter().enumerate() {
                if i == limit {
                    continue;
                }
                let normal = state.normal(dimension, p.len())?;
                // Keep the nearest violation of each other limit for this seed.
                if state.g <= 0. && observations[i].as_ref().is_none_or(|old| beta < old.beta) {
                    observations[i] = Some(Point {
                        limit: i,
                        beta,
                        u: u.clone(),
                        normal,
                        state: state.clone(),
                    });
                }
            }
            let state = states.swap_remove(limit);
            let normal = state.normal(dimension, p.len())?;
            Ok(Point {
                limit,
                u,
                beta,
                state,
                normal,
            })
        };

    // Avoid solves thousands of sigma out on weak tangents when another
    // limit already determines beta. If the cap excluded every candidate,
    // reuse the same probes and find the actual distance without a cap.
    let mut max_radius = match kind {
        SearchKind::Standalone | SearchKind::Sorm => f64::INFINITY,
        SearchKind::Optimization => 8. * cfg.start_radius.max(1.),
    };
    // Both passes append to the same list. An uncapped step can jump over
    // a failure band that a backtrack on the capped pass landed inside.
    let mut violations = Vec::new();
    let mut run = |radius| {
        search_starts(
            &starts,
            &nominal,
            cfg,
            kind,
            radius,
            &evaluate,
            &mut violations,
        )
    };
    let mut found = run(max_radius)?;
    if found.points.is_empty() && found.outside {
        max_radius = f64::INFINITY;
        found = run(max_radius)?;
    }
    // A restart can itself expose another violated limit. Check distinct
    // probes, including those beyond the start radius, nearest first.
    let mut checked = vec![Vec::<Vec<f64>>::new(); nominal.len()];
    let mut round = 0;
    while !violations.is_empty() {
        round += 1;
        violations.sort_by(|a, b| {
            a.limit
                .cmp(&b.limit)
                .then_with(|| a.beta.total_cmp(&b.beta))
        });
        for failed in std::mem::take(&mut violations) {
            let i = failed.limit;
            if checked[i]
                .iter()
                .any(|u| distance(u, &failed.u) <= cfg.tolerance)
            {
                continue;
            }
            if round > cfg.max_iterations {
                return Err(error("unresolved MPP cross-check"));
            }
            checked[i].push(failed.u.clone());
            let best = found
                .points
                .iter()
                .filter(|p| p.limit == i)
                .map(|p| p.beta)
                .fold(f64::INFINITY, f64::min);
            let mut observations = vec![None; nominal.len()];
            if let Some(point) =
                failed.check_violation(best, &nominal[i], cfg, kind, max_radius, &mut |u| {
                    evaluate(i, u, &mut observations)
                })?
            {
                found.points.push(point);
            }
            violations.extend(observations.into_iter().flatten());
        }
    }
    let mut points = found.points;
    points.sort_by(|a, b| a.beta.total_cmp(&b.beta));
    let best = points.first().ok_or_else(|| error(NO_MPP_BOUNDARY))?;
    let beta = best.beta;
    let mut nearest: Vec<&Point> = Vec::new();
    for point in &points {
        if point.beta - beta > cfg.delta_beta_tol {
            break;
        }
        // Distinct limits can share a shift but have different design gradients.
        if !nearest.iter().any(|other| {
            other.limit == point.limit && distance(&other.u, &point.u) <= 64. * cfg.tolerance
        }) {
            nearest.push(point);
        }
    }
    let modes = nearest
        .into_iter()
        .map(Point::mode)
        .collect::<Result<Vec<_>>>()?;
    let alpha: Vec<_> = best.u.iter().map(|u| u / beta).collect();
    let unsearched_limits: Vec<_> = (0..nominal.len())
        .filter(|&i| !points.iter().any(|point| point.limit == i))
        .collect();
    let mut observations = vec![None; nominal.len()];
    let principal_curvatures = curvatures(best, &alpha, cfg.curvature_step, &mut |u| {
        evaluate(best.limit, u, &mut observations)
    })?;
    for &i in &unsearched_limits {
        if observations[i].is_some() {
            return Err(error(format!(
                "MPP curvature probe violated limit {} without a measured boundary",
                i + 1
            )));
        }
    }
    let pf_form = normal_tail(beta);
    let factors: Vec<_> = principal_curvatures.iter().map(|k| 1. + beta * k).collect();
    if !all_finite(&factors) {
        return Err(error("non-finite Breitung factor"));
    }
    let min_factor = factors.first().copied().unwrap_or(1.);
    let regime = if min_factor <= cfg.curvature_floor {
        MppRegime::SingularCurvatureFallback { min_factor }
    } else if modes.len() > 1 {
        MppRegime::MultiMppSubgradient
    } else if found.unresolved {
        return Err(error(
            "unresolved HL-RF start at an apparently isolated MPP",
        ));
    } else {
        MppRegime::Smooth
    };
    let smooth = regime == MppRegime::Smooth;
    let breitung_factor = if smooth {
        let factor = (-0.5 * factors.iter().map(|x| x.ln()).sum::<f64>()).exp();
        if !factor.is_finite() || factor == 0. || pf_form * factor > 1. {
            return Err(error("unrepresentable Breitung correction"));
        }
        Some(factor)
    } else {
        None
    };
    Ok(MppReport {
        beta,
        u_star: best.u.clone(),
        grad_u_importance: alpha.iter().map(|a| a * a).collect(),
        alpha,
        pf_form,
        principal_curvatures,
        breitung_factor,
        pf_sorm_breitung: breitung_factor.map(|factor| pf_form * factor),
        regime,
        recommend_mfis: !smooth
            || found.cutoff
            || found.stalled_probe
            || !unsearched_limits.is_empty(),
        skipped_flat_start: found.cutoff,
        stalled_probe: found.stalled_probe,
        unsearched_limits,
        grad_beta_wrt_p: smooth.then(|| modes[0].grad_beta_wrt_p.clone()),
        culprits: rank(p, &modes)?,
        subgradient_bundle: if modes.len() > 1 { modes } else { Vec::new() },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, CircuitBuilder, DcMismatchParameter, Source, GROUND};

    // Four sections of a loaded resistor ladder feeding a diode reference.
    // First four values are series resistances, last four shunts, all in kOhm.
    const DESIGN: [f64; 8] = [0.35, 0.45, 0.30, 0.40, 6., 8., 9., 7.];
    const SIGMA: [f64; 4] = [0.035, 0.040, 0.050, 0.045];

    fn diode_reference(u: &[f64], p: &[f64]) -> Result<LimitState> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-16, 1e-13)?;
        let nodes = ["vdd", "a", "b", "c", "ref"].map(|name| b.node(name));
        b.voltage(nodes[0], GROUND, Source::Dc(1.2));
        let mut parameters = Vec::new();
        let mut draws = Vec::new();
        let mut scales = Vec::new();
        for (i, &design) in p.iter().enumerate() {
            let name = format!("r{i}");
            let (from, to, scale) = if i < u.len() {
                let scale = 1e3 * (SIGMA[i] * u[i]).exp();
                draws.push([(i, design * scale * SIGMA[i])]);
                (nodes[i], nodes[i + 1], scale)
            } else {
                (nodes[i - u.len() + 1], GROUND, 1e3)
            };
            b.resistor(from, to, design * scale);
            b.record_sens_primitive(&name, 'r', None);
            parameters.push(DcMismatchParameter::Primitive(name));
            scales.push(scale);
        }
        b.diode(nodes[4], GROUND, 1e-13, 0.026);
        let dc = b.build()?.dc_mismatch_projected(
            (nodes[4], GROUND),
            &parameters,
            &draws,
            None,
            &Backend::Sparse,
        )?;
        // One DC adjoint supplies both sets of partials. dR/dp includes
        // the realized log-normal multiplier at fixed standardized draw.
        Ok(LimitState {
            g: dc.output - 0.55109,
            grad_u: dc.factors.iter().map(|f| f.sensitivity).collect(),
            grad_p: dc
                .parameters
                .iter()
                .zip(scales)
                .map(|(r, s)| r.derivative * s)
                .collect(),
        })
    }

    fn reference(p: &[f64], workers: usize) -> Result<MppReport> {
        let cfg = MppConfig {
            workers,
            ..Default::default()
        };
        evaluate_with_grad_and_culprits(p, SIGMA.len(), &cfg, diode_reference)
    }

    #[test]
    fn nonlinear_diode_dc_six_sigma_richardson_and_ascent() -> Result<()> {
        let r = reference(&DESIGN, 1)?;
        assert_eq!(r.regime, MppRegime::Smooth);
        assert!(!r.recommend_mfis);
        assert!((6.0..6.02).contains(&r.beta), "beta = {}", r.beta);
        assert!((r.grad_u_importance.iter().sum::<f64>() - 1.).abs() < 1e-14);
        assert!(r.grad_u_importance.iter().all(|&x| x > 0.));
        assert!(diode_reference(&r.u_star, &DESIGN)?.g.abs() < 1e-12);
        assert_eq!(r.principal_curvatures.len(), 3);
        assert!(r.pf_sorm_breitung.unwrap() > 0.);
        let gradient = r.grad_beta_wrt_p.unwrap();
        assert_eq!(gradient.len(), DESIGN.len());
        let mut peak = 0_f64;
        for (i, &derivative) in gradient.iter().enumerate() {
            // Re-optimize beta for all four perturbations of each design
            // value. This oracle uses only distances, never the p partials.
            let beta = |delta: f64| -> Result<f64> {
                let mut p = DESIGN;
                p[i] += delta;
                Ok(reference(&p, 1)?.beta)
            };
            let central = |h: f64| -> Result<f64> { Ok((beta(h)? - beta(-h)?) / (2. * h)) };
            let h = 1e-3 * DESIGN[i];
            let oracle = (4. * central(h / 2.)? - central(h)?) / 3.;
            assert!(oracle.abs() > 0.);
            let relative = (derivative - oracle).abs() / oracle.abs();
            assert!(
                relative <= 1e-4,
                "R{i} adjoint={derivative} oracle={oracle} relative={relative}"
            );
            peak = peak.max(relative);
        }
        let mut improved = DESIGN;
        let step = 0.001 / norm(&gradient);
        for (x, derivative) in improved.iter_mut().zip(&gradient) {
            *x += step * derivative;
        }
        let after = reference(&improved, 1)?;
        eprintln!(
            "diode DC, 8 parameters, 4 draws, peak relative error {peak:.3e}, beta {} -> {}",
            r.beta, after.beta
        );
        assert!(after.beta > r.beta);
        assert!(after.pf_form < r.pf_form);
        Ok(())
    }

    #[test]
    fn nonlinear_limit_can_be_farther_by_tangent_at_every_start() -> Result<()> {
        // At every seed the exponential tangent is at least 2*(exp(1.75)-1)
        // sigma away. The linear limit looks closer but fails at 6.5 vs 4.
        let cfg = MppConfig {
            start_radius: 0.5,
            ..Default::default()
        };
        let report = evaluate_limits(&[0., 0.], 2, &cfg, |u, p| {
            let current = ((u[1] + p[1] - 4.) / 2.).exp();
            Ok(vec![
                LimitState {
                    g: 6.5 + p[0] + u[0],
                    grad_u: vec![1., 0.],
                    grad_p: vec![1., 0.],
                },
                LimitState {
                    g: 1. - current,
                    grad_u: vec![0., -current / 2.],
                    grad_p: vec![0., -current / 2.],
                },
            ])
        })?;
        assert!((report.beta - 4.).abs() <= cfg.tolerance);
        assert_eq!(report.grad_beta_wrt_p.unwrap(), [0., -1.]);
        Ok(())
    }

    #[test]
    fn flat_limits_share_corners_and_fail_closed_above_six_draws() -> Result<()> {
        use std::sync::atomic::{AtomicUsize, Ordering};

        let corners = AtomicUsize::new(0);
        let cfg = MppConfig {
            workers: 4,
            ..Default::default()
        };
        let run = |n| {
            evaluate_limits(&[4.], n, &cfg, |u, p| {
                if u.iter().all(|v| v.abs() == cfg.start_radius) {
                    corners.fetch_add(1, Ordering::Relaxed);
                }
                let state = |margin, slope| {
                    let mut grad_u = vec![0.; n];
                    grad_u[0] = slope;
                    LimitState {
                        g: margin + slope * u[0],
                        grad_u,
                        grad_p: vec![1.],
                    }
                };
                // Roundoff in an otherwise constant response should not
                // start a projection to a boundary trillions of sigma away.
                Ok(vec![state(p[0], -1.), state(1., 1e-14), state(1e-12, 0.)])
            })
        };
        let report = run(6)?;
        assert_eq!(report.beta, 4.);
        assert_eq!(report.unsearched_limits, [1, 2]);
        assert_eq!(corners.load(Ordering::Relaxed), 64);
        let message = run(7).unwrap_err().to_string();
        assert!(
            message.contains("limit 2") && message.contains("flat") && message.contains("corners")
        );
        assert_eq!(corners.into_inner(), 64);
        Ok(())
    }

    #[test]
    fn a_changed_corner_can_bracket_a_boundary_between_two_flat_regions() -> Result<()> {
        // Only the (+6,-6) corner crosses the ramp, ending on a second
        // plateau with zero slope. Its midpoint is still on the first one.
        let report = evaluate_limits(&[8.], 2, &MppConfig::default(), |u, p| {
            let x = p[0] - u[0] + u[1];
            let slope = if x.abs() < 1.5 { 1. } else { 0. };
            Ok(vec![LimitState {
                g: x.clamp(-1.5, 1.5),
                grad_u: vec![-slope, slope],
                grad_p: vec![slope],
            }])
        })?;
        assert!(distance(&report.u_star, &[4., -4.]) < 1e-10);
        Ok(())
    }

    #[test]
    fn a_flat_violated_corner_can_hide_a_crossing_closer_than_the_axis_mpp() -> Result<()> {
        // All axis starts project to -7. The (+6,+6) corner is farther
        // than that, but its ray crosses the other boundary at (4,4).
        let report = evaluate_limits(&[7.], 2, &MppConfig::default(), |u, p| {
            let x = 8. - u[0] - u[1];
            let ramp = 20. * x.clamp(-1., 1.);
            Ok(vec![if p[0] + u[0] < ramp {
                LimitState {
                    g: p[0] + u[0],
                    grad_u: vec![1., 0.],
                    grad_p: vec![1.],
                }
            } else {
                LimitState {
                    g: ramp,
                    grad_u: vec![if x.abs() < 1. { -20. } else { 0. }; 2],
                    grad_p: vec![0.],
                }
            }])
        })?;
        assert!(distance(&report.u_star, &[4., 4.]) <= 1e-10);
        Ok(())
    }

    #[test]
    fn a_violated_corner_is_bounded_by_its_ray_crossing() {
        // The axes lead to (-7,0). The first violated corner (-6,-6)
        // crosses beyond 7 sigma, but (+6,+6) jumps at (4,4). Neither
        // the flat nor the leaky failed branch has a root near that jump.
        for leak in [0., 1e-3] {
            let result = evaluate_limits(&[7.], 2, &MppConfig::default(), |u, p| {
                let sum = u[0] + u[1];
                let (g, grad_u) = if sum >= 8. {
                    (-1. - leak * u[0], vec![-leak, 0.])
                } else if 10.5 + sum < p[0] + u[0] {
                    (10.5 + sum, vec![1., 1.])
                } else {
                    (p[0] + u[0], vec![1., 0.])
                };
                Ok(vec![LimitState {
                    g,
                    grad_u,
                    grad_p: vec![1.],
                }])
            });
            match result {
                Ok(r) => assert!(
                    r.beta <= 32_f64.sqrt() + 1e-9,
                    "leak={leak}, beta={}",
                    r.beta
                ),
                Err(e) => assert!(e.to_string().contains("within the violated probe"), "{e}"),
            }
        }
    }

    #[test]
    fn a_failed_corner_is_retried_on_the_requested_sphere() -> Result<()> {
        let report = evaluate_limits(&[8.], 2, &MppConfig::default(), |u, p| {
            let x = p[0] - u[0] - u[1];
            if x < -2. {
                return Err(error("corner did not converge"));
            }
            let slope = if x < 1. { 1. } else { 0. };
            Ok(vec![LimitState {
                g: x.min(1.),
                grad_u: vec![-slope; 2],
                grad_p: vec![slope],
            }])
        })?;
        assert!(distance(&report.u_star, &[4., 4.]) <= 1e-10);
        Ok(())
    }

    #[test]
    fn standalone_sensitivities_do_not_probe_corners_in_cutoff() -> Result<()> {
        let report = evaluate_with_grad_and_culprits(&[4.], 2, &MppConfig::default(), |u, p| {
            let x = u[0] + u[1];
            let slope = if x > -10. { 1. } else { 0. };
            Ok(LimitState {
                g: p[0] - x.max(-10.),
                grad_u: vec![-slope; 2],
                grad_p: vec![1.],
            })
        })?;
        assert!(distance(&report.u_star, &[2., 2.]) <= 1e-10);
        Ok(())
    }

    #[test]
    fn standalone_flags_a_violated_seed_with_a_negligible_slope() -> Result<()> {
        // The nominal and negative axis projections find +4, but at +6
        // the response has saturated beyond the limit.
        let report = evaluate_with_grad_and_culprits(&[4.], 1, &MppConfig::default(), |u, p| {
            let x = u[0];
            Ok(LimitState {
                g: p[0] - x.min(5.) - 1e-14 * (x - 5.).max(0.),
                grad_u: vec![if x > 5. { -1e-14 } else { -1. }],
                grad_p: vec![1.],
            })
        })?;
        assert_eq!(report.beta, 4.);
        assert!(report.skipped_flat_start && report.recommend_mfis);
        Ok(())
    }

    #[test]
    fn a_stalled_safe_corner_warns_without_invalidating_the_axis_mpp() -> Result<()> {
        let cfg = MppConfig {
            max_iterations: 1,
            ..Default::default()
        };
        // Only (+6,+6) departs from the plane. Its projection needs
        // another step, while the other starts reach (-10,0) directly.
        let report = evaluate_limits(&[10.], 2, &cfg, |u, p| {
            let excess = (u[0] + u[1] - 9.).max(0.);
            Ok(vec![LimitState {
                g: p[0] + u[0] + excess * excess,
                grad_u: vec![1. + 2. * excess, 2. * excess],
                grad_p: vec![1.],
            }])
        })?;
        assert_eq!(report.u_star, [-10., 0.]);
        assert!(report.stalled_probe && report.recommend_mfis);
        assert!(!report.skipped_flat_start);
        Ok(())
    }

    #[test]
    fn a_stalled_search_is_distinct_from_a_flat_start() {
        let cfg = MppConfig {
            max_iterations: 1,
            ..Default::default()
        };
        // Nominal converges in one step. The negative axis is flat and
        // the positive axis needs a second step to reach the same boundary.
        let failure = evaluate_limits(&[4.], 1, &cfg, |u, p| {
            let x = u[0];
            let excess = (x - 5.).max(0.);
            Ok(vec![LimitState {
                g: p[0] - x.max(-5.) - excess * excess,
                grad_u: vec![if x < -5. { 0. } else { -1. - 2. * excess }],
                grad_p: vec![1.],
            }])
        })
        .unwrap_err();
        assert!(
            failure.to_string().contains("unresolved HL-RF"),
            "{failure}"
        );
    }

    #[test]
    fn a_violated_probe_recovers_a_ramp_too_narrow_for_plateau_probes() -> Result<()> {
        // The first 24 bisections all land on a plateau. Neither the
        // nominal point nor an axis probe can start a projection.
        let report = evaluate_limits(&[4.], 1, &MppConfig::default(), |u, p| {
            let x = p[0] - u[0];
            let slope = if x.abs() < 1e-8 { 1. } else { 1e-24 };
            Ok(vec![LimitState {
                g: x.clamp(-1e-8, 1e-8),
                grad_u: vec![-slope],
                grad_p: vec![slope],
            }])
        })?;
        assert!((report.beta - 4.).abs() <= 1e-10);
        assert!(!report.skipped_flat_start);
        Ok(())
    }

    #[test]
    fn a_farther_mpp_cannot_override_the_nearest_violated_extra_start() {
        let cfg = MppConfig {
            extra_starts: vec![vec![3.]],
            ..Default::default()
        };
        // The second limit jumps to zero at +3. Even a restart on the
        // safe side of the jump projects back to -5. Neither that MPP
        // nor the first limit's nearer MPP can resolve the violation.
        let failure = evaluate_limits(&[5.], 1, &cfg, |u, p| {
            let cutoff = u[0] >= 3.;
            Ok(vec![
                LimitState {
                    g: 2. - u[0],
                    grad_u: vec![-1.],
                    grad_p: vec![0.],
                },
                LimitState {
                    g: if cutoff { 0. } else { p[0] + u[0] },
                    grad_u: vec![if cutoff { 1e-14 } else { 1. }],
                    grad_p: vec![1.],
                },
            ])
        })
        .unwrap_err()
        .to_string();
        assert!(
            failure.contains("limit 2") && failure.contains("violated probe at 3 sigma"),
            "{failure}"
        );
    }

    #[test]
    fn a_restart_on_the_far_side_bisects_its_own_ray() -> Result<()> {
        // Restarting at (0,18.5) projects to (-3,0.5), then (4,0).
        // The intermediate violation exposes the boundary at x = -2.5.
        // The farther endpoint exposes the nearer boundary at x = 2.
        let mut evaluate = |u: Vec<f64>| {
            let (x, y) = (u[0], u[1]);
            let band = if x < 3. {
                (2. - x, [-1., 0.])
            } else {
                (x - 4., [1., 0.])
            };
            let left = if 2. * (x + 2.5) > 0.1 * (x - 4.) {
                (2. * (x + 2.5), [2., 0.])
            } else {
                (0.1 * (x - 4.), [0.1, 0.])
            };
            let (g, grad_u) = [band, left, (18.5 + 6. * x - y, [6., -1.])]
                .into_iter()
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .unwrap();
            Ok(Point {
                limit: 0,
                beta: norm(&u),
                u,
                normal: norm(&grad_u),
                state: LimitState {
                    g,
                    grad_u: grad_u.to_vec(),
                    grad_p: vec![1.],
                },
            })
        };
        let point = evaluate(vec![0., 18.5])?.check_violation(
            f64::INFINITY,
            &evaluate(vec![0., 0.])?.state,
            &MppConfig::default(),
            SearchKind::Optimization,
            48.,
            &mut evaluate,
        )?;
        assert!(distance(&point.unwrap().u, &[2., 0.]) <= 1e-10);
        Ok(())
    }

    #[test]
    fn a_search_keeps_a_nearer_violation_after_converging_farther_out() -> Result<()> {
        // Failure bands are [2, 3.25] and [3.5, infinity). The nominal
        // tangent hits 3. With cutoff the search backtracks to 1.5. Both
        // 3 and 1.5 project to 3.5, so only the trial at 3 exposes 2.
        for cutoff in [false, true] {
            let report = evaluate_limits(&[3.], 1, &MppConfig::default(), |u, p| {
                let x = u[0];
                let (g, slope) = if x <= 0.5 {
                    (1.2 * (p[0] - x), -1.2)
                } else if x <= 1.5 || x >= 3.375 {
                    (3.5 - x, -1.)
                } else if x <= 2.3 {
                    (4. * (2. - x), -4.)
                } else if x <= 3.125 {
                    (x - 3.5, 1.)
                } else {
                    (3. * (x - 3.25), 3.)
                };
                let (g, slope) = if cutoff && g < -0.25 {
                    (-0.25, 0.)
                } else {
                    (g, slope)
                };
                Ok(vec![LimitState {
                    g,
                    grad_u: vec![slope],
                    grad_p: vec![1.],
                }])
            })?;
            assert!((report.beta - 2.).abs() <= 1e-10, "cutoff={cutoff}");
        }
        Ok(())
    }

    #[test]
    fn an_uncapped_search_backtracks_on_distant_solve_errors() -> Result<()> {
        // Both limits exceed the cap. A zero width at -25 sigma blocks
        // the first projection, but the second limit is reachable at +80.
        let report = evaluate_limits(&[1.], 1, &MppConfig::default(), |u, p| {
            if u[0] <= -25. {
                return Err(error("nonpositive width"));
            }
            Ok([1., -1.]
                .into_iter()
                .map(|slope| LimitState {
                    g: 80. * p[0] + slope * u[0],
                    grad_u: vec![slope],
                    grad_p: vec![80.],
                })
                .collect())
        })?;
        assert_eq!(report.u_star, [80.]);
        Ok(())
    }

    #[test]
    fn all_distant_limits_are_compared_again_without_the_cap() -> Result<()> {
        let report = evaluate_limits(&[1.], 1, &MppConfig::default(), |u, p| {
            let v = p[0] + 0.005 * u[0];
            Ok(vec![
                LimitState {
                    g: 2. - v,
                    grad_u: vec![-0.005],
                    grad_p: vec![-1.],
                },
                LimitState {
                    g: v - 0.5,
                    grad_u: vec![0.005],
                    grad_p: vec![1.],
                },
            ])
        })?;
        assert!((report.beta - 100.).abs() <= 1e-10);
        assert_eq!(report.grad_beta_wrt_p.unwrap(), [200.]);
        Ok(())
    }

    #[test]
    fn a_weak_safe_limit_does_not_require_a_solve_at_ten_thousand_sigma() -> Result<()> {
        let report = evaluate_limits(&[5.], 1, &MppConfig::default(), |u, p| {
            assert!(u[0].abs() <= 50., "far trial at {u:?}");
            Ok(vec![
                LimitState {
                    g: 1. - 1e-4 * u[0],
                    grad_u: vec![-1e-4],
                    grad_p: vec![0.],
                },
                LimitState {
                    g: p[0] - u[0],
                    grad_u: vec![-1.],
                    grad_p: vec![1.],
                },
            ])
        })?;
        assert_eq!(report.beta, 5.);
        Ok(())
    }

    #[test]
    fn another_limit_can_fail_at_the_selected_mpp_beyond_the_start_radius() -> Result<()> {
        let run = |workers| {
            let cfg = MppConfig {
                workers,
                ..Default::default()
            };
            evaluate_limits(&[6.5], 2, &cfg, |u, p| {
                let r = 0.5_f64.sqrt();
                let s = r * (u[0] + u[1]);
                let band = (s - 6.4).abs() - 0.8;
                let d = if band.abs() < 0.5 {
                    r * (s - 6.4).signum()
                } else {
                    0.
                };
                Ok(vec![
                    LimitState {
                        g: p[0] - s,
                        grad_u: vec![-r; 2],
                        grad_p: vec![1.],
                    },
                    LimitState {
                        g: band.clamp(-0.5, 0.5),
                        grad_u: vec![d; 2],
                        grad_p: vec![0.],
                    },
                ])
            })
        };
        let report = run(1)?;
        assert!((report.beta - 5.6).abs() <= 1e-10, "{}", report.beta);
        assert_eq!(report.grad_beta_wrt_p.unwrap(), [0.]);
        let parallel = run(4)?;
        assert_eq!(report.beta.to_bits(), parallel.beta.to_bits());
        assert_eq!(report.u_star, parallel.u_star);
        Ok(())
    }

    fn failure_band(x: f64, center: f64, half_width: f64) -> LimitState {
        let g = (x - center).abs() - half_width;
        let slope = if g.abs() < 0.05 {
            (x - center).signum()
        } else {
            0.
        };
        LimitState {
            g: g.clamp(-0.05, 0.05),
            grad_u: vec![slope],
            grad_p: vec![0.],
        }
    }

    #[test]
    fn only_the_other_limits_projection_reveals_the_failure_band() -> Result<()> {
        // In one draw the only starts are 0 and ±6, all on the same safe
        // plateau. Only the linear limit's projection to 6.5 sees failure.
        // With a distant projection the capped pass sees [20, 50] but
        // the uncapped retry steps straight to 1000 and misses it.
        for (target, center, width, expected) in [(6.5, 6.5, 0.4, 6.1), (1000., 35., 15., 20.)] {
            let run = |workers| {
                let cfg = MppConfig {
                    workers,
                    ..Default::default()
                };
                evaluate_limits(&[target], 1, &cfg, |u, p| {
                    Ok(vec![
                        LimitState {
                            g: p[0] - u[0],
                            grad_u: vec![-1.],
                            grad_p: vec![1.],
                        },
                        failure_band(u[0], center, width),
                    ])
                })
            };
            let report = run(1)?;
            assert!((report.beta - expected).abs() <= 1e-10, "{}", report.beta);
            assert_eq!(report.grad_beta_wrt_p.unwrap(), [0.]);
            assert!(report.unsearched_limits.is_empty());
            assert_eq!(report.beta.to_bits(), run(4)?.beta.to_bits());
        }
        Ok(())
    }

    #[test]
    fn a_farther_cross_limit_violation_can_have_the_nearer_crossing() -> Result<()> {
        // The seeds project to +7 and -8. The second limit first fails
        // at +6.8 and -6.2 respectively, beyond the safe axis starts.
        let report = evaluate_limits(&[7.], 1, &MppConfig::default(), |u, p| {
            let x = u[0];
            Ok(vec![
                LimitState {
                    g: (p[0] - x).min(p[0] + 1. + x),
                    grad_u: vec![if x < -0.5 { 1. } else { -1. }],
                    grad_p: vec![1.],
                },
                if x < 0. {
                    failure_band(x, -8., 1.8)
                } else {
                    failure_band(x, 7., 0.2)
                },
            ])
        })?;
        assert!((report.u_star[0] + 6.2).abs() <= 1e-10);
        Ok(())
    }

    #[test]
    fn a_safe_change_seen_only_during_projection_warns_without_a_boundary() -> Result<()> {
        let report = evaluate_limits(&[4.], 1, &MppConfig::default(), |u, p| {
            Ok(vec![
                LimitState {
                    g: p[0] - u[0],
                    grad_u: vec![-1.],
                    grad_p: vec![1.],
                },
                // Flat at 0 and ±6, smaller but still safe at +4.
                LimitState {
                    g: 1. + (u[0] - 4.).powi(2).min(1.),
                    grad_u: vec![if (u[0] - 4.).abs() < 1. {
                        2. * (u[0] - 4.)
                    } else {
                        0.
                    }],
                    grad_p: vec![0.],
                },
            ])
        })?;
        assert_eq!(report.beta, 4.);
        assert_eq!(report.unsearched_limits, [1]);
        assert!(report.recommend_mfis);
        Ok(())
    }

    #[test]
    fn cross_checks_recover_both_flat_and_sloped_limits_inside_the_sphere() -> Result<()> {
        // All sphere and corner probes miss the narrow band around +4.
        // With a nominal slope, the second limit also has an MPP at -8.
        for sloped in [false, true] {
            let report = evaluate_limits(&[4.], 1, &MppConfig::default(), |u, p| {
                let x = u[0];
                let band = (x - 4.).abs() - 0.2;
                let (g, slope) = if sloped && x < 3. {
                    (8. + x, 1.)
                } else if band.abs() < 0.1 {
                    (band, (x - 4.).signum())
                } else {
                    (band.clamp(-0.1, 0.1), 0.)
                };
                Ok(vec![
                    LimitState {
                        g: p[0] - x,
                        grad_u: vec![-1.],
                        grad_p: vec![1.],
                    },
                    LimitState {
                        g,
                        grad_u: vec![slope],
                        grad_p: vec![0.],
                    },
                ])
            })?;
            assert!((report.beta - 3.8).abs() <= 1e-10);
            assert!(report.unsearched_limits.is_empty());
        }
        Ok(())
    }

    #[test]
    fn leaving_a_safe_plateau_keeps_a_violated_midpoint() -> Result<()> {
        // At +6 the margin is safe. The first midpoint at +3 fails with
        // g = -1, but its weak tangent can send the search to -15.
        for leak in [0.001, 0.] {
            let report = evaluate_limits(&[1.], 1, &MppConfig::default(), |u, _| {
                let x = u[0];
                let (g, slope) = if x < -5. {
                    (1. + 0.1 * (x + 5.), 0.1)
                } else if x <= 2. {
                    (1., 0.)
                } else if x < 2.2 {
                    (1. - 10. * (x - 2.), -10.)
                } else if x <= 4. {
                    (-1. - leak * (x - 3.), -leak)
                } else if x < 4.2 {
                    (-1. + 15. * (x - 4.), 15.)
                } else {
                    (2., 0.)
                };
                Ok(vec![LimitState {
                    g,
                    grad_u: vec![slope],
                    grad_p: vec![0.],
                }])
            })?;
            assert!(
                (report.u_star[0] - 2.1).abs() <= 1e-10,
                "{}",
                report.u_star[0]
            );
        }
        Ok(())
    }

    #[test]
    fn a_distant_projection_can_leave_cutoff_beyond_the_requested_radius() -> Result<()> {
        let report = evaluate_limits(&[12.], 1, &MppConfig::default(), |u, p| {
            let overdrive = (u[0] - 8.).max(0.);
            Ok(vec![
                LimitState {
                    g: p[0] - u[0],
                    grad_u: vec![-1.],
                    grad_p: vec![1.],
                },
                LimitState {
                    g: 25. - overdrive * overdrive,
                    grad_u: vec![-2. * overdrive],
                    grad_p: vec![0.],
                },
            ])
        })?;
        assert_eq!(report.beta, 12.);
        Ok(())
    }

    #[test]
    fn separate_limits_keep_distinct_gradients_at_the_same_shift() -> Result<()> {
        // Both failure surfaces meet at u = 4. Moving the design improves
        // one margin at the expense of the other, even at this shared shift.
        let report = evaluate_limits(&[0.], 1, &MppConfig::default(), |u, p| {
            Ok([1., -1.]
                .into_iter()
                .map(|sign| LimitState {
                    g: 4. + sign * p[0] - u[0],
                    grad_u: vec![-1.],
                    grad_p: vec![sign],
                })
                .collect())
        })?;
        assert_eq!(report.beta, 4.);
        assert_eq!(report.regime, MppRegime::MultiMppSubgradient);
        let modes = &report.subgradient_bundle;
        assert_eq!(modes.len(), 2);
        assert_eq!(modes[0].grad_beta_wrt_p, [1.]);
        assert_eq!(modes[1].grad_beta_wrt_p, [-1.]);
        Ok(())
    }

    #[test]
    fn competing_modes_return_clarke_generators_including_tolerance_boundary() -> Result<()> {
        let tol = 1. / 1024.;
        let cfg = MppConfig {
            delta_beta_tol: tol,
            ..Default::default()
        };
        let solve = |gap| {
            evaluate_with_grad_and_culprits(&[6., 6. + gap], 2, &cfg, |u, p| {
                let a = p[0] - u[0];
                let b = p[1] - u[1];
                Ok(if a <= b {
                    LimitState {
                        g: a,
                        grad_u: vec![-1., 0.],
                        grad_p: vec![1., 0.],
                    }
                } else {
                    LimitState {
                        g: b,
                        grad_u: vec![0., -1.],
                        grad_p: vec![0., 1.],
                    }
                })
            })
        };
        for gap in [0., tol] {
            let r = solve(gap)?;
            assert_eq!(r.regime, MppRegime::MultiMppSubgradient);
            assert!(r.recommend_mfis);
            assert_eq!(r.grad_beta_wrt_p, None);
            assert_eq!(r.pf_sorm_breitung, None);
            assert_eq!(r.subgradient_bundle.len(), 2);
            let modes = &r.subgradient_bundle;
            assert_eq!(modes[0].u_star, [6., 0.]);
            assert_eq!(modes[1].u_star, [0., 6. + gap]);
            assert_eq!(modes[0].grad_beta_wrt_p, [1., 0.]);
            assert_eq!(modes[1].grad_beta_wrt_p, [0., 1.]);
            assert_eq!(r.culprits[0].parameter_index, usize::from(gap > 0.));
        }
        let isolated = solve(2. * tol)?;
        assert_eq!(isolated.regime, MppRegime::Smooth);
        assert_eq!(isolated.grad_beta_wrt_p.unwrap(), [1., 0.]);
        assert!(isolated.subgradient_bundle.is_empty());
        Ok(())
    }

    #[test]
    fn singular_curvature_never_divides_by_vanishing_factor() -> Result<()> {
        let cfg = MppConfig::default();
        for gap in [0., 1e-8] {
            let k = (gap - 1.) / 6.;
            let r = evaluate_with_grad_and_culprits(&[6.], 2, &cfg, |u, p| {
                Ok(LimitState {
                    g: p[0] - u[0] + 0.5 * k * u[1] * u[1],
                    grad_u: vec![-1., k * u[1]],
                    grad_p: vec![1.],
                })
            })?;
            let MppRegime::SingularCurvatureFallback { min_factor } = r.regime else {
                panic!("unexpected regime {:?}", r.regime);
            };
            assert!((min_factor - gap).abs() < 1e-14);
            assert!(r.recommend_mfis);
            assert_eq!(r.beta, 6.);
            assert!(r.pf_form.is_finite());
            assert!(all_finite(&r.principal_curvatures));
            assert_eq!(r.breitung_factor, None);
            assert_eq!(r.pf_sorm_breitung, None);
            assert_eq!(r.grad_beta_wrt_p, None);
        }
        Ok(())
    }

    #[test]
    fn diode_dc_report_is_bit_exact_across_workers() -> Result<()> {
        let run = |workers| -> Result<_> {
            let result = reference(&DESIGN, workers)?;
            let bits: Vec<_> = [
                result.beta,
                result.pf_form,
                result.pf_sorm_breitung.unwrap(),
            ]
            .into_iter()
            .chain(result.grad_beta_wrt_p.unwrap())
            .chain(result.u_star)
            .chain(result.alpha)
            .chain(result.grad_u_importance)
            .chain(result.principal_curvatures)
            .map(f64::to_bits)
            .collect();
            let ranking: Vec<_> = result
                .culprits
                .iter()
                .map(|c| (c.parameter_index, c.score.to_bits()))
                .collect();
            Ok((bits, ranking))
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
        Ok(())
    }

    #[test]
    fn rotated_paraboloid_recovers_both_curvature_signs_and_breitung_product() -> Result<()> {
        let a = [0.6, 0.8, 0.];
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let x = [-0.8 * s, 0.6 * s, s];
        let y = [-0.8 * s, 0.6 * s, -s];
        let (kx, ky) = (-1. / 24., 1. / 16.);
        let r = evaluate_with_grad_and_culprits(&[6.], 3, &MppConfig::default(), |u, p| {
            let (tx, ty) = (dot(u, &x), dot(u, &y));
            Ok(LimitState {
                g: 3. * (p[0] - dot(u, &a) + 0.5 * (kx * tx * tx + ky * ty * ty)),
                grad_u: (0..3)
                    .map(|i| 3. * (-a[i] + kx * tx * x[i] + ky * ty * y[i]))
                    .collect(),
                grad_p: vec![3.],
            })
        })?;
        assert_eq!(r.regime, MppRegime::Smooth);
        assert!(distance(&r.alpha, &a) < 1e-10);
        assert!(distance(&r.grad_beta_wrt_p.unwrap(), &[1.]) < 1e-10);
        assert!(distance(&r.principal_curvatures, &[kx, ky]) < 1e-10);
        let factor = ((1. + 6. * kx) * (1. + 6. * ky)).sqrt().recip();
        assert!((r.breitung_factor.unwrap() - factor).abs() < 1e-10);
        assert!((r.pf_form / 9.865_876_450_376_98e-10 - 1.).abs() < 1e-10);
        assert!((r.pf_sorm_breitung.unwrap() / r.pf_form - factor).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn damped_search_resolves_high_curvature_away_from_axis_seeds() -> Result<()> {
        // The undamped tangential iteration has multiplier about -4.4.
        // At (6, 0.9) the margin vanishes and u = -6 * grad_u.
        let r = evaluate_with_grad_and_culprits(&[5.985], 2, &MppConfig::default(), |u, p| {
            let y = u[1] - 1.1;
            Ok(LimitState {
                g: p[0] - u[0] + 0.375 * y * y,
                grad_u: vec![-1., 0.75 * y],
                grad_p: vec![1.],
            })
        })?;
        assert_eq!(r.regime, MppRegime::Smooth);
        assert!(distance(&r.u_star, &[6., 0.9]) < 1e-9);
        assert!((r.grad_beta_wrt_p.unwrap()[0] - 6. / r.beta).abs() < 1e-9);
        assert!(r.pf_sorm_breitung.unwrap() < r.pf_form);
        Ok(())
    }

    #[test]
    fn one_draw_has_empty_tangent_and_stable_signed_culprit_ties() -> Result<()> {
        let r =
            evaluate_with_grad_and_culprits(&[2., 3., 1.], 1, &MppConfig::default(), |u, p| {
                Ok(LimitState {
                    g: 11. + 3. * p[0] - 2. * p[1] + p[2] + 2. * u[0],
                    grad_u: vec![2.],
                    grad_p: vec![3., -2., 1.],
                })
            })?;
        assert_eq!(r.beta, 6.);
        assert_eq!(r.alpha, [-1.]);
        assert_eq!(r.grad_beta_wrt_p.unwrap(), [1.5, -1., 0.5]);
        assert!(r.principal_curvatures.is_empty());
        assert_eq!(r.breitung_factor, Some(1.));
        assert_eq!(r.pf_sorm_breitung, Some(r.pf_form));
        assert_eq!(
            r.culprits
                .iter()
                .map(|c| (c.parameter_index, c.score))
                .collect::<Vec<_>>(),
            [(0, 3.), (1, 3.), (2, 0.5)]
        );
        Ok(())
    }

    #[test]
    fn invalid_nominal_gradients_probes_and_searches_fail_closed() {
        let cfg = MppConfig::default();
        for (g, du, dp) in [
            (0., -1., 1.),
            (-1., -1., 1.),
            (f64::NAN, -1., 1.),
            (6., 0., 1.),
            (6., f64::INFINITY, 1.),
            (6., -1., f64::NAN),
        ] {
            assert!(evaluate_with_grad_and_culprits(&[6.], 1, &cfg, |_, _| {
                Ok(LimitState {
                    g,
                    grad_u: vec![du],
                    grad_p: vec![dp],
                })
            })
            .is_err());
        }
        let linear = |u: &[f64], p: &[f64]| {
            Ok(LimitState {
                g: p[0] - u[0],
                grad_u: vec![-1.],
                grad_p: vec![1.],
            })
        };
        assert!(evaluate_with_grad_and_culprits(&[f64::INFINITY], 1, &cfg, linear).is_err());
        assert!(evaluate_with_grad_and_culprits(&[6.], 2, &cfg, linear).is_err());
        assert!(evaluate_with_grad_and_culprits(
            &[6.],
            1,
            &MppConfig {
                workers: 0,
                ..cfg.clone()
            },
            linear
        )
        .is_err());
        // A bad secondary seed cannot be hidden by a valid primary solution.
        assert!(evaluate_with_grad_and_culprits(&[6.], 1, &cfg, |u, p| {
            let mut state = linear(u, p)?;
            if u[0] < 0. {
                state.grad_u[0] = 0.;
            }
            Ok(state)
        })
        .is_err());
        // Positive everywhere, with no finite boundary.
        assert!(evaluate_with_grad_and_culprits(&[1.], 1, &cfg, |u, p| {
            let g = p[0] * u[0].exp();
            Ok(LimitState {
                g,
                grad_u: vec![g],
                grad_p: vec![u[0].exp()],
            })
        })
        .is_err());
    }
}
