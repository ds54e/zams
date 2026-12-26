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
use crate::linear::{all_finite, parallel_indexed_jobs, symmetric_jacobi};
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
    /// Run from zero and both signs of every coordinate at this radius.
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
    u: Vec<f64>,
    beta: f64,
    state: LimitState,
    normal: f64,
}

impl Point {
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

// Globalized HL-RF. Backtrack against ||u||²/2 + c |g| with c chosen
// above the current multiplier estimate. Compute merit differences directly
// to resolve small steps at large beta.
fn search(
    mut point: Point,
    cfg: &MppConfig,
    evaluate: &impl Fn(Vec<f64>) -> Result<Point>,
) -> Result<Option<Point>> {
    let mut step = point.step()?;
    let mut t = 1.;
    for iteration in 0..=cfg.max_iterations {
        let length = norm(&step);
        if length <= cfg.tolerance && point.beta > 0. {
            return Ok(Some(point));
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
        loop {
            let trial = evaluate(point.u.iter().zip(&step).map(|(u, d)| u + t * d).collect())?;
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
            if t < 2_f64.powi(-24) {
                return Ok(None);
            }
        }
    }
    Ok(None)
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
    evaluate: &impl Fn(Vec<f64>) -> Result<Point>,
) -> Result<Vec<f64>> {
    let basis = tangent_basis(alpha);
    let mut matrix = vec![vec![0.; basis.len()]; basis.len()];
    for (j, direction) in basis.iter().enumerate() {
        let shifted = |step: f64| {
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
        let central = |step: f64| -> Result<Vec<f64>> {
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
    cfg.validate(dimension, p)?;
    let evaluate = |u: Vec<f64>| -> Result<Point> {
        let beta = norm(&u);
        if !beta.is_finite() {
            return Err(error("non-finite MPP draw"));
        }
        let state = limit_state(&u, p)?;
        let normal = norm(&state.grad_u);
        if !state.g.is_finite()
            || state.grad_u.len() != dimension
            || state.grad_p.len() != p.len()
            || !all_finite(&state.grad_u)
            || !all_finite(&state.grad_p)
            || !normal.is_finite()
            || normal == 0.
        {
            return Err(error("invalid MPP margin or singular gradient"));
        }
        Ok(Point {
            u,
            beta,
            state,
            normal,
        })
    };
    let nominal = evaluate(vec![0.; dimension])?;
    if nominal.state.g <= 0. {
        return Err(error("MPP search requires a strictly safe nominal design"));
    }

    let count = 1 + 2 * dimension + cfg.extra_starts.len();
    let mut starts = vec![None; count];
    parallel_indexed_jobs(starts.iter_mut(), cfg.workers, |i, slot| {
        let initial = if i == 0 {
            nominal.clone()
        } else if i <= 2 * dimension {
            let mut u = vec![0.; dimension];
            u[(i - 1) / 2] = if i % 2 == 1 {
                cfg.start_radius
            } else {
                -cfg.start_radius
            };
            evaluate(u)?
        } else {
            evaluate(cfg.extra_starts[i - 1 - 2 * dimension].clone())?
        };
        *slot = search(initial, cfg, &evaluate)?;
        Ok(())
    })?;

    let unresolved = starts.iter().any(Option::is_none);
    let mut points: Vec<_> = starts.into_iter().flatten().collect();
    points.sort_by(|a, b| a.beta.total_cmp(&b.beta));
    let best = points.first().ok_or_else(|| error("no converged MPP"))?;
    let beta = best.beta;
    let mut modes: Vec<MppMode> = Vec::new();
    for point in &points {
        if point.beta - beta > cfg.delta_beta_tol {
            break;
        }
        // Repeated convergence to the same shift does not imply a tie.
        if !modes
            .iter()
            .any(|mode| distance(&mode.u_star, &point.u) <= 64. * cfg.tolerance)
        {
            modes.push(point.mode()?);
        }
    }
    let alpha: Vec<_> = best.u.iter().map(|u| u / beta).collect();
    let principal_curvatures = curvatures(best, &alpha, cfg.curvature_step, &evaluate)?;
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
    } else if unresolved {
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
        recommend_mfis: !smooth,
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
