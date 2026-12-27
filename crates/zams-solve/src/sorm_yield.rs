//! Second-order reliability and defensive sampling in independent N(0,1) draws.
//!
//! As in [crate::adjoint::danskin_mpp], the origin must be safe and failure
//! means `g(u) <= 0`. FORM and SORM describe each boundary point locally.
//! Modes can overlap, so only the sampling estimate uses the complete event.
//! Freeze the proposal before drawing an independent, fixed-budget sample.
//!
//! [SormProposal::new] takes converged shifts directly. [SormProposal::from_mpp]
//! takes a search report. Both use centered differences of the supplied
//! gradients with O(h²) truncation error and diagonalize the full tangent
//! Hessian. [SormProposal::estimate] needs only scalar margins on the draws.

use crate::{
    adjoint::{
        danskin_mpp::{LimitState, MppReport},
        normal_tail,
    },
    error,
    high_sigma::{Moments, DEFENSIVE_ALPHA},
    linear::{all_finite, amg_pcg::dot, parallel_indexed_jobs, symmetric_jacobi},
    noise::{mix, normal},
    BranchPool, Result,
};

#[derive(Clone, Copy, Debug)]
pub struct SormConfig {
    /// Central-difference half-width in standard deviations.
    pub curvature_step: f64,
    /// Withhold both corrections if either curvature factor is at or below this floor.
    pub curvature_floor: f64,
    /// Maximum boundary and stationarity residuals in standard deviations.
    pub mpp_tolerance: f64,
    /// Minimum tangent standard deviation.
    pub sigma_min: f64,
    /// Maximum tangent standard deviation. Also used for directions
    /// with nonpositive inverse Mills curvature factors.
    pub sigma_max: f64,
    /// Minimum mixture mass on the nominal N(0,I).
    pub defensive_weight: f64,
    /// Independent gradient probes and draws can run concurrently.
    pub workers: usize,
}

impl Default for SormConfig {
    fn default() -> Self {
        Self {
            curvature_step: 1e-3,
            curvature_floor: 1e-6,
            mpp_tolerance: 1e-7,
            sigma_min: 0.1,
            sigma_max: 2.,
            defensive_weight: DEFENSIVE_ALPHA,
            workers: 1,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct PrincipalAxis {
    /// Unit eigenvector lifted back into the original draw coordinates.
    pub direction: Vec<f64>,
    pub curvature: f64,
    /// Clipped proposal variance along this eigenvector.
    pub variance: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SormProbabilities {
    pub breitung: f64,
    pub hohenbichler_rackwitz: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SormMode {
    pub u_star: Vec<f64>,
    pub beta: f64,
    pub pf_form: f64,
    /// Inverse Mills ratio, φ(β) / Φ(-β).
    pub psi: f64,
    /// Increasing signed curvature. The radial variance is always one.
    pub axes: Vec<PrincipalAxis>,
    /// None for non-admissible curvature or unrepresentable probabilities.
    /// The mode still participates in the defensive mixture.
    pub sorm: Option<SormProbabilities>,
    // Log square root of the covariance determinant.
    log_volume: f64,
}

fn norm(v: &[f64]) -> f64 {
    v.iter().fold(0_f64, |n, &x| n.hypot(x))
}

fn checked_state(u: &[f64], oracle: &impl Fn(&[f64]) -> Result<LimitState>) -> Result<LimitState> {
    if !all_finite(u) {
        return Err(error("non-finite SORM probe"));
    }
    let state = oracle(u)?;
    if !state.g.is_finite() || state.grad_u.len() != u.len() || !all_finite(&state.grad_u) {
        return Err(error("invalid SORM margin or draw gradient"));
    }
    Ok(state)
}

// Reflect alpha to +/- e0, choosing the sign that avoids cancellation.
// The other columns of this symmetric reflector span the tangent space.
fn tangents(mut alpha: Vec<f64>) -> Vec<Vec<f64>> {
    alpha[0] += 1_f64.copysign(alpha[0]);
    let scale = -2. / dot(&alpha, &alpha);
    (1..alpha.len())
        .map(|j| {
            let mut q: Vec<_> = alpha.iter().map(|x| scale * alpha[j] * x).collect();
            q[j] += 1.;
            q
        })
        .collect()
}

fn principal_axes(
    u: &[f64],
    basis: &[Vec<f64>],
    gradient_norm: f64,
    cfg: SormConfig,
    oracle: &(impl Fn(&[f64]) -> Result<LimitState> + Sync),
) -> Result<Vec<PrincipalAxis>> {
    let mut h = vec![vec![0.; basis.len()]; basis.len()];
    parallel_indexed_jobs(h.iter_mut(), cfg.workers, |j, row| {
        // Exactly two adjoint probes per tangent, independent of the number
        // of entries in the projected Hessian. Hold the center norm fixed.
        let gradient = |step: f64| -> Result<Vec<f64>> {
            let x: Vec<_> = u.iter().zip(&basis[j]).map(|(x, q)| x + step * q).collect();
            if x == u {
                return Err(error("SORM curvature perturbation rounded away"));
            }
            Ok(checked_state(&x, oracle)?.grad_u)
        };
        let mut hv = gradient(cfg.curvature_step)?;
        let minus = gradient(-cfg.curvature_step)?;
        for (a, b) in hv.iter_mut().zip(minus) {
            *a = ((*a - b) / gradient_norm) / (2. * cfg.curvature_step);
        }
        // g decreases toward failure, hence the positive sign of H / |grad g|.
        for (value, q) in row.iter_mut().zip(basis) {
            *value = dot(&hv, q);
        }
        if !all_finite(row) {
            return Err(error("non-finite SORM reduced Hessian"));
        }
        Ok(())
    })?;
    for j in 0..h.len() {
        for i in 0..j {
            let value = h[i][j].midpoint(h[j][i]);
            h[i][j] = value;
            h[j][i] = value;
        }
    }
    let vectors = symmetric_jacobi(&mut h).ok_or_else(|| error("SORM eigensolve failed"))?;
    let mut axes = Vec::with_capacity(basis.len());
    for (j, v) in vectors.iter().enumerate() {
        let mut direction = vec![0.; u.len()];
        for (coefficient, q) in v.iter().zip(basis) {
            for (x, y) in direction.iter_mut().zip(q) {
                *x += coefficient * y;
            }
        }
        let curvature = h[j][j];
        if !curvature.is_finite() || !all_finite(&direction) {
            return Err(error("invalid SORM eigenpair"));
        }
        axes.push(PrincipalAxis {
            direction,
            curvature,
            variance: 1.,
        });
    }
    axes.sort_by(|a, b| a.curvature.total_cmp(&b.curvature));
    Ok(axes)
}

impl SormMode {
    fn fit(
        u: &[f64],
        cfg: SormConfig,
        oracle: &(impl Fn(&[f64]) -> Result<LimitState> + Sync),
    ) -> Result<Self> {
        let beta = norm(u);
        let pf_form = normal_tail(beta);
        if !beta.is_normal() || !pf_form.is_normal() || beta + cfg.curvature_step == beta {
            return Err(error("invalid SORM distance, tail or curvature step"));
        }
        let center = checked_state(u, oracle)?;
        let length = norm(&center.grad_u);
        if !length.is_finite() || length == 0. || center.g.abs() / length > cfg.mpp_tolerance {
            return Err(error("singular gradient or off-boundary SORM point"));
        }
        let alpha: Vec<_> = u.iter().map(|x| x / beta).collect();
        let (mut radial, mut residual) = (0., 0_f64);
        for (a, g) in alpha.iter().zip(&center.grad_u) {
            let unit = g / length;
            radial += a * unit;
            residual = residual.hypot(a + unit);
        }
        if radial >= 0. || beta * residual > cfg.mpp_tolerance {
            return Err(error("SORM point fails MPP stationarity or orientation"));
        }
        let basis = tangents(alpha);
        let mut axes = principal_axes(u, &basis, length, cfg, oracle)?;
        let psi = (-0.5 * beta * beta).exp() / std::f64::consts::TAU.sqrt() / pf_form;
        let mut admissible = true;
        let (mut breitung, mut hr) = (0., 0.);
        for axis in &mut axes {
            let b = beta * axis.curvature;
            let r = psi * axis.curvature;
            if !b.is_finite() || !r.is_finite() {
                return Err(error("non-finite SORM curvature factor"));
            }
            // Continue the clipped variance from the positive side at a
            // singular factor. Never take a logarithm of a rejected factor.
            let precision = 1. + r;
            axis.variance = if precision > 0. {
                precision
                    .recip()
                    .clamp(cfg.sigma_min.powi(2), cfg.sigma_max.powi(2))
            } else {
                cfg.sigma_max.powi(2)
            };
            if beta + axis.variance.sqrt() == beta {
                return Err(error(
                    "SORM tangent scale is too small to resolve at the shift",
                ));
            }
            if 1. + b <= cfg.curvature_floor || precision <= cfg.curvature_floor {
                admissible = false;
            } else {
                breitung += b.ln_1p();
                hr += r.ln_1p();
            }
        }
        let probability = |log_product: f64| {
            let p = pf_form * (-0.5 * log_product).exp();
            (p > 0. && p <= 1.).then_some(p)
        };
        let sorm = if admissible {
            probability(breitung)
                .zip(probability(hr))
                .map(|(breitung, hohenbichler_rackwitz)| SormProbabilities {
                    breitung,
                    hohenbichler_rackwitz,
                })
        } else {
            None
        };
        let log_volume = 0.5 * axes.iter().map(|axis| axis.variance.ln()).sum::<f64>();
        Ok(Self {
            u_star: u.to_vec(),
            beta,
            pf_form,
            psi,
            axes,
            sorm,
            log_volume,
        })
    }
}

// Use the same integer intervals for selection and density evaluation.
// Round the nominal allocation up and share the remaining slots equally.
const GRID: u64 = 1 << 52;

/// Frozen Gaussian mixture with an equal share of the shifted mass per MPP.
#[derive(Debug)]
pub struct SormProposal {
    modes: Vec<SormMode>,
    nominal_slots: u64,
    mode_slots: u64,
    workers: usize,
}

impl SormProposal {
    /// Use the full competing bundle, or the isolated shift, from an MPP search.
    /// Bind the design parameters to the same values used during the search.
    pub fn from_mpp(
        report: &MppReport,
        cfg: SormConfig,
        oracle: impl Fn(&[f64]) -> Result<LimitState> + Sync,
    ) -> Result<Self> {
        if report.subgradient_bundle.is_empty() {
            return Self::new(std::slice::from_ref(&report.u_star), cfg, oracle);
        }
        let shifts: Vec<_> = report
            .subgradient_bundle
            .iter()
            .map(|m| &m.u_star)
            .collect();
        Self::new(&shifts, cfg, oracle)
    }

    /// Check the supplied converged shifts and compute their principal frames.
    /// The oracle supplies g and grad_u. No design partials are required.
    pub fn new(
        shifts: &[impl AsRef<[f64]>],
        cfg: SormConfig,
        oracle: impl Fn(&[f64]) -> Result<LimitState> + Sync,
    ) -> Result<Self> {
        let d = shifts.first().map_or(0, |u| u.as_ref().len());
        if d == 0
            || shifts
                .iter()
                .any(|u| u.as_ref().len() != d || !all_finite(u.as_ref()))
            || cfg.workers == 0
            || !(cfg.curvature_step > 0. && (2. * cfg.curvature_step).is_finite())
            || !(cfg.curvature_floor > 0. && cfg.curvature_floor < 1.)
            || !(cfg.mpp_tolerance > 0. && cfg.mpp_tolerance.is_finite())
            || !(0. < cfg.sigma_min && cfg.sigma_min <= cfg.sigma_max)
            || !cfg.sigma_min.powi(2).is_normal()
            || !cfg.sigma_max.powi(2).is_normal()
            || !(0. < cfg.defensive_weight && cfg.defensive_weight < 1.)
        {
            return Err(error("invalid SORM shifts or configuration"));
        }
        let reserved = (cfg.defensive_weight * GRID as f64).ceil() as u64;
        let mode_slots = (GRID - reserved) / shifts.len() as u64;
        if mode_slots == 0 {
            return Err(error("SORM mixture has an unrepresentable shifted mass"));
        }
        let nominal_slots = GRID - mode_slots * shifts.len() as u64;
        if checked_state(&vec![0.; d], &oracle)?.g <= 0. {
            return Err(error("SORM requires a strictly safe origin"));
        }
        let mut modes = Vec::with_capacity(shifts.len());
        for (i, shift) in shifts.iter().enumerate() {
            let u = shift.as_ref();
            if shifts[..i].iter().any(|other| other.as_ref() == u) {
                return Err(error("duplicate SORM shift"));
            }
            modes.push(SormMode::fit(u, cfg, &oracle)?);
        }
        Ok(Self {
            modes,
            nominal_slots,
            mode_slots,
            workers: cfg.workers,
        })
    }

    pub fn modes(&self) -> &[SormMode] {
        &self.modes
    }

    /// Actual nominal mass, including rounding on the selection grid.
    pub fn defensive_weight(&self) -> f64 {
        self.nominal_slots as f64 / GRID as f64
    }

    // For z = x - mu each tangent changes the isotropic log density by
    // ((v.z)^2 * (1 - 1/variance) - ln(variance)) / 2. Include *all*
    // components, even when x came from the nominal distribution.
    fn weight(&self, x: &[f64], adapted: bool) -> Result<f64> {
        let log_mass = (self.mode_slots as f64 / self.nominal_slots as f64).ln();
        // Accumulate log(q / (w_def p)) starting from the nominal term 1.
        let mut log_ratio = 0_f64;
        for mode in &self.modes {
            let mut term = log_mass + dot(x, &mode.u_star) - 0.5 * mode.beta.powi(2);
            if adapted {
                term -= mode.log_volume;
                for axis in &mode.axes {
                    let projection = x
                        .iter()
                        .zip(&mode.u_star)
                        .zip(&axis.direction)
                        .map(|((x, mu), v)| (x - mu) * v)
                        .sum::<f64>();
                    term += 0.5 * projection.powi(2) * (1. - axis.variance.recip());
                }
            }
            if !term.is_finite() {
                return Err(error("non-finite SORM log density"));
            }
            log_ratio = log_ratio.max(term) + (-(term - log_ratio).abs()).exp().ln_1p();
        }
        let weight = (-log_ratio).exp() / self.defensive_weight();
        if weight == 0. || !weight.is_finite() {
            return Err(error("unrepresentable SORM importance weight"));
        }
        Ok(weight)
    }

    fn draw_into(&self, seed: u64, index: usize, adapted: bool, x: &mut [f64]) -> Result<f64> {
        let key = mix(seed ^ mix(index as u64));
        let slot = mix(key) >> 12;
        let gaussian = |lane: usize| normal(mix(key.wrapping_add(lane as u64 + 1)));
        if slot < self.nominal_slots {
            for (i, xi) in x.iter_mut().enumerate() {
                *xi = gaussian(i);
            }
        } else {
            let mode = &self.modes[((slot - self.nominal_slots) / self.mode_slots) as usize];
            // Use identical normal coordinates in the two experiments.
            let radial = gaussian(0);
            for (xi, mu) in x.iter_mut().zip(&mode.u_star) {
                *xi = mu + radial * (mu / mode.beta);
            }
            for (i, axis) in mode.axes.iter().enumerate() {
                let sigma = if adapted { axis.variance.sqrt() } else { 1. };
                let tangent = sigma * gaussian(i + 1);
                for (xi, v) in x.iter_mut().zip(&axis.direction) {
                    *xi += tangent * v;
                }
            }
        }
        self.weight(x, adapted)
    }

    /// Replay one adapted draw and its full nominal-to-mixture density ratio.
    pub fn sample(&self, seed: u64, index: usize) -> Result<(Vec<f64>, f64)> {
        let mut x = vec![0.; self.modes[0].u_star.len()];
        let weight = self.draw_into(seed, index, true, &mut x)?;
        Ok((x, weight))
    }

    /// Evaluate the exact event on `samples` draws **per proposal**, with
    /// common random numbers and identical shifts and defensive mass. Any
    /// failed evaluation invalidates the run. Reductions follow draw order.
    pub fn estimate(
        &self,
        seed: u64,
        samples: usize,
        margin: impl Fn(&[f64]) -> Result<f64> + Sync,
    ) -> Result<YieldReport> {
        if samples < 2 {
            return Err(error("SORM sampling needs at least two draws per proposal"));
        }
        let draws = BranchPool::map_sweep(
            samples,
            self.workers,
            || Ok(vec![0.; self.modes[0].u_star.len()]),
            |x, i| {
                let mut draw = |adapted| {
                    let w = self.draw_into(seed, i, adapted, x)?;
                    let g = margin(x)?;
                    if !g.is_finite() {
                        return Err(error("non-finite SORM sample margin"));
                    }
                    Ok((w, g <= 0.))
                };
                Ok((draw(true)?, draw(false)?))
            },
        )?;
        let mut adapted = Statistics::default();
        let mut isotropic = Statistics::default();
        for (a, b) in draws {
            adapted.record(a);
            isotropic.record(b);
        }
        let bound = self.defensive_weight().recip();
        let adapted = adapted.finish(samples, bound);
        let isotropic = isotropic.finish(samples, bound);
        let variance_reduction = (adapted.se > 0. && isotropic.se > 0.)
            .then(|| (isotropic.se / adapted.se).powi(2))
            .filter(|&ratio| ratio > 0. && ratio.is_finite());
        Ok(YieldReport {
            adapted,
            isotropic,
            variance_reduction,
        })
    }
}

/// Fixed-budget, ordinary importance sampling diagnostics.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsEstimate {
    pub samples: usize,
    pub failures: usize,
    /// Arithmetic mean of (p/q) 1{g <= 0}, without weight normalization.
    pub p_f: f64,
    pub se: f64,
    /// Conservative two-sided 95% interval from the prior likelihood bound.
    /// Valid for independent draws even when no failure was observed.
    pub ci95: [f64; 2],
    /// Kish effective sample sizes of all weights and failure weights.
    pub ess: f64,
    pub failure_ess: f64,
    pub max_weight: f64,
}

impl IsEstimate {
    /// Approximate 95% normal interval for well-sampled events. A small
    /// failure ESS can make this optimistic. Use [Self::ci95] for the
    /// finite-sample guarantee, including runs with no observed failures.
    pub fn normal_ci95(&self) -> Option<[f64; 2]> {
        let h = 1.959_963_984_540_054 * self.se;
        (self.failure_ess > 1. && h > 0.)
            .then(|| [(self.p_f - h).clamp(0., 1.), (self.p_f + h).min(1.)])
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct YieldReport {
    pub adapted: IsEstimate,
    pub isotropic: IsEstimate,
    /// Estimated isotropic variance divided by adapted variance at equal
    /// budgets. Withheld if either sample variance is zero or the ratio overflows.
    pub variance_reduction: Option<f64>,
}

#[derive(Default)]
struct Statistics {
    weights: Moments,
    event: Moments,
    failures: usize,
    max_weight: f64,
}

impl Statistics {
    fn record(&mut self, (weight, failed): (f64, bool)) {
        self.weights.record(weight, Some(true));
        self.event.record(weight, Some(failed));
        self.failures += usize::from(failed);
        self.max_weight = self.max_weight.max(weight);
    }

    fn finish(self, samples: usize, bound: f64) -> IsEstimate {
        let n = samples as f64;
        let event = self.event.estimate(None);
        let p_f = event.p;
        // Moments scales by the largest weight. Express the Bessel-corrected
        // standard error via Kish size to avoid squaring tiny probabilities.
        let se = if event.ess > 0. {
            p_f * ((n / event.ess - 1.).max(0.) / (n - 1.)).sqrt()
        } else {
            0.
        };
        // As in high_sigma's mixture estimator, invert the bounded-mean
        // Chernoff inequality n(y-p)^2 / (2 B max(y,p)) with 0.025 per tail.
        let a = bound * 40_f64.ln() / n;
        let lo = p_f - (2. * a).sqrt() * p_f.sqrt();
        let hi = p_f + a + a.sqrt() * (a + 2. * p_f).sqrt();
        IsEstimate {
            samples,
            failures: self.failures,
            p_f,
            se,
            ci95: [lo.clamp(0., 1.), hi.min(1.)],
            ess: self.weights.estimate(None).ess,
            failure_ess: event.ess,
            max_weight: self.max_weight,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        adjoint::danskin_mpp::{evaluate_with_grad_and_culprits, MppConfig, MppRegime},
        linear::Backend,
        CircuitBuilder, DcMismatchParameter, Mos1, MosType, Source, GROUND,
    };
    use std::sync::atomic::{AtomicUsize, Ordering};

    fn quadratic(u: &[f64], k: f64) -> LimitState {
        let mut grad_u: Vec<_> = u.iter().map(|x| k * x).collect();
        grad_u[0] = -1.;
        LimitState {
            g: 5. - u[0] + 0.5 * k * dot(&u[1..], &u[1..]),
            grad_u,
            grad_p: Vec::new(),
        }
    }

    #[test]
    fn five_sigma_six_dimensional_quadric_against_chi_square() -> Result<()> {
        const K: f64 = 0.3;
        // Condition on R² ~ chi-square(5). Integrate the exact conditional
        // tail against the chi density. The omitted r > 10 contribution is
        // bounded by P(R > 10) Phi(-20). Cross-check an erfc quadrature.
        let dr = 10. / 4096.;
        let truth = (0..4096)
            .map(|i| {
                let r = (f64::from(i) + 0.5) * dr;
                let density =
                    std::f64::consts::FRAC_2_PI.sqrt() / 3. * r.powi(4) * (-0.5 * r * r).exp();
                dr * density * normal_tail(5. + 0.5 * K * r * r)
            })
            .sum::<f64>();
        assert!((truth / 2.596_244_242_581_61e-8 - 1.).abs() < 1e-12);
        let probes = AtomicUsize::new(0);
        let proposal = SormProposal::new(
            &[[5., 0., 0., 0., 0., 0.]],
            SormConfig {
                workers: 4,
                ..Default::default()
            },
            |u| {
                probes.fetch_add(1, Ordering::Relaxed);
                Ok(quadratic(u, K))
            },
        )?;
        assert_eq!(probes.load(Ordering::Relaxed), 2 + 2 * 5);
        let m = &proposal.modes()[0];
        assert_eq!(m.beta, 5.);
        assert_eq!(m.axes.len(), 5);
        assert!((m.psi - 5.186_503_967_125_842).abs() < 1e-12);
        for axis in &m.axes {
            assert!((axis.curvature - K).abs() < 1e-14);
            assert!((axis.variance - (1. + m.psi * K).recip()).abs() < 1e-14);
        }
        let sorm = m.sorm.unwrap();
        assert!(m.pf_form / truth > 2.);
        assert!((sorm.breitung / truth - 1.).abs() < 0.15);
        assert!((sorm.hohenbichler_rackwitz / truth - 1.).abs() < 0.15);
        let samples = 65_536;
        let result = proposal.estimate(63, samples, |u| Ok(quadratic(u, K).g))?;
        let (a, b) = (result.adapted, result.isotropic);
        eprintln!(
            "6D, beta 5, seed 63, 4 workers, truth {truth:.10e}, FORM {:.10e}, {sorm:?}, {result:?}",
            m.pf_form
        );
        assert_eq!((a.samples, b.samples), (samples, samples));
        assert!((a.p_f - truth).abs() < 3. * a.se);
        assert!((b.p_f - truth).abs() < 4. * b.se);
        assert!(a.ci95[0] <= truth && truth <= a.ci95[1]);
        let [lo, hi] = a.normal_ci95().unwrap();
        assert!(lo < truth && truth < hi);
        assert!(a.ess > 0.05 * samples as f64);
        assert!(a.failure_ess > b.failure_ess && a.se < b.se);
        assert!(result.variance_reduction.unwrap() > 1.);
        assert!(a.max_weight <= 1. / DEFENSIVE_ALPHA && b.max_weight <= 1. / DEFENSIVE_ALPHA);
        Ok(())
    }

    // Diode-connected PMOS loads, NMOS input pair and 100 uA tail.
    // The four independent draws perturb the input thresholds (10 mV)
    // and log load transconductance parameters (6%). One DC adjoint gives
    // all partials, including the exponential chain rule at this draw.
    fn differential_pair(u: &[f64], p: &[f64]) -> Result<LimitState> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-12, 1e-16, 1e-13)?;
        let [vdd, tail, left, right, vin, vref] =
            ["vdd", "tail", "left", "right", "in", "ref"].map(|s| b.node(s));
        b.voltage(vdd, GROUND, Source::Dc(1.8));
        b.voltage(vin, GROUND, Source::Dc(1.03));
        b.voltage(vref, GROUND, Source::Dc(0.90));
        b.current(tail, GROUND, Source::Dc(100e-6));
        let mut draws = [[(0, 0.)]; 4];
        for (i, (out, gate)) in [(left, vin), (right, vref)].into_iter().enumerate() {
            let mut input = Mos1::new(MosType::Nmos, out, gate, tail, GROUND);
            input.vth += 0.010 * u[i];
            draws[i] = [(i, 0.010)];
            b.named_mos1(["nl", "nr"][i], input);
            let mut load = Mos1::new(MosType::Pmos, out, out, vdd, vdd);
            load.kp *= (0.06 * u[i + 2]).exp();
            draws[i + 2] = [(i + 2, 0.06 * load.kp)];
            b.named_mos1(["pl", "pr"][i], load);
        }
        let params = ["nl.vth0", "nr.vth0", "pl.kp", "pr.kp"]
            .map(|s| DcMismatchParameter::Primitive(s.into()));
        let dc = b.build()?.dc_mismatch_projected(
            (right, left),
            &params,
            &draws,
            None,
            &Backend::Sparse,
        )?;
        Ok(LimitState {
            g: dc.output - p[0],
            grad_u: dc.factors.iter().map(|f| f.sensitivity).collect(),
            grad_p: vec![-1.],
        })
    }

    #[test]
    fn cmos_differential_pair_dc_adjoint_to_yield_is_bit_exact() -> Result<()> {
        let run = |workers| -> Result<_> {
            // Require at least 30 mV of differential output.
            let spec = [0.030];
            let cfg = MppConfig {
                workers,
                ..Default::default()
            };
            let r = evaluate_with_grad_and_culprits(&spec, 4, &cfg, differential_pair)?;
            assert_eq!(r.regime, MppRegime::Smooth);
            assert!((4.5..5.5).contains(&r.beta));
            let oracle = |u: &[f64]| differential_pair(u, &spec);
            assert!(oracle(&r.u_star)?.g.abs() < 1e-10);
            let proposal = SormProposal::from_mpp(
                &r,
                SormConfig {
                    workers,
                    ..Default::default()
                },
                oracle,
            )?;
            let m = &proposal.modes()[0];
            assert_eq!(m.beta, r.beta);
            assert!(m.axes[0].curvature < -1e-4 && m.axes[2].curvature > 1e-3);
            // Compare against the MPP search's Richardson-extrapolated spectrum.
            for (axis, k) in m.axes.iter().zip(&r.principal_curvatures) {
                assert!((axis.curvature - k).abs() < 1e-8);
            }
            let sorm = m.sorm.unwrap();
            let result = proposal.estimate(430, 4096, |u| Ok(oracle(u)?.g))?;
            let a = result.adapted;
            eprintln!(
                "CMOS DC, seed 430, {workers} workers, beta {}, {sorm:?}, {a:?}",
                m.beta
            );
            assert!(a.ess > 200. && a.failure_ess > 300.);
            assert!(a.se > 0. && a.se < 0.06 * a.p_f);
            assert!((a.p_f - sorm.hohenbichler_rackwitz).abs() < 4. * a.se);

            let mut values = vec![
                m.beta,
                m.pf_form,
                m.psi,
                sorm.breitung,
                sorm.hohenbichler_rackwitz,
            ];
            values.extend(&m.u_star);
            for axis in &m.axes {
                values.extend([axis.curvature, axis.variance]);
                values.extend(&axis.direction);
            }
            for e in [a, result.isotropic] {
                values.extend([e.p_f, e.se, e.ess, e.failure_ess, e.max_weight]);
                values.extend(e.ci95);
            }
            values.push(result.variance_reduction.unwrap());
            Ok((
                values.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                result,
            ))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn rotated_modes_use_full_mixture_and_clipped_principal_variances() -> Result<()> {
        // The eigenvectors also rotate *within* the tangent plane.
        let a = [0.6, 0.8, 0.];
        let first = [-0.48, 0.36, 0.8];
        let second = [-0.64, 0.48, -0.6];
        let (k1, k2) = (-0.08, 0.45);
        let cfg = SormConfig {
            // The gradient is affine. A wide binary step reduces cancellation
            // when comparing densities in the exact, rotated frame.
            curvature_step: 0.125,
            sigma_min: 0.6,
            sigma_max: 1.25,
            defensive_weight: 0.17,
            ..Default::default()
        };
        let proposal = SormProposal::new(&[[3., 4., 0.], [-3., -4., 0.]], cfg, |u| {
            let (r, x, y) = (dot(u, &a), dot(u, &first), dot(u, &second));
            Ok(LimitState {
                g: (25. - r * r) / 10. + 0.5 * (k1 * x * x + k2 * y * y),
                grad_u: (0..3)
                    .map(|i| -0.2 * r * a[i] + k1 * x * first[i] + k2 * y * second[i])
                    .collect(),
                grad_p: Vec::new(),
            })
        })?;
        let (s1, s2) = (cfg.sigma_max, cfg.sigma_min);
        for mode in proposal.modes() {
            for (axis, (v, k, sigma)) in mode.axes.iter().zip([(first, k1, s1), (second, k2, s2)]) {
                assert!((axis.curvature - k).abs() < 1e-11);
                let sign = dot(&axis.direction, &v).signum();
                for (observed, expected) in axis.direction.iter().zip(v) {
                    assert!((observed - sign * expected).abs() < 1e-13);
                }
                assert!(dot(&axis.direction, &a).abs() < 1e-13);
                assert_eq!(axis.variance, sigma * sigma);
            }
        }
        let nominal = proposal.defensive_weight();
        assert!(nominal >= cfg.defensive_weight);
        let (mut xx, mut yy) = (0., 0.);
        let n = 16_384;
        for i in 0..n {
            let (u, w) = proposal.sample(81, i)?;
            let (r, x, y) = (dot(&u, &a), dot(&u, &first), dot(&u, &second));
            // Evaluate all three densities directly in the known analytic frame.
            let phi = |z: f64| (-0.5 * z * z).exp();
            let p = phi(r) * phi(x) * phi(y);
            let shifted = 0.5 * (phi(r - 5.) + phi(r + 5.)) * phi(x / s1) * phi(y / s2) / (s1 * s2);
            let q = nominal * p + (1. - nominal) * shifted;
            assert!(
                (w * q / p - 1.).abs() < 1e-12,
                "draw {i}, weight {w}, expected {}",
                p / q
            );
            assert!(w <= nominal.recip());
            xx += x * x;
            yy += y * y;
        }
        for (sum, sigma) in [(xx, s1), (yy, s2)] {
            let variance = nominal + (1. - nominal) * sigma.powi(2);
            assert!((sum / n as f64 / variance - 1.).abs() < 0.05);
        }
        Ok(())
    }

    #[test]
    fn competing_one_dimensional_mpps_recover_both_tails() -> Result<()> {
        let oracle = |u: &[f64], p: &[f64]| {
            Ok(LimitState {
                g: (p[0] - u[0]) * (5.2 + u[0]),
                grad_u: vec![p[0] - 5.2 - 2. * u[0]],
                grad_p: vec![5.2 + u[0]],
            })
        };
        let cfg = MppConfig {
            delta_beta_tol: 0.25,
            ..Default::default()
        };
        let r = evaluate_with_grad_and_culprits(&[5.], 1, &cfg, oracle)?;
        let proposal = SormProposal::from_mpp(&r, SormConfig::default(), |u| oracle(u, &[5.]))?;
        assert_eq!(proposal.modes().len(), 2);
        for mode in proposal.modes() {
            assert!(mode.axes.is_empty());
            assert_eq!(mode.sorm.unwrap().breitung, mode.pf_form);
        }
        let result = proposal.estimate(17, 16_384, |u| Ok(oracle(u, &[5.])?.g))?;
        let a = result.adapted;
        assert_eq!(a, result.isotropic);
        assert_eq!(result.variance_reduction, Some(1.));
        assert!((a.p_f - normal_tail(5.) - normal_tail(5.2)).abs() < 4. * a.se);
        Ok(())
    }

    #[test]
    fn thirty_sigma_standard_error_survives_raw_second_moment_underflow() -> Result<()> {
        let proposal = SormProposal::new(&[[30.]], SormConfig::default(), |u| {
            Ok(LimitState {
                g: 30. - u[0],
                grad_u: vec![-1.],
                grad_p: Vec::new(),
            })
        })?;
        let n = 16_384;
        let a = proposal.estimate(30, n, |u| Ok(30. - u[0]))?.adapted;
        let truth = normal_tail(30.);
        assert_eq!(truth * truth, 0.);
        assert!((a.p_f - truth).abs() < 3. * a.se);
        // Independent, two-pass sample variance in units of the exact tail.
        let mut scaled = Vec::with_capacity(n);
        for i in 0..n {
            let (u, w) = proposal.sample(30, i)?;
            scaled.push(if u[0] >= 30. { w / truth } else { 0. });
        }
        let mean = scaled.iter().sum::<f64>() / n as f64;
        let ss = scaled.iter().map(|x| (x - mean).powi(2)).sum::<f64>();
        let se = (ss / (n * (n - 1)) as f64).sqrt();
        assert!((a.p_f / truth - mean).abs() < 1e-12);
        assert!((a.se / truth - se).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn singular_or_concave_hr_factors_withhold_sorm_and_keep_defensive_support() -> Result<()> {
        let cfg = SormConfig::default();
        let psi = (-12.5_f64).exp() / std::f64::consts::TAU.sqrt() / normal_tail(5.);
        for k in [-0.2, -0.195, (0.5 * cfg.curvature_floor - 1.) / psi] {
            let proposal = SormProposal::new(&[[5., 0.]], cfg, |u| Ok(quadratic(u, k)))?;
            let m = &proposal.modes()[0];
            assert!(1. + m.psi * k <= cfg.curvature_floor);
            assert_eq!(m.sorm, None);
            assert_eq!(m.axes[0].variance, cfg.sigma_max.powi(2));
            let a = proposal
                .estimate(6, 4096, |u| Ok(quadratic(u, k).g))?
                .adapted;
            assert!(a.p_f > 0. && a.se > 0. && a.failure_ess > 1.);
            assert!(a.max_weight <= 1. / cfg.defensive_weight);
        }
        Ok(())
    }

    #[test]
    fn invalid_shifts_probes_and_draws_fail_closed() -> Result<()> {
        let cfg = SormConfig::default();
        let oracle = |u: &[f64]| Ok(quadratic(u, 0.1));
        let shift = [[5., 0.]];
        for bad in [
            SormConfig { workers: 0, ..cfg },
            SormConfig {
                sigma_min: 0.,
                ..cfg
            },
            SormConfig {
                sigma_max: 0.01,
                ..cfg
            },
            SormConfig {
                sigma_min: 1e-30,
                sigma_max: 1e-30,
                ..cfg
            },
            SormConfig {
                curvature_step: f64::EPSILON,
                ..cfg
            },
            SormConfig {
                curvature_floor: f64::NAN,
                ..cfg
            },
            SormConfig {
                mpp_tolerance: f64::INFINITY,
                ..cfg
            },
            SormConfig {
                defensive_weight: 0.,
                ..cfg
            },
            SormConfig {
                defensive_weight: 1.,
                ..cfg
            },
        ] {
            assert!(SormProposal::new(&shift, bad, oracle).is_err());
        }
        for bad in [
            vec![],
            vec![vec![]],
            vec![vec![0.]],
            vec![vec![f64::NAN]],
            vec![vec![5.], vec![5., 0.]],
            vec![vec![5.], vec![5.]],
            vec![vec![4.]],
            vec![vec![5.05, 1.]],
        ] {
            assert!(SormProposal::new(&bad, cfg, oracle).is_err());
        }
        for bad in [vec![0., 0.], vec![1., 0.], vec![-1.], vec![f64::NAN, 1.]] {
            assert!(SormProposal::new(&shift, cfg, |u| {
                let mut state = oracle(u)?;
                if u == shift[0] {
                    state.grad_u = bad.clone();
                }
                Ok(state)
            })
            .is_err());
        }
        assert!(SormProposal::new(&shift, cfg, |u| {
            let mut state = oracle(u)?;
            if u[0] == 0. {
                state.g = 0.;
            }
            Ok(state)
        })
        .is_err());
        assert!(SormProposal::new(&shift, cfg, |u| {
            let mut state = oracle(u)?;
            if u[1] > 0. {
                state.grad_u[0] = f64::INFINITY;
            }
            Ok(state)
        })
        .is_err());
        let proposal = SormProposal::new(&shift, cfg, oracle)?;
        assert!(proposal.estimate(1, 1, |_| Ok(0.)).is_err());
        assert!(proposal.estimate(1, 12, |_| Ok(f64::NAN)).is_err());
        assert!(proposal
            .estimate(1, 12, |_| Err(error("solver failure")))
            .is_err());
        let none = proposal.estimate(1, 64, |_| Ok(1.))?;
        assert_eq!(none.adapted.failure_ess, 0.);
        assert_eq!(none.variance_reduction, None);
        assert_eq!(none.adapted.normal_ci95(), None);
        assert!(none.adapted.ci95[1] > 0.);
        Ok(())
    }
}
