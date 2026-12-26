//! Defensive importance sampling with an optional randomized exact audit.
use super::audit::{Bounds, Counter};
use super::{
    AuditConfig, AuditEstimate, EvalOutcome, Moments, Proposal, UnverifiedReason, DEFENSIVE_ALPHA,
};
use crate::{error, BranchPool, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Classification {
    Fail,
    Uncertain,
    SurelyPass,
}

/// The classifier may use any cheap score. Only a surely passing
/// classification may skip a solve. It must not depend on the audit coin.
#[derive(Clone, Copy)]
pub struct Surrogate<'a> {
    pub classify: &'a (dyn Fn(&[f64]) -> Classification + Sync),
    pub rho: f64,
}

#[derive(Debug, PartialEq)]
pub struct ImportanceReport {
    pub estimate: AuditEstimate,
    /// Kish effective sample sizes for all ratios and for the estimated event.
    pub ess: f64,
    pub failure_ess: f64,
    /// Worst PSIS diagnostic of the proposal and positive failure weights.
    pub k_hat: f64,
    /// Largest density ratio, before inverse audit probability weighting.
    pub max_weight: f64,
    pub audited_passes: usize,
    pub escapes: usize,
}

impl Proposal {
    /// Replay [Proposal::sample] in absolute sample order. Inverse inclusion
    /// probabilities apply to both failures and censored solves. The PSIS
    /// fit is diagnostic only. Smoothing here would change the estimand.
    pub fn audited_importance(
        &self,
        config: AuditConfig,
        oracle: impl Fn(&[f64]) -> EvalOutcome + Sync,
        surrogate: Option<Surrogate<'_>>,
    ) -> Result<ImportanceReport> {
        config.validate(self.dimension)?;
        if self
            .centers
            .iter()
            .any(|c| c.len() != self.dimension || !c.iter().all(|v| v.is_finite()))
        {
            return Err(error(
                "expected a finite proposal center per mode of matching dimension",
            ));
        }
        if surrogate.is_some_and(|s| !(s.rho > 0. && s.rho <= 1.)) {
            return Err(error("surrogate audit probability must be in (0, 1]"));
        }
        let draws = BranchPool::map_sweep(
            config.samples,
            config.workers,
            || Ok(Vec::with_capacity(self.dimension)),
            |x, i| {
                let w = self.sample_into(i as u64, x);
                if !(0. ..=1. / DEFENSIVE_ALPHA).contains(&w) {
                    return Err(error("invalid defensive density ratio"));
                }
                let audit = surrogate.filter(|s| (s.classify)(x) == Classification::SurelyPass);
                if let Some(s) = audit {
                    if !Counter::new(self.seed, Counter::AUDIT, i).audit(s.rho) {
                        return Ok((w, None));
                    }
                }
                Ok((w, Some((oracle(x).margin(), audit.map(|s| s.rho)))))
            },
        )?;

        let mut weights = Vec::with_capacity(config.samples);
        let mut failures = Vec::new();
        let mut ratios = Moments::default();
        let mut bounds = Bounds::default();
        let (mut evaluations, mut censored, mut audited_passes, mut escapes) = (0, 0, 0, 0);
        let mut max_weight = 0_f64;
        for (w, evaluation) in draws {
            ratios.record(w, Some(true));
            weights.push(w);
            max_weight = max_weight.max(w);
            let mut failure = 0.;
            let mut unknown = 0.;
            if let Some((margin, audit)) = evaluation {
                evaluations += 1;
                audited_passes += usize::from(audit.is_some());
                let contribution = w / audit.unwrap_or(1.);
                match margin {
                    Some(g) if g > 0. => {
                        escapes += usize::from(audit.is_some());
                        failure = contribution;
                        if failure > 0. {
                            failures.push(failure);
                        }
                    }
                    None => {
                        censored += 1;
                        unknown = contribution;
                    }
                    _ => {}
                }
            }
            bounds.record(failure, unknown);
        }
        // The defensive component can put a large atom near 10 even when
        // almost all event mass comes from very few shifted draws.
        let k_hat = pareto_shape(&mut weights).max(pareto_shape(&mut failures));
        let veto = if k_hat > 0.7 {
            Some(UnverifiedReason::WeightDegeneracy { k_hat })
        } else {
            self.veto.map(UnverifiedReason::PilotVeto)
        };
        let failure_ess = bounds.failure_ess();
        Ok(ImportanceReport {
            estimate: bounds.finish(evaluations, censored, veto),
            ess: ratios.kish(),
            failure_ess,
            k_hat,
            max_weight,
            audited_passes,
            escapes,
        })
    }
}

/// Zhang–Stephens profile posterior on the largest min(S/5, 3 sqrt(S))
/// excesses, with small-sample regularization (Vehtari et al., 2024, §2,
/// appendices F–G). A flat upper tail has no detectable spread. Too few
/// positive failures for a fit are handled by the failure ESS check.
fn pareto_shape(weights: &mut [f64]) -> f64 {
    let n = weights.len();
    let m = (n / 5).min((3. * (n as f64).sqrt()) as usize);
    if m < 5 {
        return 0.;
    }
    let (_, threshold, excess) = weights.select_nth_unstable_by(n - m - 1, f64::total_cmp);
    excess.sort_unstable_by(f64::total_cmp);
    let scale = excess[m - 1] - *threshold;
    if scale == 0. {
        return 0.;
    }
    // Normalize to unit maximum, retaining resolution far out in the tail.
    for x in excess.iter_mut() {
        *x = (*x - *threshold) / scale;
    }
    let excess = &excess[excess.partition_point(|&x| x == 0.)..];
    let count = excess.len() as f64;
    let quartile = excess[excess.len() / 4];
    let points = 30 + count.sqrt() as usize;
    // b = -k/sigma. The profile maximizer for fixed b is mean log(1-bx).
    let shape = |b: f64| excess.iter().map(|x| (-b * x).ln_1p()).sum::<f64>() / count;
    let mut grid = Vec::with_capacity(points);
    let mut peak = f64::NEG_INFINITY;
    for i in 0..points {
        let b = 1. + (1. - (points as f64 / (i as f64 + 0.5)).sqrt()) / (3. * quartile);
        let k = shape(b);
        let sigma = if b == 0. {
            excess.iter().sum::<f64>() / count
        } else {
            -k / b
        };
        let ll = -count * (sigma.ln() + k);
        if ll.is_finite() {
            grid.push((b, ll));
            peak = peak.max(ll);
        }
    }
    if grid.is_empty() {
        return f64::INFINITY;
    }
    let (mut weighted, mut sum) = (0., 0.);
    for (b, ll) in grid {
        let w = (ll - peak).exp();
        weighted += w * b;
        sum += w;
    }
    (count * shape(weighted / sum) + 5.) / (count + 10.)
}

#[test]
fn pareto_shape_recovers_generalized_pareto_quantiles() {
    // Unit-scale Pareto quantiles, rescaled to a maximum ratio below ten.
    for k in [0.25, 1.1] {
        let n = 10_000;
        let mut weights: Vec<_> = (0..n)
            .map(|i| (0.5 / (i as f64 + 0.5)).powf(k) * 9.)
            .collect();
        let fit = pareto_shape(&mut weights);
        assert!((fit - k).abs() < 0.08, "{fit} vs {k}");
    }
}
