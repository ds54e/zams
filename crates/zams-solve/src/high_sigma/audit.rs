//! Shared audit decisions and independent sampling domains.
use super::{mix, normal, ImportanceReport, Moments, Proposal, Reason, SubsetReport, Surrogate};
use crate::{error, Result};

pub(super) const Z95: f64 = 1.959_963_984_540_054;

/// Budget per engine (per level for subset simulation). Select it before
/// sampling. Subset simulation uses ten states per chain, including the seed.
#[derive(Clone, Copy, Debug)]
pub struct AuditConfig {
    pub samples: usize,
    pub workers: usize,
    pub max_levels: usize,
    /// Half width of the symmetric componentwise uniform random walk.
    pub proposal_width: f64,
}

impl AuditConfig {
    pub fn new(samples: usize, workers: usize) -> Self {
        Self {
            samples,
            workers,
            max_levels: 32,
            proposal_width: 1.,
        }
    }

    pub(super) fn validate(self, dimension: usize) -> Result<()> {
        if dimension == 0 || self.workers == 0 || self.samples < 2 {
            return Err(error(
                "audit needs coordinates, workers and at least two samples",
            ));
        }
        Ok(())
    }
}

/// A positive margin fails. A finite margin need only rank the passing
/// population for subset simulation. It need not be differentiable.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum EvalOutcome {
    Margin(f64),
    NonConvergent,
}

impl EvalOutcome {
    pub fn from_failure(failed: bool) -> Self {
        Self::Margin(if failed { 1. } else { -1. })
    }

    pub(super) fn margin(self) -> Option<f64> {
        match self {
            Self::Margin(x) if x.is_finite() => Some(x),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum UnverifiedReason {
    CensoredMassExceeded,
    /// Hand off to subset simulation. Smoothing a bad proposal cannot
    /// establish that the estimate covers all failure modes.
    WeightDegeneracy {
        k_hat: f64,
    },
    EstimatorDisagreement,
    PilotVeto(Reason),
    InsufficientSupport,
    LevelLimit,
    NonRadialEvent,
    InvalidEstimate,
}

impl UnverifiedReason {
    /// A gradient-free subset run is the recommended handoff for a poor
    /// proposal or an event that violates the directional assumptions.
    pub fn recommends_subset(self) -> bool {
        matches!(
            self,
            Self::WeightDegeneracy { .. }
                | Self::NonRadialEvent
                | Self::PilotVeto(
                    Reason::NoGradient
                        | Reason::CurvedBoundary
                        | Reason::NonMonotone
                        | Reason::UnmodeledRegion
                )
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AuditStatus {
    Verified,
    Unverified(UnverifiedReason),
}

/// Diagnostics of one engine. Its status covers only that engine's checks.
/// Use [AuditReport::verified_probability] for a cross-validated result.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AuditEstimate {
    /// Diagnostic mean of confirmed failures, before any qualification.
    pub p: f64,
    /// Nominal 95% limits in log space, using the first-order relative
    /// standard error. The upper endpoint includes censored outcomes.
    pub log_ci: Option<[f64; 2]>,
    /// Sum of confirmed contributions before division by the sample count.
    pub total_failure_weight_mass: f64,
    /// Same units as the confirmed mass, including any audit expansion.
    pub censored_weight_mass: f64,
    /// Actual oracle calls, excluding reused states and screened points.
    pub evaluations: usize,
    pub censored: usize,
    pub status: AuditStatus,
}

impl AuditEstimate {
    pub(super) fn qualify(&mut self, veto: Option<UnverifiedReason>) {
        use UnverifiedReason::*;
        let valid = self.p > 0.
            && self.p <= 1.
            && self.log_ci.is_some_and(|[lo, hi]| {
                lo.is_finite() && lo <= self.p.ln() && self.p.ln() <= hi && hi <= 0.
            });
        let reason = if self.censored_weight_mass > 0.01 * self.total_failure_weight_mass {
            Some(CensoredMassExceeded)
        } else if veto.is_some() {
            veto
        } else if !valid || !self.censored_weight_mass.is_finite() {
            Some(InvalidEstimate)
        } else {
            None
        };
        self.status = reason.map_or(AuditStatus::Verified, AuditStatus::Unverified);
    }
}

#[derive(Debug, PartialEq)]
pub struct AuditReport {
    pub importance: ImportanceReport,
    pub subset: SubsetReport,
    pub status: AuditStatus,
}

impl AuditReport {
    pub fn verified_probability(&self) -> Option<f64> {
        (self.status == AuditStatus::Verified).then_some(self.importance.estimate.p)
    }
}

impl Proposal {
    /// Use the same deterministic event for both engines. The independent
    /// subset run always uses the exact oracle, even on screened points.
    pub fn audited_estimate(
        &self,
        config: AuditConfig,
        oracle: impl Fn(&[f64]) -> EvalOutcome + Sync,
        surrogate: Option<Surrogate<'_>>,
    ) -> Result<AuditReport> {
        config.validate_subset(self.dimension)?;
        let importance = self.audited_importance(config, &oracle, surrogate)?;
        let subset = self.subset_simulation(config, oracle)?;
        let a = importance.estimate;
        let b = subset.estimate;
        use AuditStatus::*;
        use UnverifiedReason::*;
        let status = match (a.status, b.status) {
            (_, Unverified(CensoredMassExceeded)) => Unverified(CensoredMassExceeded),
            (Unverified(reason), _) | (_, Unverified(reason)) => Unverified(reason),
            (Verified, Verified) => match (a.log_ci, b.log_ci) {
                (Some([l, h]), Some([lo, hi])) if h < lo || hi < l => {
                    Unverified(EstimatorDisagreement)
                }
                (Some(_), Some(_)) => Verified,
                _ => Unverified(InvalidEstimate),
            },
        };
        Ok(AuditReport {
            importance,
            subset,
            status,
        })
    }
}

// SplitMix64 finalizer, with a separate address for each engine/level,
// absolute sample and coordinate. No worker identifier enters the counter.
// The legacy IS stream (Proposal::draw) has its own even/odd run encoding.
#[derive(Clone, Copy)]
pub(super) struct Counter(u64);

impl Counter {
    pub(super) const AUDIT: u64 = 1;
    pub(super) const DIRECTION: u64 = 2;
    pub(super) const SUBSET: u64 = 3;

    pub(super) fn new(seed: u64, stream: u64, sample: usize) -> Self {
        Self(mix(mix(seed ^ mix(stream)) ^ mix(sample as u64)))
    }

    fn key(self, lane: usize) -> u64 {
        mix(self
            .0
            .wrapping_add(0x9e37_79b9_7f4a_7c15u64.wrapping_mul(lane as u64 + 1)))
    }

    pub(super) fn uniform(self, lane: usize) -> f64 {
        ((self.key(lane) >> 12) as f64 + 0.5) / (1u64 << 52) as f64
    }

    // Compare the binary expansion a word at a time. A single rounded
    // uniform would make sufficiently small positive audit rates impossible.
    pub(super) fn audit(self, mut rho: f64) -> bool {
        let mut lane = 0;
        loop {
            let scaled = rho * (1u64 << 52) as f64;
            let word = (self.key(lane) >> 12) as f64;
            if word != scaled.floor() || scaled.fract() == 0. {
                return word < scaled;
            }
            rho = scaled.fract();
            lane += 1;
        }
    }

    pub(super) fn gaussian(self, dimension: usize) -> Vec<f64> {
        (0..dimension).map(|i| normal(self.key(i))).collect()
    }
}

// Independent draws only. The lower and upper experiments have different
// second moments, especially when a single large-weight solve was censored.
#[derive(Default)]
pub(super) struct Bounds {
    confirmed: Moments,
    possible: Moments,
    unknown: f64,
}

impl Bounds {
    pub(super) fn record(&mut self, failure: f64, unknown: f64) {
        self.unknown += unknown;
        self.bracket(failure, failure + unknown);
    }

    pub(super) fn bracket(&mut self, lower: f64, upper: f64) {
        self.confirmed.record(lower, Some(true));
        self.possible.record(upper, Some(true));
    }

    pub(super) fn failure_ess(&self) -> f64 {
        self.confirmed.kish()
    }

    pub(super) fn finish(
        self,
        evaluations: usize,
        censored: usize,
        veto: Option<UnverifiedReason>,
    ) -> AuditEstimate {
        let n = self.confirmed.n as f64;
        // Use the scaled sums for the means too. A constant radial tail
        // then averages to itself even if all N samples are extremely small.
        let p = self.confirmed.scale * (self.confirmed.sum / n);
        let upper = self.possible.scale * (self.possible.sum / n);
        let width = |ess: f64| Z95 * ((n / ess - 1.).max(0.) / (n - 1.)).sqrt();
        let ess = self.failure_ess();
        let log_ci = (upper > 0.).then(|| {
            let hi = upper.ln() + width(self.possible.kish());
            if p == 0. {
                [f64::NEG_INFINITY, hi.min(0.)]
            } else {
                let w = width(ess);
                [p.ln() - w, hi.max(p.ln() + w).min(0.)]
            }
        });
        let mut estimate = AuditEstimate {
            p,
            log_ci,
            total_failure_weight_mass: self.confirmed.scale * self.confirmed.sum,
            censored_weight_mass: self.unknown,
            evaluations,
            censored,
            status: AuditStatus::Verified,
        };
        estimate.qualify(veto.or((ess < 50.).then_some(UnverifiedReason::InsufficientSupport)));
        estimate
    }
}
