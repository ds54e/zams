//! Directional integration of outward pass-to-fail events.
use super::audit::{Bounds, Counter};
use super::{dot, AuditConfig, AuditEstimate, EvalOutcome, Proposal, Reason, UnverifiedReason};
use crate::{adjoint::normal_tail, BranchPool, Result};

/// P(chi_dimension > radius) = Q(d/2, radius²/2). For integer dimensions the
/// regularized upper incomplete gamma has a finite positive recurrence:
/// Q(a+1,x) = Q(a,x) + exp(-x) x^a / Gamma(a+1).
/// Start at Q(1,x) or Q(1/2,x) and accumulate increments from their logs
/// so a tiny first term cannot zero out later terms. No CDF subtraction.
pub fn chi_survival(dimension: usize, radius: f64) -> f64 {
    if dimension == 0 || radius.is_nan() || radius < 0. {
        return f64::NAN;
    }
    let x = 0.5 * radius * radius;
    if x == 0. {
        return 1.;
    }
    if x.is_infinite() {
        return 0.;
    }
    let (mut a, mut q, mut increment) = if dimension.is_multiple_of(2) {
        (1., (-x).exp(), x.ln() - x)
    } else {
        (
            0.5,
            2. * normal_tail(radius),
            radius.ln() + 0.5 * std::f64::consts::FRAC_2_PI.ln() - x,
        )
    };
    while a < dimension as f64 / 2. {
        q += increment.exp();
        a += 1.;
        increment += (x / a).ln();
    }
    q.min(1.)
}

enum Ray {
    Resolved { lower: f64, upper: f64 },
    Censored,
    Reentry,
}

// A return to pass invalidates first-crossing integration. Geometric probes
// can detect such a return but cannot certify monotonicity between probes.
fn crossing(dimension: usize, mut failed: impl FnMut(f64) -> Option<bool>) -> Ray {
    // By Gaussian concentration the remaining radial tail is below exp(-800).
    let limit = (dimension as f64).sqrt() + 40.;
    let (mut lo, mut hi) = (0., f64::INFINITY);
    let mut r = 1.;
    loop {
        match failed(r) {
            None => return Ray::Censored,
            Some(true) => hi = hi.min(r),
            Some(false) if hi.is_finite() => return Ray::Reentry,
            Some(false) => lo = r,
        }
        if r == limit {
            break;
        }
        r = (2. * r).min(limit);
    }
    if !hi.is_finite() {
        return Ray::Resolved {
            lower: 0.,
            upper: 0.,
        };
    }
    for _ in 0..52 {
        let mid = 0.5 * (lo + hi);
        match failed(mid) {
            None => return Ray::Censored,
            Some(true) => hi = mid,
            Some(false) => lo = mid,
        }
    }
    // Keep both ends of the crossing bracket. In particular a symmetric
    // event in one dimension can have exactly zero angular variance.
    Ray::Resolved {
        lower: chi_survival(dimension, hi.next_up()),
        upper: chi_survival(dimension, lo.next_down().max(0.)),
    }
}

impl Proposal {
    /// Integrate the radial tail over uniform directions. Requires a passing
    /// origin and at most one outward crossing per ray. Opposing failure
    /// half-spaces are allowed. Use subset simulation for bounded islands.
    /// Any unresolved evaluation censors the entire unit-weight direction.
    pub fn directional_sampling(
        &self,
        config: AuditConfig,
        oracle: impl Fn(&[f64]) -> EvalOutcome + Sync,
    ) -> Result<AuditEstimate> {
        config.validate(self.dimension)?;
        let mut bounds = Bounds::default();
        let origin = oracle(&vec![0.; self.dimension]).margin();
        if !matches!(origin, Some(g) if g <= 0.) {
            let censored = origin.is_none();
            for _ in 0..config.samples {
                bounds.record(0., f64::from(censored));
            }
            return Ok(bounds.finish(
                1,
                usize::from(censored),
                Some(UnverifiedReason::NonRadialEvent),
            ));
        }
        let rays = BranchPool::map_sweep(
            config.samples,
            config.workers,
            || Ok(vec![0.; self.dimension]),
            |x, i| {
                let mut direction =
                    Counter::new(self.seed, Counter::DIRECTION, i).gaussian(self.dimension);
                let length = dot(&direction, &direction).sqrt();
                for v in &mut direction {
                    *v /= length;
                }
                let mut calls = 0;
                let ray = crossing(self.dimension, |r| {
                    for (v, d) in x.iter_mut().zip(&direction) {
                        *v = r * d;
                    }
                    calls += 1;
                    oracle(x).margin().map(|g| g > 0.)
                });
                Ok((ray, calls))
            },
        )?;
        let (mut evaluations, mut censored) = (1, 0);
        let mut veto = self
            .veto
            .filter(|&r| r == Reason::UnsupportedDistribution)
            .map(UnverifiedReason::PilotVeto);
        for (ray, calls) in rays {
            evaluations += calls;
            match ray {
                Ray::Resolved { lower, upper } => bounds.bracket(lower, upper),
                Ray::Censored => {
                    censored += 1;
                    bounds.record(0., 1.);
                }
                Ray::Reentry => {
                    veto = Some(UnverifiedReason::NonRadialEvent);
                    bounds.record(0., 0.);
                }
            }
        }
        Ok(bounds.finish(evaluations, censored, veto))
    }
}
