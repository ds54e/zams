//! Damping shared by the driven, two-tone, envelope and autonomous solves.
use super::{error, is_fatal_osdi_error, Result, Spectrum, Z};
use crate::api::AmsError;

use crate::policy::{
    HB_ARMIJO as ARMIJO, HB_MAX_HALVINGS as MAX_HALVINGS, HB_MAX_STEPS as MAX_STEPS,
};
// Five successive reductions below 0.1% indicate a plateau on a scale
// where only 32 corrections are available. A good step resets the window.
const STALL_WINDOW: usize = 5;
const MIN_PROGRESS: f64 = 1e-3;

/// Why a harmonic balance Newton correction could not make progress.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HbNewtonFailure {
    NonFiniteResidual,
    NonFiniteCorrection,
    LinearSolve,
    LineSearch,
    Stagnation,
    IterationLimit,
}

/// Details of the last Newton step, local to one continuation point and basis.
/// Norms are Euclidean in the real Fourier coordinates used by GMRES, with
/// the same block factors for both measurements.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HbNewtonDiagnostic {
    pub reason: HbNewtonFailure,
    /// One-based correction number.
    pub iteration: usize,
    pub residual_norm: f64,
    /// None if the last trial could not be evaluated.
    pub trial_norm: Option<f64>,
    /// Zero if no trial was attempted.
    pub damping: f64,
    pub stagnant_steps: usize,
}

impl HbNewtonDiagnostic {
    /// Extract Newton evidence even when continuation has added context to
    /// the solver's string-valued protocol error.
    pub fn from_error(err: &AmsError) -> Option<Self> {
        let AmsError::ProtocolViolation(message) = err else {
            return None;
        };
        let (_, fields) = message.split_once("[hb_newton ")?;
        let mut fields = fields.split_once(']')?.0.split_whitespace();
        let mut value = |prefix: &str| fields.next()?.strip_prefix(prefix);
        use HbNewtonFailure::*;
        Some(Self {
            reason: match value("reason=")? {
                "NonFiniteResidual" => NonFiniteResidual,
                "NonFiniteCorrection" => NonFiniteCorrection,
                "LinearSolve" => LinearSolve,
                "LineSearch" => LineSearch,
                "Stagnation" => Stagnation,
                "IterationLimit" => IterationLimit,
                _ => return None,
            },
            iteration: value("iteration=")?.parse().ok()?,
            residual_norm: value("residual_norm=")?.parse().ok()?,
            trial_norm: match value("trial_norm=")? {
                "none" => None,
                v => Some(v.parse().ok()?),
            },
            damping: value("damping=")?.parse().ok()?,
            stagnant_steps: value("stagnant_steps=")?.parse().ok()?,
        })
    }
}

// Keep reduction order independent of phase partitioning. hypot avoids
// overflow from squaring a large but representable junction residual.
pub(super) fn norm(v: &[f64]) -> f64 {
    v.iter().fold(0_f64, |r, &a| r.hypot(a))
}

#[derive(Clone, Default)]
pub(super) struct NewtonGuard {
    iteration: usize,
    previous_residual: Option<f64>,
    before: f64,
    after: Option<f64>,
    damping: f64,
    stagnant: usize,
    pub(super) peak_voltage: Option<f64>,
}

impl NewtonGuard {
    // The guard lives for one continuation point and basis, even when the
    // Blocks storage survives a retry or a change in harmonic order.
    pub(super) fn fixed_frequency_step<R: AsRef<[Vec<Z>]> + Clone>(
        &mut self,
        residual: R,
        mut attempt: impl FnMut(&mut Self, R, bool) -> Result<Spectrum>,
    ) -> Result<Spectrum> {
        // Compare unpreconditioned residuals in fixed harmonic/row order.
        // The line search norms can change scale whenever we refactor.
        let current = residual
            .as_ref()
            .iter()
            .flatten()
            .fold(0_f64, |r, z| r.hypot(z.abs()));
        let previous = self.previous_residual.take();
        let accepted = if current > 0. && previous.is_some_and(|last| current < last) {
            // A stale LU can hurt GMRES or the line search. Retry the same
            // correction once with fresh blocks, preserving the step budget.
            let saved = self.clone();
            match attempt(self, residual.clone(), true) {
                Err(e) if !is_fatal_osdi_error(&e) => {
                    *self = saved;
                    attempt(self, residual, false)
                }
                result => result,
            }
        } else {
            attempt(self, residual, false)
        }?;
        self.previous_residual = current.is_finite().then_some(current);
        Ok(accepted)
    }

    #[cold]
    fn message(&self, reason: HbNewtonFailure) -> String {
        use HbNewtonFailure::*;
        let description = match reason {
            NonFiniteResidual => "non-finite residual norm",
            NonFiniteCorrection => "non-finite correction",
            LinearSolve => "linear solve failed",
            LineSearch => "line search failed",
            Stagnation => "residual norm stagnation",
            IterationLimit => "iteration limit",
        };
        let (solver, context) = match self.peak_voltage {
            Some(v) => ("autonomous HB", format!(" at peak voltage {v} V")),
            None => ("harmonic", String::new()),
        };
        let trial = self
            .after
            .map_or_else(|| "none".into(), |n| format!("{n:e}"));
        format!(
            "{solver} Newton {description}{context} [hb_newton reason={reason:?} iteration={} residual_norm={:e} trial_norm={trial} damping={:e} stagnant_steps={}]",
            self.iteration, self.before, self.damping, self.stagnant
        )
    }

    #[cold]
    fn failure(&self, reason: HbNewtonFailure) -> AmsError {
        error(self.message(reason))
    }

    #[cold]
    pub(super) fn linear_failure(&self, cause: AmsError) -> AmsError {
        error(format!(
            "{}: {cause}",
            self.message(HbNewtonFailure::LinearSolve)
        ))
    }

    // Test physical convergence before checking these limits, including
    // after the last permitted correction.
    pub(super) fn begin(&mut self, rhs: &[f64]) -> Result<()> {
        use HbNewtonFailure::*;
        if self.stagnant >= STALL_WINDOW {
            return Err(self.failure(Stagnation));
        }
        if self.iteration == MAX_STEPS {
            return Err(self.failure(IterationLimit));
        }
        self.iteration += 1;
        self.before = norm(rhs);
        self.after = None;
        self.damping = 0.;
        if !self.before.is_finite() {
            return Err(self.failure(NonFiniteResidual));
        }
        if self.before == 0. {
            return Err(self.failure(Stagnation));
        }
        Ok(())
    }

    #[cfg(test)]
    pub(super) fn backtrack(
        &mut self,
        x: &[Vec<Z>],
        dx: &[Vec<Z>],
        residual_norm: impl FnMut(&[Vec<Z>]) -> Result<f64>,
    ) -> Result<Spectrum> {
        self.backtrack_into(x, dx, &mut Vec::new(), residual_norm)
    }

    pub(super) fn backtrack_into(
        &mut self,
        x: &[Vec<Z>],
        dx: &[Vec<Z>],
        trial: &mut Spectrum,
        mut residual_norm: impl FnMut(&[Vec<Z>]) -> Result<f64>,
    ) -> Result<Spectrum> {
        use HbNewtonFailure::*;
        if dx.iter().flatten().any(|z| !z.is_finite()) {
            return Err(self.failure(NonFiniteCorrection));
        }
        super::resize_rows(trial, x.len(), x[0].len());
        for halving in 0..=MAX_HALVINGS {
            self.damping = 1. / (1 << halving) as f64;
            self.after = None;
            for ((v, a), d) in trial
                .iter_mut()
                .flatten()
                .zip(x.iter().flatten())
                .zip(dx.iter().flatten())
            {
                *v = *a - *d * self.damping;
            }
            if trial.as_slice() == x {
                self.after = Some(self.before);
                return Err(self.failure(Stagnation));
            }
            if trial.iter().flatten().any(|z| !z.is_finite()) {
                continue;
            }
            let after = match residual_norm(trial) {
                Ok(norm) => norm,
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(e) if halving == MAX_HALVINGS => {
                    return Err(error(format!("{}: {e}", self.message(LineSearch))));
                }
                Err(_) => continue,
            };
            self.after = Some(after);
            if !after.is_finite() {
                continue;
            }
            let decrease = self.before - after;
            // Armijo decrease for the norm along a Newton direction. Require
            // a strict drop too, even if the bound underflows.
            if decrease > 0. && decrease >= ARMIJO * self.damping * self.before {
                // Factors can change between iterations. Compare reductions
                // within each step instead of comparing unrelated norms.
                if decrease < MIN_PROGRESS * self.before {
                    self.stagnant += 1;
                } else {
                    self.stagnant = 0;
                }
                return Ok(std::mem::take(trial));
            }
        }
        let reason = match self.after {
            Some(n) if !n.is_finite() => NonFiniteResidual,
            Some(n) if n <= self.before => Stagnation,
            Some(_) => LineSearch,
            None => NonFiniteCorrection,
        };
        Err(self.failure(reason))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AnalyticWaveform, CircuitBuilder, Source, GROUND};

    fn scalar(x: f64) -> Spectrum {
        vec![vec![Z::new(x, 0.)]]
    }

    #[test]
    fn reuse_requires_adjacent_finite_strict_decreases() -> Result<()> {
        let mut guard = NewtonGuard::default();
        for (r, expected) in [
            (8., false),
            (4., true),
            (-2., true),
            (2., false),
            (3., false),
            (1., true),
            (f64::INFINITY, false),
            (1., false),
            (f64::NAN, false),
            (0.5, false),
            (0., false),
        ] {
            guard.fixed_frequency_step(scalar(r), |_, x, reuse| {
                assert_eq!(reuse, expected, "residual {r}");
                Ok(x)
            })?;
        }
        Ok(())
    }

    #[test]
    fn stale_blocks_retry_once_without_spending_a_newton_step() -> Result<()> {
        let mut guard = NewtonGuard::default();
        guard.fixed_frequency_step(scalar(4.), |guard, x, reuse| {
            assert!(!reuse);
            guard.begin(&[4.])?;
            Ok(x)
        })?;
        let mut attempts = Vec::new();
        guard.fixed_frequency_step(scalar(2.), |guard, x, reuse| {
            attempts.push(reuse);
            assert_eq!(x, scalar(2.));
            guard.begin(&[2.])?;
            if reuse {
                return Err(guard.linear_failure(error("GMRES failed")));
            }
            Ok(x)
        })?;
        assert_eq!(attempts, [true, false]);
        assert_eq!(guard.iteration, 2);
        let fatal = error("OSDI fatal: device failed");
        let err = guard
            .fixed_frequency_step(scalar(1.), |_, _, reuse| {
                assert!(reuse);
                Err(fatal.clone())
            })
            .unwrap_err();
        assert_eq!(err, fatal);
        Ok(())
    }

    #[test]
    fn retries_from_accepted_state_and_requires_sufficient_decrease() -> Result<()> {
        let mut guard = NewtonGuard::default();
        guard.begin(&[3., 4.])?;
        let mut trials = Vec::new();
        let accepted = guard.backtrack(&scalar(1.), &scalar(8.), |t| {
            trials.push(t[0][0].re);
            match trials.len() {
                1 => Err(error("trial outside device domain")),
                2 => Ok(f64::NAN),
                3 => Ok(5. - 1e-14),
                _ => Ok(4.),
            }
        })?;
        assert_eq!(trials, [-7., -3., -1., 0.]);
        assert_eq!(accepted, scalar(0.));
        assert_eq!(guard.damping, 0.125);
        guard.begin(&[4.])?;
        let fatal = error("OSDI fatal: device failed");
        let err = guard
            .backtrack(&accepted, &scalar(1.), |_| Err(fatal.clone()))
            .unwrap_err();
        assert_eq!(err, fatal);
        Ok(())
    }

    #[test]
    fn stagnant_steps_are_consecutive_and_local_to_one_solve() -> Result<()> {
        let mut guard = NewtonGuard::default();
        // Deliberately change the scale of the preconditioner every step.
        for i in 0..2 * STALL_WINDOW {
            let before = 2_f64.powi(i as i32);
            guard.begin(&[before])?;
            let ratio = if i == STALL_WINDOW - 1 { 0.5 } else { 0.9998 };
            guard.backtrack(&scalar(2.), &scalar(1.), |_| Ok(before * ratio))?;
        }
        let err = guard.begin(&[1.]).unwrap_err();
        let d = HbNewtonDiagnostic::from_error(&err).unwrap();
        assert_eq!(d.reason, HbNewtonFailure::Stagnation);
        assert_eq!(d.iteration, 2 * STALL_WINDOW);
        assert_eq!(d.stagnant_steps, STALL_WINDOW);
        assert_eq!(d.damping, 1.);
        assert_eq!(d.trial_norm, Some(0.9998 * d.residual_norm));
        NewtonGuard::default().begin(&[1.])
    }

    #[test]
    fn iteration_limit_retains_the_last_accepted_reduction() -> Result<()> {
        let mut guard = NewtonGuard::default();
        let mut x = scalar(1.);
        for _ in 0..MAX_STEPS {
            guard.begin(&[x[0][0].re])?;
            x = guard.backtrack(&x, &scalar(x[0][0].re * 0.5), |trial| Ok(trial[0][0].re))?;
        }
        let err = guard.begin(&[x[0][0].re]).unwrap_err();
        let d = HbNewtonDiagnostic::from_error(&err).unwrap();
        assert_eq!(d.reason, HbNewtonFailure::IterationLimit);
        assert_eq!(d.iteration, 32);
        assert_eq!(d.residual_norm, 2. * x[0][0].re);
        assert_eq!(d.trial_norm, Some(x[0][0].re));
        assert_eq!(d.damping, 1.);
        Ok(())
    }

    #[test]
    fn nonfinite_and_rounded_away_steps_never_reach_devices() -> Result<()> {
        let mut guard = NewtonGuard::default();
        let err = guard.begin(&[f64::INFINITY]).unwrap_err();
        assert_eq!(
            HbNewtonDiagnostic::from_error(&err).unwrap().reason,
            HbNewtonFailure::NonFiniteResidual
        );
        for (dx, reason) in [
            (f64::NAN, HbNewtonFailure::NonFiniteCorrection),
            (1e-30, HbNewtonFailure::Stagnation),
        ] {
            guard.begin(&[1e200])?;
            let err = guard
                .backtrack(&scalar(1.), &scalar(dx), |_| panic!("invalid trial"))
                .unwrap_err();
            let d = HbNewtonDiagnostic::from_error(&err).unwrap();
            assert_eq!(d.reason, reason);
            assert_eq!(d.residual_norm, 1e200);
        }
        Ok(())
    }

    #[test]
    fn overdriven_diode_returns_reproducible_continuation_diagnostic() -> Result<()> {
        // Zero DC and no reverse path. Even the smallest continuation
        // target demands a fundamental well above the saturation current.
        let mut b = CircuitBuilder::new();
        let v = b.node("junction");
        let f = 1e6;
        let drive = AnalyticWaveform::parse("sin", &[0., 1e-3, f], 1e-9, 1.)?;
        b.current(GROUND, v, Source::Analytic(drive));
        b.diode(v, GROUND, 1e-12, 0.025);
        let c = b.build()?;
        let run = |workers| {
            c.set_osdi_workers(workers);
            c.harmonic_balance(f, 1).unwrap_err()
        };
        let err = run(1);
        assert_eq!(err, run(20));
        assert!(err
            .to_string()
            .contains("continuation failed at source amplitude"));
        let d = HbNewtonDiagnostic::from_error(&err).unwrap();
        assert_eq!(d.reason, HbNewtonFailure::LineSearch);
        assert_eq!(d.iteration, 1);
        assert_eq!(d.damping, 1. / 4096.);
        assert!(d.trial_norm.unwrap() > d.residual_norm);
        Ok(())
    }
}
