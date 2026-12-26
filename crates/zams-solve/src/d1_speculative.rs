//! Opt-in Newton linear solves on a fixed CSC pattern. Always assemble the
//! live Jacobian. A hit skips its numeric factorization only. A linear-step
//! error bound cannot certify a trajectory or a timing measurement. Submit
//! actual ax replays and independent cx data to `certify_replay` for that.

use crate::determinism_cert::{certify, CertReport, CertRun, CertVerdict, DeterminismClass};
use crate::sparse_lu::{
    stale_lu_gmres::{L2kConfig, L2kEpochKey, L2kOutcome, L2kReport, L2kSolver},
    woodbury_telemetry::{changed_rows, WoodburyEpoch, WoodburyMeasurements},
    CscPattern, LuStats,
};
use crate::{error, linear::all_finite, Result};

const SEED: WoodburyEpoch = WoodburyEpoch {
    m: 1,
    r_union: 0,
    beta: 0.,
    measurements: None,
};

#[derive(Clone, Copy, Debug)]
pub struct D1Config {
    pub l2k: L2kConfig,
    pub reltol: f64,
    pub max_active_fraction: f64,
    pub max_flip_ratio: f64,
    pub fallback_limit: usize,
    pub cooldown_steps: usize,
    /// Estimated cost of one refactor and solve in Arnoldi iterations.
    /// Set from a fixed calibration, never from timings of the current run.
    pub direct_cost: usize,
}

impl Default for D1Config {
    fn default() -> Self {
        Self {
            l2k: L2kConfig::default(),
            reltol: 1e-4,
            max_active_fraction: 0.1,
            max_flip_ratio: 1.3,
            fallback_limit: 2,
            cooldown_steps: 3,
            direct_cost: 16,
        }
    }
}

#[derive(Clone, Copy)]
pub struct D1Step<'a> {
    pub key: L2kEpochKey,
    pub values: &'a [f64],
    pub rhs: &'a [f64],
    /// Independent cx solution of this system, if available. Without it
    /// speculation requires a forward bound from live row dominance.
    pub cx: Option<&'a [f64]>,
    /// Optional external probes for G. Row activity is always measured.
    pub measurements: Option<WoodburyMeasurements>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum D1Outcome {
    DirectSeed,
    CertifiedHit,
    Fallback,
    PolicyBypass,
    Cooldown,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct D1Report {
    pub outcome: D1Outcome,
    pub omega: f64,
    pub iterations: usize,
    /// Fraction of equations differing from the frozen Jacobian on entry.
    pub active_fraction: f64,
    pub flip_ratio: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct D1Stats {
    pub certified_hits: u64,
    /// Completed numeric factors, even if a subsequent solution check fails.
    pub direct_refactors: u64,
    pub cooldown_bypasses: u64,
    /// Completed factors following rejected speculative attempts only.
    pub fallbacks: u64,
    pub consecutive_hits: usize,
    pub consecutive_fallbacks: usize,
    pub cooldown_remaining: usize,
    pub gmres_iterations: u64,
    pub max_omega: f64,
    pub failed_solves: u64,
    /// True only after a passing cross-thread certificate for the run.
    pub d1_certificate_ok: bool,
}

pub struct D1SpeculativeController<'a> {
    pattern: &'a CscPattern,
    config: D1Config,
    solver: L2kSolver<'a>,
    stats: D1Stats,
    base: Vec<f64>,
    union: Vec<bool>,
    touches: usize,
    epoch: WoodburyEpoch,
    rows: Vec<[f64; 2]>,
    candidate: Vec<f64>,
}

impl<'a> D1SpeculativeController<'a> {
    pub fn analyze(
        pattern: &'a CscPattern,
        values: &[f64],
        workers: usize,
        config: D1Config,
    ) -> Result<Self> {
        if pattern.n == 0 || values.len() != pattern.row_idx.len() {
            return Err(error("invalid speculative Newton matrix dimensions"));
        }
        if workers == 0
            || !(0. < config.l2k.omega_tol && config.l2k.omega_tol < 1.)
            || !(0. < config.reltol && config.reltol < 0.1)
            || !(0.0..=1.0).contains(&config.max_active_fraction)
            || !(config.max_flip_ratio > 0. && config.max_flip_ratio.is_finite())
            || config.fallback_limit == 0
            || config.cooldown_steps == 0
            || config.direct_cost == 0
        {
            return Err(error("invalid speculative Newton policy"));
        }
        let solver = L2kSolver::analyze(pattern, values, workers, config.l2k)?;
        Ok(Self {
            pattern,
            config,
            solver,
            stats: D1Stats::default(),
            base: values.to_vec(),
            union: vec![false; pattern.n],
            touches: 0,
            epoch: SEED,
            rows: vec![[0.; 2]; pattern.n],
            candidate: vec![0.; pattern.n],
        })
    }

    pub fn stats(&self) -> D1Stats {
        self.stats
    }

    pub fn lu_stats(&self) -> LuStats {
        self.solver.lu_stats()
    }

    /// Rolling activity since the last reusable direct solve, including its stamp.
    pub fn epoch(&self) -> Option<WoodburyEpoch> {
        self.solver.frozen_key().map(|_| self.epoch)
    }

    /// Estimated all-direct work / actual modeled work. Charge discarded
    /// trials too. L2-K cannot report iteration counts on a solve error.
    pub fn estimated_work_factor(&self) -> Option<f64> {
        let s = self.stats;
        let direct = self.config.direct_cost as f64;
        let cost = s.direct_refactors as f64 * direct + s.gmres_iterations as f64;
        (s.failed_solves == 0 && cost > 0.)
            .then(|| (s.certified_hits + s.direct_refactors) as f64 * direct / cost)
    }

    /// Submit the actual 1T, 4T and 8T waveforms and timing measurements.
    /// A failed replay retires the factor and the next step starts direct.
    pub fn certify_replay(&mut self, runs: &[CertRun], cx: &[CertRun]) -> CertReport {
        let report = certify(
            DeterminismClass::D1SameBinaryCrossThread,
            runs,
            cx,
            self.config.reltol,
        );
        self.stats.d1_certificate_ok = report.verdict == CertVerdict::Pass;
        if !self.stats.d1_certificate_ok {
            self.invalidate();
        }
        report
    }

    fn invalidate(&mut self) {
        if self.solver.frozen_key().is_some() {
            self.solver.clear_frozen();
        }
        self.stats.consecutive_hits = 0;
        self.stats.consecutive_fallbacks = 0;
        self.stats.cooldown_remaining = 0;
        self.stats.d1_certificate_ok = false;
    }

    pub fn on_checkpoint(&mut self) {
        self.invalidate();
    }

    pub fn on_rollback(&mut self) {
        self.invalidate();
    }

    pub fn on_repivot(&mut self) {
        self.invalidate();
    }

    // Same frozen-base union and mean beta as WoodburyShadowTelemetry,
    // without building a second LU or solving an inverse column per row.
    fn activity(&mut self, step: D1Step) -> Result<(f64, Option<f64>)> {
        let rows = changed_rows(self.pattern, &self.base, step.values)?;
        let e = &mut self.epoch;
        for &i in &rows {
            if !self.union[i] {
                self.union[i] = true;
                e.r_union += 1;
            }
        }
        e.m += 1;
        self.touches += rows.len();
        e.beta = self.touches as f64 / (e.m as f64 * e.r_union.max(1) as f64);
        e.measurements = step.measurements;
        Ok((rows.len() as f64 / self.pattern.n as f64, e.flip_ratio()))
    }

    // For any two solutions x and y certified to t on this same A,b,
    // |b_i| <= (1+t)/(1-t) ||A_i||_1 ||y||_inf. In the row attaining
    // ||x-y||_inf, subtract the residuals and use the triangle inequality:
    // (margin - t) ||x-y||_inf <= 4t/(1-t) ||y||_inf, with margin the
    // diagonal excess divided by the row sum. This also covers y = 0.
    fn bounded(&mut self, values: &[f64]) -> bool {
        self.rows.fill([0.; 2]);
        for (j, col) in self.pattern.col_ptr.windows(2).enumerate() {
            for s in col[0]..col[1] {
                let i = self.pattern.row_idx[s];
                let [diag, off] = &mut self.rows[i];
                if i == j {
                    *diag = values[s].abs();
                } else {
                    *off = (*off + values[s].abs()).next_up();
                }
            }
        }
        let t = self.config.l2k.omega_tol;
        self.rows.iter().all(|&[diag, off]| {
            let margin = ((diag - off).next_down() / (diag + off).next_up()).next_down();
            if !(t < 1. && margin > t) {
                return false;
            }
            let denom = ((1. - t).next_down() * (margin - t).next_down()).next_down();
            denom > 0. && (4. * t / denom).next_up() <= 10. * self.config.reltol
        })
    }

    fn certified(&self, report: L2kReport, cx: Option<&[f64]>) -> bool {
        if !report.omega.is_finite()
            || report.omega > self.config.l2k.omega_tol
            || !all_finite(&self.candidate)
        {
            return false;
        }
        let Some(cx) = cx else { return true };
        let peak = cx.iter().fold(0_f64, |p, v| p.max(v.abs()));
        self.candidate
            .iter()
            .zip(cx)
            .all(|(x, y)| x == y || (x - y).abs() / peak <= 10. * self.config.reltol)
    }

    /// On any error the caller's vector is unchanged and no LU can be reused.
    pub fn solve(&mut self, step: D1Step, x: &mut [f64]) -> Result<D1Report> {
        self.stats.d1_certificate_ok = false;
        let result = self.try_solve(step, x);
        if result.is_err() {
            self.stats.failed_solves += 1;
            self.invalidate();
        }
        result
    }

    fn try_solve(&mut self, step: D1Step, x: &mut [f64]) -> Result<D1Report> {
        use D1Outcome::*;
        let D1Step {
            key,
            values,
            rhs,
            cx,
            measurements,
        } = step;
        let n = self.pattern.n;
        if x.len() != n
            || rhs.len() != n
            || values.len() != self.pattern.row_idx.len()
            || !all_finite(values)
            || !all_finite(rhs)
            || cx.is_some_and(|v| v.len() != n || !all_finite(v))
            || ![key.k_bits, key.gmin_bits, key.temp_bits]
                .into_iter()
                .all(|v| f64::from_bits(v).is_finite())
        {
            return Err(error("invalid speculative Newton step"));
        }

        let cold = self.solver.frozen_key() != Some(key);
        let (active_fraction, flip_ratio) = if cold {
            self.invalidate();
            (0., None)
        } else {
            self.activity(step)?
        };
        let cfg = self.config;
        let bypass = if cold {
            Some(DirectSeed)
        } else if self.stats.cooldown_remaining > 0 {
            self.stats.cooldown_remaining -= 1;
            Some(Cooldown)
        } else if active_fraction > cfg.max_active_fraction
            || flip_ratio.is_some_and(|g| g > cfg.max_flip_ratio)
            || measurements.is_some_and(|p| {
                !all_finite(&[p.k_bar, p.kappa_k, p.sigma_v, p.c_s, p.c_solve])
                    || (self.epoch.r_union > 0 && flip_ratio.is_none())
            })
            || (cx.is_none() && !self.bounded(values))
        {
            Some(PolicyBypass)
        } else {
            None
        };

        // L2-K owns the only Helix factor. A failed trial refactors it in
        // place. Explicit bypasses force a full, live-certified direct seed.
        if bypass.is_some() && !cold {
            self.solver.clear_frozen();
        }
        let result = self.solver.solve(key, values, rhs, &mut self.candidate);
        let iterations = result.as_ref().map_or(0, |r| r.iterations);
        self.stats.gmres_iterations += iterations as u64;
        let (outcome, omega) = match result {
            Ok(r) if r.outcome == L2kOutcome::CertifiedHit && self.certified(r, cx) => {
                self.stats.certified_hits += 1;
                self.stats.consecutive_hits += 1;
                self.stats.consecutive_fallbacks = 0;
                (CertifiedHit, r.omega)
            }
            other => {
                let direct = other.and_then(|mut r| {
                    if r.outcome == L2kOutcome::CertifiedHit {
                        // Passed the live residual but failed the cx bound.
                        self.solver.clear_frozen();
                        r = self.solver.solve(key, values, rhs, &mut self.candidate)?;
                    }
                    if !self.certified(r, cx) {
                        return Err(error("direct Newton solution failed certification"));
                    }
                    Ok(r)
                });
                // Helix counts successful numeric updates. L2-K can still
                // return an error after one, during its live residual check.
                let lu = self.lu_stats();
                let completed = lu.factor_calls + lu.refactor_calls;
                if completed > self.stats.direct_refactors {
                    self.stats.direct_refactors = completed;
                    self.stats.fallbacks += u64::from(bypass.is_none());
                    self.stats.cooldown_bypasses += u64::from(bypass == Some(Cooldown));
                }
                let r = direct?;
                self.stats.consecutive_hits = 0;
                self.stats.consecutive_fallbacks = if bypass.is_none() {
                    self.stats.consecutive_fallbacks + 1
                } else {
                    0
                };
                self.base.copy_from_slice(values);
                self.union.fill(false);
                self.touches = 0;
                self.epoch = SEED;
                (bypass.unwrap_or(Fallback), r.omega)
            }
        };
        let s = &mut self.stats;
        if outcome == PolicyBypass
            || s.consecutive_fallbacks >= cfg.fallback_limit
            || iterations >= cfg.direct_cost
        {
            s.cooldown_remaining = cfg.cooldown_steps;
        }
        s.max_omega = s.max_omega.max(omega);
        if self.solver.frozen_key().is_none() {
            // An automatic Helix repivot also ends the adaptive epoch.
            self.invalidate();
        }
        x.copy_from_slice(&self.candidate);
        Ok(D1Report {
            outcome,
            omega,
            iterations,
            active_fraction,
            flip_ratio,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{D1Outcome::*, *};

    fn step<'a>(values: &'a [f64], rhs: &'a [f64]) -> D1Step<'a> {
        D1Step {
            key: L2kEpochKey {
                lu_instance_id: 1,
                factor_gen: 1,
                topo_gen: 1,
                k_bits: 0,
                order: 1,
                gmin_bits: 0,
                temp_bits: 0,
            },
            values,
            rhs,
            cx: None,
            measurements: None,
        }
    }

    #[test]
    fn analyze_rejects_empty_or_mismatched_csc() -> Result<()> {
        let cfg = D1Config::default();
        let (empty, _) = CscPattern::try_from_triplets::<false>(0, &[])?;
        assert!(D1SpeculativeController::analyze(&empty, &[], 1, cfg).is_err());
        let (p, _) = CscPattern::try_from_triplets::<false>(1, &[(0, 0, 1.)])?;
        for values in [&[][..], &[1., 2.]] {
            assert!(D1SpeculativeController::analyze(&p, values, 1, cfg).is_err());
        }
        Ok(())
    }

    #[test]
    fn bound_requires_two_positive_factors() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(1, &[(0, 0, 1.)])?;
        let analyze = |cfg| D1SpeculativeController::analyze(&p, &a, 1, cfg);
        let defaults = D1Config::default();
        for bad in [0., -1., 1., 10., f64::NAN, f64::INFINITY] {
            let mut cfg = defaults;
            cfg.l2k.omega_tol = bad;
            assert!(analyze(cfg).is_err());
        }
        for reltol in [0., -1., 0.1, 1., f64::NAN, f64::INFINITY] {
            assert!(analyze(D1Config { reltol, ..defaults }).is_err());
        }
        let mut s = analyze(defaults)?;
        assert!(s.bounded(&a));
        s.config.reltol = 0.09;
        s.config.l2k.omega_tol = 10.;
        assert!(!s.bounded(&a));
        Ok(())
    }

    #[test]
    fn small_backward_error_can_hide_large_forward_error() -> Result<()> {
        // The tiny change to column zero moves x from [1, 0] to
        // [16/15, -1/15]. One Arnoldi step still passes the live omega test.
        let d = 2_f64.powi(-40);
        let (p, a) = CscPattern::try_from_triplets::<false>(
            2,
            &[(0, 0, 1.), (1, 0, 1.), (0, 1, 1.), (1, 1, 1. + d)],
        )?;
        let cfg = D1Config {
            max_active_fraction: 1.,
            ..Default::default()
        };
        let mut s = D1SpeculativeController::analyze(&p, &a, 1, cfg)?;
        let mut x = [0.; 2];
        let seed = step(&a, &[1., 1.]);
        let changed = [1., 1. + d / 16., 1., 1. + d];
        let mut live = step(&changed, seed.rhs);
        s.solve(seed, &mut x)?;
        assert_eq!(s.solve(live, &mut x)?.outcome, PolicyBypass);
        s.on_rollback();
        s.solve(seed, &mut x)?;
        live.cx = Some(&[16. / 15., -1. / 15.]);
        let report = s.solve(live, &mut x)?;
        assert_eq!((report.outcome, report.iterations), (Fallback, 1));
        assert_eq!(s.solver.stats().hits, 1);
        assert_eq!((s.stats().certified_hits, s.stats().fallbacks), (0, 1));
        assert!((x[1] + 1. / 15.).abs() < 1e-3);
        Ok(())
    }

    #[test]
    fn failed_certification_is_atomic_and_retires_the_factor() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(1, &[(0, 0, 1.)])?;
        let cfg = D1Config {
            max_active_fraction: 1.,
            ..Default::default()
        };
        let mut s = D1SpeculativeController::analyze(&p, &a, 1, cfg)?;
        let seed = step(&a, &[2.]);
        let mut x = [0.];
        for bad in [
            step(&[f64::NAN], seed.rhs),
            step(&a, &[f64::INFINITY]),
            D1Step {
                cx: Some(&[1.]),
                ..step(&[0.], seed.rhs)
            },
            step(&[], seed.rhs),
            D1Step {
                cx: Some(&[f64::NAN]),
                ..seed
            },
            D1Step {
                cx: Some(&[0.]),
                ..seed
            },
        ] {
            assert_eq!(s.solve(seed, &mut x)?.outcome, DirectSeed);
            x[0] = 42.;
            assert!(s.solve(bad, &mut x).is_err());
            assert_eq!(x, [42.]);
            assert_eq!(s.solver.frozen_key(), None);
        }
        assert_eq!(s.stats().certified_hits, 0);
        assert_eq!(s.stats().failed_solves, 6);
        // Six seeds and one completed cx retry. The singular factor failed.
        assert_eq!(s.solver.stats().fallbacks, 1);
        assert_eq!((s.stats().direct_refactors, s.stats().fallbacks), (7, 1));
        assert_eq!(s.estimated_work_factor(), None);
        Ok(())
    }

    #[test]
    fn expensive_hit_cools_down_and_charges_every_iteration() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(2, &[(0, 0, 1.), (1, 1, 1.)])?;
        let cfg = D1Config {
            max_active_fraction: 1.,
            direct_cost: 1,
            cooldown_steps: 1,
            ..Default::default()
        };
        let mut s = D1SpeculativeController::analyze(&p, &a, 1, cfg)?;
        let mut x = [0.; 2];
        let live = step(&[1., 2.], &[1.; 2]);
        s.solve(step(&a, live.rhs), &mut x)?;
        let hit = s.solve(live, &mut x)?;
        assert_eq!((hit.outcome, hit.iterations), (CertifiedHit, 2));
        assert_eq!(s.estimated_work_factor(), Some(2. / 3.));
        assert_eq!(s.solve(live, &mut x)?.outcome, Cooldown);
        assert_eq!(s.solve(live, &mut x)?.outcome, CertifiedHit);
        Ok(())
    }
}
