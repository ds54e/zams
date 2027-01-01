//! Opt-in L2-K for repeated Newton solves on one CSC pattern. A certified
//! direct solve freezes the private Helix factor. Only that factor can be
//! used as M, and every answer is checked against the current A and b.
//! Keep the epoch fixed for ordinary nonlinear stamp changes. Signal both
//! sides of a checkpoint with [`L2kSolver::on_checkpoint`].

use super::{CscPattern, HelixLu, LuStats, RefactorStatus};
use crate::linear::SparseFactor;
use crate::{error, Circuit, Result};

use zams_lin::sparse_lu::stale_lu_gmres::{FrozenLu, Krylov as Gmres, Preconditioner};
pub use zams_lin::sparse_lu::stale_lu_gmres::{
    L2kConfig, L2kEpochKey, L2kOutcome, L2kReport, L2kStats,
};

impl Circuit {
    /// Opt into partial refactor fallback and limit transient
    /// [`StaleLuGmres`](crate::SparseLuMode::StaleLuGmres) trials to
    /// `abs(k - seed_k) / seed_k <= width`. Zero requires an exact match.
    /// Only a successful direct solve moves the center. The default `None`
    /// retains unrestricted trials and full factorization on a miss.
    pub fn set_stale_lu_coefficient_band(&mut self, width: Option<f64>) -> Result<()> {
        if width.is_some_and(|w| !w.is_finite() || w < 0.) {
            return Err(error("stale LU band must be finite and nonnegative"));
        }
        self.stale_lu_band = width;
        Ok(())
    }
}

// Keep the shared Arnoldi implementation. Its two orthogonalization passes
// use serial index-order dots and separate multiplies and adds regardless
// of the triangular solve budget. Only the residual uses product tails.
#[derive(Debug)]
pub(crate) struct Krylov {
    gmres: Gmres,
    claimed: Vec<bool>,
    rejected: u64,
}

impl Krylov {
    pub(crate) fn for_newton(n: usize) -> Self {
        Self {
            gmres: Gmres::for_newton(n),
            claimed: vec![false; n],
            rejected: 0,
        }
    }

    pub(crate) fn lu_stats(&self, lu: LuStats) -> LuStats {
        let mut stats = self.gmres.lu_stats(lu);
        stats.gmres_fallbacks += self.rejected;
        stats
    }

    pub(crate) fn try_newton(
        &mut self,
        lu: &SparseFactor,
        seed_k: f64,
        pattern: &CscPattern,
        values: &[f64],
        b: &[f64],
    ) -> Option<&[f64]> {
        if self.claimed.len() != pattern.n {
            *self = Self::for_newton(pattern.n);
        }
        if b.len() != pattern.n || !self.certify_rank(pattern, values) {
            self.rejected += 1;
            return None;
        }
        self.gmres.try_newton(lu, seed_k, pattern, values, b)
    }

    // A compatible RHS (even a nonzero one) can miss the entire nullspace.
    // Distinct dominant rows permute the live columns onto a strict diagonal.
    // By the triangle inequality ||Ax||_1 >= min_j (pivot_j - off_j) ||x||_1.
    // Round the margin down and the norm up. Inconclusive stamps go direct.
    fn certify_rank(&mut self, pattern: &CscPattern, values: &[f64]) -> bool {
        if pattern.n == 0 || values.len() != pattern.row_idx.len() {
            return false;
        }
        self.claimed.fill(false);
        let mut margin = f64::INFINITY;
        let mut norm = 0_f64;
        for j in 0..pattern.n {
            let (mut row, mut pivot, mut off) = (0, 0., 0_f64);
            for s in pattern.column(j) {
                let mut a = values[s].abs();
                if a > pivot {
                    row = pattern.row_idx[s];
                    std::mem::swap(&mut pivot, &mut a);
                }
                off = (off + a).next_up();
            }
            if !pivot.is_finite() || !off.is_finite() || pivot <= off || self.claimed[row] {
                return false;
            }
            self.claimed[row] = true;
            margin = margin.min((pivot - off).next_down());
            norm = norm.max((pivot + off).next_up());
        }
        // Keep a decade of headroom over the Newton relative residual.
        (margin / norm).next_down() > crate::linear::rank_threshold(pattern.n).max(1e-10)
    }
}

impl Preconditioner for SparseFactor {
    fn matches_chord(&self, seed_k: f64, values: &[f64]) -> bool {
        self.matches_chord(seed_k, values)
    }
    fn solve(&self, x: &mut [f64], work: &mut [f64]) {
        self.solve(x, work)
    }
}

/// The simulator uses HELIX for both direct solves and frozen preconditioning.
pub type L2kSolver<'a> = zams_lin::sparse_lu::stale_lu_gmres::L2kSolver<'a, HelixLu>;

impl FrozenLu for HelixLu {
    fn analyze(pattern: &CscPattern, values: &[f64], workers: usize) -> Result<Self> {
        Self::analyze(pattern, values, workers)
    }
    fn factor(&mut self, values: &[f64]) -> Result<()> {
        self.factor(values)
    }
    fn refactor(&mut self, values: &[f64]) -> Result<RefactorStatus> {
        self.refactor(values)
    }
    fn solve(&self, x: &mut [f64], work: &mut [f64]) {
        self.solve(x, work)
    }
    fn stats(&self) -> LuStats {
        self.stats()
    }
    fn invalidate_numeric(&mut self) {
        self.invalidate_numeric()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{Backend, Matrix};
    use crate::{CircuitBuilder, SparseLuMode, GROUND};

    const KEY: L2kEpochKey = L2kEpochKey {
        lu_instance_id: 1,
        factor_gen: 1,
        topo_gen: 1,
        k_bits: 0,
        order: 1,
        gmin_bits: 0,
        temp_bits: 0,
    };

    #[test]
    fn newton_rejects_compatible_singular_and_ill_conditioned_stamps() -> Result<()> {
        let mut a = Matrix::new(2);
        for i in 0..2 {
            a.add(i, i, 2.);
            a.add(i, 1 - i, 1.);
        }
        let p = CscPattern::from_matrix(&a)?.pattern;
        let mut lu = SparseFactor::analyze(&a)?;
        lu.factor(&a)?;
        lu.record_stage(1., &[2., 1., 1., 2.]);
        let mut w = Krylov::for_newton(2);
        // All have the exact solution [1, 1]. Include unequal proportional
        // rows in both orders, and swap the columns independently.
        for values in [
            [1., 1., 1., 1.],
            [1., 2., 4., 8.],
            [2., 1., 8., 4.],
            [4., 8., 1., 2.],
            [1., 1., 1., 1. + 1e-13],
            [1., 0., 0., 1e-13],
        ] {
            for scale in [1., 2_f64.powi(-400), 2_f64.powi(400)] {
                let v = values.map(|x| x * scale);
                let b = [v[0] + v[2], v[1] + v[3]];
                assert!(w.try_newton(&lu, 1., &p, &v, &b).is_none());
            }
        }
        let stats = w.lu_stats(lu.stats());
        assert_eq!(
            (stats.gmres_hits, stats.gmres_iters, stats.gmres_fallbacks),
            (0, 0, 18)
        );
        assert!(w
            .try_newton(&lu, 1., &p, &[0., 2., 2., 0.], &[2., 2.])
            .is_some());
        Ok(())
    }

    fn rc_bank() -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        for i in 0..32 {
            let p = b.node(&format!("p{i}"));
            b.resistor(p, GROUND, 1.);
            b.capacitor(p, GROUND, (1_u64 << i) as f64);
        }
        b.build()
    }

    #[test]
    fn coefficient_band_is_inert_under_default_policy() -> Result<()> {
        let mut c = rc_bank()?;
        assert_eq!(c.sparse_lu_mode, SparseLuMode::CrossStageRefactor);
        assert_eq!(c.stale_lu_band, None);
        for invalid in [f64::NAN, -0.01, f64::INFINITY] {
            assert!(c.set_stale_lu_coefficient_band(Some(invalid)).is_err());
        }
        let reference = c.worker_clone()?;
        c.set_stale_lu_coefficient_band(Some(0.125))?;
        for k in [1., 1.125, 1.25, 1.] {
            let solve = |c: &Circuit| -> Result<_> {
                let (x, _) = c.stage(1., &[0.; 32], k, &[1.; 32], &Backend::Sparse)?;
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(solve(&c)?, solve(&reference)?);
            assert_eq!(c.sparse_lu_stats(), reference.sparse_lu_stats());
            assert_eq!(c.sparse_lu_stats().gmres_hits, 0);
        }
        Ok(())
    }

    #[test]
    fn coefficient_band_hits_and_budget_fallback_are_bit_exact_across_workers() -> Result<()> {
        let run = |workers| -> Result<_> {
            let mut c = rc_bank()?;
            c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
            c.set_stale_lu_coefficient_band(Some(1e14))?;
            c.set_osdi_workers(workers);
            let mut trace = Vec::new();
            for k in [1e-14, 1., 1.125] {
                let (x, _) = c.stage(1., &[0.; 32], k, &[1.; 32], &Backend::Sparse)?;
                for (i, &v) in x.iter().enumerate() {
                    assert!((v * (1. + k * (1_u64 << i) as f64) - 1.).abs() < 1e-11);
                    trace.push(v.to_bits());
                }
                if k == 1. {
                    let stats = c.sparse_lu_stats();
                    assert_eq!((stats.gmres_fallbacks, stats.gmres_iters), (1, 16));
                    assert_eq!(stats.refactor_calls, 1);
                }
            }
            let stats = c.sparse_lu_stats();
            assert_eq!(stats.gmres_hits, 1);
            assert!(stats.gmres_iters > 17);
            Ok((trace, stats))
        };
        let serial = run(1)?;
        for workers in [4, 8] {
            assert_eq!(serial, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn small_qr_residual_can_hide_a_bad_row() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(2, &[(0, 0, 1.), (1, 1, 1.)])?;
        let mut solver = L2kSolver::analyze(&p, &a, 1, L2kConfig::default())?;
        let b = [1., 1e-16];
        let mut x = [0.; 2];
        solver.solve(KEY, &a, &b, &mut x)?;
        // After one step the normwise residual is about 1e-16. Row 1
        // has relative defect 1/3 on the live matrix, zero on the seed.
        let report = solver.solve(KEY, &[1., 2.], &b, &mut x)?;
        assert_eq!(report.iterations, 1);
        assert_eq!(report.outcome, L2kOutcome::DirectRefactorFallback);
        assert_eq!(x, [1., 5e-17]);
        assert_eq!(
            solver.stats(),
            L2kStats {
                hits: 0,
                fallbacks: 1
            }
        );
        Ok(())
    }

    #[test]
    fn restart_uses_true_residual_for_nonsymmetric_operator() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(
            3,
            &[(0, 0, 1.), (0, 1, 0.), (1, 1, 1.), (1, 2, 0.), (2, 2, 1.)],
        )?;
        let config = L2kConfig {
            restart: 2,
            max_iters: 32,
            ..L2kConfig::default()
        };
        let mut solver = L2kSolver::analyze(&p, &a, 1, config)?;
        let mut x = [0.; 3];
        let b = [1.25, 2.375, 3.];
        solver.solve(KEY, &a, &b, &mut x)?;
        let report = solver.solve(KEY, &[1., 0.125, 1., 0.125, 1.], &b, &mut x)?;
        assert_eq!(report.outcome, L2kOutcome::CertifiedHit);
        assert!(report.iterations > config.restart);
        for (v, exact) in x.into_iter().zip([1., 2., 3.]) {
            assert!((v - exact).abs() < 1e-9);
        }
        let zero = solver.solve(KEY, &a, &[0.; 3], &mut x)?;
        assert_eq!((zero.iterations, zero.omega), (0, 0.));
        assert_eq!(x, [0.; 3]);
        Ok(())
    }

    #[test]
    fn stagnation_then_automatic_repivot_retires_the_key() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(
            2,
            &[(0, 0, 1.), (1, 0, 0.), (0, 1, 0.), (1, 1, 1.)],
        )?;
        let config = L2kConfig {
            restart: 1,
            ..L2kConfig::default()
        };
        let mut solver = L2kSolver::analyze(&p, &a, 1, config)?;
        let b = [1., 0.];
        let mut x = [0.; 2];
        solver.solve(KEY, &a, &b, &mut x)?;
        // The first search direction is orthogonal to b. The optimal
        // correction vanishes and the fixed pivot has become zero.
        let report = solver.solve(KEY, &[0., 1., 1., 0.], &b, &mut x)?;
        assert_eq!(report.outcome, L2kOutcome::DirectRefactorFallback);
        assert_eq!(report.iterations, 1);
        assert_eq!(x, [0., 1.]);
        assert!(solver.lu_stats().repivots > 0);
        assert_eq!(solver.frozen_key(), None);
        let fresh = solver.solve(KEY, &a, &b, &mut x)?;
        assert_eq!(fresh.outcome, L2kOutcome::DirectSeed);
        Ok(())
    }

    #[test]
    fn failed_refactor_or_certificate_cannot_publish_or_seed() -> Result<()> {
        let (p, a) = CscPattern::try_from_triplets::<false>(1, &[(0, 0, 1.)])?;
        let config = L2kConfig {
            omega_tol: 1e-30,
            ..L2kConfig::default()
        };
        let mut solver = L2kSolver::analyze(&p, &a, 1, config)?;
        let mut x = [42.];
        // 3 * round(1/3) rounds to 1. Its product tail exposes the error
        // even in the direct solution at this deliberately tight tolerance.
        for value in [3., 0., f64::NAN, f64::INFINITY] {
            let seed = solver.solve(KEY, &a, &[2.], &mut x)?;
            assert_eq!(seed.outcome, L2kOutcome::DirectSeed);
            assert!(solver.solve(KEY, &[value], &[1.], &mut x).is_err());
            assert_eq!(x, [2.]);
            assert_eq!(solver.frozen_key(), None);
        }
        assert_eq!(
            solver.stats(),
            L2kStats {
                hits: 0,
                fallbacks: 2
            }
        );
        assert!(solver.solve(KEY, &[3.], &[1.], &mut x).is_err());
        assert_eq!(solver.frozen_key(), None);
        Ok(())
    }
}
