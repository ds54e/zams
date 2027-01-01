//! Opt-in L2-K for repeated Newton solves on one CSC pattern. A certified
//! direct solve freezes the private Helix factor. Only that factor can be
//! used as M, and every answer is checked against the current A and b.
//! Keep the epoch fixed for ordinary nonlinear stamp changes. Signal both
//! sides of a checkpoint with [`L2kSolver::on_checkpoint`].

use super::{CscPattern, HelixLu, LuStats, RefactorStatus};
use crate::linear::SparseFactor;
use crate::Result;

pub(crate) use zams_lin::sparse_lu::stale_lu_gmres::Krylov;
use zams_lin::sparse_lu::stale_lu_gmres::{FrozenLu, Preconditioner};
pub use zams_lin::sparse_lu::stale_lu_gmres::{
    L2kConfig, L2kEpochKey, L2kOutcome, L2kReport, L2kStats,
};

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
