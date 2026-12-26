//! Opt-in L2-K for repeated Newton solves on one CSC pattern. A certified
//! direct solve freezes the private Helix factor. Only that factor can be
//! used as M, and every answer is checked against the current A and b.
//! Keep the epoch fixed for ordinary nonlinear stamp changes. Signal both
//! sides of a checkpoint with [`L2kSolver::on_checkpoint`].

use super::{CscPattern, HelixLu, LuStats, RefactorStatus};
use crate::linear::{all_finite, two_sum, SparseFactor};
use crate::{error, Result};

/// Identity and generation of the caller's LU epoch, plus the exact
/// integration, topology and bias state. Pass floating-point fields as bits.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct L2kEpochKey {
    pub lu_instance_id: u64,
    pub factor_gen: u64,
    pub topo_gen: u64,
    pub k_bits: u64,
    pub order: u8,
    pub gmin_bits: u64,
    pub temp_bits: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct L2kConfig {
    /// Maximum directions per cycle. Storage is O(n * restart).
    pub restart: usize,
    /// Total step budget across all cycles.
    pub max_iters: usize,
    /// Positive componentwise tolerance, at most 1e-10.
    pub omega_tol: f64,
}

impl Default for L2kConfig {
    fn default() -> Self {
        Self {
            restart: 8,
            max_iters: 16,
            omega_tol: 1e-10,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum L2kOutcome {
    /// Initial factorization or the first solve after invalidation.
    DirectSeed,
    CertifiedHit,
    DirectRefactorFallback,
}

#[derive(Clone, Copy, Debug)]
pub struct L2kReport {
    pub outcome: L2kOutcome,
    pub omega: f64,
    /// Total Arnoldi steps, including any discarded before a fallback.
    pub iterations: usize,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct L2kStats {
    pub hits: u64,
    /// Direct refactors triggered by failed trials, including refactor errors.
    pub fallbacks: u64,
}

/// Reuse requires an unchanged epoch and pattern. Analyze again for a new
/// sparsity pattern. Neither the factor nor a seed flag is caller-mutable.
pub struct L2kSolver<'a> {
    pattern: &'a CscPattern,
    lu: HelixLu,
    config: L2kConfig,
    frozen: Option<L2kEpochKey>,
    scratch: Krylov,
}

impl<'a> L2kSolver<'a> {
    /// Analyze a representative stamp. The first solve always factors its
    /// own live values and checks the direct result before enabling reuse.
    pub fn analyze(
        pattern: &'a CscPattern,
        values: &[f64],
        workers: usize,
        config: L2kConfig,
    ) -> Result<Self> {
        if pattern.n == 0
            || config.restart == 0
            || config.max_iters == 0
            || !(0. < config.omega_tol && config.omega_tol <= 1e-10)
        {
            return Err(error(
                "invalid L2-K dimension, iteration limit or tolerance",
            ));
        }
        let lu = HelixLu::analyze(pattern, values, workers)?;
        Ok(Self {
            pattern,
            lu,
            config,
            frozen: None,
            scratch: Krylov::new(pattern.n, config.restart.min(config.max_iters)),
        })
    }

    pub fn stats(&self) -> L2kStats {
        self.scratch.stats
    }

    pub fn lu_stats(&self) -> LuStats {
        self.scratch.lu_stats(self.lu.stats())
    }

    pub fn frozen_key(&self) -> Option<L2kEpochKey> {
        self.frozen
    }

    pub fn clear_frozen(&mut self) {
        self.frozen = None;
        self.lu.invalidate_numeric();
    }

    /// Call on both checkpoint capture and restore.
    pub fn on_checkpoint(&mut self) {
        self.clear_frozen();
    }

    pub fn on_rollback(&mut self) {
        self.clear_frozen();
    }

    pub fn on_repivot(&mut self) {
        self.clear_frozen();
    }

    /// Solve in original coordinates. On failure x is untouched and there
    /// is no reusable factor. Cold starts count as neither hits nor misses.
    pub fn solve(
        &mut self,
        key: L2kEpochKey,
        values: &[f64],
        b: &[f64],
        x: &mut [f64],
    ) -> Result<L2kReport> {
        let pattern = self.pattern;
        if values.len() != pattern.row_idx.len()
            || b.len() != pattern.n
            || x.len() != pattern.n
            || !all_finite(values)
            || !all_finite(b)
        {
            self.clear_frozen();
            return Err(error("invalid L2-K CSC values or vectors"));
        }
        if self.frozen.is_some_and(|old| old != key) {
            self.clear_frozen();
        }
        let live = Live { pattern, values, b };
        let w = &mut self.scratch;
        w.iterations = 0;
        let (outcome, repivoted) = if self.frozen.is_some() {
            let trial = w.gmres(|x, work| self.lu.solve(x, work), &live, self.config);
            w.record(trial.is_some());
            if let Some(omega) = trial {
                x.copy_from_slice(&w.x);
                return Ok(L2kReport {
                    outcome: L2kOutcome::CertifiedHit,
                    omega,
                    iterations: w.iterations,
                });
            }
            // Retire the key before any fallible mutation. Helix needs the
            // old numeric data for its fixed-pivot refactor.
            self.frozen = None;
            let status = self.lu.refactor(values)?;
            (
                L2kOutcome::DirectRefactorFallback,
                status == RefactorStatus::Repivoted,
            )
        } else {
            let repivots = self.lu.stats().repivots;
            self.lu.factor(values)?;
            (L2kOutcome::DirectSeed, self.lu.stats().repivots != repivots)
        };

        w.x.copy_from_slice(b);
        self.lu.solve(&mut w.x, &mut w.work);
        let omega = live.certify(&w.x, &mut w.r, &mut w.rows);
        if !omega.is_finite() || omega > self.config.omega_tol {
            self.clear_frozen();
            return Err(error("L2-K direct solve failed live backward-error check"));
        }
        x.copy_from_slice(&w.x);
        let iterations = w.iterations;
        if repivoted {
            self.on_repivot();
        } else {
            self.frozen = Some(key);
        }
        Ok(L2kReport {
            outcome,
            omega,
            iterations,
        })
    }
}

/// A single immutable borrow supplies both the operator and its certificate.
struct Live<'a> {
    pattern: &'a CscPattern,
    values: &'a [f64],
    b: &'a [f64],
}

impl Live<'_> {
    // A compatible RHS can conceal a lost equation or an undetermined
    // variable. Check active entries, not just the frozen slot counts.
    fn supported(&self, rows: &mut [f64]) -> bool {
        rows.fill(0.);
        for j in 0..self.pattern.n {
            let mut active = false;
            for s in self.pattern.column(j) {
                let a = self.values[s];
                if !a.is_finite() {
                    return false;
                }
                if a != 0. {
                    rows[self.pattern.row_idx[s]] = 1.;
                    active = true;
                }
            }
            if !active {
                return false;
            }
        }
        !rows.contains(&0.)
    }

    fn multiply(&self, x: &[f64], out: &mut [f64]) {
        out.fill(0.);
        for (j, &v) in x.iter().enumerate() {
            for s in self.pattern.column(j) {
                out[self.pattern.row_idx[s]] += self.values[s] * v;
            }
        }
    }

    // Scatter b - A*x in ascending column order. Keep the low parts of
    // both the product and the addition, including cancellation against b.
    // The true residual also starts the next cycle on a restart.
    fn certify(&self, x: &[f64], r: &mut [f64], rows: &mut [[f64; 2]]) -> f64 {
        if !all_finite(x) {
            return f64::INFINITY;
        }
        r.copy_from_slice(self.b);
        for (row, &b) in rows.iter_mut().zip(self.b) {
            *row = [0., b.abs()];
        }
        for (j, &v) in x.iter().enumerate() {
            for s in self.pattern.column(j) {
                let i = self.pattern.row_idx[s];
                let a = -self.values[s];
                let p = a * v;
                let (sum, low) = two_sum(r[i], p);
                r[i] = sum;
                let [tail, scale] = &mut rows[i];
                *tail += low + a.mul_add(v, -p);
                *scale += p.abs();
                // Do not mistake product underflow for an exactly zero row.
                if p == 0. && a != 0. && v != 0. {
                    *scale += f64::from_bits(1);
                }
            }
        }
        // xGERFS uses n+1 terms and unit roundoff. In an identically zero
        // equation the Oettli–Prager convention is 0/0 = 0.
        let safe1 = (x.len() + 1) as f64 * f64::MIN_POSITIVE;
        let safe2 = safe1 / (0.5 * f64::EPSILON);
        let mut omega = 0_f64;
        for (ri, &[tail, scale]) in r.iter_mut().zip(rows.iter()) {
            *ri += tail;
            if !ri.is_finite() || !scale.is_finite() {
                return f64::INFINITY;
            }
            let ratio = if scale > safe2 {
                ri.abs() / scale
            } else if scale == 0. && *ri == 0. {
                0.
            } else {
                (ri.abs() + safe1) / (scale + safe1)
            };
            omega = omega.max(ratio);
        }
        omega
    }
}

// All vector reductions follow index order regardless of the Helix budget.
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn norm(x: &[f64]) -> f64 {
    let squared = dot(x, x);
    if squared.is_normal() || squared.is_nan() {
        return squared.sqrt();
    }
    // Rescale when squaring a finite vector can underflow or overflow.
    let scale = x.iter().fold(0_f64, |s, a| s.max(a.abs()));
    if scale == 0. || !scale.is_finite() {
        return scale;
    }
    scale * x.iter().map(|a| (a / scale).powi(2)).sum::<f64>().sqrt()
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (dst, src) in y.iter_mut().zip(x) {
        *dst += a * src;
    }
}

#[derive(Debug)]
pub(crate) struct Krylov {
    x: Vec<f64>,
    r: Vec<f64>,
    rows: Vec<[f64; 2]>,
    work: Vec<f64>,
    v: Vec<Vec<f64>>,
    z: Vec<Vec<f64>>,
    h: Vec<Vec<f64>>,
    rotations: Vec<(f64, f64)>,
    g: Vec<f64>,
    iterations: usize,
    total_iterations: u64,
    stats: L2kStats,
}

impl Krylov {
    const NEWTON: L2kConfig = L2kConfig {
        restart: 16,
        max_iters: 16,
        omega_tol: 1e-11,
    };

    pub(crate) fn for_newton(n: usize) -> Self {
        Self::new(n, Self::NEWTON.restart)
    }

    pub(crate) fn lu_stats(&self, mut lu: LuStats) -> LuStats {
        lu.gmres_hits = self.stats.hits;
        lu.gmres_iters = self.total_iterations;
        lu.gmres_fallbacks = self.stats.fallbacks;
        lu
    }

    // The circuit owns the factor and its frozen slot map. Never publish a
    // trial vector or apply refinement using a factor of a different stamp.
    pub(crate) fn try_newton(
        &mut self,
        lu: &SparseFactor,
        seed_k: f64,
        pattern: &CscPattern,
        values: &[f64],
        b: &[f64],
    ) -> Option<&[f64]> {
        // A workspace can inherit scratch from a different circuit. Even the
        // support check below indexes it by the live pattern's row numbers.
        if self.x.len() != pattern.n {
            *self = Self::for_newton(pattern.n);
        }
        let live = Live { pattern, values, b };
        self.iterations = 0;
        // Check the compensated b - A*x, independent of the QR estimate.
        // A homogeneous RHS alone cannot establish rank on a changed A.
        let hit = all_finite(b)
            && (b.iter().any(|&v| v != 0.) || lu.matches_chord(seed_k, values))
            && live.supported(&mut self.r)
            && !pattern.weak_reference_warning(values, &mut self.x, &mut self.work)
            && self
                .gmres(|x, w| lu.solve(x, w), &live, Self::NEWTON)
                .is_some()
            && norm(&self.r) <= 1e-11 * norm(b);
        self.record(hit);
        hit.then_some(&self.x)
    }

    fn record(&mut self, hit: bool) {
        self.total_iterations += self.iterations as u64;
        if hit {
            self.stats.hits += 1;
        } else {
            self.stats.fallbacks += 1;
        }
    }

    fn new(n: usize, restart: usize) -> Self {
        let m = restart.min(n);
        Self {
            x: vec![0.; n],
            r: vec![0.; n],
            rows: vec![[0.; 2]; n],
            work: vec![0.; n],
            v: vec![vec![0.; n]; m],
            z: vec![vec![0.; n]; m],
            h: vec![vec![0.; m]; m],
            rotations: vec![(0., 0.); m],
            g: vec![0.; m + 1],
            iterations: 0,
            total_iterations: 0,
            stats: L2kStats::default(),
        }
    }

    // One Arnoldi column of A M^-1. Store z = M^-1 v so forming the
    // correction costs no additional triangular solves.
    fn step(
        &mut self,
        j: usize,
        divisor: f64,
        solve: &impl Fn(&mut [f64], &mut [f64]),
        live: &Live<'_>,
    ) -> Option<f64> {
        for (v, &a) in self.v[j].iter_mut().zip(&self.r) {
            *v = a / divisor;
        }
        self.z[j].copy_from_slice(&self.v[j]);
        solve(&mut self.z[j], &mut self.work);
        if !all_finite(&self.z[j]) {
            return None;
        }
        live.multiply(&self.z[j], &mut self.r);
        let h = &mut self.h[j][..=j];
        h.fill(0.);
        for _ in 0..2 {
            for (hi, v) in h.iter_mut().zip(&self.v) {
                let a = dot(&self.r, v);
                *hi += a;
                axpy(&mut self.r, -a, v);
            }
        }
        let next = norm(&self.r);
        for (i, &(c, s)) in self.rotations[..j].iter().enumerate() {
            (h[i], h[i + 1]) = (c * h[i] + s * h[i + 1], c * h[i + 1] - s * h[i]);
        }
        let d = h[j].hypot(next);
        if d == 0. || !d.is_finite() {
            return None;
        }
        let (c, s) = (h[j] / d, next / d);
        self.rotations[j] = (c, s);
        h[j] = d;
        self.g[j + 1] = -s * self.g[j];
        self.g[j] *= c;
        Some(next)
    }

    fn gmres(
        &mut self,
        solve: impl Fn(&mut [f64], &mut [f64]),
        live: &Live<'_>,
        config: L2kConfig,
    ) -> Option<f64> {
        self.x.fill(0.);
        self.r.copy_from_slice(live.b);
        let mut beta = norm(&self.r);
        // Leave headroom for small rows and forward accuracy. QR only
        // decides when to form a candidate for the live test.
        let target = beta * config.omega_tol.min(1e-13);
        loop {
            if !beta.is_finite() {
                return None;
            }
            self.g[0] = beta;
            let mut used = 0;
            let mut divisor = beta;
            let m = self.v.len().min(config.max_iters - self.iterations);
            while used < m && divisor > 0. && self.g[used].abs() > target {
                self.iterations += 1;
                divisor = self.step(used, divisor, &solve, live)?;
                used += 1;
            }
            // Back substitute the rotated Hessenberg system in place.
            for j in (0..used).rev() {
                let y = self.g[j] / self.h[j][j];
                axpy(&mut self.x, y, &self.z[j]);
                axpy(&mut self.g[..j], -y, &self.h[j][..j]);
            }
            let omega = live.certify(&self.x, &mut self.r, &mut self.rows);
            if omega.is_finite() && omega <= config.omega_tol {
                return Some(omega);
            }
            // Restart only at a full cycle boundary with measured progress.
            // A rejected final candidate, breakdown or stall goes direct.
            if !omega.is_finite()
                || self.iterations >= config.max_iters
                || divisor == 0.
                || self.g[used].abs() <= target
            {
                return None;
            }
            let residual = norm(&self.r);
            if residual >= beta {
                return None;
            }
            beta = residual;
        }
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

    #[test]
    fn compensated_live_rows_and_safe_denominators() -> Result<()> {
        let (p, a) =
            CscPattern::try_from_triplets::<false>(3, &[(0, 0, 1e16), (0, 1, 1.), (0, 2, -1e16)])?;
        let mut r = [0.; 3];
        let live = Live {
            pattern: &p,
            values: &a,
            b: &[0.; 3],
        };
        let omega = live.certify(&[1.; 3], &mut r, &mut [[0.; 2]; 3]);
        assert_eq!(r, [-1., 0., 0.]);
        assert_eq!(omega, 1. / 2e16);

        let (p, _) = CscPattern::try_from_triplets::<false>(1, &[(0, 0, 1.)])?;
        let check = |a, b, x| {
            let live = Live {
                pattern: &p,
                values: &[a],
                b: &[b],
            };
            live.certify(&[x], &mut [0.], &mut [[0.; 2]])
        };
        let tiny = f64::MIN_POSITIVE;
        assert_eq!(check(tiny, tiny, 1.), 0.5);
        assert_eq!(check(1., 0., 0.), 0.);
        assert!(check(tiny, 0., tiny) > 0.99);
        assert!(!check(f64::MAX, f64::MAX, 1.).is_finite());
        assert!(!check(1., 1., f64::NAN).is_finite());
        Ok(())
    }
}
