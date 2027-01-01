//! Restarted, right-preconditioned GMRES and live residual certification.
use super::{CscPattern, LuStats, RefactorStatus};
use crate::linear::{all_finite, two_sum};
use crate::{error, Result};

/// The preconditioner stays frozen throughout a trial.
pub trait Preconditioner {
    fn matches_chord(&self, seed_k: f64, values: &[f64]) -> bool;
    fn solve(&self, x: &mut [f64], work: &mut [f64]);
}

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

/// A refactorable direct solver that can retire a stale numeric factor
/// while retaining its symbolic analysis.
pub trait FrozenLu: Sized {
    fn analyze(pattern: &CscPattern, values: &[f64], workers: usize) -> Result<Self>;
    fn factor(&mut self, values: &[f64]) -> Result<()>;
    fn refactor(&mut self, values: &[f64]) -> Result<RefactorStatus>;
    fn solve(&self, x: &mut [f64], work: &mut [f64]);
    fn stats(&self) -> LuStats;
    fn invalidate_numeric(&mut self);
}

/// Reuse requires an unchanged epoch and pattern. Analyze again for a new
/// sparsity pattern. Neither the factor nor a seed flag is caller-mutable.
pub struct L2kSolver<'a, F> {
    pattern: &'a CscPattern,
    lu: F,
    config: L2kConfig,
    frozen: Option<L2kEpochKey>,
    scratch: Krylov,
}

impl<'a, F: FrozenLu> L2kSolver<'a, F> {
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
        let lu = F::analyze(pattern, values, workers)?;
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
            // Retire the key before any fallible mutation. The backend needs the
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

// For a strictly dominant diagonal the minimum margin bounds
// ||Ax||_inf / ||x||_inf from below (take the largest component of x).
// Applying the same argument to the transpose bounds ||A^-1||_1.
struct Dominance {
    margin: f64,
    norm: f64,
}

impl Dominance {
    fn new() -> Self {
        Self {
            margin: f64::INFINITY,
            norm: 0.,
        }
    }

    // The absolute sum is rounded up, including the pivot. Round the
    // off-diagonal sum up and the resulting margin and rcond down.
    fn include(&mut self, pivot: f64, sum: f64) -> bool {
        if !sum.is_finite() {
            return false;
        }
        let off = (sum - pivot).next_up();
        self.margin = self.margin.min((pivot - off).next_down());
        self.norm = self.norm.max(sum);
        self.margin > 0.
    }

    fn rcond_bound(&self) -> f64 {
        (self.margin / self.norm).next_down()
    }
}

impl Live<'_> {
    // Even a nonzero compatible RHS can conceal a nullspace. Match each
    // column to a distinct dominant row and check the same permutation
    // in both norms, reusing the residual scratch for [pivot, row sum].
    fn certify_rank(&self, rows: &mut [[f64; 2]], off: &mut [f64]) -> bool {
        rows.fill([0.; 2]);
        let mut one = Dominance::new();
        for j in 0..self.pattern.n {
            let (mut row, mut pivot, mut sum) = (0, 0., 0_f64);
            for s in self.pattern.column(j) {
                let i = self.pattern.row_idx[s];
                let a = self.values[s].abs();
                if a > pivot {
                    row = i;
                    pivot = a;
                }
                sum = (sum + a).next_up();
                rows[i][1] = (rows[i][1] + a).next_up();
            }
            if !one.include(pivot, sum) || rows[row][0] != 0. {
                return false;
            }
            rows[row][0] = pivot;
        }
        let threshold = crate::linear::rank_threshold(self.pattern.n).max(1e-10);
        if one.rcond_bound() <= threshold {
            return false;
        }
        let mut infinity = Dominance::new();
        if rows
            .iter()
            .all(|&[pivot, sum]| infinity.include(pivot, sum))
            && infinity.rcond_bound() > threshold
        {
            return true;
        }

        self.weighted_row_bound(rows, off, one.margin) > threshold
    }

    // A tightly driven gate can appear in many drain equations.
    // Try strict row dominance of A D with positive column weights
    // <= 1. This preserves strict column dominance. For y = D^-1 x,
    // ||Ax||_inf = ||ADy||_inf >= margin * ||y||_inf >= margin * ||x||_inf.
    // Keep the original norm of A and require the same unique largest
    // entry in every unscaled row. D never enters the actual solve.
    fn weighted_row_bound(
        &self,
        rows: &mut [[f64; 2]],
        off: &mut [f64],
        column_margin: f64,
    ) -> f64 {
        let mut norm = 0_f64;
        for [pivot, sum] in rows.iter_mut() {
            if !sum.is_finite() {
                return 0.;
            }
            norm = norm.max(*sum);
            // Reduce only pivots with room for twice the original
            // off-diagonal sum and the minimum column margin.
            *sum = (2. * (*sum - *pivot + column_margin) / *pivot).min(1.);
        }
        off.fill(0.);
        for j in 0..self.pattern.n {
            // Column dominance above guarantees a unique pivot.
            let k = self
                .pattern
                .column(j)
                .max_by(|&s, &t| self.values[s].abs().total_cmp(&self.values[t].abs()))
                .unwrap();
            let weight = rows[self.pattern.row_idx[k]][1];
            for s in self.pattern.column(j) {
                if s != k {
                    let i = self.pattern.row_idx[s];
                    let a = self.values[s].abs();
                    if a >= rows[i][0] {
                        return 0.;
                    }
                    off[i] = (off[i] + (a * weight).next_up()).next_up();
                }
            }
        }
        let mut margin = f64::INFINITY;
        for (&[pivot, weight], &other) in rows.iter().zip(off.iter()) {
            margin = margin.min(((pivot * weight).next_down() - other).next_down());
        }
        (margin / norm).next_down()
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
pub struct Krylov {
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

    pub fn for_newton(n: usize) -> Self {
        Self::new(n, Self::NEWTON.restart)
    }

    pub fn lu_stats(&self, mut lu: LuStats) -> LuStats {
        lu.gmres_hits = self.stats.hits;
        lu.gmres_iters = self.total_iterations;
        lu.gmres_fallbacks = self.stats.fallbacks;
        lu
    }

    // The circuit owns the factor and its frozen slot map. Never publish a
    // trial vector or apply refinement using a factor of a different stamp.
    pub fn try_newton(
        &mut self,
        lu: &impl Preconditioner,
        seed_k: f64,
        pattern: &CscPattern,
        values: &[f64],
        b: &[f64],
    ) -> Option<&[f64]> {
        // A workspace can inherit scratch from a different circuit.
        if self.x.len() != pattern.n {
            *self = Self::for_newton(pattern.n);
        }
        let live = Live { pattern, values, b };
        self.iterations = 0;
        // Check the compensated b - A*x, independent of the QR estimate.
        // A homogeneous RHS alone cannot establish rank on a changed A.
        let hit = pattern.n != 0
            && b.len() == pattern.n
            && values.len() == pattern.row_idx.len()
            && all_finite(b)
            && (b.iter().any(|&v| v != 0.) || lu.matches_chord(seed_k, values))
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
        // Both public entry points must pass this before any Arnoldi
        // step or the zero-RHS shortcut can publish a candidate.
        if !live.certify_rank(&mut self.rows, &mut self.r) {
            return None;
        }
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
    use crate::Result;

    #[test]
    fn column_dominance_alone_cannot_certify_a_dense_first_row() -> Result<()> {
        const N: usize = 4096;
        let mut entries = vec![(0, 0, 2_f64.powi(-33))];
        for j in 1..N {
            entries.extend([(0, j, 3. / 8.), (j, j, 5. / 8.)]);
        }
        let (pattern, values) = CscPattern::try_from_triplets::<false>(N, &entries)?;
        // The column margin / norm is 2^-33 > 1e-10, yet the first
        // row has 4095 off-diagonal entries larger than its pivot.
        let live = Live {
            pattern: &pattern,
            values: &values,
            b: &[1.; N],
        };
        assert!(!live.certify_rank(&mut vec![[0.; 2]; N], &mut vec![0.; N]));
        Ok(())
    }

    #[test]
    fn weighted_row_dominance_keeps_the_unscaled_infinity_norm() -> Result<()> {
        // The last pivot sets both inverse norms. The original maximum
        // row sum is 5.5, while the maximum column sum is only 2.75.
        for (tiny, accepted) in [(3e-10, false), (1e-8, true)] {
            let mut entries = vec![(0, 0, 1.), (7, 7, tiny)];
            for j in 1..7 {
                entries.extend([(0, j, 0.75), (j, j, 2.)]);
            }
            let (pattern, values) = CscPattern::try_from_triplets::<false>(8, &entries)?;
            let live = Live {
                pattern: &pattern,
                values: &values,
                b: &[1.; 8],
            };
            assert_eq!(live.certify_rank(&mut [[0.; 2]; 8], &mut [0.; 8]), accepted);
        }
        Ok(())
    }

    #[test]
    fn strict_dominance_still_requires_both_condition_bounds() -> Result<()> {
        // The first row is strictly dominant by only 2^-36. Each
        // column has margin >= 1/2. Transposition swaps the two tests.
        for transpose in [false, true] {
            let mut entries = [
                (0, 0, 1.),
                (1, 1, 1.),
                (2, 2, 1.),
                (0, 1, 0.5),
                (0, 2, 0.5 - 2_f64.powi(-36)),
            ];
            if transpose {
                for (i, j, _) in &mut entries {
                    std::mem::swap(i, j);
                }
            }
            let (pattern, values) = CscPattern::try_from_triplets::<false>(3, &entries)?;
            let live = Live {
                pattern: &pattern,
                values: &values,
                b: &[1.; 3],
            };
            assert!(!live.certify_rank(&mut [[0.; 2]; 3], &mut [0.; 3]));
        }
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
