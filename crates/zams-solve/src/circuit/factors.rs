//! Tier 0 shares immutable plans through `OnceLock` on `Arc<Core>`.
//! Tier 1 keeps numeric factors and pivot history private to each `Workspace`.
//! Tier 2 (`DcopCache`) reuses a DC result only on an exact key match.
//! Tier 3 (`PrefixCacheStore`) stores SHA-keyed checkpoints on disk.

use super::{
    Backend, Circuit, Core, Equation, Factorization, Instant, Matrix, Metrics, RankPolicy, Result,
    Workspace, DENSE_MAX,
};
use std::sync::{Arc, Weak};

#[derive(Debug, Default)]
pub(super) struct FactorCaches {
    pub(super) sparse: [Option<CachedNewtonLu>; 2],
    pub(super) linear_hits: u64,
    pub(super) refresh_linear: bool,
    pub(super) mutual_key: Option<LinearKey>,
    pub(super) linear_stamp: Option<Box<LinearStamp>>,
    alternate: Option<Box<AlternateLu>>,
    // Promotion survives numeric cache invalidation, separately for jump
    // projection and ordinary Newton matrices.
    pub(super) dense_promoted: [bool; 2],
    pub(super) linear_lu: Option<Box<CachedLinearLu>>,
    pub(super) cached_schur: Option<CachedSchur>,
    // A successful full solve also certifies pivoted factors, for which
    // reuse_stage cannot compare the static input against a later stamp.
    pub(super) full_direct_solved: bool,
}

impl FactorCaches {
    // The caller resets device and condensation state between these steps.
    pub(super) fn invalidate_direct_solve(&mut self) {
        self.full_direct_solved = false;
    }

    // Replay preserves both promotion flags but discards the jump pattern.
    pub(super) fn reset_replay_caches(&mut self) {
        if let Some(cached) = &mut self.sparse[0] {
            let factor = cached.factorization.sparse_numeric().unwrap();
            if cached.frozen_pattern && factor.is_compact() {
                factor.invalidate_numeric();
            } else {
                self.sparse[0] = None;
            }
        }
        self.sparse[1] = None;
    }

    pub(super) fn reject_linear_stage(&mut self) {
        if self.linear_stamp.is_some() || self.mutual_key.is_some() {
            // Keep the pivot schedule for update_linear, but a rejected
            // stage cannot certify even a bitwise-identical retry.
            self.refresh_linear = true;
            self.drop_linear_factors();
        }
        self.alternate = None;
    }

    pub(super) fn drop_linear_factors(&mut self) {
        self.mutual_key = None;
        self.linear_stamp = None;
        self.alternate = None;
        self.cached_schur = None;
        self.linear_lu = None;
    }

    pub(super) fn set_dense_promoted(&mut self, flags: [bool; 2]) {
        self.dense_promoted = flags;
        if flags[0] {
            self.invalidate_direct_solve();
        }
    }

    pub(super) fn drop_promoted_patterns(&mut self) {
        // Rebuild promoted patterns independently of the destination's pivot history.
        for (cache, promoted) in self.sparse.iter_mut().zip(self.dense_promoted) {
            if promoted {
                *cache = None;
            }
        }
    }
}

// Two test modules destructure Workspace { sparse, matrix, .. } to seed
// the normal LU. Keep those tests on the same storage as the solver.
#[cfg(test)]
mod test_access {
    use super::{CachedNewtonLu, FactorCaches};
    use crate::circuit::Workspace;
    use std::ops::{Deref, DerefMut};

    impl Deref for FactorCaches {
        type Target = [Option<CachedNewtonLu>; 2];

        fn deref(&self) -> &Self::Target {
            &self.sparse
        }
    }

    impl DerefMut for FactorCaches {
        fn deref_mut(&mut self) -> &mut Self::Target {
            &mut self.sparse
        }
    }

    // The DC sweep test also inspects Workspace::linear_lu directly.
    impl Deref for Workspace {
        type Target = FactorCaches;

        fn deref(&self) -> &Self::Target {
            &self.sparse
        }
    }
}

pub(super) struct CachedSchur {
    pub(super) coefficient: f64,
    pub(super) backend: Backend,
    pub(super) factors: Factorization,
}
impl std::fmt::Debug for CachedSchur {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CachedSchur")
            .field("coefficient", &self.coefficient)
            .field("backend", &self.backend)
            .finish_non_exhaustive()
    }
}

// Cache only solves on the workspace's frozen normal matrix. Compare
// every coefficient, including signed zeros, across switch changes and replay.
#[derive(Debug)]
pub(super) struct CachedLinearLu {
    // Sparse LU already owns an exact copy of the original coefficients.
    pub(super) values: Option<Vec<u64>>,
    pub(super) workers: usize,
    pub(super) lu: CachedNewtonLu,
}

impl CachedLinearLu {
    pub(super) fn matches(&mut self, a: &Matrix, plan: &Backend, workers: usize) -> bool {
        &self.lu.backend == plan
            && self.workers == workers
            && match &self.values {
                Some(bits) => a.value_bits().eq(bits.iter().copied()),
                None => self
                    .lu
                    .factorization
                    .sparse_numeric()
                    .unwrap()
                    .same_values(a),
            }
    }
}

pub(super) struct CachedNewtonLu {
    pub(super) factorization: Factorization,
    pub(super) backend: Backend,
    // Only fixed Newton and linear transient plans can survive replay.
    // A dense retry or value-dependent dispatch must be selected anew.
    pub(super) frozen_pattern: bool,
}
impl CachedNewtonLu {
    // Stage entry certifies the fresh pivot choices, including
    // after a cutback. DC keeps the locked order thereafter
    // (the iteration-four forced search is transient-only).
    pub(super) fn enter_dc_stage(
        factor: &mut crate::linear::SparseFactor,
        a: &Matrix,
        iter: usize,
    ) -> Result<()> {
        factor.update_dc(a, iter == 0)
    }

    pub(super) fn solve_csc(
        &mut self,
        matrix: &Matrix,
        values: &[f64],
        rhs: &[f64],
        workers: usize,
        y: &mut Vec<f64>,
        policy: RankPolicy,
    ) -> Result<Metrics> {
        let start = Instant::now();
        self.factorization
            .sparse_numeric()
            .unwrap()
            .solve_csc_into(matrix, values, rhs, workers, y, policy)?;
        let mut metrics = self.factorization.metrics;
        metrics.rail_solve = start.elapsed();
        Ok(metrics)
    }

    pub(super) fn record_update(
        &mut self,
        before: crate::sparse_lu::LuStats,
        calls: &mut (u64, u64),
        n: usize,
    ) {
        let after = self.factorization.sparse_numeric().unwrap().stats();
        calls.0 += after.factor_calls - before.factor_calls;
        calls.1 += after.refactor_calls - before.refactor_calls;
        self.factorization.metrics.factor_nnz = after.nnz_l + after.nnz_u + after.nnz_off_block - n;
        self.factorization.metrics.off_block_nnz = after.nnz_off_block;
    }

    pub(super) fn prepare(
        cache: &mut Option<Self>,
        matrix: &Matrix,
        plan: &Backend,
        workers: usize,
        shared: &std::sync::OnceLock<Result<crate::linear::NewtonPlan>>,
    ) -> Result<()> {
        if cache.as_ref().is_none_or(|c| &c.backend != plan) {
            *cache = Some(Self {
                factorization: Factorization::symbolic_sparse(matrix, workers, shared)?,
                backend: plan.clone(),
                frozen_pattern: true,
            });
        }
        Ok(())
    }
}

impl std::fmt::Debug for CachedNewtonLu {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CachedNewtonLu")
            .field("backend", &self.backend)
            .finish_non_exhaustive()
    }
}

// An immutable core binds G and C, including the temperature-scaled passives.
// The weak identities cannot alias a later allocation or survive Arc::make_mut.
// All integrators pass the final multiplier of C as k, and their remaining
// coefficients occur only in history. Transient perturbations are always CLEAN.
#[derive(Debug)]
pub(super) struct LinearKey {
    core: Weak<Core>,
    topology: Weak<()>,
    k: u64,
    gmin: u64,
    temperature: u64,
    condense: bool,
    reduced: bool,
    workers: usize,
    backend: Backend,
}

impl LinearKey {
    pub(super) fn new(circuit: &Circuit, k: f64, workers: usize, plan: &Backend) -> Option<Self> {
        if !(k.is_finite() && k > 0.)
            || circuit.sparse_lu_mode != crate::SparseLuMode::CrossStageRefactor
            || !circuit.is_purely_linear_for_lu_reuse()
        {
            return None;
        }
        Some(Self {
            core: Arc::downgrade(&circuit.core),
            topology: Arc::downgrade(&circuit.topology),
            k: k.to_bits(),
            gmin: circuit.core.gmin.to_bits(),
            temperature: circuit.core.temperature.to_bits(),
            condense: circuit.condense,
            reduced: circuit.reduced_newton,
            workers,
            backend: plan.clone(),
        })
    }

    pub(super) fn matches(&self, other: &Self) -> bool {
        self.k == other.k && self.same_system(other)
    }

    fn same_system(&self, other: &Self) -> bool {
        self.core.ptr_eq(&other.core)
            && self.topology.ptr_eq(&other.topology)
            && self.gmin == other.gmin
            && self.temperature == other.temperature
            && self.condense == other.condense
            && self.reduced == other.reduced
            && self.workers == other.workers
            && self.backend == other.backend
    }
}

#[derive(Debug)]
pub(super) struct LinearStamp {
    key: LinearKey,
    // Flow sampling overwrites the assembly buffer with G. Keep the actual
    // factored matrix for the original strict residual and refinement checks.
    matrix: Matrix,
}

#[derive(Debug, Default)]
struct AlternateLu {
    stamp: Option<Box<LinearStamp>>,
    lu: Option<CachedNewtonLu>,
}

impl Workspace {
    pub(super) fn prepare_linear_stage(
        &mut self,
        circuit: &Circuit,
        eq: Equation,
        plan: &Backend,
    ) -> Option<LinearKey> {
        let cache = &mut self.sparse;
        let key = match eq {
            Equation::Transient(k, _) => LinearKey::new(circuit, k, self.workers, plan),
            _ => None,
        };
        let Some(key) = key else {
            cache.linear_stamp = None;
            cache.alternate = None;
            return None;
        };
        if !circuit.alternating_linear_stages {
            cache.alternate = None;
        }
        if let Some(old) = &cache.linear_stamp {
            if !old.key.same_system(&key) {
                cache.reject_linear_stage();
            } else if old.key.k != key.k
                && circuit.alternating_linear_stages
                && sparse_plan(plan, &old.matrix)
            {
                // Keep both full and half step LUs, including their separate
                // pivot histories. On a miss refactor the older of the two.
                let other = cache.alternate.get_or_insert_with(Default::default);
                std::mem::swap(&mut other.stamp, &mut cache.linear_stamp);
                std::mem::swap(&mut other.lu, &mut cache.sparse[0]);
            }
        }
        if cache
            .linear_stamp
            .as_ref()
            .is_some_and(|s| !s.key.matches(&key))
        {
            cache.linear_stamp = None;
        }
        Some(key)
    }

    pub(super) fn remember_linear_stage(&mut self, key: LinearKey, eq: Equation) {
        let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
        // Never promote an RHS-dependent retry or a value-dispatched star.
        let stored = match &key.backend {
            Backend::Schur { .. } => self.sparse.cached_schur.is_some(),
            plan if sparse_plan(plan, a) => {
                !super::requires_numeric_dispatch(plan, a) && self.sparse.sparse[0].is_some()
            }
            _ => self.floating.is_none() && self.sparse.linear_lu.is_some(),
        };
        if stored {
            self.sparse.linear_stamp = Some(Box::new(LinearStamp {
                key,
                matrix: a.clone(),
            }));
        }
    }

    pub(super) fn solve_linear_stage(
        &mut self,
        circuit: &Circuit,
        t: f64,
        eq: Equation,
    ) -> Option<(Vec<f64>, Metrics)> {
        let Equation::Transient(_, history) = eq else {
            return None;
        };
        let start = Instant::now();
        if self.stamp_sources(circuit, t, eq) {
            self.injection_tails
                .project(&mut self.rhs, &circuit.core.groups);
        }
        for (b, h) in self.rhs.iter_mut().zip(history) {
            *b += h;
        }
        let assembly = start.elapsed();
        let cache = &mut self.sparse;
        let stamp = cache.linear_stamp.as_ref()?;
        let a = &stamp.matrix;
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        let solved = match &stamp.key.backend {
            Backend::Schur { .. } => cache.cached_schur.as_mut()?.factors.solve(a, &self.rhs),
            plan if sparse_plan(plan, a) => cache.sparse[0].as_mut()?.factorization.solve_into(
                a,
                &self.rhs,
                self.newton_scratch.take_iterate(),
            ),
            _ => cache
                .linear_lu
                .as_mut()?
                .lu
                .factorization
                .solve_checked_into(a, &self.rhs, self.newton_scratch.take_iterate()),
        };
        self.timing.lu_solve_time += start.elapsed();
        let Ok((x, mut metrics)) = solved else {
            // Restamp for ordinary fallback dispatch and failure diagnostics.
            if let Some(lu) = &mut cache.sparse[0] {
                lu.factorization
                    .sparse_numeric()
                    .unwrap()
                    .invalidate_numeric();
            }
            cache.reject_linear_stage();
            return None;
        };
        cache.linear_hits += 1;
        metrics.assembly = assembly;
        metrics.reused_factor = true;
        if let Some(rail) = circuit.core.report_rail {
            if metrics.rail_row_nnz == 0 {
                metrics.rail_row_nnz = a.row(rail.0).len();
            }
        }
        Some((x, metrics))
    }
}

fn sparse_plan(plan: &Backend, a: &Matrix) -> bool {
    matches!(plan, Backend::Sparse) || (matches!(plan, Backend::Auto) && a.dim() > DENSE_MAX)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, GROUND};

    #[test]
    fn reset_and_restamp_retire_warm_linear_factors() -> Result<()> {
        let network = |cap| {
            let mut b = CircuitBuilder::new();
            let node = b.node("a");
            b.resistor(node, GROUND, 1.);
            b.capacitor(node, GROUND, cap);
            b
        };
        // Keep k and the sparsity pattern fixed across both reset paths.
        let check = |c: &Circuit, expected: f64| -> Result<()> {
            assert_eq!(c.linear_lu_hits(), 0);
            for hits in [0, 1] {
                let (x, _) = c.stage(1., &[0.], 1., &[1.], &Backend::Sparse)?;
                assert_eq!(x[0].to_bits(), expected.to_bits());
                assert_eq!(c.linear_lu_hits(), hits);
            }
            Ok(())
        };
        let mut c = network(1.).build()?;
        check(&c, 0.5)?;
        c.invalidate_caches()?;
        check(&c, 0.5)?;
        let c = network(3.).restamp(c)?;
        check(&c, 0.25)
    }

    #[test]
    fn exact_key_and_rejection_control_reuse() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let a = builder.node("a");
        builder.resistor(a, GROUND, 1.);
        builder.capacitor(a, GROUND, 1.);
        let mut c = builder.build()?;
        let check = |c: &Circuit, k: f64, expected_hit: bool| -> Result<()> {
            let before = c.linear_lu_hits();
            let (x, report) = c
                .factored_stage(1., &[0.], k, &[1.], &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert_eq!(report.iterations, 1);
            assert_eq!(c.linear_lu_hits() - before, u64::from(expected_hit));
            assert_eq!(x[0].to_bits(), (1. / (1. + k)).to_bits());
            Ok(())
        };
        // One bit in k changes, but G + kC rounds to the very same value.
        let k = 1_f64.next_up();
        check(&c, 1., false)?;
        check(&c, 1., true)?;
        check(&c, k, false)?;
        check(&c, k, true)?;
        c.restore_rejected_trial(&None)?;
        check(&c, k, false)?;
        c.condense = true;
        check(&c, k, false)?;
        Arc::make_mut(&mut c.core).temperature += 1.;
        check(&c, k, false)?;
        Arc::make_mut(&mut c.core).gmin = -0.;
        check(&c, k, false)?;
        Arc::make_mut(&mut c.core).retire_plans();
        check(&c, k, false)?;
        check(&c, k, true)?;
        Ok(())
    }
}
