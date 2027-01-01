//! Tier 0 shares immutable plans through `OnceLock` on `Arc<Core>`.
//! Tier 1 keeps numeric factors and pivot history private to each `Workspace`.
//! Tier 2 (`DcopCache`) reuses a DC result only on an exact key match.
//! Tier 3 (`PrefixCacheStore`) stores SHA-keyed checkpoints on disk.

use super::{
    Backend, Circuit, Core, Equation, Factorization, Instant, Matrix, Metrics, RankPolicy, Result,
    Workspace, DENSE_MAX,
};
use crate::sparse_lu::{ldl, stale_lu_gmres::Krylov, LuStats, SparseLuMode};
use crate::OrderingPolicy;
use std::collections::VecDeque;
use std::sync::{Arc, Weak};

pub(super) type NewtonSlot = std::sync::OnceLock<Result<crate::linear::NewtonPlan>>;

// A distinct transient ordering or projected pattern needs a separate AMD
// factor for DC. The positive transient factor lives in sparse[0], Jump in sparse[1].
#[derive(Debug)]
pub(super) struct OrderedFactors {
    policy: OrderingPolicy,
    shared: Arc<NewtonSlot>,
    pub(super) dc: Option<CachedNewtonLu>,
    pub(super) linear_lu: Option<Box<CachedLinearLu>>,
}

impl OrderedFactors {
    pub(super) fn plan(&self, a: &Matrix) -> &NewtonSlot {
        self.shared
            .get_or_init(|| crate::linear::NewtonPlan::analyze_with_ordering(a, self.policy));
        &self.shared
    }
}

#[derive(Debug, Default)]
pub(super) struct FactorCaches {
    pub(super) ordered: Option<Box<OrderedFactors>>,
    pub(super) max_spd_error: f64,
    pub(super) spd_hits: u64,
    pub(super) spd_retries: u64,
    pub(super) sparse: [Option<CachedNewtonLu>; 2],
    // Bordered factors have their own reload map, not a single CSC.
    pub(super) partition_lu: Option<Box<CachedNewtonLu>>,
    pub(super) linear_hits: u64,
    linear: LinearSlots,
    spd_work: Vec<f64>,
    stale: Option<Box<StaleLu>>,
    // Promotion survives numeric cache invalidation, separately for jump
    // projection and ordinary Newton matrices.
    pub(super) dense_promoted: [bool; 2],
    pub(super) linear_lu: Option<Box<CachedLinearLu>>,
    pub(super) cached_schur: Option<CachedSchur>,
    // A successful full solve also certifies pivoted factors, for which
    // reuse_stage cannot compare the static input against a later stamp.
    pub(super) full_direct_solved: bool,
    // Updates drained from every cached factor of this workspace.
    pub(super) lu_updates: LuUpdates,
}

// The only numeric LU is sparse[0]. Its committed coefficient is cleared
// whenever the factor is invalidated, even if its symbolic plan survives.
#[derive(Debug)]
struct StaleLu {
    seed_k: Option<f64>,
    krylov: Krylov,
    values: Vec<f64>,
}

impl FactorCaches {
    pub(super) fn select_ordering(&mut self, circuit: &Circuit) -> bool {
        use OrderingPolicy::*;
        let policy = circuit.ordering_policy;
        let shared = match policy {
            AmdDefault if circuit.traits().nonlinear() && circuit.core.projects_transient() => {
                Some(2)
            }
            AmdDefault => None,
            NestedDissection => Some(0),
            AutoPex => Some(1),
        }
        .map(|i| circuit.core.plans.ordered_plans[i].get_or_init(Arc::default));
        match (&self.ordered, shared) {
            (None, None) => return false,
            (Some(o), Some(slot)) if Arc::ptr_eq(&o.shared, slot) => return false,
            _ => {}
        }
        self.drop_linear_factors(); // Drain LU updates before retiring the active factor.
        self.sparse[0] = None;
        self.clear_stale_seed();
        self.invalidate_direct_solve();
        self.partition_lu = None;
        self.ordered = shared.map(|slot| {
            Box::new(OrderedFactors {
                policy,
                shared: slot.clone(),
                dc: None,
                linear_lu: None,
            })
        });
        true
    }

    /// Collect the counters of every live Newton factor. Call this before
    /// anything that can drop one. It never touches numeric state.
    pub(super) fn flush_lu_updates(&mut self) {
        if let Some(dc) = self.ordered.as_mut().and_then(|o| o.dc.as_mut()) {
            dc.flush_updates(&mut self.lu_updates);
        }
        let slots = self.linear.protected.iter_mut();
        let slots = slots.chain(std::iter::once(&mut self.linear.scratch));
        let live = self.sparse.iter_mut().chain(slots.map(|s| &mut s.lu));
        for lu in live.flatten() {
            lu.flush_updates(&mut self.lu_updates);
        }
    }

    // The caller resets device and condensation state between these steps.
    pub(super) fn invalidate_direct_solve(&mut self) {
        self.full_direct_solved = false;
    }

    fn clear_stale_seed(&mut self) {
        if let Some(stale) = &mut self.stale {
            stale.seed_k = None;
        }
    }

    fn invalidate_stale_lu(&mut self) {
        if let Some(mut old) = self.sparse[0].take() {
            old.flush_updates(&mut self.lu_updates);
        }
        self.clear_stale_seed();
        self.invalidate_direct_solve();
    }

    // Both slot maps are live and immutable. A different circuit or a
    // value-dependent dispatch can leave a different map or no sparse LU.
    fn check_stale_pattern(&mut self, core: &Core) {
        let amd = &core.plans.newton_plan;
        let shared = self.ordered.as_ref().map_or(amd, |o| &o.shared);
        let Some(old) = &mut self.sparse[0] else {
            return;
        };
        if !matches!(
            (shared.get(), old.factorization.sparse_numeric()),
            (Some(Ok(plan)), Some(lu)) if std::ptr::eq(&**lu.csr_to_csc(), plan.slots().1)
        ) {
            self.invalidate_stale_lu();
        }
    }

    // Replay preserves both promotion flags but discards the jump pattern.
    pub(super) fn reset_replay_caches(&mut self) {
        self.flush_lu_updates();
        let compact = self.sparse[0]
            .as_mut()
            .filter(|cached| cached.frozen_pattern)
            .and_then(|cached| cached.factorization.sparse_numeric())
            .filter(|factor| factor.is_compact());
        if let Some(factor) = compact {
            factor.invalidate_numeric();
        } else {
            self.sparse[0] = None;
        }
        self.clear_stale_seed();
        self.partition_lu = None;
        self.sparse[1] = None;
        if let Some(o) = &mut self.ordered {
            o.dc = None;
            o.linear_lu = None;
        }
    }

    pub(super) fn has_linear_stamp(&self) -> bool {
        self.linear_matrix().is_some()
    }

    pub(super) fn linear_matrix(&self) -> Option<&Matrix> {
        self.linear.current().stamp.as_ref().map(|s| &s.matrix)
    }

    pub(super) fn take_linear_refresh(&mut self) -> bool {
        std::mem::take(&mut self.linear.current_mut().refresh)
    }

    pub(super) fn reset_failed_linear_trial(&mut self) {
        if self.linear.current().touched {
            self.reset_replay_caches();
        } else {
            self.flush_lu_updates();
            self.sparse[1] = None;
        }
        self.reject_linear_stage();
    }

    pub(super) fn reject_linear_stage(&mut self) {
        self.clear_stale_seed();
        for slot in self.linear.slots_mut() {
            if std::mem::take(&mut slot.touched) {
                // Keep the symbolic schedule, but never certify a rejected RHS.
                slot.invalidate();
                slot.linear = None;
            }
        }
        self.clear_shared_factors();
    }

    pub(super) fn drop_linear_factors(&mut self) {
        self.flush_lu_updates();
        self.linear = LinearSlots::default();
        self.clear_shared_factors();
    }

    fn clear_shared_factors(&mut self) {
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
        self.flush_lu_updates();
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

/// Fixed-pattern updates of cached Newton factors, for the profile report.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct LuUpdates {
    pub(super) identity: u64,
    pub(super) partial: u64,
    pub(super) full: u64,
    /// Updates that needed a fresh pivot search. Not included above.
    pub(super) repivot: u64,
    pub(super) updated_cols: u64,
    /// Static updates by recomputed root columns: 0, 1..8, 8..64, 64 or more.
    pub(super) root_m_hist: [u64; 4],
}

impl LuUpdates {
    fn add(&mut self, other: Self) {
        self.identity += other.identity;
        self.partial += other.partial;
        self.full += other.full;
        self.repivot += other.repivot;
        self.updated_cols += other.updated_cols;
        for (sum, v) in self.root_m_hist.iter_mut().zip(other.root_m_hist) {
            *sum += v;
        }
    }
}

pub(super) struct CachedNewtonLu {
    pub(super) factorization: Factorization,
    pub(super) backend: Backend,
    // Only fixed Newton and linear transient plans can survive replay.
    // A dense retry or value-dependent dispatch must be selected anew.
    pub(super) frozen_pattern: bool,
    // Not yet collected by the workspace. Flush before dropping the factor.
    pub(super) updates: LuUpdates,
}
impl CachedNewtonLu {
    pub(super) fn flush_updates(&mut self, total: &mut LuUpdates) {
        total.add(std::mem::take(&mut self.updates));
    }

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

    /// Solve on the direct Full Newton factor. An interior correction stays
    /// pending until certify_full_newton checks it at convergence.
    pub(super) fn solve_full_csc(
        &mut self,
        matrix: &Matrix,
        values: &[f64],
        rhs: &[f64],
        workers: usize,
        y: &mut Vec<f64>,
        policy: RankPolicy,
    ) -> Result<Metrics> {
        if policy != RankPolicy::InteriorNewton {
            return self.solve_csc(matrix, values, rhs, workers, y, policy);
        }
        let start = Instant::now();
        self.factorization
            .sparse_numeric()
            .unwrap()
            .solve_csc_deferred(matrix, values, rhs, workers, y)?;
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
        let sparse = self.factorization.sparse_numeric().unwrap();
        let after = sparse.stats();
        self.updates.add(LuUpdates {
            identity: after.refactor_identity - before.refactor_identity,
            partial: after.refactor_partial - before.refactor_partial,
            full: after.refactor_full - before.refactor_full,
            repivot: after.refactor_repivot - before.refactor_repivot,
            updated_cols: after.updated_columns - before.updated_columns,
            root_m_hist: sparse.take_root_hist(),
        });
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
            let updates = cache.as_ref().map(|c| c.updates).unwrap_or_default();
            *cache = Some(Self {
                updates,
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
    spd: bool,
    condense: bool,
    reduced: bool,
    workers: usize,
    backend: Backend,
}

impl LinearKey {
    pub(super) fn new(circuit: &Circuit, k: f64, workers: usize, plan: &Backend) -> Option<Self> {
        if !(k.is_finite() && k > 0.)
            || circuit.star_mesh.is_some()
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
            spd: circuit.spd_ldlt,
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
            && self.spd == other.spd
            && self.condense == other.condense
            && self.reduced == other.reduced
            && self.workers == other.workers
            && self.backend == other.backend
    }
}

#[derive(Debug)]
struct LinearStamp {
    key: LinearKey,
    // Flow sampling overwrites the assembly buffer with G. Keep the actual
    // factored matrix for the original strict residual and refinement checks.
    matrix: Matrix,
}

#[derive(Debug, Default)]
struct LinearSlot {
    spd: Option<ldl::Factor>,
    spd_storage: Vec<f64>,
    stamp: Option<Box<LinearStamp>>,
    // Invalidated on a coefficient miss. Never consulted by lookup.
    spare: Option<Box<LinearStamp>>,
    // The selected slot lends its LU to sparse[0] for ordinary Newton dispatch.
    lu: Option<CachedNewtonLu>,
    linear: Option<Box<CachedLinearLu>>,
    // A key miss requires a numeric update even if G + kC rounds identically.
    refresh: bool,
    touched: bool,
    bytes: usize,
}

#[derive(Debug, Default)]
struct LinearSlots {
    // LRU first. A full deque rotates the full/half pair without moving LUs.
    protected: VecDeque<LinearSlot>,
    scratch: LinearSlot,
    in_scratch: bool,
}

impl LinearSlot {
    fn invalidate(&mut self) {
        if let Some(stamp) = self.stamp.take() {
            self.spare = Some(stamp);
        }
        if let Some(old) = self.spd.take() {
            self.spd_storage = old.into_data();
        }
        // A different k can round to the same G + kC. Still require
        // a numeric update before it can become a certified slot.
        self.refresh = true;
    }

    fn matches(&self, key: &LinearKey) -> bool {
        self.stamp.as_ref().is_some_and(|s| s.key.matches(key))
    }
}

impl LinearSlots {
    // Reserve 1 GiB for the rest of the circuit and solver in a 4 GiB run.
    // A 13M-entry factor needs over 600 MiB at this accounting rate.
    // Charge even shared structures to each slot. Include the cloned stamp,
    // CSC maps and scaling, solve work, symbolic indices and numeric fill.
    const BUDGET: usize = 3 * 1024 * 1024 * 1024;

    fn estimate(a: &Matrix, stats: crate::sparse_lu::LuStats) -> usize {
        let fill = stats.nnz_l + stats.nnz_u + stats.nnz_off_block;
        a.frozen_bytes()
            .saturating_add(a.dim().saturating_mul(512))
            .saturating_add(a.nnz().saturating_mul(96))
            .saturating_add(fill.saturating_mul(48))
    }

    fn current(&self) -> &LinearSlot {
        if self.in_scratch {
            &self.scratch
        } else {
            self.protected.back().unwrap_or(&self.scratch)
        }
    }

    fn current_mut(&mut self) -> &mut LinearSlot {
        if self.in_scratch {
            &mut self.scratch
        } else {
            self.protected.back_mut().unwrap_or(&mut self.scratch)
        }
    }

    fn slots_mut(&mut self) -> impl Iterator<Item = &mut LinearSlot> {
        self.protected
            .iter_mut()
            .chain(std::iter::once(&mut self.scratch))
    }

    fn admit(&mut self, capacity: usize, bytes: usize) -> bool {
        // Only sqrt2 adds slots beyond the baseline full/half-step pair.
        self.current_mut().bytes = bytes;
        if capacity > 2
            && self
                .slots_mut()
                .map(|s| s.bytes)
                .fold(0, usize::saturating_add)
                > Self::BUDGET
        {
            self.current_mut().bytes = 0;
            return false;
        }
        true
    }

    fn select<T>(
        &mut self,
        key: &LinearKey,
        capacity: usize,
        landing: bool,
        active: &mut Option<T>,
        factor: fn(&mut LinearSlot) -> &mut Option<T>,
    ) {
        if !landing && !self.in_scratch && self.protected.is_empty() {
            // The first stage can inherit a compact symbolic plan on replay.
            self.protected.reserve_exact(capacity);
            self.protected.push_back(LinearSlot::default());
            return;
        }
        if landing == self.in_scratch && (landing || capacity == 1 || self.current().matches(key)) {
            return;
        }
        *factor(self.current_mut()) = active.take();
        self.in_scratch = landing;
        if !landing {
            let count = self.protected.len();
            let slot = self
                .protected
                .iter()
                .position(|slot| slot.matches(key))
                .or_else(|| self.protected.iter().position(|s| s.stamp.is_none()));
            if let Some(i) = slot {
                if i == 0 {
                    self.protected.rotate_left(1);
                } else {
                    self.protected.make_contiguous()[i..].rotate_left(1);
                }
            } else {
                // Reserve one slot for landings. Never evict a protected
                // entry to make room for a one-off breakpoint coefficient.
                let bytes = self
                    .protected
                    .iter()
                    .map(|slot| slot.bytes)
                    .max()
                    .unwrap_or(0);
                if count < capacity
                    && (capacity <= 2 || bytes.saturating_mul(count + 2) <= Self::BUDGET)
                {
                    self.protected.push_back(LinearSlot::default());
                } else {
                    self.protected.rotate_left(1);
                }
            }
        }
        *active = factor(self.current_mut()).take();
    }
}

impl Circuit {
    /// Workspace totals for sparse calls and GMRES trials. The other fields
    /// describe the currently cached normal Newton factor, if present.
    pub fn sparse_lu_stats(&self) -> LuStats {
        let mut w = self.workspace.lock().unwrap();
        let mut stats = w.sparse.sparse[0]
            .as_mut()
            .and_then(|lu| lu.factorization.sparse_numeric())
            .map(|lu| lu.stats())
            .unwrap_or_default();
        (stats.factor_calls, stats.refactor_calls) = w.lu_calls;
        if let Some(stale) = &w.sparse.stale {
            stats = stale.krylov.lu_stats(stats);
        }
        stats
    }

    pub(crate) fn begin_linear_trial(&mut self, landing: bool) {
        self.linear_landing = landing;
        if self.is_purely_linear_for_lu_reuse() {
            for slot in self.workspace.lock().unwrap().sparse.linear.slots_mut() {
                slot.touched = false;
            }
        }
    }
}

impl Workspace {
    // Both optional solvers dispatch here after assembly and before
    // solve_iteration would overwrite the cached numeric LU.
    pub(super) fn try_spd(
        &mut self,
        circuit: &Circuit,
        eq: Equation,
        backend: &Backend,
    ) -> Option<Result<(Vec<f64>, Metrics)>> {
        if let (SparseLuMode::StaleLuGmres, Equation::Transient(k, _)) =
            (circuit.sparse_lu_mode, eq)
        {
            if self.sparse.dense_promoted[0] {
                self.sparse.invalidate_stale_lu();
                return None;
            }
            let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
            if k > 0. && k.is_finite() && (self.direct_csc || sparse_plan(backend, a)) {
                return self.solve_stale_lu(circuit, eq, backend, k).transpose();
            }
        }
        if self.sparse.has_linear_stamp() {
            return None;
        }

        let core = &circuit.core;
        if !circuit.spd_ldlt
            || !matches!(backend, Backend::Sparse | Backend::Auto)
            || !matches!(eq, Equation::Transient(k, _) if k > 0. && k.is_finite())
            || self.floating.is_some()
            || !circuit.linear_rc()
        {
            return None;
        }
        let start = Instant::now();
        let a = &self.matrix;
        let plan = core.plans.spd.get_or_init(|| {
            let mut rails = Vec::new();
            for law in &core.kvl {
                if !law.is_voltage_source || law.control_term.is_some() || law.source.is_none() {
                    return Ok(None);
                }
                let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
                let Some((node, sign)) = super::circuit_components::grounded_rail(p, n) else {
                    return Ok(None);
                };
                rails.push((node.0, law.row.0, sign));
            }
            ldl::Plan::build(a, rails)
        });
        let plan = match plan {
            Ok(Some(p)) => p,
            Ok(None) => return None,
            Err(e) => return Some(Err(e.clone())),
        };
        let slot = self.sparse.linear.current_mut();
        slot.spd = plan.factor(a, std::mem::take(&mut slot.spd_storage));
        self.other_factorizations += u64::from(slot.spd.is_some());
        self.timing.lu_factor_time += start.elapsed();
        let start = Instant::now();
        let result = self.sparse.linear.current().spd.as_ref()?.solve(
            a,
            &self.rhs,
            self.workers,
            self.newton_scratch.take_iterate(),
            &mut self.sparse.spd_work,
        );
        self.timing.lu_solve_time += start.elapsed();
        if let Some((x, m, eta)) = result {
            self.sparse.spd_hits += 1;
            self.sparse.max_spd_error = self.sparse.max_spd_error.max(eta);
            Some(Ok((x, m)))
        } else {
            self.sparse.spd_retries += 1;
            None
        }
    }

    fn solve_stale_lu(
        &mut self,
        circuit: &Circuit,
        eq: Equation,
        backend: &Backend,
        k: f64,
    ) -> Result<Option<(Vec<f64>, Metrics)>> {
        self.sparse.check_stale_pattern(&circuit.core);
        let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
        let amd = &circuit.core.plans.newton_plan;
        let shared = self.sparse.ordered.as_ref().map_or(amd, |o| o.plan(a));
        let (pattern, slots) = shared
            .get_or_init(|| crate::linear::NewtonPlan::analyze(a))
            .as_ref()
            .map_err(Clone::clone)?
            .slots();
        let cache = &mut self.sparse.sparse[0];
        CachedNewtonLu::prepare(cache, a, backend, self.workers, shared)?;
        let cached = cache.as_mut().unwrap();
        let lu = cached.factorization.sparse_numeric().unwrap();
        lu.set_workers(self.workers);
        let stale = self.sparse.stale.get_or_insert_with(|| {
            Box::new(StaleLu {
                seed_k: None,
                krylov: Krylov::for_newton(pattern.n),
                values: Vec::new(),
            })
        });
        let values = if self.direct_csc {
            Self::direct_csc_values(self.native.as_ref(), self.fused.as_ref())
        } else {
            stale.values.resize(slots.len(), 0.);
            for (s, &(_, v)) in (0..a.dim()).flat_map(|i| a.row(i)).enumerate() {
                stale.values[slots[s]] = v;
            }
            &stale.values
        };
        let mut y = self.newton_scratch.take_iterate();
        self.sparse.full_direct_solved = false;
        // The band only admits a trial. The LU still belongs to the exact
        // coefficient of the last successful direct solve, even after a hit.
        let frozen = stale.seed_k.filter(|&seed| lu.same_coefficient(seed));
        let band = circuit.stale_lu_band;
        if let Some(seed) = frozen.filter(|&seed| band.is_none_or(|w| (k - seed).abs() / seed <= w))
        {
            let start = Instant::now();
            let _solve = crate::profiling::Stage::Solve.enter();
            let trial = stale
                .krylov
                .try_newton(lu, seed, pattern, values, &self.rhs);
            let elapsed = start.elapsed();
            self.timing.lu_solve_time += elapsed;
            if let Some(x) = trial {
                lu.discard_pending();
                y.clear();
                y.extend_from_slice(x);
                return Ok(Some((
                    y,
                    Metrics {
                        reused_factor: true,
                        rail_solve: elapsed,
                        ..cached.factorization.metrics
                    },
                )));
            }
        }
        stale.seed_k = None;
        let before = lu.stats();
        let start = Instant::now();
        let result = if band.is_some() && frozen.is_some() {
            // Stage entry compares the live CSC, including k-dependent
            // slots, and lets HELIX propagate changes or repivot as needed.
            let _stage = crate::profiling::Stage::Refactor.enter();
            let result = lu.update_jacobian(k, values, 0);
            self.timing.lu_refactor_time += start.elapsed();
            result
        } else {
            let result = lu.factor_csc(values);
            self.timing.lu_factor_time += start.elapsed();
            result
        };
        if result.is_err() {
            // Let solve_iteration retry the original stamp with normal dispatch.
            self.newton_scratch.recycle(y);
            self.sparse.invalidate_stale_lu();
            return Ok(None);
        }
        cached.record_update(before, &mut self.lu_calls, a.dim());
        let _solve = crate::profiling::Stage::Solve.enter();
        let policy = eq.rank_policy(circuit.traits().nonlinear(), false, None);
        let metrics = cached.solve_csc(a, values, &self.rhs, self.workers, &mut y, policy)?;
        self.timing.lu_solve_time += metrics.rail_solve;
        cached
            .factorization
            .sparse_numeric()
            .unwrap()
            .record_stage(k, values);
        stale.seed_k = Some(k);
        self.sparse.full_direct_solved = self.direct_csc;
        Ok(Some((y, metrics)))
    }

    pub(super) fn prepare_linear_stage(
        &mut self,
        circuit: &Circuit,
        eq: Equation,
        plan: &Backend,
    ) -> Option<LinearKey> {
        let cache = &mut self.sparse;
        if circuit.sparse_lu_mode == SparseLuMode::StaleLuGmres
            && matches!(eq, Equation::Transient(..))
        {
            // Direct CSC assembly binds the slot map before try_spd runs.
            if circuit.traits().nonlinear() {
                cache.check_stale_pattern(&circuit.core);
            }
        } else {
            cache.clear_stale_seed();
        }
        let key = match eq {
            Equation::Transient(k, _) => LinearKey::new(circuit, k, self.workers, plan),
            _ => None,
        };
        let Some(key) = key else {
            cache.flush_lu_updates();
            cache.linear = LinearSlots::default();
            return None;
        };
        // Partitioned factors have their own storage budget. Retain the
        // full/half-step pair without allocating extra ladder or landing LUs.
        let partition = crate::linear::partition_candidate(plan, &self.matrix);
        let capacity = if partition {
            circuit.linear_capacity.min(2)
        } else {
            circuit.linear_capacity
        };
        if cache
            .linear
            .current()
            .stamp
            .as_ref()
            .is_some_and(|s| !s.key.same_system(&key))
            || cache.linear.protected.len() > capacity
        {
            cache.drop_linear_factors();
        }
        // Dense Auto uses the same checked factor cache as partitioned Auto.
        // Keep both trapezoidal coefficients, with one-off landings separate.
        let dense = matches!(plan, Backend::Auto)
            && self.matrix.dim() <= DENSE_MAX
            && self.floating.is_none()
            && !circuit.traits().nonlinear();
        if partition || dense {
            cache.linear.select(
                &key,
                capacity,
                dense && circuit.linear_landing,
                &mut cache.linear_lu,
                |s| &mut s.linear,
            );
        } else if sparse_plan(plan, &self.matrix) && !circuit.traits().nonlinear() {
            cache.linear.select(
                &key,
                capacity,
                circuit.linear_landing,
                &mut cache.sparse[0],
                |s| &mut s.lu,
            );
        }
        let slot = cache.linear.current_mut();
        slot.touched = true;
        if !slot.matches(&key) {
            slot.invalidate();
        }
        Some(key)
    }

    pub(super) fn remember_linear_stage(&mut self, key: LinearKey, eq: Equation, capacity: usize) {
        let a = eq.matrix(&self.matrix, &self.projection, self.floating.as_ref());
        // Never promote an RHS-dependent retry or a value-dispatched star.
        let stored = self.sparse.linear.current().spd.is_some()
            || match &key.backend {
                Backend::Schur { .. } => self.sparse.cached_schur.is_some(),
                plan if sparse_plan(plan, a) => {
                    if super::requires_numeric_dispatch(plan, a) {
                        return;
                    }
                    let Some(factor) = self.sparse.sparse[0]
                        .as_mut()
                        .and_then(|lu| lu.factorization.sparse_numeric())
                    else {
                        return;
                    };
                    let bytes = LinearSlots::estimate(a, factor.stats());
                    // Recheck actual fill after rematching before cloning the stamp.
                    if !self.sparse.linear.admit(capacity, bytes) {
                        self.sparse.flush_lu_updates();
                        self.sparse.sparse[0] = None;
                        return;
                    }
                    // Tied maxima can prevent partial updates at a different k.
                    // The completed LU is valid for any RHS at this exact key.
                    factor.certify_column_maxima();
                    true
                }
                _ => self.floating.is_none() && self.sparse.linear_lu.is_some(),
            };
        if stored {
            let slot = self.sparse.linear.current_mut();
            slot.refresh = false;
            slot.stamp = Some(if let Some(mut stamp) = slot.spare.take() {
                stamp.key = key;
                stamp.matrix.refresh_stamp(a);
                stamp
            } else {
                Box::new(LinearStamp {
                    key,
                    matrix: a.clone(),
                })
            });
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
        if let Some(projection) = &self.floating {
            projection.winding_rhs(&circuit.core, &mut self.rhs, None);
        }
        let assembly = start.elapsed();
        let cache = &mut self.sparse;
        let slot = cache.linear.current();
        let stamp = slot.stamp.as_ref()?;
        let a = &stamp.matrix;
        let start = Instant::now();
        let _stage = crate::profiling::Stage::Solve.enter();
        if let Some(f) = &slot.spd {
            let result = f.solve(
                a,
                &self.rhs,
                self.workers,
                self.newton_scratch.take_iterate(),
                &mut cache.spd_work,
            );
            self.timing.lu_solve_time += start.elapsed();
            if let Some((x, mut metrics, eta)) = result {
                cache.max_spd_error = cache.max_spd_error.max(eta);
                cache.spd_hits += 1;
                cache.linear_hits += 1;
                metrics.reused_factor = true;
                metrics.assembly = assembly;
                return Some((x, metrics));
            }
            // Keep the certified factor. Restamp for LU on this RHS only.
            cache.spd_retries += 1;
            return None;
        }
        let factor = match &stamp.key.backend {
            Backend::Schur { .. } => &mut cache.cached_schur.as_mut()?.factors,
            plan if sparse_plan(plan, a) => &mut cache.sparse[0].as_mut()?.factorization,
            _ => &mut cache.linear_lu.as_mut()?.lu.factorization,
        };
        // Leave any fresh factorization (including a sparse retry) to ordinary dispatch.
        let solved = factor.solve_checked_into(a, &self.rhs, self.newton_scratch.take_iterate());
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
    matches!(plan, Backend::Sparse)
        || (matches!(plan, Backend::Auto)
            && a.dim() > DENSE_MAX
            && !crate::linear::partition_candidate(plan, a))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Method, Mos1, MosType, Simulator, Source, GROUND};

    const H: f64 = 1. / (1_u64 << 33) as f64;

    fn stale_lu_mesh() -> Result<(Circuit, usize)> {
        const W: usize = 48;
        let mut b = CircuitBuilder::new();
        let mesh: Vec<_> = (0..W * W).map(|i| b.node(&format!("bus:{i}"))).collect();
        let vdd = b.node("vdd");
        let gate = b.node("gate");
        b.voltage(vdd, GROUND, Source::Dc(0.9));
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.6), (12. * H, 1.15), (24. * H, 0.5)]),
        );
        for (i, &p) in mesh.iter().enumerate() {
            b.capacitor(p, GROUND, (1 + i % 4) as f64 * 1e-15);
            if i % W != 0 {
                b.resistor(p, mesh[i - 1], 23.);
            }
            if i >= W {
                b.resistor(p, mesh[i - W], 37.);
                b.capacitor(p, mesh[i - W], 0.8e-15);
            }
            if i % (2 * W) == 0 {
                b.resistor(vdd, p, 4000.);
                b.mos1(Mos1::new(MosType::Nmos, p, gate, GROUND, GROUND));
            }
        }
        Ok((b.build()?, mesh.len() - 1))
    }

    fn mos_transient(
        circuit: &Circuit,
        far: usize,
    ) -> impl Fn(OrderingPolicy, SparseLuMode, usize) -> Result<(Vec<u64>, LuStats, u64)> + '_ {
        move |ordering_policy, sparse_lu_mode, osdi_workers| {
            let config = Config {
                backend: Backend::Sparse,
                method: Method::BackwardEuler,
                ordering_policy,
                sparse_lu_mode,
                osdi_workers,
                adaptive: false,
                initial_step: H,
                max_step: H,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            assert_eq!(sim.circuit.workspace.lock().unwrap().workers, osdi_workers);
            let dc = sim.circuit.sparse_calls();
            let initial = sim.x[far];
            let mut trace = Vec::new();
            let mut fill = None;
            for step in 1..=24 {
                sim.advance(step as f64 * H)?;
                let lu = sim.circuit.sparse_lu_stats();
                let nnz = lu.nnz_l + lu.nnz_u;
                assert_eq!(*fill.get_or_insert(nnz), nnz);
                assert_eq!(sim.stats.accepted, step);
                if step == 12 {
                    assert!(initial - sim.x[far] > 0.1);
                }
                assert!(sim.x.iter().all(|v| v.is_finite()));
                trace.extend(sim.x.iter().map(|v| v.to_bits()));
            }
            let mut stats = sim.circuit.sparse_lu_stats();
            stats.factor_calls -= dc.0;
            stats.refactor_calls -= dc.1;
            Ok((trace, stats, sim.trajectory_hash))
        }
    }

    #[test]
    fn stale_lu_mos_pex_transient() -> Result<()> {
        let (circuit, far) = stale_lu_mesh()?;
        let simulate = mos_transient(&circuit, far);
        let run = |mode, workers| simulate(OrderingPolicy::AmdDefault, mode, workers);
        let (reference, full, _) = run(SparseLuMode::FullFactorPerStage, 1)?;
        let serial = run(SparseLuMode::StaleLuGmres, 1)?;
        let (trace, stats, _) = &serial;
        let error = reference
            .iter()
            .zip(trace)
            .map(|(&a, &b)| (f64::from_bits(a) - f64::from_bits(b)).abs())
            .fold(0., f64::max);
        eprintln!("full LU calls={}, L2-K calls={}, hits={}, iterations={}, fallbacks={}, max error={error:e}",
            full.factor_calls, stats.factor_calls, stats.gmres_hits, stats.gmres_iters, stats.gmres_fallbacks);
        assert!(error < 1e-9);
        assert!(stats.factor_calls * 5 <= full.factor_calls * 3);
        assert!(stats.gmres_hits > 0 && stats.gmres_iters >= stats.gmres_hits);
        assert_eq!(stats.refactor_calls, 0);
        assert_eq!(stats.factor_calls, 1 + stats.gmres_fallbacks);
        for workers in [4, 8] {
            assert_eq!(serial, run(SparseLuMode::StaleLuGmres, workers)?);
        }
        Ok(())
    }

    fn pex_mesh() -> Result<Circuit> {
        const W: usize = 32;
        const N: usize = W * W;
        let mut b = CircuitBuilder::new();
        // One horizontal and one vertical tap per crossing, joined by a via.
        let mesh: Vec<_> = (0..2 * N).map(|_| b.private_node()).collect();
        let gate = b.node("gate");
        b.resistor(gate, GROUND, 100.);
        let pulse = vec![(0., 0.006), (12. * H, 0.0115), (24. * H, 0.005)];
        b.current(GROUND, gate, Source::Pwl(pulse));
        for i in 0..N {
            let (p, q) = (mesh[i], mesh[i + N]);
            b.capacitor(p, GROUND, 1e-15);
            b.capacitor(q, GROUND, 1e-15);
            b.resistor(p, q, 4.);
            if i % W != 0 {
                b.resistor(p, mesh[i - 1], 23.);
                b.capacitor(p, mesh[i - 1 + N], 0.4e-15);
                b.capacitor(q, mesh[i - 1], 0.4e-15);
            }
            if i >= W {
                b.resistor(q, mesh[i - W + N], 37.);
                b.capacitor(p, mesh[i - W + N], 0.4e-15);
                b.capacitor(q, mesh[i - W], 0.4e-15);
            }
            if i % (2 * W) == 0 {
                b.resistor(p, GROUND, 4000.);
                b.current(GROUND, p, Source::Dc(0.9 / 4000.));
                b.mos1(Mos1::new(MosType::Nmos, p, gate, GROUND, GROUND));
            }
        }
        b.build()
    }

    #[test]
    fn auto_pex_mos_transient() -> Result<()> {
        use OrderingPolicy::*;
        use SparseLuMode::*;
        let circuit = pex_mesh()?;
        let run = mos_transient(&circuit, circuit.core.init.len() - 2);
        let (reference, amd, _) = run(AmdDefault, CrossStageRefactor, 1)?;
        let full = run(AmdDefault, FullFactorPerStage, 1)?.1;
        let nnz = |s: LuStats| s.nnz_l + s.nnz_u;
        for mode in [CrossStageRefactor, StaleLuGmres] {
            let serial = run(AutoPex, mode, 1)?;
            let (ref trace, stats, _) = serial;
            assert!(5 * nnz(stats) <= 4 * nnz(amd));
            let error = reference
                .iter()
                .zip(trace)
                .map(|(&a, &b)| (f64::from_bits(a) - f64::from_bits(b)).abs())
                .fold(0., f64::max);
            assert!(error < 1e-11, "{mode:?} max error {error:e}");
            if mode == StaleLuGmres {
                assert!(stats.gmres_hits > 0 && stats.factor_calls * 20 <= full.factor_calls);
            }
            assert_eq!(serial, run(NestedDissection, mode, 1)?);
            for workers in [4, 8] {
                assert_eq!(serial, run(AutoPex, mode, workers)?);
            }
        }
        Ok(())
    }

    fn mesh_stage(c: &Circuit) -> Result<usize> {
        c.stage(H, &c.core.init, 1. / H, &c.core.init, &Backend::Sparse)?;
        let s = c.sparse_lu_stats();
        Ok(s.nnz_l + s.nnz_u)
    }

    #[test]
    fn switching_order_reseeds_stale_lu() -> Result<()> {
        use OrderingPolicy::*;
        let mut c = pex_mesh()?;
        c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        let mut fill = [0; 3];
        for (nnz, policy) in fill.iter_mut().zip([AmdDefault, AutoPex, AmdDefault]) {
            c.ordering_policy = policy;
            c.solve_consistent_ic_at_jump(0., &c.core.init, &Backend::Sparse)?;
            {
                let w = c.workspace.lock().unwrap();
                assert!(w.sparse[0].is_none());
                assert!(w.sparse.stale.as_ref().is_none_or(|s| s.seed_k.is_none()));
            }
            let before = c.sparse_lu_stats();
            *nnz = mesh_stage(&c)?;
            assert_eq!(c.sparse_calls().0, before.factor_calls + 1);
            if policy == AutoPex {
                let x = c.dc_op(H, &c.core.init, &Backend::Sparse)?;
                c.solve_consistent_ic_at_jump(H, &x, &Backend::Sparse)?;
            }
            let seeded = c.sparse_lu_stats();
            assert_eq!(mesh_stage(&c)?, *nnz);
            assert_eq!(c.sparse_calls().0, seeded.factor_calls);
            assert!(c.sparse_lu_stats().gmres_hits > seeded.gmres_hits);
        }
        eprintln!("numeric fill {fill:?}");
        assert!(fill[1] < fill[0]);
        assert_eq!(fill[0], fill[2]);
        Ok(())
    }

    #[test]
    fn concurrent_newton_orderings() -> Result<()> {
        use OrderingPolicy::*;
        let c = pex_mesh()?;
        let mut worker = c.worker_clone()?;
        assert!(Arc::ptr_eq(&c.core, &worker.core));
        worker.ordering_policy = AutoPex;
        let a =
            crate::sparse_lu::CscPattern::from_matrix(&c.workspace.lock().unwrap().matrix)?.pattern;
        let choice = a.select_ordering_for_pattern(AutoPex);
        assert_eq!(choice.chosen, NestedDissection);
        let start = std::sync::Barrier::new(2);
        let run = |c: &Circuit, nnz: Option<usize>| {
            start.wait();
            assert_eq!(mesh_stage(c).unwrap(), nnz.unwrap() + a.n);
        };
        std::thread::scope(|s| {
            s.spawn(|| run(&c, choice.amd_nnz));
            s.spawn(|| run(&worker, choice.nd_nnz));
        });
        Ok(())
    }

    #[test]
    fn stale_lu_band_stays_centered_until_partial_refactor() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for i in 0..32 {
            let p = b.node(&format!("p{i}"));
            b.resistor(p, GROUND, 1.);
            if i == 0 {
                b.capacitor(p, GROUND, 1.);
            }
        }
        let mut c = b.build()?;
        c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        c.set_stale_lu_coefficient_band(Some(0.125))?;
        for (k, seed) in [(1., 1.), (0.875, 1.), (1.125, 1.), (1.25, 1.25)] {
            let (x, _) = c.stage(1., &[0.; 32], k, &[1.; 32], &Backend::Sparse)?;
            assert!((x[0] * (1. + k) - 1.).abs() < 1e-12);
            let mut w = c.workspace.lock().unwrap();
            assert_eq!(w.sparse.stale.as_ref().unwrap().seed_k, Some(seed));
            let lu = w.sparse[0]
                .as_mut()
                .unwrap()
                .factorization
                .sparse_numeric()
                .unwrap();
            assert!(lu.same_coefficient(seed));
            assert_eq!(lu.same_coefficient(k), k == seed);
        }
        let stats = c.sparse_lu_stats();
        assert_eq!(
            (
                stats.gmres_hits,
                stats.refactor_partial,
                stats.updated_columns
            ),
            (2, 1, 1)
        );
        Ok(())
    }

    #[test]
    fn stale_lu_band_singular_fallback_retires_seed() -> Result<()> {
        let mut c = crate::parse_netlist("R1 a 0 1\nR2 b 0 1\nR3 a b 1")?;
        c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        c.set_stale_lu_coefficient_band(Some(0.))?;
        c.stage(1., &[0.; 2], 1., &[2.; 2], &Backend::Sparse)?;
        {
            let mut w = c.workspace.lock().unwrap();
            for entry in w.matrix.entries_mut() {
                entry.1 = 1.;
            }
            w.rhs.fill(2.);
            let eq = Equation::Transient(1., &[2.; 2]);
            assert!(w.try_spd(&c, eq, &Backend::Sparse).is_none());
            assert!(w.sparse.stale.as_ref().unwrap().seed_k.is_none());
            assert!(w.sparse[0].is_none());
            assert!(w
                .solve_iteration(eq, &Backend::Sparse, 0, false, c.sparse_lu_mode, &mut None)
                .is_err());
        }
        let stats = c.sparse_lu_stats();
        assert_eq!((stats.gmres_hits, stats.gmres_fallbacks), (0, 1));
        Ok(())
    }

    #[test]
    fn stale_lu_budget_refresh_and_failed_seed() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for i in 0..32 {
            let p = b.node(&format!("p{i}"));
            b.resistor(p, GROUND, 1.);
            b.capacitor(p, GROUND, (1_u64 << i) as f64);
        }
        let mut c = b.build()?;
        c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        let solve = |k| c.stage(1., &[0.; 32], k, &[1.; 32], &Backend::Sparse);
        solve(1e-14)?;
        assert_eq!(c.sparse_calls(), (1, 0));
        // The shifted diagonal has 32 distinct scales. The seed can no
        // longer resolve every component in the 16-direction budget.
        let (x, _) = solve(1.)?;
        for (i, v) in x.iter().enumerate() {
            assert!((v * (1. + (1_u64 << i) as f64) - 1.).abs() < 1e-14);
        }
        let stats = c.sparse_lu_stats();
        assert_eq!((stats.gmres_fallbacks, stats.gmres_iters), (1, 16));
        assert_eq!(c.sparse_calls(), (2, 0));
        solve(1.)?;
        assert_eq!(c.sparse_calls(), (2, 0));
        assert_eq!(c.sparse_lu_stats().gmres_hits, 1);
        // Keep the pattern but remove a pivot. Neither a rejected trial
        // nor a failed direct factor may become the next preconditioner.
        {
            let mut w = c.workspace.lock().unwrap();
            let pivot = std::mem::replace(&mut w.matrix.entries_mut()[0].1, 0.);
            w.rhs.fill(1.);
            let eq = Equation::Transient(1., &[1.; 32]);
            assert!(w.try_spd(&c, eq, &Backend::Sparse).is_none());
            assert!(w.sparse.sparse[0].is_none());
            assert!(w.sparse.stale.as_ref().unwrap().seed_k.is_none());
            // Ordinary dispatch owns the singularity diagnostic.
            let mut failure = |mode| {
                w.solve_iteration(eq, &Backend::Sparse, 0, false, mode, &mut None)
                    .unwrap_err()
                    .to_string()
            };
            assert_eq!(
                failure(c.sparse_lu_mode),
                failure(SparseLuMode::FullFactorPerStage)
            );
            w.matrix.entries_mut()[0].1 = pivot;
        }
        assert_eq!(c.sparse_lu_stats().gmres_fallbacks, 2);
        solve(1.)?;
        assert_eq!(c.sparse_calls(), (3, 0));
        c.reset_replay_caches();
        solve(1.)?;
        assert_eq!(c.sparse_calls(), (4, 0));
        Ok(())
    }

    #[test]
    fn stale_lu_replaces_non_sparse_factor() -> Result<()> {
        for replay in [false, true] {
            let mut c = crate::parse_netlist("R1 a 0 1\nC1 a 0 1")?;
            c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
            let solve = |rhs| c.stage(1., &[0.], 1., &[rhs], &Backend::Sparse);
            solve(2.)?;
            {
                let mut w = c.workspace.lock().unwrap();
                // Keep the backend tag and seed from the previous sparse solve.
                let dense = Factorization::new(&w.matrix, &Backend::Auto)?;
                assert!(dense.is_dense());
                w.sparse.sparse[0].as_mut().unwrap().factorization = dense;
            }
            if replay {
                c.reset_replay_caches();
            }
            assert_eq!(solve(4.)?.0, [2.]);
            assert_eq!(c.sparse_calls(), (2, 0));
            assert_eq!(solve(6.)?.0, [3.]);
            assert_eq!(c.sparse_lu_stats().gmres_hits, 1);
        }
        Ok(())
    }

    #[test]
    fn stale_lu_resizes_across_circuits() -> Result<()> {
        let mut small = crate::parse_netlist("R1 a 0 1")?;
        small.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        // The diode enables direct CSC assembly. Keep it at zero bias so
        // both systems have the same exact response at b.
        for diode in ["", "\nD1 a 0 1p 25m"] {
            let mut large = crate::parse_netlist(&format!("R1 a 0 1\nR2 b 0 2{diode}"))?;
            large.sparse_lu_mode = SparseLuMode::StaleLuGmres;
            small.stage(1., &[0.], 1., &[1.], &Backend::Sparse)?;
            large.workspace.lock().unwrap().sparse =
                std::mem::take(&mut small.workspace.lock().unwrap().sparse);
            let solve = |rhs| large.stage(1., &[0.; 2], 1., &[0., rhs], &Backend::Sparse);
            assert_eq!(solve(1.)?.0, [0., 2.]);
            assert_eq!(solve(2.)?.0, [0., 4.]);
            assert_eq!(large.sparse_calls(), (1, 0));
            assert!(large.sparse_lu_stats().gmres_hits > 0);
        }
        Ok(())
    }

    #[test]
    fn stale_lu_failed_factor_recovers_with_numeric_scaling() -> Result<()> {
        let mut c = crate::parse_netlist("R1 a 0 1\nR2 b 0 1")?;
        c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        let mut w = c.workspace.lock().unwrap();
        // The second pivot has magnitude 2*m in either row order. The
        // unscaled Newton factor overflows, but numeric matching scales it.
        let m = 2_f64.powi(1023);
        w.matrix = Matrix::new(2);
        w.matrix.add(0, 0, m);
        w.matrix.add(0, 1, m);
        w.matrix.add(1, 0, m);
        w.matrix.add(1, 1, -m);
        w.rhs.fill(m / 4.);
        let eq = Equation::Transient(1., &[m / 4.; 2]);
        assert!(w.try_spd(&c, eq, &Backend::Sparse).is_none());
        assert!(w.sparse.sparse[0].is_none());
        let (x, _) =
            w.solve_iteration(eq, &Backend::Sparse, 0, false, c.sparse_lu_mode, &mut None)?;
        assert_eq!(x, [0.25, 0.]);
        assert_eq!(w.lu_calls, (1, 0));
        Ok(())
    }

    #[test]
    fn stale_lu_defers_promoted_pattern_to_newton() -> Result<()> {
        let mut c = crate::parse_netlist("R1 a 0 1\nR2 b 0 2\nD1 a 0 1p 25m")?;
        c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
        c.stage(1., &[0.; 2], 1., &[0., 1.], &Backend::Sparse)?;
        let before = c.sparse_lu_stats();
        {
            let mut w = c.workspace.lock().unwrap();
            w.sparse.set_dense_promoted([true, false]);
            let eq = Equation::Transient(1., &[0., 2.]);
            assert!(w.try_spd(&c, eq, &Backend::Sparse).is_none());
            assert!(w.sparse.sparse[0].is_none());
            assert!(w.sparse.stale.as_ref().unwrap().seed_k.is_none());
            assert!(!w.sparse.full_direct_solved);
        }
        let (x, _) = c.stage(1., &[0.; 2], 1., &[0., 2.], &Backend::Auto)?;
        assert_eq!(x, [0., 4.]);
        assert_eq!(c.dense_promoted(), [true, false]);
        let after = c.sparse_lu_stats();
        assert_eq!(after.gmres_hits, before.gmres_hits);
        assert!(after.factor_calls > before.factor_calls);
        Ok(())
    }

    #[test]
    fn stale_lu_changed_pattern_reseeds() -> Result<()> {
        let network = |link: &str| -> Result<_> {
            let mut c =
                crate::parse_netlist(&format!("R1 a 0 1\nR2 b 0 1\nR3 c 0 1\nR4 {link} 1"))?;
            c.sparse_lu_mode = SparseLuMode::StaleLuGmres;
            Ok(c)
        };
        let old = network("a b")?;
        let new = network("b c")?;
        let solve = |c: &Circuit| c.stage(1., &[0.; 3], 1., &[1., 0., 0.], &Backend::Sparse);
        solve(&old)?;
        // Same dimension and nnz. Only the CSC coordinates changed.
        new.workspace.lock().unwrap().sparse =
            std::mem::take(&mut old.workspace.lock().unwrap().sparse);
        assert_eq!(solve(&new)?.0, [1., 0., 0.]);
        assert_eq!(new.sparse_calls(), (1, 0));
        assert_eq!(new.sparse_lu_stats().gmres_hits, 0);
        solve(&new)?;
        assert_eq!(new.sparse_lu_stats().gmres_hits, 1);
        Ok(())
    }

    #[test]
    fn full_and_half_steps_survive_alternating_rhs() -> Result<()> {
        for plan in [Backend::Auto, Backend::Sparse] {
            let mut c = crate::parse_netlist("R1 a 0 1\nC1 a 0 1")?;
            c.linear_capacity = 2;
            for (k, rhs, hits) in [(1., 1., 0), (2., 3., 0), (1., -2., 1), (2., 6., 2)] {
                c.begin_linear_trial(false);
                let (x, _) = c.stage(1., &[0.], k, &[rhs], &plan)?;
                assert_eq!(x[0].to_bits(), (rhs / (1. + k)).to_bits());
                assert_eq!(c.linear_lu_hits(), hits);
            }
            assert!(c.stage(1., &[0.], 2., &[f64::NAN], &plan).is_err());
            assert_eq!(c.stage(1., &[0.], 2., &[3.], &plan)?.0, [1.]);
            assert_eq!(c.linear_lu_hits(), 2);
        }
        Ok(())
    }

    #[test]
    fn linear_budget_only_limits_multi_slot_reuse() {
        let mut slots = LinearSlots::default();
        let bytes = LinearSlots::BUDGET + 1;
        assert!(slots.admit(1, bytes));
        assert!(slots.admit(2, bytes));
        assert!(!slots.admit(4, bytes));
    }

    #[test]
    fn linear_lru_eviction_and_rejection_are_zero_ulp() -> Result<()> {
        use crate::{Config, Method, Simulator, StepLadder};
        let circuit =
            crate::parse_netlist("I1 0 a 1m\nR1 a b 100\nR2 b 0 1k\nC1 a 0 1p\nC2 b 0 2p")?;
        let mut reference = None;
        for workers in [1, 12, 20] {
            for capacity in [1, 2, 4] {
                let mut sim = Simulator::new(
                    circuit.worker_clone()?,
                    Config {
                        backend: Backend::Sparse,
                        method: Method::SpiceTrap,
                        step_ladder: true,
                        step_ladder_policy: StepLadder::Sqrt2,
                        osdi_workers: workers,
                        ..Default::default()
                    },
                    vec![],
                    true,
                )?;
                sim.step(1e-9)?;
                let mark = sim.snapshot()?;
                let mut disk = Vec::new();
                sim.save_analog(&mut disk)?;
                for replay in 0..3 {
                    match replay {
                        1 => sim.restore(&mark)?,
                        2 => sim.restart_analog(&disk[..])?,
                        _ => {}
                    }
                    let c = &mut sim.circuit;
                    c.linear_capacity = capacity;
                    let check = |c: &Circuit, k, hit| -> Result<()> {
                        let before = c.linear_lu_hits();
                        let run = |c: &Circuit| -> Result<_> {
                            let (x, _) =
                                c.stage(1., &[0.; 2], k, &[0.25, -0.5], &Backend::Sparse)?;
                            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
                        };
                        let mut cold = c.worker_clone()?;
                        cold.set_osdi_workers(1);
                        cold.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
                        let calls = c.sparse_calls();
                        assert_eq!(run(c)?, run(&cold)?);
                        assert_eq!(c.sparse_calls() == calls, hit);
                        assert_eq!(
                            c.linear_lu_hits() - before,
                            u64::from(hit),
                            "k={k} capacity={capacity}"
                        );
                        Ok(())
                    };
                    let charge_slot = |c: &Circuit, bytes| {
                        let mut workspace = c.workspace.lock().unwrap();
                        workspace.sparse.linear.current_mut().bytes = bytes;
                    };
                    let [a, b, d] = [1e9, 2e9, 4e9];
                    for (k, hit) in [(a, false), (b, false), (a, capacity > 1), (d, false)] {
                        c.begin_linear_trial(false);
                        check(c, k, hit)?;
                        if capacity == 2 && k == a {
                            // Even an oversized full step must leave room for its half step.
                            charge_slot(c, LinearSlots::BUDGET);
                        }
                    }
                    if replay == 2 {
                        c.reset_trial_caches(true);
                    }
                    c.restore_rejected_trial(&None)?;
                    c.begin_linear_trial(false);
                    check(c, a, capacity > 1)?;
                    // More unique landings than available slots cannot evict A.
                    for i in 1..=6 {
                        c.begin_linear_trial(true);
                        check(c, i as f64 * 8e9, false)?;
                    }
                    c.begin_linear_trial(false);
                    check(c, a, true)?;
                    check(c, d, false)?;
                    c.restore_rejected_trial(&None)?;
                    c.begin_linear_trial(false);
                    check(c, a, false)?;
                    if capacity == 4 {
                        check(c, b, true)?;
                        // Fill all four slots, refresh A, then evict B.
                        check(c, d, false)?;
                        check(c, 8e9, false)?;
                        check(c, a, true)?;
                        check(c, 16e9, false)?;
                        check(c, a, true)?;
                        check(c, b, false)?;
                        // Charge two entries at a third of the budget each.
                        // The remaining third belongs to scratch.
                        c.reset_replay_caches();
                        check(c, a, false)?;
                        charge_slot(c, LinearSlots::BUDGET / 3);
                        check(c, b, false)?;
                        check(c, d, false)?;
                        assert_eq!(c.workspace.lock().unwrap().sparse.linear.protected.len(), 2);
                        check(c, b, true)?;
                        check(c, a, false)?;
                    }
                    sim.advance(1e-10)?;
                    assert_eq!(
                        *reference.get_or_insert(sim.trajectory_hash),
                        sim.trajectory_hash
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn linear_slots_never_serve_nonlinear_or_near_keys() -> Result<()> {
        let make = |diode| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.resistor(a, GROUND, 1.);
            b.capacitor(a, GROUND, 1.);
            if diode {
                b.diode(a, GROUND, 1e-10, 1.);
            }
            let mut c = b.build()?;
            c.linear_capacity = 4;
            Ok(c)
        };
        let check = |c: &Circuit, k, hit| -> Result<()> {
            let run = |c: &Circuit| -> Result<_> {
                let (x, _) = c.stage(1., &[0.], k, &[0.5], &Backend::Sparse)?;
                Ok(x[0].to_bits())
            };
            let before = c.linear_lu_hits();
            let mut fresh = c.worker_clone()?;
            fresh.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
            assert_eq!(run(c)?, run(&fresh)?);
            assert_eq!(c.linear_lu_hits() - before, u64::from(hit));
            Ok(())
        };
        let mut c = make(false)?;
        check(&c, 1., false)?;
        check(&c, 1., true)?;
        check(&c, 1_f64.next_up(), false)?;
        check(&c, 1., true)?;
        Arc::make_mut(&mut c.core).gmin = 1e-8;
        check(&c, 1., false)?;
        Arc::make_mut(&mut c.core).temperature += 10.;
        check(&c, 1., false)?;
        let diode = make(true)?;
        assert!(!diode.is_purely_linear_for_lu_reuse());
        check(&diode, 1., false)?;
        check(&diode, 1., false)
    }

    #[test]
    fn spd_reject_matches_lu() {
        for [d, l, u] in [
            [1., 2., 2.],
            [1., -1., -1.],
            [1f64.next_up(), 1., 1.],
            [2., 1., 1f64.next_up()],
            [f64::NAN, 1., 1.],
        ] {
            let mut a = Matrix::new(2);
            a.add(0, 0, 1.);
            a.add(0, 1, u);
            a.add(1, 0, l);
            a.add(1, 1, d);
            let b = [1., -1.];
            let dispatch = |enabled| {
                let mut builder = CircuitBuilder::new();
                let p = builder.node("p");
                let n = builder.node("n");
                builder.resistor(p, n, 1.);
                builder.capacitor(n, GROUND, 1.);
                let mut c = builder.build().unwrap();
                c.spd_ldlt = enabled;
                let mut w = c.workspace.lock().unwrap();
                w.matrix = a.clone();
                w.rhs.copy_from_slice(&b);
                let eq = Equation::Transient(1., &b);
                let plan = &Backend::Sparse;
                assert!(w.try_spd(&c, eq, plan).is_none());
                assert_eq!(c.core.plans.spd.get().is_some(), enabled);
                assert!(w.sparse.linear.current().spd.is_none());
                w.solve_iteration(eq, plan, 0, false, c.sparse_lu_mode, &mut None)
                    .map(|(x, _)| x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
                    .map_err(|e| e.to_string())
            };
            assert_eq!(dispatch(true), dispatch(false));
        }
    }

    #[test]
    fn ldl_zero_ulp_1_to_20_forced_rhs_retry() -> Result<()> {
        for workers in 1..=20 {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.resistor(a, GROUND, 1.);
            b.capacitor(a, GROUND, 1.);
            let mut c = b.build()?;
            c.set_osdi_workers(workers);
            c.spd_ldlt = true;
            let stage = |rhs| c.stage(1., &[0.], 1., &[rhs], &Backend::Sparse);
            assert_eq!(stage(1.)?.0, [0.5]);
            // Perturb exactly one warm solve. Refinement with the bad pivot
            // also fails, so the complete original system must reach LU.
            let swap = |v| {
                c.workspace
                    .lock()
                    .unwrap()
                    .sparse
                    .linear
                    .current_mut()
                    .spd
                    .as_mut()
                    .unwrap()
                    .exchange_pivot(v)
            };
            let d = swap(4.);
            assert_eq!(stage(2.)?.0, [1.]);
            swap(d);
            assert_eq!(stage(3.)?.0, [1.5]);
            assert_eq!(c.ldlt_stats().0, 2);
            assert_eq!(c.ldlt_stats().1, 1);
            assert_eq!(c.linear_lu_hits(), 1);
        }
        Ok(())
    }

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
