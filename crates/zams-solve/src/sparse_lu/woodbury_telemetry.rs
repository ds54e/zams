//! Opt-in shadow measurements. The observer owns its frozen LU and never
//! replaces a Newton step, changes the step ladder or selects a solver.
use super::{check_offsets, CscPattern, GpLu, SparseLuBackend};
use crate::{error, linear, noise::mix, BranchPool, Result};
use std::collections::{BTreeMap, BTreeSet};

const MAX_RANK: usize = 32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WoodburyEpochKey {
    pub lu_instance_id: u64,
    pub factor_gen: u64,
    pub topo_gen: u64,
    pub k_bits: u64,
    pub order: u8,
    pub gmin_bits: u64,
    pub temp_bits: u64,
}

/// Original equation numbers in increasing order, once per changed row.
/// Includes sign changes of zero and changes to NaN payloads.
pub fn changed_rows(a: &CscPattern, before: &[f64], after: &[f64]) -> Result<Vec<usize>> {
    check_offsets(a.n, &a.col_ptr, a.row_idx.len())?;
    if before.len() != a.row_idx.len() || before.len() != after.len() {
        return Err(error("wrong CSC value count"));
    }
    let mut rows = BTreeSet::new();
    for ((&i, x), y) in a.row_idx.iter().zip(before).zip(after) {
        if i >= a.n {
            return Err(error("invalid CSC row"));
        }
        if x.to_bits() != y.to_bits() {
            rows.insert(i);
        }
    }
    Ok(rows.into_iter().collect())
}

/// Each corner contributes a set of touched rows. No occupancy is defined
/// when all corners are idle.
pub fn corner_occupancy(corners: &[&[usize]]) -> Option<f64> {
    let mut union = BTreeSet::new();
    let mut total = 0;
    for rows in corners {
        let set: BTreeSet<_> = rows.iter().copied().collect();
        total += set.len();
        union.extend(set);
    }
    (!union.is_empty()).then(|| total as f64 / (corners.len() as f64 * union.len() as f64))
}

/// External Krylov probes and per-operation costs measured in the same units.
#[derive(Clone, Copy, Debug)]
pub struct WoodburyMeasurements {
    pub k_bar: f64,
    pub kappa_k: f64,
    pub sigma_v: f64,
    pub n_s: usize,
    pub c_s: f64,
    pub c_solve: f64,
}

impl WoodburyMeasurements {
    pub fn cost_ratio(self) -> Option<f64> {
        let ratio = self.c_s / self.c_solve;
        (self.c_solve > 0. && ratio.is_finite() && ratio > 0.).then_some(ratio)
    }
}

/// Compact input for the flip ratio. Retain one summary per measured epoch.
#[derive(Clone, Copy, Debug)]
pub struct WoodburyEpoch {
    pub m: usize,
    pub r_union: usize,
    /// Mean fraction of the row union that differs from the frozen base per
    /// stamp, including the initial stamp. Zero for an empty union.
    pub beta: f64,
    pub measurements: Option<WoodburyMeasurements>,
}

impl WoodburyEpoch {
    pub fn flip_ratio(self) -> Option<f64> {
        let p = self.measurements?;
        if self.m == 0
            || self.r_union == 0
            || !(0. < self.beta && self.beta <= 1.)
            || p.n_s == 0
            || p.k_bar < 1.
            || p.kappa_k < 0.
            || p.sigma_v < 0.
        {
            return None;
        }
        let cost = self.r_union as f64 / self.beta + p.n_s as f64 * p.cost_ratio()?;
        let g = self.m as f64 * (p.k_bar - 1.) * (p.kappa_k - p.sigma_v) / cost;
        (cost.is_finite() && g.is_finite()).then_some(g)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Spectrum {
    /// ||S-I||₁ bounds the radius of the eigenvalue cluster about one.
    pub cluster_radius: f64,
    /// ||S||₁ ||S⁻¹||₁ from all inverse columns. Infinity indicates singularity
    /// or an unrepresentable result.
    pub condition_1: f64,
}

#[derive(Debug)]
pub struct WoodburyObservation {
    pub key: WoodburyEpochKey,
    pub epoch: WoodburyEpoch,
    /// Changes from the preceding sample within the epoch.
    pub changed_rows: Vec<usize>,
    /// R relative to the frozen factor. Rank, rho and S use this set.
    pub rows: Vec<usize>,
    /// Fraction of the epoch's row union touched by this stamp alone.
    pub step_beta: f64,
    /// Numeric density of L⁻¹ E_R for every nonempty R.
    pub rho: Option<f64>,
    /// Absent for an empty or direct-refactor update.
    pub spectrum: Option<Spectrum>,
    pub eta: Option<f64>,
    pub constant_k_fraction: Option<f64>,
}

struct Frozen {
    key: WoodburyEpochKey,
    pattern: CscPattern,
    lu: GpLu,
    base: Vec<f64>,
    previous: Vec<f64>,
    union: BTreeSet<usize>,
    sum_r: usize,
    m: usize,
}

#[derive(Default)]
pub struct WoodburyShadowTelemetry {
    frozen: Option<Frozen>,
    transitions: usize,
    constant_k: usize,
}

impl WoodburyShadowTelemetry {
    /// Pair the retained epoch summaries with this circuit's ladder counts.
    pub fn circuit_telemetry<'a>(
        &self,
        id: &'a str,
        epochs: &'a [WoodburyEpoch],
        max_regression: f64,
    ) -> CircuitTelemetry<'a> {
        CircuitTelemetry {
            id,
            epochs,
            constant_k_transitions: self.constant_k,
            total_transitions: self.transitions,
            max_regression,
        }
    }

    /// Use one recorder per circuit. Submit one fixed-pattern CSC stamp per
    /// accepted ladder step. A new key starts at M=1 with no changed rows.
    /// The ladder fraction counts consecutive equal k bits across epochs.
    pub fn observe(
        &mut self,
        key: WoodburyEpochKey,
        a: &CscPattern,
        values: &[f64],
        corners: &[&[usize]],
        measurements: Option<WoodburyMeasurements>,
    ) -> Result<WoodburyObservation> {
        let previous_key = self.frozen.as_ref().map(|f| f.key);
        if previous_key != Some(key) {
            // A failed new stamp must also end the previous epoch.
            self.frozen = None;
        }
        if a.n == 0 || values.len() != a.row_idx.len() || !linear::all_finite(values) {
            return Err(error("invalid shadow stamp"));
        }
        if self.frozen.is_none() {
            let mut lu = GpLu::analyze(a)?;
            lu.factor(values)?;
            self.frozen = Some(Frozen {
                key,
                pattern: a.clone(),
                lu,
                base: values.to_vec(),
                previous: values.to_vec(),
                union: BTreeSet::new(),
                sum_r: 0,
                m: 0,
            });
        }
        let f = self.frozen.as_mut().unwrap();
        if f.pattern.n != a.n || f.pattern.col_ptr != a.col_ptr || f.pattern.row_idx != a.row_idx {
            return Err(error("CSC pattern changed within a frozen epoch"));
        }
        let changes = changed_rows(a, &f.previous, values)?;
        let rows = changed_rows(a, &f.base, values)?;
        let r = rows.len();
        let rho = (r > 0).then(|| f.lower_density(&rows));
        let spectrum = (1..=MAX_RANK)
            .contains(&r)
            .then(|| f.spectrum(values, &rows));
        f.previous.copy_from_slice(values);
        f.union.extend(&rows);
        f.sum_r += r;
        f.m += 1;
        let union_size = f.union.len().max(1) as f64;
        if let Some(old) = previous_key {
            self.transitions += 1;
            self.constant_k += usize::from(key.k_bits == old.k_bits);
        }
        Ok(WoodburyObservation {
            key,
            epoch: WoodburyEpoch {
                m: f.m,
                r_union: f.union.len(),
                beta: f.sum_r as f64 / (f.m as f64 * union_size),
                measurements,
            },
            changed_rows: changes,
            rows,
            step_beta: r as f64 / union_size,
            rho,
            spectrum,
            eta: corner_occupancy(corners),
            constant_k_fraction: (self.transitions > 0)
                .then(|| self.constant_k as f64 / self.transitions as f64),
        })
    }
}

impl Frozen {
    // Follow the numeric reach in pivot order, including cancellations.
    // Avoid an N-by-r array or N-length scan for each sparse RHS.
    fn lower_density(&self, rows: &[usize]) -> f64 {
        let matched = super::inverse(&self.lu.symbolic.original_row);
        let pivot = &self.lu.inv_row_perm;
        let mut pending = BTreeMap::new();
        let mut fill = 0_usize;
        for &row in rows {
            pending.insert(pivot[matched[row]], 1.);
            while let Some((j, v)) = pending.pop_first() {
                if v != 0. {
                    fill += 1;
                    for &(i, l) in self.lu.l.column(j) {
                        *pending.entry(pivot[i]).or_default() -= l * v;
                    }
                }
            }
        }
        fill as f64 / (self.pattern.n as f64 * rows.len() as f64)
    }

    // S = I + (A-A_f)[R,:] A_f⁻¹ E_R. Stream one RHS at a time, retaining
    // only the changed coefficients and the small column-major matrix.
    fn spectrum(&self, values: &[f64], rows: &[usize]) -> Spectrum {
        let n = self.pattern.n;
        let r = rows.len();
        let mut delta = Vec::new();
        for j in 0..n {
            for s in self.pattern.column(j) {
                let v = values[s] - self.base[s];
                if v != 0. {
                    let i = rows.binary_search(&self.pattern.row_idx[s]).unwrap();
                    delta.push((i, j, v));
                }
            }
        }
        let mut y = vec![0.; n];
        let mut work = vec![0.; n];
        let mut small = vec![0.; r * r];
        let mut radius = 0_f64;
        for (k, &row) in rows.iter().enumerate() {
            y.fill(0.);
            y[row] = 1.;
            self.lu.solve(&mut y, &mut work);
            let col = &mut small[k * r..(k + 1) * r];
            for &(i, j, v) in &delta {
                col[i] += v * y[j];
            }
            if !linear::all_finite(col) {
                return Spectrum {
                    cluster_radius: f64::INFINITY,
                    condition_1: f64::INFINITY,
                };
            }
            radius = radius.max(norm(col));
            col[k] += 1.;
        }
        Spectrum {
            cluster_radius: radius,
            condition_1: condition_1(&small, r).unwrap_or(f64::INFINITY),
        }
    }
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).sum()
}

fn condition_1(s: &[f64], r: usize) -> Option<f64> {
    let pattern = CscPattern {
        n: r,
        col_ptr: (0..=r).map(|j| j * r).collect(),
        row_idx: (0..r).cycle().take(r * r).collect(),
    };
    let mut lu = GpLu::analyze(&pattern).ok()?;
    lu.factor(s).ok()?;
    let mut inv = 0_f64;
    let mut x = vec![0.; r];
    let mut work = vec![0.; r];
    for j in 0..r {
        x.fill(0.);
        x[j] = 1.;
        lu.solve(&mut x, &mut work);
        if !linear::all_finite(&x) {
            return None;
        }
        inv = inv.max(norm(&x));
    }
    Some(s.chunks_exact(r).map(norm).fold(0., f64::max) * inv)
}

#[derive(Clone, Copy, Debug)]
pub struct CircuitTelemetry<'a> {
    pub id: &'a str,
    pub epochs: &'a [WoodburyEpoch],
    pub constant_k_transitions: usize,
    pub total_transitions: usize,
    /// Fractional slowdown from the baseline. A speedup is negative.
    pub max_regression: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum WoodburyGateDecision {
    #[default]
    KeepL2KFirst,
    PromoteL2WFirst,
}

// Incremental means preserve identical inputs exactly at the gate boundary.
fn mean(values: impl Iterator<Item = f64>) -> f64 {
    values
        .enumerate()
        .fold(0., |avg, (i, x)| avg + (x - avg) / (i + 1) as f64)
}

/// Equal circuit weights. Average each circuit's epoch ratios once, then
/// resample whole circuits with replacement. Use 10,000 fixed-seed replicates
/// and the nearest-rank tenth percentile. Require two distinct circuits.
pub fn bootstrap_p10(circuits: &[CircuitTelemetry<'_>], workers: usize) -> Option<f64> {
    const DRAWS: usize = 10_000;
    const SEED: u64 = 0x43d0_d10b_5eed;
    let mut scores = BTreeMap::new();
    for c in circuits {
        let id = c.id.trim();
        if id.is_empty() || c.epochs.is_empty() || scores.contains_key(id) {
            return None;
        }
        let ratios = c
            .epochs
            .iter()
            .map(|e| e.flip_ratio())
            .collect::<Option<Vec<_>>>()?;
        scores.insert(id, mean(ratios.into_iter()));
    }
    let scores: Vec<_> = scores.into_values().collect();
    let n = scores.len();
    if n < 2 {
        return None;
    }
    let mut draws = BranchPool::map_sweep(
        DRAWS,
        workers,
        || Ok(()),
        |_, sample| {
            let key = mix(SEED ^ sample as u64);
            Ok(mean((0..n).map(|i| {
                let word = mix(key.wrapping_add(i as u64));
                scores[((word as u128 * n as u128) >> 64) as usize]
            })))
        },
    )
    .ok()?;
    if !linear::all_finite(&draws) {
        return None;
    }
    Some(
        *draws
            .select_nth_unstable_by(DRAWS / 10 - 1, f64::total_cmp)
            .1,
    )
}

/// Pool ladder transitions across circuits. Each measured circuit must supply
/// counts. Compare the pooled fraction to 80% exactly, before bootstrapping.
pub fn woodbury_gate(circuits: &[CircuitTelemetry<'_>], workers: usize) -> WoodburyGateDecision {
    let mut constant_k = 0_u128;
    let mut total = 0_u128;
    for c in circuits {
        if c.total_transitions == 0
            || c.constant_k_transitions > c.total_transitions
            || !(-1.0..=0.02).contains(&c.max_regression)
        {
            return WoodburyGateDecision::KeepL2KFirst;
        }
        constant_k += c.constant_k_transitions as u128;
        total += c.total_transitions as u128;
    }
    if 5 * constant_k > 4 * total && bootstrap_p10(circuits, workers).is_some_and(|g| g > 1.3) {
        WoodburyGateDecision::PromoteL2WFirst
    } else {
        WoodburyGateDecision::KeepL2KFirst
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WoodburyTier {
    DirectRefactor,
    TierCFullY,
    TierAPrimeHalfSplit,
    TierBMemoryless,
}

pub fn select_tier(n: usize, r: usize, rho: f64, l3_bytes: usize, lu_bytes: usize) -> WoodburyTier {
    use WoodburyTier::*;
    if !(1..=MAX_RANK).contains(&r) || r > n || !(0.0..=1.0).contains(&rho) {
        return DirectRefactor;
    }
    let budget = l3_bytes.min(lu_bytes) / 2;
    let full = 8 * n as u128 * r as u128;
    if full <= budget as u128 {
        TierCFullY
    } else if rho * full as f64 <= budget as f64 {
        TierAPrimeHalfSplit
    } else {
        TierBMemoryless
    }
}

/// Oettli–Prager componentwise backward error with compensated residuals
/// and the xGERFS SAFE1 correction below the binary64 SAFE2 threshold.
pub fn componentwise_backward_error(a: &linear::Matrix, x: &[f64], b: &[f64]) -> f64 {
    let n = a.dim();
    if x.len() != n || b.len() != n || !linear::all_finite(x) {
        return f64::INFINITY;
    }
    let safe1 = (n as f64 + 1.) * f64::MIN_POSITIVE;
    let safe2 = safe1 / (0.5 * f64::EPSILON);
    let mut omega = 0_f64;
    for (i, &rhs) in b.iter().enumerate() {
        let row = a.row(i);
        if row.iter().any(|&(j, _)| j >= n) {
            return f64::INFINITY;
        }
        let (residual, scale, _) = linear::compensated_row(row.iter().copied(), x, rhs);
        if !residual.is_finite() || !scale.is_finite() {
            return f64::INFINITY;
        }
        let floor = if scale <= safe2 { safe1 } else { 0. };
        omega = omega.max((residual.abs() + floor) / (scale + floor));
    }
    omega
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bitwise_csc_diff_preserves_zero_sign_and_nan_payload() -> Result<()> {
        let mut a = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![1, 0, 0, 1],
        };
        let x = [-0., 3., f64::NAN, 4.];
        let mut y = x;
        y[0] = 0.;
        assert_eq!(changed_rows(&a, &x, &y)?, [1]);
        y[2] = f64::from_bits(f64::NAN.to_bits() ^ 1);
        y[3] = y[3].next_down();
        assert_eq!(changed_rows(&a, &x, &y)?, [0, 1]);
        assert!(changed_rows(&a, &x, &y[1..]).is_err());
        a.row_idx[3] = 2;
        assert!(changed_rows(&a, &x, &y).is_err());
        Ok(())
    }

    #[test]
    fn exact_inverse_column_norm_and_singular_update() {
        // S = [[0, 2], [1, 3]], ||S||₁ = 5, ||S⁻¹||₁ = 2.
        assert_eq!(condition_1(&[0., 1., 2., 3.], 2), Some(10.));
        assert_eq!(condition_1(&[1., 2., 2., 4.], 2), None);
        let mut diagonal = [0.; 32 * 32];
        for i in 0..32 {
            diagonal[33 * i] = (i + 1) as f64;
        }
        assert_eq!(condition_1(&diagonal, 32), Some(32.));
    }

    #[test]
    fn compensated_residual_and_safe_min() {
        let mut a = linear::Matrix::new(1);
        a.add(0, 0, 1.);
        let tiny = f64::MIN_POSITIVE;
        assert_eq!(componentwise_backward_error(&a, &[tiny], &[tiny]), 0.5);
        assert!(componentwise_backward_error(&a, &[f64::NAN], &[1.]).is_infinite());
        assert!(componentwise_backward_error(&a, &[], &[1.]).is_infinite());
        let mut a = linear::Matrix::new(3);
        for (j, v) in [1e20, 1., -1e20].into_iter().enumerate() {
            a.add(0, j, v);
            a.add(1, j, 1.);
            a.add(2, j, 2.);
        }
        assert_eq!(
            componentwise_backward_error(&a, &[1.; 3], &[1., 3., 6.]),
            0.
        );
    }
}
