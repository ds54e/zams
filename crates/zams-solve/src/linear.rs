//! Sparse assembly, pivoted direct solves and bordered block elimination.
use crate::sparse_lu::{CscPattern, HelixLu, LuStats, RefactorStatus};
use crate::{error, Result};
use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};

pub(crate) const CHUNK_ROWS: usize = 2048;
pub(crate) const CHUNK_CSC: usize = 4096;
pub(crate) const DENSE_MAX: usize = 32;

// Error-free sum of two binary64 values (in the absence of overflow).
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let bb = sum - a;
    (sum, (a - (sum - bb)) + (b - bb))
}

#[derive(Clone, Debug)]
pub struct Matrix {
    rows: Vec<Vec<(usize, f64)>>,
    flat: Option<FlatRows>,
}
#[derive(Clone, Debug)]
struct FlatRows {
    offsets: std::sync::Arc<[usize]>,
    entries: Vec<(usize, f64)>,
}
impl Matrix {
    pub fn new(n: usize) -> Self {
        Self {
            rows: vec![vec![]; n],
            flat: None,
        }
    }
    pub fn dim(&self) -> usize {
        self.flat
            .as_ref()
            .map_or(self.rows.len(), |f| f.offsets.len() - 1)
    }
    pub fn nnz(&self) -> usize {
        self.flat
            .as_ref()
            .map_or_else(|| self.rows.iter().map(Vec::len).sum(), |f| f.entries.len())
    }
    pub fn row(&self, i: usize) -> &[(usize, f64)] {
        if let Some(f) = &self.flat {
            &f.entries[f.offsets[i]..f.offsets[i + 1]]
        } else {
            &self.rows[i]
        }
    }
    fn rows(&self) -> impl Iterator<Item = &[(usize, f64)]> {
        (0..self.dim()).map(|i| self.row(i))
    }
    // Each column of the transpose is already one sorted Matrix row.
    pub(crate) fn from_transposed_csc(pattern: CscPattern, values: Vec<f64>, packed: bool) -> Self {
        let mut entries = pattern.row_idx.into_iter().zip(values);
        if packed {
            return Self {
                rows: Vec::new(),
                flat: Some(FlatRows {
                    offsets: pattern.col_ptr.into(),
                    entries: entries.collect(),
                }),
            };
        }
        let rows = pattern
            .col_ptr
            .windows(2)
            .map(|p| entries.by_ref().take(p[1] - p[0]).collect())
            .collect();
        Self { rows, flat: None }
    }
    // Copy complete, already sorted patterns without allocating a Vec per row.
    pub(crate) fn frozen_pattern<'a>(n: usize, row: impl Fn(usize) -> &'a [(usize, f64)]) -> Self {
        let mut offsets = Vec::with_capacity(n + 1);
        offsets.push(0);
        for i in 0..n {
            offsets.push(offsets[i] + row(i).len());
        }
        let mut entries = Vec::with_capacity(offsets[n]);
        for i in 0..n {
            entries.extend(row(i).iter().map(|&(j, _)| (j, 1.)));
        }
        Self {
            rows: Vec::new(),
            flat: Some(FlatRows {
                offsets: offsets.into(),
                entries,
            }),
        }
    }
    pub(crate) fn freeze(&mut self) {
        let mut offsets = Vec::with_capacity(self.rows.len() + 1);
        offsets.push(0);
        for row in &self.rows {
            offsets.push(offsets.last().unwrap() + row.len());
        }
        let mut entries = Vec::with_capacity(offsets[self.rows.len()]);
        for row in std::mem::take(&mut self.rows) {
            entries.extend(row);
        }
        self.flat = Some(FlatRows {
            offsets: offsets.into(),
            entries,
        });
    }
    pub(crate) fn slot(&self, i: usize, j: usize) -> usize {
        self.row_slots(i).start + self.row(i).binary_search_by_key(&j, |p| p.0).unwrap()
    }
    pub(crate) fn checked_entry_mut(&mut self, i: usize, j: usize) -> Option<&mut f64> {
        let flat = self.flat.as_mut()?;
        let row = flat
            .entries
            .get_mut(*flat.offsets.get(i)?..*flat.offsets.get(i + 1)?)?;
        let index = row.binary_search_by_key(&j, |p| p.0).ok()?;
        Some(&mut row[index].1)
    }
    pub(crate) fn column_at(&self, slot: usize) -> usize {
        self.flat.as_ref().unwrap().entries[slot].0
    }
    pub(crate) fn row_slots(&self, row: usize) -> std::ops::Range<usize> {
        let offsets = &self.flat.as_ref().unwrap().offsets;
        offsets[row]..offsets[row + 1]
    }
    pub(crate) fn value_bits(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.flat
            .as_ref()
            .unwrap()
            .entries
            .iter()
            .map(|(_, v)| v.to_bits())
    }
    pub(crate) fn entries_mut(&mut self) -> &mut [(usize, f64)] {
        &mut self.flat.as_mut().unwrap().entries
    }
    // A packed capacitance matrix can acquire new coordinates when a
    // device is stamped into a copy or an ideal short merges two rows.
    fn unpack(&mut self) {
        if let Some(flat) = self.flat.take() {
            self.rows = flat
                .offsets
                .windows(2)
                .map(|r| flat.entries[r[0]..r[1]].to_vec())
                .collect();
        }
    }
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        if v == 0. {
            return;
        }
        if self.flat.is_some() {
            if let Some(entry) = self.checked_entry_mut(i, j) {
                *entry += v;
                return;
            }
            self.unpack();
        }
        let r = &mut self.rows[i];
        match r.binary_search_by_key(&j, |p| p.0) {
            Ok(k) => r[k].1 += v,
            Err(k) => r.insert(k, (j, v)),
        }
    }
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.row(i)
            .binary_search_by_key(&j, |p| p.0)
            .map_or(0., |k| self.row(i)[k].1)
    }
    pub fn product(&self, x: &[f64]) -> Vec<f64> {
        self.product_rows(x).collect()
    }
    pub(crate) fn product_rows<'a>(&'a self, x: &'a [f64]) -> impl Iterator<Item = f64> + 'a {
        self.rows()
            .map(move |r| r.iter().map(|&(j, v)| v * x[j]).sum())
    }
    pub(crate) fn product_into(&self, x: &[f64], out: &mut [f64], workers: usize) -> Result<()> {
        assert_eq!(out.len(), self.dim());
        // A short RC row costs only a handful of multiplies. Amortize
        // dispatch over more rows than the per-device LTE stencils.
        parallel_chunks(out, 4 * CHUNK_ROWS, workers, |start, rows| {
            for (i, value) in rows.iter_mut().enumerate() {
                *value = self.row(start + i).iter().map(|&(j, v)| v * x[j]).sum();
            }
        })
    }
    // Rebuild a numeric submatrix, retaining storage for repeated block solves.
    pub(crate) fn reset_rows(&mut self, n: usize) {
        debug_assert!(self.flat.is_none());
        self.rows.resize_with(n, Vec::new);
        for row in &mut self.rows {
            row.clear();
        }
    }
    pub(crate) fn replace_row(&mut self, i: usize, row: Vec<(usize, f64)>) {
        self.unpack();
        self.rows[i] = row
    }
    pub(crate) fn add_scaled(&mut self, other: &Self, f: f64) {
        for (i, row) in other.rows().enumerate() {
            for &(j, v) in row {
                self.add(i, j, f * v)
            }
        }
    }
    pub fn backward_error(&self, x: &[f64], b: &[f64]) -> f64 {
        self.residual_check(x, b, None, |_, v| v).eta
    }

    // With a residual buffer, accumulate b-Ax with error-free product and sum
    // residuals. The callback allows checking CSC updates against live values.
    fn residual_check(
        &self,
        x: &[f64],
        b: &[f64],
        mut residual: Option<&mut [f64]>,
        value: impl Fn(usize, f64) -> f64,
    ) -> ResidualCheck {
        let mut check = ResidualCheck::default();
        let mut slot = 0;
        for (i, row) in self.rows().enumerate() {
            let mut scale = b[i].abs();
            let mut max = 0_f64;
            if let Some(r) = residual.as_deref_mut() {
                let mut sum = b[i];
                let mut tail = 0.;
                for &(j, stored) in row {
                    let a = value(slot, stored);
                    slot += 1;
                    max = max.max(a.abs());
                    let term = -a * x[j];
                    let (next, low) = two_sum(sum, term);
                    tail += low + (-a).mul_add(x[j], -term);
                    sum = next;
                    scale += term.abs();
                }
                r[i] = sum + tail;
                check.row(b[i], r[i], scale, max, 0);
            } else {
                let mut ax = 0.;
                for &(j, stored) in row {
                    let a = value(slot, stored);
                    slot += 1;
                    max = max.max(a.abs());
                    let term = a * x[j];
                    ax += term;
                    scale += term.abs();
                }
                check.row(b[i], b[i] - ax, scale, max, row.len() + 1);
            }
        }
        check
    }
}

// Row-scaled growth is an inexpensive refinement trigger only. The
// acceptance decision uses the live, two-sided equilibrated BTF blocks.
#[derive(Clone, Copy, Default)]
struct ResidualCheck {
    eta: f64,
    scaled_residual: f64,
    scaled_rhs: f64,
}

// A rank-loss screen independent of the size of any RHS. Allow a
// guard band around the n*eps numerical rank threshold for elimination
// growth. Large residuals always trigger verification independently.
pub(crate) fn rank_threshold(n: usize) -> f64 {
    64. * n as f64 * f64::EPSILON
}

// A Schur pivot can lose half its significant bits to cancellation
// even above the numerical rank threshold. Verify throughout that
// range and retain the dimension-dependent guard for large systems.
pub(crate) fn schur_warning_threshold(n: usize) -> f64 {
    (2. * rank_threshold(n)).max(f64::EPSILON.sqrt())
}

pub(crate) const RELATIVE_LIMIT: f64 = 1e-2;
pub(crate) const BACKWARD_LIMIT: f64 = 1e-10;

impl ResidualCheck {
    fn row(&mut self, b: f64, r: f64, scale: f64, max: f64, rounded_ops: usize) {
        if !r.is_finite() || !scale.is_finite() {
            self.eta = f64::INFINITY;
            return;
        }
        if scale > 0. {
            self.eta = self.eta.max(r.abs() / scale);
        }
        let d = row_divisor(max);
        // An ordinary dot product may round the entire residual away. If
        // its error bound matters, repeat with compensation before deciding.
        let bound = rounded_ops as f64 * f64::EPSILON * scale;
        self.scaled_residual = self.scaled_residual.max((r.abs() + bound) / d);
        self.scaled_rhs = self.scaled_rhs.max(b.abs() / d);
    }

    fn merge(self, other: Self) -> Self {
        Self {
            eta: self.eta.max(other.eta),
            scaled_residual: self.scaled_residual.max(other.scaled_residual),
            scaled_rhs: self.scaled_rhs.max(other.scaled_rhs),
        }
    }

    fn relative(&self) -> f64 {
        if self.scaled_rhs == 0. {
            0.
        } else {
            self.scaled_residual / self.scaled_rhs
        }
    }

    fn refine(&self) -> bool {
        self.eta > REFINEMENT_GATE || self.relative() > RELATIVE_LIMIT
    }

    fn score(&self) -> f64 {
        (self.eta / BACKWARD_LIMIT).max(self.relative() / RELATIVE_LIMIT)
    }
}

// Rebuild the numerical graph from this stamp. Structural zero slots can
// couple homogeneous source constraints to driven blocks during pivoting.
// HELIX computes fresh matching and row/column scales from the live values.
// Keep this factor private: its slots cannot serve subsequent CSC updates.
fn live_matrix(a: &Matrix, value: impl Fn(usize, f64) -> f64) -> Matrix {
    let mut live = Matrix::new(a.dim());
    let mut slot = 0;
    for (i, row) in a.rows().enumerate() {
        for &(j, v) in row {
            live.add(i, j, value(slot, v));
            slot += 1;
        }
    }
    live
}

// Screen every shunt that reference restoration can recover.
fn weak_shunt_limit(peak: f64) -> f64 {
    f64::EPSILON.sqrt() * peak
}

fn strong_branch(v: f64, di: f64, dj: f64) -> bool {
    -v > f64::EPSILON.sqrt() * di.max(dj)
}

// Screen A * 1 in original units, using the same strong paths as
// restore_reference. An unrelated shunt or MNA constraint cannot ground
// this component. The live verification checks reciprocity exactly.
pub(crate) fn weak_reference_warning<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    visit_weak_islands(row, diagonal, queue, |_| true)
}

// The two numeric work arrays are also available on the allocation-free
// sparse refinement path. Keep unvisited positive diagonals in the first
// and the current island's row indices in the second.
fn visit_weak_islands<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
    visit: impl FnMut(&[f64]) -> bool,
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    for (i, d) in diagonal.iter_mut().enumerate() {
        *d = row(i).find(|&(j, _)| i == j).map_or(0., |(_, v)| v);
    }
    visit_components(row, diagonal, queue, visit)
}

fn visit_components<R>(
    row: impl Fn(usize) -> R,
    diagonal: &mut [f64],
    queue: &mut [f64],
    mut visit: impl FnMut(&[f64]) -> bool,
) -> bool
where
    R: Iterator<Item = (usize, f64)>,
{
    for root in 0..diagonal.len() {
        if diagonal[root] <= 0. {
            continue;
        }
        queue[0] = root as f64;
        diagonal[root] = -diagonal[root];
        let mut len = 1;
        let mut peak = 0_f64;
        let mut shunt = 0_f64;
        let mut next = 0;
        while next < len {
            let i = queue[next] as usize;
            next += 1;
            let d = -diagonal[i];
            let mut branches = 0.;
            for (j, v) in row(i) {
                if i == j {
                    continue;
                }
                if v > 0. {
                    shunt = f64::INFINITY;
                }
                branches -= v;
                if diagonal[j] > 0. && strong_branch(v, d, diagonal[j]) {
                    diagonal[j] = -diagonal[j];
                    queue[len] = j as f64;
                    len += 1;
                }
            }
            peak = peak.max(d);
            shunt = shunt.max((d - branches).abs());
        }
        if len > 1 && shunt <= weak_shunt_limit(peak) && visit(&queue[..len]) {
            return true;
        }
    }
    false
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Reference {
    Ordinary,
    Restored,
    // Root of the strong component, shared by all nodes on this side of the cut.
    WeakTie(usize),
}

// Summing all KCL rows of a reciprocal network cancels every internal
// current. A rounded Schur pivot can leave a large common voltage offset
// with almost no residual. Recover the offset from the total current and
// the resolved shunts, then recheck every original row.
fn restore_reference(a: &Matrix, b: &[f64], x: &mut [f64]) -> Vec<Reference> {
    // Independent islands have independent reference voltages. Mark both
    // ends of asymmetric couplings so a one-way load cannot be disturbed.
    let mut eligible = vec![true; a.dim()];
    for (i, row) in a.rows().enumerate() {
        for &(j, v) in row {
            if i != j && (v > 0. || a.get(j, i) != v) {
                eligible[i] = false;
                eligible[j] = false;
            }
        }
    }
    let mut referenced = vec![Reference::Ordinary; a.dim()];
    let mut island = Vec::new();
    let mut component = vec![usize::MAX; a.dim()];
    visit_weak_islands(
        |i| a.row(i).iter().copied(),
        &mut vec![0.; a.dim()],
        &mut vec![0.; a.dim()],
        |rows| {
            // Test eligibility on the whole component. Skipping a loaded
            // node during traversal could turn a strong edge into a cut.
            if rows.iter().any(|&i| !eligible[i as usize]) {
                return false;
            }
            island.clear();
            island.extend(rows.iter().map(|&i| i as usize));
            for &i in &island {
                component[i] = island[0];
            }
            // A single common shift cannot repair a second near-null mode
            // across a weak tie. A strong parallel path keeps both ends in
            // the same component and allows normal reference restoration.
            let cut = island
                .iter()
                .any(|&i| a.row(i).iter().any(|&(j, _)| component[j] != component[i]));
            let status = if cut {
                Reference::WeakTie(island[0])
            } else if restore_island(a, b, x, &island) {
                Reference::Restored
            } else {
                Reference::Ordinary
            };
            for &i in &island {
                referenced[i] = status;
            }
            false
        },
    );
    referenced
}

// A resolved shunt makes this reciprocal, diagonally dominant island
// nonsingular. Certify its reference even when no shift is needed.
fn restore_island(a: &Matrix, b: &[f64], x: &mut [f64], island: &[usize]) -> bool {
    let peak = island.iter().map(|&i| a.get(i, i)).fold(0., f64::max);
    let mut reference = None;
    let mut conductance = 0.;
    let mut total = 0.;
    let mut tail = 0.;
    for &i in island {
        let diagonal = a.get(i, i);
        let mut branches = 0.;
        for &(j, v) in a.row(i) {
            if i != j {
                let (sum, low) = two_sum(branches, -v);
                // Use this identity only when the shunts are known exactly.
                if low != 0. {
                    return false;
                }
                branches = sum;
            }
        }
        // A shunt can be weak on the island scale even at the end of a
        // much smaller branch. Still require its recovery to be exact.
        let (shunt, low) = two_sum(diagonal, -branches);
        if diagonal <= 0. || low != 0. || shunt < 0. || shunt > weak_shunt_limit(peak) {
            return false;
        }
        let (sum, low) = two_sum(total, b[i]);
        total = sum;
        tail += low;
        if shunt > 0. {
            conductance += shunt;
            let dv = x[i] - *reference.get_or_insert(x[i]);
            let (sum, low) = two_sum(total, -shunt * dv);
            total = sum;
            tail += low;
        }
    }
    let Some(offset) = reference else {
        return false;
    };
    let voltage = (total + tail) / conductance;
    if !voltage.is_finite() || !conductance.is_finite() {
        return false;
    }
    if voltage != offset {
        for &i in island {
            x[i] = (x[i] - offset) + voltage;
        }
    }
    true
}

#[cold]
fn verify_live(live: &Matrix, b: &[f64], x: &mut [f64]) -> Result<f64> {
    let refs = restore_reference(live, b, x);
    check_reference(live, b, x, &mut vec![0.; live.dim()], &refs, false)
}

// A large global condition estimate is only a warning. Verify the actual
// blocks and restore resolved shunts in original units on both solves.
#[cold]
pub(crate) fn verify_dc_adjoint(
    a: &Matrix,
    forward: Option<(&[f64], &mut [f64])>,
    selector: &[f64],
    lambda: &mut [f64],
) -> Result<()> {
    if let Some((b, x)) = forward {
        verify_live(&live_matrix(a, |_, v| v), b, x)?;
    }
    let mut transpose = Matrix::new(a.dim());
    for (i, row) in a.rows().enumerate() {
        for &(j, v) in row {
            transpose.add(j, i, v);
        }
    }
    let refs = restore_reference(&transpose, selector, lambda);
    let mut residual = vec![0.; a.dim()];
    check_reference(&transpose, selector, lambda, &mut residual, &refs, true)?;
    Ok(())
}

// A forced correction can fix the common voltage while losing the
// backward-error tie break on an active row. Keep the original rounding
// if it passes, and require the same live checks for every alternate.
#[cold]
pub(crate) fn verify_refined(
    live: &Matrix,
    b: &[f64],
    x: &mut [f64],
    r: &mut [f64],
    alternate: Option<Vec<f64>>,
    solve: impl FnOnce(&[f64]) -> Result<Vec<f64>>,
) -> Result<f64> {
    let refs = restore_reference(live, b, x);
    let err = match check_reference(live, b, x, r, &refs, false) {
        Ok(eta) => return Ok(eta),
        Err(err) => err,
    };
    if let Some(mut candidate) = alternate {
        if let Ok(eta) = verify_live(live, b, &mut candidate) {
            x.copy_from_slice(&candidate);
            return Ok(eta);
        }
    }

    // On a homogeneous island a correction can cancel the entire
    // voltage. Different pivots leave different tiny remainders, whose
    // componentwise errors can still be order one. For a virtual-ground
    // candidate zero the entire island and its tie terminals together.
    // Testing each voltage separately can unbalance a homogeneous row.
    let mut quiet = vec![true; x.len()];
    for (&status, &rhs) in refs.iter().zip(b) {
        if let Reference::WeakTie(root) = status {
            quiet[root] &= rhs == 0.;
        }
    }
    if !refs
        .iter()
        .any(|r| matches!(*r, Reference::WeakTie(root) if quiet[root]))
    {
        return Err(err);
    }
    // Use the signed, compensated residual of *every* row, including
    // active rows outside the island. A real net current must still
    // displace the reference and fails verification at virtual ground.
    let mut trial = solve(r)?;
    for (delta, &old) in trial.iter_mut().zip(x.iter()) {
        *delta += old;
    }
    if let Ok(eta) = verify_live(live, b, &mut trial) {
        x.copy_from_slice(&trial);
        return Ok(eta);
    }
    // A different homogeneous island may follow a driven, nonzero
    // terminal. Screen each boundary on its own voltage scale before
    // changing any entry, then recheck the full projected solution.
    if !trial.iter().all(|v| v.is_finite()) {
        return Err(err);
    }
    // The correction has consumed r. Reuse it for row peaks so a
    // common terminal is scanned only once, even on a high-fanout rail.
    for (peak, row) in r.iter_mut().zip(live.rows()) {
        *peak = row.iter().map(|&(j, _)| trial[j].abs()).fold(0., f64::max);
    }
    for (i, &status) in refs.iter().enumerate() {
        if let Reference::WeakTie(root) = status {
            quiet[root] &= live
                .row(i)
                .iter()
                .all(|&(j, _)| refs[j] == status || trial[j].abs() <= BACKWARD_LIMIT * r[j]);
        }
    }
    for (i, &status) in refs.iter().enumerate() {
        if let Reference::WeakTie(root) = status {
            if quiet[root] {
                for &(j, _) in live.row(i) {
                    trial[j] = 0.;
                }
            }
        }
    }
    let eta = verify_live(live, b, &mut trial).map_err(|_| err)?;
    x.copy_from_slice(&trial);
    Ok(eta)
}

#[cold]
fn check_reference(
    live: &Matrix,
    b: &[f64],
    x: &[f64],
    r: &mut [f64],
    referenced: &[Reference],
    require_rank: bool,
) -> Result<f64> {
    let check = live.residual_check(x, b, Some(r), |_, v| v);
    if !check.eta.is_finite() || x.iter().any(|v| !v.is_finite()) {
        return Err(error("non-finite linear solution"));
    }
    if check.eta > BACKWARD_LIMIT {
        // A correctly rounded subnormal correction can have fewer than
        // 33 significant bits. Allow only unavoidable quantization error,
        // still bounded relative to the original (unlifted) RHS.
        for (i, row) in live.rows().enumerate() {
            let mut scale = b[i].abs();
            let mut quantum = 0.;
            for &(j, v) in row {
                scale += (v * x[j]).abs();
                if x[j].is_subnormal() {
                    quantum += v.abs() * f64::from_bits(1);
                }
            }
            if r[i].abs() > BACKWARD_LIMIT * scale
                && (!b[i].is_subnormal()
                    || r[i].abs() / b[i].abs() > RELATIVE_LIMIT
                    || 2. * r[i].abs() > quantum)
            {
                return Err(error(
                    "singular or inaccurate linear solve failed backward error check",
                ));
            }
        }
    }
    crate::sparse_lu::verify_blocks(live, b, x, r, referenced, require_rank)?;
    Ok(check.eta)
}

fn fresh_solve(a: &Matrix, b: &[f64], value: impl Fn(usize, f64) -> f64) -> Result<Vec<f64>> {
    let live = live_matrix(a, &value);
    let mut lu = Lu::sparse(&live, 1)?;
    // Some compact-model currents decay into the subnormal range. Lift
    // the whole RHS by an exact binary factor so that even a correction
    // below one subnormal ulp can be checked before rounding it to f64.
    // This leaves |b-Ax|/(|b|+|A||x|) invariant in every row.
    let lift = if b.iter().all(|v| v.abs() < 2_f64.powi(512)) {
        2_f64.powi(512)
    } else {
        1.
    };
    let rhs: Vec<_> = b.iter().map(|v| v * lift).collect();
    let mut solve = |r: &[f64], mut y: Vec<f64>| {
        y.clear();
        y.extend_from_slice(r);
        lu.solve_in_place(&mut y);
        // Pivoting across a prescribed voltage can pollute an exact zero.
        for (i, row) in live.rows().enumerate() {
            if let &[(j, v)] = row {
                y[j] = r[i] / v;
            }
        }
        Ok(y)
    };
    let mut x = solve(&rhs, Vec::new())?;
    let mut scratch = Refinement::default();
    let (_, mut alternate) = refine_solution(
        &mut x,
        &mut scratch,
        true,
        |x, r| a.residual_check(x, &rhs, Some(r), &value),
        &mut solve,
    )?;
    for v in x.iter_mut().chain(alternate.iter_mut().flatten()) {
        *v /= lift;
    }
    // Undoing the lift can lose significant bits. Validate the actual
    // correction that the caller will add, including subnormal rounding.
    verify_refined(&live, b, &mut x, &mut scratch.residual, alternate, |r| {
        solve(r, scratch.candidate)
    })?;
    Ok(x)
}

const REFINEMENT_GATE: f64 = 1e-13;

// Lazily allocated only for stamps that need compensated refinement.
#[derive(Default)]
struct Refinement {
    residual: Vec<f64>,
    candidate: Vec<f64>,
}

// A fresh solve or a weak reference can already have a tiny backward
// error. Give it one correction to recover an exact solution. Ordinary
// solves retain their original compensated-residual gate.
fn refine_solution(
    x: &mut Vec<f64>,
    scratch: &mut Refinement,
    force_first: bool,
    measure: impl Fn(&[f64], &mut [f64]) -> ResidualCheck,
    mut solve: impl FnMut(&[f64], Vec<f64>) -> Result<Vec<f64>>,
) -> Result<(ResidualCheck, Option<Vec<f64>>)> {
    let Refinement {
        residual,
        candidate,
    } = scratch;
    residual.resize(x.len(), 0.);
    let mut best = measure(x, residual);
    for step in 0..2 {
        let retry = force_first && step == 0 && best.eta > 0.;
        if !best.eta.is_finite() || !(retry || best.refine()) {
            break;
        }
        *candidate = solve(residual, std::mem::take(candidate))?;
        for (v, &old) in candidate.iter_mut().zip(x.iter()) {
            *v += old;
        }
        let next = measure(candidate, residual);
        if next.score() >= best.score() || !next.eta.is_finite() {
            return Ok((
                best,
                (retry && next.score() <= 1.).then(|| std::mem::take(candidate)),
            ));
        }
        std::mem::swap(x, candidate);
        best = next;
    }
    Ok((best, None))
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum Backend {
    #[default]
    Auto,
    Sparse,
    Schur {
        border: Vec<usize>,
        num_workers: usize,
    },
}
impl Backend {
    pub(crate) fn limited_workers(&self, budget: usize) -> Self {
        match self {
            Self::Schur {
                border,
                num_workers,
            } => Self::Schur {
                border: border.clone(),
                num_workers: (*num_workers).min(budget),
            },
            plan => plan.clone(),
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Metrics {
    pub gamma_dim: usize,
    pub structural_nnz: usize,
    pub rail_row_nnz: usize,
    pub sparse_fallback: bool,
    pub reused_factor: bool,
    pub factor_nnz: usize,
    /// Stored BTF coupling entries included in factor_nnz.
    pub off_block_nnz: usize,
    pub assembly: Duration,
    pub rail_solve: Duration,
    pub worker_wait: Duration,
}

// 2^ilogb(max) shifts only the exponent and is representable even when
// its reciprocal would overflow. Empty rows are checked without scaling.
pub(crate) fn row_divisor(max: f64) -> f64 {
    if max == 0. {
        return 1.;
    }
    let bits = max.to_bits();
    f64::from_bits(if max.is_subnormal() {
        1 << bits.ilog2()
    } else {
        bits & (0x7ff << 52)
    })
}

const DENSE_PIVOT_TOL: f64 = 1e-3;

enum DenseOrder {
    Scaled,
    Guarded,
    BridgeReplay,
}

impl DenseOrder {
    fn new(scaled: bool) -> Self {
        if scaled {
            Self::Scaled
        } else {
            Self::Guarded
        }
    }
}

#[cfg(test)]
thread_local! {
    pub(crate) static DENSE_FACTORS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

struct Dense {
    rcond: f64,
    repivoted: bool,
    n: usize,
    lu: Vec<f64>,
    piv: Vec<usize>,
    row_divisors: Vec<f64>,
}
impl Dense {
    fn factor(a: &Matrix, scaled_pivots: bool) -> Result<Self> {
        Self::factor_ordered(a, DenseOrder::new(scaled_pivots))
    }

    fn factor_ordered(a: &Matrix, order: DenseOrder) -> Result<Self> {
        #[cfg(test)]
        DENSE_FACTORS.set(DENSE_FACTORS.get() + 1);
        let n = a.dim();
        let mut factors = Self {
            rcond: 0.,
            repivoted: false,
            n,
            lu: vec![0.; n * n],
            piv: (0..n).collect(),
            row_divisors: Vec::with_capacity(n),
        };
        factors.numeric(a, order, None)?;
        Ok(factors)
    }

    fn refactor(&mut self, a: &Matrix, order: DenseOrder) -> Result<()> {
        let mut rows = [0; DENSE_MAX];
        rows[..self.n].copy_from_slice(&self.piv);
        self.lu.fill(0.);
        for (i, p) in self.piv.iter_mut().enumerate() {
            *p = i;
        }
        self.row_divisors.clear();
        self.repivoted = false;
        self.numeric(a, order, Some(&rows[..self.n]))
    }

    fn numeric(&mut self, a: &Matrix, order: DenseOrder, locked: Option<&[usize]>) -> Result<()> {
        let n = self.n;
        let (lu, piv, row_divisors) = (&mut self.lu, &mut self.piv, &mut self.row_divisors);
        let mut column_max = [0_f64; DENSE_MAX];
        let mut column_sum = [0_f64; DENSE_MAX];
        for (i, r) in a.rows().enumerate() {
            let max = r.iter().fold(0_f64, |m, &(_, v)| m.max(v.abs()));
            pivot(max)?;
            let divisor = row_divisor(max);
            row_divisors.push(divisor);
            for &(j, v) in r {
                let scaled = v / divisor;
                lu[i * n + j] = scaled;
                column_max[j] = column_max[j].max(scaled.abs());
                column_sum[j] += scaled.abs();
            }
        }
        for k in 0..n {
            // Non-native Newton trajectories have a byte-stable pivot order.
            // Compare in original units there, still eliminating scaled rows.
            let magnitude = |i: usize| {
                let v = lu[i * n + k].abs();
                if matches!(order, DenseOrder::Scaled) {
                    v
                } else {
                    v * row_divisors[piv[i]]
                }
            };
            let mut p = if let Some(rows) = locked {
                // Replay swaps in the same coordinates as a full search. A
                // healthy pivot alone doesn't preserve rounding: max_by
                // selects the last equal row in the remaining column.
                let p = k + piv[k..].iter().position(|&row| row == rows[k]).unwrap();
                let chosen = magnitude(p);
                let diagonal = lu[p * n + k].abs();
                pivot(chosen)?;
                for i in k..n {
                    if i == p {
                        continue;
                    }
                    let other = magnitude(i);
                    if !other.is_finite()
                        || other > chosen
                        || (other == chosen && i > p)
                        || diagonal <= DENSE_PIVOT_TOL * lu[i * n + k].abs()
                    {
                        return Err(error("dense pivot order changed"));
                    }
                }
                p
            } else {
                (k..n)
                    .max_by(|&i, &j| magnitude(i).total_cmp(&magnitude(j)))
                    .unwrap()
            };
            if locked.is_none() && matches!(order, DenseOrder::Guarded) {
                // Bound multiplier growth even when the original units
                // favor an almost vanishing entry in the scaled column.
                let best = (k..n)
                    .max_by(|&i, &j| lu[i * n + k].abs().total_cmp(&lu[j * n + k].abs()))
                    .unwrap();
                if lu[p * n + k].abs() < DENSE_PIVOT_TOL * lu[best * n + k].abs() {
                    p = best;
                    self.repivoted = true;
                }
            }
            let diagonal = lu[p * n + k];
            pivot(diagonal)?;
            // Test numerical rank in the scaled matrix. Use each original
            // column's max norm so a small drain conductance is not judged
            // against an unrelated voltage constraint or transconductance.
            if diagonal.abs() <= n as f64 * f64::EPSILON * column_max[k] {
                return Err(error("singular dense matrix pivot"));
            }
            if p != k {
                piv.swap(k, p);
                for j in 0..n {
                    lu.swap(k * n + j, p * n + j)
                }
            }
            for i in k + 1..n {
                let m = lu[i * n + k] / lu[k * n + k];
                lu[i * n + k] = m;
                for j in k + 1..n {
                    lu[i * n + j] -= m * lu[k * n + j]
                }
            }
        }
        // A roundoff pivot can clear the local column test. Estimate the
        // condition of B = D⁻¹ A in a bounded number of triangular solves.
        let norm = column_sum[..n].iter().copied().fold(0., f64::max);
        let inverse =
            crate::sparse_lu::inverse_norm_1(&mut [0.; DENSE_MAX][..n], |probe, transpose| {
                self.solve_scaled(probe, transpose)
            });
        self.rcond = (norm * inverse).recip();
        if n != 0 && self.rcond <= n as f64 * f64::EPSILON {
            return Err(error("ill-conditioned dense matrix"));
        }
        Ok(())
    }
    fn solve_into(&self, b: &[f64], mut x: Vec<f64>) -> Vec<f64> {
        x.clear();
        x.extend(self.piv.iter().map(|&i| b[i] / self.row_divisors[i]));
        self.triangular_solve(&mut x);
        x
    }

    // PB = LU. Apply B⁻¹ or B⁻ᵀ without scaling an already scaled probe.
    fn solve_scaled(&self, x: &mut [f64], transpose: bool) {
        let n = self.n;
        let mut work = [0.; DENSE_MAX];
        if transpose {
            for i in 0..n {
                let mut v = x[i];
                for (j, &w) in work[..i].iter().enumerate() {
                    v -= self.lu[j * n + i] * w;
                }
                work[i] = v / self.lu[i * n + i];
            }
            for i in (0..n).rev() {
                for j in i + 1..n {
                    work[i] -= self.lu[j * n + i] * work[j];
                }
                x[self.piv[i]] = work[i];
            }
        } else {
            work[..n].copy_from_slice(x);
            for (v, &i) in x.iter_mut().zip(&self.piv) {
                *v = work[i];
            }
            self.triangular_solve(x);
        }
    }

    fn triangular_solve(&self, x: &mut [f64]) {
        let n = self.n;
        for i in 0..n {
            for j in 0..i {
                x[i] -= self.lu[i * n + j] * x[j]
            }
        }
        for i in (0..n).rev() {
            for j in i + 1..n {
                x[i] -= self.lu[i * n + j] * x[j]
            }
            x[i] /= self.lu[i * n + i]
        }
    }
}
fn pivot(v: f64) -> Result<()> {
    if v == 0. || !v.is_finite() {
        Err(error("singular or non-finite matrix pivot"))
    } else {
        Ok(())
    }
}

/// Compressed sparse column storage; row indices in each column are sorted.
#[derive(Clone, Debug)]
pub struct Csc {
    pub offsets: Vec<usize>,
    pub row_indices: Vec<usize>,
    pub values: Vec<f64>,
}
impl From<&Matrix> for Csc {
    fn from(a: &Matrix) -> Self {
        let mut offsets = vec![0; a.dim() + 1];
        for row in a.rows() {
            for &(j, _) in row {
                offsets[j + 1] += 1
            }
        }
        for j in 0..a.dim() {
            offsets[j + 1] += offsets[j]
        }
        let mut next = offsets.clone();
        let mut row_indices = vec![0; a.nnz()];
        let mut values = vec![0.; a.nnz()];
        for (i, row) in a.rows().enumerate() {
            for &(j, v) in row {
                let k = next[j];
                next[j] += 1;
                row_indices[k] = i;
                values[k] = v
            }
        }
        Self {
            offsets,
            row_indices,
            values,
        }
    }
}
#[cfg(test)]
thread_local! {
    pub(crate) static SPARSE_ANALYSES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

struct SparseSlots {
    pattern: CscPattern,
    csr_to_csc: Vec<usize>,
    csc_to_csr: Vec<usize>,
    diagonal: Vec<usize>,
}

impl SparseSlots {
    fn analyze(a: &Matrix) -> Result<Arc<Self>> {
        #[cfg(test)]
        SPARSE_ANALYSES.set(SPARSE_ANALYSES.get() + 1);
        let crate::sparse_lu::PatternMap {
            pattern,
            csr_to_csc,
        } = CscPattern::from_matrix(a)?;
        let mut csc_to_csr = vec![0; csr_to_csc.len()];
        for (csr, &dst) in csr_to_csc.iter().enumerate() {
            csc_to_csr[dst] = csr;
        }
        let diagonal = (0..a.dim())
            .map(|j| {
                (pattern.col_ptr[j]..pattern.col_ptr[j + 1])
                    .find(|&s| pattern.row_idx[s] == j)
                    .unwrap_or(usize::MAX)
            })
            .collect();
        Ok(Arc::new(Self {
            pattern,
            csr_to_csc,
            csc_to_csr,
            diagonal,
        }))
    }
}

// Shared by recovery lanes for one frozen normal matrix. Scaling, pivots,
// activity flags and all writable factor storage remain worker-local.
#[derive(Clone)]
pub(crate) struct NewtonPlan {
    slots: Arc<SparseSlots>,
    symbolic: Arc<crate::sparse_lu::Symbolic>,
}

impl std::fmt::Debug for NewtonPlan {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("NewtonPlan")
            .field("n", &self.slots.pattern.n)
            .finish_non_exhaustive()
    }
}

impl NewtonPlan {
    fn analyze(a: &Matrix) -> Result<Self> {
        let slots = SparseSlots::analyze(a)?;
        let symbolic = HelixLu::newton_plan(&slots.pattern)?;
        Ok(Self { slots, symbolic })
    }
}

/// Reusable sparse factorization for row-assembled Newton matrices. Analyze
/// once per structure, factor on the first iteration of each stage, and
/// refactor on later iterations. Matrix slots may cross through numeric zero.
pub struct SparseFactor {
    backend: HelixLu,
    // Only matrix-dependent checks can be reused for another RHS.
    // Keep the CSR rank and weak-reference flags separate because
    // they trigger different refinement policies.
    row_warnings: Option<(bool, bool)>,
    csc_warning: Option<bool>,
    reach: crate::sparse_lu::Reach,
    refinement: Refinement,
    work: Vec<f64>,
    chunk_errors: Vec<ResidualCheck>,
    slots: Arc<SparseSlots>,
    changed_columns: Vec<usize>,
    long_rows: Vec<(usize, std::ops::Range<usize>)>,
    residual_segments: Vec<(std::ops::Range<usize>, [f64; 3])>,
    values: Vec<f64>,
}

// Keep the per-row dot product in the solver loop, even when that loop
// also supports segmented reductions of long supply rails.
#[inline(always)]
fn csc_row_sum(
    slots: &[usize],
    row: &[(usize, f64)],
    values: &[f64],
    x: &[f64],
    mut scale: f64,
) -> [f64; 3] {
    let mut ax = 0.;
    // Nonnegative finite binary64 values have the same integer ordering.
    // Non-finite terms fail the residual check below.
    let mut max = 0_u64;
    for (&s, &(j, _)) in slots.iter().zip(row) {
        let a = values[s];
        max = max.max(a.abs().to_bits());
        let term = a * x[j];
        ax += term;
        scale += term.abs();
    }
    [ax, scale, f64::from_bits(max)]
}

fn project_homogeneous(flat: &FlatRows, map: &[usize], csc: &[f64], b: &[f64], x: &mut [f64]) {
    for (row, &rhs) in flat.offsets.windows(2).zip(b) {
        if rhs == 0. {
            let mut terms =
                (row[0]..row[1]).filter(|&s| csc[map[s]] != 0. && x[flat.entries[s].0] != 0.);
            if let (Some(s), None) = (terms.next(), terms.next()) {
                x[flat.entries[s].0] = 0.;
            }
        }
    }
}

impl SparseFactor {
    pub fn analyze(a: &Matrix) -> Result<Self> {
        let slots = SparseSlots::analyze(a)?;
        let mut values = vec![0.; a.nnz()];
        for ((_, v), &dst) in a.rows().flatten().zip(&slots.csr_to_csc) {
            values[dst] = *v;
        }
        let backend = HelixLu::analyze(&slots.pattern, &values, 1)?;
        Ok(Self::new(a, slots, backend, values, true))
    }

    fn new(
        a: &Matrix,
        slots: Arc<SparseSlots>,
        backend: HelixLu,
        values: Vec<f64>,
        numeric_matching: bool,
    ) -> Self {
        // Split long rail rows once. Their dot products and absolute scales use
        // identical segment boundaries for all worker counts.
        let mut long_rows = Vec::new();
        let mut residual_segments = Vec::new();
        let mut offset = 0;
        for (i, row) in a.rows().enumerate() {
            let end = offset + row.len();
            if row.len() >= 2048 {
                let first = residual_segments.len();
                for k in (offset..end).step_by(256) {
                    residual_segments.push((k..end.min(k + 256), [0.; 3]));
                }
                long_rows.push((i, first..residual_segments.len()));
            }
            offset = end;
        }
        Self {
            row_warnings: None,
            csc_warning: None,
            reach: crate::sparse_lu::Reach::new(a.dim()),
            refinement: Refinement::default(),
            work: vec![0.; a.dim()],
            chunk_errors: vec![ResidualCheck::default(); a.dim().div_ceil(512)],
            changed_columns: if numeric_matching && backend.is_compact() {
                Vec::with_capacity(a.dim() / 4)
            } else {
                Vec::new()
            },
            long_rows,
            residual_segments,
            backend,
            slots,
            values,
        }
    }

    pub(crate) fn csr_to_csc(&self) -> &[usize] {
        &self.slots.csr_to_csc
    }

    // Only for a numeric factor of this workspace's frozen pattern.
    pub(crate) fn same_values(&self, a: &Matrix) -> bool {
        self.backend.is_valid()
            && a.dim() == self.slots.pattern.n
            && a.nnz() == self.values.len()
            && a.flat
                .as_ref()
                .unwrap()
                .entries
                .iter()
                .zip(&self.slots.csr_to_csc)
                .all(|((_, v), &s)| v.to_bits() == self.values[s].to_bits())
    }

    pub(crate) fn reuse_stage(&self, values: &[f64], iter: usize) -> bool {
        self.backend.matches_unscaled(values, iter)
    }

    pub(crate) fn is_compact(&self) -> bool {
        self.backend.is_compact()
    }

    pub(crate) fn invalidate_numeric(&mut self) {
        self.invalidate_warnings();
        self.backend.invalidate_numeric();
    }

    fn invalidate_warnings(&mut self) {
        self.row_warnings = None;
        self.csc_warning = None;
    }

    fn load(&mut self, a: &Matrix) -> Result<()> {
        self.invalidate_warnings();
        let pattern = &self.slots.pattern;
        if a.dim() != pattern.n || a.nnz() != self.values.len() {
            return Err(error("sparse matrix structure changed"));
        }
        let mut slots = self.slots.csr_to_csc.iter();
        for (i, row) in a.rows().enumerate() {
            for &(j, v) in row {
                let dst = *slots.next().unwrap();
                if j >= pattern.n
                    || pattern.row_idx[dst] != i
                    || !(pattern.col_ptr[j]..pattern.col_ptr[j + 1]).contains(&dst)
                {
                    return Err(error("sparse matrix structure changed"));
                }
                self.values[dst] = v;
            }
        }
        Ok(())
    }

    // Linear transient solves use numeric matching. The same frozen
    // pattern can have different optimal matches at different step sizes.
    pub(crate) fn update_linear(&mut self, a: &Matrix) -> Result<bool> {
        // This cache belongs to one frozen transient pattern. Public
        // factor/refactor calls still validate every coordinate in load.
        self.invalidate_warnings();
        let entries = &a.flat.as_ref().unwrap().entries;
        let limit = a.dim() / 4;
        let mut start = 0;
        if limit > 1 && self.backend.can_refresh_columns() {
            // Gear order and step-size changes often touch just the storage
            // columns. Compare every raw slot, even for a replay at equal k.
            self.changed_columns.clear();
            for (j, range) in self.slots.pattern.col_ptr.windows(2).enumerate() {
                let mut changed = false;
                for s in range[0]..range[1] {
                    let v = entries[self.slots.csc_to_csr[s]].1;
                    changed |= self.values[s].to_bits() != v.to_bits();
                    self.values[s] = v;
                }
                if changed {
                    self.changed_columns.push(j);
                    if self.changed_columns.len() == limit {
                        // A broad change will need the full scale pass anyway.
                        start = range[1];
                        break;
                    }
                }
            }
            if self.changed_columns.len() < limit {
                return self
                    .backend
                    .update_linear(&self.values, Some(&self.changed_columns));
            }
        }
        for (dst, &src) in self.values[start..]
            .iter_mut()
            .zip(&self.slots.csc_to_csr[start..])
        {
            *dst = entries[src].1;
        }
        self.backend.update_linear(&self.values, None)
    }

    pub fn factor(&mut self, a: &Matrix) -> Result<()> {
        self.load(a)?;
        self.backend.factor(&self.values)
    }

    // The workspace keeps a separate cache for each frozen matrix pattern.
    pub(crate) fn update_stage(
        &mut self,
        a: &Matrix,
        csc: Option<&[f64]>,
        iter: usize,
        columns: Option<&[usize]>,
    ) -> Result<()> {
        self.invalidate_warnings();
        if let Some(v) = csc {
            return self.backend.update(iter, columns, |s| v[s]);
        }
        let entries = &a.flat.as_ref().unwrap().entries;
        self.backend
            .update(iter, columns, |s| entries[self.slots.csc_to_csr[s]].1)
    }

    pub(crate) fn factor_csc(&mut self, v: &[f64]) -> Result<()> {
        self.invalidate_warnings();
        self.backend.factor(v)
    }
    pub(crate) fn refactor_csc(&mut self, v: &[f64]) -> Result<RefactorStatus> {
        self.invalidate_warnings();
        self.backend.refactor(v)
    }

    #[cfg(test)]
    fn solve_csc(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
    ) -> Result<Vec<f64>> {
        let mut x = Vec::new();
        self.solve_csc_into(a, csc, b, workers, &mut x)?;
        Ok(x)
    }

    // Verify the correction against the assembled (unscaled) CSC values.
    // CSR supplies row traversal order for independent residual reductions.
    pub(crate) fn solve_csc_into(
        &mut self,
        a: &Matrix,
        csc: &[f64],
        b: &[f64],
        workers: usize,
        x: &mut Vec<f64>,
    ) -> Result<()> {
        x.resize(b.len(), 0.);
        // The caller keeps the CSC stamp fixed until the next numeric
        // update. In particular an unlimited residual pass changes only b.
        let warning = *self.csc_warning.get_or_insert_with(|| {
            let p = &self.slots.pattern;
            for (d, &s) in self.work.iter_mut().zip(&self.slots.diagonal) {
                *d = csc.get(s).copied().unwrap_or(0.);
            }
            self.backend.rank_warning(a.dim())
                || visit_components(
                    |j| (p.col_ptr[j]..p.col_ptr[j + 1]).map(|s| (p.row_idx[s], csc[s])),
                    &mut self.work,
                    x,
                    |_| true,
                )
        });
        x.copy_from_slice(b);
        self.backend
            .solve_activity(x, &mut self.work, &mut self.reach);
        let flat = a.flat.as_ref().unwrap();
        let map = &self.slots.csr_to_csc;
        let sum = |slots: std::ops::Range<usize>, scale: f64| {
            csc_row_sum(&map[slots.clone()], &flat.entries[slots], csc, x, scale)
        };
        let check = if b.len() <= 64 {
            let mut check = ResidualCheck::default();
            for (offsets, &rhs) in flat.offsets.windows(2).zip(b) {
                let row = offsets[0]..offsets[1];
                let len = row.len();
                let [ax, scale, max] = sum(row, rhs.abs());
                check.row(rhs, rhs - ax, scale, max, len + 1);
            }
            if !check.eta.is_finite() {
                return Err(error("non-finite CSC residual"));
            }
            check
        } else {
            Self::segmented_check(
                flat,
                b,
                workers,
                sum,
                &mut self.residual_segments,
                &mut self.chunk_errors,
                &self.long_rows,
            )?
        };
        if check.refine() || warning {
            let map = &self.slots.csr_to_csc;
            let value = |s: usize, _| csc[map[s]];
            // A homogeneous constraint may have just one nonzero term
            // after pivoting through a driven row. Its componentwise error
            // is then one, no matter how small the spurious correction.
            // Try exact zeros first, retaining the original solve if another
            // equation needs the correction or the rank screen fired.
            if !warning && check.eta == 1. {
                self.work.copy_from_slice(x);
                project_homogeneous(flat, map, csc, b, &mut self.work);
                if !a.residual_check(&self.work, b, None, value).refine() {
                    x.copy_from_slice(&self.work);
                    return Ok(());
                }
            }
            let mut solve = |r: &[f64], mut d: Vec<f64>| {
                d.clear();
                d.extend_from_slice(r);
                self.backend
                    .solve_activity(&mut d, &mut self.work, &mut self.reach);
                Ok(d)
            };
            let (refined, alternate) = refine_solution(
                x,
                &mut self.refinement,
                warning,
                |x, r| a.residual_check(x, b, Some(r), value),
                &mut solve,
            )?;
            if !warning && refined.score() <= 1. {
                return Ok(());
            }
            if let Err(e) = verify_refined(
                &live_matrix(a, value),
                b,
                x,
                &mut self.refinement.residual,
                alternate,
                |r| solve(r, std::mem::take(&mut self.refinement.candidate)),
            ) {
                *x = fresh_solve(a, b, value).map_err(|_| e)?;
            }
        }
        Ok(())
    }

    fn segmented_check(
        flat: &FlatRows,
        b: &[f64],
        workers: usize,
        sum: impl Fn(std::ops::Range<usize>, f64) -> [f64; 3] + Sync,
        segments: &mut [(std::ops::Range<usize>, [f64; 3])],
        errors: &mut [ResidualCheck],
        long_rows: &[(usize, std::ops::Range<usize>)],
    ) -> Result<ResidualCheck> {
        parallel(segments, workers, 2, |_, (range, v)| {
            *v = sum(range.clone(), 0.);
            Ok(())
        })?;
        parallel(errors, workers, 2, |chunk, err| {
            *err = ResidualCheck::default();
            let start = chunk * 512;
            for (offset, &rhs) in b[start..b.len().min(start + 512)].iter().enumerate() {
                let i = start + offset;
                let row = flat.offsets[i]..flat.offsets[i + 1];
                let len = row.len();
                let [ax, scale, max] = if len < 2048 {
                    sum(row, rhs.abs())
                } else {
                    let k = long_rows.binary_search_by_key(&i, |r| r.0).unwrap();
                    let parts = &segments[long_rows[k].1.clone()];
                    parts
                        .iter()
                        .fold([0., rhs.abs(), 0_f64], |[ax, scale, max], (_, v)| {
                            [ax + v[0], scale + v[1], max.max(v[2])]
                        })
                };
                let residual = rhs - ax;
                if !residual.is_finite() || !scale.is_finite() {
                    return Err(error("non-finite CSC residual"));
                }
                err.row(rhs, residual, scale, max, len + 1);
            }
            Ok(())
        })?;
        Ok(errors
            .iter()
            .copied()
            .fold(ResidualCheck::default(), ResidualCheck::merge))
    }

    pub fn refactor(&mut self, a: &Matrix) -> Result<RefactorStatus> {
        self.load(a)?;
        self.backend.refactor(&self.values)
    }

    pub fn solve(&self, rhs: &mut [f64], work: &mut [f64]) {
        self.backend.solve(rhs, work)
    }

    pub(crate) fn set_workers(&mut self, workers: usize) {
        self.backend.set_workers(workers);
    }

    pub fn stats(&self) -> LuStats {
        self.backend.stats()
    }
}

// The monolithic sparse solver historically eliminated two-entry leaf
// columns in ascending order before the full rail column. Keep that order
// and its division-before-multiplication rounding for direct star solves.
struct DirectStar {
    rail: usize,
    pivot: f64,
    rail_scale: f64,
    leaves: Vec<(f64, f64, f64)>, // diagonal, L[rail,i], U[i,rail]
}

impl DirectStar {
    fn factor(a: &Matrix) -> Option<Self> {
        let n = a.dim();
        if n < 3 || (a.row(0).len() != 2 && a.row(0).len() != n) || a.nnz() != 3 * n - 2 {
            return None;
        }
        let rail = a.rows().position(|row| row.len() == n)?;
        let mut pivot = a.get(rail, rail);
        let mut rail_scale = pivot.abs();
        let mut leaves = Vec::with_capacity(n);
        for (i, row) in a.rows().enumerate() {
            if i == rail {
                leaves.push((0., 0., 0.));
                continue;
            }
            if row.len() != 2 || a.row(rail)[i].0 != i {
                return None;
            }
            let diag = a.get(i, i);
            let upper = a.get(i, rail);
            let lower = a.row(rail)[i].1;
            if diag == 0.
                || upper == 0.
                || lower == 0.
                || !diag.is_finite()
                || lower.abs() > diag.abs()
                || (lower.abs() == diag.abs() && rail > i)
            {
                return None;
            }
            let multiplier = lower / diag;
            let term = multiplier * upper;
            rail_scale += term.abs();
            pivot -= term;
            leaves.push((diag, multiplier, upper));
        }
        (pivot != 0. && pivot.is_finite()).then_some(Self {
            rail,
            pivot,
            rail_scale,
            leaves,
        })
    }

    fn solve_in_place(&self, x: &mut [f64]) {
        let mut rail_rhs = x[self.rail];
        for (i, &(_, multiplier, _)) in self.leaves.iter().enumerate() {
            if i != self.rail {
                rail_rhs -= multiplier * x[i];
            }
        }
        let rail = rail_rhs / self.pivot;
        for (i, &(diag, _, upper)) in self.leaves.iter().enumerate() {
            if i != self.rail {
                x[i] = (x[i] - upper * rail) / diag;
            }
        }
        x[self.rail] = rail;
    }
}

enum Lu {
    Dense(Dense),
    Sparse(Box<SparseFactor>),
    Star(DirectStar),
}
impl Lu {
    fn rank_warning(&self, n: usize) -> bool {
        match self {
            Self::Dense(f) => f.rcond <= rank_threshold(n),
            Self::Sparse(f) => f.backend.rank_warning(n),
            Self::Star(f) => f.pivot.abs() <= schur_warning_threshold(n) * f.rail_scale,
        }
    }

    fn schur_warning(&self, full_dim: usize) -> bool {
        let threshold = schur_warning_threshold(full_dim);
        match self {
            Self::Dense(f) => f.rcond <= threshold,
            // The norm estimator gives a lower bound on the condition
            // number, so it cannot rule out a cancelled sparse pivot.
            Self::Sparse(f) => {
                f.backend.rank_warning(full_dim)
                    || f.backend.estimate_kappa_1(&f.values).recip() <= threshold
            }
            Self::Star(f) => f.pivot.abs() <= threshold * f.rail_scale,
        }
    }

    fn new(a: &Matrix, sparse: bool) -> Result<Self> {
        Self::with_workers(a, sparse, 1, true)
    }
    fn with_workers(a: &Matrix, sparse: bool, workers: usize, scaled_pivots: bool) -> Result<Self> {
        if a.dim() <= DENSE_MAX && !sparse {
            // Poor row-scaled conditioning alone does not imply rank loss.
            // Retry with independent row/column matching and BTF ordering.
            Dense::factor(a, scaled_pivots)
                .map(Self::Dense)
                .or_else(|_| Self::sparse(a, workers))
        } else if let Some(star) = DirectStar::factor(a) {
            Ok(Self::Star(star))
        } else {
            Self::sparse(a, workers)
        }
    }

    fn sparse(a: &Matrix, workers: usize) -> Result<Self> {
        let mut factor = SparseFactor::analyze(a)?;
        factor.backend.set_workers(workers);
        factor.factor(a)?;
        Ok(Self::Sparse(Box::new(factor)))
    }

    fn solve_in_place(&mut self, x: &mut [f64]) {
        match self {
            Self::Dense(f) => {
                for (v, &divisor) in x.iter_mut().zip(&f.row_divisors) {
                    *v /= divisor;
                }
                f.solve_scaled(x, false);
            }
            Self::Star(f) => f.solve_in_place(x),
            Self::Sparse(f) => f.backend.solve(x, &mut f.work),
        }
    }
    fn nnz(&self) -> usize {
        match self {
            Self::Star(f) => 3 * f.leaves.len() - 2,
            Self::Dense(f) => f.lu.iter().filter(|&&v| v != 0.).count(),
            Self::Sparse(f) => {
                let stats = f.stats();
                stats.nnz_l + stats.nnz_u + stats.nnz_off_block - f.slots.pattern.n
            }
        }
    }
}

// Solves on a caller thread share its helpers for their entire lifetime.
// Mailboxes carry only one borrowed operation at a time. All submitted work
// is joined before the operation or its disjoint slices can go out of scope.
struct Job {
    data: *mut (),
    len: usize,
    offset: usize,
    op: *const (),
    run: unsafe fn(&Job) -> Result<()>,
}
// SAFETY: parallel constructs Job only for Send elements and a Sync closure,
// splits exclusive slices, and waits for every completion, including panics.
unsafe impl Send for Job {}
// One producer and one consumer, alternating strictly. A condvar avoids
// allocating channel waiter records when a worker (or its caller) parks.
struct Mailbox<T>(std::sync::Mutex<Option<T>>, std::sync::Condvar);

impl<T> Mailbox<T> {
    fn new() -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self(Default::default(), Default::default()))
    }
    fn put(&self, value: T) {
        *self.0.lock().unwrap() = Some(value);
        self.1.notify_one();
    }
    fn take(&self) -> T {
        let mut slot = self.0.lock().unwrap();
        loop {
            if let Some(value) = slot.take() {
                return value;
            }
            slot = self.1.wait(slot).unwrap();
        }
    }
}
struct Worker {
    send: std::sync::Arc<Mailbox<Option<Job>>>,
    done: std::sync::Arc<Mailbox<Result<()>>>,
}
impl Drop for Worker {
    fn drop(&mut self) {
        self.send.put(None);
    }
}
impl Worker {
    fn new() -> Self {
        let send = Mailbox::<Option<Job>>::new();
        let done = Mailbox::new();
        let (jobs, reply) = (send.clone(), done.clone());
        std::thread::spawn(move || {
            while let Some(job) = jobs.take() {
                let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    // SAFETY: the caller keeps both borrows alive until done.
                    unsafe { (job.run)(&job) }
                }))
                .unwrap_or_else(|_| Err(error("local block worker panicked")));
                reply.put(outcome);
            }
        });
        Self { send, done }
    }
}
thread_local! {
    static WORKERS: std::cell::RefCell<Vec<Worker>> = const {std::cell::RefCell::new(Vec::new())};
}
// The matrix dimensions determine chunk boundaries. The pool only decides
// which worker owns each complete chunk, including a short final chunk.
pub(crate) fn parallel_chunks<T: Send>(
    values: &mut [T],
    size: usize,
    workers: usize,
    op: impl Fn(usize, &mut [T]) + Sync,
) -> Result<()> {
    parallel_jobs(
        values.chunks_mut(size).enumerate(),
        workers,
        |(chunk, part)| {
            op(chunk * size, part);
            Ok(())
        },
    )
}

// Claim disjoint borrows lazily. Only iterator advancement is serialized,
// and the worker tokens are zero-sized even on a many-core host.
pub(crate) fn parallel_jobs<I: Iterator + Send>(
    mut jobs: I,
    workers: usize,
    op: impl Fn(I::Item) -> Result<()> + Sync,
) -> Result<()> {
    let count = workers.min(jobs.size_hint().1.unwrap_or(workers));
    if count <= 1 {
        return jobs.try_for_each(op);
    }
    let pending = std::sync::Mutex::new(jobs);
    parallel(&mut vec![(); count], count, 1, |_, ()| loop {
        let job = pending.lock().unwrap().next();
        match job {
            Some(job) => op(job)?,
            None => return Ok(()),
        }
    })?;
    Ok(())
}

pub(crate) fn all_rows(
    rows: usize,
    workers: usize,
    predicate: impl Fn(usize) -> bool + Sync,
) -> Result<bool> {
    if workers <= 1 || rows <= CHUNK_ROWS {
        return Ok((0..rows).all(predicate));
    }
    use std::sync::atomic::{AtomicBool, Ordering};
    let passed = AtomicBool::new(true);
    parallel_jobs((0..rows).step_by(CHUNK_ROWS), workers, |start| {
        if !(start..rows.min(start + CHUNK_ROWS)).all(&predicate) {
            passed.store(false, Ordering::Relaxed);
        }
        Ok(())
    })?;
    Ok(passed.into_inner())
}

pub(crate) fn parallel<T: Send, F: Fn(usize, &mut T) -> Result<()> + Sync>(
    items: &mut [T],
    workers: usize,
    min_chunk: usize,
    op: F,
) -> Result<Duration> {
    unsafe fn invoke<T, F: Fn(usize, &mut T) -> Result<()>>(job: &Job) -> Result<()> {
        // SAFETY: constructed below with these exact T and F types.
        let slice = unsafe { std::slice::from_raw_parts_mut(job.data.cast::<T>(), job.len) };
        let op = unsafe { &*job.op.cast::<F>() };
        slice
            .iter_mut()
            .enumerate()
            .try_for_each(|(i, v)| op(job.offset + i, v))
    }
    let count = workers.min((items.len() / min_chunk).max(1));
    if count <= 1 {
        items
            .iter_mut()
            .enumerate()
            .try_for_each(|(i, v)| op(i, v))?;
        return Ok(Duration::ZERO);
    }
    WORKERS.with_borrow_mut(|pool| {
        while pool.len() < count - 1 {
            pool.push(Worker::new());
        }
        // Give every requested worker a nonempty partition, including when
        // the number of parameters (or blocks) is not a multiple of count.
        let chunk = items.len() / count;
        let extra = items.len() % count;
        let (first, mut tail) = items.split_at_mut(chunk + usize::from(extra > 0));
        let mut offset = first.len();
        let mut result = Ok(());
        for (i, worker) in pool[..count - 1].iter().enumerate() {
            let (part, rest) = tail.split_at_mut(chunk + usize::from(i + 1 < extra));
            tail = rest;
            let len = part.len();
            worker.send.put(Some(Job {
                data: part.as_mut_ptr().cast(),
                len,
                offset,
                op: (&op as *const F).cast(),
                run: invoke::<T, F>,
            }));
            offset += len;
        }
        let main = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            first.iter_mut().enumerate().try_for_each(|(i, v)| op(i, v))
        }));
        let wait = Instant::now();
        for worker in &pool[..count - 1] {
            result = result.and(worker.done.take());
        }
        main.unwrap_or_else(|p| std::panic::resume_unwind(p))?;
        result.map(|()| wait.elapsed())
    })
}

// Batch costs vary with limiter branches and with heterogeneous CPU cores.
// Hand out another exclusive batch as soon as a worker finishes its last.
pub(crate) fn parallel_batches<T: Send>(
    items: &mut [T],
    workers: usize,
    op: impl Fn(&mut T) -> Result<()> + Sync,
) -> Result<()> {
    if workers <= 1 || items.len() <= 1 {
        return items.iter_mut().try_for_each(op);
    }
    // Retain spatial locality across adjacent panels.
    let per_claim = (items.len() / workers / 8).max(1);
    parallel_jobs(items.chunks_mut(per_claim), workers, |chunk| {
        chunk.iter_mut().try_for_each(&op)
    })
}

struct PortRow {
    index: usize,
    response_scale: f64,
    value: f64, // Norton admittance during factorization, then current for each RHS
    edges: usize,
}
struct Star {
    aggregates: Vec<PortRow>,
    sparse_lower_bound: usize,
    rail: usize,
    local: Vec<(f64, f64)>, // diagonal and local response to border voltage
    coupling: Vec<(usize, f64)>,
    pivot: f64,
    rail_scale: f64,
}
struct Block {
    ids: Vec<usize>,
    solution: Vec<f64>,
    lu: Lu,
    response: BTreeMap<usize, Vec<f64>>,
    coupling: Vec<(usize, usize, f64)>,
}
struct Bordered {
    border: Vec<usize>,
    blocks: Vec<Block>,
    interface: Lu,
    rail: Vec<f64>,
    rank_warning: bool,
}
enum Factors {
    Direct(Lu),
    Star(Star),
    Bordered(Bordered),
}
pub(crate) struct Factorization {
    factors: Factors,
    pub metrics: Metrics,
    workers: usize,
}
impl Factorization {
    pub(crate) fn new(a: &Matrix, backend: &Backend) -> Result<Self> {
        Self::with_workers(a, backend, 1)
    }
    pub(crate) fn with_workers(a: &Matrix, backend: &Backend, workers: usize) -> Result<Self> {
        Self::with_pivoting(a, backend, workers, true)
    }
    pub(crate) fn with_pivoting(
        a: &Matrix,
        backend: &Backend,
        mut workers: usize,
        scaled_pivots: bool,
    ) -> Result<Self> {
        let mut m = Metrics {
            structural_nnz: a.nnz(),
            ..Default::default()
        };

        let factors = match backend {
            Backend::Schur {
                border,
                num_workers,
            } => {
                workers = *num_workers;
                let mut boundary = vec![None; a.dim()];
                if workers == 0 || border.is_empty() {
                    return Err(error("empty Schur border or worker set"));
                }
                for (k, &i) in border.iter().enumerate() {
                    if i >= a.dim() || boundary[i].replace(k).is_some() {
                        return Err(error("invalid Schur border"));
                    }
                }
                m.gamma_dim = border.len();
                m.rail_row_nnz = a.row(border[0]).len();
                let candidate = Self::bordered(a, border, &boundary, workers, &mut m).ok();
                // A structural zero can disappear from sparse numeric LU.
                // A nonsingular factor always contains at least n pivots.
                if let Some(f) = candidate {
                    let lower_bound = match &f {
                        Factors::Star(f) => f.sparse_lower_bound,
                        _ => a.dim(),
                    };
                    if m.factor_nnz <= lower_bound * 3 / 2 {
                        f
                    } else {
                        let single = Lu::sparse(a, workers)?;
                        if 2 * m.factor_nnz > 3 * single.nnz() {
                            m.factor_nnz = single.nnz();
                            m.sparse_fallback = true;
                            Factors::Direct(single)
                        } else {
                            f
                        }
                    }
                } else {
                    let single = Lu::sparse(a, workers)?;
                    m.factor_nnz = single.nnz();
                    m.sparse_fallback = true;
                    Factors::Direct(single)
                }
            }
            _ => {
                let lu = Lu::with_workers(
                    a,
                    matches!(backend, Backend::Sparse),
                    workers,
                    scaled_pivots,
                )?;
                m.sparse_fallback = matches!(backend, Backend::Auto)
                    && a.dim() <= DENSE_MAX
                    && matches!(lu, Lu::Sparse(_));
                m.factor_nnz = lu.nnz();
                Factors::Direct(lu)
            }
        };
        if let Factors::Direct(Lu::Sparse(f)) = &factors {
            m.off_block_nnz = f.stats().nnz_off_block;
        }
        Ok(Self {
            factors,
            metrics: m,
            workers,
        })
    }
    // Newton scratch can be rebuilt at any accepted state. Its matching and
    // scaling must depend only on the pattern, including on a warm DC start.
    pub(crate) fn symbolic_sparse(
        a: &Matrix,
        workers: usize,
        shared: &OnceLock<Result<NewtonPlan>>,
    ) -> Result<Self> {
        let plan = shared
            .get_or_init(|| NewtonPlan::analyze(a))
            .as_ref()
            .map_err(Clone::clone)?;
        let backend = HelixLu::from_newton_plan(plan.symbolic.clone(), workers);
        let factor = SparseFactor::new(a, plan.slots.clone(), backend, vec![0.; a.nnz()], false);
        Ok(Self {
            factors: Factors::Direct(Lu::Sparse(Box::new(factor))),
            metrics: Metrics {
                structural_nnz: a.nnz(),
                ..Default::default()
            },
            workers,
        })
    }

    // Consume the old factor so a failed partial update can never be solved.
    // Only the permutation and storage survive a change of Newton tangent.
    pub(crate) fn refactor_dense_dc(mut self, a: &Matrix, scaled_pivots: bool) -> Option<Self> {
        let Factors::Direct(lu) = &mut self.factors else {
            return None;
        };
        let Lu::Dense(f) = lu else { return None };
        if f.n != a.dim() {
            return None;
        }
        f.refactor(a, DenseOrder::new(scaled_pivots)).ok()?;
        self.metrics = Metrics {
            structural_nnz: a.nnz(),
            factor_nnz: lu.nnz(),
            ..Default::default()
        };
        Some(self)
    }

    // A local DC block is reassembled without numeric zeros. Revalidate
    // every slot and the weighted matching before reusing its schedule.
    pub(crate) fn update_block(&mut self, a: &Matrix) -> Result<bool> {
        let Some(f) = self.sparse_numeric() else {
            return Ok(false);
        };
        if f.load(a).is_err() || !f.backend.update_linear(&f.values, None)? {
            return Ok(false);
        }
        let stats = f.stats();
        self.metrics.factor_nnz = stats.nnz_l + stats.nnz_u + stats.nnz_off_block - a.dim();
        self.metrics.off_block_nnz = stats.nnz_off_block;
        Ok(true)
    }

    pub(crate) fn is_dense(&self) -> bool {
        matches!(self.factors, Factors::Direct(Lu::Dense(_)))
    }

    pub(crate) fn sparse_numeric(&mut self) -> Option<&mut SparseFactor> {
        if let Factors::Direct(Lu::Sparse(f)) = &mut self.factors {
            Some(f)
        } else {
            None
        }
    }
    fn bordered(
        a: &Matrix,
        border: &[usize],
        boundary: &[Option<usize>],
        workers: usize,
        m: &mut Metrics,
    ) -> Result<Factors> {
        let rail = border[0];
        if border.len() == 1 {
            let leaf: Vec<_> = a
                .rows()
                .enumerate()
                .map(|(i, row)| row.iter().all(|&(j, v)| v == 0. || j == i || j == rail))
                .collect();
            let mut aggregates: Vec<_> = (0..a.dim())
                .filter(|&i| i != rail && !leaf[i])
                .map(|index| PortRow {
                    index,
                    response_scale: 0.,
                    value: 0.,
                    edges: 0,
                })
                .collect();
            // Independent port rows may depend on any diagonal leaf but
            // never on each other. Keep the CSR column order within each sum.
            if aggregates.iter().all(|p| {
                a.row(p.index)
                    .iter()
                    .all(|&(j, v)| v == 0. || j == p.index || j == rail || leaf[j])
            }) {
                let mut local = vec![(0., 0.); a.dim()];
                let chunk = 1024;
                m.worker_wait += parallel(&mut local, workers, chunk, |i, v| {
                    if i != rail {
                        let d = a.get(i, i);
                        pivot(d)?;
                        *v = (d, a.get(i, rail) / d);
                    }
                    Ok(())
                })?;
                m.worker_wait += parallel(&mut aggregates, workers, 16, |_, port| {
                    let i = port.index;
                    let mut response = a.get(i, rail);
                    let mut scale = response.abs();
                    for &(j, c) in a.row(i) {
                        if j != rail && j != i && c != 0. {
                            port.edges += 1;
                            let term = c * local[j].1;
                            scale += term.abs();
                            response -= term;
                        }
                    }
                    port.value = response / local[i].0;
                    port.response_scale = scale / local[i].0.abs();
                    Ok(())
                })?;
                for port in &aggregates {
                    local[port.index].1 = port.value;
                }
                let edges: usize = aggregates.iter().map(|p| p.edges).sum();
                let coupling: Vec<_> = a
                    .row(rail)
                    .iter()
                    .copied()
                    .filter(|&(i, v)| i != rail && v != 0.)
                    .collect();
                let mut d = a.get(rail, rail);
                let mut rail_scale = d.abs();
                for &(i, c) in &coupling {
                    let term = c * local[i].1;
                    rail_scale += term.abs();
                    d -= term;
                }
                // Include cancellation inside a multi-leaf port even if its
                // computed Norton admittance is exactly zero.
                for port in &aggregates {
                    let c = a.get(rail, port.index);
                    if c != 0. {
                        rail_scale += c.abs() * (port.response_scale - port.value.abs()).max(0.);
                    }
                }
                pivot(d)?;
                m.factor_nnz =
                    a.dim() + local.iter().filter(|v| v.1 != 0.).count() + coupling.len() + edges;
                // For each vertex linked directly to the rail the connected
                // LU graph needs an edge in addition to its diagonal pivot.
                let connected = (0..a.dim())
                    .filter(|&i| i != rail && a.get(i, rail) != 0.)
                    .count()
                    + coupling
                        .iter()
                        .filter(|&&(i, _)| a.get(i, rail) == 0.)
                        .count();
                return Ok(Factors::Star(Star {
                    rail,
                    aggregates,
                    local,
                    coupling,
                    pivot: d,
                    rail_scale,
                    sparse_lower_bound: a.dim() + connected,
                }));
            }
        }
        let mut graph = vec![vec![]; a.dim()];
        for (i, row) in a.rows().enumerate() {
            if boundary[i].is_none() {
                for &(j, v) in row {
                    if i != j && v != 0. && boundary[j].is_none() {
                        graph[i].push(j);
                        graph[j].push(i);
                    }
                }
            }
        }
        let mut loc = vec![None; a.dim()];
        let mut groups = Vec::new();
        for i in 0..a.dim() {
            if boundary[i].is_some() || loc[i].is_some() {
                continue;
            }
            let mut ids = vec![i];
            loc[i] = Some((groups.len(), 0));
            let mut k = 0;
            while k < ids.len() {
                for &j in &graph[ids[k]] {
                    if loc[j].is_none() {
                        loc[j] = Some((groups.len(), ids.len()));
                        ids.push(j);
                    }
                }
                k += 1;
            }
            groups.push(ids);
        }
        // A dense response vector per touched interface column can dwarf
        // the original matrix. Estimate its storage before allocating any.
        let mut touched = vec![usize::MAX; border.len()];
        let mut response_slots = 0usize;
        let mut interface_cols = vec![0usize; groups.len()];
        for (p, ids) in groups.iter().enumerate() {
            for &i in ids {
                for &(j, v) in a.row(i) {
                    if let Some(k) = boundary[j].filter(|&k| v != 0. && touched[k] != p) {
                        touched[k] = p;
                        interface_cols[p] += 1;
                        response_slots = response_slots.saturating_add(ids.len());
                    }
                }
            }
        }
        // A single eliminated hub can also create a dense interface, even
        // when all the response vectors have length one.
        let mut last_row = vec![usize::MAX; groups.len()];
        let mut interface_terms = 0usize;
        for (k, &i) in border.iter().enumerate() {
            for &(j, v) in a.row(i) {
                if let Some((p, _)) = loc[j].filter(|&(p, _)| v != 0. && last_row[p] != k) {
                    last_row[p] = k;
                    interface_terms = interface_terms.saturating_add(interface_cols[p]);
                }
            }
        }
        if response_slots.max(interface_terms) > a.nnz().saturating_mul(8) {
            return Err(error("Schur responses exceed sparse storage budget"));
        }
        let mut blocks: Vec<_> = (0..groups.len()).map(|_| None).collect();
        m.worker_wait += parallel(&mut blocks, workers, 4, |p, out| {
            let ids = &groups[p];
            let mut local = Matrix::new(ids.len());
            let mut response = BTreeMap::new();
            for (i, &global) in ids.iter().enumerate() {
                for &(j, v) in a.row(global) {
                    if v == 0. {
                        continue;
                    }
                    if let Some(k) = boundary[j] {
                        response.entry(k).or_insert_with(|| vec![0.; ids.len()])[i] = v;
                    } else {
                        local.add(i, loc[j].unwrap().1, v);
                    }
                }
            }
            let mut lu = Lu::new(&local, false)?;
            for w in response.values_mut() {
                lu.solve_in_place(w);
            }
            *out = Some(Block {
                ids: ids.clone(),
                solution: Vec::new(),
                lu,
                response,
                coupling: vec![],
            });
            Ok(())
        })?;
        let mut blocks: Vec<_> = blocks.into_iter().flatten().collect();
        let mut interface = Matrix::new(border.len());
        // Accumulate absolute contributions before cancellation, in the same
        // order as the Schur updates. An intact column can hide a lost row
        // and vice versa, so compare each axis against its own scale.
        let mut row_scale = vec![0_f64; border.len()];
        let mut col_scale = vec![0_f64; border.len()];
        for (k, &i) in border.iter().enumerate() {
            for &(j, c) in a.row(i) {
                if let Some(l) = boundary[j] {
                    row_scale[k] += c.abs();
                    col_scale[l] += c.abs();
                    interface.add(k, l, c);
                } else {
                    let (p, l) = loc[j].unwrap();
                    blocks[p].coupling.push((k, l, c));
                }
            }
        }
        // Check cancellation while forming the Schur complement. A scalar
        // interface LU alone has condition number one even after rank loss.
        let mut rank_warning = false;
        // A weak interior tie can disappear behind a well-grounded border.
        // Screen each factor against the rank budget of the original system.
        for block in &blocks {
            rank_warning |= block.lu.schur_warning(a.dim());
            m.factor_nnz += block.lu.nnz()
                + block.coupling.len()
                + block
                    .response
                    .values()
                    .flatten()
                    .filter(|&&v| v != 0.)
                    .count();
            for &(k, l, c) in &block.coupling {
                for (&j, w) in &block.response {
                    let term = c * w[l];
                    row_scale[k] += term.abs();
                    col_scale[j] += term.abs();
                    interface.add(k, j, -term);
                }
            }
        }
        let threshold = schur_warning_threshold(a.dim());
        let mut max_col_interface = vec![0_f64; border.len()];
        for (row, scale) in interface.rows().zip(row_scale) {
            let mut maximum = 0_f64;
            for &(j, v) in row {
                maximum = maximum.max(v.abs());
                max_col_interface[j] = max_col_interface[j].max(v.abs());
            }
            rank_warning |= maximum <= threshold * scale;
        }
        rank_warning |= max_col_interface
            .into_iter()
            .zip(col_scale)
            .any(|(maximum, scale)| maximum <= threshold * scale);
        let interface = Lu::new(&interface, false)?;
        rank_warning |= interface.schur_warning(a.dim());
        m.factor_nnz += interface.nnz();
        Ok(Factors::Bordered(Bordered {
            border: border.to_vec(),
            blocks,
            interface,
            rail: Vec::new(),
            rank_warning,
        }))
    }
    #[cfg(test)]
    fn apply(&mut self, a: &Matrix, b: &[f64]) -> Result<Vec<f64>> {
        self.apply_into(a, b, Vec::new())
    }

    fn apply_into(&mut self, a: &Matrix, b: &[f64], mut x: Vec<f64>) -> Result<Vec<f64>> {
        match &mut self.factors {
            Factors::Direct(Lu::Sparse(f)) => {
                // As in solve_csc, borrow the solution as the component queue
                // before loading the RHS. Only the first solve of a stamp
                // needs the weak-reference check.
                x.resize(b.len(), 0.);
                if f.row_warnings.is_none() {
                    let rank = f.backend.rank_warning(a.dim());
                    let weak = !rank
                        && weak_reference_warning(
                            |i| a.row(i).iter().copied(),
                            &mut f.work,
                            &mut x,
                        );
                    f.row_warnings = Some((rank, weak));
                }
                x.copy_from_slice(b);
                f.backend.solve_activity(&mut x, &mut f.work, &mut f.reach);
                Ok(x)
            }
            Factors::Direct(Lu::Dense(f)) => Ok(f.solve_into(b, x)),
            Factors::Direct(Lu::Star(f)) => {
                x.clear();
                x.extend_from_slice(b);
                f.solve_in_place(&mut x);
                Ok(x)
            }
            Factors::Star(f) => {
                x.clear();
                x.extend_from_slice(b);
                parallel(&mut x, self.workers, 8192, |i, v| {
                    if i != f.rail {
                        *v /= f.local[i].0;
                    }
                    Ok(())
                })?;
                parallel(&mut f.aggregates, self.workers, 16, |_, port| {
                    let i = port.index;
                    let mut rhs = b[i];
                    for &(j, c) in a.row(i) {
                        if j != i && j != f.rail {
                            rhs -= c * x[j];
                        }
                    }
                    port.value = rhs / f.local[i].0;
                    Ok(())
                })?;
                for port in &f.aggregates {
                    x[port.index] = port.value;
                }
                let mut rhs = b[f.rail];
                for &(i, c) in &f.coupling {
                    rhs -= c * x[i];
                }
                let rail = rhs / f.pivot;
                for (v, local) in x.iter_mut().zip(&f.local) {
                    *v -= local.1 * rail;
                }
                x[f.rail] = rail;
                Ok(x)
            }
            Factors::Bordered(f) => {
                parallel(&mut f.blocks, self.workers, 4, |_, block| {
                    block.solution.clear();
                    block.solution.extend(block.ids.iter().map(|&i| b[i]));
                    block.lu.solve_in_place(&mut block.solution);
                    Ok(())
                })?;
                let rail = &mut f.rail;
                rail.clear();
                rail.extend(f.border.iter().map(|&i| b[i]));
                for block in &f.blocks {
                    let y = &block.solution;
                    for &(k, l, c) in &block.coupling {
                        rail[k] -= c * y[l];
                    }
                }
                f.interface.solve_in_place(rail);
                x.resize(b.len(), 0.);
                for (&i, &v) in f.border.iter().zip(rail.iter()) {
                    x[i] = v;
                }
                for block in &f.blocks {
                    let y = &block.solution;
                    for (l, &i) in block.ids.iter().enumerate() {
                        x[i] = y[l]
                            - block
                                .response
                                .iter()
                                .map(|(&j, w)| w[l] * rail[j])
                                .sum::<f64>();
                    }
                }
                Ok(x)
            }
        }
    }
    pub(crate) fn solve(&mut self, a: &Matrix, b: &[f64]) -> Result<(Vec<f64>, Metrics)> {
        self.solve_into(a, b, Vec::new())
    }
    pub(crate) fn solve_into(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
    ) -> Result<(Vec<f64>, Metrics)> {
        match self.solve_checked_into(a, b, buffer) {
            // Dense pivoting can contaminate a homogeneous MNA block with
            // roundoff from the driven ports. Retry with block-triangular LU.
            Err(_) if !matches!(self.factors, Factors::Direct(Lu::Sparse(_))) => {
                let lu = Lu::sparse(a, self.workers)?;
                self.metrics.factor_nnz = lu.nnz();
                if let Lu::Sparse(f) = &lu {
                    self.metrics.off_block_nnz = f.stats().nnz_off_block;
                }
                self.metrics.sparse_fallback = true;
                self.factors = Factors::Direct(lu);
                self.solve_checked(a, b)
            }
            result => result,
        }
    }
    // Digital bridges replay a bit-exact analog trajectory. When guarding a
    // pivot changed the elimination order, retain the original rounding only
    // if that order independently passes the rank and both residual checks.
    // The guarded factor remains available if the replay candidate fails.
    pub(crate) fn bridge_replay(&self, a: &Matrix) -> Option<Self> {
        if !matches!(&self.factors, Factors::Direct(Lu::Dense(f)) if f.repivoted) {
            return None;
        }
        let lu = Lu::Dense(Dense::factor_ordered(a, DenseOrder::BridgeReplay).ok()?);
        Some(Self {
            metrics: Metrics {
                factor_nnz: lu.nnz(),
                ..self.metrics
            },
            factors: Factors::Direct(lu),
            workers: self.workers,
        })
    }

    pub(crate) fn solve_checked(&mut self, a: &Matrix, b: &[f64]) -> Result<(Vec<f64>, Metrics)> {
        self.solve_checked_into(a, b, Vec::new())
    }

    pub(crate) fn solve_checked_into(
        &mut self,
        a: &Matrix,
        b: &[f64],
        buffer: Vec<f64>,
    ) -> Result<(Vec<f64>, Metrics)> {
        let start = Instant::now();
        let mut x = self.apply_into(a, b, buffer)?;
        // Check dense solutions against the original stamp and RHS. A rounded
        // dot product can hide the entire residual of a cancelling KCL row.
        let mut scratch = [0.; DENSE_MAX];
        let mut residual =
            a.residual_check(&x, b, self.is_dense().then_some(&mut scratch), |_, v| v);
        let n = a.dim();
        let (warning, weak_reference) = if let Some(f) = self.sparse_numeric() {
            f.row_warnings.expect("sparse apply checked this stamp")
        } else {
            let row = |i| a.row(i).iter().copied();
            let rank = match &self.factors {
                Factors::Direct(f) => f.rank_warning(n),
                Factors::Star(f) => f.pivot.abs() <= schur_warning_threshold(n) * f.rail_scale,
                Factors::Bordered(f) => f.rank_warning,
            };
            let weak = !rank
                && if n <= DENSE_MAX {
                    weak_reference_warning(row, &mut scratch[..n], &mut [0.; DENSE_MAX])
                } else {
                    weak_reference_warning(row, &mut vec![0.; n], &mut vec![0.; n])
                };
            (rank, weak)
        };
        // Schur cancellation can leave a small backward error but a
        // resolvable voltage offset. Try a compensated correction first.
        let refine = weak_reference
            || (warning
                && matches!(
                    self.factors,
                    Factors::Bordered(_) | Factors::Star(_) | Factors::Direct(Lu::Star(_))
                ));
        let mut alternate = None;
        let needs_refinement = residual.refine() || refine;
        let mut refinement = Refinement::default();
        if needs_refinement || warning {
            if let Some(f) = self.sparse_numeric() {
                refinement = std::mem::take(&mut f.refinement);
            }
        }
        if needs_refinement {
            (residual, alternate) = refine_solution(
                &mut x,
                &mut refinement,
                refine,
                |x, r| a.residual_check(x, b, Some(r), |_, v| v),
                |r, buffer| self.apply_into(a, r, buffer),
            )?;
        }
        if residual.score() > 1. || warning || weak_reference || x.iter().any(|v| !v.is_finite()) {
            refinement.residual.resize(b.len(), 0.);
            let verified = verify_refined(
                &live_matrix(a, |_, v| v),
                b,
                &mut x,
                &mut refinement.residual,
                alternate,
                |r| self.apply_into(a, r, std::mem::take(&mut refinement.candidate)),
            );
            if let Err(e) = verified {
                if let Some(f) = self.sparse_numeric() {
                    f.refinement = refinement;
                    if let Ok(y) = fresh_solve(a, b, |_, v| v) {
                        let mut metrics = self.metrics;
                        metrics.sparse_fallback = true;
                        metrics.rail_solve = start.elapsed();
                        return Ok((y, metrics));
                    }
                }
                return Err(e);
            }
        }
        if needs_refinement || warning {
            if let Some(f) = self.sparse_numeric() {
                f.refinement = refinement;
            }
        }
        let mut m = self.metrics;
        m.rail_solve = start.elapsed();
        Ok((x, m))
    }
}

pub fn solve(a: &Matrix, b: &[f64], backend: &Backend) -> Result<(Vec<f64>, Metrics)> {
    if a.dim() != b.len() {
        return Err(error("matrix/rhs dimension mismatch"));
    }
    Factorization::new(a, backend)?.solve(a, b)
}

/// Rectangular sparse elimination for differentiated constraints at a jump.
/// State columns precede derivative columns. Derivative gauges can be free;
/// a free state or an incompatible constraint is an initialization error.
pub(crate) fn constrained_state(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    n: usize,
    verify: bool,
) -> Result<Vec<f64>> {
    constrained_solution(equations, 2 * n, 0..n, verify)
}

// The transposed startup projection also has free gauges. Only the
// requested multipliers need to be unique in that system.
pub(crate) fn constrained_solution(
    mut equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
) -> Result<Vec<f64>> {
    // Structural zeros must not hide one-variable equations.
    for (row, _, _) in &mut equations {
        row.retain(|_, v| *v != 0.);
    }
    // Redundant nonlinear constraints need only agree at the root. Intermediate
    // Newton tangents can intersect different right-hand sides.
    let original = verify.then(|| equations.clone());
    // Allow one epsilon per cancelling term. A wider band can erase
    // a resolved unit difference between coefficients near 2^50.
    const ROUND_OFF: f64 = f64::EPSILON;
    let mut pivots = vec![];
    let mut free = vec![Vec::<(usize, f64)>::new(); columns];
    for (j, dependencies) in free.iter_mut().enumerate() {
        let start = pivots.len();
        let p = equations[start..]
            .iter()
            .enumerate()
            .filter_map(|(i, (r, _, _))| {
                // A one-variable constraint fixes this state exactly. Pivot
                // it before a larger KCL coefficient, or back substitution
                // can recover a zero charge by cancelling noisy currents.
                r.get(&j).map(|v| (start + i, r.len() == 1, v.abs()))
            })
            .max_by(|a, b| a.1.cmp(&b.1).then_with(|| a.2.total_cmp(&b.2)));
        let Some((p, _, _)) = p else {
            dependencies.push((j, 1.));
            continue;
        };
        equations.swap(start, p);
        let (head, rest) = equations.split_at_mut(start + 1);
        let (r, b, _) = &head[start];
        let d = r[&j];
        pivot(d)?;
        for (other, rhs, _) in rest {
            if let Some(v) = other.remove(&j) {
                let m = v / d;
                *rhs -= m * b;
                for (&k, &a) in r.range(j + 1..) {
                    let old = other.get(&k).copied().unwrap_or(0.);
                    let z = old - m * a;
                    if z.abs() <= 2. * ROUND_OFF * old.abs() {
                        other.remove(&k);
                    } else {
                        other.insert(k, z);
                    }
                }
            }
        }
        pivots.push(j);
    }
    let mut x = vec![0.; columns];
    // Track the coefficient of each free variable. A state may depend on
    // several slopes whose free parts cancel (e.g. the shared flux rate
    // of perfectly coupled windings), even though neither slope is unique.
    for (i, &j) in pivots.iter().enumerate().rev() {
        let (r, b, _) = &equations[i];
        let mut coefficients = BTreeMap::new();
        for (&k, &v) in r.range(j + 1..) {
            for &(gauge, weight) in &free[k] {
                let (sum, scale) = coefficients.entry(gauge).or_insert((0., 0.));
                *sum -= v * weight;
                *scale += (v * weight).abs();
            }
        }
        for (gauge, (sum, scale)) in coefficients {
            if !scale.is_finite() {
                return Err(error("non-finite constraint coefficient"));
            }
            if sum.abs() > ROUND_OFF * scale {
                free[j].push((gauge, sum / r[&j]));
            }
        }
        x[j] = (b - r.range(j + 1..).map(|(&k, v)| x[k] * v).sum::<f64>()) / r[&j];
    }
    if free[required.clone()].iter().any(|f| !f.is_empty()) {
        return Err(error("underdetermined jump state"));
    }
    for (r, b, absolute_floor) in original.into_iter().flatten() {
        let residual = r.iter().map(|(&i, v)| v * x[i]).sum::<f64>() - b;
        let scale = b.abs() + r.iter().map(|(&i, v)| (v * x[i]).abs()).sum::<f64>();
        if !residual.is_finite() || residual.abs() > absolute_floor + 1e-10 * scale.max(1e-30) {
            return Err(error("incompatible charge and algebraic constraints"));
        }
    }
    x.copy_within(required.clone(), 0);
    x.truncate(required.len());
    Ok(x)
}

#[cfg(test)]
mod worker_tests {
    use super::*;

    #[test]
    fn jump_requires_unique_states_but_allows_free_slopes() -> Result<()> {
        // x = u + 2v and u + 2v = 3 fix x without fixing u or v.
        let solve = |weight: f64| {
            constrained_solution(
                vec![
                    (BTreeMap::from([(0, 1.), (1, -1.), (2, -weight)]), 0., 0.),
                    (BTreeMap::from([(1, 1.), (2, 2.)]), 3., 0.),
                ],
                3,
                0..1,
                true,
            )
        };
        assert_eq!(solve(2.)?, [3.]);
        assert!(solve(2.001).is_err());
        Ok(())
    }

    #[test]
    fn jump_keeps_unit_dependence_next_to_large_slope_coefficients() -> Result<()> {
        let m = 2_f64.powi(50);
        for delta in [0., 1.] {
            // Both systems leave x = 3 + delta*v with v free. The first
            // subtracts the large terms in back substitution, the second
            // during elimination of u.
            let back = constrained_solution(
                vec![
                    (BTreeMap::from([(0, 1.), (1, -1.), (2, -m - delta)]), 0., 0.),
                    (BTreeMap::from([(1, 1.), (2, m)]), 3., 0.),
                ],
                3,
                0..1,
                true,
            );
            let forward = constrained_solution(
                vec![
                    (BTreeMap::from([(0, 1.), (1, 1.), (2, m)]), 3., 0.),
                    (BTreeMap::from([(0, 1.), (2, m + delta)]), 0., 0.),
                ],
                3,
                1..2,
                true,
            );
            for result in [back, forward] {
                if delta == 0. {
                    assert_eq!(result?, [3.]);
                } else {
                    assert!(result.unwrap_err().to_string().contains("underdetermined"));
                }
            }
        }
        Ok(())
    }

    fn assert_inconsistent<const N: usize>(rows: [[f64; N]; N], b: [f64; N]) {
        let mut a = Matrix::new(N);
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let csc = Csc::from(&a);
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        let pattern = CscPattern::from_matrix(&a).unwrap().pattern;
        let mut lu = GpLu::analyze(&pattern).unwrap();
        if lu.factor(&csc.values).is_ok() {
            let eta = lu.solve_with_refinement(
                &pattern,
                &csc.values,
                &b,
                &mut [0.; N],
                &mut [0.; N],
                &mut [0.; N],
            );
            assert!(eta.is_infinite());
        }
        for workers in [1, 20] {
            for (backend, scaled) in [
                (Backend::Auto, false),
                (Backend::Auto, true),
                (Backend::Sparse, true),
            ] {
                let err = Factorization::with_pivoting(&a, &backend, workers, scaled)
                    .and_then(|mut f| f.solve(&a, &b))
                    .unwrap_err();
                assert!(err.to_string().contains("singular"), "{backend:?}: {err}");
            }
            let mut f = SparseFactor::analyze(&a).unwrap();
            let err = f
                .factor_csc(&csc.values)
                .and_then(|()| f.solve_csc(&a, &csc.values, &b, workers))
                .unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
    }

    #[test]
    fn many_opposite_leaf_updates_trigger_both_star_checks() -> Result<()> {
        let mut a = Matrix::new(33);
        let tiny = 2_f64.powi(-39);
        a.add(0, 0, tiny);
        for i in 1..33 {
            a.add(i, i, 1.);
            a.add(0, i, 1.);
            a.add(i, 0, if i <= 16 { 1. } else { -1. });
        }
        assert!(tiny > rank_threshold(a.dim()));
        let direct = Lu::new(&a, true)?;
        assert!(matches!(direct, Lu::Star(_)) && direct.rank_warning(a.dim()));
        for num_workers in [1, 20] {
            let f = Factorization::new(
                &a,
                &Backend::Schur {
                    border: vec![0],
                    num_workers,
                },
            )?;
            let Factors::Star(star) = f.factors else {
                panic!("expected a Schur star")
            };
            assert!(star.pivot.abs() <= rank_threshold(a.dim()) * star.rail_scale);
        }
        Ok(())
    }

    #[test]
    fn star_tracks_cancellation_inside_a_port() -> Result<()> {
        let mut a = Matrix::new(3);
        a.add(0, 0, f64::EPSILON);
        a.add(0, 1, 1.);
        for j in 0..3 {
            a.add(1, j, 1.);
        }
        a.add(2, 0, 1.);
        a.add(2, 2, 1.);
        let f = Factorization::new(
            &a,
            &Backend::Schur {
                border: vec![0],
                num_workers: 20,
            },
        )?;
        let Factors::Star(star) = f.factors else {
            panic!("expected a Schur star");
        };
        assert_eq!(star.aggregates[0].value, 0.);
        assert!(star.rail_scale >= 2.);
        Ok(())
    }

    #[test]
    fn bordered_detects_cancelled_column_with_intact_rows() -> Result<()> {
        // Eliminating node 2 leaves [[tiny, 1], [0, 2]]. Both rows and
        // the small interface LU clear their individual rank screens.
        let mut a = Matrix::new(64);
        let tiny = 2_f64.powi(-41);
        a.add(0, 0, 1. + tiny);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        a.add(1, 1, 2.);
        a.add(0, 2, 1.);
        a.add(1, 2, 1.);
        a.add(2, 0, 1.);
        for i in 2..a.dim() {
            a.add(i, i, 1.);
        }
        for num_workers in [1, 20] {
            let f = Factorization::new(
                &a,
                &Backend::Schur {
                    border: vec![0, 1],
                    num_workers,
                },
            )?;
            let Factors::Bordered(f) = f.factors else {
                panic!("expected a bordered factor")
            };
            assert!(!f.interface.rank_warning(f.border.len()));
            assert!(f.rank_warning);
        }
        Ok(())
    }

    fn weakly_grounded_pair_with_load() -> Matrix {
        let mut a = Matrix::new(3);
        a.add(0, 0, 3.);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3. + 2_f64.powi(-51));
        a.add(2, 0, -1.);
        a.add(2, 2, 1.);
        a.freeze();
        a
    }

    #[test]
    fn one_way_load_prevents_weak_reference_exemption() -> Result<()> {
        let a = weakly_grounded_pair_with_load();
        let b = [1., -1., 0.];
        // A common shift can satisfy the load and still pass the residual check.
        let mut shifted = [0.5, 1. / 6., 0.5];
        assert!(a.backward_error(&shifted, &b) <= f64::EPSILON);
        let err = verify_live(&a, &b, &mut shifted).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");

        let run = |workers| -> Result<_> {
            let mut errors = Vec::new();
            let schur = (0..a.dim()).map(|i| Backend::Schur {
                border: vec![i],
                num_workers: workers,
            });
            for backend in [Backend::Auto, Backend::Sparse].into_iter().chain(schur) {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                let err = f.solve(&a, &b).unwrap_err();
                assert!(err.to_string().contains("singular"), "{backend:?}: {err}");
                errors.push(err.to_string());
            }
            Ok(errors)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn reference_restoration_tracks_live_csc_couplings() -> Result<()> {
        let a = weakly_grounded_pair_with_load();
        let b = [1., -1., 0.];
        let run = |workers| -> Result<_> {
            let mut f = SparseFactor::analyze(&a)?;
            let mut values = Csc::from(&a).values;
            let load = f.csr_to_csc()[a.slot(2, 0)];
            values[load] = 0.;
            f.factor_csc(&values)?;
            let isolated = f.solve_csc(&a, &values, &b, workers)?;
            assert!((isolated[0] - 1. / 3.).abs() <= f64::EPSILON);
            assert_eq!(isolated[1..], [0., 0.]);

            values[load] = -1.;
            f.refactor_csc(&values)?;
            let err = f.solve_csc(&a, &values, &b, workers).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");

            // With a strong shunt the same load needs no rank exemption.
            values[f.csr_to_csc()[a.slot(1, 1)]] = 4.;
            f.refactor_csc(&values)?;
            let loaded = f.solve_csc(&a, &values, &b, workers)?;
            for (&v, expected) in loaded.iter().zip([1. / 3., 0., 1. / 3.]) {
                assert!((v - expected).abs() <= f64::EPSILON, "{loaded:?}");
            }
            Ok(isolated
                .into_iter()
                .chain(loaded)
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn weak_pair_with_padding(n: usize, connect: bool) -> (Matrix, Vec<f64>) {
        let mut a = Matrix::new(n);
        let mut b = vec![1.; n];
        b[..3].copy_from_slice(&[0.7, -0.7, 0.3]);
        let t = 1e-9;
        a.add(0, 0, 3. + t);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3.);
        a.add(0, 2, -t);
        a.add(2, 0, -t);
        a.add(2, 2, 1. + t);
        for i in 3..n {
            a.add(i, i, 1.);
            if connect {
                // Keep the 1 V loads in the same BTF block at fixed bias.
                a.add(i, i, 0.125);
                a.add(i, 2, -0.125);
                a.add(2, i, -0.125);
                a.add(2, 2, 0.125);
                b[i] += 0.125 * 0.7;
                b[2] -= 0.125 * 0.7;
            }
        }
        a.freeze();
        (a, b)
    }

    #[test]
    fn weak_tie_rank_is_independent_of_disconnected_padding() -> Result<()> {
        let (a, b) = weak_pair_with_padding(4096, false);
        let run = |workers| -> Result<_> {
            let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
            let x = f.solve_checked(&a, &b)?.0;
            for (&v, expected) in x.iter().zip([0.3, 1. / 15., 0.3]) {
                assert!((v - expected).abs() < 1e-7, "{v}");
            }
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn permuted_weak_tie(p: [usize; 4], t: f64, s: f64) -> Matrix {
        let original = weak_tie_matrix(t, s);
        let mut a = Matrix::new(4);
        for (i, &row) in p.iter().enumerate() {
            for (j, &col) in p.iter().enumerate() {
                a.add(i, j, original.get(row, col));
            }
        }
        a.freeze();
        a
    }

    fn all_orders() -> impl Iterator<Item = [usize; 4]> {
        (0..4).flat_map(|i| {
            (0..4).filter(move |&j| j != i).flat_map(move |j| {
                (0..4)
                    .filter(move |&k| k != i && k != j)
                    .map(move |k| [i, j, k, 6 - i - j - k])
            })
        })
    }

    #[test]
    fn quiescent_weak_tie_is_independent_of_node_order() -> Result<()> {
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        for p in all_orders() {
            let anchor = p.iter().position(|&i| i == 2).unwrap();
            for (t, s, drive) in [
                (1e-9, 1e-6, 0.7),
                (1e-9, 1e-7, 1.),
                (1e-9, 1e-7, 0.7),
                (1e-9, 1e-9, 1.),
                (1e-9, 1e-8, 0.7),
                (2_f64.powi(-30), 2_f64.powi(-23), 0.7),
                (2_f64.powi(-30), 2_f64.powi(-30), 0.7),
                (1e-9, 1e-9, 0.7),
            ] {
                let a = permuted_weak_tie(p, t, s);
                let b = p.map(|i| [0., 0., drive, -drive][i]);
                let expected = p.map(|i| [0., 0., 0., -drive / 3.][i]);
                let pattern = CscPattern::from_matrix(&a)?.pattern;
                let values = Csc::from(&a).values;
                let run = |num_workers| -> Result<_> {
                    let mut bits = Vec::new();
                    let mut check = |x: Vec<f64>| {
                        for (&actual, target) in x.iter().zip(expected) {
                            assert!((actual - target).abs() < 1e-12, "{p:?} {t:e} {s:e} {x:?}");
                        }
                        bits.extend(x.iter().map(|v| v.to_bits()));
                    };
                    for backend in [
                        Backend::Auto,
                        Backend::Sparse,
                        Backend::Schur {
                            border: vec![anchor],
                            num_workers,
                        },
                    ] {
                        let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                        check(
                            f.solve_checked(&a, &b)
                                .unwrap_or_else(|e| panic!("{p:?} {t:e} {s:e} {backend:?} {e}"))
                                .0,
                        );
                    }
                    let mut lu = SparseFactor::analyze(&a)?;
                    lu.factor_csc(&values)?;
                    check(lu.solve_csc(&a, &values, &b, num_workers)?);
                    let mut gp = GpLu::analyze(&pattern)?;
                    gp.factor(&values)?;
                    let mut x = vec![0.; 4];
                    let eta = gp.solve_with_refinement(
                        &pattern,
                        &values,
                        &b,
                        &mut x,
                        &mut [0.; 4],
                        &mut [0.; 4],
                    );
                    assert!(eta <= BACKWARD_LIMIT, "{p:?} {t:e} {s:e} GP {x:?}");
                    check(x);
                    Ok(bits)
                };
                assert_eq!(run(1)?, run(20)?);
            }
        }
        Ok(())
    }

    #[test]
    fn compact_linear_refresh_rechecks_matching_and_reloads_after_failure() -> Result<()> {
        // The leading block is [[k, 1], [2, 4]]. Below k=2 the
        // independent column maxima no longer certify the diagonal.
        for n in [64, 65] {
            let mut a = Matrix::new(n);
            for i in 0..n {
                a.add(i, i, 4.);
            }
            a.add(0, 1, 1.);
            a.add(1, 0, 2.);
            a.freeze();
            let mut f = SparseFactor::analyze(&a)?;
            f.set_workers(20);
            assert!(f.is_compact());
            f.factor(&a)?;
            for k in [3., 3.5, 1., 4., 5.] {
                *a.checked_entry_mut(0, 0).unwrap() = k;
                let partial = f.backend.can_refresh_columns();
                assert!(f.update_linear(&a)?);
                if partial {
                    assert_eq!(f.changed_columns, [0]);
                }
                assert_eq!(f.backend.can_refresh_columns(), k >= 2.);
                let mut rhs = vec![1.; n];
                let (fresh, _) = solve(&a, &rhs, &Backend::Sparse)?;
                f.solve(&mut rhs, &mut vec![0.; n]);
                assert!(rhs
                    .iter()
                    .zip(fresh)
                    .all(|(x, y)| x.to_bits() == y.to_bits()));
            }
            // The optimal assignment swaps at k < 0.5. A rejected
            // rematch cannot hit, even with an identical raw stamp.
            *a.checked_entry_mut(0, 0).unwrap() = 0.25;
            assert!(!f.update_linear(&a)?);
            assert!(!f.same_values(&a));
            *a.checked_entry_mut(0, 0).unwrap() = 5.;
            assert!(f.update_linear(&a)?);
            assert_eq!(f.stats().factor_calls, 2);
            assert!(f.same_values(&a));
            f.invalidate_numeric();
            assert!(!f.same_values(&a));
        }
        Ok(())
    }

    #[test]
    fn linear_refactor_rechecks_weak_ties_after_a_strong_stamp() -> Result<()> {
        let strong = weak_tie_matrix(1., 1.);
        let weak = weak_tie_matrix(2_f64.powi(-30), 2_f64.powi(-23));
        let rhs = [0., 0., 0.7, -0.7];
        let mut f = Factorization::with_workers(&strong, &Backend::Sparse, 20)?;
        f.solve_checked(&strong, &rhs)?;
        for a in [&weak, &strong, &weak] {
            let sparse = f.sparse_numeric().unwrap();
            assert!(sparse.update_linear(a)?);
            let (x, _) = f.solve_checked(a, &rhs)?;
            let (fresh, _) = solve(a, &rhs, &Backend::Sparse)?;
            assert!(x.iter().zip(fresh).all(|(v, w)| v.to_bits() == w.to_bits()));
        }
        Ok(())
    }

    #[test]
    fn weak_tie_rejects_active_drift_and_floating_blocks_in_every_order() {
        let t = 2_f64.powi(-30);
        let s = 2_f64.powi(-23);
        let net = 2_f64.powi(-43);
        let wrong = (net / s) * (4. / 3.);
        for p in all_orders() {
            let a = permuted_weak_tie(p, t, s);
            let b = p.map(|i| [0., 0., -1024. + net, 1024.][i]);
            let mut x = p.map(|i| [wrong, wrong, wrong, wrong + 1024. / 3.][i]);
            assert!(verify_live(&a, &b, &mut x).is_err(), "{p:?}");
            for backend in [Backend::Auto, Backend::Sparse] {
                let (v, _) =
                    solve(&a, &b, &backend).unwrap_or_else(|e| panic!("{p:?} {backend:?} {e}"));
                for (i, &node) in p.iter().enumerate() {
                    if node != 3 {
                        assert!((v[i] - net / s).abs() < 1e-6 * net / s, "{p:?} {v:?}");
                    }
                }
            }
            let floating = permuted_weak_tie(p, t, 0.);
            assert!(
                verify_live(&floating, &[0.; 4], &mut [0.; 4]).is_err(),
                "{p:?}"
            );
            for backend in [Backend::Auto, Backend::Sparse] {
                assert!(solve(&floating, &[0.; 4], &backend).is_err(), "{p:?}");
            }
        }
    }

    #[test]
    fn weak_tie_follows_active_pair() -> Result<()> {
        let t = 2_f64.powi(-30);
        let s = 2_f64.powi(-23);
        let a = weak_tie_matrix(t, s);
        let net = 2_f64.powi(-43);
        // Summing KCL leaves s*x[2] = net. No current crosses the tie.
        let target = net / s;
        let b = [0., 0., -1024. + net, 1024.];
        let wrong = target * (4. / 3.);
        let mut x = [wrong, wrong, wrong, wrong + b[3] / 3.];
        let mut r = [0.; 4];
        assert!(a.residual_check(&x, &b, Some(&mut r), |_, v| v).eta < REFINEMENT_GATE);
        assert_eq!(&r[..2], &[0., 0.]);
        assert_ne!(r[2] + r[3], 0.);
        assert!(verify_live(&a, &b, &mut x).is_err());

        use crate::sparse_lu::{GpLu, SparseLuBackend};
        let pattern = CscPattern::from_matrix(&a)?.pattern;
        let values = Csc::from(&a).values;
        let mut gp = GpLu::analyze(&pattern)?;
        gp.factor(&values)?;
        let run = |workers| -> Result<_> {
            let mut bits = Vec::new();
            // Moving the small net current between the two driven rows
            // changes whether refinement improves the backward error.
            for b in [
                b,
                [0., 0., 1024., -1024. + net],
                [0., 0., 1000., -1000. + net],
            ] {
                let mut check = |x: Vec<f64>| {
                    for v in &x[..3] {
                        assert!((v - target).abs() < 1e-6 * target, "{b:?} {x:?}");
                    }
                    bits.extend(x.into_iter().map(f64::to_bits));
                };
                for backend in [
                    Backend::Auto,
                    Backend::Sparse,
                    Backend::Schur {
                        border: vec![2],
                        num_workers: workers,
                    },
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, workers)?;
                    check(f.solve_checked(&a, &b)?.0);
                }
                let mut lu = SparseFactor::analyze(&a)?;
                lu.factor_csc(&values)?;
                check(lu.solve_csc(&a, &values, &b, workers)?);
                let mut x = vec![0.; 4];
                let eta = gp.solve_with_refinement(
                    &pattern,
                    &values,
                    &b,
                    &mut x,
                    &mut [0.; 4],
                    &mut [0.; 4],
                );
                assert!(eta <= BACKWARD_LIMIT);
                check(x);
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn weak_tie_distinguishes_net_current_from_active_pair_roundoff() -> Result<()> {
        // Two islands follow opposite ends of a driven resistor. The
        // 256 V island must not set the relative tolerance of the 0 V one.
        let t = 2_f64.powi(-30);
        let s = 2_f64.powi(-23);
        let mut a = Matrix::new(6);
        for (i, j, g) in [(0, 1, 3.), (0, 2, t), (2, 3, 3.), (3, 4, t), (4, 5, 3.)] {
            a.add(i, i, g);
            a.add(j, j, g);
            a.add(i, j, -g);
            a.add(j, i, -g);
        }
        a.add(2, 2, s);
        a.freeze();
        // Only the first island sits at virtual ground. The second
        // must retain the full drop after a non-binary drive.
        for backend in [Backend::Auto, Backend::Sparse] {
            let (v, _) = solve(&a, &[0., 0., -0.7, 0.7, 0., 0.], &backend)?;
            for (&actual, target) in v.iter().zip([0., 0., 0., 0.7 / 3., 0.7 / 3., 0.7 / 3.]) {
                assert!((actual - target).abs() < 1e-12, "{backend:?} {v:?}");
            }
        }
        let mut x = [0., 0., 0., 256., 256., 256.];
        let ulp = 2_f64.powi(-43);
        // Equal and opposite residuals change only the resistor drop.
        let mut b = [0., 0., -768. - ulp, 768. + ulp, 0., 0.];
        verify_live(&a, &b, &mut x)?;
        // Leaving only row 3 in error shifts both references by ulp/s.
        // Neither the small island nor its immediate neighbor has a residual.
        b[2] = -768.;
        let mut residual = [0.; 6];
        a.residual_check(&x, &b, Some(&mut residual), |_, v| v);
        assert_eq!(residual, [0., 0., 0., ulp, 0., 0.]);
        assert!(verify_live(&a, &b, &mut x).is_err());
        Ok(())
    }

    #[test]
    fn weak_tie_at_virtual_ground_survives_active_block_roundoff() -> Result<()> {
        let a = weak_tie_matrix(1e-9, 1.);
        let b = [0., 0., 0.7, -0.7];
        let expected = [0., 0., 0., -0.7 / 3.];
        let run = |num_workers| -> Result<_> {
            let mut bits = Vec::new();
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![2],
                    num_workers,
                },
            ] {
                let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                let x = f.solve_checked(&a, &b)?.0;
                for (&v, target) in x.iter().zip(expected) {
                    assert!((v - target).abs() < 1e-14, "{x:?}");
                }
                bits.extend(x.into_iter().map(f64::to_bits));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        // A tiny reference offset needs an absolute drift floor even
        // when propagating roundoff through the active pair.
        let mut near_zero = [1e-13, 1e-13, 1.2e-13, expected[3]];
        verify_live(&a, &b, &mut near_zero)?;
        Ok(())
    }

    #[test]
    fn weak_tie_drift_is_local_to_the_island() -> Result<()> {
        let (a, b) = weak_pair_with_padding(64, true);
        let mut x = vec![1.; a.dim()];
        x[..3].copy_from_slice(&[0.3, 1. / 15., 0.3]);
        verify_live(&a, &b, &mut x)?;
        x[0] += 0.01;
        x[1] += 0.01;
        assert!(a.backward_error(&x, &b) < BACKWARD_LIMIT);
        assert!(verify_live(&a, &b, &mut x).is_err());
        Ok(())
    }

    #[test]
    fn resolved_resistor_ties_survive_schur_warning() -> Result<()> {
        for t in [1e-7, 1e-8, 1e-9] {
            let mut a = Matrix::new(3);
            for (i, row) in [[3. + t, -3., -t], [-3., 3., 0.], [-t, 0., 1. + t]]
                .iter()
                .enumerate()
            {
                for (j, &v) in row.iter().enumerate() {
                    a.add(i, j, v);
                }
            }
            a.freeze();
            let b = [0.7, -0.7, 0.3];
            let run = |num_workers| -> Result<_> {
                let mut results = Vec::new();
                for backend in [
                    Backend::Auto,
                    Backend::Sparse,
                    Backend::Schur {
                        border: vec![2],
                        num_workers,
                    },
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                    results.push(f.solve_checked(&a, &b)?.0);
                }
                let mut sparse = SparseFactor::analyze(&a)?;
                let values = Csc::from(&a).values;
                sparse.factor_csc(&values)?;
                results.push(sparse.solve_csc(&a, &values, &b, num_workers)?);
                for x in &results {
                    for (&v, expected) in x.iter().zip([0.3, 1. / 15., 0.3]) {
                        assert!((v - expected).abs() < (1e-16 / t).max(2e-9), "{t:e} {x:?}");
                    }
                }
                Ok(results
                    .into_iter()
                    .flatten()
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
            if t == 1e-9 {
                // Backward error alone misses a 10 mV common offset.
                let mut drifted = [0.31, 1. / 15. + 0.01, 0.3];
                assert!(a.backward_error(&drifted, &b) < BACKWARD_LIMIT);
                assert!(verify_live(&a, &b, &mut drifted).is_err());
            }
        }
        Ok(())
    }

    #[test]
    fn weak_tie_between_resistor_pairs_cannot_hide_local_offset() -> Result<()> {
        for power in [-47, -41, -40, -39] {
            let t = 2_f64.powi(power);
            check_weak_tie(t, t, 1.)?;
        }
        Ok(())
    }

    #[test]
    fn grounded_border_cannot_hide_a_weak_interior_reference() -> Result<()> {
        check_weak_tie(2_f64.powi(-41), 1., 1000.)?;
        check_weak_tie(2_f64.powi(-40), 1., 1000.)
    }

    #[test]
    fn sparse_schur_interface_checks_condition_above_pivot_cutoff() -> Result<()> {
        let n = DENSE_MAX + 2;
        let mut a = Matrix::new(n);
        // A well-grounded interior and a border containing a weak pair.
        // Neither interface row loses scale when forming the complement.
        for i in 0..n - 2 {
            a.add(i, i, 1.);
        }
        a.add(n - 2, n - 2, 3. + 2_f64.powi(-30));
        a.add(n - 2, n - 1, -3.);
        a.add(n - 1, n - 2, -3.);
        a.add(n - 1, n - 1, 3.);
        let mut b = vec![1.; n];
        b[n - 1] = -1.;
        let run = |num_workers| -> Result<_> {
            let backend = Backend::Schur {
                border: (1..n).collect(),
                num_workers,
            };
            let mut f = Factorization::new(&a, &backend)?;
            let Factors::Bordered(border) = &f.factors else {
                panic!("expected a Schur interface");
            };
            assert!(matches!(border.interface, Lu::Sparse(_)));
            assert!(!border.interface.rank_warning(n));
            assert!(border.rank_warning);
            let (x, _) = f.solve_checked(&a, &b)?;
            assert_eq!(x[n - 2], 0.);
            assert!((x[n - 1] + 1. / 3.).abs() < 1e-14);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn weak_tie_matrix(t: f64, shunt: f64) -> Matrix {
        let mut a = Matrix::new(4);
        for (i, j, g) in [(0, 1, 3.), (2, 3, 3.), (0, 2, t)] {
            a.add(i, i, g);
            a.add(j, j, g);
            a.add(i, j, -g);
            a.add(j, i, -g);
        }
        a.add(2, 2, shunt);
        a.freeze();
        a
    }

    fn check_weak_tie(t: f64, shunt: f64, drive: f64) -> Result<()> {
        let a = weak_tie_matrix(t, shunt);
        let run = |num_workers| -> Result<_> {
            let mut errors = vec![];
            for border in [vec![2], vec![0, 1]] {
                let backend = Backend::Schur {
                    border,
                    num_workers,
                };
                let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                // The weak pair can be either an interior block or the interface.
                assert!(matches!(&f.factors, Factors::Bordered(b) if b.rank_warning));
                let err = f.solve(&a, &[drive, -drive, 1., -1.]).unwrap_err();
                assert!(err.to_string().contains("singular"), "{err}");
                errors.push(err.to_string());
            }
            Ok(errors)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn grounded_resistor_at_binary64_frontier() -> Result<()> {
        for power in [-45, -51] {
            check_grounded_resistor(1, power)?;
        }
        assert_inconsistent([[3., -3.], [-3., 3.]], [1., -1. + f64::EPSILON]);
        Ok(())
    }

    #[test]
    fn resolved_shunt_above_rank_threshold_in_either_node_order() -> Result<()> {
        for ground in [0, 1] {
            check_grounded_resistor(ground, -43)?;
            check_grounded_resistor(ground, -42)?;
            check_grounded_resistor(ground, -41)?;
            check_grounded_resistor(ground, -30)?;
        }
        Ok(())
    }

    fn check_grounded_resistor(ground: usize, power: i32) -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 3.);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3.);
        a.add(ground, ground, 2_f64.powi(power));
        a.freeze();
        let rhs = [1., -1.];
        let run = |workers| -> Result<_> {
            let mut results = vec![];
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![0],
                    num_workers: workers,
                },
                Backend::Schur {
                    border: vec![1],
                    num_workers: workers,
                },
            ] {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                // A fallback pivot order can hide a false rank rejection.
                results.push(f.solve_checked(&a, &rhs)?.0);
                results.push(f.solve(&a, &rhs)?.0);
            }
            let mut f = SparseFactor::analyze(&a)?;
            let csc = Csc::from(&a);
            f.factor_csc(&csc.values)?;
            results.push(f.solve_csc(&a, &csc.values, &rhs, workers)?);
            use crate::sparse_lu::{GpLu, SparseLuBackend};
            let pattern = CscPattern::from_matrix(&a)?.pattern;
            let mut gp = GpLu::analyze(&pattern)?;
            gp.factor(&csc.values)?;
            let mut x = vec![0.; 2];
            let eta = gp.solve_with_refinement(
                &pattern,
                &csc.values,
                &rhs,
                &mut x,
                &mut [0.; 2],
                &mut [0.; 2],
            );
            assert!(eta <= f64::EPSILON);
            results.push(x);
            for x in &results {
                assert!(
                    (x[0] - x[1] - 1. / 3.).abs() < 1e-12 && x[ground].abs() < 1e-12,
                    "{ground} {power} {x:?}"
                );
            }
            Ok(results
                .into_iter()
                .flatten()
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn strong_path_to_a_voltage_constraint_is_not_a_weak_tie() {
        let mut a = Matrix::new(4);
        for i in 0..2 {
            a.add(i, i, 3.);
            a.add(i, i + 1, -3.);
            a.add(i + 1, i, -3.);
            a.add(i + 1, i + 1, 3.);
        }
        a.add(2, 3, 1.);
        a.add(3, 2, 1.);
        let referenced = restore_reference(&a, &[0.; 4], &mut [0.; 4]);
        assert!(referenced.iter().all(|&r| r == Reference::Ordinary));
    }

    #[test]
    fn unrelated_shunt_or_mna_row_does_not_hide_weak_reference() -> Result<()> {
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        for mna in [false, true] {
            let mut a = Matrix::new(if mna { 4 } else { 3 });
            a.add(0, 0, 3. + 1e-12);
            a.add(0, 1, -3.);
            a.add(1, 0, -3.);
            a.add(1, 1, 3.);
            a.add(2, 2, 1.);
            if mna {
                a.add(2, 3, 1.);
                a.add(3, 2, 1.);
            }
            a.freeze();
            let b = &[1., -1., 2., 3.][..a.dim()];
            let run = |workers| -> Result<_> {
                let mut results = vec![];
                for backend in [Backend::Auto, Backend::Sparse] {
                    let mut f = Factorization::with_workers(&a, &backend, workers)?;
                    results.push(f.solve_checked(&a, b)?.0);
                }
                let mut f = SparseFactor::analyze(&a)?;
                let values = Csc::from(&a).values;
                assert!(f
                    .slots
                    .pattern
                    .weak_reference_warning(&values, &mut f.work, &mut [0.; 4]));
                f.factor_csc(&values)?;
                results.push(f.solve_csc(&a, &values, b, workers)?);
                let pattern = &f.slots.pattern;
                let mut gp = GpLu::analyze(pattern)?;
                gp.factor(&values)?;
                let mut x = vec![0.; a.dim()];
                let eta = gp.solve_with_refinement(
                    pattern,
                    &values,
                    b,
                    &mut x,
                    &mut f.work,
                    &mut vec![0.; a.dim()],
                );
                assert!(eta <= f64::EPSILON);
                results.push(x);
                for x in &results {
                    assert_eq!(x[0], 0., "{x:?}");
                    assert!((x[1] + 1. / 3.).abs() < 1e-14, "{x:?}");
                    assert_eq!(x[2], if mna { 3. } else { 2. });
                }
                Ok(results
                    .into_iter()
                    .flatten()
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn independent_weak_shunts_have_separate_references() -> Result<()> {
        let mut a = Matrix::new(5);
        for (i, g) in [(0, 3.), (2, 7.)] {
            a.add(i, i, g);
            a.add(i, i + 1, -g);
            a.add(i + 1, i, -g);
            a.add(i + 1, i + 1, g + 2_f64.powi(-45));
        }
        a.add(4, 4, 1.);
        for num_workers in [1, 20] {
            let backend = Backend::Schur {
                border: vec![0, 2],
                num_workers,
            };
            let (x, _) = solve(&a, &[1., -1., 1., -1., 42.], &backend)?;
            for (&v, target) in x.iter().zip([1. / 3., 0., 1. / 7., 0., 42.]) {
                assert!((v - target).abs() < 1e-12, "{x:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn balanced_current_splits_between_equal_weak_shunts() -> Result<()> {
        for power in [-45, -43] {
            let mut a = Matrix::new(2);
            for i in 0..2 {
                a.add(i, i, 3. + 2_f64.powi(power));
                a.add(i, 1 - i, -3.);
            }
            for backend in [Backend::Auto, Backend::Sparse] {
                let (x, _) = solve(&a, &[1., -1.], &backend)?;
                let expected = 1. / (6. + 2_f64.powi(power));
                assert!((x[0] - expected).abs() < 1e-14, "{backend:?} {x:?}");
                assert_eq!(x[0], -x[1]);
            }
        }
        Ok(())
    }

    #[test]
    fn weakly_grounded_chain_keeps_the_reference_voltage() -> Result<()> {
        let mut a = Matrix::new(3);
        for (i, g) in [(0, 3.), (1, 5.)] {
            a.add(i, i, g);
            a.add(i + 1, i + 1, g);
            a.add(i, i + 1, -g);
            a.add(i + 1, i, -g);
        }
        let rhs = [1., 0., -1.];
        for (ground, shunt) in [(2, 2_f64.powi(-45)), (1, 2_f64.powi(-49))] {
            let mut a = a.clone();
            a.add(ground, ground, shunt);
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![1],
                    num_workers: 20,
                },
                Backend::Schur {
                    border: vec![0, 2],
                    num_workers: 20,
                },
            ] {
                let (x, _) = solve(&a, &rhs, &backend)
                    .map_err(|e| error(format!("{ground} {backend:?}: {e}")))?;
                let expected = [1. / 3. + 0.2, 0.2, 0.];
                for (&v, expected) in x.iter().zip(expected.map(|v| v - expected[ground])) {
                    assert!((v - expected).abs() < 1e-12, "{backend:?}: {x:?}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn grounded_chain_with_unequal_branches() -> Result<()> {
        let mut a = Matrix::new(3);
        let g = 2_f64.powi(-20);
        for (i, j, v) in [(0, 1, 3.), (1, 2, g)] {
            a.add(i, i, v);
            a.add(j, j, v);
            a.add(i, j, -v);
            a.add(j, i, -v);
        }
        a.add(2, 2, 2_f64.powi(-43));
        a.freeze();
        let run = |num_workers| -> Result<_> {
            let mut bits = vec![];
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![0],
                    num_workers,
                },
                Backend::Schur {
                    border: vec![1],
                    num_workers,
                },
                Backend::Schur {
                    border: vec![2],
                    num_workers,
                },
            ] {
                for (rhs, expected) in [
                    ([1., -1., 0.], [1. / 3., 0., 0.]),
                    ([1., 0., -1.], [1. / g + 1. / 3., 1. / g, 0.]),
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                    let (x, _) = f
                        .solve(&a, &rhs)
                        .map_err(|e| error(format!("{backend:?} {rhs:?}: {e}")))?;
                    for (&v, target) in x.iter().zip(expected) {
                        assert!(
                            (v - target).abs() < 1e-12 * target.abs().max(1.),
                            "{backend:?} {x:?}"
                        );
                        bits.push(v.to_bits());
                    }
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn inconsistent_sum_of_rows_is_singular() {
        assert_inconsistent(
            [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]],
            [1., 0., 0.],
        );
    }

    #[test]
    fn large_rhs_does_not_mask_dependent_rows() {
        let a = [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]];
        assert_inconsistent(a, [1000., 0., 1001.]);
        assert_inconsistent(a, [16000001., 16000000., 32000000.]);
    }

    #[test]
    fn nearly_consistent_rhs_does_not_mask_rank_loss() {
        let a = [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]];
        assert_inconsistent(a, [10000000001., 10000000000., 20000000000.]);
        assert_inconsistent(a, [1.00000000005, 1., 2.]);
    }

    #[test]
    fn direct_star_rejects_cancelled_rail_in_spice_op() -> Result<()> {
        let mut deck = String::from("* cancelled rail\nRpos rail 0 0.1\n");
        for i in 1..=32 {
            deck.push_str(&format!("R{i} rail n{i} 5\n"));
        }
        deck.push_str("Gneg rail 0 rail 0 -10\nI0 0 rail 1m\nI1 0 n1 100m\n.end");
        let c = crate::parse_netlist(&deck)?;
        let (a, _) = c.jacobians(0., &c.initial())?;
        assert!(matches!(
            Factorization::new(&a, &Backend::Auto)?.factors,
            Factors::Direct(Lu::Star(_))
        ));
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let err = c.dc(0., &Backend::Auto).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn schur_star_rejects_cancelled_rail() -> Result<()> {
        let mut a = Matrix::new(4);
        a.add(0, 0, 10. + 0.1 + 0.2 + 0.7 - 10.);
        for (i, g) in [(1, 0.1), (2, 0.2), (3, 0.7)] {
            a.add(i, i, g);
            a.add(0, i, -g);
            a.add(i, 0, -g);
        }
        for num_workers in [1, 20] {
            let mut f = Factorization::new(
                &a,
                &Backend::Schur {
                    border: vec![0],
                    num_workers,
                },
            )?;
            assert!(matches!(f.factors, Factors::Star(_)));
            let err = f.solve(&a, &[1e-3, 0.5, -0.5, 0.]).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn bordered_rejects_rank_loss_in_local_block() -> Result<()> {
        let mut a = Matrix::new(4);
        for (i, row) in [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]]
            .into_iter()
            .enumerate()
        {
            for (j, v) in row.into_iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.add(3, 3, 1.);
        for num_workers in [1, 20] {
            for border in [vec![3], vec![0, 3]] {
                let mut f = Factorization::new(
                    &a,
                    &Backend::Schur {
                        border,
                        num_workers,
                    },
                )?;
                assert!(matches!(f.factors, Factors::Bordered(_)));
                let err = f
                    .solve(&a, &[16000001., 16000000., 32000000., 1e10])
                    .unwrap_err();
                assert!(err.to_string().contains("singular"), "{err}");
            }
        }
        Ok(())
    }

    #[test]
    fn independent_load_does_not_mask_singular_block() {
        assert_inconsistent(
            [
                [1., 1., 16., 0.],
                [17., 16., 16., 0.],
                [18., 17., 32., 0.],
                [0., 0., 0., 1.],
            ],
            [1., 0., 0., 1024.],
        );
    }

    #[test]
    fn subnormal_lift_checks_returned_solution() {
        let mut a = Matrix::new(1);
        a.add(0, 0, 10000.);
        let b = [3e-320];
        assert!(fresh_solve(&a, &b, |_, v| v).is_err());
        for backend in [Backend::Auto, Backend::Sparse] {
            assert!(solve(&a, &b, &backend).is_err());
        }
    }

    #[test]
    fn feedback_with_small_series_resistance_is_well_scaled() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("n1");
        let i = b.node("in");
        let o = b.node("out");
        let buf = b.node("buf");
        b.current(GROUND, p, Source::Dc(1.1e-6));
        b.resistor(p, i, 1e-10);
        b.resistor(i, o, 1e6);
        b.vcvs(o, GROUND, GROUND, i, 1e6);
        b.vcvs(buf, GROUND, o, GROUND, 1.3);
        b.resistor(buf, GROUND, 1000.);
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let x = c.dc_op(0., &c.initial(), &backend)?;
            // The assembled input diagonal rounds the 1 uS feedback to one ulp.
            let expected = -1.1 / (1. + ((1e10_f64 + 1e-6) - 1e10));
            assert!((x[o.0] - expected).abs() < 1e-10, "{x:?}");
            assert!((x[buf.0] - 1.3 * x[o.0]).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn inconsistent_five_by_five_is_singular() {
        assert_inconsistent(
            [
                [-26., 30., 29., -22., 11.],
                [33., 37., -43., -27., 0.],
                [48., -23., 24., -30., 19.],
                [40., 22., -42., -12., 8.],
                [22., 4., 9., -20., 15.],
            ],
            [0., 0., 0., 0., 1.],
        );
    }

    #[test]
    fn inconsistent_proportional_columns_are_singular() {
        assert_inconsistent(
            [[36., 896., 672.], [0., 1152., 864.], [28., 36., 27.]],
            [0., 0., 1.],
        );
    }

    #[test]
    fn large_transconductance_preserves_voltage_constraints() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("1");
        let q = b.node("2");
        let branch = b.voltage(p, GROUND, Source::Dc(1.));
        b.resistor(p, GROUND, 0.5);
        b.vccs(p, GROUND, q, GROUND, 1e16);
        b.resistor(q, GROUND, 1.);
        let c = b.build()?;
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let x = c.dc_op(0., &c.initial(), &Backend::Auto)?;
            assert_eq!([x[p.0], x[q.0], x[branch.0]], [1., 0., -2.]);
        }
        Ok(())
    }

    #[test]
    fn mos_drain_with_one_ulp_shunt_has_full_rank() -> Result<()> {
        off_state_leakage(2_f64.powi(-39), None, 1e-12)
    }

    #[test]
    fn off_state_mos_preserves_fractional_ulp_leakage() -> Result<()> {
        off_state_leakage(1.25e-12, None, 1e-6)
    }

    #[test]
    fn off_state_mos_keeps_sub_ulp_leak_resistor() -> Result<()> {
        off_state_leakage(1.25e-12, Some(2e12), 1e-12)
    }

    #[test]
    fn off_state_mos_converges_with_one_teraohm_leak() -> Result<()> {
        off_state_leakage(1.25e-12, Some(1e12), 1e-12)
    }

    fn off_state_leakage(gmin: f64, leak: Option<f64>, tol: f64) -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let p = b.node("p");
        let mut mos = Mos1::new(MosType::Nmos, d, GROUND, GROUND, GROUND);
        // Off channel, leakage comparable to an ulp of resistor conductance.
        mos.isat = 0.;
        mos.gmin = gmin;
        b.current(GROUND, p, Source::Dc(mos.gmin));
        b.resistor(p, d, 0.0001220703125);
        if let Some(r) = leak {
            b.resistor(d, GROUND, r);
        }
        let expected = gmin / (gmin + leak.map_or(0., f64::recip));
        b.mos1(mos);
        let c = b.build()?;
        let solve = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let x = c.dc_op(0., &c.initial(), &Backend::Auto)?;
            assert_eq!(c.dc_stats().portfolio_index, None);
            assert!(
                (x[d.0] - expected).abs() < tol && (x[p.0] - expected).abs() < tol,
                "{x:?}"
            );
            Ok([x[d.0].to_bits(), x[p.0].to_bits()])
        };
        assert_eq!(solve(1)?, solve(20)?);
        Ok(())
    }

    #[test]
    fn original_units_cannot_select_a_vanishing_scaled_pivot() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(0, 1, 8192.);
        a.add(1, 0, 1.);
        let lu = Dense::factor(&a, false)?;
        assert_eq!(lu.piv, [1, 0]);
        assert_eq!(lu.solve_into(&[8194., 1.], Vec::new()), [1., 1.]);
        Ok(())
    }

    #[test]
    fn bridge_replay_requires_an_accurate_original_order_solution() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.7);
        a.add(0, 1, 0.3 * 32768.);
        a.add(1, 0, 1.);
        let mut f = Factorization::with_pivoting(&a, &Backend::Auto, 1, false)?;
        let mut replay = f.bridge_replay(&a).unwrap();
        assert_eq!(replay.solve_checked(&a, &[1.7, 1.])?.0, [1., 0.]);
        // Original-order back substitution loses the prescribed voltage
        // to cancellation. The guarded factor keeps the constraint intact.
        let b = [1., 0.];
        assert!(replay.solve_checked(&a, &b).is_err());
        let (x, metrics) = replay.solve(&a, &b)?;
        assert!(metrics.sparse_fallback);
        assert_eq!(x[0], 0.);
        assert_eq!(f.solve(&a, &b)?.0[0], 0.);
        Ok(())
    }

    #[test]
    fn condition_warning_retries_a_full_rank_matrix_above_the_pivot_cutoff() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(0, 1, 1.);
        a.add(1, 0, 1.);
        a.add(1, 1, 1. + 3. * f64::EPSILON);
        assert!(
            matches!(Dense::factor(&a, true), Err(e) if e.to_string().contains("ill-conditioned"))
        );
        let run = |workers| -> Result<_> {
            let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
            let (x, metrics) = f.solve(&a, &[0., 3. * f64::EPSILON])?;
            assert!(metrics.sparse_fallback);
            assert_eq!(x[0], -x[1]);
            assert!((x[1] - 1.).abs() <= 4. * f64::EPSILON);
            Ok(x[1].to_bits())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn dense_rejects_roundoff_pivot_on_dependent_rows() {
        let mut a = Matrix::new(2);
        for (i, [u, v]) in [[28., 21.], [36., 27.]].into_iter().enumerate() {
            a.add(i, 0, u);
            a.add(i, 1, v);
        }
        let err = solve(&a, &[0., 1.], &Backend::Auto).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
        assert!(Dense::factor(&a, false).is_err());
    }

    #[test]
    fn dense_keeps_weak_mos_drain_conductance() -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        let mut m = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
        m.lambda = 0.;
        m.gmin = 1e-15;
        b.mos1(m);
        b.voltage(g, GROUND, Source::Dc(1.));
        let c = b.build()?;
        let (a, _) = c.jacobians(0., &[1., 1., 0.])?;
        assert_eq!(a.get(d.0, d.0), 1e-15);
        assert!(a.get(d.0, g.0) > 1e-4);
        let expected = [0.75, 0., 1e-9];
        let rhs = a.product(&expected);
        for workers in [1, 20] {
            let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
            assert!(f.is_dense());
            let (x, _) = f.solve_checked(&a, &rhs)?;
            assert_eq!(x, expected);
            assert!(a.backward_error(&x, &rhs) <= f64::EPSILON);
        }
        Ok(())
    }

    #[test]
    fn dense_radix_two_rows_scale_each_rhs_before_pivoting() -> Result<()> {
        let tiny = f64::from_bits(1);
        let mut a = Matrix::new(3);
        a.add(0, 0, 1.25);
        a.add(0, 1, -1.);
        a.add(1, 0, 1.75 * 2_f64.powi(900));
        a.add(2, 2, 3. * tiny);
        let f = Dense::factor(&a, true)?;
        assert_eq!(f.row_divisors, [1., 2_f64.powi(900), 2. * tiny]);
        assert_eq!(f.piv[0], 1);
        assert_eq!(f.lu[0], 1.75);
        assert_eq!(f.lu[8], 1.5);
        for x in [[1., 2., 1.], [-2., 0.5, -1.]] {
            assert_eq!(f.solve_into(&a.product(&x), Vec::new()), x);
        }
        Ok(())
    }

    #[test]
    fn homogeneous_newton_correction_uses_live_terms_and_preserves_cancellation() -> Result<()> {
        // The frozen pattern includes an inactive coupling to a driven
        // terminal. The next numeric stamp turns it back on.
        let mut a = Matrix::new(3);
        for (i, j, v) in [(0, 0, 1.), (0, 2, -1.), (1, 1, 1.), (1, 2, -1.), (2, 2, 1.)] {
            a.add(i, j, v);
        }
        a.freeze();
        let rhs = [0., 0., 1.];
        let run = |workers| -> Result<_> {
            let mut f = SparseFactor::analyze(&a)?;
            f.set_workers(workers);
            let map = f.csr_to_csc().to_vec();
            let mut values = Csc::from(&a).values;
            values[map[1]] = 0.;
            let mut trial = [1e-29, 1., 1.];
            let value = |s: usize, _| values[map[s]];
            assert_eq!(a.residual_check(&trial, &rhs, None, value).eta, 1.);
            project_homogeneous(a.flat.as_ref().unwrap(), &map, &values, &rhs, &mut trial);
            assert_eq!(trial, [0., 1., 1.]);
            assert_eq!(a.residual_check(&trial, &rhs, None, value).eta, 0.);
            f.factor_csc(&values)?;
            let mut x = f.solve_csc(&a, &values, &rhs, workers)?;
            assert_eq!(x, trial);
            values[map[1]] = -1.;
            f.refactor_csc(&values)?;
            let next = f.solve_csc(&a, &values, &rhs, workers)?;
            assert_eq!(next, [1.; 3]);
            x.extend(next);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn symbolic_csc_reuse_checks_every_bit_and_forced_pivot() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 2.);
        a.add(1, 0, 1.);
        a.add(1, 1, 4.);
        a.freeze();
        let mut lu = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let f = lu.sparse_numeric().unwrap();
        let stamp = [2., 0., 4.];
        assert!(!f.reuse_stage(&stamp, 0));
        f.factor_csc(&stamp)?;
        assert_eq!(f.solve_csc(&a, &stamp, &[2., 8.], 1)?, [1., 2.]);
        assert!(f.reuse_stage(&stamp, 0));
        assert_eq!(f.solve_csc(&a, &stamp, &[4., -4.], 20)?, [2., -1.]);
        assert!(!f.reuse_stage(&stamp, 4));
        assert!(!f.reuse_stage(&[2., -0., 4.], 1));
        assert!(!f.reuse_stage(&[2., 0., 4_f64.next_up()], 0));
        assert!(f.factor_csc(&[0., 0., 4.]).is_err());
        assert!(!f.reuse_stage(&stamp, 0));
        Ok(())
    }

    #[test]
    fn subnormal_newton_rhs_uses_current_csc_values() -> Result<()> {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(1, 0, 2.);
        a.add(1, 1, 1.);
        a.freeze();
        let mut f = SparseFactor::analyze(&a)?;
        let csc = [1., 2., 37.];
        let rhs = [0., 1e-316];
        f.factor_csc(&csc)?;
        let correction = f.solve_csc(&a, &csc, &rhs, 20)?;
        assert_eq!(correction, [0., rhs[1] / 37.]);
        assert!(fresh_solve(&a, &rhs, |_, _| 0.).is_err());
        Ok(())
    }

    #[test]
    fn residual_retains_product_and_sum_roundoff() {
        let delta = 2_f64.powi(-27);
        let mut a = Matrix::new(3);
        a.add(0, 0, 1. + delta);
        a.add(1, 0, 1.);
        a.add(1, 1, 1e16);
        a.add(1, 2, -1e16);
        let mut residual = [0.; 3];
        a.residual_check(
            &[1. - delta, 1., 1.],
            &[1., 1., 0.],
            Some(&mut residual),
            |_, v| v,
        );
        assert_eq!(residual, [delta * delta, delta, 0.]);
    }

    #[test]
    fn refine_only_when_the_unscaled_backward_error_requires_it() {
        // Wilkinson growth in the last U column spoils the first dense solve.
        let n = 31;
        let mut a = Matrix::new(n);
        for i in 0..n {
            for j in 0..i {
                a.add(i, j, -0.99);
            }
            if i < n - 1 {
                a.add(i, i, 1.);
            }
            a.add(i, n - 1, 1.);
        }
        let b: Vec<_> = (0..n).map(|i| (i + 1) as f64 / 7.).collect();
        let mut f = Factorization::new(&a, &Backend::Auto).unwrap();
        let initial = f.apply(&a, &b).unwrap();
        assert!(a.backward_error(&initial, &b) > REFINEMENT_GATE);
        let (refined, _) = f.solve_checked(&a, &b).unwrap();
        assert!(a.backward_error(&refined, &b) <= REFINEMENT_GATE);

        let exact: Vec<_> = (0..n).map(|i| a.get(i, n - 1)).collect();
        let initial = f.apply(&a, &exact).unwrap();
        assert!(a.backward_error(&initial, &exact) <= REFINEMENT_GATE);
        let (accepted, _) = f.solve_checked(&a, &exact).unwrap();
        assert!(accepted
            .iter()
            .zip(initial)
            .all(|(v, w)| v.to_bits() == w.to_bits()));
    }

    #[test]
    fn large_schur_interface_retains_independent_local_blocks() {
        let n = 128;
        let mut a = Matrix::new(n);
        for i in 0..n / 2 {
            a.add(i, i, 3.);
            a.add(i, i + n / 2, 0.5);
            a.add(i + n / 2, i, 1.);
            a.add(i + n / 2, i + n / 2, 4.);
        }
        for num_workers in [1, 20] {
            let (x, m) = solve(
                &a,
                &vec![1.; n],
                &Backend::Schur {
                    border: (n / 2..n).collect(),
                    num_workers,
                },
            )
            .unwrap();
            assert!(!m.sparse_fallback);
            assert!(a.backward_error(&x, &vec![1.; n]) < 1e-15);
        }
    }
    #[test]
    fn partition_currents_use_star_factors_and_satisfy_every_kcl_row() {
        let rail = 3;
        let mut a = Matrix::new(7);
        a.add(rail, rail, 4.);
        for (port, pads, sign) in [(1, [0, 5], 1.), (4, [2, 6], -1.)] {
            a.add(rail, port, sign);
            a.add(port, port, 1.);
            a.add(port, rail, -0.25);
            for i in pads {
                a.add(i, i, 2.);
                a.add(i, rail, -0.5);
                a.add(port, i, 0.125);
            }
        }
        let solution = [1., 2., -1., 4., 3., 2., 0.5];
        let rhs = a.product(&solution);
        for num_workers in [1, 2, 4] {
            let backend = Backend::Schur {
                border: vec![rail],
                num_workers,
            };
            let mut f = Factorization::new(&a, &backend).unwrap();
            assert!(matches!(&f.factors, Factors::Star(star) if star.aggregates.len()==2));
            assert_eq!(f.solve(&a, &rhs).unwrap().0, solution);
        }
    }

    #[test]
    fn packed_capacitance_copies_support_device_and_contact_stamps() {
        let mut cap = Matrix::new(3);
        cap.add(0, 0, 2.);
        cap.add(0, 2, -1.);
        cap.add(2, 2, 1.);
        cap.freeze();

        let mut jac = cap.clone();
        jac.add(0, 0, 0.25);
        assert!(jac.flat.is_some());
        jac.add(0, 1, -0.25);
        assert_eq!(jac.row(0), &[(0, 2.25), (1, -0.25), (2, -1.)]);
        assert!(jac.row(1).is_empty());
        assert_eq!(jac.row(2), &[(2, 1.)]);

        let mut merged = cap.clone();
        merged.replace_row(2, vec![]);
        merged.add_scaled(&cap, -1.);
        assert_eq!(merged.row(0), &[(0, 0.), (2, 0.)]);
        assert_eq!(merged.row(2), &[(2, -1.)]);
        assert_eq!(cap.row(0), &[(0, 2.), (2, -1.)]);
        assert_eq!(cap.row(2), &[(2, 1.)]);
    }

    #[test]
    fn chunked_product_preserves_row_order_and_empty_rows() -> Result<()> {
        let n = 8 * CHUNK_ROWS + 1;
        let mut a = Matrix::new(n);
        for j in 0..n {
            a.add(CHUNK_ROWS, j, [1e16, 1., -1e16][j % 3]);
        }
        a.add(n - 1, 0, -1.);
        let x = vec![1.; n];
        let reference = a.product(&x);
        let mut out = vec![f64::NAN; n];
        let check = |a: &Matrix, out: &mut [f64]| -> Result<()> {
            for workers in [1, 3, 7, 13, 20] {
                a.product_into(&x, out, workers)?;
                assert!(reference
                    .iter()
                    .zip(&*out)
                    .all(|(a, b)| a.to_bits() == b.to_bits()));
            }
            Ok(())
        };
        check(&a, &mut out)?;
        a.freeze();
        check(&a, &mut out)
    }

    #[test]
    fn workers_keep_their_partitions_and_threads_between_dispatches() {
        let run = |workers| {
            let mut ids = [None; 20];
            parallel(&mut ids, workers, 1, |_, id| {
                *id = Some(std::thread::current().id());
                Ok(())
            })
            .unwrap();
            ids
        };
        let all = run(20);
        for workers in [1, 4, 8, 20] {
            let ids = run(workers);
            assert_eq!(ids, run(workers));
            let mut distinct = ids.to_vec();
            distinct.dedup();
            assert_eq!(distinct, all[..workers]);
        }
        assert_eq!(
            all.into_iter()
                .collect::<std::collections::HashSet<_>>()
                .len(),
            20
        );
        let mut touched = [false; 20];
        assert!(parallel(&mut touched, 20, 1, |i, flag| {
            *flag = true;
            if i == 1 {
                return Err(error("worker failure"));
            }
            Ok(())
        })
        .is_err());
        assert!(touched.into_iter().all(|v| v));
        assert_eq!(all, run(20));
    }
}
