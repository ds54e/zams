//! Pattern-only partitioning. Workers own whole blocks and never choose
//! cuts or sum order. General interiors use matched BTF ordering.
use super::{Backend, Factorization, Factors, Matrix, Metrics};

use crate::policy::PARTITION_MIN_N as MIN_N;
const BLOCK: usize = 2048;
const MAX_BORDER: usize = 1024;

pub(crate) fn partition_candidate(plan: &Backend, a: &Matrix) -> bool {
    matches!(plan, Backend::Auto) && a.dim() >= MIN_N
}

impl Factorization {
    pub(super) fn partitioned(a: &Matrix, workers: usize, m: &mut Metrics) -> Option<Factors> {
        let n = a.dim();
        if m.structural_nnz > 32 * n {
            return None;
        }
        // Pack the undirected graph in one allocation. Count both directions
        // including declared zeros, then fill backwards from each row end.
        let mut offsets = vec![0usize; n + 1];
        for (i, row) in a.rows().enumerate() {
            for &(j, v) in row {
                if !v.is_finite() {
                    return None;
                }
                if i != j {
                    offsets[i] += 1;
                    offsets[j] += 1;
                }
            }
        }
        for i in 1..=n {
            offsets[i] += offsets[i - 1];
        }
        let mut edges = vec![0; offsets[n]];
        for (i, row) in a.rows().enumerate() {
            for &(j, _) in row {
                if i != j {
                    offsets[i] -= 1;
                    offsets[j] -= 1;
                    edges[offsets[i]] = j;
                    edges[offsets[j]] = i;
                }
            }
        }
        // Node IDs break ties. Only the degree test needs distinct neighbors,
        // since BFS marks each node on insertion.
        let mut hubs = Vec::new();
        for i in 0..n {
            let row = &mut edges[offsets[i]..offsets[i + 1]];
            row.sort_unstable();
            if row.len() >= 64 && row.chunk_by(|a, b| a == b).nth(63).is_some() {
                hubs.push(i);
            }
        }
        let neighbors = |i: usize| &edges[offsets[i]..offsets[i + 1]];
        if hubs.len() > MAX_BORDER {
            return None;
        }
        let mut seen = vec![false; n];
        for &i in &hubs {
            seen[i] = true;
        }
        // A voltage source to a supply rail can leave its branch-current
        // unknown isolated, with a structurally declared zero diagonal.
        // Keep small sets of such terminals with the rails. A large star
        // of ordinary leaves must stay in the interior.
        if !hubs.is_empty() {
            let room = MAX_BORDER - hubs.len();
            let terminals: Vec<_> = (0..n)
                .filter(|&i| {
                    !seen[i] && !neighbors(i).is_empty() && neighbors(i).iter().all(|&j| seen[j])
                })
                .take(room + 1)
                .collect();
            if terminals.len() <= room {
                for i in terminals {
                    seen[i] = true;
                    hubs.push(i);
                }
            }
        }
        // Record complete BFS levels. Removing one level separates all
        // earlier levels from all later ones, even on a directed mesh.
        let mut order = Vec::with_capacity(n);
        let mut levels = Vec::new();
        for i in 0..n {
            if seen[i] {
                continue;
            }
            seen[i] = true;
            let mut start = order.len();
            order.push(i);
            while start < order.len() {
                let end = order.len();
                for pos in start..end {
                    for &j in neighbors(order[pos]) {
                        if !seen[j] {
                            seen[j] = true;
                            order.push(j);
                        }
                    }
                }
                levels.push((start..end, end == order.len()));
                start = end;
            }
        }
        drop(edges);
        drop(offsets);
        // Widen the blocks for meshes with broad wavefronts. Never store
        // an unbounded square interface or select a size from worker count.
        let mut target = BLOCK;
        loop {
            let mut groups = Vec::new();
            let mut first = 0;
            let mut border = hubs.clone();
            for (range, last) in &levels {
                if range.start - first >= target && !last {
                    groups.push(first..range.start);
                    first = range.end;
                    border.extend_from_slice(&order[range.clone()]);
                    if border.len() > MAX_BORDER {
                        break;
                    }
                    continue;
                }
                if *last && range.end - first >= target {
                    groups.push(first..range.end);
                    first = range.end;
                }
            }
            if border.len() > MAX_BORDER {
                target *= 2;
                if target >= n {
                    return None;
                }
                continue;
            }
            if first < order.len() {
                groups.push(first..order.len());
            }
            if groups.len() < 2 {
                return None;
            }
            // Materialize each interior only after the separator fits.
            let groups = groups.into_iter().map(|r| order[r].to_vec()).collect();
            drop(levels);
            drop(order);
            let mut boundary = vec![None; n];
            for (k, &i) in border.iter().enumerate() {
                boundary[i] = Some(k);
            }
            let mut trial = Metrics {
                structural_nnz: m.structural_nnz,
                gamma_dim: border.len(),
                rail_row_nnz: border.first().map_or(0, |&i| a.row(i).len()),
                ..Default::default()
            };
            let factors =
                Self::factor_blocks(a, &border, &boundary, groups, workers, &mut trial, true)
                    .ok()?;
            *m = trial;
            return Some(factors);
        }
    }
}

// Reserve the complete dense interface (including possible pivot fill),
// responses, partition maps and original stamp before splitting the remaining
// byte budget deterministically among the interior jobs.
pub(super) fn interior_bytes(a: &Matrix, border: usize, responses: usize) -> u64 {
    let interface = (border as u64).saturating_mul(border as u64);
    (4_u64 << 30)
        .saturating_sub(interface.saturating_mul(320))
        .saturating_sub((responses as u64).saturating_mul(8))
        .saturating_sub((a.dim() as u64).saturating_mul(128))
        .saturating_sub((a.nnz() as u64).saturating_mul(64))
}

// A tridiagonal interior (possibly several disjoint strips) needs no
// symbolic fill. Use natural order only when strict column dominance
// certifies both pivoting and the Schur condition bound on this stamp.
pub(super) struct Chain {
    rows: Vec<[f64; 3]>,
    pub(super) nnz: usize,
}

impl Chain {
    pub(super) fn factor(a: &Matrix, n: usize) -> Option<Self> {
        let mut rows = vec![[0.; 3]; a.dim()];
        let mut nnz = 0;
        for (i, row) in a.rows().enumerate() {
            nnz += row.len();
            for &(j, v) in row {
                if i.abs_diff(j) > 1 {
                    return None;
                }
                rows[i][j + 1 - i] = v;
            }
        }
        let mut chain = Self { rows, nnz };
        chain.eliminate(n).then_some(chain)
    }

    fn eliminate(&mut self, n: usize) -> bool {
        let mut margin = f64::INFINITY;
        let mut norm = 0_f64;
        let mut upper = 0_f64;
        let mut inv = 0.;
        for i in 0..self.rows.len() {
            let [lower, d, u] = self.rows[i];
            let next = self.rows.get(i + 1).map_or(0., |r| r[0]);
            let off = upper.abs() + next.abs();
            margin = margin.min(d.abs() - off);
            norm = norm.max(d.abs() + off);
            let l = lower * inv;
            inv = 1. / (d - l * upper);
            if !inv.is_normal() || !l.is_finite() || !u.is_finite() {
                return false;
            }
            self.rows[i] = [l, inv, u];
            upper = u;
        }
        // Varah's bound applied to the transpose.
        margin > super::schur_warning_threshold(n) * norm
    }

    pub(super) fn solve(&self, x: &mut [f64], transpose: bool) {
        let mut prev = 0.;
        if transpose {
            let mut upper = 0_f64;
            for (v, &[_, inv, u]) in x.iter_mut().zip(&self.rows) {
                *v = (*v - upper * prev) * inv;
                prev = *v;
                upper = u;
            }
            let mut lower = 0.;
            for (v, &[l, _, _]) in x.iter_mut().zip(&self.rows).rev() {
                *v -= lower * prev;
                prev = *v;
                lower = l;
            }
        } else {
            for (v, &[l, _, _]) in x.iter_mut().zip(&self.rows) {
                *v -= l * prev;
                prev = *v;
            }
            prev = 0.;
            for (v, &[_, inv, u]) in x.iter_mut().zip(&self.rows).rev() {
                *v = (*v - u * prev) * inv;
                prev = *v;
            }
        }
    }
}

// Slot maps refer only to a frozen workspace pattern. They include declared
// zero coefficients on both sides of the border. No numerical graph cuts.
#[derive(Default)]
pub(super) struct Reload {
    interior: Vec<usize>,
    contiguous: Option<std::ops::Range<usize>>,
    stamp: Vec<u64>,
    strong: bool,
    pub(super) input: Vec<(usize, usize, usize)>,
    pub(super) coupling: Vec<usize>,
}

impl Reload {
    pub(super) fn bind(&mut self, a: &Matrix, ids: &[usize], local: &Matrix, lu: &super::Lu) {
        let first = ids[0];
        if ids.iter().copied().eq(first..first + ids.len()) {
            self.contiguous =
                Some(a.row_slots(first).start..a.row_slots(first + ids.len() - 1).end);
        }
        match lu {
            super::Lu::Sparse(f) => {
                self.interior.resize(local.nnz(), 0);
                for (i, row) in local.rows().enumerate() {
                    for &(j, _) in row {
                        let dst = f.map.plan.csr_to_csc[local.slot(i, j)];
                        self.interior[dst] = a.slot(ids[i], ids[j]);
                    }
                }
            }
            super::Lu::Chain(_) => {
                self.interior.resize(ids.len() * 3, usize::MAX);
                for (i, row) in local.rows().enumerate() {
                    for &(j, _) in row {
                        self.interior[3 * i + j + 1 - i] = a.slot(ids[i], ids[j]);
                    }
                }
            }
            _ => {}
        }
    }
}

// A weak component must have a weak shunt at its largest diagonal.
// If any row is inconclusive, retain the full component walk.
fn strong_row(flat: &super::FlatRows, i: usize) -> bool {
    let mut d = 0.;
    let mut branches = 0.;
    for &(j, v) in &flat.entries[flat.offsets[i]..flat.offsets[i + 1]] {
        if i == j {
            d = v;
        } else {
            branches -= v;
        }
    }
    d <= 0. || (d - branches).abs() > super::weak_shunt_limit(d)
}

impl super::Block {
    fn reload(&mut self, flat: &super::FlatRows, iter: usize) -> crate::Result<()> {
        let n = flat.offsets.len() - 1;
        for ((_, _, v), &s) in self.coupling.iter_mut().zip(&self.reload.coupling) {
            *v = flat.entries[s].1;
        }
        // Consecutive strips often have identical tangents on the next
        // correction. Compare the entire interior row range, including B.
        // C and E are refreshed independently even on an exact hit.
        if let Some(range) = &self.reload.contiguous {
            let entries = &flat.entries[range.clone()];
            let stamp = &mut self.reload.stamp;
            if (iter != 0 || matches!(self.lu, super::Lu::Chain(_)))
                && iter != crate::sparse_lu::REPIVOT_ITER
                && !stamp.is_empty()
                && entries
                    .iter()
                    .zip(stamp.iter())
                    .all(|(&(_, v), &old)| v.to_bits() == old)
            {
                return Ok(());
            }
            stamp.clear();
            stamp.extend(entries.iter().map(|&(_, v)| v.to_bits()));
        }
        self.reload.strong = self.ids.iter().all(|&i| strong_row(flat, i));
        let slots = &self.reload.interior;
        match &mut self.lu {
            super::Lu::Sparse(f) => {
                for (v, &s) in f.values.iter_mut().zip(slots) {
                    *v = flat.entries[s].1;
                }
                f.backend.update(iter, None, |s| f.values[s])?;
            }
            super::Lu::Chain(chain) => {
                for (row, src) in chain.rows.iter_mut().zip(slots.as_chunks::<3>().0) {
                    for (v, &s) in row.iter_mut().zip(src) {
                        *v = flat.entries.get(s).map_or(0., |e| e.1);
                    }
                }
                if !chain.eliminate(n) {
                    return Err(crate::error("lost chain pivot bound"));
                }
            }
            _ => return Err(crate::error("unmapped interior")),
        }
        self.rank_warning = self.lu.schur_warning(n);
        for w in self.response.values_mut() {
            w.fill(0.);
        }
        for &(k, i, s) in &self.reload.input {
            self.response.get_mut(&k).unwrap()[i] = flat.entries[s].1;
        }
        for w in self.response.values_mut() {
            self.lu.solve_in_place(w);
        }
        Ok(())
    }
}

pub(super) struct Plan {
    pub(super) offsets: std::sync::Arc<[usize]>,
    pub(super) interface: Vec<(usize, usize, usize)>,
}

impl Factorization {
    pub(crate) fn cacheable_auto(&self) -> bool {
        matches!(&self.factors, Factors::Bordered(f) if f.plan.is_some())
            || matches!(self.factors, Factors::Direct(super::Lu::Sparse(_)))
    }

    // Consume on failure so no partially refreshed block can be solved.
    pub(crate) fn refactor_auto(mut self, a: &Matrix, iter: usize, workers: usize) -> Option<Self> {
        self.workers = workers;
        // A large mesh can decline the separator budget. Reuse its ordinary
        // LU too, validating all coordinates and renewing numeric matching.
        if let Factors::Direct(super::Lu::Sparse(f)) = &mut self.factors {
            f.set_workers(workers);
            f.load(a).ok()?;
            if !f.backend.update_linear(&f.values, None).ok()? {
                return None;
            }
            self.metrics.off_block_nnz = f.stats().nnz_off_block;
            self.metrics.factor_nnz =
                f.stats().nnz_l + f.stats().nnz_u + self.metrics.off_block_nnz - a.dim();
            return Some(self);
        }
        let Factors::Bordered(mut f) = self.factors else {
            return None;
        };
        let plan = f.plan.as_ref()?;
        let flat = a.flat.as_ref()?;
        if !std::sync::Arc::ptr_eq(&plan.offsets, &flat.offsets) {
            return None;
        }
        self.metrics.worker_wait = super::parallel(&mut f.blocks, workers, 1, |_, block| {
            block.reload(flat, iter)
        })
        .ok()?;
        self.metrics.factor_nnz = 0;
        let mut interface = Matrix::new(f.border.len());
        let mut rows = vec![0.; f.border.len()];
        let mut cols = rows.clone();
        for &(k, j, s) in &plan.interface {
            let v = flat.entries[s].1;
            interface.add(k, j, v);
            rows[k] += v.abs();
            cols[j] += v.abs();
        }
        (f.interface, f.rank_warning) = Self::form_interface(
            a,
            &f.blocks,
            interface,
            rows,
            cols,
            &mut self.metrics,
            Some(f.interface),
        )
        .ok()?;
        f.weak_reference = (f.blocks.iter().all(|b| b.reload.strong)
            && f.border.iter().all(|&i| strong_row(flat, i)))
        .then_some(false);
        self.factors = Factors::Bordered(f);
        Some(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        linear::{Lu, SparseFactor},
        Result,
    };

    #[test]
    fn size_gate_and_fill_limit_are_independent_of_cached_ordering() -> Result<()> {
        assert!(!partition_candidate(
            &Backend::Auto,
            &Matrix::new(MIN_N - 1)
        ));
        assert!(partition_candidate(&Backend::Auto, &Matrix::new(MIN_N)));
        assert!(!partition_candidate(&Backend::Sparse, &Matrix::new(MIN_N)));
        let mut a = Matrix::new(40);
        for i in 0..40 {
            a.add(i, i, 2.);
            a.add(i, (i + 1) % 40, 0.5);
        }
        assert!(SparseFactor::analyze_limited(&a, 1, 40).is_err());
        let _warm = SparseFactor::analyze(&a)?;
        assert!(SparseFactor::analyze_limited(&a, 1, 40).is_err());
        assert!(SparseFactor::analyze_limited(&a, 4, 40).is_err());
        Ok(())
    }

    #[test]
    fn storage_estimate_charges_pattern_and_fill_separately() {
        use crate::sparse_lu::storage_slots;
        let n = 250_000;
        let slots = storage_slots(16 << 30, n, 5 * n);
        assert!(slots > 96 * n);
        assert!(slots > storage_slots(16 << 30, n, 6 * n));
        assert!(storage_slots(4 << 30, n, 5 * n) > 72 * n);
        assert_eq!(storage_slots(1, n, 5 * n), 0);
        assert_eq!(storage_slots(16 << 30, usize::MAX, usize::MAX), 0);
    }

    #[test]
    fn reload_includes_zero_crossings_and_both_asymmetric_couplings() -> Result<()> {
        let n = 81;
        let mut a = Matrix::new(n);
        a.add(0, 0, 8.);
        for start in [1, 41] {
            for i in start..start + 40 {
                a.add(i, i, 4.);
                a.add(i, start + (i - start + 3) % 40, -0.5);
            }
            a.add(start, 0, -0.25);
            a.add(0, start, 0.125);
            a.add(start, start + 2, 1.);
            a.add(start, start + 2, -1.);
        }
        a.freeze();
        let mut boundary = vec![None; n];
        boundary[0] = Some(0);
        let mut metrics = Metrics::default();
        let factors = Factorization::factor_blocks(
            &a,
            &[0],
            &boundary,
            vec![(1..41).collect(), (41..81).collect()],
            1,
            &mut metrics,
            true,
        )?;
        let mut f = Factorization {
            factors,
            metrics,
            workers: 1,
        };
        for (iter, change) in [1., 0., -1.].into_iter().enumerate() {
            a.add(1, 3, change);
            a.add(1, 0, change * 0.25);
            a.add(0, 1, -0.25);
            a.add(0, 0, 0.25);
            f = f.refactor_auto(&a, iter, 8).expect("reuse frozen plan");
            let x: Vec<_> = (0..n).map(|i| i as f64 / 8.).collect();
            let b = a.product(&x);
            let (y, m) = f.solve(&a, &b)?;
            assert!(!m.sparse_fallback);
            assert!(x.iter().zip(y).all(|(&x, y)| (x - y).abs() < 1e-12));
        }
        a.add(1, 41, 0.5);
        a.freeze();
        assert!(f.refactor_auto(&a, 0, 1).is_none());
        Ok(())
    }

    #[test]
    fn excessive_structural_response_declines_before_allocating_columns() -> Result<()> {
        // 512 rail columns touch each group, even after exact cancellation.
        // Over 50 million response slots for fewer than 160k matrix slots.
        let mut a = Matrix::new(MIN_N);
        for i in 0..MIN_N {
            a.add(i, i, 1.);
        }
        for i in 512..MIN_N {
            if i % 1024 < 512 {
                a.add(i, i % 512, 1.);
                a.add(i, i % 512, -1.);
            }
        }
        let mut m = Metrics {
            structural_nnz: a.nnz(),
            ..Default::default()
        };
        assert!(Factorization::partitioned(&a, 8, &mut m).is_none());
        assert_eq!(m.factor_nnz, 0);
        let mut f = Factorization::with_workers(&a, &Backend::Auto, 8)?;
        assert!(matches!(f.factors, Factors::Direct(Lu::Sparse(_))));
        let b = vec![1.; MIN_N];
        assert_eq!(f.solve(&a, &b)?.0, b);
        Ok(())
    }
}
