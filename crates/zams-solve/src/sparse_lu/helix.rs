//! Left-looking numeric LU on matched BTF diagonal blocks. For a fixed
//! pivot order a column reads exactly the earlier lower factors named by its
//! upper pattern. The level sets of this elimination DAG include independent
//! tree branches, even when the input has a single irreducible block.
use super::{
    check_offsets, inverse, ordering, CscPattern, GpLu, LuStats, RefactorStatus, SparseLuBackend,
    NONE,
};
use crate::{error, linear::parallel_batches, Result};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::compact::Compact;
use super::panel::{Column, Panel, WIDTH};

pub struct HelixLu {
    pattern: CscPattern,
    pub(super) perm: Vec<usize>,
    pub(super) row_perm: Vec<usize>,
    pub(super) row_scale: Vec<f64>,
    pub(super) col_scale: Vec<f64>,
    levels: Vec<Vec<Panel>>,
    position: Vec<(usize, usize)>,
    successors: Vec<Vec<usize>>,
    dirty: BinaryHeap<Reverse<usize>>,
    compact: Option<Box<Compact>>,
    solve_plan: super::solve_plan::SolvePlan,
    block_ends: Vec<usize>,
    pub(super) off_block: Vec<Vec<(usize, usize)>>,
    pub(super) input: Vec<f64>,
    scale: Vec<f64>,
    bad_input: std::sync::atomic::AtomicBool,
    ratios: Vec<f64>,
    pivoted: Option<(GpLu, Vec<usize>)>,
    col_order: Vec<usize>,
    scaled_input_changed: Vec<bool>,
    queued: Vec<bool>,
    off_count: usize,
    pub(super) workers: usize,
    valid: bool,
    fallback: bool,
    stats: LuStats,
    static_sizes: (usize, usize),
}

impl HelixLu {
    /// Analyze a representative numeric matrix in its original CSC order.
    pub fn analyze(a: &CscPattern, values: &[f64], workers: usize) -> Result<Self> {
        Self::analyze_pattern(a, Some(values), workers)
    }

    pub(crate) fn analyze_pattern(
        a: &CscPattern,
        values: Option<&[f64]>,
        workers: usize,
    ) -> Result<Self> {
        check_offsets(a.n, &a.col_ptr, a.row_idx.len())?;
        let n = a.n;
        if values.is_some_and(|v| v.len() != a.row_idx.len() || !v.iter().all(|x| x.is_finite())) {
            return Err(error("invalid HELIX-LU input values"));
        }
        let mut seen = vec![NONE; n];
        for j in 0..n {
            for &i in &a.row_idx[a.column(j)] {
                if i >= n || seen[i] == j {
                    return Err(error("invalid HELIX-LU row"));
                }
                seen[i] = j;
            }
        }
        let assignment = if let Some(m) = values.and_then(|v| ordering::weighted(a, v)) {
            m
        } else {
            let mut sorted = a.clone();
            for j in 0..n {
                sorted.row_idx[a.column(j)].sort_unstable();
            }
            ordering::Assignment {
                rows: super::matching(&sorted)?,
                row_scale: vec![1.; n],
                col_scale: vec![1.; n],
            }
        };
        let blocks = ordering::btf(a, &assignment.rows);
        let graph = ordering::graph(a, &assignment.rows);
        let mut local = vec![NONE; n];
        let mut perm = Vec::with_capacity(n);
        let mut block_ends = Vec::new();
        for mut block in blocks {
            if block.len() == 1 {
                perm.push(block[0]);
            } else {
                block.sort_unstable();
                for (i, &j) in block.iter().enumerate() {
                    local[j] = i;
                }
                let subgraph = block
                    .iter()
                    .map(|&j| {
                        graph[j]
                            .iter()
                            .map(|&v| local[v])
                            .filter(|&v| v != NONE)
                            .collect()
                    })
                    .collect();
                perm.extend(
                    ordering::quotient_amd(subgraph)
                        .into_iter()
                        .map(|i| block[i]),
                );
                for j in block {
                    local[j] = NONE;
                }
            }
            block_ends.push(perm.len());
        }
        let row_perm: Vec<_> = perm.iter().map(|&j| assignment.rows[j]).collect();
        let row_order = inverse(&row_perm);
        let mut position = vec![(0, 0); n];
        let mut levels: Vec<Vec<Panel>> = Vec::new();
        let mut off_block = vec![Vec::new(); n];
        let mut successors = vec![Vec::new(); n];
        let mut queue = BinaryHeap::new();
        let mut rows = Vec::new();
        let zero_slot = a.row_idx.len();
        let mut sources = vec![zero_slot; n];
        let mut products = Vec::new();
        let mut panels = 0usize;
        seen.fill(NONE);
        let mut sizes = (n, n);
        let mut first = 0;
        for &end in &block_ends {
            for k in first..end {
                rows.clear();
                for s in a.column(perm[k]) {
                    let i = row_order[a.row_idx[s]];
                    if i < first {
                        off_block[k].push((i, s));
                    } else {
                        debug_assert!(i < end);
                        rows.push(i);
                        sources[i] = s;
                        seen[i] = k;
                        if i < k {
                            queue.push(Reverse(i));
                        }
                    }
                }
                let mut level = 0;
                while let Some(Reverse(p)) = queue.pop() {
                    successors[p].push(k);
                    let (l, j) = position[p];
                    level = level.max(l + 1);
                    let pred = levels[l][j / WIDTH].column(j % WIDTH);
                    for &i in &pred.rows[pred.diagonal + 1..] {
                        if seen[i] != k {
                            rows.push(i);
                            sources[i] = zero_slot;
                            seen[i] = k;
                            if i < k {
                                queue.push(Reverse(i));
                            }
                        }
                    }
                }
                rows.sort_unstable();
                let diagonal = rows.binary_search(&k).unwrap();
                // Cache update offsets when they occupy O(column fill)
                // space. For long dense updates the numeric kernel merges
                // the two sorted patterns on demand.
                products.clear();
                let mut cache_offsets = true;
                for &u in &rows[..diagonal] {
                    let (l, p) = position[u];
                    let pred = levels[l][p / WIDTH].column(p % WIDTH);
                    let lower = &pred.rows[pred.diagonal + 1..];
                    if products.len() + lower.len() > 4 * rows.len() {
                        cache_offsets = false;
                        break;
                    }
                    products.extend(lower.iter().map(|i| rows.binary_search(i).unwrap()));
                }
                sizes.0 += rows.len() - diagonal - 1;
                sizes.1 += diagonal;
                if level == levels.len() {
                    levels.push(Vec::new());
                }
                let group = &mut levels[level];
                if group.last().is_none_or(|p| p.len() == WIDTH) {
                    group.push(Panel::default());
                    panels += 1;
                }
                position[k] = (
                    level,
                    (group.len() - 1) * WIDTH + group.last().unwrap().len(),
                );
                group.last_mut().unwrap().push(
                    &rows,
                    diagonal,
                    perm[k],
                    &sources,
                    cache_offsets.then_some(products.as_slice()),
                );
            }
            first = end;
        }
        let leaf = panels.max(1).next_power_of_two();
        for (i, p) in levels.iter_mut().flatten().enumerate() {
            p.tree_index = leaf + i;
        }
        let mut scale = Vec::with_capacity(a.row_idx.len());
        for j in 0..n {
            scale.extend(
                a.row_idx[a.column(j)]
                    .iter()
                    .map(|&i| assignment.row_scale[i] * assignment.col_scale[j]),
            );
        }
        let solve_plan = super::solve_plan::SolvePlan::new(&block_ends, &off_block, &perm, |k| {
            let (l, p) = position[k];
            levels[l][p / WIDTH].column(p % WIDTH)
        });
        let compact = Compact::new(&perm, a.row_idx.len(), |k| {
            let (l, p) = position[k];
            let panel = &levels[l][p / WIDTH];
            (panel.column(p % WIDTH), panel.sources(p % WIDTH))
        })
        .filter(|_| scale.iter().all(|v| v.is_normal()))
        .map(Box::new);
        Ok(Self {
            compact,
            scale,
            bad_input: Default::default(),
            ratios: vec![1.; 2 * leaf],
            pattern: a.clone(),
            col_order: inverse(&perm),
            scaled_input_changed: vec![false; n],
            queued: vec![false; n],
            off_count: off_block.iter().map(Vec::len).sum(),
            perm,
            row_perm,
            row_scale: assignment.row_scale,
            col_scale: assignment.col_scale,
            levels,
            position,
            successors,
            dirty: BinaryHeap::with_capacity(n),
            solve_plan,
            block_ends,
            off_block,
            input: vec![0.; a.row_idx.len() + 1],
            pivoted: None,
            workers: workers.max(1),
            valid: false,
            fallback: false,
            stats: LuStats::default(),
            static_sizes: sizes,
        })
    }

    // On many RC stamps the cached permutation still picks a column
    // maximum in every row. Then all initial assignment costs on the
    // match are zero and weighted() needs no augmenting path. Respect
    // its diagonal preference and defer ambiguous off-diagonal log ties.
    fn match_column_maxima(&mut self, values: &[f64]) -> bool {
        for (j, &k) in self.col_order.iter().enumerate() {
            let row = self.row_perm[k];
            let mut matched = 0.;
            let mut other = 0_f64;
            for s in self.pattern.column(j) {
                let x = values[s].abs();
                if self.pattern.row_idx[s] == row {
                    matched = x;
                } else {
                    other = other.max(x);
                }
            }
            if matched == 0. || matched < other {
                return false;
            }
            let log = matched.ln();
            if row != j && other.ln() >= log {
                return false;
            }
            let col = ordering::dual_scale(-log);
            self.col_scale[j] = col;
            // All row duals are zero. Fill contiguous CSC slots while
            // the column is hot, without another gather by row index.
            self.scale[self.pattern.column(j)].fill(col);
        }
        self.row_scale.fill(1.);
        true
    }

    // The elimination graph and solve plan depend on the matched rows,
    // not their weights. Recompute the same equilibration as fresh analysis
    // when G + kC changes. The caller must discard a mismatched plan and
    // run a numeric update before solving with the new scales.
    pub(crate) fn refresh_scales(&mut self, values: &[f64]) -> bool {
        if !values.iter().all(|v| v.is_finite()) {
            return false;
        }
        if !self.match_column_maxima(values) {
            let Some(m) = ordering::weighted(&self.pattern, values) else {
                return false;
            };
            if self
                .perm
                .iter()
                .zip(&self.row_perm)
                .any(|(&j, &i)| m.rows[j] != i)
            {
                return false;
            }
            self.row_scale = m.row_scale;
            self.col_scale = m.col_scale;
            for (j, &col) in self.col_scale.iter().enumerate() {
                for s in self.pattern.column(j) {
                    self.scale[s] = self.row_scale[self.pattern.row_idx[s]] * col;
                }
            }
        }
        self.compact.is_none() || self.scale.iter().all(|v| v.is_normal())
    }

    pub fn set_workers(&mut self, workers: usize) {
        self.workers = workers.max(1);
    }

    fn panel_workers(&self) -> usize {
        // On small sparse stamps a barrier per elimination level costs
        // more than the column updates. Keep the input chunk local, but
        // retain parallelism for substantial fill even at small dimension.
        let (l, u) = self.static_sizes;
        if self.perm.len() < 512 && l + u - self.perm.len() <= crate::linear::CHUNK_CSC {
            1
        } else {
            self.workers
        }
    }

    fn numeric(
        &mut self,
        value: impl Fn(usize) -> f64 + Sync,
        partial: bool,
        factor: bool,
        columns: Option<&[usize]>,
        stage_entry: bool,
    ) -> Result<()> {
        let _factor = factor.then(|| crate::profiling::Stage::Factor.enter());
        let partial = partial && self.valid && !self.fallback;
        self.valid = false;
        self.dirty.clear();
        let n = self.perm.len();
        let columns = columns.filter(|c| partial && c.len() < n / 4);
        let ptr = &self.pattern.col_ptr;
        let row = &self.pattern.row_idx;
        let rs = &self.row_scale;
        let cs = &self.col_scale;
        self.bad_input
            .store(false, std::sync::atomic::Ordering::Relaxed);
        let load = |j: usize, dst: &mut [f64]| {
            let mut changed = false;
            for (offset, slot) in dst.iter_mut().enumerate() {
                let s = ptr[j] + offset;
                let x = value(s);
                let scale = self.scale[s];
                let scaled = if scale.is_normal() {
                    x * scale
                } else {
                    x * rs[row[s]] * cs[j]
                };
                if !scaled.is_finite() || (scaled == 0. && x != 0.) {
                    self.bad_input
                        .store(true, std::sync::atomic::Ordering::Relaxed);
                }
                changed |= slot.to_bits() != scaled.to_bits();
                *slot = scaled;
            }
            changed
        };
        let mut sparse_update = columns.is_some();
        let mut ok = true;
        let mut updated = 0;
        let leaf = self.ratios.len() / 2;
        let mut dirty = if partial { 0 } else { u64::MAX };
        if self.compact.is_some() {
            // Compact plans require normal scales. Accumulate invalid input
            // locally, including loss of a nonzero entry to underflow.
            let mut bad = false;
            let mut refresh = |j: usize| {
                let mut changed = false;
                for s in ptr[j]..ptr[j + 1] {
                    let x = value(s);
                    let scaled = x * self.scale[s];
                    bad |= !scaled.is_finite() | ((scaled == 0.) & (x != 0.));
                    changed |= self.input[s].to_bits() != scaled.to_bits();
                    self.input[s] = scaled;
                }
                dirty |= u64::from(changed) << j;
            };
            if let Some(cols) = columns {
                for &j in cols {
                    refresh(j);
                }
            } else {
                for j in 0..n {
                    refresh(j);
                }
            }
            ok = !bad;
        } else if let Some(cols) = columns {
            for &j in cols {
                if load(j, &mut self.input[ptr[j]..ptr[j + 1]]) {
                    let k = self.col_order[j];
                    self.dirty.push(Reverse(k));
                    self.queued[k] = true;
                }
            }
        } else {
            let group = |first: usize, flags: &mut [bool], data: &mut [f64]| {
                let offset = ptr[first];
                for (t, f) in flags.iter_mut().enumerate() {
                    let j = first + t;
                    *f = load(j, &mut data[ptr[j] - offset..ptr[j + 1] - offset]);
                }
            };
            if self.workers > 1 && n >= 2048 {
                let mut rest = &mut self.input[..];
                let jobs =
                    self.scaled_input_changed
                        .chunks_mut(512)
                        .enumerate()
                        .map(|(id, flags)| {
                            let first = id * 512;
                            let (data, tail) = std::mem::take(&mut rest)
                                .split_at_mut(ptr[first + flags.len()] - ptr[first]);
                            rest = tail;
                            (first, flags, data)
                        });
                crate::linear::parallel_jobs(jobs, self.workers, |(j, flags, data)| {
                    group(j, flags, data);
                    Ok(())
                })?;
            } else {
                group(0, &mut self.scaled_input_changed, &mut self.input);
            }
            sparse_update = partial
                && self
                    .scaled_input_changed
                    .iter()
                    .filter(|&&d| d)
                    .take(n / 4)
                    .count()
                    < n / 4;
            if sparse_update {
                for (j, &changed) in self.scaled_input_changed.iter().enumerate() {
                    if changed {
                        let k = self.col_order[j];
                        self.dirty.push(Reverse(k));
                        self.queued[k] = true;
                    }
                }
            }
        }
        if let Some(plan) = &mut self.compact {
            (self.ratios[1], updated) = plan.numeric(&self.input, dirty);
            ok &= self.ratios[1] != 0.;
        } else if sparse_update {
            // Sparse update: visit only the changed columns and their reached
            // ancestors, in the same dependency order as the level schedule.
            while let Some(Reverse(k)) = self.dirty.pop() {
                self.queued[k] = false;
                let (l, p) = self.position[k];
                let (prev, cur) = self.levels.split_at_mut(l);
                let panel = &mut cur[0][p / WIDTH];
                panel.numeric(p % WIDTH, prev, &self.position, &self.input, true);
                panel.minimum();
                if panel.ratio == 0. {
                    ok = false;
                    break;
                }
                let mut at = panel.tree_index;
                self.ratios[at] = panel.ratio;
                while at > 1 {
                    at /= 2;
                    let m = self.ratios[2 * at].min(self.ratios[2 * at + 1]);
                    if self.ratios[at] == m {
                        break;
                    }
                    self.ratios[at] = m;
                }
                updated += 1;
                for &s in &self.successors[k] {
                    if !self.queued[s] {
                        self.queued[s] = true;
                        self.dirty.push(Reverse(s));
                    }
                }
            }
        } else {
            let workers = self.panel_workers();
            for l in 0..self.levels.len() {
                let (prev, cur) = self.levels.split_at_mut(l);
                parallel_batches(&mut cur[0], workers, |panel| {
                    panel.update(
                        prev,
                        &self.position,
                        &self.input,
                        partial,
                        &self.scaled_input_changed,
                    );
                    Ok(())
                })?;
                for panel in &cur[0] {
                    self.ratios[panel.tree_index] = panel.ratio;
                    ok &= panel.ratio != 0.;
                    updated += panel.updated as u64;
                }
                if !ok {
                    break;
                }
            }
        }
        if ok && !self.bad_input.load(std::sync::atomic::Ordering::Relaxed) {
            if self.compact.is_none() && !sparse_update {
                for i in (1..leaf).rev() {
                    self.ratios[i] = self.ratios[2 * i].min(self.ratios[2 * i + 1]);
                }
            }
            self.fallback = false;
            self.stats.nnz_off_block = self.off_count;
            (self.stats.nnz_l, self.stats.nnz_u) = self.static_sizes;
            self.stats.min_pivot_ratio = self.ratios[1];
            if factor {
                self.stats.factor_calls += 1;
            } else {
                self.stats.refactor_calls += 1;
                self.stats.updated_columns += updated;
            }
        } else {
            self.queued.fill(false);
            if self.pivoted.is_none() {
                let lu = GpLu::analyze(&self.pattern)?;
                let src = inverse(&lu.scatter);
                self.pivoted = Some((lu, src));
            }
            let (lu, src) = self.pivoted.as_mut().unwrap();
            let before = lu.stats;
            // Static panels have immutable pivots. Once they need a numerical
            // fallback, its first pivots must be independent of earlier stages.
            let repivot = factor || stage_entry || !self.fallback;
            // Within a stage, monitor pivot health without forcing the
            // fresh-factor tie break on every off-diagonal pivot.
            lu.update_stage(if repivot { 4 } else { 1 }, |s| value(src[s]))?;
            self.stats.nnz_off_block = 0;
            self.stats.factor_calls += lu.stats.factor_calls - before.factor_calls;
            self.stats.refactor_calls += lu.stats.refactor_calls - before.refactor_calls;
            self.stats.updated_columns += lu.stats.updated_columns - before.updated_columns;
            self.stats.repivots +=
                u64::from(!self.fallback || lu.stats.factor_calls > before.factor_calls);
            self.fallback = true;
            self.stats.nnz_l = lu.stats.nnz_l;
            self.stats.nnz_u = lu.stats.nnz_u;
            self.stats.min_pivot_ratio = lu.stats.min_pivot_ratio;
        }
        self.valid = true;
        Ok(())
    }

    pub fn factor(&mut self, values: &[f64]) -> Result<()> {
        self.check_len(values)?;
        self.numeric(|s| values[s], false, true, None, true)
    }
    fn check_len(&self, values: &[f64]) -> Result<()> {
        if self.pattern.row_idx.len() != values.len() {
            return Err(error("wrong CSC value count"));
        }
        Ok(())
    }
    pub fn refactor(&mut self, values: &[f64]) -> Result<RefactorStatus> {
        self.check_len(values)?;
        if !self.valid {
            return Err(error("refactor requires a successful factorization"));
        }
        self.numeric(|s| values[s], false, false, None, false)?;
        Ok(if self.fallback {
            RefactorStatus::Repivoted
        } else {
            RefactorStatus::Reused
        })
    }
    pub(crate) fn update(
        &mut self,
        iter: usize,
        columns: Option<&[usize]>,
        value: impl Fn(usize) -> f64 + Sync,
    ) -> Result<()> {
        let full = !self.valid || iter == 4;
        self.numeric(value, !full, full, columns, iter == 0)
    }

    pub fn solve(&self, rhs: &mut [f64], work: &mut [f64]) {
        assert!(self.valid);
        assert_eq!(rhs.len(), self.perm.len());
        assert_eq!(work.len(), rhs.len());
        if self.fallback {
            self.pivoted.as_ref().unwrap().0.solve(rhs, work);
            return;
        }
        if let Some(plan) = &self.compact {
            plan.solve(self, &self.block_ends, rhs, work);
        } else {
            self.solve_plan.dense(self, rhs, work);
        }
    }
    /// Solve Aᵀ x = b in the original coordinates using the current factors.
    pub fn solve_transpose(&self, rhs: &mut [f64], work: &mut [f64]) {
        assert!(self.valid);
        assert_eq!(rhs.len(), self.perm.len());
        assert_eq!(work.len(), rhs.len());
        if self.fallback {
            self.pivoted.as_ref().unwrap().0.solve_transpose(rhs, work);
            return;
        }
        // Transposing the upper BTF gives a lower block triangle. Earlier
        // blocks already contain their final solution when their rows occur
        // in a coupling column. Within each block solve Uᵀ then unit Lᵀ.
        let mut first = 0;
        for &end in &self.block_ends {
            for k in first..end {
                let j = self.perm[k];
                let mut v = rhs[j] * self.col_scale[j];
                for &(i, slot) in &self.off_block[k] {
                    v -= self.input[slot] * work[i];
                }
                let c = self.column(k);
                for (&i, &u) in c.rows[..c.diagonal].iter().zip(c.values) {
                    v -= u * work[i];
                }
                work[k] = v / c.values[c.diagonal];
            }
            for k in (first..end).rev() {
                let c = self.column(k);
                let lower = c.diagonal + 1;
                let mut v = work[k];
                for (&i, &l) in c.rows[lower..].iter().zip(&c.values[lower..]) {
                    v -= l * work[i];
                }
                work[k] = v;
            }
            first = end;
        }
        for (&i, &v) in self.row_perm.iter().zip(work.iter()) {
            rhs[i] = v * self.row_scale[i];
        }
    }

    /// Hager–Higham lower estimate of ‖A‖₁ ‖A⁻¹‖₁. Supply the original,
    /// unscaled CSC values used for the current factorization. The estimate
    /// is diagnostic only and never changes pivoting or solve decisions.
    pub fn estimate_kappa_1(&self, values: &[f64]) -> f64 {
        assert!(self.valid);
        assert_eq!(values.len(), self.pattern.row_idx.len());
        let n = self.perm.len();
        if n == 0 {
            return 0.;
        }
        let norm = self
            .pattern
            .col_ptr
            .windows(2)
            .map(|p| values[p[0]..p[1]].iter().map(|v| v.abs()).sum::<f64>())
            .fold(0., f64::max);
        let mut work = vec![0.; n];
        norm * super::inverse_norm_1(&mut vec![0.; n], |probe, transpose| {
            if transpose {
                self.solve_transpose(probe, &mut work);
            } else {
                self.solve(probe, &mut work);
            }
        })
    }
    pub(crate) fn rank_warning(&self, n: usize) -> bool {
        if self.fallback {
            return self.pivoted.as_ref().unwrap().0.rank_warning(n);
        }
        if let Some(plan) = &self.compact {
            return plan.rank_warning(n);
        }
        (0..self.perm.len()).any(|k| {
            let c = self.column(k);
            let p = c.values[c.diagonal].abs();
            c.values[..c.diagonal]
                .iter()
                .any(|u| p <= super::pivot_warning_threshold(n) * u.abs())
        })
    }
    pub(super) fn column(&self, k: usize) -> Column<'_> {
        if let Some(plan) = &self.compact {
            return plan.column(k);
        }
        let (l, p) = self.position[k];
        self.levels[l][p / WIDTH].column(p % WIDTH)
    }
    pub(crate) fn solve_activity(
        &self,
        rhs: &mut [f64],
        work: &mut [f64],
        reach: &mut super::Reach,
    ) {
        if !self.fallback && rhs.len() >= 256 && self.solve_plan.sparse_rhs(self, rhs) {
            self.solve_plan.sparse(self, rhs, work, reach);
        } else {
            self.solve(rhs, work);
        }
    }
    pub fn stats(&self) -> LuStats {
        self.stats
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn factors(lu: &HelixLu) -> Vec<u64> {
        lu.levels
            .iter()
            .flatten()
            .flat_map(|c| c.values.iter().map(|v| v.to_bits()))
            .collect()
    }

    #[test]
    fn refreshed_matching_agrees_with_fresh_scaling() -> Result<()> {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        // A diagonal tie, competing maxima, and an off-diagonal match.
        // The last pair has distinct magnitudes but equal rounded logs.
        let large = 2_f64.powi(80);
        let inputs = [
            [2., -2., -1., 3.],
            [8., -1., -4., 2.],
            [1., -2., -3., 1.],
            [large, -large.next_up(), -large, large],
        ];
        for initial in inputs {
            for values in inputs {
                let mut lu = HelixLu::analyze(&pattern, &initial, 1)?;
                let fresh = HelixLu::analyze(&pattern, &values, 1)?;
                let same = lu.row_perm == fresh.row_perm && lu.perm == fresh.perm;
                assert_eq!(lu.refresh_scales(&values), same);
                if same {
                    assert_eq!(lu.row_scale, fresh.row_scale);
                    assert_eq!(lu.col_scale, fresh.col_scale);
                    assert_eq!(lu.scale, fresh.scale);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn compact_refactors_and_solves_match_panels_bit_for_bit() {
        // Two irreducible blocks with cross-block couplings, fill, signed
        // zero RHS entries and a changing column at the mask boundary.
        for n in [8, 35, 64] {
            let mut pattern = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut a = Vec::new();
            for j in 0..n {
                let first = if j < n / 2 { 0 } else { n / 2 };
                let end = if j < n / 2 { n / 2 } else { n };
                for i in 0..end {
                    if i == j
                        || (i >= first && (i.abs_diff(j) == 1 || i.abs_diff(j) == 3))
                        || (i == j % 3 && first != 0)
                    {
                        pattern.row_idx.push(i);
                        a.push(if i == j {
                            7. + (i % 5) as f64
                        } else {
                            -0.013 * (i + j + 1) as f64
                        });
                    }
                }
                pattern.col_ptr.push(a.len());
            }
            let mut compact = HelixLu::analyze(&pattern, &a, 1).unwrap();
            let mut panels = HelixLu::analyze(&pattern, &a, 20).unwrap();
            assert!(compact.compact.is_some());
            panels.compact = None;
            for step in 0..12 {
                let j = if step == 2 { n - 1 } else { 7 * step % n };
                let s = if step % 3 == 0 {
                    pattern.col_ptr[j]
                } else {
                    pattern
                        .column(j)
                        .find(|&s| pattern.row_idx[s] == j)
                        .unwrap()
                };
                a[s] += 0.003;
                let cols = [j];
                let subset = (step % 2 == 0).then_some(cols.as_slice());
                for f in [&mut compact, &mut panels] {
                    f.update(step % 5, subset, |s| a[s]).unwrap();
                    assert!(!f.fallback);
                }
                let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
                for k in 0..n {
                    assert_eq!(
                        bits(compact.column(k).values),
                        bits(panels.column(k).values)
                    );
                }
                assert_eq!(
                    compact.stats().min_pivot_ratio,
                    panels.stats().min_pivot_ratio
                );
                assert_eq!(compact.rank_warning(n), panels.rank_warning(n));
                for transpose in [false, true] {
                    let solve = |f: &HelixLu| {
                        let mut rhs: Vec<_> = (0..n)
                            .map(|i| if i % 5 == 0 { -0. } else { (i + step) as f64 })
                            .collect();
                        let mut work = vec![0.; n];
                        if transpose {
                            f.solve_transpose(&mut rhs, &mut work);
                        } else {
                            f.solve(&mut rhs, &mut work);
                        }
                        bits(&rhs)
                    };
                    assert_eq!(solve(&compact), solve(&panels));
                }
            }
        }
    }

    #[test]
    fn each_stage_starts_numerical_fallback_with_fresh_pivots() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let mut lu = HelixLu::analyze(&pattern, &[1., 0., 0., 1.], 1).unwrap();
        let swapped = [0., 2., 3., 0.];
        lu.factor(&swapped).unwrap();
        assert!(lu.fallback);
        let before = lu.stats.factor_calls;
        lu.update(1, None, |s| swapped[s]).unwrap();
        assert_eq!(lu.stats.factor_calls, before);
        lu.update(0, None, |s| swapped[s]).unwrap();
        assert_eq!(lu.stats.factor_calls, before + 1);
        let mut rhs = [6., 2.];
        lu.solve(&mut rhs, &mut [0.; 2]);
        assert_eq!(rhs, [1., 2.]);
    }

    #[test]
    fn sparse_rhs_reaches_only_coupled_blocks_and_rejects_nonfinite_coupling() {
        let n = 512;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut values = Vec::new();
        for j in 0..n {
            if j == 1 {
                a.row_idx.push(0);
                values.push(-0.5);
            }
            a.row_idx.push(j);
            values.push(2.);
            a.col_ptr.push(values.len());
        }
        let mut lu = HelixLu::analyze(&a, &values, 20).unwrap();
        lu.factor(&values).unwrap();
        let mut rhs = vec![0.; n];
        rhs[1] = 8.;
        assert!(lu.solve_plan.sparse_rhs(&lu, &rhs));
        let mut reach = super::super::Reach::new(n);
        lu.solve_activity(&mut rhs, &mut vec![0.; n], &mut reach);
        assert_eq!(&rhs[..2], &[1., 4.]);
        assert!(rhs[2..].iter().all(|&v| v == 0.));
        values[1] = f64::NAN;
        assert!(lu.refactor(&values).is_err());
        values[1] = -0.5;
        lu.factor(&values).unwrap();
    }

    #[test]
    fn small_panel_refactor_keeps_the_worker_budget_and_solution_bits() {
        // Independent two-node loads span several panels above the
        // compact mask limit. A full refactor updates both levels.
        let n = 384;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|j| 2 * j).collect(),
            row_idx: (0..n).flat_map(|j| [j & !1, j | 1]).collect(),
        };
        let values = [2., -0.5, -0.5, 1.].repeat(n / 2);
        let run = |workers| {
            let mut lu = HelixLu::analyze(&pattern, &values, workers).unwrap();
            assert!(lu.levels[0].len() > 1);
            assert_eq!(lu.panel_workers(), 1);
            assert_eq!(lu.workers, workers);
            lu.factor(&values).unwrap();
            let next = [3., -1., -1., 2.].repeat(n / 2);
            lu.refactor(&next).unwrap();
            let mut x = [1., 3.].repeat(n / 2);
            lu.solve(&mut x, &mut vec![0.; n]);
            assert_eq!(x, [1., 2.].repeat(n / 2));
            factors(&lu)
        };
        assert_eq!(run(1), run(20));
    }

    #[test]
    fn parallel_levels_partial_reach_and_btf_rhs_agree_bit_for_bit() {
        // Independent leaves inside an irreducible arrowhead block and a
        // second diagonal block with a one-way coupling.
        let n = 1024;
        let hub = n - 2;
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut v = Vec::new();
        for j in 0..n {
            let rows: Vec<_> = if j < hub {
                vec![j, hub]
            } else if j == hub {
                (0..=hub).collect()
            } else {
                vec![hub, j]
            };
            for i in rows {
                a.row_idx.push(i);
                v.push(if i == j {
                    1024.
                } else {
                    0.125 + 0.01 * (i % 7) as f64
                });
            }
            a.col_ptr.push(v.len());
        }
        let mut serial = HelixLu::analyze(&a, &v, 1).unwrap();
        let mut parallel = HelixLu::analyze(&a, &v, 20).unwrap();
        assert_eq!(parallel.panel_workers(), 20);
        assert!(parallel.levels[0].len() * WIDTH >= 320);
        for step in 0..3 {
            if step == 0 {
                serial.factor(&v).unwrap();
                parallel.factor(&v).unwrap();
            } else {
                let j = step * 19;
                v[a.col_ptr[j] + 1] *= 1.125;
                serial.factor(&v).unwrap();
                parallel.update(step, Some(&[j]), |s| v[s]).unwrap();
                assert!(parallel.stats.updated_columns <= 2 * step as u64);
            }
            assert_eq!(factors(&serial), factors(&parallel));
            for sparse in [false, true] {
                let b: Vec<_> = (0..n)
                    .map(|i| if !sparse || i == n - 1 { 0.75 } else { 0. })
                    .collect();
                let mut x = b.clone();
                let mut y = b.clone();
                serial.solve(&mut x, &mut vec![0.; n]);
                parallel.solve_activity(&mut y, &mut vec![0.; n], &mut super::super::Reach::new(n));
                assert!(x.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()));
                let mut ax = vec![0.; n];
                for (j, &xj) in x.iter().enumerate() {
                    for s in a.column(j) {
                        ax[a.row_idx[s]] += v[s] * xj;
                    }
                }
                assert!(ax.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-13));
            }
        }
    }
}
