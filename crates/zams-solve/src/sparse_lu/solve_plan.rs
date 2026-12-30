//! Topological schedules for the triangular solves on BTF diagonal blocks.
use super::helix::HelixLu;
use super::panel::{Column, ColumnPattern, SolveRow};
use crate::linear::{parallel, parallel_chunks, parallel_jobs, workers_for};

// Budget branch and block solves in rows, and cheaper coupling sums in
// terms. The 512-row batches and 256-term segments retain their layout.
const ROWS_PER_LANE: usize = 1024;
const BATCH_ROWS: usize = 512;
const SEGMENT_TERMS: usize = 256;
// The solution permutation costs about a nanosecond per row. Waking the
// lanes for it only pays well above the size where the sweeps scale.
const PERMUTE_CHUNK: usize = 4096;
const PERMUTE_MIN: usize = 8 * PERMUTE_CHUNK;
// A single batch needs neither parallel scheduling nor segmented sums.
// Keep smaller startup factors on the serial path without building events.
pub(super) const SPARSE_MIN: usize = BATCH_ROWS;

#[inline]
pub(super) fn gather(lu: &HelixLu, rhs: &[f64], work: &mut [f64]) {
    let rows = &lu.symbolic.row_perm;
    if lu.unit_scaling {
        for (v, &i) in work.iter_mut().zip(rows) {
            *v = rhs[i];
        }
    } else {
        for (v, &i) in work.iter_mut().zip(rows) {
            *v = rhs[i] * lu.row_scale[i];
        }
    }
}

// Compact factors and small startup solves use pivot-order storage. With
// no segmented rows, scattering couplings in descending column order gives
// each destination precisely the incoming order of the level schedule.
#[inline(never)]
pub(super) fn serial<L, U>(
    lu: &HelixLu,
    ends: &[usize],
    rhs: &[f64],
    work: &mut [f64],
    lower: impl Fn(usize) -> L,
    upper: impl Fn(usize) -> (f64, U),
) where
    L: Iterator<Item = (usize, f64)>,
    U: Iterator<Item = (usize, f64)>,
{
    let coupled = lu.symbolic.off_count != 0;
    let rows = &lu.symbolic.row_perm;
    if !coupled && ends.len() == rows.len() {
        // Independent singletons need just a gather and division.
        for (k, (v, &i)) in work.iter_mut().zip(rows).enumerate() {
            *v = (rhs[i] * lu.row_scale[i]) / upper(k).0;
        }
        return;
    }
    gather(lu, rhs, work);
    for (id, &end) in ends.iter().enumerate().rev() {
        let first = if id == 0 { 0 } else { ends[id - 1] };
        // The final pivot has no lower entries, including in a singleton.
        for k in first..end - 1 {
            let v = work[k];
            if v != 0. {
                for (i, l) in lower(k) {
                    work[i] -= l * v;
                }
            }
        }
        for k in (first..end).rev() {
            let (diag, entries) = upper(k);
            let v = work[k] / diag;
            work[k] = v;
            if v != 0. {
                for (i, u) in entries {
                    work[i] -= u * v;
                }
                if coupled {
                    for &(i, s) in &lu.symbolic.off_block[k] {
                        work[i] -= lu.input[s] * v;
                    }
                }
            }
        }
    }
}

// Only storage is permuted. Each branch traverses its pivots in the
// original order, and contributions to shared ancestors are replayed from
// the solved prefix in ascending pivot order, without partial sums.
pub(super) struct Subtrees {
    first: usize,
    order: Vec<usize>,
    slot: Vec<usize>,
    sizes: Vec<usize>,
    boundary: Vec<(usize, usize)>,
    // Branch-relative U then L destinations, without the diagonal or
    // shared ancestors. Consecutive offsets delimit one column in order.
    local_rows: Vec<u32>,
    local_lower_end: Vec<u32>,
}

impl Subtrees {
    pub(super) fn new(first: usize, groups: Vec<Vec<usize>>) -> Self {
        let sizes: Vec<_> = groups.iter().map(Vec::len).collect();
        let mut order = Vec::with_capacity(sizes.iter().sum());
        order.extend(groups.into_iter().flatten());
        let mut slot = vec![0; order.len()];
        for (i, &k) in order.iter().enumerate() {
            slot[k - first] = i;
        }
        Self {
            first,
            local_rows: Vec::new(),
            local_lower_end: vec![0; order.len() + 1],
            order,
            slot,
            sizes,
            boundary: Vec::new(),
        }
    }

    pub(super) fn range(&self) -> (usize, usize) {
        (self.first, self.first + self.order.len())
    }

    fn local(&self, k: usize) -> usize {
        let i = k - self.first;
        self.slot.get(i).copied().unwrap_or(i)
    }

    fn map_rows<'a>(&mut self, column: &impl Fn(usize) -> ColumnPattern<'a>) {
        let (first, cut) = self.range();
        let mut count = 0;
        // Record boundary updates in pivot order, even for interleaved
        // branches. Store local lengths in solve order until packed below.
        for k in first..cut {
            let c = column(k);
            let end = c.rows.partition_point(|&i| i < cut);
            if end < c.rows.len() {
                self.boundary.push((k, end));
            }
            count += end - 1;
            self.local_lower_end[self.slot[k - first] + 1] =
                u32::try_from(end - 1).expect("column fits LU storage budget");
        }
        self.local_rows.reserve_exact(count);
        let mut start = 0;
        for &len in &self.sizes {
            for p in start..start + len {
                let c = column(self.order[p]);
                let end = self.local_lower_end[p + 1] as usize + 1;
                let upper = &c.rows[..c.diagonal];
                let lower = &c.rows[c.diagonal + 1..end];
                self.local_rows.extend(upper.iter().chain(lower).map(|&i| {
                    u32::try_from(self.slot[i - first] - start)
                        .expect("branch fits LU storage budget")
                }));
                self.local_lower_end[p + 1] =
                    u32::try_from(self.local_rows.len()).expect("fill fits LU storage budget");
            }
            start += len;
        }
    }

    fn solve<'a, I: SolveRow + 'a>(
        &self,
        x: &mut [f64],
        workers: usize,
        column: &(impl Fn(usize) -> Column<'a, I> + Sync),
        flat: Option<(&super::panel::FlatSolvePlan, &[Vec<super::panel::Panel>])>,
    ) {
        let cut = self.first + self.order.len();
        let workers = workers_for(workers, self.order.len(), ROWS_PER_LANE);
        let branches = |x: &mut [f64], forward: bool| {
            let mut offset = 0;
            let mut rest = x;
            let jobs = self.sizes.iter().map(|&len| {
                let (part, tail) = std::mem::take(&mut rest).split_at_mut(len);
                rest = tail;
                let start = offset;
                offset += len;
                let ends = &self.local_lower_end[start..=offset];
                (ends, &self.order[start..offset], part)
            });
            parallel_jobs(jobs, workers, |(ends, cols, part)| {
                if forward {
                    for (p, &k) in cols.iter().enumerate() {
                        let v = part[p];
                        if v != 0. {
                            let c = column(k);
                            let lo = ends[p] as usize + c.diagonal;
                            let rows = &self.local_rows[lo..ends[p + 1] as usize];
                            for (&i, &l) in rows.iter().zip(&c.values[c.diagonal + 1..]) {
                                part[i as usize] -= l * v;
                            }
                        }
                    }
                } else {
                    for (p, &k) in cols.iter().enumerate().rev() {
                        let c = column(k);
                        let v = part[p] / c.values[c.diagonal];
                        part[p] = v;
                        if v != 0. {
                            let lo = ends[p] as usize;
                            let rows = &self.local_rows[lo..lo + c.diagonal];
                            for (&i, &u) in rows.iter().zip(c.values) {
                                part[i as usize] -= u * v;
                            }
                        }
                    }
                }
                Ok(())
            })
            .expect("subtree solve worker failed");
        };
        branches(x, true);
        for &(k, start) in &self.boundary {
            let v = x[self.local(k)];
            if v != 0. {
                let c = column(k);
                for (&i, &l) in c.rows[start..].iter().zip(&c.values[start..]) {
                    x[i.index() - self.first] -= l * v;
                }
            }
        }
        if let Some((plan, levels)) = flat {
            plan.sweep_tail(levels, x, self.first, cut, |i| self.local(i), None);
        } else {
            solve_tail(x, self.first, cut, column, |i| self.local(i));
        }
        branches(x, false);
    }
}

// Solve the remaining pivots after all earlier forward updates. The
// backward sweep can also write into the permuted subtree prefix.
pub(super) fn solve_tail<'a, I: SolveRow + 'a>(
    x: &mut [f64],
    first: usize,
    cut: usize,
    column: &impl Fn(usize) -> Column<'a, I>,
    slot: impl Fn(usize) -> usize,
) {
    let end = first + x.len();
    for k in cut..end {
        let v = x[k - first];
        if v != 0. {
            for (i, l) in column(k).lower() {
                x[i - first] -= l * v;
            }
        }
    }
    for k in (cut..end).rev() {
        let c = column(k);
        let v = x[k - first] / c.values[c.diagonal];
        x[k - first] = v;
        if v != 0. {
            for (i, u) in c.upper() {
                x[slot(i)] -= u * v;
            }
        }
    }
}

struct Block {
    first: usize,
    end: usize,
    // Contributions from solved blocks, in descending source-column order.
    incoming: Vec<(usize, usize, usize)>,
    reductions: Vec<(usize, std::ops::Range<usize>)>,
}

struct Batch {
    blocks: Vec<Block>,
    size: usize,
}

#[derive(Default)]
pub(super) struct SolvePlan {
    levels: Vec<Vec<Batch>>,
    tree: Option<Subtrees>,
    reductions: Vec<Vec<Vec<(usize, usize)>>>,
    segment_count: usize,
    solution_slot: Vec<usize>,
    forward: Vec<usize>,
    backward: Vec<usize>,
    events: Vec<usize>,
    forward_work: Vec<usize>,
}

impl SolvePlan {
    pub(super) fn new<'a>(
        ends: &[usize],
        off: &[Vec<(usize, usize)>],
        perm: &[usize],
        mut tree: Option<Subtrees>,
        column: impl Fn(usize) -> ColumnPattern<'a>,
    ) -> Self {
        let n = off.len();
        // Below the sparse RHS crossover neither the event queue nor
        // segmented rows (at least 2048 source columns) can be used.
        if n < SPARSE_MIN {
            return Self::default();
        }
        let mut ids = vec![0; n];
        let mut forward = vec![0; n];
        let mut backward = vec![0; n];
        let mut events = vec![0; 2 * n];
        let mut first = 0;
        let mut blocks: Vec<_> = ends
            .iter()
            .enumerate()
            .map(|(id, &end)| {
                ids[first..end].fill(id);
                for k in first..end {
                    forward[k] = 2 * (n - end) + k - first;
                    backward[k] = 2 * (n - end) + end - first + end - 1 - k;
                    events[forward[k]] = k;
                    events[backward[k]] = k;
                }
                let block = Block {
                    first,
                    end,
                    incoming: Vec::new(),
                    reductions: Vec::new(),
                };
                first = end;
                block
            })
            .collect();
        let mut levels = vec![0; ends.len()];
        for j in (0..n).rev() {
            for &(i, s) in &off[j] {
                let target = ids[i];
                levels[target] = levels[target].max(levels[ids[j]] + 1);
                blocks[target].incoming.push((i, j, s));
            }
        }
        let mut groups: Vec<Vec<Batch>> = Vec::new();
        for (block, level) in blocks.into_iter().zip(levels) {
            if groups.len() <= level {
                groups.resize_with(level + 1, Vec::new);
            }
            let batches = &mut groups[level];
            if batches.last().is_none_or(|b| b.size >= BATCH_ROWS) {
                batches.push(Batch {
                    blocks: Vec::new(),
                    size: 0,
                });
            }
            let batch = batches.last_mut().unwrap();
            batch.size += block.end - block.first;
            batch.blocks.push(block);
        }
        let mut position = ids;
        let mut offset = 0;
        for b in groups.iter().flatten().flat_map(|batch| &batch.blocks) {
            for p in &mut position[b.first..b.end] {
                *p = offset;
                offset += 1;
            }
        }
        if let Some(t) = &mut tree {
            let cut = t.first + t.order.len();
            let base = position[t.first];
            for (k, pos) in position.iter_mut().enumerate().take(cut).skip(t.first) {
                *pos = base + t.local(k);
            }
            t.map_rows(&column);
        }
        // Reduce high-fan-in coupling rows in fixed-size segments. The
        // segment boundaries and addition order are independent of workers.
        let mut reductions = vec![Vec::new(); groups.len()];
        let limit = n / 8 + 1;
        let mut forward_work = vec![0; n];
        for (level, batches) in groups.iter_mut().enumerate() {
            for block in batches.iter_mut().flat_map(|b| &mut b.blocks) {
                let branch = tree.as_ref().filter(|t| t.first == block.first);
                for (i, j, _) in &mut block.incoming {
                    *i = branch.map_or(*i - block.first, |t| t.local(*i));
                    *j = position[*j];
                }
                if block.incoming.len() < 2048 {
                    continue;
                }
                block.incoming.sort_by_key(|e| e.0);
                let segments = &mut reductions[level];
                let mut keep = Vec::new();
                for row in block.incoming.chunk_by(|a, b| a.0 == b.0) {
                    if row.len() < 2048 {
                        keep.extend_from_slice(row);
                        continue;
                    }
                    let i = row[0].0;
                    forward_work[branch
                        .and_then(|t| t.order.get(i))
                        .copied()
                        .unwrap_or(block.first + i)] = limit;
                    let start = segments.len();
                    segments.extend(
                        row.chunks(SEGMENT_TERMS)
                            .map(|part| part.iter().map(|&(_, j, s)| (j, s)).collect()),
                    );
                    block.reductions.push((row[0].0, start..segments.len()));
                }
                block.incoming = keep;
            }
        }
        let mut solution_slot = vec![0; n];
        for (&original, &slot) in perm.iter().zip(&position) {
            solution_slot[original] = slot;
        }
        // Traverse events in reverse, indexing costs directly by pivot. Each
        // backward cost is written before use, so reuse the position buffer.
        // Segmented rows are already saturated to force dense summation.
        let mut backward_work = position;
        for (event, &k) in events.iter().enumerate().rev() {
            if event == forward[k] {
                let mut total = 1 + backward_work[k];
                if forward_work[k] == limit || total >= limit {
                    forward_work[k] = limit;
                    continue;
                }
                let c = column(k);
                for &i in &c.rows[c.diagonal + 1..] {
                    total += forward_work[i];
                    if total >= limit {
                        break;
                    }
                }
                forward_work[k] = total.min(limit);
            } else {
                let c = column(k);
                let mut total = 1;
                for &i in &c.rows[..c.diagonal] {
                    total += backward_work[i];
                    if total >= limit {
                        break;
                    }
                }
                for &(i, _) in &off[k] {
                    total += forward_work[i];
                    if total >= limit {
                        break;
                    }
                }
                backward_work[k] = total.min(limit);
            }
        }
        Self {
            tree,
            forward_work,
            levels: groups,
            segment_count: reductions.iter().map(Vec::len).max().unwrap_or(0),
            reductions,
            solution_slot,
            forward,
            backward,
            events,
        }
    }

    pub(super) fn segment_count(&self) -> usize {
        self.segment_count
    }

    pub(super) fn subtree_cut(&self) -> Option<(usize, usize)> {
        self.tree.as_ref().map(Subtrees::range)
    }

    #[cfg(test)]
    pub(super) fn sparse_rhs(&self, lu: &HelixLu, rhs: &[f64]) -> bool {
        self.prepare(
            lu,
            rhs,
            &mut vec![0.; rhs.len()],
            &mut Reach::new(rhs.len()),
        )
    }

    // Gather and seed in the crossover pass. Only +0 with a finite
    // positive scale is inert. Keep -0 and evaluate 0 * Inf normally.
    pub(super) fn prepare(
        &self,
        lu: &HelixLu,
        rhs: &[f64],
        work: &mut [f64],
        reach: &mut Reach,
    ) -> bool {
        reach.clear_scheduled();
        // Compact has a contiguous zero solution, so it avoids the
        // final diagonal walk and can afford more reachable events.
        let limit = rhs.len() / if lu.is_compact() { 8 } else { 16 };
        // Each nonzero schedules at least its forward and backward events.
        // A contiguous prefix can prove the crossover before the first
        // permutation gather or reach bitmap write. Then the only gather is
        // the one in `dense`. Count scaled values as the loop below does,
        // since a nonzero product may underflow to zero.
        let nonzero = |count: usize| {
            if lu.unit_scaling {
                rhs[..count].iter().filter(|&&v| v != 0.).count()
            } else {
                rhs[..count]
                    .iter()
                    .zip(&lu.row_scale)
                    .filter(|&(&v, &scale)| v * scale != 0.)
                    .count()
            }
        };
        if nonzero(8) >= 4 && nonzero(limit) * 2 >= limit {
            return false;
        }
        let mut cost = 0;
        if lu.unit_scaling {
            for (k, (&i, dst)) in lu.symbolic.row_perm.iter().zip(work).enumerate() {
                let v = rhs[i];
                *dst = v;
                if v.to_bits() == 0 {
                    continue;
                }
                if v != 0. {
                    cost += self.forward_work[k];
                    if cost >= limit {
                        reach.clear_scheduled();
                        return false;
                    }
                    reach.schedule(self.forward[k]);
                } else {
                    // v is -0.0: no L updates, but the final sign depends on
                    // the pivot and on any incoming contributions before U.
                    reach.schedule(self.backward[k]);
                }
            }
        } else {
            for (k, (&i, dst)) in lu.symbolic.row_perm.iter().zip(work).enumerate() {
                let scale = lu.row_scale[i];
                if rhs[i].to_bits() == 0 && scale.is_finite() && scale > 0. {
                    *dst = 0.;
                    continue;
                }
                *dst = rhs[i] * scale;
                if *dst != 0. {
                    cost += self.forward_work[k];
                    if cost >= limit {
                        reach.clear_scheduled();
                        return false;
                    }
                    reach.schedule(self.forward[k]);
                } else if dst.is_sign_negative() {
                    reach.schedule(self.backward[k]);
                }
            }
        }
        true
    }

    pub(super) fn dense<'a, I: SolveRow + 'a>(
        &self,
        lu: &HelixLu,
        rhs: &[f64],
        work: &mut [f64],
        column: impl Fn(usize) -> Column<'a, I> + Sync,
    ) {
        let budget = lu.solve_workers();
        let flat_view = lu
            .symbolic
            .flat
            .as_ref()
            .filter(|_| !lu.levels.is_empty())
            .map(|f| (f, lu.levels.as_slice()));
        // Without coupling or parallel branches, one pivot-order sweep
        // visits each destination in exactly the same order as the schedule.
        if budget == 1 && lu.symbolic.off_count == 0 {
            gather(lu, rhs, work);
            if let Some((flat, levels)) = flat_view {
                flat.sweep_tail(levels, work, 0, 0, |i| i, None);
            } else {
                solve_tail(work, 0, 0, &column, |i| i);
            }
            return;
        }
        let mut offset = 0;
        for (level, segments) in self.levels.iter().zip(&self.reductions) {
            // All but the last batch contain at least 512 rows. Keep small
            // levels on the caller even with high fan-in or a subtree.
            let workers = if budget == 1
                || (level.len() <= 2 && level.iter().map(|b| b.size).sum::<usize>() <= 1024)
            {
                1
            } else {
                budget
            };
            let (prev, mut rest) = work.split_at_mut(offset);
            let segment_sum = |j: usize| {
                segments[j]
                    .iter()
                    .fold(0., |sum, &(i, s)| sum + prev[i] * lu.input[s])
            };
            let mut storage;
            let reduction_workers = workers_for(workers, segments.len(), 8192 / SEGMENT_TERMS);
            let sums = if reduction_workers > 1 {
                storage = lu.segment_sums.lock().unwrap();
                let sums = &mut storage[..segments.len()];
                parallel(sums, reduction_workers, 2, |j, sum| {
                    *sum = segment_sum(j);
                    Ok(())
                })
                .expect("BTF reduction worker failed");
                &*sums
            } else {
                &[]
            };
            let lanes = workers_for(workers, level.len(), ROWS_PER_LANE / BATCH_ROWS);
            let parallel_blocks = lanes > 1;
            let run = |batch: &Batch, mut out: &mut [f64]| {
                for b in &batch.blocks {
                    let (x, tail) = out.split_at_mut(b.end - b.first);
                    out = tail;
                    let branch = self.tree.as_ref().filter(|t| t.first == b.first);
                    let order = branch.map_or(&[][..], |t| &t.order[..]);
                    if lu.unit_scaling {
                        for (v, &k) in x.iter_mut().zip(order) {
                            *v = rhs[lu.symbolic.row_perm[k]];
                        }
                        for (v, &i) in x[order.len()..]
                            .iter_mut()
                            .zip(&lu.symbolic.row_perm[b.first + order.len()..b.end])
                        {
                            *v = rhs[i];
                        }
                    } else {
                        for (v, &k) in x.iter_mut().zip(order) {
                            let i = lu.symbolic.row_perm[k];
                            *v = rhs[i] * lu.row_scale[i];
                        }
                        for (v, &i) in x[order.len()..]
                            .iter_mut()
                            .zip(&lu.symbolic.row_perm[b.first + order.len()..b.end])
                        {
                            *v = rhs[i] * lu.row_scale[i];
                        }
                    }
                    for &(i, j, s) in &b.incoming {
                        let a = prev[j];
                        if a != 0. {
                            x[i] -= lu.input[s] * a;
                        }
                    }
                    for (i, segments) in &b.reductions {
                        for j in segments.clone() {
                            x[*i] -= if sums.is_empty() {
                                segment_sum(j)
                            } else {
                                sums[j]
                            };
                        }
                    }
                    if let Some(t) = branch {
                        // Never recursively borrow the caller's worker pool.
                        t.solve(
                            x,
                            if parallel_blocks { 1 } else { workers },
                            &column,
                            flat_view,
                        );
                    } else if let Some((flat, levels)) = flat_view {
                        flat.sweep_tail(levels, x, b.first, b.first, |i| i - b.first, None);
                    } else {
                        solve_tail(x, b.first, b.first, &column, |i| i - b.first);
                    }
                }
            };
            if parallel_blocks {
                let jobs = level.iter().map(|b| {
                    let (out, tail) = std::mem::take(&mut rest).split_at_mut(b.size);
                    rest = tail;
                    offset += b.size;
                    (b, out)
                });
                parallel_jobs(jobs, lanes, |(b, out)| {
                    run(b, out);
                    Ok(())
                })
                .expect("BTF solve worker failed");
            } else {
                for batch in level {
                    let (out, tail) = rest.split_at_mut(batch.size);
                    rest = tail;
                    offset += batch.size;
                    run(batch, out);
                }
            }
        }
    }

    pub(super) fn unpermute(&self, lu: &HelixLu, work: &[f64], rhs: &mut [f64]) {
        if lu.solve_workers() == 1 && lu.symbolic.off_count == 0 && self.tree.is_some() {
            if lu.unit_scaling {
                for (&j, &v) in lu.symbolic.perm.iter().zip(work) {
                    rhs[j] = v;
                }
            } else {
                for (&j, &v) in lu.symbolic.perm.iter().zip(work) {
                    rhs[j] = v * lu.col_scale[j];
                }
            }
            return;
        }
        let unpermute = |start: usize, out: &mut [f64]| {
            if lu.unit_scaling {
                for (v, &src) in out.iter_mut().zip(&self.solution_slot[start..]) {
                    *v = work[src];
                }
            } else {
                for ((v, &src), &scale) in out
                    .iter_mut()
                    .zip(&self.solution_slot[start..])
                    .zip(&lu.col_scale[start..])
                {
                    *v = work[src] * scale;
                }
            }
        };
        let workers = lu.solve_workers();
        if workers == 1 || rhs.len() < PERMUTE_MIN {
            unpermute(0, rhs);
        } else {
            parallel_chunks(rhs, PERMUTE_CHUNK, workers, unpermute)
                .expect("BTF solution permutation failed");
        }
    }

    /// A sparse Newton RHS only reaches a subset of the forward and backward
    /// substitutions. Event order reproduces the dense block solve exactly.
    pub(super) fn sparse<'a, I: SolveRow + 'a>(
        &self,
        lu: &HelixLu,
        out: &mut [f64],
        work: &mut [f64],
        scratch: &mut Reach,
        column: impl Fn(usize) -> Column<'a, I>,
    ) {
        let unit = lu.unit_scaling;
        let mut word = scratch.first_word;
        while let Some(event) = scratch.pop(&mut word) {
            let k = self.events[event];
            let c = column(k);
            if event == self.forward[k] {
                let v = work[k];
                if v != 0. {
                    scratch.schedule(self.backward[k]);
                    for (i, l) in c.lower() {
                        work[i] -= l * v;
                        if work[i] != 0. {
                            scratch.schedule(self.forward[i]);
                        }
                    }
                }
            } else {
                let v = work[k] / c.values[c.diagonal];
                let j = lu.symbolic.perm[k];
                out[j] = if unit { v } else { v * lu.col_scale[j] };
                if v != 0. {
                    for (i, u) in c.upper() {
                        work[i] -= u * v;
                        if work[i] != 0. {
                            scratch.schedule(self.backward[i]);
                        }
                    }
                    for &(i, s) in &lu.symbolic.off_block[k] {
                        work[i] -= lu.input[s] * v;
                        if work[i] != 0. {
                            scratch.schedule(self.forward[i]);
                        }
                    }
                }
            }
        }
        if lu.is_compact() {
            // The caller seeded every untouched pivot with its signed
            // zero. All -0 inputs were explicitly scheduled above.
            return;
        }
        // Unreached pivots have no backward event. Match the dense
        // diagonal solve even for signed zero and a negative pivot.
        // Use the final work value since updates can cancel to zero.
        if unit {
            for (k, &j) in lu.symbolic.perm.iter().enumerate() {
                if work[k] == 0. {
                    let c = column(k);
                    out[j] = work[k] / c.values[c.diagonal];
                }
            }
        } else {
            for (k, &j) in lu.symbolic.perm.iter().enumerate() {
                if work[k] == 0. {
                    let c = column(k);
                    out[j] = (work[k] / c.values[c.diagonal]) * lu.col_scale[j];
                }
            }
        }
    }
}

// Every edge goes to a later event (ascending L, descending U, then
// the preceding BTF block). A forward-only bit scan both deduplicates
// arrivals and preserves the dense arithmetic order without a heap.
pub(crate) struct Reach {
    pending: Vec<u64>,
    first_word: usize,
    last_word: usize,
}
impl Reach {
    pub(crate) fn new(n: usize) -> Self {
        let n = if n < SPARSE_MIN { 0 } else { n };
        Self {
            pending: vec![0; (2 * n).div_ceil(64)],
            first_word: usize::MAX,
            last_word: 0,
        }
    }

    #[inline(always)]
    fn schedule(&mut self, event: usize) {
        let word = event / 64;
        self.pending[word] |= 1 << (event % 64);
        if word < self.first_word {
            self.first_word = word;
        }
        if word > self.last_word {
            self.last_word = word;
        }
    }

    fn clear_scheduled(&mut self) {
        if self.first_word <= self.last_word {
            self.pending[self.first_word..=self.last_word].fill(0);
            self.first_word = usize::MAX;
            self.last_word = 0;
        }
    }

    fn pop(&mut self, word: &mut usize) -> Option<usize> {
        while *word <= self.last_word {
            let bits = &mut self.pending[*word];
            if *bits != 0 {
                let event = *word * 64 + bits.trailing_zeros() as usize;
                *bits &= *bits - 1;
                return Some(event);
            }
            *word += 1;
        }
        self.first_word = usize::MAX;
        self.last_word = 0;
        None
    }
}

#[cfg(test)]
mod tests {
    use super::HelixLu;
    use crate::Result;

    #[test]
    fn interleaved_subtrees_match_pivot_order_at_one_four_and_eight_threads() {
        use super::{Column, ColumnPattern, Subtrees};

        // Eight interleaved chains with a common tail. Each group fills a
        // worker lane, and replaying the tail in group order changes its sum.
        let first = 19;
        let cut = first + 8 * super::ROWS_PER_LANE;
        let groups = (first..first + 8)
            .rev()
            .map(|k| (k..cut).step_by(8).collect())
            .collect();
        let mut tree = Subtrees::new(first, groups);
        let columns: Vec<_> = (first..=cut)
            .map(|k| {
                let mut rows = if k == cut {
                    (first..=cut).collect()
                } else {
                    (k - 16..=k + 16)
                        .step_by(8)
                        .filter(|i| (first..cut).contains(i))
                        .collect::<Vec<_>>()
                };
                if k < cut && !k.is_multiple_of(3) {
                    rows.push(cut);
                }
                let diagonal = rows.binary_search(&k).unwrap();
                let values: Vec<_> = rows
                    .iter()
                    .map(|&i| if i == k { -2.7 } else { (i % 13) as f64 / 97. })
                    .collect();
                (rows, values, diagonal)
            })
            .collect();
        let column = |k: usize| {
            let (rows, values, diagonal) = &columns[k - first];
            Column {
                rows,
                values,
                diagonal: *diagonal,
            }
        };
        tree.map_rows(&|k| {
            let c = column(k);
            ColumnPattern {
                rows: c.rows,
                diagonal: c.diagonal,
            }
        });
        let rhs: Vec<_> = (first..=cut)
            .map(|k| [0.3, -0., 1.7, 0., -2.9][k % 5])
            .collect();
        let mut expected = rhs.clone();
        super::solve_tail(&mut expected, first, first, &column, |i| i - first);
        for workers in [1, 4, 8] {
            let mut x = rhs.clone();
            for k in first..cut {
                x[tree.local(k)] = rhs[k - first];
            }
            tree.solve(&mut x, workers, &column, None);
            for k in first..=cut {
                assert_eq!(
                    x[tree.local(k)].to_bits(),
                    expected[k - first].to_bits(),
                    "pivot {k}, workers {workers}"
                );
            }
        }
    }

    #[test]
    fn short_triangular_sweeps_match_scalar_pivot_order() -> Result<()> {
        // Six-row blocks exercise degrees 0..=5
        // on both sides of the pivot, above the sparse RHS crossover.
        let pattern = super::super::CscPattern {
            n: 642,
            col_ptr: (0..=642).map(|j| j * 6).collect(),
            row_idx: (0..642)
                .flat_map(|j| {
                    let start = j / 6 * 6;
                    start..start + 6
                })
                .collect(),
        };
        let n = pattern.n;
        let mut values = Vec::new();
        for j in 0..n {
            for s in pattern.column(j) {
                let i = pattern.row_idx[s];
                values.push(if i == j {
                    if i.is_multiple_of(2) {
                        4.3
                    } else {
                        -3.7
                    }
                } else {
                    (i as f64 - j as f64) / 37.
                });
            }
        }
        let rhs = [0.3, -0., 1.7, 0., -2.9, 1e-25].repeat(n / 6);
        for weighted in [false, true] {
            let mut reference = None;
            for workers in [1, 6, 12, 20] {
                let mut lu = if weighted {
                    HelixLu::analyze(&pattern, &values, workers)?
                } else {
                    HelixLu::from_newton_plan(HelixLu::reduced_plan(&pattern)?, workers)
                };
                lu.factor(&values)?;
                if !weighted {
                    assert!(lu.is_compact());
                }
                assert_eq!(lu.symbolic.off_count, 0);
                let mut work: Vec<_> = lu
                    .symbolic
                    .row_perm
                    .iter()
                    .map(|&i| rhs[i] * lu.row_scale[i])
                    .collect();
                for k in 0..n {
                    let v = work[k];
                    if v != 0. {
                        for (i, a) in lu.column(k).lower() {
                            work[i] -= a * v;
                        }
                    }
                }
                let mut expected = vec![0.; n];
                for k in (0..n).rev() {
                    let c = lu.column(k);
                    let v = work[k] / c.values[c.diagonal];
                    let j = lu.symbolic.perm[k];
                    expected[j] = v * lu.col_scale[j];
                    if v != 0. {
                        for (i, a) in c.upper() {
                            work[i] -= a * v;
                        }
                    }
                }
                let mut actual = rhs.clone();
                lu.solve(&mut actual, &mut work);
                assert!(super::super::same_stamp(&expected, &actual));
                let bits: Vec<_> = actual.into_iter().map(f64::to_bits).collect();
                assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
            }
        }
        Ok(())
    }
}
