//! Topological schedules for the triangular solves on BTF diagonal blocks.
use super::helix::HelixLu;
use super::panel::{Column, SolveRow};
use super::NONE;
use crate::linear::{parallel, parallel_chunks, parallel_jobs, workers_for};

// Only storage is permuted. Each branch traverses its pivots in the
// original order, and contributions to shared ancestors are replayed from
// the solved prefix in ascending pivot order, without partial sums.
pub(super) struct Subtrees {
    first: usize,
    order: Vec<usize>,
    slot: Vec<usize>,
    sizes: Vec<usize>,
    boundary: Vec<(usize, usize)>,
}

impl Subtrees {
    pub(super) fn new(first: usize, groups: Vec<Vec<usize>>) -> Self {
        let sizes = groups.iter().map(Vec::len).collect();
        let order: Vec<_> = groups.into_iter().flatten().collect();
        let mut slot = vec![0; order.len()];
        for (i, &k) in order.iter().enumerate() {
            slot[k - first] = i;
        }
        Self {
            first,
            order,
            slot,
            sizes,
            boundary: Vec::new(),
        }
    }

    fn local(&self, k: usize) -> usize {
        let i = k - self.first;
        self.slot.get(i).copied().unwrap_or(i)
    }

    fn solve<'a, I: SolveRow + 'a>(
        &self,
        x: &mut [f64],
        workers: usize,
        column: &(impl Fn(usize) -> Column<'a, I> + Sync),
    ) {
        let cut = self.first + self.order.len();
        let workers = workers_for(workers, self.order.len(), 512);
        let branches = |x: &mut [f64], forward: bool| {
            let mut offset = 0;
            let mut rest = x;
            let jobs = self.sizes.iter().map(|&len| {
                let (part, tail) = std::mem::take(&mut rest).split_at_mut(len);
                rest = tail;
                let start = offset;
                offset += len;
                (start, &self.order[start..offset], part)
            });
            parallel_jobs(jobs, workers, |(start, cols, part)| {
                if forward {
                    for (p, &k) in cols.iter().enumerate() {
                        let v = part[p];
                        if v != 0. {
                            let c = column(k);
                            for (i, l) in c.lower().take_while(|&(i, _)| i < cut) {
                                part[self.slot[i - self.first] - start] -= l * v;
                            }
                        }
                    }
                } else {
                    for (p, &k) in cols.iter().enumerate().rev() {
                        let c = column(k);
                        let v = part[p] / c.values[c.diagonal];
                        part[p] = v;
                        if v != 0. {
                            for (i, u) in c.upper() {
                                part[self.slot[i - self.first] - start] -= u * v;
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
        solve_tail(x, self.first, cut, column, |i| self.local(i));
        branches(x, false);
    }
}

// Solve the remaining pivots after all earlier forward updates. The
// backward sweep can also write into the permuted subtree prefix.
fn solve_tail<'a, I: SolveRow + 'a>(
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

pub(super) struct SolvePlan {
    levels: Vec<Vec<Batch>>,
    tree: Option<Subtrees>,
    reductions: Vec<Vec<Vec<(usize, usize)>>>,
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
        column: impl Fn(usize) -> super::panel::ColumnPattern<'a>,
    ) -> Self {
        let n = off.len();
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
            if batches.last().is_none_or(|b| b.size >= 512) {
                batches.push(Batch {
                    blocks: Vec::new(),
                    size: 0,
                });
            }
            let batch = batches.last_mut().unwrap();
            batch.size += block.end - block.first;
            batch.blocks.push(block);
        }
        let mut position = vec![NONE; n];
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
                let c = column(k);
                let start = c.rows.partition_point(|&i| i < cut);
                if start < c.rows.len() {
                    t.boundary.push((k, start));
                }
            }
        }
        // Reduce high-fan-in coupling rows in fixed-size segments. The
        // segment boundaries and addition order are independent of workers.
        let mut reductions = vec![Vec::new(); groups.len()];
        let mut reduced = vec![false; n];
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
                    reduced[branch
                        .and_then(|t| t.order.get(i))
                        .copied()
                        .unwrap_or(block.first + i)] = true;
                    let start = segments.len();
                    segments.extend(
                        row.chunks(256)
                            .map(|part| part.iter().map(|&(_, j, s)| (j, s)).collect()),
                    );
                    block.reductions.push((row[0].0, start..segments.len()));
                }
                block.incoming = keep;
            }
        }
        // A single nonzero on a supply can reach the entire circuit.
        // Bound triangular work from each starting row, saturating at the
        // dense crossover. This avoids building a huge priority queue for
        // a sparse RHS on a globally coupled rail.
        let limit = n.max(1) / 16 + 1;
        let mut cost = vec![0usize; 2 * n];
        for (event, &k) in events.iter().enumerate().rev() {
            let c = column(k);
            let mut total = 1;
            if event == forward[k] {
                if reduced[k] {
                    cost[event] = limit;
                    continue;
                }
                total += cost[backward[k]];
                for &i in &c.rows[c.diagonal + 1..] {
                    total += cost[forward[i]];
                    if total >= limit {
                        break;
                    }
                }
            } else {
                for &i in &c.rows[..c.diagonal] {
                    total += cost[backward[i]];
                    if total >= limit {
                        break;
                    }
                }
                for &(i, _) in &off[k] {
                    total += cost[forward[i]];
                    if total >= limit {
                        break;
                    }
                }
            }
            cost[event] = total.min(limit);
        }
        let forward_work = forward.iter().map(|&e| cost[e]).collect();
        let mut solution_slot = vec![0; n];
        for (&original, &slot) in perm.iter().zip(&position) {
            solution_slot[original] = slot;
        }
        Self {
            tree,
            forward_work,
            levels: groups,
            reductions,
            solution_slot,
            forward,
            backward,
            events,
        }
    }

    pub(super) fn segment_count(&self) -> usize {
        self.reductions.iter().map(Vec::len).max().unwrap_or(0)
    }

    pub(super) fn sparse_rhs(&self, lu: &HelixLu, rhs: &[f64]) -> bool {
        let limit = rhs.len() / 16;
        let mut cost = 0;
        for (k, &i) in lu.symbolic.row_perm.iter().enumerate() {
            if rhs[i] != 0. {
                cost += self.forward_work[k];
                if cost >= limit {
                    return false;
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
        let mut offset = 0;
        for (level, segments) in self.levels.iter().zip(&self.reductions) {
            let (prev, mut rest) = work.split_at_mut(offset);
            let segment_sum = |j: usize| {
                segments[j]
                    .iter()
                    .fold(0., |sum, &(i, s)| sum + prev[i] * lu.input[s])
            };
            let mut storage;
            let reduction_workers = workers_for(lu.workers, segments.len(), 8);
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
            // Ordinary batches contain at least 512 rows except for the tail.
            let lanes = workers_for(lu.workers, level.len(), 2);
            let parallel_blocks = lanes > 1;
            let run = |batch: &Batch, mut out: &mut [f64]| {
                for b in &batch.blocks {
                    let (x, tail) = out.split_at_mut(b.end - b.first);
                    out = tail;
                    let branch = self.tree.as_ref().filter(|t| t.first == b.first);
                    let order = branch.map_or(&[][..], |t| &t.order[..]);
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
                        t.solve(x, if parallel_blocks { 1 } else { lu.workers }, &column);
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
        let unpermute = |start: usize, out: &mut [f64]| {
            for ((v, &src), &scale) in out
                .iter_mut()
                .zip(&self.solution_slot[start..])
                .zip(&lu.col_scale[start..])
            {
                *v = work[src] * scale;
            }
        };
        if lu.workers == 1 || rhs.len() < 4 * 4096 {
            unpermute(0, rhs);
        } else {
            parallel_chunks(rhs, 4096, lu.workers, unpermute)
                .expect("BTF solution permutation failed");
        }
    }

    /// A sparse Newton RHS only reaches a subset of the forward and backward
    /// substitutions. Event order reproduces the dense block solve exactly.
    pub(super) fn sparse<'a, I: SolveRow + 'a>(
        &self,
        lu: &HelixLu,
        rhs: &[f64],
        out: &mut [f64],
        work: &mut [f64],
        scratch: &mut Reach,
        column: impl Fn(usize) -> Column<'a, I>,
    ) {
        for (k, &i) in lu.symbolic.row_perm.iter().enumerate() {
            work[k] = rhs[i] * lu.row_scale[i];
            if work[k] != 0. {
                scratch.schedule(self.forward[k]);
            }
        }
        while let Some(std::cmp::Reverse(event)) = scratch.pending.pop() {
            scratch.queued[event] = false;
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
                out[j] = v * lu.col_scale[j];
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
        // Unreached pivots have no backward event. Match the dense
        // diagonal solve even for signed zero and a negative pivot.
        // Use the final work value since updates can cancel to zero.
        for (k, &j) in lu.symbolic.perm.iter().enumerate() {
            if work[k] == 0. {
                let c = column(k);
                out[j] = (work[k] / c.values[c.diagonal]) * lu.col_scale[j];
            }
        }
    }
}

pub(crate) struct Reach {
    pending: std::collections::BinaryHeap<std::cmp::Reverse<usize>>,
    queued: Vec<bool>,
}
impl Reach {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            // sparse_rhs bounds the sum of all reachable event costs,
            // including both sweeps, strictly below n / 16.
            pending: std::collections::BinaryHeap::with_capacity(n / 16),
            queued: vec![false; 2 * n],
        }
    }
    fn schedule(&mut self, i: usize) {
        if !self.queued[i] {
            self.queued[i] = true;
            self.pending.push(std::cmp::Reverse(i));
        }
    }
}
