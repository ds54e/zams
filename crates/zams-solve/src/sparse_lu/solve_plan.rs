//! Topological schedules for the triangular solves on BTF diagonal blocks.
use super::helix::HelixLu;
use super::NONE;
use crate::linear::{parallel, parallel_batches};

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
        column: impl Fn(usize) -> super::panel::Column<'a>,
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
        // Reduce high-fan-in coupling rows in fixed-size segments. The
        // segment boundaries and addition order are independent of workers.
        let mut reductions = vec![Vec::new(); groups.len()];
        let mut reduced = vec![false; n];
        for (level, batches) in groups.iter_mut().enumerate() {
            for block in batches.iter_mut().flat_map(|b| &mut b.blocks) {
                for (i, j, _) in &mut block.incoming {
                    *i -= block.first;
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
                    reduced[block.first + row[0].0] = true;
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
            forward_work,
            levels: groups,
            reductions,
            solution_slot,
            forward,
            backward,
            events,
        }
    }

    pub(super) fn sparse_rhs(&self, lu: &HelixLu, rhs: &[f64]) -> bool {
        let limit = rhs.len() / 16;
        let mut cost = 0;
        for (k, &i) in lu.row_perm.iter().enumerate() {
            if rhs[i] != 0. {
                cost += self.forward_work[k];
                if cost >= limit {
                    return false;
                }
            }
        }
        true
    }

    pub(super) fn dense(&self, lu: &HelixLu, rhs: &mut [f64], work: &mut [f64]) {
        let mut offset = 0;
        for (level, segments) in self.levels.iter().zip(&self.reductions) {
            let (prev, mut rest) = work.split_at_mut(offset);
            let segment_sum = |j: usize| {
                segments[j]
                    .iter()
                    .fold(0., |sum, &(i, s)| sum + prev[i] * lu.input[s])
            };
            let mut sums = Vec::new();
            if lu.workers > 1 {
                sums.resize(segments.len(), 0.);
                parallel(&mut sums, lu.workers, 2, |j, sum| {
                    *sum = segment_sum(j);
                    Ok(())
                })
                .expect("BTF reduction worker failed");
            }
            let run = |batch: &Batch, mut out: &mut [f64]| {
                for b in &batch.blocks {
                    let (x, tail) = out.split_at_mut(b.end - b.first);
                    out = tail;
                    for (v, &i) in x.iter_mut().zip(&lu.row_perm[b.first..b.end]) {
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
                    for k in b.first..b.end {
                        let v = x[k - b.first];
                        if v != 0. {
                            let c = lu.column(k);
                            let d = c.diagonal + 1;
                            for (&i, &l) in c.rows[d..].iter().zip(&c.values[d..]) {
                                x[i - b.first] -= l * v;
                            }
                        }
                    }
                    for k in (b.first..b.end).rev() {
                        let c = lu.column(k);
                        let v = x[k - b.first] / c.values[c.diagonal];
                        x[k - b.first] = v;
                        if v != 0. {
                            for (&i, &u) in c.rows[..c.diagonal].iter().zip(c.values) {
                                x[i - b.first] -= u * v;
                            }
                        }
                    }
                }
            };
            if lu.workers > 1 && level.len() > 1 {
                let mut jobs: Vec<_> = level
                    .iter()
                    .map(|b| {
                        let (out, tail) = std::mem::take(&mut rest).split_at_mut(b.size);
                        rest = tail;
                        offset += b.size;
                        (b, out)
                    })
                    .collect();
                parallel_batches(&mut jobs, lu.workers, |(b, out)| {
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
            let mut chunks: Vec<_> = rhs.chunks_mut(4096).collect();
            parallel(&mut chunks, lu.workers, 2, |chunk, out| {
                unpermute(chunk * 4096, out);
                Ok(())
            })
            .expect("BTF solution permutation failed");
        }
    }

    /// A sparse Newton RHS only reaches a subset of the forward and backward
    /// substitutions. Event order reproduces the dense block solve exactly.
    pub(super) fn sparse(
        &self,
        lu: &HelixLu,
        rhs: &mut [f64],
        work: &mut [f64],
        scratch: &mut Reach,
    ) {
        for (k, &i) in lu.row_perm.iter().enumerate() {
            work[k] = rhs[i] * lu.row_scale[i];
            if work[k] != 0. {
                scratch.schedule(self.forward[k]);
            }
        }
        rhs.fill(0.);
        while let Some(std::cmp::Reverse(event)) = scratch.pending.pop() {
            scratch.queued[event] = false;
            let k = self.events[event];
            let c = lu.column(k);
            if event == self.forward[k] {
                let v = work[k];
                if v != 0. {
                    scratch.schedule(self.backward[k]);
                    let d = c.diagonal + 1;
                    for (&i, &l) in c.rows[d..].iter().zip(&c.values[d..]) {
                        work[i] -= l * v;
                        if work[i] != 0. {
                            scratch.schedule(self.forward[i]);
                        }
                    }
                }
            } else {
                let v = work[k] / c.values[c.diagonal];
                let j = lu.perm[k];
                rhs[j] = v * lu.col_scale[j];
                if v != 0. {
                    for (&i, &u) in c.rows[..c.diagonal].iter().zip(c.values) {
                        work[i] -= u * v;
                        if work[i] != 0. {
                            scratch.schedule(self.backward[i]);
                        }
                    }
                    for &(i, s) in &lu.off_block[k] {
                        work[i] -= lu.input[s] * v;
                        if work[i] != 0. {
                            scratch.schedule(self.forward[i]);
                        }
                    }
                }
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
            pending: Default::default(),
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
