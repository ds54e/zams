//! Reusable strong-component partition for the weak-reference screen.
use super::{parallel, strong_branch, weak_shunt_limit, workers_for, SparseSlots};
use std::sync::Arc;

// Component labels start at one. A column outside the positive graph then
// sorts before every component and never looks like an unvisited neighbor.
const NONE: u32 = 0;
// Columns per reduction chunk of a large component. Only maxima cross
// chunks, so neither this size nor the worker count can change the verdict.
const CHUNK: usize = 1024;

/// The walk of `visit_components` on an earlier numeric stamp of one plan.
#[derive(Default)]
pub(super) struct ComponentPartition {
    // Slot numbers below belong to this structure alone.
    plan: Option<Arc<SparseSlots>>,
    comp: Vec<u32>,
    // Discovery edge: column `parent[i]` holds row i at `parent_slot[i]`.
    // A root is its own parent.
    parent: Vec<u32>,
    parent_slot: Vec<u32>,
    // Positive columns in walk order, split at the end of each component.
    members: Vec<u32>,
    comp_ends: Vec<u32>,
    chunks: Vec<Extent>,
}

#[derive(Clone, Copy)]
struct Extent {
    holds: bool,
    peak: f64,
    shunt: f64,
}

impl Extent {
    const EMPTY: Self = Self {
        holds: true,
        peak: 0.,
        shunt: 0.,
    };

    fn merge(self, other: Self) -> Self {
        Self {
            holds: self.holds & other.holds,
            peak: self.peak.max(other.peak),
            shunt: self.shunt.max(other.shunt),
        }
    }

    fn weak(&self) -> bool {
        self.shunt <= weak_shunt_limit(self.peak)
    }
}

// Even a singleton with a declared off-diagonal slot must be rechecked:
// a zero crossing could join it to the next component.
fn diagonal_only(pattern: &super::CscPattern, j: usize) -> bool {
    let start = pattern.col_ptr[j];
    pattern.col_ptr[j + 1] == start + 1 && pattern.row_idx[start] == j
}

impl ComponentPartition {
    pub(super) fn clear(&mut self) {
        self.plan = None;
    }

    /// The verdict of the full walk, if it would visit the saved components.
    ///
    /// The strong discovery edges still connect every component to its root.
    /// With no strong edge to a later component, a walk in root order also
    /// cannot leave one. By induction it finds exactly the same sets. Edges
    /// to an earlier component point at visited columns and are ignored.
    pub(super) fn partition_holds(
        &mut self,
        plan: &Arc<SparseSlots>,
        csc: &[f64],
        diagonal: &[f64],
        workers: usize,
    ) -> Option<bool> {
        if !self.plan.as_ref().is_some_and(|p| Arc::ptr_eq(p, plan))
            || diagonal.len() != self.comp.len()
            || csc.len() != plan.pattern.row_idx.len()
            || !self
                .comp
                .iter()
                .zip(diagonal)
                .all(|(&c, &d)| d.is_finite() && (d > 0.) == (c != NONE))
        {
            return None;
        }
        let Self {
            comp,
            parent,
            parent_slot,
            members,
            comp_ends,
            chunks,
            ..
        } = self;
        let pattern = &plan.pattern;
        let measure = |columns: &[u32]| {
            let mut extent = Extent::EMPTY;
            for &j in columns {
                let j = j as usize;
                let d = diagonal[j];
                let up = parent[j] as usize;
                if up != j && !strong_branch(csc[parent_slot[j] as usize], diagonal[up], d) {
                    extent.holds = false;
                    return extent;
                }
                let mut branches = 0.;
                let mut positive = false;
                let column = pattern.col_ptr[j]..pattern.col_ptr[j + 1];
                for (&i, &v) in pattern.row_idx[column.clone()].iter().zip(&csc[column]) {
                    if i == j {
                        continue;
                    }
                    positive |= v > 0.;
                    branches -= v;
                    if comp_ends.len() > 1 && comp[i] > comp[j] && strong_branch(v, d, diagonal[i])
                    {
                        extent.holds = false;
                        return extent;
                    }
                }
                if !branches.is_finite() {
                    extent.holds = false;
                    return extent;
                }
                extent.peak = extent.peak.max(d);
                extent.shunt = extent.shunt.max((d - branches).abs());
                if positive {
                    extent.shunt = f64::INFINITY;
                }
            }
            extent
        };
        let mut weak = false;
        let mut first = 0;
        for &end in comp_ends.iter() {
            let columns = &members[first..end as usize];
            first = end as usize;
            if columns.len() == 1 && diagonal_only(pattern, columns[0] as usize) {
                continue;
            }
            let count = columns.len().div_ceil(CHUNK);
            let extent = if workers_for(workers, count, 2) == 1 {
                measure(columns)
            } else {
                if chunks.len() < count {
                    chunks.resize(count, Extent::EMPTY);
                }
                let chunks = &mut chunks[..count];
                parallel(chunks, workers, 2, |k, extent| {
                    let start = k * CHUNK;
                    *extent = measure(&columns[start..columns.len().min(start + CHUNK)]);
                    Ok(())
                })
                .expect("infallible component checks");
                chunks.iter().copied().fold(Extent::EMPTY, Extent::merge)
            };
            if !extent.holds {
                return None;
            }
            weak |= columns.len() > 1 && extent.weak();
        }
        Some(weak)
    }

    /// Walk every component as `visit_components` does and save the result.
    /// Return its verdict only after the last component, or `None` without a
    /// partition if a diagonal is not finite or a slot does not fit the index.
    pub(super) fn record(
        &mut self,
        plan: &Arc<SparseSlots>,
        csc: &[f64],
        diagonal: &[f64],
    ) -> Option<bool> {
        self.clear();
        let n = diagonal.len();
        if n != plan.pattern.n
            || csc.len() != plan.pattern.row_idx.len()
            || n.max(csc.len()) >= u32::MAX as usize
            || !super::all_finite(diagonal)
        {
            return None;
        }
        self.comp.clear();
        self.comp.resize(n, NONE);
        self.parent.resize(n, 0);
        self.parent_slot.resize(n, 0);
        self.members.clear();
        self.members.reserve(n);
        self.comp_ends.clear();
        let pattern = &plan.pattern;
        let mut weak = false;
        for root in 0..n {
            if diagonal[root] <= 0. || self.comp[root] != NONE {
                continue;
            }
            let label = self.comp_ends.len() as u32 + 1;
            self.comp[root] = label;
            self.parent[root] = root as u32;
            let first = self.members.len();
            self.members.push(root as u32);
            if diagonal_only(pattern, root) {
                self.comp_ends.push(self.members.len() as u32);
                continue;
            }
            let mut extent = Extent::EMPTY;
            let mut next = first;
            while let Some(&j) = self.members.get(next) {
                let j = j as usize;
                next += 1;
                let d = diagonal[j];
                let mut branches = 0.;
                for s in pattern.col_ptr[j]..pattern.col_ptr[j + 1] {
                    let (i, v) = (pattern.row_idx[s], csc[s]);
                    if i == j {
                        continue;
                    }
                    if v > 0. {
                        extent.shunt = f64::INFINITY;
                    }
                    branches -= v;
                    if diagonal[i] > 0. && self.comp[i] == NONE && strong_branch(v, d, diagonal[i])
                    {
                        self.comp[i] = label;
                        self.parent[i] = j as u32;
                        self.parent_slot[i] = s as u32;
                        self.members.push(i as u32);
                    }
                }
                if !branches.is_finite() {
                    return None;
                }
                extent.peak = extent.peak.max(d);
                extent.shunt = extent.shunt.max((d - branches).abs());
            }
            self.comp_ends.push(self.members.len() as u32);
            weak |= self.members.len() - first > 1 && extent.weak();
        }
        self.plan = Some(plan.clone());
        Some(weak)
    }
}

#[cfg(test)]
#[path = "weak_partition_tests.rs"]
mod tests;
