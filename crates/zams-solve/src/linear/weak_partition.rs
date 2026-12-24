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
                    if comp[i] > comp[j] && strong_branch(v, d, diagonal[i]) {
                        extent.holds = false;
                        return extent;
                    }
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
            let count = columns.len().div_ceil(CHUNK);
            let extent = if workers_for(workers, count, 2) == 1 {
                measure(columns)
            } else {
                chunks.clear();
                chunks.resize(count, Extent::EMPTY);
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
        if n.max(csc.len()) >= u32::MAX as usize || !diagonal.iter().all(|d| d.is_finite()) {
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
mod tests {
    use super::super::{visit_components, Matrix};
    use super::*;
    use crate::Result;

    fn plan(n: usize, entries: &[(usize, usize, f64)]) -> Result<(Arc<SparseSlots>, Vec<f64>)> {
        let mut a = Matrix::new(n);
        for &(i, j, v) in entries {
            a.add(i, j, v);
        }
        a.freeze();
        let plan = SparseSlots::analyze(&a, false)?;
        let mut csc = vec![0.; a.nnz()];
        assert!(plan.gather(&a, &mut csc));
        Ok((plan, csc))
    }

    fn slot(plan: &SparseSlots, i: usize, j: usize) -> usize {
        (plan.pattern.col_ptr[j]..plan.pattern.col_ptr[j + 1])
            .find(|&s| plan.pattern.row_idx[s] == i)
            .unwrap()
    }

    fn diagonal(plan: &SparseSlots, csc: &[f64]) -> Vec<f64> {
        plan.diagonal
            .iter()
            .map(|&s| csc.get(s).copied().unwrap_or(0.))
            .collect()
    }

    fn walk(plan: &SparseSlots, csc: &[f64]) -> bool {
        let p = &plan.pattern;
        let mut d = diagonal(plan, csc);
        let mut queue = vec![0.; d.len()];
        visit_components(
            |j| (p.col_ptr[j]..p.col_ptr[j + 1]).map(|s| (p.row_idx[s], csc[s])),
            &mut d,
            &mut queue,
            |_| true,
        )
    }

    // Two resistor chains 0-1-2 and 3-4 joined by a weak tie 2-3, and
    // a voltage constraint row without a stored diagonal.
    fn chains() -> Vec<(usize, usize, f64)> {
        let mut a = Vec::new();
        for (i, j, g) in [(0, 1, 1.), (1, 2, 2.), (3, 4, 1.), (2, 3, 1e-12)] {
            a.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -g)]);
        }
        a.extend([(0, 0, 1e-3), (4, 4, 1e-3), (0, 5, 1.), (5, 0, 1.)]);
        a
    }

    #[test]
    fn partition_hit_reproduces_the_walk_on_changed_values() -> Result<()> {
        let (plan, mut csc) = plan(6, &chains())?;
        let mut cache = ComponentPartition::default();
        assert_eq!(
            cache.partition_holds(&plan, &csc, &diagonal(&plan, &csc), 1),
            None
        );
        let d = diagonal(&plan, &csc);
        assert_eq!(cache.record(&plan, &csc, &d), Some(walk(&plan, &csc)));
        assert_eq!(cache.comp, [1, 1, 1, 2, 2, NONE]);
        assert_eq!(cache.members, [0, 1, 2, 3, 4]);
        assert_eq!(cache.comp_ends, [3, 5]);
        // Resolve or lose the ground of the second chain alone. The
        // components stay fixed, so only the verdict may change.
        for (shunt, weak) in [(1e-3, false), (0., true), (1e-11, true), (0.5, false)] {
            csc[slot(&plan, 4, 4)] = 1. + shunt;
            let d = diagonal(&plan, &csc);
            assert_eq!(walk(&plan, &csc), weak);
            assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), Some(weak));
        }
        // A positive coupling rules out reference restoration.
        csc[slot(&plan, 4, 4)] = 1.;
        csc[slot(&plan, 2, 3)] = 1e-30;
        let d = diagonal(&plan, &csc);
        assert!(!walk(&plan, &csc));
        assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), Some(false));
        Ok(())
    }

    #[test]
    fn partition_misses_when_a_discovery_edge_opens() -> Result<()> {
        let (plan, mut csc) = plan(6, &chains())?;
        let mut cache = ComponentPartition::default();
        cache.record(&plan, &csc, &diagonal(&plan, &csc));
        // Column 1 discovered row 2. The reverse edge alone is not enough.
        csc[slot(&plan, 2, 1)] = -1e-12;
        let d = diagonal(&plan, &csc);
        assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), None);
        assert_eq!(cache.record(&plan, &csc, &d), Some(walk(&plan, &csc)));
        assert_eq!(cache.comp, [1, 1, 2, 3, 3, NONE]);
        assert_eq!(
            cache.partition_holds(&plan, &csc, &d, 1),
            Some(walk(&plan, &csc))
        );
        Ok(())
    }

    #[test]
    fn partition_misses_on_non_finite_or_sign_changed_diagonals() -> Result<()> {
        let (plan, base) = plan(6, &chains())?;
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0., -0., -1.] {
            let mut cache = ComponentPartition::default();
            cache.record(&plan, &base, &diagonal(&plan, &base));
            let mut csc = base.clone();
            csc[slot(&plan, 3, 3)] = value;
            let d = diagonal(&plan, &csc);
            assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), None, "{value}");
            let recorded = cache.record(&plan, &csc, &d);
            if value.is_finite() {
                assert_eq!(recorded, Some(walk(&plan, &csc)), "{value}");
                assert_eq!(cache.comp[3], NONE);
            } else {
                // Never retain labels from an undefined positive graph.
                assert_eq!(recorded, None, "{value}");
                let d = diagonal(&plan, &base);
                assert_eq!(cache.partition_holds(&plan, &base, &d, 1), None);
            }
        }
        Ok(())
    }

    #[test]
    fn partition_misses_when_a_strong_edge_reaches_a_later_component() -> Result<()> {
        let (plan, base) = plan(6, &chains())?;
        let mut cache = ComponentPartition::default();
        cache.record(&plan, &base, &diagonal(&plan, &base));
        // An edge back to an earlier component finds a visited column.
        let mut csc = base.clone();
        csc[slot(&plan, 2, 3)] = -1.;
        let d = diagonal(&plan, &csc);
        assert_eq!(
            cache.partition_holds(&plan, &csc, &d, 1),
            Some(walk(&plan, &csc))
        );
        // The forward edge would merge both chains.
        let mut csc = base;
        csc[slot(&plan, 3, 2)] = -1.;
        let d = diagonal(&plan, &csc);
        assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), None);
        assert_eq!(cache.record(&plan, &csc, &d), Some(walk(&plan, &csc)));
        assert_eq!(cache.comp, [1, 1, 1, 1, 1, NONE]);
        Ok(())
    }

    #[test]
    fn partition_belongs_to_one_structure() -> Result<()> {
        let (first, csc) = plan(6, &chains())?;
        let (second, _) = plan(6, &chains())?;
        let d = diagonal(&first, &csc);
        let mut cache = ComponentPartition::default();
        cache.record(&first, &csc, &d);
        assert!(cache.partition_holds(&first, &csc, &d, 1).is_some());
        assert_eq!(cache.partition_holds(&second, &csc, &d, 1), None);
        Ok(())
    }

    #[test]
    fn parallel_partition_checks_match_the_serial_walk() -> Result<()> {
        // One chain across many chunks. Move the only shunt, a positive
        // coupling or an opened edge through chunk boundaries and the tail.
        let n = 41 * CHUNK + 7;
        let mut entries = Vec::new();
        for i in 1..n {
            entries.extend([(i, i, 1.), (i - 1, i - 1, 1.)]);
            entries.extend([(i, i - 1, -1.), (i - 1, i, -1.)]);
        }
        let (plan, base) = plan(n, &entries)?;
        let mut cache = ComponentPartition::default();
        assert_eq!(
            cache.record(&plan, &base, &diagonal(&plan, &base)),
            Some(true)
        );
        for at in [1, CHUNK - 1, CHUNK, 20 * CHUNK, n - 1] {
            for case in 0..3 {
                let mut csc = base.clone();
                match case {
                    0 => csc[slot(&plan, at, at)] += 1e-3,
                    1 => csc[slot(&plan, at - 1, at)] = 1e-30,
                    _ => csc[slot(&plan, at, at - 1)] = -1e-12,
                }
                let d = diagonal(&plan, &csc);
                let expected = (case != 2).then(|| walk(&plan, &csc));
                for workers in [1, 4, 12, 20] {
                    assert_eq!(
                        cache.partition_holds(&plan, &csc, &d, workers),
                        expected,
                        "at={at} case={case} workers={workers}"
                    );
                }
            }
        }
        Ok(())
    }
}
