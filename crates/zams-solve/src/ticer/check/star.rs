//! Exact one-pivot Schur check before a sampled candidate mutates its graph.
use super::{series, Edge, Y};
use crate::complex::ComplexSum;
use crate::ticer::{Branch, Graph, MAX_STAR, NONE};
use std::collections::HashMap;

#[derive(Clone, Copy)]
pub(in crate::ticer) struct Limit {
    pub omega: f64,
    pub rtol: f64,
}

// Blocks read the same full-network diagonals, including incident edges
// owned by other blocks. Only changes in this sweep are private. Rebuild
// from the merged graph before sweeping the cut vertices.
pub(in crate::ticer) struct Diagonals {
    limit: Limit,
    rows: Vec<ComplexSum>,
}

impl Limit {
    pub fn diagonals(self, nodes: usize, edges: impl Iterator<Item = Edge>) -> Diagonals {
        let mut rows = vec![ComplexSum::default(); nodes];
        for (i, j, b) in edges {
            let y = self.admittance(b);
            rows[i as usize].add(y);
            rows[j as usize].add(y);
        }
        Diagonals { limit: self, rows }
    }

    fn admittance(self, b: Branch) -> Y {
        Y::new(b.g, self.omega * b.c)
    }
}

pub(in crate::ticer) struct Star<'a> {
    initial: &'a Diagonals,
    changed: HashMap<u32, ComplexSum>,
    pub rejected: bool,
    pub max_relative_error: f64,
}

impl<'a> Star<'a> {
    pub fn new(initial: &'a Diagonals) -> Self {
        Self {
            initial,
            changed: HashMap::new(),
            rejected: false,
            max_relative_error: 0.,
        }
    }

    pub fn accept(
        &mut self,
        graph: &Graph,
        ground: Option<u32>,
        star: &[(u32, Branch)],
        updates: &[(u32, Edge)],
    ) -> bool {
        let limit = self.initial.limit;
        let mut arms = [Y::default(); MAX_STAR];
        let mut pivot = Y::default();
        let mut exact = [ComplexSum::default(); MAX_STAR];
        let mut next = [ComplexSum::default(); MAX_STAR];
        for (k, &(i, b)) in star.iter().enumerate() {
            arms[k] = limit.admittance(b);
            pivot += arms[k];
            // Retain small loads when the removed spoke dominates a row.
            let mut other = *self
                .changed
                .get(&i)
                .unwrap_or(&self.initial.rows[i as usize]);
            other.add(arms[k] * -1.);
            exact[k] = other;
            next[k] = other;
        }
        let mut worst = [0_f64; MAX_STAR];
        let mut pairs = updates.iter();
        for left in 0..star.len() {
            for right in left + 1..star.len() {
                let &(slot, (i, j, replacement)) = pairs.next().unwrap();
                debug_assert_eq!((i, j), (star[left].0, star[right].0));
                let old = if slot == NONE {
                    Y::default()
                } else {
                    limit.admittance(graph.links[slot as usize].edge.2)
                };
                let fill = series(arms[left], arms[right], pivot);
                let new = limit.admittance(replacement);
                let error = ((old + fill) - new).abs();
                if !error.is_finite() {
                    return false;
                }
                for k in [left, right] {
                    exact[k].add(fill);
                    next[k].add(old * -1.);
                    next[k].add(new);
                    // Ground contributes to the diagonal only. Check each
                    // mutual in both rows to enforce the smaller scale.
                    if Some(i) != ground && Some(j) != ground {
                        worst[k] = worst[k].max(error);
                    }
                }
            }
        }
        let mut pivot_error = 0_f64;
        for (k, &(i, _)) in star.iter().enumerate() {
            if Some(i) == ground {
                continue;
            }
            let scale = exact[k].value().abs();
            let diagonal = exact[k].difference(next[k]).abs();
            let error = worst[k].max(diagonal);
            // Never inflate a weak endpoint with an absolute tolerance floor.
            if !scale.is_finite() || !diagonal.is_finite() || (error > 0. && !scale.is_normal()) {
                return false;
            }
            if error > 0. {
                pivot_error = pivot_error.max(error / scale);
                if pivot_error > limit.rtol {
                    return false;
                }
            }
        }
        // A later row can reject the entire pivot. Publish only after all pass.
        self.max_relative_error = self.max_relative_error.max(pivot_error);
        for (k, &(i, _)) in star.iter().enumerate() {
            if Some(i) != ground {
                self.changed.insert(i, next[k]);
            }
        }
        true
    }
}
