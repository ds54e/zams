//! Serial HELIX schedule for factors with 16-bit slot offsets.
//! Flatten the symbolic panels once, preserving pivot order.
use super::{
    helix::HelixLu,
    panel::{Column, ColumnPattern},
};
use std::sync::Arc;

struct Header {
    start: usize,
    diag: usize,
    end: usize,
    products: std::ops::Range<usize>,
    dependencies: u64,
}

#[derive(Clone, Copy, Default)]
struct ColumnState {
    ratio: f64,
    upper_max: f64,
}

pub(super) struct CompactPattern {
    cols: Vec<Header>,
    rows: Vec<usize>,
    sources: Vec<usize>,
    // Absolute slots of destination, multiplier and upper entry.
    products: Vec<[u16; 3]>,
}

pub(super) struct Compact {
    pattern: Arc<CompactPattern>,
    state: Vec<ColumnState>,
    values: Vec<f64>,
}

impl CompactPattern {
    pub fn new<'a>(
        perm: &[usize],
        nnz: usize,
        column: impl Fn(usize) -> (ColumnPattern<'a>, &'a [usize]),
    ) -> Option<Self> {
        if perm.is_empty() {
            return None;
        }
        let mut cols: Vec<Header> = Vec::with_capacity(perm.len());
        let mut rows = Vec::new();
        let mut sources = Vec::new();
        let mut products = Vec::new();
        let mut slots = vec![0u16; perm.len()];
        for (k, &j) in perm.iter().enumerate() {
            let (c, src) = column(k);
            let start = rows.len();
            for (s, &row) in c.rows.iter().enumerate() {
                slots[row] = (start + s) as u16;
            }
            let first = products.len();
            let mut dependencies = if perm.len() <= 64 { 1u64 << j } else { 0 };
            for (d, &p) in c.rows[..c.diagonal].iter().enumerate() {
                let pred = &cols[p];
                let lower = pred.diag + 1..pred.end;
                if products.len() + lower.len() > 8 * nnz {
                    return None;
                }
                if perm.len() <= 64 && !lower.is_empty() {
                    dependencies |= 1u64 << perm[p];
                }
                for m in lower {
                    let dst = slots[rows[m]];
                    debug_assert_eq!(c.rows[dst as usize - start], rows[m]);
                    products.push([dst, m as u16, (start + d) as u16]);
                }
            }
            rows.extend_from_slice(c.rows);
            sources.extend_from_slice(src);
            cols.push(Header {
                start,
                diag: start + c.diagonal,
                end: rows.len(),
                products: first..products.len(),
                dependencies,
            });
        }
        Some(Self {
            cols,
            rows,
            sources,
            products,
        })
    }
}

impl Compact {
    pub fn new(pattern: &Arc<CompactPattern>) -> Self {
        Self {
            pattern: Arc::clone(pattern),
            state: vec![ColumnState::default(); pattern.cols.len()],
            values: vec![0.; pattern.rows.len()],
        }
    }

    pub fn column(&self, k: usize) -> Column<'_> {
        let c = &self.pattern.cols[k];
        Column {
            rows: &self.pattern.rows[c.start..c.end],
            values: &self.values[c.start..c.end],
            diagonal: c.diag - c.start,
        }
    }

    pub fn numeric(
        &mut self,
        input: &[f64],
        mut dirty: u64,
        perm: &[usize],
        changed: &mut [bool],
    ) -> (f64, u64) {
        let x = &mut self.values;
        let mut ratio = 1_f64;
        let mut updated = 0;
        let mut any_lower_changed = false;
        for ((c, state), &j) in self.pattern.cols.iter().zip(&mut self.state).zip(perm) {
            // Each column reads its input flag and its direct predecessors'
            // L-change flags. Replace the input flag in pivot order.
            let update = if perm.len() <= 64 {
                c.dependencies & dirty != 0
            } else {
                changed[j]
                    || (any_lower_changed
                        && self.pattern.rows[c.start..c.diag]
                            .iter()
                            .any(|&k| changed[perm[k]]))
            };
            if update {
                updated += 1;
                if c.end == c.start + 1 {
                    changed[j] = false;
                    state.ratio = super::factor_singleton(
                        &mut x[c.start],
                        input[self.pattern.sources[c.start]],
                    );
                    if state.ratio == 0. {
                        return (0., updated);
                    }
                    continue; // Ratio one, upper_max stays zero.
                }
                let old = super::short_lower(&x[c.diag + 1..c.end]);
                for (v, &s) in x[c.start..c.end]
                    .iter_mut()
                    .zip(&self.pattern.sources[c.start..c.end])
                {
                    *v = input[s];
                }
                for &[dst, m, u] in &self.pattern.products[c.products.clone()] {
                    x[dst as usize] -= x[m as usize] * x[u as usize];
                }
                state.upper_max = super::max_abs(0., x[c.start..c.diag].iter().copied());
                state.ratio = super::normalize_lower(x[c.diag], &mut x[c.diag + 1..c.end]);
                if !state.upper_max.is_finite() || state.ratio == 0. {
                    return (0., updated);
                }
                let propagate = old.is_none() || old != super::short_lower(&x[c.diag + 1..c.end]);
                if perm.len() <= 64 {
                    if propagate {
                        dirty |= 1 << j;
                    } else {
                        dirty &= !(1 << j);
                    }
                } else {
                    changed[j] = propagate;
                    any_lower_changed |= propagate;
                }
            }
            ratio = ratio.min(state.ratio);
        }
        (ratio, updated)
    }

    pub fn rank_warning(&self, n: usize) -> bool {
        let limit = super::pivot_warning_threshold(n);
        self.pattern
            .cols
            .iter()
            .zip(&self.state)
            .any(|(c, state)| self.values[c.diag].abs() <= limit * state.upper_max)
    }

    pub fn solve(&self, lu: &HelixLu, ends: &[usize], rhs: &[f64], work: &mut [f64]) {
        for (v, &i) in work.iter_mut().zip(&lu.symbolic.row_perm) {
            *v = rhs[i] * lu.row_scale[i];
        }
        // The schedule excludes segmented coupling rows.
        // Visit solved columns in descending order, as in SolvePlan::dense.
        for (id, &end) in ends.iter().enumerate().rev() {
            let first = if id == 0 { 0 } else { ends[id - 1] };
            for k in first..end {
                let v = work[k];
                if v != 0. {
                    let c = &self.pattern.cols[k];
                    let lower = c.diag + 1..c.end;
                    for (&i, &l) in self.pattern.rows[lower.clone()]
                        .iter()
                        .zip(&self.values[lower])
                    {
                        work[i] -= l * v;
                    }
                }
            }
            for k in (first..end).rev() {
                let c = &self.pattern.cols[k];
                let v = work[k] / self.values[c.diag];
                work[k] = v;
                if v != 0. {
                    let upper = c.start..c.diag;
                    for (&i, &u) in self.pattern.rows[upper.clone()]
                        .iter()
                        .zip(&self.values[upper])
                    {
                        work[i] -= u * v;
                    }
                    for &(i, s) in &lu.symbolic.off_block[k] {
                        work[i] -= lu.input[s] * v;
                    }
                }
            }
        }
    }
}
