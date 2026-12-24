//! Serial HELIX schedule for factors with 16- or 32-bit slot offsets.
//! Flatten the symbolic panels once, preserving pivot order.
use super::panel::{Column, ColumnPattern};
use std::sync::Arc;

pub(super) const U16_SLOTS: usize = u16::MAX as usize + 1;
pub(super) const MAX_SLOTS: usize = 2 * U16_SLOTS;

// All products in a schedule use the same slot width. Keep the width
// check outside the inner product loop.
enum Products {
    U16(Vec<[u16; 3]>),
    U32(Vec<[u32; 3]>),
}

impl Products {
    fn apply(&self, range: std::ops::Range<usize>, previous: &[f64], x: &mut [f64]) {
        fn subtract<I: Copy + Into<u32>>(products: &[[I; 3]], previous: &[f64], x: &mut [f64]) {
            for &[dst, m, u] in products {
                x[dst.into() as usize] -= previous[m.into() as usize] * x[u.into() as usize];
            }
        }
        match self {
            Self::U16(p) => subtract(&p[range], previous, x),
            Self::U32(p) => subtract(&p[range], previous, x),
        }
    }
}

enum Updates {
    Indexed(std::ops::Range<usize>),
    Dense(std::ops::Range<usize>),
}

struct Header {
    start: usize,
    diag: usize,
    end: usize,
    updates: Updates,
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
    // Destination and U are local to the current column so it can be
    // factored in scratch. The L multiplier is absolute in earlier columns.
    products: Products,
    // For a dense suffix, one absolute L offset replaces all its triples.
    dense_lower: Vec<usize>,
    scratch_len: usize,
}

// Partial updates visit set bits in pivot order. Retain the ratio and
// rank diagnostics for skipped pivots, including completely clean words.
#[derive(Clone, Copy, Default)]
struct PivotWord {
    dirty: u64,
    warnings: u64,
    minimum: f64,
}

pub(super) struct Compact {
    pattern: Arc<CompactPattern>,
    state: Vec<ColumnState>,
    values: Vec<f64>,
    column_scratch: Vec<f64>,
    // Unreached +0 divided by a finite pivot, in output column order.
    pub(super) zero_solution: Vec<f64>,
    words: Vec<PivotWord>,
    // One bit per dirty PivotWord. A successor can set a later bit
    // while the current word is being eliminated.
    pending: Vec<u64>,
    minimum: f64,
}

impl CompactPattern {
    pub fn new<'a>(
        perm: &[usize],
        fill: usize,
        column: impl Fn(usize) -> (ColumnPattern<'a>, &'a [usize]),
    ) -> Option<Self> {
        if perm.is_empty() || fill > MAX_SLOTS {
            return None;
        }
        if fill <= U16_SLOTS {
            Self::build(perm, fill, column, Products::U16)
        } else {
            Self::build(perm, fill, column, Products::U32)
        }
    }

    #[cfg(test)]
    pub fn uses_u32(&self) -> bool {
        matches!(self.products, Products::U32(_))
    }

    fn build<'a, I: Copy + Default + TryFrom<usize> + Into<u32>>(
        perm: &[usize],
        fill: usize,
        column: impl Fn(usize) -> (ColumnPattern<'a>, &'a [usize]),
        pack: fn(Vec<[I; 3]>) -> Products,
    ) -> Option<Self> {
        let mut cols: Vec<Header> = Vec::with_capacity(perm.len());
        let mut rows: Vec<usize> = Vec::with_capacity(fill);
        let mut sources = Vec::with_capacity(fill);
        let mut products = Vec::new();
        let mut dense_lower = Vec::new();
        let mut work = 0;
        let mut scratch_len = 0;
        let mut slots = vec![I::default(); perm.len()];
        for k in 0..perm.len() {
            let (c, src) = column(k);
            let start = rows.len();
            // The exclusive end stays usize. Only slots strictly below
            // it are stored in the product triples.
            if c.rows.len() > fill - start {
                return None;
            }
            if c.rows.len() - c.diagonal - 1 > 2 {
                scratch_len = scratch_len.max(c.rows.len());
            }
            let upper = &c.rows[..c.diagonal];
            // Each sorted predecessor lower pattern is a subset of the
            // rows after its U slot. Equal lengths certify the entire suffix.
            // Keep short and irregular columns on the flat indexed path.
            let dense = c.rows.len() > 8
                && !upper.is_empty()
                && upper.iter().enumerate().all(|(d, &p)| {
                    let pred = &cols[p];
                    pred.end - pred.diag == c.rows.len() - d
                });
            let updates = if dense {
                let first = dense_lower.len();
                for &p in upper {
                    let pred = &cols[p];
                    dense_lower.push(pred.diag + 1);
                    work += pred.end - pred.diag - 1;
                }
                if work > 32 * fill {
                    return None;
                }
                Updates::Dense(first..dense_lower.len())
            } else {
                for (s, &row) in c.rows.iter().enumerate() {
                    slots[row] = I::try_from(s).ok()?;
                }
                let first = products.len();
                for (d, &p) in upper.iter().enumerate() {
                    let pred = &cols[p];
                    let lower = pred.diag + 1..pred.end;
                    work += lower.len();
                    if work > 32 * fill {
                        return None;
                    }
                    let u = I::try_from(d).ok()?;
                    for m in lower {
                        let dst = slots[rows[m]];
                        debug_assert_eq!(c.rows[dst.into() as usize], rows[m]);
                        products.push([dst, I::try_from(m).ok()?, u]);
                    }
                }
                Updates::Indexed(first..products.len())
            };
            rows.extend_from_slice(c.rows);
            sources.extend_from_slice(src);
            cols.push(Header {
                start,
                diag: start + c.diagonal,
                end: rows.len(),
                updates,
            });
        }
        Some(Self {
            cols,
            rows,
            sources,
            products: pack(products),
            dense_lower,
            scratch_len,
        })
    }
}

impl Compact {
    pub fn new(pattern: &Arc<CompactPattern>) -> Self {
        Self {
            pattern: Arc::clone(pattern),
            state: vec![ColumnState::default(); pattern.cols.len()],
            values: vec![0.; pattern.rows.len()],
            column_scratch: vec![0.; pattern.scratch_len],
            zero_solution: if pattern.cols.len() >= super::solve_plan::SPARSE_MIN {
                vec![0.; pattern.cols.len()]
            } else {
                Vec::new()
            },
            words: vec![PivotWord::default(); pattern.cols.len().div_ceil(64)],
            pending: vec![0; pattern.cols.len().div_ceil(4096)],
            minimum: 1.,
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

    pub fn mark(&mut self, k: usize) {
        let word = k / 64;
        self.words[word].dirty |= 1 << (k % 64);
        self.pending[word / 64] |= 1 << (word % 64);
    }

    fn next_dirty(&mut self, group: &mut usize) -> Option<usize> {
        while let Some(mask) = self.pending.get_mut(*group) {
            if *mask != 0 {
                let word = *group * 64 + mask.trailing_zeros() as usize;
                *mask &= *mask - 1;
                return Some(word);
            }
            *group += 1;
        }
        None
    }

    pub fn numeric(
        &mut self,
        input: &[f64],
        partial: bool,
        successors: &[Vec<usize>],
        perm: &[usize],
        root: &std::ops::Range<usize>,
        root_updated: &mut usize,
    ) -> (f64, u64, Option<usize>) {
        let mut ratio = if partial { self.minimum } else { 1. };
        let mut rescan_words = false;
        let mut updated = 0;
        let limit = super::pivot_warning_threshold(self.state.len());
        let mut group = 0;
        let mut all = 0..self.words.len();
        while let Some(word) = if partial {
            self.next_dirty(&mut group)
        } else {
            all.next()
        } {
            let first = word * 64;
            let end = (first + 64).min(self.state.len());
            let mut current = self.words[word];
            if !partial {
                current.dirty = u64::MAX >> (64 - (end - first));
                current.minimum = 1.;
            }
            let mut rescan = false;
            while current.dirty != 0 {
                let local = current.dirty.trailing_zeros();
                let k = first + local as usize;
                let bit = 1_u64 << local;
                current.dirty ^= bit;
                updated += 1;
                *root_updated += usize::from(root.contains(&k));
                let (state, pivot, propagate) = self.factor_column(k, input, partial);
                let old = std::mem::replace(&mut self.state[k], state).ratio;
                if !state.upper_max.is_finite() || state.ratio == 0. {
                    self.words.fill(PivotWord::default());
                    self.pending.fill(0);
                    return (0., updated, Some(k));
                }
                if !self.zero_solution.is_empty() {
                    // Both equilibration scales are positive. Refresh only
                    // the pivots actually recomputed by a partial pass.
                    self.zero_solution[perm[k]] =
                        0_f64.copysign(self.values[self.pattern.cols[k].diag]);
                }
                let warn = pivot <= limit * state.upper_max;
                current.warnings = (current.warnings & !bit) | (u64::from(warn) << local);
                if propagate {
                    for &s in &successors[k] {
                        // Successors are later pivots. Keep same-word marks
                        // visible to this scan before writing the word back.
                        debug_assert!(s > k);
                        if s < end {
                            current.dirty |= 1 << (s % 64);
                        } else {
                            self.mark(s);
                        }
                    }
                }
                rescan |= partial && old == current.minimum && state.ratio > current.minimum;
                current.minimum = current.minimum.min(state.ratio);
            }
            if rescan {
                current.minimum = self.state[first..end]
                    .iter()
                    .fold(1_f64, |m, s| m.min(s.ratio));
            }
            rescan_words |= partial && self.words[word].minimum == ratio && current.minimum > ratio;
            self.words[word] = current;
            ratio = ratio.min(current.minimum);
        }
        // Only raising a previous minimum can expose a clean runner-up.
        if rescan_words {
            ratio = self.words.iter().fold(1_f64, |m, w| m.min(w.minimum));
        }
        self.minimum = ratio;
        (ratio, updated, None)
    }

    fn factor_column(
        &mut self,
        k: usize,
        input: &[f64],
        partial: bool,
    ) -> (ColumnState, f64, bool) {
        let c = &self.pattern.cols[k];
        if c.end == c.start + 1 {
            let pivot = input[self.pattern.sources[c.start]];
            let ratio = super::factor_singleton(&mut self.values[c.start], pivot);
            return (
                ColumnState {
                    ratio,
                    upper_max: 0.,
                },
                pivot.abs(),
                false,
            );
        }

        let (previous, tail) = self.values.split_at_mut(c.start);
        let column = &mut tail[..c.end - c.start];
        let diag = c.diag - c.start;
        let lower = diag + 1;
        let factor = |x: &mut [f64]| {
            for (v, &s) in x.iter_mut().zip(&self.pattern.sources[c.start..c.end]) {
                *v = input[s];
            }
            match &c.updates {
                Updates::Indexed(range) => self.pattern.products.apply(range.clone(), previous, x),
                Updates::Dense(range) => {
                    let mut tail = &mut x[..];
                    for &m in &self.pattern.dense_lower[range.clone()] {
                        // Earlier updates have finalized this U. Keep each
                        // multiply and subtraction separately rounded.
                        let (u, dst) = tail.split_first_mut().unwrap();
                        let mult = &previous[m..m + dst.len()];
                        for (v, &l) in dst.iter_mut().zip(mult) {
                            *v -= l * *u;
                        }
                        tail = dst;
                    }
                }
            }
            let (upper, rest) = x.split_at_mut(diag);
            let (pivot, lower) = rest.split_first_mut().unwrap();
            let upper_max = super::max_abs(0., upper.iter().copied());
            let ratio = super::normalize_lower(*pivot, lower);
            (ColumnState { ratio, upper_max }, pivot.abs())
        };
        // Full passes need no snapshots. For partial passes keep up to
        // two old multipliers in registers. For longer L columns leave
        // the old bits in place until the new column is normalized.
        if !partial || lower == column.len() {
            let (state, pivot) = factor(column);
            (state, pivot, false)
        } else if let Some(bits) = super::short_lower(&column[lower..]) {
            let (state, pivot) = factor(column);
            (
                state,
                pivot,
                super::short_lower(&column[lower..]) != Some(bits),
            )
        } else {
            let next = &mut self.column_scratch[..column.len()];
            let (state, pivot) = factor(next);
            let differs = !super::same_stamp(&column[lower..], &next[lower..]);
            let end = if differs { column.len() } else { lower };
            column[..end].copy_from_slice(&next[..end]);
            (state, pivot, differs)
        }
    }

    pub fn rank_warning(&self, n: usize) -> bool {
        if n == self.state.len() {
            return self.words.iter().any(|w| w.warnings != 0);
        }
        // A Schur check can supply the larger, unreduced dimension.
        let limit = super::pivot_warning_threshold(n);
        self.pattern
            .cols
            .iter()
            .zip(&self.state)
            .any(|(c, state)| self.values[c.diag].abs() <= limit * state.upper_max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dense_suffix_rounds_products_before_subtraction() {
        let rows: Vec<_> = (0..12).collect();
        let pattern = CompactPattern::new(&rows, 144, |diagonal| {
            (
                ColumnPattern {
                    rows: &rows,
                    diagonal,
                },
                &rows,
            )
        })
        .unwrap();
        assert!(matches!(pattern.cols[1].updates, Updates::Dense(_)));
        let mut factor = Compact::new(&Arc::new(pattern));
        let delta = 2_f64.powi(-27);
        factor.values[..12].fill(1. + delta);
        let mut input = [1.; 12];
        input[0] = 1. - delta;
        input[1] = 2.;
        for partial in [false, true] {
            factor.factor_column(1, &input, partial);
            let col = factor.column(1);
            assert_eq!(col.values[1], 1.);
            // A fused update would leave 2^-54 in each lower slot.
            assert!(col.values[2..].iter().all(|v| v.to_bits() == 0));
        }
    }

    #[test]
    fn axpy_runs_split_at_gaps_and_round_products_before_subtraction() {
        let perm: Vec<_> = (0..12).collect();
        let first = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11];
        let column = |k: usize| {
            let rows = match k {
                0 => &first[..],
                1 => &perm[..],
                _ => &perm[k..=k],
            };
            (
                ColumnPattern {
                    rows,
                    diagonal: usize::from(k == 1),
                },
                rows,
            )
        };
        let fill = first.len() + perm.len() + 10;
        for pattern in [
            CompactPattern::build(&perm, fill, column, Products::U16).unwrap(),
            CompactPattern::build(&perm, fill, column, Products::U32).unwrap(),
        ] {
            let Updates::Indexed(products) = &pattern.cols[1].updates else {
                panic!("the gap requires indexed updates");
            };
            assert_eq!(products.len(), first.len() - 1);
            let delta = 2_f64.powi(-27);
            let mut x = [1.; 12];
            x[0] = 1. - delta;
            pattern
                .products
                .apply(products.clone(), &[1. + delta; 11], &mut x);
            for (i, &v) in x.iter().enumerate().skip(1) {
                // A fused update would leave 2^-54 at each touched slot.
                assert_eq!(v.to_bits(), if i == 3 { 1_f64.to_bits() } else { 0 });
            }
        }
    }
}
