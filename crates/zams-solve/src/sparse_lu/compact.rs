//! Serial HELIX schedule for factors with 16- or 32-bit slot offsets.
//! Flatten the symbolic panels once, preserving pivot order.
use super::panel::{Column, ColumnPattern};
use std::ops::Range;
use std::sync::Arc;

pub(super) const U16_SLOTS: usize = u16::MAX as usize + 1;
pub(super) const MAX_SLOTS: usize = 2 * U16_SLOTS;

// All products in a schedule use the same slot width. Keep the width
// check outside the inner product loop.
enum Products {
    U16(Scatter<u16>),
    U32(Scatter<u32>),
}

impl Products {
    fn apply(&self, c: &Header, previous: &[f64], x: &mut [f64]) {
        match self {
            Self::U16(p) => p.apply(c, previous, x),
            Self::U32(p) => p.apply(c, previous, x),
        }
    }
}

struct Scatter<I> {
    // One [first L slot, length] per U entry, in pivot order.
    lower: Vec<[I; 2]>,
    // Only the irregular prefix needs explicit destinations in x.
    destinations: Vec<I>,
}

impl<I: Copy + Into<u32>> Scatter<I> {
    fn apply(&self, c: &Header, previous: &[f64], x: &mut [f64]) {
        let start = c.update_start as usize;
        let (indexed, dense) =
            self.lower[start..start + (c.diag - c.start)].split_at(c.indexed as usize);
        let mut rows = &self.destinations[c.dst_start as usize..];
        for (u, &[start, len]) in indexed.iter().enumerate() {
            let first = start.into() as usize;
            let n = len.into() as usize;
            let (dst, rest) = rows.split_at(n);
            rows = rest;
            let v = x[u];
            for (&d, &l) in dst.iter().zip(&previous[first..first + n]) {
                x[d.into() as usize] -= l * v;
            }
        }
        if !dense.is_empty() {
            let mut tail = &mut x[c.indexed as usize..];
            // The first update finalizes the second U. Apply both
            // to each remaining row while it is in a register, with
            // separate products and subtractions in pivot order.
            let (pairs, last) = dense.as_chunks::<2>();
            for &[[m, _], [n, _]] in pairs {
                let m = m.into() as usize;
                let n = n.into() as usize;
                let ([u, v], dst) = tail.split_first_chunk_mut::<2>().unwrap();
                let a = &previous[m..m + dst.len() + 1];
                let b = &previous[n..n + dst.len()];
                *v -= a[0] * *u;
                for ((x, &l), &r) in dst.iter_mut().zip(&a[1..]).zip(b) {
                    *x -= l * *u;
                    *x -= r * *v;
                }
                tail = dst;
            }
            if let &[[m, _]] = last {
                let m = m.into() as usize;
                let (u, dst) = tail.split_first_mut().unwrap();
                let mult = &previous[m..m + dst.len()];
                for (v, &l) in dst.iter_mut().zip(mult) {
                    *v -= l * *u;
                }
            }
        }
    }
}

struct Header {
    start: usize,
    diag: usize,
    end: usize,
    // All three counts fit in u32 under the 32 * MAX_SLOTS work cap.
    update_start: u32,
    dst_start: u32,
    indexed: u32,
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
    products: Products,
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
        pack: fn(Scatter<I>) -> Products,
    ) -> Option<Self> {
        let mut cols: Vec<Header> = Vec::with_capacity(perm.len());
        let mut rows: Vec<usize> = Vec::with_capacity(fill);
        let mut sources = Vec::with_capacity(fill);
        let mut products = Vec::new();
        let mut destinations = Vec::new();
        let mut work = 0;
        let mut scratch_len = 0;
        let mut slots = vec![I::default(); perm.len()];
        for k in 0..perm.len() {
            let (c, src) = column(k);
            let start = rows.len();
            if c.rows.len() > fill - start {
                return None;
            }
            if c.rows.len() - c.diagonal - 1 > 2 {
                scratch_len = scratch_len.max(c.rows.len());
            }
            let upper = &c.rows[..c.diagonal];
            // Each sorted predecessor lower pattern is a subset of the
            // rows after its U slot. Equal lengths certify the entire suffix.
            // Scan backwards so a sparse prefix does not disqualify
            // all the dense updates at the end of a root column.
            let split = if c.rows.len() > 8 {
                upper
                    .iter()
                    .enumerate()
                    .rposition(|(d, &p)| {
                        let pred = &cols[p];
                        pred.end - pred.diag != c.rows.len() - d
                    })
                    .map_or(0, |d| d + 1)
            } else {
                upper.len()
            };
            let update_start = products.len() as u32;
            let dst_start = destinations.len() as u32;
            if split != 0 {
                for (s, &row) in c.rows.iter().enumerate() {
                    slots[row] = I::try_from(s).ok()?;
                }
            }
            for (u, &p) in upper.iter().enumerate() {
                let pred = &cols[p];
                let lower = pred.diag + 1..pred.end;
                work += lower.len();
                if work > 32 * fill {
                    return None;
                }
                // Even an empty predecessor ends before this column's
                // diagonal slot, so the first offset always fits.
                products.push([
                    I::try_from(lower.start).ok()?,
                    I::try_from(lower.len()).ok()?,
                ]);
                if u < split {
                    for m in lower {
                        let dst = slots[rows[m]];
                        debug_assert_eq!(c.rows[dst.into() as usize], rows[m]);
                        destinations.push(dst);
                    }
                }
            }
            rows.extend_from_slice(c.rows);
            sources.extend_from_slice(src);
            cols.push(Header {
                start,
                diag: start + c.diagonal,
                end: rows.len(),
                update_start,
                dst_start,
                indexed: split as u32,
            });
        }
        Some(Self {
            cols,
            rows,
            sources,
            products: pack(Scatter {
                lower: products,
                destinations,
            }),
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

    // In the serial sweeps, slice only the half being visited.
    fn entries(&self, range: Range<usize>) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.pattern.rows[range.clone()]
            .iter()
            .copied()
            .zip(self.values[range].iter().copied())
    }

    pub fn lower(&self, k: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let c = &self.pattern.cols[k];
        self.entries(c.diag + 1..c.end)
    }

    pub fn upper(&self, k: usize) -> (f64, impl Iterator<Item = (usize, f64)> + '_) {
        let c = &self.pattern.cols[k];
        (self.values[c.diag], self.entries(c.start..c.diag))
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
            if diag != 0 {
                self.pattern.products.apply(c, previous, x);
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
        assert_eq!(pattern.cols[1].indexed, 0);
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
    fn mixed_updates_match_scalar_pivot_order() {
        let rows: Vec<_> = (0..12).collect();
        let first = [0, 1, 3, 5, 9];
        let column = |diagonal| {
            let r = if diagonal == 0 { &first[..] } else { &rows };
            (ColumnPattern { rows: r, diagonal }, r)
        };
        let fill = first.len() + 11 * rows.len();
        let values: Vec<_> = (0..fill).map(|i| (i % 31) as f64 / 37.).collect();
        for pattern in [
            CompactPattern::build(&rows, fill, column, Products::U16).unwrap(),
            CompactPattern::build(&rows, fill, column, Products::U32).unwrap(),
        ] {
            for k in 2..rows.len() {
                let c = &pattern.cols[k];
                assert_eq!(c.indexed, 1);
                let mut expected = [0.7; 12];
                let mut actual = expected;
                for (u, pred) in pattern.cols[..k].iter().enumerate() {
                    let v = expected[u];
                    for m in pred.diag + 1..pred.end {
                        expected[pattern.rows[m]] -= values[m] * v;
                    }
                }
                pattern.products.apply(c, &values[..c.start], &mut actual);
                assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
            }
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
            assert_eq!(pattern.cols[1].indexed, 1);
            let destinations = match &pattern.products {
                Products::U16(p) => p.destinations.len(),
                Products::U32(p) => p.destinations.len(),
            };
            assert_eq!(destinations, first.len() - 1);
            let delta = 2_f64.powi(-27);
            let mut x = [1.; 12];
            x[0] = 1. - delta;
            pattern
                .products
                .apply(&pattern.cols[1], &[1. + delta; 11], &mut x);
            for (i, &v) in x.iter().enumerate().skip(1) {
                // A fused update would leave 2^-54 at each touched slot.
                assert_eq!(v.to_bits(), if i == 3 { 1_f64.to_bits() } else { 0 });
            }
        }
    }
}
