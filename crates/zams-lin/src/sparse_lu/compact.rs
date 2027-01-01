//! Serial HELIX schedule for factors with 16- or 32-bit slot offsets.
//! Flatten the symbolic panels once, preserving pivot order.
pub(super) mod tile;

use super::panel::{Column, ColumnPattern};
use std::ops::Range;
use std::sync::Arc;

pub const U16_SLOTS: usize = u16::MAX as usize + 1;
pub const MAX_SLOTS: usize = 2 * U16_SLOTS;

const COLUMN_SLOTS: usize = u8::MAX as usize + 1;
const TILE_ROWS: usize = 8;
const MIN_DENSE_UPPER: usize = 6;

// All products in a schedule use the same slot width. Keep the width
// check outside the inner product loop.
enum Products {
    U16(Scatter<u16>),
    U32(Scatter<u32>),
}

impl Products {
    // Keep dispatch in both numeric loops. Sharing an out-of-line apply
    // across the two schedules penalizes small unstaged factors.
    #[inline(always)]
    fn apply(&self, c: &Header, previous: &[f64], x: &mut [f64]) {
        match self {
            Self::U16(p) => p.apply(c, previous, x),
            Self::U32(p) => p.apply(c, previous, x),
        }
    }
}

// One broadcast and four consecutive L multipliers. Byte offsets let the
// compiler prove all accesses to a 256-entry column workspace are in bounds.
struct Scatter4 {
    first: u16,
    pivot: u8,
    rows: [u8; 4],
}

impl Scatter4 {
    #[inline(always)]
    fn run(groups: &[Self], previous: &[f64], x: &mut [f64; COLUMN_SLOTS]) {
        for group in groups {
            group.apply(previous, x);
        }
    }

    #[inline(always)]
    fn apply(&self, previous: &[f64], x: &mut [f64; COLUMN_SLOTS]) {
        let v = x[self.pivot as usize];
        let slot = self.first as usize;
        let l = previous[slot..slot + 4].first_chunk::<4>().unwrap();
        // Gather before scattering. A short group repeats its first real
        // destination in the unused leading lanes. Only the last store to
        // that row survives, with exactly its own rounded product.
        let mut y = self.rows.map(|row| x[row as usize]);
        for i in 0..4 {
            y[i] -= l[i] * v;
        }
        for (&row, value) in self.rows.iter().zip(y) {
            x[row as usize] = value;
        }
    }
}

// Two adjacent U entries in the target column. The first L column
// reaches the second pivot, then both L columns have the same row list.
// Ordinary four-lane groups up to "before" must run before this panel.
struct ScatterPair {
    before: u32,
    first: u16,
    second: u16,
    pivot: u8,
    len: u8,
}

#[derive(Default)]
struct Packed {
    groups: Vec<Scatter4>,
    pairs: Vec<ScatterPair>,
    rows: Vec<u8>,
}

impl Packed {
    fn push(
        &mut self,
        upper: &[usize],
        cols: &[Header],
        rows: &[usize],
        slots: &[impl Copy + Into<u32>],
    ) {
        let mut u = 0;
        while u < upper.len() {
            let pred = &cols[upper[u]];
            let lower = pred.diag + 1..pred.end;
            // Enough shared rows to amortize switching kernels. The two
            // predecessor columns need not be adjacent in the factor.
            if lower.len() >= 5 && u + 1 < upper.len() && rows[lower.start] == upper[u + 1] {
                let next = &cols[upper[u + 1]];
                let shared = &rows[lower.start + 1..lower.end];
                if shared == &rows[next.diag + 1..next.end] {
                    self.pairs.push(ScatterPair {
                        before: self.groups.len() as u32,
                        first: lower.start as u16,
                        second: (next.diag + 1) as u16,
                        pivot: u as u8,
                        len: shared.len() as u8,
                    });
                    self.rows
                        .extend(shared.iter().map(|&i| slots[i].into() as u8));
                    u += 2;
                    continue;
                }
            }
            for start in lower.clone().step_by(4) {
                let first = (start + 4).min(lower.end) - 4;
                self.groups.push(Scatter4 {
                    first: first as u16,
                    pivot: u as u8,
                    rows: std::array::from_fn(|j| slots[rows[start.max(first + j)]].into() as u8),
                });
            }
            u += 1;
        }
    }

    #[inline(never)]
    fn apply(&self, c: &Header, previous: &[f64], x: &mut [f64; COLUMN_SLOTS]) {
        let mut first = c.groups.start as usize;
        let mut rows = &self.rows[c.pair_row as usize..];
        for pair in &self.pairs[c.pairs.start as usize..c.pairs.end as usize] {
            let end = pair.before as usize;
            if first != end {
                Scatter4::run(&self.groups[first..end], previous, x);
            }
            first = end;
            let n = pair.len as usize;
            let p = pair.pivot as usize;
            let i = pair.first as usize;
            let j = pair.second as usize;
            let a = &previous[i..i + 1 + n];
            let b = &previous[j..j + n];
            let v = x[p];
            let w = x[p + 1] - a[0] * v;
            x[p + 1] = w;
            // Even a zero pivot coefficient contributes during elimination.
            // Reuse the destination, keeping both subtractions in pivot order.
            let (dst, rest) = rows.split_at(n);
            rows = rest;
            for (i, &row) in dst.iter().enumerate() {
                let y = &mut x[row as usize];
                *y -= a[1 + i] * v;
                *y -= b[i] * w;
            }
        }
        Scatter4::run(&self.groups[first..c.groups.end as usize], previous, x);
    }
}

struct Scatter<I> {
    packed: Packed,
    // One [first L slot, length] per irregular U entry, in pivot order.
    lower: Vec<[I; 2]>,
    destinations: Vec<I>,
    // Dense suffix: four first L slots per tile. The column length
    // determines how many lanes are live in the last tile.
    tiles: Vec<[I; 4]>,
    scalar: bool,
}

impl<I: Copy + Into<u32>> Scatter<I> {
    fn use_scalar(&mut self, cols: &mut [Header], rows: &[usize])
    where
        I: Default + TryFrom<usize>,
    {
        // Recreate prefix maps from symbolic rows, independent of the packed
        // groups. The original slot-width and work bounds still apply.
        let slot = |i| I::try_from(i).ok().expect("validated compact slot");
        let mut slots = vec![I::default(); cols.len()];
        self.lower.clear();
        self.destinations.clear();
        for k in 0..cols.len() {
            let (previous, tail) = cols.split_at_mut(k);
            let c = &mut tail[0];
            c.update_start = self.lower.len() as u32;
            c.dst_start = self.destinations.len() as u32;
            for (i, &row) in rows[c.start..c.end].iter().enumerate() {
                slots[row] = slot(i);
            }
            for &p in &rows[c.start..c.start + c.indexed as usize] {
                let pred = &previous[p];
                let lower = pred.diag + 1..pred.end;
                self.lower.push([slot(lower.start), slot(lower.len())]);
                self.destinations
                    .extend(rows[lower].iter().map(|&r| slots[r]));
            }
        }
        self.scalar = true;
    }

    #[inline(always)]
    fn apply(&self, c: &Header, previous: &[f64], x: &mut [f64]) {
        let count = c.indexed as usize;
        let dense = c.diag - c.start - count;
        let indexed = || {
            let start = c.update_start as usize;
            (
                &self.lower[start..start + count],
                &self.destinations[c.dst_start as usize..],
            )
        };
        if self.scalar {
            let (indexed, mut rows) = indexed();
            let x = &mut x[..c.end - c.start];
            // Same compact slots, one predecessor at a time.
            for (u, &[start, len]) in indexed.iter().enumerate() {
                let first = start.into() as usize;
                let n = len.into() as usize;
                let v = x[u];
                for (&d, &l) in rows[..n].iter().zip(&previous[first..first + n]) {
                    x[d.into() as usize] -= l * v;
                }
                rows = &rows[n..];
            }
            let slots = self.tiles[c.tile_start as usize..].as_flattened();
            for (i, &m) in slots[..dense].iter().enumerate() {
                let u = i + indexed.len();
                let v = x[u];
                for (dst, &l) in x[u + 1..].iter_mut().zip(&previous[m.into() as usize..]) {
                    *dst -= l * v;
                }
            }
            return;
        }
        if c.kind == Prefix::Band {
            let (indexed, _) = indexed();
            let mut tail = &mut x[..];
            for &[start, len] in indexed {
                let (v, dst) = tail.split_first_mut().unwrap();
                let first = start.into() as usize;
                let n = len.into() as usize;
                for (y, &l) in dst[..n].iter_mut().zip(&previous[first..first + n]) {
                    *y -= l * *v;
                }
                tail = dst;
            }
        } else if c.packed() {
            self.packed
                .apply(c, previous, x.first_chunk_mut::<COLUMN_SLOTS>().unwrap());
        } else {
            let (indexed, mut rows) = indexed();
            for (u, &[start, len]) in indexed.iter().enumerate() {
                let first = start.into() as usize;
                let n = len.into() as usize;
                let (dst, rest) = rows.split_at(n);
                rows = rest;
                let v = x[u];
                // The destinations increase strictly within this product.
                // Expose independent updates without combining any pivots.
                let (groups, rem) = dst.as_chunks::<4>();
                let (multipliers, tail) = previous[first..first + n].as_chunks::<4>();
                for (indices, mult) in groups.iter().zip(multipliers) {
                    for j in 0..4 {
                        x[indices[j].into() as usize] -= mult[j] * v;
                    }
                }
                for (&d, &l) in rem.iter().zip(tail) {
                    x[d.into() as usize] -= l * v;
                }
            }
        }
        if dense != 0 {
            self.dense(
                c.tile_start,
                dense,
                previous,
                &mut x[count..c.end - c.start],
            );
        }
    }

    // Keep the register-heavy rectangular update out of the indexed loop.
    #[inline(never)]
    fn dense(&self, tile_start: u16, dense: usize, previous: &[f64], mut tail: &mut [f64]) {
        let tiles = &self.tiles[tile_start as usize..];
        let (full, rest) = tiles.split_at(dense / 4);
        for &slots in full {
            let (u, dst) = tail.split_first_chunk_mut::<4>().unwrap();
            let [a, b, c, d] = std::array::from_fn(|i| {
                let start = slots[i].into() as usize;
                &previous[start..start + dst.len() + 3 - i]
            });
            tile::lower::<false>(u, a, b, c);
            tile::update(dst, [&a[3..], &b[2..], &c[1..], d], *u);
            tail = dst;
        }
        if dense & 2 != 0 {
            let m = rest[0][0].into() as usize;
            let n = rest[0][1].into() as usize;
            let ([u, v], dst) = tail.split_first_chunk_mut::<2>().unwrap();
            let a = &previous[m..m + dst.len() + 1];
            let b = &previous[n..n + dst.len()];
            *v -= a[0] * *u;
            for ((x, &l), &r) in dst.iter_mut().zip(&a[1..]).zip(b) {
                let mut acc = *x;
                acc -= l * *u;
                acc -= r * *v;
                *x = acc;
            }
            tail = dst;
        }
        if dense & 1 != 0 {
            let m = rest[0][dense & 2].into() as usize;
            let (u, dst) = tail.split_first_mut().unwrap();
            let mult = &previous[m..m + dst.len()];
            for (v, &l) in dst.iter_mut().zip(mult) {
                *v -= l * *u;
            }
        }
    }
}

#[derive(PartialEq, Clone, Copy)]
enum Prefix {
    Indexed,
    Band,
    Packed,
}

struct Header {
    start: usize,
    diag: usize,
    end: usize,
    // The slot and product caps also bound the number of successor masks.
    update_start: u32,
    dst_start: u32,
    indexed: u16,
    tile_start: u16,
    mask_end: u32,
    groups: Range<u32>,
    // At most one pair per two U slots in a 16-bit factor.
    pairs: Range<u16>,
    pair_row: u32,
    kind: Prefix,
    group: bool,
}

impl Header {
    fn packed(&self) -> bool {
        self.kind == Prefix::Packed
    }
}

#[derive(Clone, Copy, Default)]
struct ColumnState {
    ratio: f64,
    upper_max: f64,
}

#[derive(Clone, Copy, PartialEq)]
enum Lower {
    Single,
    Dense,
    Pair,
    Tile,
    DenseTile,
}

#[derive(Clone, Copy, PartialEq)]
enum Upper {
    Single,
    Tile,
    TileWithScatter,
}

// One small header for both triangular sweeps. The diagonal is an
// absolute factor offset. All relative lengths fit in the row width.
struct Sweep {
    diag: u32,
    off_start: u32,
    off_end: u32,
    lower: u16,
    upper: u16,
    dense_upper: u16,
    forward: Lower,
    backward: Upper,
}

impl Sweep {
    fn couplings(&self) -> Range<usize> {
        self.off_start as usize..self.off_end as usize
    }
}

pub struct CompactPattern {
    // Only the serial sweeps stream these narrow indices. General Column
    // views retain native row numbers for pivot checks, packing and transpose.
    sweep: Vec<Sweep>,
    indices: Vec<u16>,
    // Couplings follow the same column order as the sweeps. Per-solve
    // reads need neither the CSC slots nor the per-column allocation.
    off_rows: Vec<u16>,
    off_sources: Vec<u32>,
    // For each pivot, one (word, bits) per distinct successor word.
    masks: Vec<(usize, u64)>,
    cols: Vec<Header>,
    rows: Vec<usize>,
    sources: Vec<u32>,
    products: Products,
    scratch_len: usize,
    stage_rows: usize,
}

// Partial updates visit set bits in pivot order. Retain the ratio and
// rank diagnostics for skipped pivots, including completely clean words.
#[derive(Clone, Copy, Default)]
struct PivotWord {
    dirty: u64,
    warnings: u64,
    minimum: f64,
}

pub struct Compact {
    pattern: Arc<CompactPattern>,
    state: Vec<ColumnState>,
    values: Vec<f64>,
    off_values: Vec<f64>,
    column_scratch: Vec<f64>,
    staged: Vec<[f64; 4]>,
    // Unreached +0 divided by a finite pivot, in output column order.
    pub zero_solution: Vec<f64>,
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

    pub fn uses_u32(&self) -> bool {
        matches!(self.products, Products::U32(_))
    }

    /// Opt into one-pivot updates and serial substitution for comparison.
    /// Only the oracle needs explicit destinations for band and packed prefixes.
    #[doc(hidden)]
    pub fn use_scalar(&mut self) {
        self.stage_rows = 0;
        match &mut self.products {
            Products::U16(p) => p.use_scalar(&mut self.cols, &self.rows),
            Products::U32(p) => p.use_scalar(&mut self.cols, &self.rows),
        }
    }

    fn build<'a, I: Copy + Default + TryFrom<usize> + Into<u32>>(
        perm: &[usize],
        fill: usize,
        column: impl Fn(usize) -> (ColumnPattern<'a>, &'a [usize]),
        pack: fn(Scatter<I>) -> Products,
    ) -> Option<Self> {
        u16::try_from(perm.len()).ok()?;
        let mut cols: Vec<Header> = Vec::with_capacity(perm.len());
        let mut rows: Vec<usize> = Vec::with_capacity(fill);
        let mut sources = Vec::with_capacity(fill);
        let mut products = Vec::new();
        let mut packed = Packed::default();
        let mut tiles = Vec::new();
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
            // A band can have a different width at each pivot. Prove
            // each contiguous update separately, stopping short of fill
            // rows that only later pivots touch.
            let band = split >= 4
                && upper[..split].iter().enumerate().all(|(u, &p)| {
                    let pred = &cols[p];
                    let lower = &rows[pred.diag + 1..pred.end];
                    lower.len() >= 4 && c.rows[u + 1..].starts_with(lower)
                });
            // Amortize staging the column over several indexed pivots.
            // A partial group ends on its last multiplier. Since predecessors
            // are sorted, four readable slots at the first end suffice for all.
            let pack_prefix = !band
                && fill <= U16_SLOTS
                && split >= 3
                && c.rows.len() <= COLUMN_SLOTS
                && cols[upper[0]].end >= 4
                && upper[..split]
                    .iter()
                    .any(|&p| cols[p].diag + 1 < cols[p].end);
            let group_start = packed.groups.len() as u32;
            let pair_start = packed.pairs.len() as u16;
            let pair_row = packed.rows.len() as u32;
            let update_start = products.len() as u32;
            // Only columns with at least nine slots have tiles. Even
            // rounding up their suffixes uses at most MAX_SLOTS / 3 tiles.
            let tile_start = u16::try_from(tiles.len()).ok()?;
            let dst_start = destinations.len() as u32;
            if split != 0 && !band {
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
                let offset = I::try_from(lower.start).ok()?;
                if u < split {
                    if pack_prefix {
                        continue;
                    }
                    products.push([offset, I::try_from(lower.len()).ok()?]);
                    if band {
                        continue;
                    }
                    for m in lower {
                        let dst = slots[rows[m]];
                        debug_assert_eq!(c.rows[dst.into() as usize], rows[m]);
                        destinations.push(dst);
                    }
                } else {
                    // The suffix test proves that each successive L
                    // column drops just the next pivot. All four columns
                    // therefore target the same ordered rows below the tile.
                    let lane = (u - split) % 4;
                    if lane == 0 {
                        tiles.push([I::default(); 4]);
                    }
                    tiles.last_mut().unwrap()[lane] = offset;
                }
            }
            if pack_prefix {
                packed.push(&upper[..split], &cols, &rows, &slots);
                scratch_len = scratch_len.max(COLUMN_SLOTS + TILE_ROWS - 1);
            }
            rows.extend_from_slice(c.rows);
            for &slot in src {
                sources.push(u32::try_from(slot).ok()?);
            }
            cols.push(Header {
                start,
                diag: start + c.diagonal,
                end: rows.len(),
                update_start,
                dst_start,
                indexed: split as u16,
                tile_start,
                mask_end: 0,
                groups: group_start..packed.groups.len() as u32,
                pairs: pair_start..packed.pairs.len() as u16,
                pair_row,
                group: false,
                kind: if pack_prefix {
                    Prefix::Packed
                } else if band {
                    Prefix::Band
                } else {
                    Prefix::Indexed
                },
            });
        }
        // Each dense predecessor covers the entire remaining suffix.
        // Equal row lists then allow all four columns to use the first
        // column's pivots, up to (but excluding) its own diagonal.
        let mut stage_rows = 0;
        for k in 3..cols.len() {
            let first = &cols[k - 3];
            let width = first.diag - first.start;
            if first.indexed == 0 && width >= 64 && first.end - first.start >= 128 {
                cols[k - 3].group = cols[k - 2..=k].iter().all(|c| {
                    c.indexed == 0
                        && c.diag - c.start >= width
                        && rows[c.start..c.end] == rows[first.start..first.end]
                });
                if cols[k - 3].group {
                    stage_rows = stage_rows.max(cols[k].end - cols[k].start);
                }
            }
        }
        Some(Self {
            stage_rows,
            sweep: Vec::new(),
            indices: Vec::new(),
            off_rows: Vec::new(),
            off_sources: Vec::new(),
            masks: Vec::new(),
            cols,
            rows,
            sources,
            products: pack(Scatter {
                lower: products,
                packed,
                destinations,
                tiles,
                scalar: false,
            }),
            scratch_len,
        })
    }

    pub fn with_dependencies(
        mut self,
        successors: &[Vec<usize>],
        off_block: &[Vec<(usize, usize)>],
        off_count: usize,
    ) -> Option<Self> {
        let n = self.cols.len();
        // Below the sparse solve threshold, build a sweep only when
        // the factor already has a four-column dense update.
        if self.rows.len() == n
            || off_count > MAX_SLOTS
            || (n < super::solve_plan::SPARSE_MIN
                && !self
                    .cols
                    .iter()
                    .any(|c| c.diag - c.start >= c.indexed as usize + 4))
        {
            return Some(self);
        }
        let rows = &self.rows;
        self.indices.reserve_exact(rows.len());
        for &i in rows {
            self.indices.push(u16::try_from(i).ok()?);
        }
        self.sweep.reserve_exact(n);
        self.off_rows.reserve_exact(off_count);
        self.off_sources.reserve_exact(off_count);
        for (k, c) in self.cols.iter().enumerate() {
            let lower = &rows[c.diag + 1..c.end];
            let upper = &rows[c.start..c.diag];
            // L need not be contiguous. Prove the triangular part and
            // compare the entire tail, not just its length or endpoints.
            let shares = |i: usize| {
                let next = &self.cols[k + i];
                lower[i..] == rows[next.diag + 1..next.end]
            };
            let forward = if lower.len() < 4 || lower[0] != k + 1 || !shares(1) {
                // Sorted distinct indices and the last row certify a
                // contiguous single-column update even without a tile.
                if lower.len() >= 6 && lower.last() == Some(&(k + lower.len())) {
                    Lower::Dense
                } else {
                    Lower::Single
                }
            } else if lower.len() >= 7
                && lower[1] == k + 2
                && lower[2] == k + 3
                && shares(2)
                && shares(3)
            {
                if lower.last() == Some(&(k + lower.len())) {
                    Lower::DenseTile
                } else {
                    Lower::Tile
                }
            } else {
                Lower::Pair
            };
            let run = upper
                .iter()
                .rev()
                .enumerate()
                .take_while(|&(i, &r)| r + i + 1 == k)
                .count();
            let off_start = self.off_rows.len() as u32;
            for &(i, s) in &off_block[k] {
                self.off_rows.push(u16::try_from(i).ok()?);
                self.off_sources.push(u32::try_from(s).ok()?);
            }
            self.sweep.push(Sweep {
                diag: u32::try_from(c.diag).ok()?,
                off_start,
                off_end: u32::try_from(self.off_rows.len()).ok()?,
                lower: u16::try_from(lower.len()).ok()?,
                upper: u16::try_from(upper.len()).ok()?,
                // Short runs cost less to scatter than to slice.
                dense_upper: if run >= MIN_DENSE_UPPER {
                    run as u16
                } else {
                    0
                },
                forward,
                backward: Upper::Single,
            });
        }
        // Form non-overlapping tiles in substitution order. U columns
        // can have different sparse prefixes. Keep the longest shared
        // rectangle, scattering any excess along with that prefix.
        let mut end = n;
        while end >= 4 {
            let group = &mut self.sweep[end - 4..end];
            let common = group
                .iter()
                .enumerate()
                .map(|(i, s)| (s.dense_upper as usize).saturating_sub(i))
                .min()
                .unwrap();
            if common < 6 {
                end -= 1;
                continue;
            }
            for (i, c) in group.iter_mut().enumerate() {
                c.dense_upper = (common + i) as u16;
            }
            group[3].backward = if off_count == 0 && group.iter().all(|c| c.upper == c.dense_upper)
            {
                Upper::Tile
            } else {
                Upper::TileWithScatter
            };
            end -= 4;
        }
        // Successors are already in pivot order. Coalesce each run in a
        // word once, without building another adjacency list.
        for (c, list) in self.cols.iter_mut().zip(successors) {
            for group in list.chunk_by(|a, b| a / 64 == b / 64) {
                let bits = group.iter().fold(0, |mask, &i| mask | (1 << (i % 64)));
                self.masks.push((group[0] / 64, bits));
            }
            c.mask_end = self.masks.len() as u32;
        }
        Some(self)
    }

    fn successor_masks(&self, k: usize) -> &[(usize, u64)] {
        let start = if k == 0 { 0 } else { self.cols[k - 1].mask_end };
        &self.masks[start as usize..self.cols[k].mask_end as usize]
    }
}

impl Compact {
    pub fn new(pattern: &Arc<CompactPattern>) -> Self {
        Self {
            pattern: Arc::clone(pattern),
            state: vec![ColumnState::default(); pattern.cols.len()],
            values: vec![0.; pattern.rows.len()],
            off_values: vec![0.; pattern.off_sources.len()],
            column_scratch: vec![0.; pattern.scratch_len],
            staged: vec![[0.; 4]; pattern.stage_rows],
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

    pub fn has_sweep(&self) -> bool {
        if match &self.pattern.products {
            Products::U16(p) => p.scalar,
            Products::U32(p) => p.scalar,
        } {
            return false; // solve_plan::serial is the scalar solve oracle.
        }
        !self.pattern.sweep.is_empty()
    }

    #[inline(never)]
    fn dense_column(work: &mut [f64], column: &[f64], v: f64) {
        for (dst, &l) in work.iter_mut().zip(column) {
            *dst -= l * v;
        }
    }

    #[inline(never)]
    pub fn sweep(&self, block: Range<usize>, work: &mut [f64]) {
        let a = &self.values;
        let rows = &self.pattern.indices;
        // Off-block couplings only reach earlier blocks.
        let work = &mut work[..block.end];
        let cols = &self.pattern.sweep[..block.end];
        let mut next = block.start;
        // The last pivot of a diagonal block has no lower entries.
        while next + 1 < block.end {
            let k = next;
            next += 1;
            let v = work[k];
            if v == 0. {
                continue;
            }
            let c = &cols[k];
            let mut start = c.diag as usize + 1;
            let end = start + c.lower as usize;
            // Short columns never start a panel. Skip the tile dispatch
            // and four-row loop, including on the leaves of a tree.
            if c.lower < 4 {
                for (&i, &m) in rows[start..end].iter().zip(&a[start..end]) {
                    work[i as usize] -= m * v;
                }
                continue;
            }
            if c.forward != Lower::Single {
                if c.forward == Lower::Dense {
                    Self::dense_column(
                        &mut work[k + 1..k + 1 + c.lower as usize],
                        &a[start..end],
                        v,
                    );
                    continue;
                }
                if c.forward != Lower::Pair && tile::forward(k, &cols[k..k + 4], a, rows, work) {
                    next += 3;
                    continue;
                }
                // Finish k+1 before using it. Keep the two subtractions
                // distinct and skip either signed zero, even with Inf RHS.
                next += 1;
                work[k + 1] -= a[start] * v;
                start += 1;
                let w = work[k + 1];
                if w != 0. {
                    let p = cols[k + 1].diag as usize + 1;
                    let b = &a[p..p + (end - start)];
                    for ((&i, &l), &r) in rows[start..end].iter().zip(&a[start..end]).zip(b) {
                        let x = &mut work[i as usize];
                        *x -= l * v;
                        *x -= r * w;
                    }
                    continue;
                }
            }
            let (groups, rem) = rows[start..end].as_chunks::<4>();
            let (mult, tail) = a[start..end].as_chunks::<4>();
            for (indices, l) in groups.iter().zip(mult) {
                for j in 0..4 {
                    work[indices[j] as usize] -= l[j] * v;
                }
            }
            for (&i, &l) in rem.iter().zip(tail) {
                work[i as usize] -= l * v;
            }
        }
        self.backward(block, work);
    }

    // Keep the two sweeps separate. Many pivots have only a diagonal
    // and off-block couplings in U, so bypass the panel and suffix tests.
    #[inline(never)]
    fn backward(&self, block: Range<usize>, work: &mut [f64]) {
        let a = &self.values;
        let cols = &self.pattern.sweep[..block.end];
        let mut next = block.end;
        while next > block.start {
            next -= 1;
            let k = next;
            let c = &cols[k];
            let end = c.diag as usize;
            let v = work[k] / a[end];
            work[k] = v;
            // Short U columns cannot start a dense suffix or tile.
            if (c.upper as usize) < MIN_DENSE_UPPER && c.off_start == c.off_end {
                if v != 0. {
                    let start = end - c.upper as usize;
                    for (&i, &m) in self.pattern.indices[start..end]
                        .iter()
                        .zip(&a[start..end])
                        .rev()
                    {
                        work[i as usize] -= m * v;
                    }
                }
            } else if c.upper == 0 {
                if c.off_end != c.off_start && v != 0. {
                    self.scatter_off(c, v, work);
                }
            } else if v != 0. {
                if c.backward != Upper::Single && tile::backward(k, &cols[k - 3..=k], a, work) {
                    next -= 3;
                    if c.backward == Upper::TileWithScatter {
                        for j in (next..=k).rev() {
                            self.scatter_upper(&cols[j], work[j], work);
                        }
                    }
                    continue;
                }
                let run = c.dense_upper as usize;
                let split = end - run;
                // Destinations within a column are unique. Visit the dense
                // suffix first so the next pivot can start its division.
                if run != 0 {
                    Self::dense_column(&mut work[k - run..k], &a[split..end], v);
                }
                self.scatter_upper(c, v, work);
            }
        }
    }

    #[inline(always)]
    fn scatter_upper(&self, c: &Sweep, v: f64, work: &mut [f64]) {
        if c.upper != c.dense_upper {
            let start = c.diag as usize - c.upper as usize;
            let split = c.diag as usize - c.dense_upper as usize;
            let rows = &self.pattern.indices[start..split];
            for (&i, &u) in rows.iter().zip(&self.values[start..split]).rev() {
                work[i as usize] -= u * v;
            }
        }
        self.scatter_off(c, v, work);
    }

    #[inline(always)]
    fn scatter_off(&self, c: &Sweep, v: f64, work: &mut [f64]) {
        if c.off_end == c.off_start + 1 {
            let j = c.off_start as usize;
            work[self.pattern.off_rows[j] as usize] -= self.off_values[j] * v;
        } else if c.off_start != c.off_end {
            let off = c.couplings();
            let dst = &self.pattern.off_rows[off.clone()];
            for (&i, &a) in dst.iter().zip(&self.off_values[off]) {
                work[i as usize] -= a * v;
            }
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
        if self.staged.is_empty() {
            self.factor::<false>(input, partial, successors, perm, root, root_updated)
        } else {
            self.factor::<true>(input, partial, successors, perm, root, root_updated)
        }
    }

    #[inline(never)]
    fn factor<const GROUPS: bool>(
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
        // The Schur screen can use a larger dimension than the factor.
        // Mark candidates at the full compact row limit. For any smaller
        // dimension the rounded threshold product can only decrease.
        let limit = super::pivot_warning_threshold(U16_SLOTS);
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
            // Keep the staging cursor local: an abort drops it before retry.
            let mut staged_end = 0;
            while current.dirty != 0 {
                let local = current.dirty.trailing_zeros();
                let k = first + local as usize;
                let bit = 1_u64 << local;
                if GROUPS
                    && k >= staged_end
                    && self.pattern.cols[k].group
                    && (current.dirty >> local) & 15 == 15
                {
                    self.stage_four(k, input);
                    staged_end = k + 4;
                }
                current.dirty ^= bit;
                updated += 1;
                *root_updated += usize::from(root.contains(&k));
                // A changed CSC slot marks its pivot even if it is only
                // an off-block coupling. Leave clean columns untouched.
                if !self.off_values.is_empty() {
                    let off = self.pattern.sweep[k].couplings();
                    let sources = &self.pattern.off_sources[off.clone()];
                    for (a, &s) in self.off_values[off].iter_mut().zip(sources) {
                        *a = input[s as usize];
                    }
                }
                // Only a clean successor can observe whether L changed.
                // With full coverage, normalize in place without a snapshot.
                let masks = self.pattern.successor_masks(k);
                let watch = partial
                    && (self.pattern.masks.is_empty()
                        || masks.iter().any(|&(w, bits)| {
                            let dirty = if w == word {
                                current.dirty
                            } else {
                                self.words[w].dirty
                            };
                            dirty & bits != bits
                        }));
                let (state, pivot, propagate) = self.factor_column(k, input, watch, staged_end);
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
                    // Same-word marks must reach the live scan before writeback.
                    if self.pattern.masks.is_empty() {
                        for &s in &successors[k] {
                            if s < end {
                                current.dirty |= 1 << (s % 64);
                            } else {
                                self.mark(s);
                            }
                        }
                    } else {
                        for &(w, bits) in self.pattern.successor_masks(k) {
                            if w == word {
                                current.dirty |= bits;
                            } else {
                                self.words[w].dirty |= bits;
                                self.pending[w / 64] |= 1 << (w % 64);
                            }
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

    #[inline(never)]
    fn stage_four(&mut self, k: usize, input: &[f64]) {
        let pattern = &self.pattern;
        let c = &pattern.cols[k];
        let width = c.diag - c.start;
        let staged = &mut self.staged[..c.end - c.start];
        for (j, target) in pattern.cols[k..k + 4].iter().enumerate() {
            for (row, &s) in staged
                .iter_mut()
                .zip(&pattern.sources[target.start..target.end])
            {
                row[j] = input[s as usize];
            }
        }
        tile::eliminate_four(staged, width, |i| {
            let source = &pattern.cols[pattern.rows[c.start + i]];
            &self.values[source.diag + 1..source.end]
        });
    }

    #[inline(always)]
    fn factor_column(
        &mut self,
        k: usize,
        input: &[f64],
        watch_lower: bool,
        staged_end: usize,
    ) -> (ColumnState, f64, bool) {
        let c = &self.pattern.cols[k];
        if c.end == c.start + 1 {
            let pivot = input[self.pattern.sources[c.start] as usize];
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
        // A short watched L fits in registers. Larger ones keep their old
        // bits in the factor until the new multipliers have been normalized.
        let packed = c.packed();
        let short = if watch_lower && !packed {
            super::short_lower(&column[lower..])
        } else {
            None
        };
        let len = column.len();
        let (x, old) = if packed {
            // Align the start of the dense suffix to eight doubles when
            // possible. The spare slots are never initialized per column.
            let offset = self.column_scratch[c.indexed as usize..]
                .as_ptr()
                .align_offset(TILE_ROWS * size_of::<f64>())
                .min(TILE_ROWS - 1);
            (
                &mut self.column_scratch[offset..offset + COLUMN_SLOTS],
                Some(column),
            )
        } else if watch_lower && short.is_none() {
            (&mut self.column_scratch[..len], Some(column))
        } else {
            (column, None)
        };

        if k < staged_end {
            let first = staged_end - 4;
            let source = &self.pattern.cols[first];
            for (v, row) in x.iter_mut().zip(&self.staged) {
                *v = row[k - first];
            }
            // Only the preceding targets of this group were unavailable
            // during staging. Their normalized L is now committed.
            for i in source.diag - source.start..diag {
                let pred = &self.pattern.cols[self.pattern.rows[c.start + i]];
                let u = x[i];
                for (v, &m) in x[i + 1..]
                    .iter_mut()
                    .zip(&previous[pred.diag + 1..pred.end])
                {
                    *v -= m * u;
                }
            }
        } else {
            // Each group has four independent CSC gathers, including any
            // fill slots mapped to the zero sentinel.
            let (groups, rest) = x[..len].as_chunks_mut::<4>();
            let (src, tail) = self.pattern.sources[c.start..c.end].as_chunks::<4>();
            for (values, slots) in groups.iter_mut().zip(src) {
                *values = slots.map(|s| input[s as usize]);
            }
            for (v, &s) in rest.iter_mut().zip(tail) {
                *v = input[s as usize];
            }
            if diag != 0 {
                self.pattern.products.apply(c, previous, x);
            }
        }
        let x = &mut x[..len];
        let (upper, rest) = x.split_at_mut(diag);
        let (pivot, below) = rest.split_first_mut().unwrap();
        let upper_max = super::max_abs(0., upper.iter().copied());
        let ratio = super::normalize_lower(*pivot, below);
        let magnitude = pivot.abs();
        let differs = if let Some(old) = old {
            let differs = watch_lower && !super::same_stamp(&old[lower..], below);
            let end = if watch_lower && !differs { lower } else { len };
            old[..end].copy_from_slice(&x[..end]);
            differs
        } else {
            watch_lower && super::short_lower(below) != short
        };
        (ColumnState { ratio, upper_max }, magnitude, differs)
    }

    pub fn rank_warning(&self, n: usize) -> bool {
        if n <= U16_SLOTS && self.words.iter().all(|w| w.warnings == 0) {
            return false;
        }
        // Recheck borderline pivots at the caller's exact dimension.
        // Above the cached limit a clear bit tells us nothing.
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
    fn four_target_compact_refactors_split_dirty_words_and_recover_after_abort() {
        // A dense root and smaller independent blocks inside the compact
        // product budget. Use a scalar schedule over the same CSC slots.
        let n = 128 + 12 * 32;
        let perm: Vec<_> = (0..n).collect();
        let fill = 128 * 128 + 12 * 32 * 32;
        let src: Vec<_> = (0..fill).collect();
        let pattern = || {
            CompactPattern::new(&perm, fill, |k| {
                let (start, len, offset) = if k < 128 {
                    (0, 128, k * 128)
                } else {
                    (k / 32 * 32, 32, 128 * 128 + (k - 128) * 32)
                };
                (
                    ColumnPattern {
                        rows: &perm[start..start + len],
                        diagonal: k - start,
                    },
                    &src[offset..offset + len],
                )
            })
            .unwrap()
        };
        let plan = pattern();
        assert!(plan.cols[65].group);
        let mut single = pattern();
        single.use_scalar();
        let mut factors = [plan, single].map(|p| Compact::new(&Arc::new(p)));
        let mut input = vec![-0.; fill];
        for c in &factors[0].pattern.cols {
            for (i, v) in input[c.start..c.diag].iter_mut().enumerate() {
                *v = ((i * 11 + c.start) % 37) as f64 / 97.;
            }
            input[c.diag] = 4.;
        }
        let successors: Vec<_> = (0..n).map(|k| (k + 1..128).collect()).collect();
        let run = |factors: &mut [Compact; 2], input: &[f64], dirty: &[usize]| {
            let result = factors.each_mut().map(|factor| {
                for &k in dirty {
                    factor.mark(k);
                }
                let mut count = 0;
                let (min, updates, failed) = factor.numeric(
                    input,
                    !dirty.is_empty(),
                    &successors,
                    &perm,
                    &(0..128),
                    &mut count,
                );
                (min.to_bits(), updates, failed, count)
            });
            assert_eq!(result[0], result[1]);
            for (a, b) in factors[0].values.iter().zip(&factors[1].values) {
                assert_eq!(a.to_bits(), b.to_bits());
            }
            for (a, b) in factors[0].state.iter().zip(&factors[1].state) {
                assert_eq!(a.ratio.to_bits(), b.ratio.to_bits());
                assert_eq!(a.upper_max.to_bits(), b.upper_max.to_bits());
            }
            result[0]
        };
        assert_eq!(run(&mut factors, &input, &[]).2, None);
        assert!(factors[0].staged.iter().flatten().any(|&v| v != 0.));
        for len in [1, 2, 3, 4, 5, 7, 8, 16, 32, 33, 64] {
            let dirty: Vec<_> = (63..63 + len).filter(|&k| k != 69).collect();
            for &k in &dirty {
                input[k * 129] += 0.125;
            }
            let (_, updates, failed, count) = run(&mut factors, &input, &dirty);
            assert_eq!(
                (updates, failed, count),
                (dirty.len() as u64, None, dirty.len())
            );
        }
        let mut bad = input.clone();
        bad[66 * 129] = 0.;
        let dirty = [65, 66, 67, 68];
        assert_eq!(run(&mut factors, &bad, &dirty).2, Some(66));
        assert!(factors[0].pending.iter().all(|&bits| bits == 0));
        for (i, v) in input[..128 * 128].iter_mut().enumerate() {
            if i % 128 > i / 128 {
                *v = ((i * 19) % 59) as f64 / 7901.;
            }
        }
        assert_eq!(run(&mut factors, &input, &[]).2, None);
        input[65 * 129] += 1.;
        assert_eq!(run(&mut factors, &input, &dirty).2, None);
    }

    #[test]
    fn four_pivots_round_separately_in_every_lane_and_tail() {
        let delta = 2_f64.powi(-27);
        for lane in 0..4 {
            let mut columns = [[0.; 15]; 4];
            columns[lane].fill(1. + delta);
            for n in 1..=15 {
                let mut x = [1.; 15];
                tile::update(
                    &mut x[..n],
                    columns.each_ref().map(|c| &c[..]),
                    [1. - delta; 4],
                );
                // Fusing the multiply would leave 2^-54.
                assert!(x[..n].iter().all(|v| v.to_bits() == 0));
                assert!(x[n..].iter().all(|&v| v == 1.));
            }
        }
    }

    #[test]
    fn shared_lower_rows_with_gaps_and_inner_zero_skips_match_serial() {
        let perm: Vec<_> = (0..20).collect();
        let shared = [0, 1, 2, 3, 5, 7, 9, 11, 13, 15, 17, 19];
        for rows in [&shared[..], &perm[..]] {
            let mut successors = vec![vec![]; perm.len()];
            for (j, &k) in rows.iter().enumerate() {
                successors[k].extend_from_slice(&rows[j + 1..]);
            }
            let fill = rows.len() * rows.len() + perm.len() - rows.len();
            let pattern = CompactPattern::new(&perm, fill, |k| {
                let (r, diagonal) = match rows.binary_search(&k) {
                    Ok(d) => (rows, d),
                    Err(_) => (&perm[k..=k], 0),
                };
                (ColumnPattern { rows: r, diagonal }, r)
            })
            .unwrap()
            .with_dependencies(&successors, &vec![vec![]; perm.len()], 0)
            .unwrap();
            let dense = rows.len() == perm.len();
            assert!(pattern.sweep[0].forward == if dense { Lower::DenseTile } else { Lower::Tile });
            if dense {
                assert!(pattern.sweep[19].backward == Upper::Tile);
            }
            let mut factor = Compact::new(&Arc::new(pattern));
            for backward in [false, true] {
                factor.values.fill(0.);
                for (k, c) in factor.pattern.cols.iter().enumerate() {
                    factor.values[c.diag] = 1.;
                    let range = if backward {
                        c.start..c.diag
                    } else {
                        c.diag + 1..c.end
                    };
                    factor.values[range].fill(if k == 0 || k == 19 { 0.5 } else { -0. });
                }
                for lane in 0..4 {
                    let mut b = [-0.; 20];
                    for i in 0..4 {
                        b[if backward { 19 - i } else { i }] = if i == 0 {
                            1.
                        } else if i == lane {
                            0.5
                        } else {
                            0.75
                        };
                    }
                    let mut expected = b;
                    for k in 0..20 {
                        let v = expected[k];
                        if v != 0. {
                            for (i, l) in factor.lower(k) {
                                expected[i] -= l * v;
                            }
                        }
                    }
                    for k in (0..20).rev() {
                        let (diag, entries) = factor.upper(k);
                        expected[k] /= diag;
                        if expected[k] != 0. {
                            for (i, u) in entries {
                                expected[i] -= u * expected[k];
                            }
                        }
                    }
                    factor.sweep(0..20, &mut b);
                    assert_eq!(b.map(f64::to_bits), expected.map(f64::to_bits));
                }
            }
        }
    }

    #[test]
    fn narrow_schedule_declines_oversized_dimensions_and_input_slots() {
        let large = vec![0; U16_SLOTS];
        assert!(CompactPattern::new(&large, large.len(), |_| unreachable!()).is_none());
        #[cfg(target_pointer_width = "64")]
        {
            let rows = [0];
            let slots = [u32::MAX as usize + 1];
            assert!(CompactPattern::new(&rows, 1, |_| (
                ColumnPattern {
                    rows: &rows,
                    diagonal: 0
                },
                &slots
            ))
            .is_none());
        }
    }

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
            factor.factor_column(1, &input, partial, 0);
            let col = factor.column(1);
            assert_eq!(col.values[1], 1.);
            // A fused update would leave 2^-54 in each lower slot.
            assert!(col.values[2..].iter().all(|v| v.to_bits() == 0));
        }
    }

    #[test]
    fn only_scalar_plans_store_explicit_packed_and_band_destinations() {
        let perm: Vec<_> = (0..9).collect();
        for (pivot, kind) in [(3, Prefix::Packed), (4, Prefix::Band)] {
            // Each predecessor updates the next four rows of one full column.
            let column = |k: usize| {
                let (rows, diagonal) = if k < pivot {
                    (&perm[k..k + 5], 0)
                } else if k == pivot {
                    (perm.as_slice(), pivot)
                } else {
                    (&perm[k..=k], 0)
                };
                (ColumnPattern { rows, diagonal }, rows)
            };
            let fill = (0..perm.len()).map(|k| column(k).1.len()).sum();
            let mut pattern = CompactPattern::new(&perm, fill, column).unwrap();
            assert!(pattern.cols[pivot].kind == kind);
            let counts = |p: &CompactPattern| match &p.products {
                Products::U16(s) => (s.lower.len(), s.destinations.len()),
                Products::U32(s) => (s.lower.len(), s.destinations.len()),
            };
            assert_eq!(
                counts(&pattern),
                (if kind == Prefix::Band { pivot } else { 0 }, 0)
            );
            pattern.use_scalar();
            assert_eq!(counts(&pattern), (pivot, 4 * pivot));
        }
    }

    #[test]
    fn packed_scatter_tails_and_dense_suffix_match_single_pivots() {
        // Eight sparse predecessors include all four remainders. The later
        // columns have a dense suffix with different lengths on each side
        // of the diagonal. Include the largest byte offset and its successor.
        let delta = 2_f64.powi(-27);
        for n in [37, 47, 256, 257] {
            let perm: Vec<_> = (0..n).collect();
            let prefix: Vec<Vec<_>> = (0..8)
                .map(|p| {
                    std::iter::once(p)
                        .chain(8..11 + p % 4)
                        .chain([n - 1])
                        .collect()
                })
                .collect();
            // Limit the number of dense columns to stay under the work cap.
            let end = n.min(32);
            let fill = prefix.iter().map(Vec::len).sum::<usize>() + n * (end - 8) + (n - end);
            let make = || {
                CompactPattern::new(&perm, fill, |k| {
                    let (rows, diagonal) = if k < 8 {
                        (prefix[k].as_slice(), 0)
                    } else if k < end {
                        (perm.as_slice(), k)
                    } else {
                        (&perm[k..=k], 0)
                    };
                    (ColumnPattern { rows, diagonal }, rows)
                })
                .unwrap()
            };
            let mut reference = make();
            reference.use_scalar();
            let pattern = make();
            assert_eq!(pattern.cols[8].groups.is_empty(), n > COLUMN_SLOTS);
            let mut scalar = Compact::new(&Arc::new(reference));
            let mut packed = Compact::new(&Arc::new(pattern));
            for f in [&mut scalar, &mut packed] {
                for c in &f.pattern.cols[..8] {
                    f.values[c.diag + 1..c.end].fill(1. + delta);
                }
                // Poison unused scratch so an overlong update is observable.
                f.column_scratch.fill(f64::NAN);
            }
            for k in 8..end {
                let mut input = vec![1.; n];
                input[..8].fill(-0.);
                input[(k - 8) % 8] = 1. - delta;
                input[k] = 10.;
                for watch in [false, true, true] {
                    let expected = scalar.factor_column(k, &input, watch, 0);
                    let actual = packed.factor_column(k, &input, watch, 0);
                    assert_eq!(actual.0.ratio.to_bits(), expected.0.ratio.to_bits());
                    assert_eq!(actual.0.upper_max.to_bits(), expected.0.upper_max.to_bits());
                    assert_eq!(
                        (actual.1.to_bits(), actual.2),
                        (expected.1.to_bits(), expected.2)
                    );
                    assert!(super::super::same_stamp(
                        scalar.column(k).values,
                        packed.column(k).values
                    ));
                    input[n - 1] = -0.;
                }
            }
        }
    }

    #[test]
    fn gapped_pairs_interleaved_with_scatter_groups_match_single_pivots() {
        let perm: Vec<_> = (0..24).collect();
        let prefix: [&[usize]; 8] = [
            &[0, 1, 3, 7, 8, 20],
            &[1, 2, 5, 8, 12, 16, 20, 23],
            &[2, 5, 8, 12, 16, 20, 23],
            &[3, 5, 8, 12, 16, 20, 23],
            &[4, 5, 6, 8, 13, 16, 22],
            &[5, 6, 8, 13, 16, 22],
            &[6, 7, 8, 13],
            &[7, 8, 22],
        ];
        let fill = prefix.iter().map(|r| r.len()).sum::<usize>() + 24 + 15;
        let make = || {
            CompactPattern::new(&perm, fill, |k| {
                let (rows, diagonal) = match k {
                    0..8 => (prefix[k], 0),
                    8 => (perm.as_slice(), 8),
                    _ => (&perm[k..=k], 0),
                };
                (ColumnPattern { rows, diagonal }, rows)
            })
            .unwrap()
        };
        let mut reference = make();
        reference.use_scalar();
        let pattern = make();
        let c = &pattern.cols[8];
        assert_eq!(c.pairs.len(), 2);
        let mut values: Vec<_> = (0..c.start).map(|i| (i % 19) as f64 / 23.).collect();
        let delta = 2_f64.powi(-27);
        values[pattern.cols[1].diag + 1] = 1. + delta;
        for first in [1. - delta, -0., 0.3] {
            let mut x = [1.; COLUMN_SLOTS];
            x[0] = -0.;
            x[1] = first;
            x[22] = -0.;
            let mut expected = x;
            reference.products.apply(c, &values, &mut expected);
            pattern.products.apply(c, &values, &mut x);
            assert_eq!(x.map(f64::to_bits), expected.map(f64::to_bits));
        }
    }

    #[test]
    fn band_updates_stop_at_the_last_multiplier() {
        let perm: Vec<_> = (0..32usize).collect();
        let n = perm.len();
        let column = |k: usize| {
            let start = k.saturating_sub(7);
            let rows = &perm[start..n.min(k + 8)];
            (
                ColumnPattern {
                    rows,
                    diagonal: k - start,
                },
                rows,
            )
        };
        let fill = (0..n).map(|k| column(k).1.len()).sum();
        let make = || CompactPattern::new(&perm, fill, column).unwrap();
        let mut reference = make();
        reference.use_scalar();
        let successors: Vec<_> = (0..n).map(|k| (k + 1..n.min(k + 8)).collect()).collect();
        let pattern = make()
            .with_dependencies(&successors, &vec![vec![]; n], 0)
            .unwrap();
        assert!(pattern.cols[12].kind == Prefix::Band);
        assert!(pattern.sweep[12].forward == Lower::Dense);
        let mut factor = Compact::new(&Arc::new(pattern));
        let mut scalar = Compact::new(&Arc::new(reference));
        for k in 0..n {
            let mut input: Vec<_> = (0..n).map(|i| (i + k) as f64 / 503.).collect();
            input[k] = 2.;
            scalar.factor_column(k, &input, true, 0);
            factor.factor_column(k, &input, true, 0);
        }
        assert!(super::super::same_stamp(&factor.values, &scalar.values));
        let mut actual = [0.7; 32];
        let mut expected = actual;
        for k in 0..n {
            for (i, l) in scalar.lower(k) {
                expected[i] -= l * expected[k];
            }
        }
        for k in (0..n).rev() {
            let (diag, entries) = scalar.upper(k);
            expected[k] /= diag;
            for (i, u) in entries {
                expected[i] -= u * expected[k];
            }
        }
        factor.sweep(0..n, &mut actual);
        assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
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
