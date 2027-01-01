//! A bounded group of independent columns in one elimination level. Factor
//! values, row numbers and input slots are contiguous within each group.
use super::{compact::tile, NONE};
use std::sync::Arc;

pub const WIDTH: usize = 32;
const MIN_FLAT_DENSE_UPPER: usize = 6;

struct Header {
    start: usize,
    end: usize,
    diagonal: usize,
    scatter: usize,
    runs: usize,
    original: usize,
    chain: usize,
    input_start: usize,
    input_end: usize,
}

#[derive(Default)]
pub struct PanelPattern {
    cols: Vec<Header>,
    rows: Vec<usize>,
    sources: Vec<usize>,
    inputs: Vec<(u32, u32)>,
    // The two encodings are mutually exclusive per column and share the
    // same storage budget. For runs see cache_runs.
    // Per ordinary U entry: distance to its earlier level, panel index,
    // start and length of L, then one destination per multiplier.
    scatter: Vec<u16>,
    // One bit per panel row, set only at certified four-column starts.
    fused: Vec<u64>,
    // Candidate starts of four independent columns with a common run.
    groups: u32,
    pub tree_index: usize,
}

#[derive(Clone, Copy, Default)]
struct ColumnState {
    ratio: f64,
    pivot_abs: f64,
    upper_max: f64,
    changed: bool,
}

pub struct Panel {
    pub pattern: Arc<PanelPattern>,
    state: Vec<ColumnState>,
    pub values: Vec<f64>,
    lower_scratch: Vec<f64>,
    pub updated: usize,
    /// Those within the static root, for telemetry.
    pub root_updated: usize,
    pub ratio: f64,
}

pub struct ColumnPattern<'a> {
    pub rows: &'a [usize],
    pub diagonal: usize,
}

pub struct Column<'a, I = usize> {
    pub rows: &'a [I],
    pub values: &'a [f64],
    pub diagonal: usize,
}

pub trait SolveRow: Copy {
    fn index(self) -> usize;
}

impl SolveRow for usize {
    fn index(self) -> usize {
        self
    }
}

impl SolveRow for u32 {
    fn index(self) -> usize {
        self as usize
    }
}

impl<'a, I: SolveRow> Column<'a, I> {
    pub fn upper(&self) -> impl Iterator<Item = (usize, f64)> + 'a {
        self.rows[..self.diagonal]
            .iter()
            .zip(self.values)
            .map(|(&i, &v)| (i.index(), v))
    }

    pub fn lower(&self) -> impl Iterator<Item = (usize, f64)> + 'a {
        let start = self.diagonal + 1;
        self.rows[start..]
            .iter()
            .zip(&self.values[start..])
            .map(|(&i, &v)| (i.index(), v))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FlatLower {
    Single,
    Dense,
    Pair,
    Tile,
    DenseTile,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FlatUpper {
    Single,
    Tile,
    TileWithScatter,
}

struct FlatColumn {
    level: u32,
    panel: u32,
    val_start: u32,
    row_start: u32,
    len: u32,
    diagonal: u32,
    dense_upper: u16,
    forward: FlatLower,
    backward: FlatUpper,
}

// One immutable copy per symbolic analysis, in triangular solve order.
// Values stay in the panels so even a partial refactor is visible immediately.
pub struct FlatSolvePlan {
    columns: Vec<FlatColumn>,
    rows: Vec<u32>,
}

impl FlatSolvePlan {
    const MAX_BYTES: usize = 64 * 1024 * 1024;

    pub fn new(
        position: &[(usize, usize)],
        levels: &[Vec<PanelPattern>],
        fill: usize,
        block_ends: &[usize],
        subtree_cut: Option<(usize, usize)>,
        off_count: usize,
    ) -> Option<Self> {
        let narrow = |i| u32::try_from(i).ok();
        narrow(position.len())?;
        narrow(fill)?;
        let headers = position.len().checked_mul(size_of::<FlatColumn>())?;
        let indices = fill.checked_mul(size_of::<u32>())?;
        if position.is_empty() || headers.checked_add(indices)? > Self::MAX_BYTES {
            return None;
        }
        let mut columns = Vec::new();
        let mut rows = Vec::new();
        columns.try_reserve_exact(position.len()).ok()?;
        rows.try_reserve_exact(fill).ok()?;
        for &(level, p) in position {
            narrow(p)?;
            let panel = p / WIDTH;
            let pattern = levels.get(level)?.get(panel)?;
            let c = pattern.cols.get(p % WIDTH)?;
            let val_start = narrow(c.start)?;
            narrow(c.end)?;
            let diagonal = narrow(c.diagonal)?;
            let src = pattern.rows.get(c.start..c.end)?;
            let start = rows.len();
            let end = start.checked_add(src.len())?;
            if end > fill || c.diagonal >= src.len() {
                return None;
            }
            columns.push(FlatColumn {
                level: narrow(level)?,
                panel: narrow(panel)?,
                val_start,
                row_start: narrow(start)?,
                len: narrow(src.len())?,
                diagonal,
                dense_upper: 0,
                forward: FlatLower::Single,
                backward: FlatUpper::Single,
            });
            for &row in src {
                rows.push(narrow(row)?);
            }
        }
        if rows.len() != fill {
            return None;
        }
        if block_ends.last().copied() != Some(position.len()) {
            return None;
        }
        // A tile must stay inside its block and on one side of the
        // subtree cut. Rows before the cut may use permuted storage.
        let mut first = 0;
        for &end in block_ends {
            let cut = subtree_cut
                .filter(|&(start, cut)| start == first && cut > first && cut < end)
                .map_or(end, |(_, cut)| cut);
            for (seg_start, seg_end) in [(first, cut), (cut, end)] {
                for k in seg_start..seg_end {
                    let lower_slice = |idx: usize| -> &[u32] {
                        let col = &columns[idx];
                        let s = (col.row_start + col.diagonal + 1) as usize;
                        let e = (col.row_start + col.len) as usize;
                        &rows[s..e]
                    };
                    let lower = lower_slice(k);
                    let shares = |i: usize| k + i < seg_end && lower[i..] == *lower_slice(k + i);
                    columns[k].forward =
                        if lower.len() < 4 || lower[0] as usize != k + 1 || !shares(1) {
                            if lower.len() >= 6
                                && lower.last().copied() == Some((k + lower.len()) as u32)
                            {
                                FlatLower::Dense
                            } else {
                                FlatLower::Single
                            }
                        } else if lower.len() >= 7
                            && lower[1] as usize == k + 2
                            && lower[2] as usize == k + 3
                            && shares(2)
                            && shares(3)
                        {
                            if lower.last().copied() == Some((k + lower.len()) as u32) {
                                FlatLower::DenseTile
                            } else {
                                FlatLower::Tile
                            }
                        } else {
                            FlatLower::Pair
                        };
                    let col = &columns[k];
                    let upper =
                        &rows[col.row_start as usize..(col.row_start + col.diagonal) as usize];
                    let run = upper
                        .iter()
                        .rev()
                        .take(k - seg_start)
                        .enumerate()
                        .take_while(|&(i, &r)| r as usize + i + 1 == k)
                        .count();
                    if run >= MIN_FLAT_DENSE_UPPER && run <= u16::MAX as usize {
                        columns[k].dense_upper = run as u16;
                    }
                }
                let mut end = seg_end;
                while end >= seg_start + 4 {
                    let group = &mut columns[end - 4..end];
                    let common = group
                        .iter()
                        .enumerate()
                        .map(|(i, s)| (s.dense_upper as usize).saturating_sub(i))
                        .min()
                        .unwrap();
                    if common < MIN_FLAT_DENSE_UPPER {
                        end -= 1;
                        continue;
                    }
                    for (i, c) in group.iter_mut().enumerate() {
                        c.dense_upper = (common + i) as u16;
                    }
                    group[3].backward = if off_count == 0
                        && group.iter().all(|c| c.diagonal == c.dense_upper as u32)
                    {
                        FlatUpper::Tile
                    } else {
                        FlatUpper::TileWithScatter
                    };
                    end -= 4;
                }
            }
            first = end;
        }
        Some(Self { columns, rows })
    }

    #[inline(always)]
    pub fn column<'a>(&'a self, levels: &'a [Vec<Panel>], k: usize) -> Column<'a, u32> {
        let c = &self.columns[k];
        let panel = &levels[c.level as usize][c.panel as usize];
        let r_start = c.row_start as usize;
        let v_start = c.val_start as usize;
        let len = c.len as usize;
        Column {
            rows: &self.rows[r_start..r_start + len],
            values: &panel.values[v_start..v_start + len],
            diagonal: c.diagonal as usize,
        }
    }

    #[inline(never)]
    fn dense_column(work: &mut [f64], column: &[f64], v: f64) {
        for (dst, &l) in work.iter_mut().zip(column) {
            *dst -= l * v;
        }
    }

    #[inline]
    fn forward_tile(&self, k: usize, first: usize, levels: &[Vec<Panel>], x: &mut [f64]) -> bool {
        let c0 = &self.columns[k];
        let n = (c0.len - c0.diagonal - 1) as usize - 3;
        let [a, b, c, d] = std::array::from_fn(|i| {
            let col = &self.columns[k + i];
            let vals = &levels[col.level as usize][col.panel as usize].values;
            let start = (col.val_start + col.diagonal + 1) as usize;
            &vals[start..start + n + 3 - i]
        });
        let x4 = x[k - first..].first_chunk_mut::<4>().unwrap();
        if !tile::lower::<true>(x4, a, b, c) {
            return false;
        }
        let val = *x4;
        let mult = [&a[3..], &b[2..], &c[1..], d];
        if c0.forward == FlatLower::DenseTile {
            tile::update(&mut x[k + 4 - first..k + 4 + n - first], mult, val);
        } else {
            let r_start = (c0.row_start + c0.diagonal + 4) as usize;
            for (i, &row) in self.rows[r_start..r_start + n].iter().enumerate() {
                let dst = &mut x[row as usize - first];
                for j in 0..4 {
                    *dst -= mult[j][i] * val[j];
                }
            }
        }
        true
    }

    #[inline]
    fn backward_tile(&self, k: usize, first: usize, levels: &[Vec<Panel>], x: &mut [f64]) -> bool {
        let n = self.columns[k].dense_upper as usize - 3;
        let [a, b, c, d] = std::array::from_fn(|i| {
            let col = &self.columns[k - i];
            let vals = &levels[col.level as usize][col.panel as usize].values;
            let end = (col.val_start + col.diagonal) as usize;
            &vals[end - (n + 3 - i)..=end]
        });
        let u = x[k - first];
        let v = (x[k - 1 - first] - a[n + 2] * u) / b[n + 2];
        if v == 0. {
            return false;
        }
        let w = ((x[k - 2 - first] - a[n + 1] * u) - b[n + 1] * v) / c[n + 1];
        if w == 0. {
            return false;
        }
        let z = (((x[k - 3 - first] - a[n] * u) - b[n] * v) - c[n] * w) / d[n];
        if z == 0. {
            return false;
        }
        x[k - 3 - first..k - first].copy_from_slice(&[z, w, v]);
        tile::update(
            &mut x[k - 3 - n - first..k - 3 - first],
            [a, b, c, d],
            [u, v, w, z],
        );
        true
    }

    #[inline(never)]
    #[allow(clippy::type_complexity)]
    pub fn sweep_tail(
        &self,
        levels: &[Vec<Panel>],
        x: &mut [f64],
        first: usize,
        cut: usize,
        slot: impl Fn(usize) -> usize,
        off_block: Option<(&[Vec<(usize, usize)>], &[f64])>,
    ) {
        let end = first + x.len();
        let mut next = cut;
        while next + 1 < end {
            let k = next;
            next += 1;
            let v = x[k - first];
            if v == 0. {
                continue;
            }
            let c = &self.columns[k];
            let panel_vals = &levels[c.level as usize][c.panel as usize].values;
            let mut v_start = (c.val_start + c.diagonal + 1) as usize;
            let v_end = (c.val_start + c.len) as usize;
            let lower_len = v_end - v_start;
            let mut r_start = (c.row_start + c.diagonal + 1) as usize;
            let r_end = (c.row_start + c.len) as usize;
            if lower_len < 4 {
                for (&i, &m) in self.rows[r_start..r_end]
                    .iter()
                    .zip(&panel_vals[v_start..v_end])
                {
                    x[i as usize - first] -= m * v;
                }
                continue;
            }
            if c.forward != FlatLower::Single {
                if c.forward == FlatLower::Dense {
                    Self::dense_column(
                        &mut x[k + 1 - first..k + 1 + lower_len - first],
                        &panel_vals[v_start..v_end],
                        v,
                    );
                    continue;
                }
                if c.forward != FlatLower::Pair && self.forward_tile(k, first, levels, x) {
                    next += 3;
                    continue;
                }
                next += 1;
                x[k + 1 - first] -= panel_vals[v_start] * v;
                v_start += 1;
                r_start += 1;
                let w = x[k + 1 - first];
                if w != 0. {
                    let c1 = &self.columns[k + 1];
                    let p1_vals = &levels[c1.level as usize][c1.panel as usize].values;
                    let p1_start = (c1.val_start + c1.diagonal + 1) as usize;
                    let b = &p1_vals[p1_start..p1_start + (v_end - v_start)];
                    for ((&i, &l), &r) in self.rows[r_start..r_end]
                        .iter()
                        .zip(&panel_vals[v_start..v_end])
                        .zip(b)
                    {
                        let dst = &mut x[i as usize - first];
                        *dst -= l * v;
                        *dst -= r * w;
                    }
                    continue;
                }
            }
            let (groups, rem) = self.rows[r_start..r_end].as_chunks::<4>();
            let (mult, tail) = panel_vals[v_start..v_end].as_chunks::<4>();
            for (indices, l) in groups.iter().zip(mult) {
                for j in 0..4 {
                    x[indices[j] as usize - first] -= l[j] * v;
                }
            }
            for (&i, &l) in rem.iter().zip(tail) {
                x[i as usize - first] -= l * v;
            }
        }

        let scatter_prefix =
            |col_idx: usize, c: &FlatColumn, panel_vals: &[f64], v: f64, x: &mut [f64]| {
                let upper_len = c.diagonal as usize;
                let run = c.dense_upper as usize;
                if upper_len != run {
                    let split = upper_len - run;
                    let r_base = c.row_start as usize;
                    let v_base = c.val_start as usize;
                    let (groups, rem) = self.rows[r_base..r_base + split].as_chunks::<4>();
                    let (mult, tail) = panel_vals[v_base..v_base + split].as_chunks::<4>();
                    for (indices, u) in groups.iter().zip(mult) {
                        for j in 0..4 {
                            x[slot(indices[j] as usize)] -= u[j] * v;
                        }
                    }
                    for (&i, &u) in rem.iter().zip(tail) {
                        x[slot(i as usize)] -= u * v;
                    }
                }
                if let Some((off, input)) = off_block {
                    for &(i, s) in &off[col_idx] {
                        x[slot(i)] -= input[s] * v;
                    }
                }
            };

        let mut next = end;
        while next > cut {
            next -= 1;
            let k = next;
            let c = &self.columns[k];
            let panel_vals = &levels[c.level as usize][c.panel as usize].values;
            let diag_idx = (c.val_start + c.diagonal) as usize;
            let v = x[k - first] / panel_vals[diag_idx];
            x[k - first] = v;
            if v == 0. {
                continue;
            }
            if (c.diagonal as usize) < MIN_FLAT_DENSE_UPPER && off_block.is_none() {
                let r_base = c.row_start as usize;
                let v_base = c.val_start as usize;
                let u_len = c.diagonal as usize;
                for (&i, &m) in self.rows[r_base..r_base + u_len]
                    .iter()
                    .zip(&panel_vals[v_base..v_base + u_len])
                {
                    x[slot(i as usize)] -= m * v;
                }
                continue;
            }
            if c.backward != FlatUpper::Single && self.backward_tile(k, first, levels, x) {
                next -= 3;
                if c.backward == FlatUpper::TileWithScatter {
                    for j in (next..=k).rev() {
                        let cj = &self.columns[j];
                        let pj_vals = &levels[cj.level as usize][cj.panel as usize].values;
                        let vj = x[j - first];
                        scatter_prefix(j, cj, pj_vals, vj, x);
                    }
                }
                continue;
            }
            let run = c.dense_upper as usize;
            if run != 0 {
                Self::dense_column(
                    &mut x[k - run - first..k - first],
                    &panel_vals[diag_idx - run..diag_idx],
                    v,
                );
            }
            scatter_prefix(k, c, panel_vals, v, x);
        }
    }
}

impl PanelPattern {
    #[doc(hidden)]
    pub fn remove_scatter_cache(&mut self) -> usize {
        for col in &mut self.cols {
            col.scatter = NONE;
            col.runs = NONE;
        }
        self.groups = 0;
        std::mem::take(&mut self.scatter).len()
    }

    pub fn len(&self) -> usize {
        self.cols.len()
    }
    pub fn is_empty(&self) -> bool {
        self.cols.is_empty()
    }

    /// Pivot index of a column in this panel.
    fn pivot(&self, p: usize) -> usize {
        let c = &self.cols[p];
        self.rows[c.start + c.diagonal]
    }
    pub fn sources(&self, p: usize) -> &[usize] {
        let c = &self.cols[p];
        &self.sources[c.start..c.end]
    }
    pub fn lower_start(&self, p: usize) -> usize {
        let c = &self.cols[p];
        c.start + c.diagonal + 1
    }
    pub fn column(&self, p: usize) -> ColumnPattern<'_> {
        let c = &self.cols[p];
        ColumnPattern {
            rows: &self.rows[c.start..c.end],
            diagonal: c.diagonal,
        }
    }

    // Count consecutive pivots whose strict L columns drop exactly
    // the next pivot, leaving the same (possibly gapped) ordered tail.
    pub fn extend_chain(&self, p: usize, next: &[usize]) -> usize {
        let c = &self.cols[p];
        if &self.rows[c.start + c.diagonal + 1..c.end] == next {
            c.chain + 1
        } else {
            1
        }
    }

    fn load(&self, p: usize, input: &[f64], x: &mut [f64]) {
        let c = &self.cols[p];
        if c.input_start != NONE {
            x.fill(0.);
            for &(dst, src) in &self.inputs[c.input_start..c.input_end] {
                x[dst as usize] = input[src as usize];
            }
            return;
        }
        let (dst_chunks, dst_rem) = x.as_chunks_mut::<4>();
        let (src_chunks, src_rem) = self.sources(p).as_chunks::<4>();
        for (d, s) in dst_chunks.iter_mut().zip(src_chunks) {
            *d = s.map(|idx| input[idx]);
        }
        for (v, &s) in dst_rem.iter_mut().zip(src_rem) {
            *v = input[s];
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn push(
        &mut self,
        rows: &[usize],
        diagonal: usize,
        original: usize,
        sources: &[usize],
        zero_slot: usize,
        scatter: Option<&[u16]>,
        chain: usize,
    ) {
        let start = self.rows.len();
        self.rows.extend_from_slice(rows);
        self.sources.extend(rows.iter().map(|&i| sources[i]));
        let mut input_start = NONE;
        let mut input_end = NONE;
        if rows.len() >= 16 && rows.len() <= u32::MAX as usize && zero_slot <= u32::MAX as usize {
            let nz = rows.iter().filter(|&&i| sources[i] != zero_slot).count();
            if nz <= rows.len() / 4 {
                input_start = self.inputs.len();
                for (offset, &i) in rows.iter().enumerate() {
                    let src = sources[i];
                    if src != zero_slot {
                        self.inputs.push((offset as u32, src as u32));
                    }
                }
                input_end = self.inputs.len();
            }
        }
        let offset = self.scatter.len();
        if let Some(indices) = scatter {
            self.scatter.extend_from_slice(indices);
        }
        self.cols.push(Header {
            start,
            end: self.rows.len(),
            diagonal,
            original,
            chain,
            runs: NONE,
            scatter: if scatter.is_some() { offset } else { NONE },
            input_start,
            input_end,
        });
    }

    // U is ordered by pivot, not by level. Stop at the first unresolved
    // pivot even if a later one is already available.
    fn ready_prefix(&self, c: &Header, levels: usize, position: &[(usize, usize)]) -> usize {
        self.rows[c.start..c.start + c.diagonal]
            .iter()
            .take_while(|&&j| position[j].0 < levels)
            .count()
    }

    /// Count complete cached runs in the ready prefix of each dirty column.
    /// For ordinary scatter, estimate work from the first WIDTH pivots.
    pub fn staging_flops(
        &self,
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
        changed: Option<&[bool]>,
    ) -> usize {
        let mut flops = 0;
        'column: for c in &self.cols {
            if c.diagonal < WIDTH || changed.is_some_and(|flags| !flags[c.original]) {
                continue;
            }
            if c.runs != NONE {
                let end = self.ready_prefix(c, previous.len(), position);
                if end < WIDTH {
                    continue;
                }
                let mut offset = c.runs;
                let mut pivots = 0;
                while pivots < end {
                    let width = self.scatter[offset] as usize;
                    let tail = self.scatter[offset + 1] as usize;
                    if pivots + width > end {
                        break;
                    }
                    // Each pivot updates the common tail and every later
                    // pivot in this run, with two flops per update.
                    flops += width * (2 * tail + width - 1);
                    pivots += width;
                    offset += 2 + 3 * width + tail;
                }
                continue;
            }
            let mut products = 0;
            for &j in &self.rows[c.start..c.start + WIDTH] {
                let (l, i) = position[j];
                if l >= previous.len() {
                    continue 'column;
                }
                let pred = &previous[l][i / WIDTH].pattern.cols[i % WIDTH];
                products += pred.end - pred.start - pred.diagonal - 1;
            }
            flops += 2 * products;
        }
        flops
    }

    /// A run stores one destination list for a whole chain of L columns.
    /// Bound both the gather workspace and the u16 addresses. Longer
    /// columns can still use the row map without storing per-product slots.
    pub const RUN_ROWS: usize = 1024;

    /// Cache the last column's runs and return the storage and product
    /// counts. A record is [width, tail length], one [level distance,
    /// panel, L start] per pivot, then the common tail's local destinations.
    pub fn cache_runs(
        &mut self,
        previous: &[Vec<Self>],
        position: &[(usize, usize)],
        local: &[u16],
        limit: usize,
    ) -> Option<(usize, usize)> {
        let c = self.cols.last_mut()?;
        if c.end - c.start > Self::RUN_ROWS || c.scatter != NONE {
            return None;
        }
        let start = self.scatter.len();
        let upper = &self.rows[c.start..c.start + c.diagonal];
        match Self::build_runs(
            upper,
            previous,
            position,
            local,
            &mut self.scatter,
            start + limit,
        ) {
            Some(work) => {
                c.runs = start;
                if (4..=WIDTH).contains(&self.len()) && self.shared_run(self.len() - 4) {
                    self.groups |= 1 << (self.len() - 4);
                }
                Some((self.scatter.len() - start, work))
            }
            None => {
                self.scatter.truncate(start);
                None
            }
        }
    }

    fn build_runs(
        upper: &[usize],
        previous: &[Vec<Self>],
        position: &[(usize, usize)],
        local: &[u16],
        out: &mut Vec<u16>,
        limit: usize,
    ) -> Option<usize> {
        let predecessor = |k: usize| {
            let (l, i) = position[k];
            let panel = &previous[l][i / WIDTH];
            let c = &panel.cols[i % WIDTH];
            (l, i / WIDTH, panel, c)
        };
        let mut work = 0;
        let mut first = 0;
        while first < upper.len() {
            // extend_chain certified each full ordered lower pattern,
            // including the next pivot. Only join consecutive U rows.
            let mut end = first + 1;
            while end < upper.len()
                && upper[end] == upper[end - 1] + 1
                && predecessor(upper[end]).3.chain > end - first
            {
                end += 1;
            }
            let width = end - first;
            let (_, _, panel, last) = predecessor(upper[end - 1]);
            let tail = &panel.rows[last.start + last.diagonal + 1..last.end];
            if out.len() + 2 + 3 * width + tail.len() > limit {
                return None;
            }
            out.extend([width as u16, tail.len() as u16]);
            for &k in &upper[first..end] {
                let (l, panel, _, c) = predecessor(k);
                let start = c.start + c.diagonal + 1;
                work += c.end - start;
                for v in [previous.len() - l, panel, start] {
                    out.push(u16::try_from(v).ok()?);
                }
            }
            out.extend(tail.iter().map(|&row| local[row]));
            first = end;
        }
        Some(work)
    }

    // The run encoding proves consecutive pivot rows and a common ordered
    // lower tail. Matching the first pivot and width therefore suffices,
    // even if the four columns have different local tail destinations.
    fn shared_run(&self, p: usize) -> bool {
        let (a, rest) = self.cols[p..p + 4].split_first().unwrap();
        if a.runs == NONE || a.diagonal < WIDTH {
            return false;
        }
        let width = self.scatter[a.runs] as usize;
        width >= WIDTH
            && width + self.scatter[a.runs + 1] as usize >= 64
            && rest.iter().all(|c| {
                c.runs != NONE
                    && c.diagonal >= width
                    && self.rows[c.start] == self.rows[a.start]
                    && self.scatter[c.runs] as usize == width
            })
    }

    fn stage_four(
        &self,
        p: usize,
        previous: &[Vec<Panel>],
        level: usize,
        input: &[f64],
        work: &mut Scatter,
    ) {
        let mut scratch = [[0.; 4]; Self::RUN_ROWS];
        let first = &self.cols[p];
        let plan = &self.scatter[first.runs..];
        let width = plan[0] as usize;
        let n = plan[1] as usize;
        let addr = &plan[2..2 + 3 * width];
        let rows = &mut scratch[..width + n];
        let slots = |c: &Header| {
            let start = c.runs + 2 + 3 * width;
            &self.scatter[start..start + n]
        };
        for (j, c) in self.cols[p..p + 4].iter().enumerate() {
            let x = &mut work.values[c.start..c.end];
            self.load(p + j, input, x);
            for (row, &v) in rows[..width].iter_mut().zip(&x[..width]) {
                row[j] = v;
            }
            for (row, &s) in rows[width..].iter_mut().zip(slots(c)) {
                row[j] = x[s as usize];
            }
        }
        tile::eliminate_four(rows, width, |k| {
            let &[distance, index, start] = addr[3 * k..].first_chunk().unwrap();
            let panel = &previous[level - distance as usize][index as usize];
            &panel.values[start as usize..]
        });
        for (j, c) in self.cols[p..p + 4].iter().enumerate() {
            let x = &mut work.values[c.start..c.end];
            for (row, v) in rows[..width].iter().zip(&mut x[..width]) {
                *v = row[j];
            }
            for (row, &s) in rows[width..].iter().zip(slots(c)) {
                x[s as usize] = row[j];
            }
            work.prefix[p + j] = Prefix {
                pivots: width,
                offset: c.runs + 2 + 3 * width + n,
            };
        }
    }

    // Only complete runs can be staged before a batch. Resume at the
    // first unscheduled pivot with the same relative level addresses.
    fn apply_runs(
        &self,
        x: &mut [f64],
        previous: &[Vec<Panel>],
        level: usize,
        mut prefix: Prefix,
        end: usize,
    ) -> Prefix {
        let mut scratch = [0.; Self::RUN_ROWS];
        while prefix.pivots < end {
            let plan = &self.scatter[prefix.offset..];
            let width = plan[0] as usize;
            let n = plan[1] as usize;
            let i = prefix.pivots;
            if i + width > end {
                break;
            }
            let addr = &plan[2..2 + 3 * width];
            let slots = &plan[2 + 3 * width..2 + 3 * width + n];
            let lower = |j: usize| {
                let &[distance, index, start] = addr[j * 3..].first_chunk::<3>().unwrap();
                let panel = &previous[level - distance as usize][index as usize];
                let start = start as usize;
                &panel.values[start..start + n + width - j - 1]
            };
            if width == 1 {
                let u = x[i];
                for (&slot, &m) in slots.iter().zip(lower(0)) {
                    x[slot as usize] -= m * u;
                }
            } else {
                // All pivots precede the common tail. Gather it once and
                // apply the same rounded multiply/subtract pairs in order.
                let y = &mut scratch[..width + n];
                y[..width].copy_from_slice(&x[i..i + width]);
                for (v, &s) in y[width..].iter_mut().zip(slots) {
                    *v = x[s as usize];
                }
                let mut j = 0;
                while j + 4 <= width {
                    let [a, b, c, d] = std::array::from_fn(|r| lower(j + r));
                    let (u, dst) = y[j..].split_first_chunk_mut::<4>().unwrap();
                    tile::lower::<false>(u, a, b, c);
                    tile::update(dst, [&a[3..], &b[2..], &c[1..], d], *u);
                    j += 4;
                }
                while j < width {
                    let u = y[j];
                    for (dst, &m) in y[j + 1..].iter_mut().zip(lower(j)) {
                        *dst -= m * u;
                    }
                    j += 1;
                }
                x[i..i + width].copy_from_slice(&y[..width]);
                for (&v, &s) in y[width..].iter().zip(slots) {
                    x[s as usize] = v;
                }
            }
            prefix.pivots += width;
            prefix.offset += 2 + 3 * width + n;
        }
        prefix
    }

    fn is_fused(&self, row: usize) -> bool {
        self.fused
            .get(row / 64)
            .is_some_and(|word| word & (1 << (row % 64)) != 0)
    }

    /// Check the triangle and the complete ordered tail, including its length.
    /// A valid single-column scatter need not be usable as part of a tile.
    fn matching_slots(mut records: &[u16], d: usize) -> bool {
        let [a, b, c, tail] = std::array::from_fn(|_| {
            let len = records[3] as usize;
            let slots = &records[4..4 + len];
            records = &records[4 + len..];
            slots
        });
        let pivots = [(d + 1) as u16, (d + 2) as u16, (d + 3) as u16];
        a.strip_prefix(&pivots) == Some(tail)
            && b.strip_prefix(&pivots[1..]) == Some(tail)
            && c.strip_prefix(&pivots[2..]) == Some(tail)
    }

    pub fn verify_supernode_chains(levels: &mut [Vec<Self>], position: &[(usize, usize)]) {
        for level in 0..levels.len() {
            let (previous, rest) = levels.split_at_mut(level);
            for pattern in &mut rest[0] {
                for c in &pattern.cols {
                    if c.scatter == NONE {
                        continue;
                    }
                    let rows = &pattern.rows[c.start..c.end];
                    let mut offset = c.scatter;
                    let mut d = 0;
                    while d < c.diagonal {
                        let mut width = 1;
                        if d + 4 <= c.diagonal && rows[d + 3] == rows[d] + 3 {
                            let (l, i) = position[rows[d + 3]];
                            if previous[l][i / WIDTH].cols[i % WIDTH].chain >= 4
                                && Self::matching_slots(&pattern.scatter[offset..], d)
                            {
                                let row = c.start + d;
                                pattern.fused.resize(row / 64 + 1, 0);
                                pattern.fused[row / 64] |= 1 << (row % 64);
                                width = 4;
                            }
                        }
                        for _ in 0..width {
                            offset += 4 + pattern.scatter[offset + 3] as usize;
                        }
                        d += width;
                    }
                }
            }
        }
    }
}

// Only normalized L feeds successors. Keep short columns inline and
// reuse one buffer per numeric workspace for longer columns. Both paths
// compare every bit, including the sign of zero.
pub fn lower_matches<'a>(
    before: &[f64],
    scratch: &'a mut Vec<f64>,
) -> impl FnOnce(&[f64]) -> bool + 'a {
    let short = super::short_lower(before);
    if short.is_none() {
        scratch.clear();
        scratch.extend_from_slice(before);
    }
    move |after| match short {
        Some(bits) => super::short_lower(after) == Some(bits),
        None => super::same_stamp(scratch, after),
    }
}

#[derive(Clone, Copy, Default)]
struct Prefix {
    pivots: usize,
    offset: usize,
}

// One workspace for a narrow level. A parallel pass may stage the U
// prefix whose predecessors are all outside the current group of levels.
// The panel still owns the old L until its ordinary dirty check and commit.
#[derive(Default)]
pub struct Scatter {
    pub slots: Vec<usize>,
    prefix: Vec<Prefix>,
    values: Vec<f64>,
}

// Strictly increasing destinations make slot(i) - i nondecreasing.
// Binary search for the first index with the final offset, after checking
// that the suffix is long enough to make contiguous writes worthwhile.
#[inline]
fn suffix_start(n: usize, minimum: usize, slot: &impl Fn(usize) -> usize) -> usize {
    if n < minimum {
        return n;
    }
    let base = slot(n - 1) - (n - 1);
    if slot(0) == base {
        return 0;
    }
    let mut hi = n - minimum;
    if slot(hi) != base + hi {
        return n;
    }
    let mut lo = 1;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if slot(mid) == base + mid {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

#[inline]
fn scatter_column(x: &mut [f64], slot: impl Fn(usize) -> usize, mult: &[f64], u: f64) {
    let split = suffix_start(mult.len(), 8, &slot);
    for (r, &m) in mult[..split].iter().enumerate() {
        x[slot(r)] -= m * u;
    }
    if split < mult.len() {
        let start = slot(split);
        for (y, &m) in x[start..start + mult.len() - split]
            .iter_mut()
            .zip(&mult[split..])
        {
            *y -= m * u;
        }
    }
}

#[inline]
fn scatter_tile(x: &mut [f64], slot: impl Fn(usize) -> usize, cols: [&[f64]; 4], u: [f64; 4]) {
    let n = cols[3].len();
    let split = suffix_start(n, 4, &slot);
    for r in 0..split {
        let y = &mut x[slot(r)];
        for j in 0..4 {
            *y -= cols[j][r] * u[j];
        }
    }
    if split < n {
        let start = slot(split);
        tile::update(
            &mut x[start..start + n - split],
            cols.map(|col| &col[split..]),
            u,
        );
    }
}

impl Scatter {
    #[inline(never)]
    fn prepare_groups(
        &mut self,
        pattern: &PanelPattern,
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
        input: &[f64],
        changed: Option<&[bool]>,
    ) {
        let mut starts = pattern.groups;
        while starts != 0 {
            let p = starts.trailing_zeros() as usize;
            starts &= starts - 1;
            let cols = &pattern.cols[p..p + 4];
            if changed.is_some_and(|flags| cols.iter().any(|c| !flags[c.original])) {
                continue;
            }
            let c = &cols[0];
            let width = pattern.scatter[c.runs] as usize;
            if pattern.ready_prefix(c, previous.len(), position) < width {
                continue;
            }
            self.prefix.resize(pattern.len(), Prefix::default());
            self.values.resize(pattern.rows.len(), 0.);
            let level = position[pattern.pivot(p)].0;
            pattern.stage_four(p, previous, level, input, self);
            starts &= !(0b1111 << p);
        }
    }

    pub fn prepare(
        &mut self,
        panel: &Panel,
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
        input: &[f64],
        changed: Option<&[bool]>,
    ) {
        let pattern = &panel.pattern;
        self.prefix.clear();
        self.prefix.resize(pattern.len(), Prefix::default());
        if pattern.groups != 0 {
            self.prepare_groups(pattern, previous, position, input, changed);
        }
        for (p, c) in pattern.cols.iter().enumerate() {
            if c.diagonal < WIDTH || self.prefix[p].pivots == c.diagonal {
                continue;
            }
            let rows = &pattern.rows[c.start..c.end];
            let end = pattern.ready_prefix(c, previous.len(), position);
            if end < WIDTH
                || changed.is_some_and(|flags| {
                    !flags[c.original] && !lower_changed(&rows[..end], previous, position)
                })
            {
                continue;
            }
            self.values.resize(panel.values.len(), 0.);
            let x = &mut self.values[c.start..c.end];
            let prefix = &mut self.prefix[p];
            if prefix.pivots == 0 {
                pattern.load(p, input, x);
                prefix.offset = c.runs;
            }
            if c.runs != NONE {
                *prefix =
                    pattern.apply_runs(x, previous, position[rows[c.diagonal]].0, *prefix, end);
            } else {
                Self::apply(&mut self.slots, x, rows, 0..end, previous, position);
                self.prefix[p].pivots = end;
            }
        }
    }

    fn apply(
        slots: &mut Vec<usize>,
        x: &mut [f64],
        rows: &[usize],
        pivots: std::ops::Range<usize>,
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
    ) {
        if pivots.is_empty() {
            return;
        }
        // Later predecessors can only write into the remaining suffix.
        // Dense columns never allocate or populate the map.
        let mut mapped = false;
        let mut map_suffix = |slots: &mut Vec<usize>, start: usize| {
            if !mapped {
                slots.resize(position.len(), 0);
                for (i, &row) in rows.iter().enumerate().skip(start) {
                    slots[row] = i;
                }
                mapped = true;
            }
        };
        let predecessor = |j: usize| {
            let (l, i) = position[j];
            let panel = &previous[l][i / WIDTH];
            let c = &panel.pattern.cols[i % WIDTH];
            let lower = c.start + c.diagonal + 1..c.end;
            (
                &panel.pattern.rows[lower.clone()],
                &panel.values[lower],
                c.chain,
            )
        };
        let mut i = pivots.start;
        while i < pivots.end {
            let j = rows[i];
            // The sorted U endpoints certify four consecutive pivots.
            // Their L chain certifies the triangle and every shared row
            // below it. Only independent rows can change execution order.
            if i + 4 <= pivots.end && rows[i + 3] == j + 3 {
                let (tail, d, chain) = predecessor(j + 3);
                if chain >= 4 {
                    let a = predecessor(j).1;
                    let b = predecessor(j + 1).1;
                    let c = predecessor(j + 2).1;
                    let (u, dst) = x[i..].split_first_chunk_mut::<4>().unwrap();
                    tile::lower::<false>(u, a, b, c);
                    let cols = [&a[3..], &b[2..], &c[1..], d];
                    // A subset of equal length is the whole suffix.
                    if tail.len() == dst.len() {
                        tile::update(dst, cols, *u);
                    } else {
                        map_suffix(slots, i + 4);
                        let values = *u;
                        scatter_tile(x, |r| slots[tail[r]], cols, values);
                    }
                    i += 4;
                    continue;
                }
            }
            let (tail, mult, _) = predecessor(j);
            let u = x[i];
            if tail.len() == x.len() - i - 1 {
                for (y, &m) in x[i + 1..].iter_mut().zip(mult) {
                    *y -= m * u;
                }
            } else {
                map_suffix(slots, i + 1);
                scatter_column(x, |r| slots[tail[r]], mult, u);
            }
            i += 1;
        }
    }
}

fn lower_changed(upper: &[usize], previous: &[Vec<Panel>], position: &[(usize, usize)]) -> bool {
    upper.iter().any(|&j| {
        let (l, i) = position[j];
        previous[l][i / WIDTH].lower_changed(i % WIDTH)
    })
}

impl Panel {
    pub fn new(pattern: &Arc<PanelPattern>) -> Self {
        Self {
            pattern: Arc::clone(pattern),
            state: vec![ColumnState::default(); pattern.len()],
            values: vec![0.; pattern.rows.len()],
            lower_scratch: Vec::new(),
            updated: 0,
            root_updated: 0,
            ratio: 0.,
        }
    }

    pub fn column(&self, p: usize) -> Column<'_> {
        let c = &self.pattern.cols[p];
        Column {
            rows: &self.pattern.rows[c.start..c.end],
            values: &self.values[c.start..c.end],
            diagonal: c.diagonal,
        }
    }

    pub fn lower_changed(&self, p: usize) -> bool {
        self.state[p].changed
    }

    /// Recompute one column in fixed ascending pivot order.
    pub fn numeric<const PARTIAL: bool>(
        &mut self,
        p: usize,
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
        input: &[f64],
        dirty: bool,
        slots: Option<&mut Scatter>,
    ) -> bool {
        let c = &self.pattern.cols[p];
        let state = &mut self.state[p];
        if c.end == c.start + 1 {
            state.changed = false; // No lower entries to propagate.
            if dirty {
                state.ratio = super::factor_singleton(
                    &mut self.values[c.start],
                    input[self.pattern.sources[c.start]],
                );
                state.pivot_abs = self.values[c.start].abs();
            }
            return dirty;
        }
        let rows = &self.pattern.rows[c.start..c.end];
        if !dirty && !lower_changed(&rows[..c.diagonal], previous, position) {
            state.changed = false;
            return false;
        }
        let x = &mut self.values[c.start..c.end];
        let unchanged =
            PARTIAL.then(|| lower_matches(&x[c.diagonal + 1..], &mut self.lower_scratch));
        let mut slots = slots;
        let mut prefix = slots
            .as_deref_mut()
            .and_then(|work| work.prefix.get_mut(p))
            .map(std::mem::take)
            .unwrap_or_default();
        let upper_max = if prefix.pivots != 0
            || c.runs != NONE
            || (slots.is_some() && c.scatter == NONE && c.diagonal >= 8)
        {
            if prefix.pivots == 0 {
                prefix.offset = c.runs;
                self.pattern.load(p, input, x);
            } else {
                x.copy_from_slice(&slots.as_ref().unwrap().values[c.start..c.end]);
            }
            if c.runs != NONE {
                if prefix.pivots < c.diagonal {
                    let level = position[rows[c.diagonal]].0;
                    self.pattern
                        .apply_runs(x, previous, level, prefix, c.diagonal);
                }
            } else {
                Scatter::apply(
                    &mut slots.unwrap().slots,
                    x,
                    rows,
                    prefix.pivots..c.diagonal,
                    previous,
                    position,
                );
            }
            super::max_abs(0., x[..c.diagonal].iter().copied())
        } else {
            self.pattern.load(p, input, x);
            Self::scalar_updates(&self.pattern, p, x, previous, position)
        };
        // Use the same columnwise growth budget as GP's PTC check.
        // On failure HELIX discards the static factors and repivots.
        if !upper_max.is_finite()
            || (c.runs != NONE && {
                let peak = super::max_abs(0., self.pattern.sources(p).iter().map(|&s| input[s]));
                upper_max.max(x[c.diagonal].abs())
                    > peak * (crate::linear::BACKWARD_LIMIT / f64::EPSILON)
            })
        {
            state.ratio = 0.;
            return true;
        }
        state.upper_max = upper_max;
        state.pivot_abs = x[c.diagonal].abs();
        state.ratio = super::normalize_lower(x[c.diagonal], &mut x[c.diagonal + 1..]);
        state.changed = unchanged.is_some_and(|same| !same(&x[c.diagonal + 1..]));
        true
    }

    fn scalar_updates(
        pattern: &PanelPattern,
        p: usize,
        x: &mut [f64],
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
    ) -> f64 {
        let c = &pattern.cols[p];
        let rows = &pattern.rows[c.start..c.end];
        let mut offset = c.scatter;
        let mut upper_max = 0_f64;
        let mut d = 0;
        while d < c.diagonal {
            if offset != NONE {
                if pattern.is_fused(c.start + d) {
                    let o0 = offset;
                    let &[dist0, idx0, start0, len0] = pattern.scatter[o0..].first_chunk().unwrap();
                    let o1 = o0 + 4 + len0 as usize;
                    let &[dist1, idx1, start1, len1] = pattern.scatter[o1..].first_chunk().unwrap();
                    let o2 = o1 + 4 + len1 as usize;
                    let &[dist2, idx2, start2, len2] = pattern.scatter[o2..].first_chunk().unwrap();
                    let o3 = o2 + 4 + len2 as usize;
                    let &[dist3, idx3, start3, len3] = pattern.scatter[o3..].first_chunk().unwrap();
                    let m = len3 as usize;
                    let p0 = &previous[previous.len() - dist0 as usize][idx0 as usize];
                    let p1 = &previous[previous.len() - dist1 as usize][idx1 as usize];
                    let p2 = &previous[previous.len() - dist2 as usize][idx2 as usize];
                    let p3 = &previous[previous.len() - dist3 as usize][idx3 as usize];
                    let a = &p0.values[start0 as usize..start0 as usize + m + 3];
                    let b = &p1.values[start1 as usize..start1 as usize + m + 2];
                    let cc = &p2.values[start2 as usize..start2 as usize + m + 1];
                    let dd = &p3.values[start3 as usize..start3 as usize + m];
                    let u4 = x[d..].first_chunk_mut::<4>().unwrap();
                    if !u4[0].is_finite() {
                        return u4[0];
                    }
                    tile::lower::<false>(u4, a, b, cc);
                    let [u, v, w, z] = *u4;
                    if !v.is_finite() {
                        return v;
                    }
                    if !w.is_finite() {
                        return w;
                    }
                    if !z.is_finite() {
                        return z;
                    }
                    upper_max = upper_max
                        .max(u.abs())
                        .max(v.abs())
                        .max(w.abs())
                        .max(z.abs());
                    let o4 = o3 + 4 + m;
                    if m != 0 {
                        let slots3 = &pattern.scatter[o3 + 4..o4];
                        let cols = [&a[3..], &b[2..], &cc[1..], dd];
                        scatter_tile(x, |r| slots3[r] as usize, cols, [u, v, w, z]);
                    }
                    offset = o4;
                    d += 4;
                    continue;
                }
                // Earlier predecessors have finished updating this U slot.
                let u = x[d];
                if !u.is_finite() {
                    return u;
                }
                upper_max = upper_max.max(u.abs());
                let &[distance, index, start, len] =
                    pattern.scatter[offset..].first_chunk().unwrap();
                let panel = &previous[previous.len() - distance as usize][index as usize];
                let start = start as usize;
                let mult = &panel.values[start..start + len as usize];
                offset += 4;
                let slots = &pattern.scatter[offset..offset + len as usize];
                offset += len as usize;
                scatter_column(x, |r| slots[r] as usize, mult, u);
            } else {
                // Earlier predecessors have finished updating this U slot.
                let u = x[d];
                if !u.is_finite() {
                    return u;
                }
                upper_max = upper_max.max(u.abs());
                let (l, i) = position[rows[d]];
                let panel = &previous[l][i / WIDTH];
                let pred = panel.column(i % WIDTH);
                let lower = pred.diagonal + 1;
                let mut next = d + 1;
                // The sorted lower rows are a subset of rows[d+1..].
                // Once the remaining lengths agree, the entire suffix
                // is contiguous. Search only across actual gaps.
                for s in lower..pred.rows.len() {
                    if rows.len() - next == pred.rows.len() - s {
                        for (v, &m) in x[next..].iter_mut().zip(&pred.values[s..]) {
                            *v -= m * u;
                        }
                        break;
                    }
                    let i = pred.rows[s];
                    if rows[next] != i {
                        next += rows[next..].binary_search(&i).unwrap();
                    }
                    let m = pred.values[s];
                    x[next] -= m * u;
                    next += 1;
                }
            }
            d += 1;
        }
        upper_max
    }

    pub fn rank_warning(&self, limit: f64) -> bool {
        // Valid pivots are nonzero, so empty and all-zero upper columns
        // cannot warn. Keep the rounded product, even at equality, since
        // dividing by the maximum can change the boundary decision.
        self.state
            .iter()
            .any(|c| c.upper_max > 0. && c.pivot_abs <= limit * c.upper_max)
    }

    pub fn update(
        &mut self,
        prev: &[Vec<Panel>],
        pos: &[(usize, usize)],
        input: &[f64],
        changed: Option<&[bool]>,
        root: &std::ops::Range<usize>,
        slots: Option<&mut Scatter>,
    ) {
        self.updated = 0;
        self.root_updated = 0;
        // A narrow parallel pass may have already prepared this panel.
        // On wide levels keep any extra workspace local to this job.
        let mut local;
        let local_only = slots.is_none() && self.pattern.groups != 0;
        let mut slots = if self.pattern.groups == 0 {
            slots
        } else {
            local = Scatter::default();
            let work = slots.unwrap_or(&mut local);
            if work.prefix.iter().all(|prefix| prefix.pivots == 0) {
                work.prepare_groups(&self.pattern, prev, pos, input, changed);
            }
            Some(work)
        };
        for p in 0..self.pattern.len() {
            let work = slots
                .as_deref_mut()
                .filter(|_| !local_only || self.pattern.cols[p].runs != NONE);
            let refreshed = if let Some(changed) = changed {
                let dirty = changed[self.pattern.cols[p].original];
                self.numeric::<true>(p, prev, pos, input, dirty, work)
            } else {
                self.numeric::<false>(p, prev, pos, input, true, work)
            };
            if refreshed {
                self.updated += 1;
                self.root_updated += usize::from(root.contains(&self.pattern.pivot(p)));
            }
        }
        self.minimum();
    }
    pub fn minimum(&mut self) {
        self.ratio = self.state.iter().map(|c| c.ratio).fold(1., f64::min);
    }
}

#[cfg(test)]
mod staging_tests;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_sweeps_match_scalar_tiles_pairs_and_dense_runs() -> crate::Result<()> {
        use super::super::solve_plan::solve_tail;
        const N: usize = 24;
        let mut pattern = PanelPattern::default();
        let mut values = Vec::new();
        for k in 0..N {
            // The last tile has a gapped upper prefix. The preceding one
            // has no scatter at all. The first ten pivots exercise two
            // different lower tiles and a pair, followed by a dense column.
            let mut rows: Vec<_> = if k >= 20 {
                std::iter::once(1).chain(14..k).collect()
            } else {
                (0..k).collect()
            };
            let diag = rows.len();
            rows.push(k);
            match k {
                0..=3 => {
                    rows.extend(k + 1..4);
                    rows.extend([5, 7, 9, 10, 12]);
                }
                4..=7 => rows.extend(k + 1..12),
                8 => rows.extend([9, 11, 13, 16]),
                9 => rows.extend([11, 13, 16]),
                10 => rows.extend(11..19),
                _ => {}
            }
            pattern.push(&rows, diag, k, &[0; N], N, None, 1);
            for &i in &rows {
                values.push(if i == k {
                    -2.3
                } else {
                    (1 + (i * 13 + k * 7) % 17) as f64 / 151.
                });
            }
        }
        let position: Vec<_> = (0..N).map(|i| (0, i)).collect();
        let mut patterns = [vec![pattern]];
        let plan = FlatSolvePlan::new(&position, &patterns, values.len(), &[N], None, 0).unwrap();
        assert!(plan.columns[0].forward == FlatLower::Tile);
        assert!(plan.columns[4].forward == FlatLower::DenseTile);
        assert!(plan.columns[8].forward == FlatLower::Pair);
        assert!(plan.columns[10].forward == FlatLower::Dense);
        assert!(plan.columns[19].backward == FlatUpper::Tile);
        assert!(plan.columns[23].backward == FlatUpper::TileWithScatter);
        let mut panel = Panel::new(&Arc::new(patterns[0].pop().unwrap()));
        panel.values = values;
        let levels = [vec![panel]];
        let mut rhs: Vec<_> = (0..N * 16).map(|i| (i + 1) as f64 / 19.).collect();
        rhs[N..2 * N].fill(-0.);
        rhs[2 * N] = 1.;
        rhs[2 * N + 1] = levels[0][0].values[1]; // exact cancellation in the first tile
        rhs[3 * N..4 * N].fill(0.);
        rhs[3 * N + 8] = -0.;
        let mut expected = rhs.clone();
        for x in expected.chunks_mut(N) {
            solve_tail(x, 0, 0, &|k| levels[0][0].column(k), |i| i);
        }
        for workers in [1, 4, 8] {
            let mut actual = rhs.clone();
            crate::linear::parallel_chunks(&mut actual, N, workers, |_, x| {
                plan.sweep_tail(&levels, x, 0, 0, |i| i, None);
            })?;
            for (i, (a, b)) in actual.iter().zip(&expected).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "workers {workers}, slot {i}");
            }
        }
        Ok(())
    }

    #[test]
    fn flat_plan_declines_oversized_storage_and_indices() {
        let mut pattern = PanelPattern::default();
        pattern.push(&[0], 0, 0, &[0], 1, None, 1);
        let mut levels = [vec![pattern]];
        let position = [(0, 0)];
        assert!(FlatSolvePlan::new(&position, &levels, 1, &[1], None, 0).is_some());
        for fill in [0, FlatSolvePlan::MAX_BYTES / size_of::<u32>(), usize::MAX] {
            assert!(FlatSolvePlan::new(&position, &levels, fill, &[1], None, 0).is_none());
        }
        #[cfg(target_pointer_width = "64")]
        {
            let overflow = 1_usize << 32;
            for pos in [(overflow, 0), (0, overflow)] {
                assert!(FlatSolvePlan::new(&[pos], &levels, 1, &[1], None, 0).is_none());
            }
            levels[0][0].rows[0] = overflow;
            assert!(FlatSolvePlan::new(&position, &levels, 1, &[1], None, 0).is_none());
            levels[0][0].rows[0] = 0;
            levels[0][0].cols[0].diagonal = overflow;
            assert!(FlatSolvePlan::new(&position, &levels, 1, &[1], None, 0).is_none());
            levels[0][0].cols[0].diagonal = 0;
            levels[0][0].cols[0].end = overflow;
            assert!(FlatSolvePlan::new(&position, &levels, 1, &[1], None, 0).is_none());
        }
    }

    #[test]
    fn fused_four_column_supernode_scalar_updates_are_zero_ulp() {
        // Four pivots with a gap at row 7, then a long contiguous suffix.
        let tail = [
            5usize, 6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21,
        ];
        let sources = [0usize; 22];
        let mut pred_pat = PanelPattern::default();
        for col in 0..4usize {
            let mut rows = Vec::new();
            for r in col..4 {
                rows.push(r);
            }
            rows.extend_from_slice(&tail);
            pred_pat.push(&rows, 0, col, &sources, sources.len(), None, col + 1);
        }
        let target_rows: Vec<_> = (0..4).chain(5..22).collect();
        let diag = 4usize; // row 5 is pivot of target column
        let mut products = Vec::new();
        for col in 0..4usize {
            let c = &pred_pat.cols[col];
            let lower = &pred_pat.rows[c.start + 1..c.end];
            products.extend([1u16, 0u16, (c.start + 1) as u16, lower.len() as u16]);
            for &r in lower {
                let slot = target_rows.binary_search(&r).unwrap();
                products.push(slot as u16);
            }
        }

        let mut cached_pat = PanelPattern::default();
        cached_pat.push(
            &target_rows,
            diag,
            5,
            &sources,
            sources.len(),
            Some(&products),
            1,
        );
        let mut uncached_pat = PanelPattern::default();
        uncached_pat.push(&target_rows, diag, 5, &sources, sources.len(), None, 1);

        let mut position = [(0, 0); 22];
        for (k, pos) in position[..4].iter_mut().enumerate() {
            *pos = (0, k);
        }
        position[5] = (1, 0);
        // Change just one tail destination to the unused row 7, keeping all
        // four lengths intact. Also exercise a shorter first record.
        let mut differing = PanelPattern::default();
        products[8] = 6;
        differing.push(
            &target_rows,
            diag,
            5,
            &sources,
            sources.len(),
            Some(&products),
            1,
        );
        let mut shorter = PanelPattern::default();
        products[3] -= 1;
        products.remove(8);
        shorter.push(
            &target_rows,
            diag,
            5,
            &sources,
            sources.len(),
            Some(&products),
            1,
        );
        let mut levels = [vec![pred_pat], vec![cached_pat, differing, shorter]];
        PanelPattern::verify_supernode_chains(&mut levels, &position);
        let [mut predecessors, targets] = levels;
        assert!(targets[0].is_fused(0));
        assert!(!targets[1].is_fused(0));
        assert!(!targets[2].is_fused(0));
        let pred_arc = Arc::new(predecessors.pop().unwrap());
        let mut pred_panel = Panel::new(&pred_arc);
        for (idx, v) in pred_panel.values.iter_mut().enumerate() {
            *v = ((idx * 17 + 5) % 29) as f64 * 0.0625 - 0.75;
        }

        let previous = [vec![pred_panel]];
        for seed in [0usize, 1, 2] {
            let init: Vec<f64> = (0..target_rows.len())
                .map(|k| {
                    if seed == 2 && k % 3 == 0 {
                        -0.0
                    } else {
                        ((k * 13 + seed * 7) % 23) as f64 * 0.125 - 1.125
                    }
                })
                .collect();
            for pattern in &targets[1..] {
                let mut expected = init.clone();
                let mut records = pattern.scatter.as_slice();
                for d in 0..diag {
                    let start = records[2] as usize;
                    let n = records[3] as usize;
                    for (r, &dst) in records[4..4 + n].iter().enumerate() {
                        expected[dst as usize] -= previous[0][0].values[start + r] * expected[d];
                    }
                    records = &records[4 + n..];
                }
                let mut got = init.clone();
                Panel::scalar_updates(pattern, 0, &mut got, &previous, &position);
                for (a, b) in got.iter().zip(&expected) {
                    assert_eq!(a.to_bits(), b.to_bits());
                }
            }
            let mut x_scatter = init.clone();
            Scatter::apply(
                &mut Vec::new(),
                &mut x_scatter,
                &target_rows,
                0..diag,
                &previous,
                &position,
            );
            let mut x_single = init.clone();
            let mut slots = Vec::new();
            for d in 0..diag {
                Scatter::apply(
                    &mut slots,
                    &mut x_single,
                    &target_rows,
                    d..d + 1,
                    &previous,
                    &position,
                );
            }
            let mut x_fused = init.clone();
            let mut x_ref = init;
            let max_fused =
                Panel::scalar_updates(&targets[0], 0, &mut x_fused, &previous, &position);
            let max_ref = Panel::scalar_updates(&uncached_pat, 0, &mut x_ref, &previous, &position);
            assert_eq!(max_fused.to_bits(), max_ref.to_bits());
            for (i, (a, b)) in x_fused.iter().zip(&x_ref).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "seed {seed} slot {i}");
                assert_eq!(x_scatter[i].to_bits(), b.to_bits());
                assert_eq!(x_single[i].to_bits(), b.to_bits());
            }
        }
    }

    #[test]
    fn sparse_panel_load_preserves_signed_zero_and_fill_bits() {
        let zero_slot = 4usize;
        let input = [1.25, -0.0, -3.5, 0.0, 0.0];
        let rows: Vec<usize> = (0..20).collect();
        let mut sources = vec![zero_slot; 20];
        sources[2] = 0;
        sources[7] = 1; // -0.0 must be preserved!
        sources[15] = 2;
        sources[19] = 3;
        let mut pat = PanelPattern::default();
        pat.push(&rows, 5, 0, &sources, zero_slot, None, 1);
        assert_ne!(pat.cols[0].input_start, NONE);
        let mut x = vec![f64::NAN; 20];
        pat.load(0, &input, &mut x);
        for (i, &v) in x.iter().enumerate() {
            let expected = input[sources[i]];
            assert_eq!(v.to_bits(), expected.to_bits(), "row {i}");
        }
    }
}
