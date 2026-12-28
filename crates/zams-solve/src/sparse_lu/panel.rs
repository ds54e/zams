//! A bounded group of independent columns in one elimination level. Factor
//! values, row numbers and input slots are contiguous within each group.
use super::NONE;
use std::sync::Arc;

pub(super) const WIDTH: usize = 32;

struct Header {
    start: usize,
    end: usize,
    diagonal: usize,
    scatter: usize,
    original: usize,
}

#[derive(Default)]
pub(super) struct PanelPattern {
    cols: Vec<Header>,
    rows: Vec<usize>,
    sources: Vec<usize>,
    // Per cached U entry: distance to its earlier level, panel index,
    // start and length of L, then one destination per multiplier.
    scatter: Vec<u16>,
    pub tree_index: usize,
}

#[derive(Clone, Copy, Default)]
struct ColumnState {
    ratio: f64,
    pivot_abs: f64,
    upper_max: f64,
    changed: bool,
}

pub(super) struct Panel {
    pub pattern: Arc<PanelPattern>,
    state: Vec<ColumnState>,
    pub values: Vec<f64>,
    lower_scratch: Vec<f64>,
    pub updated: usize,
    /// Those within the static root, for telemetry.
    pub root_updated: usize,
    pub ratio: f64,
}

pub(super) struct ColumnPattern<'a> {
    pub rows: &'a [usize],
    pub diagonal: usize,
}

pub(super) struct Column<'a, I = usize> {
    pub rows: &'a [I],
    pub values: &'a [f64],
    pub diagonal: usize,
}

pub(super) trait SolveRow: Copy {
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

struct FlatColumn {
    level: u32,
    panel: u32,
    values: std::ops::Range<u32>,
    rows: std::ops::Range<u32>,
    diagonal: u32,
}

// One immutable copy per symbolic analysis, in triangular solve order.
// Values stay in the panels so even a partial refactor is visible immediately.
pub(super) struct FlatSolvePlan {
    columns: Vec<FlatColumn>,
    rows: Vec<u32>,
}

impl FlatSolvePlan {
    const MAX_BYTES: usize = 64 * 1024 * 1024;

    pub fn new(
        position: &[(usize, usize)],
        levels: &[Vec<PanelPattern>],
        fill: usize,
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
            let values = narrow(c.start)?..narrow(c.end)?;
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
                values,
                rows: narrow(start)?..narrow(end)?,
                diagonal,
            });
            for &row in src {
                rows.push(narrow(row)?);
            }
        }
        (rows.len() == fill).then_some(Self { columns, rows })
    }

    #[inline(always)]
    pub fn column<'a>(&'a self, levels: &'a [Vec<Panel>], k: usize) -> Column<'a, u32> {
        let c = &self.columns[k];
        let panel = &levels[c.level as usize][c.panel as usize];
        Column {
            rows: &self.rows[c.rows.start as usize..c.rows.end as usize],
            values: &panel.values[c.values.start as usize..c.values.end as usize],
            diagonal: c.diagonal as usize,
        }
    }
}

impl PanelPattern {
    #[cfg(test)]
    pub(super) fn remove_scatter_cache(&mut self) -> usize {
        for col in &mut self.cols {
            col.scatter = NONE;
        }
        std::mem::take(&mut self.scatter).len()
    }

    pub fn len(&self) -> usize {
        self.cols.len()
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
    pub fn push(
        &mut self,
        rows: &[usize],
        diagonal: usize,
        original: usize,
        sources: &[usize],
        scatter: Option<&[u16]>,
    ) {
        let start = self.rows.len();
        self.rows.extend_from_slice(rows);
        self.sources.extend(rows.iter().map(|&i| sources[i]));
        let offset = self.scatter.len();
        if let Some(indices) = scatter {
            self.scatter.extend_from_slice(indices);
        }
        self.cols.push(Header {
            start,
            end: self.rows.len(),
            diagonal,
            original,
            scatter: if scatter.is_some() { offset } else { NONE },
        });
    }
}

// Only normalized L feeds successors. Keep short columns inline and
// reuse one buffer per numeric workspace for longer columns. Both paths
// compare every bit, including the sign of zero.
pub(super) fn lower_matches<'a>(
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
        slots: Option<&mut Vec<usize>>,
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
        if !dirty
            && rows[..c.diagonal].iter().all(|&j| {
                let (l, i) = position[j];
                !previous[l][i / WIDTH].state[i % WIDTH].changed
            })
        {
            state.changed = false;
            return false;
        }
        let x = &mut self.values[c.start..c.end];
        let unchanged =
            PARTIAL.then(|| lower_matches(&x[c.diagonal + 1..], &mut self.lower_scratch));
        for (v, &s) in x.iter_mut().zip(&self.pattern.sources[c.start..c.end]) {
            *v = input[s];
        }
        // An uncached, wide column can have many gapped predecessors.
        // Index its rows once instead of searching each gap. Every L row
        // we read is in this column, so stale slots need no clearing.
        let row_map = slots
            .filter(|_| c.scatter == NONE && c.diagonal >= 8)
            .map(|map| {
                map.resize(position.len(), 0);
                for (slot, &row) in rows.iter().enumerate() {
                    map[row] = slot;
                }
                map.as_slice()
            });
        let mut offset = c.scatter;
        let mut upper_max = 0_f64;
        for d in 0..c.diagonal {
            // Earlier predecessors have finished updating this U slot.
            let u = x[d];
            if !u.is_finite() {
                state.ratio = 0.;
                return true;
            }
            upper_max = upper_max.max(u.abs());
            if offset != NONE {
                let &[distance, index, start, len] =
                    self.pattern.scatter[offset..].first_chunk().unwrap();
                let panel = &previous[previous.len() - distance as usize][index as usize];
                let start = start as usize;
                let mult = &panel.values[start..start + len as usize];
                offset += 4;
                let slots = &self.pattern.scatter[offset..offset + len as usize];
                offset += len as usize;
                // Slots increase strictly within a predecessor, so the two
                // endpoints certify a dense run. Skip this check on short
                // scatters where the indexed loop costs less than the setup.
                if slots.len() >= 8
                    && slots[slots.len() - 1] as usize + 1 == slots[0] as usize + slots.len()
                {
                    let start = slots[0] as usize;
                    for (v, &m) in x[start..start + mult.len()].iter_mut().zip(mult) {
                        *v -= m * u;
                    }
                } else {
                    for (&dst, &m) in slots.iter().zip(mult) {
                        x[dst as usize] -= m * u;
                    }
                }
            } else {
                let (l, i) = position[rows[d]];
                let panel = &previous[l][i / WIDTH];
                let pred = panel.column(i % WIDTH);
                let lower = pred.diagonal + 1;
                let mut next = d + 1;
                if let Some(map) = row_map.filter(|_| pred.rows.len() - lower != rows.len() - next)
                {
                    for (row, m) in pred.lower() {
                        x[map[row]] -= m * u;
                    }
                    continue;
                }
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
        }
        state.upper_max = upper_max;
        state.pivot_abs = x[c.diagonal].abs();
        state.ratio = super::normalize_lower(x[c.diagonal], &mut x[c.diagonal + 1..]);
        state.changed = unchanged.is_some_and(|same| !same(&x[c.diagonal + 1..]));
        true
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
        mut slots: Option<&mut Vec<usize>>,
    ) {
        self.updated = 0;
        self.root_updated = 0;
        for p in 0..self.pattern.len() {
            let refreshed = if let Some(changed) = changed {
                let dirty = changed[self.pattern.cols[p].original];
                self.numeric::<true>(p, prev, pos, input, dirty, slots.as_deref_mut())
            } else {
                self.numeric::<false>(p, prev, pos, input, true, slots.as_deref_mut())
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
mod tests {
    use super::*;

    #[test]
    fn flat_plan_declines_oversized_storage_and_indices() {
        let mut pattern = PanelPattern::default();
        pattern.push(&[0], 0, 0, &[0], None);
        let mut levels = [vec![pattern]];
        let position = [(0, 0)];
        assert!(FlatSolvePlan::new(&position, &levels, 1).is_some());
        for fill in [0, FlatSolvePlan::MAX_BYTES / size_of::<u32>(), usize::MAX] {
            assert!(FlatSolvePlan::new(&position, &levels, fill).is_none());
        }
        #[cfg(target_pointer_width = "64")]
        {
            let overflow = 1_usize << 32;
            for pos in [(overflow, 0), (0, overflow)] {
                assert!(FlatSolvePlan::new(&[pos], &levels, 1).is_none());
            }
            levels[0][0].rows[0] = overflow;
            assert!(FlatSolvePlan::new(&position, &levels, 1).is_none());
            levels[0][0].rows[0] = 0;
            levels[0][0].cols[0].diagonal = overflow;
            assert!(FlatSolvePlan::new(&position, &levels, 1).is_none());
            levels[0][0].cols[0].diagonal = 0;
            levels[0][0].cols[0].end = overflow;
            assert!(FlatSolvePlan::new(&position, &levels, 1).is_none());
        }
    }
}
