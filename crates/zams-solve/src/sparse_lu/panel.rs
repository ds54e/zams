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
    scatter: Vec<u16>,
    pub tree_index: usize,
}

#[derive(Clone, Copy, Default)]
struct ColumnState {
    ratio: f64,
    changed: bool,
}

pub(super) struct Panel {
    pub pattern: Arc<PanelPattern>,
    state: Vec<ColumnState>,
    pub values: Vec<f64>,
    pub updated: usize,
    pub ratio: f64,
}

pub(super) struct ColumnPattern<'a> {
    pub rows: &'a [usize],
    pub diagonal: usize,
}

pub(super) struct Column<'a> {
    pub rows: &'a [usize],
    pub values: &'a [f64],
    pub diagonal: usize,
}

impl PanelPattern {
    pub fn len(&self) -> usize {
        self.cols.len()
    }
    pub fn sources(&self, p: usize) -> &[usize] {
        let c = &self.cols[p];
        &self.sources[c.start..c.end]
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

impl Panel {
    pub fn new(pattern: &Arc<PanelPattern>) -> Self {
        Self {
            pattern: Arc::clone(pattern),
            state: vec![ColumnState::default(); pattern.len()],
            values: vec![0.; pattern.rows.len()],
            updated: 0,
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

    /// Recompute one column in fixed ascending pivot order.
    pub fn numeric(
        &mut self,
        p: usize,
        previous: &[Vec<Panel>],
        position: &[(usize, usize)],
        input: &[f64],
        dirty: bool,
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
        for (v, &s) in x.iter_mut().zip(&self.pattern.sources[c.start..c.end]) {
            *v = input[s];
        }
        state.changed = c.diagonal + 1 < x.len();
        let mut offset = c.scatter;
        for d in 0..c.diagonal {
            // Earlier predecessors have finished updating this U slot.
            let u = x[d];
            if !u.is_finite() {
                state.ratio = 0.;
                return true;
            }
            let (l, i) = position[rows[d]];
            let panel = &previous[l][i / WIDTH];
            if offset != NONE {
                let pred = &panel.pattern.cols[i % WIDTH];
                let mult = &panel.values[pred.start + pred.diagonal + 1..pred.end];
                let slots = &self.pattern.scatter[offset..offset + mult.len()];
                offset += mult.len();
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
                let pred = panel.column(i % WIDTH);
                let lower = pred.diagonal + 1;
                // The sorted lower rows are a subset of rows[d+1..].
                // Once the remaining lengths agree, the entire suffix
                // is contiguous. Search only across actual gaps.
                let mut next = d + 1;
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
        state.ratio = super::normalize_lower(x[c.diagonal], &mut x[c.diagonal + 1..]);
        true
    }

    pub fn update(
        &mut self,
        prev: &[Vec<Panel>],
        pos: &[(usize, usize)],
        input: &[f64],
        partial: bool,
        changed: &[bool],
    ) {
        self.updated = 0;
        for p in 0..self.pattern.len() {
            let dirty = !partial || changed[self.pattern.cols[p].original];
            self.updated += usize::from(self.numeric(p, prev, pos, input, dirty));
        }
        self.minimum();
    }
    pub fn minimum(&mut self) {
        self.ratio = self.state.iter().map(|c| c.ratio).fold(1., f64::min);
    }
}
