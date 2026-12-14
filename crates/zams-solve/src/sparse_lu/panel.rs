//! A bounded group of independent columns in one elimination level. Factor
//! values, row numbers and input slots are contiguous within each group.
use super::NONE;

pub(super) const WIDTH: usize = 32;

struct Header {
    start: usize,
    end: usize,
    diagonal: usize,
    scatter: usize,
    original: usize,
    ratio: f64,
    changed: bool,
}

#[derive(Default)]
pub(super) struct Panel {
    cols: Vec<Header>,
    rows: Vec<usize>,
    pub values: Vec<f64>,
    sources: Vec<usize>,
    scatter: Vec<usize>,
    pub tree_index: usize,
    pub updated: usize,
    pub ratio: f64,
}

pub(super) struct Column<'a> {
    pub rows: &'a [usize],
    pub values: &'a [f64],
    pub diagonal: usize,
}

impl Panel {
    pub fn len(&self) -> usize {
        self.cols.len()
    }
    pub fn sources(&self, p: usize) -> &[usize] {
        let c = &self.cols[p];
        &self.sources[c.start..c.end]
    }
    pub fn column(&self, p: usize) -> Column<'_> {
        let c = &self.cols[p];
        Column {
            rows: &self.rows[c.start..c.end],
            values: &self.values[c.start..c.end],
            diagonal: c.diagonal,
        }
    }
    pub fn push(
        &mut self,
        rows: &[usize],
        diagonal: usize,
        original: usize,
        sources: &[usize],
        scatter: Option<&[usize]>,
    ) {
        let start = self.rows.len();
        self.rows.extend_from_slice(rows);
        self.values.resize(self.rows.len(), 0.);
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
            ratio: 0.,
            changed: false,
        });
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
        let c = &mut self.cols[p];
        let rows = &self.rows[c.start..c.end];
        if !dirty
            && rows[..c.diagonal].iter().all(|&j| {
                let (l, i) = position[j];
                !previous[l][i / WIDTH].cols[i % WIDTH].changed
            })
        {
            c.changed = false;
            return false;
        }
        let x = &mut self.values[c.start..c.end];
        for (v, &s) in x.iter_mut().zip(&self.sources[c.start..c.end]) {
            *v = input[s];
        }
        let mut offset = c.scatter;
        for d in 0..c.diagonal {
            let (l, i) = position[rows[d]];
            let pred = previous[l][i / WIDTH].column(i % WIDTH);
            let u = x[d];
            let lower = pred.diagonal + 1;
            if offset != NONE {
                let mult = &pred.values[lower..];
                for (&dst, &m) in self.scatter[offset..offset + mult.len()].iter().zip(mult) {
                    x[dst] -= m * u;
                }
                offset += mult.len();
            } else {
                let mut next = d + 1;
                for (&i, &m) in pred.rows[lower..].iter().zip(&pred.values[lower..]) {
                    next += rows[next..].binary_search(&i).unwrap();
                    x[next] -= m * u;
                    next += 1;
                }
            }
        }
        let diag = x[c.diagonal];
        let lower = &x[c.diagonal + 1..];
        let max = lower.iter().map(|x| x.abs()).fold(diag.abs(), f64::max);
        c.changed = !lower.is_empty();
        if !super::healthy(diag, max) || !x.iter().all(|v| v.is_finite()) {
            c.ratio = 0.;
            return true;
        }
        c.ratio = diag.abs() / max;
        for v in &mut x[c.diagonal + 1..] {
            *v /= diag;
        }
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
        for p in 0..self.cols.len() {
            let dirty = !partial || changed[self.cols[p].original];
            self.updated += usize::from(self.numeric(p, prev, pos, input, dirty));
        }
        self.minimum();
    }
    pub fn minimum(&mut self) {
        self.ratio = self.cols.iter().map(|c| c.ratio).fold(1., f64::min);
    }
}
