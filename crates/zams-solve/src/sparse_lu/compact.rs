//! Serial HELIX schedule for blocks small enough to track dirty columns
//! in one word. Flatten the symbolic panels once, preserving pivot order.
use super::{helix::HelixLu, panel::Column};

struct Header {
    start: usize,
    diag: usize,
    end: usize,
    products: std::ops::Range<usize>,
    dependencies: u64,
    ratio: f64,
    upper_max: f64,
}

pub(super) struct Compact {
    cols: Vec<Header>,
    rows: Vec<usize>,
    sources: Vec<usize>,
    values: Vec<f64>,
    // Absolute slots of destination, multiplier and upper entry.
    products: Vec<[u16; 3]>,
}

impl Compact {
    pub fn new<'a>(
        perm: &[usize],
        nnz: usize,
        column: impl Fn(usize) -> (Column<'a>, &'a [usize]),
    ) -> Option<Self> {
        // At most 64² factor slots. Bound the expansion for dense updates.
        if perm.len() > 64 || perm.is_empty() {
            return None;
        }
        let mut cols: Vec<Header> = Vec::with_capacity(perm.len());
        let mut rows = Vec::new();
        let mut sources = Vec::new();
        let mut products = Vec::new();
        let mut slots = [0u16; 64];
        for (k, &j) in perm.iter().enumerate() {
            let (c, src) = column(k);
            let start = rows.len();
            for (s, &row) in c.rows.iter().enumerate() {
                slots[row] = (start + s) as u16;
            }
            let first = products.len();
            let mut dependencies = 1u64 << j;
            for (d, &p) in c.rows[..c.diagonal].iter().enumerate() {
                let pred = &cols[p];
                let lower = pred.diag + 1..pred.end;
                if products.len() + lower.len() > 4 * nnz {
                    return None;
                }
                if !lower.is_empty() {
                    dependencies |= pred.dependencies;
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
                ratio: 0.,
                upper_max: 0.,
            });
        }
        Some(Self {
            cols,
            values: vec![0.; rows.len()],
            rows,
            sources,
            products,
        })
    }

    pub fn column(&self, k: usize) -> Column<'_> {
        let c = &self.cols[k];
        Column {
            rows: &self.rows[c.start..c.end],
            values: &self.values[c.start..c.end],
            diagonal: c.diag - c.start,
        }
    }

    pub fn numeric(&mut self, input: &[f64], dirty: u64) -> (f64, u64) {
        let x = &mut self.values;
        let mut ratio = 1_f64;
        let mut updated = 0;
        for c in &mut self.cols {
            if c.dependencies & dirty != 0 {
                updated += 1;
                for (v, &s) in x[c.start..c.end]
                    .iter_mut()
                    .zip(&self.sources[c.start..c.end])
                {
                    *v = input[s];
                }
                for &[dst, m, u] in &self.products[c.products.clone()] {
                    x[dst as usize] -= x[m as usize] * x[u as usize];
                }
                let diag = x[c.diag];
                let lower = &x[c.diag + 1..c.end];
                let max = lower.iter().fold(diag.abs(), |a, v| a.max(v.abs()));
                if !super::healthy(diag, max) || !x[c.start..c.end].iter().all(|v| v.is_finite()) {
                    return (0., updated);
                }
                c.upper_max = x[c.start..c.diag].iter().fold(0_f64, |a, v| a.max(v.abs()));
                c.ratio = diag.abs() / max;
                for v in &mut x[c.diag + 1..c.end] {
                    *v /= diag;
                }
            }
            ratio = ratio.min(c.ratio);
        }
        (ratio, updated)
    }

    pub fn rank_warning(&self, n: usize) -> bool {
        let limit = super::pivot_warning_threshold(n);
        self.cols
            .iter()
            .any(|c| self.values[c.diag].abs() <= limit * c.upper_max)
    }

    pub fn solve(&self, lu: &HelixLu, ends: &[usize], rhs: &mut [f64], work: &mut [f64]) {
        for (v, &i) in work.iter_mut().zip(&lu.row_perm) {
            *v = rhs[i] * lu.row_scale[i];
        }
        // With <=64 sources a coupling row never needs segmented reduction.
        // Visit solved columns in descending order, as in SolvePlan::dense.
        for (id, &end) in ends.iter().enumerate().rev() {
            let first = if id == 0 { 0 } else { ends[id - 1] };
            for k in first..end {
                let v = work[k];
                if v != 0. {
                    let c = &self.cols[k];
                    for s in c.diag + 1..c.end {
                        work[self.rows[s]] -= self.values[s] * v;
                    }
                }
            }
            for k in (first..end).rev() {
                let c = &self.cols[k];
                let v = work[k] / self.values[c.diag];
                work[k] = v;
                if v != 0. {
                    for s in c.start..c.diag {
                        work[self.rows[s]] -= self.values[s] * v;
                    }
                    for &(i, s) in &lu.off_block[k] {
                        work[i] -= lu.input[s] * v;
                    }
                }
            }
        }
        for (&j, &v) in lu.perm.iter().zip(work.iter()) {
            rhs[j] = v * lu.col_scale[j];
        }
    }
}
