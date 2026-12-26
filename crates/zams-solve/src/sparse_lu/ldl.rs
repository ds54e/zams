//! Left-looking LDLᵀ on the free principal submatrix of a grounded RC network.
//! A panel stores its diagonal block and rectangular tail in row-major order.
//! The diagonal holds D, the unit diagonal of L is implicit.
use super::{ordering, CscPattern, Matrix};
use crate::linear::{all_finite, schur_warning_threshold, Metrics, RELATIVE_LIMIT};
use std::sync::Arc;

// Bump whenever the arithmetic schedule or certificate changes.
pub(crate) const FINGERPRINT: u64 = 0x4c444c01;
const END: u32 = u32::MAX;
const WIDTH: usize = 32;
const MAX_BYTES: usize = (16u64 << 30) as usize;
const LDL_LIMIT: f64 = 1e-11;

#[derive(Debug)]
pub(crate) struct Plan {
    rails: Vec<(usize, usize, f64)>,
    order: Vec<usize>,
    inverse: Vec<u32>,
    panels: Vec<Panel>,
    rows: Vec<u32>,
    updates: Option<Updates>,
    slots: usize,
    scalar_tree: bool,
}

#[derive(Debug)]
struct Panel {
    col: u32,
    width: u32,
    start: usize,
    end: usize,
    offset: usize,
}

// Each child's sorted tail intersects a sequence of later panels. Bucket
// the child IDs once in increasing order, exactly as in the numeric sort.
#[derive(Debug)]
struct Updates {
    ends: Vec<usize>,
    children: Vec<u32>,
}

impl Updates {
    fn new(panels: &[Panel], rows: &[u32], mut owner: Vec<u32>) -> Self {
        for (id, p) in panels.iter().enumerate() {
            owner[p.col as usize..(p.col + p.width) as usize].fill(id as u32);
        }
        let panel = |r: u32| owner[r as usize] as usize;
        let edges = || {
            panels.iter().enumerate().flat_map(|(id, p)| {
                rows[p.start + p.width as usize..p.end]
                    .chunk_by(|&a, &b| panel(a) == panel(b))
                    .map(move |run| (id as u32, panel(run[0])))
            })
        };
        let mut ends = vec![0; panels.len() + 1];
        for (_, parent) in edges() {
            ends[parent + 1] += 1;
        }
        let mut count = 0;
        for end in &mut ends[1..] {
            count += std::mem::replace(end, count);
        }
        let mut children = vec![0; count];
        for (id, parent) in edges() {
            let dst = &mut ends[parent + 1];
            children[*dst] = id;
            *dst += 1;
        }
        Self { ends, children }
    }
}

#[derive(Debug)]
pub(crate) struct Factor {
    plan: Arc<Plan>,
    data: Vec<f64>,
}

// Intrusive lists avoid storing a second copy of the filled graph. In
// symbolic analysis a panel is consumed by its first parent. In numeric
// assembly it migrates through the panels intersecting its tail.
struct Lists {
    head: Vec<u32>,
    next: Vec<u32>,
}
impl Lists {
    fn new(n: usize) -> Self {
        Self {
            head: vec![END; n],
            next: vec![END; n],
        }
    }
    fn push(&mut self, row: u32, panel: usize) {
        self.next[panel] = std::mem::replace(&mut self.head[row as usize], panel as u32);
    }
    fn drain(&mut self, row: usize, out: &mut Vec<u32>) {
        let mut i = std::mem::replace(&mut self.head[row], END);
        while i != END {
            out.push(i);
            i = self.next[i as usize];
        }
    }
}

impl Plan {
    pub(crate) fn build(
        a: &Matrix,
        rails: Vec<(usize, usize, f64)>,
    ) -> crate::Result<Option<Arc<Self>>> {
        Self::limited(a, rails, MAX_BYTES)
    }

    fn limited(
        a: &Matrix,
        rails: Vec<(usize, usize, f64)>,
        budget: usize,
    ) -> crate::Result<Option<Arc<Self>>> {
        let over_budget = || crate::error("LDL transpose factor exceeds sparse storage budget");
        let dim = a.dim();
        if dim >= END as usize || dim > budget / 256 || a.nnz() > budget / 32 {
            return Err(over_budget());
        }
        let mut inverse = vec![0; dim];
        for &(node, branch, sign) in &rails {
            if node >= dim
                || branch >= dim
                || sign.abs() != 1.
                || node == branch
                || inverse[node] == END
                || inverse[branch] == END
            {
                return Ok(None);
            }
            inverse[node] = END;
            inverse[branch] = END;
        }
        let mut order = Vec::with_capacity(dim - 2 * rails.len());
        for (i, id) in inverse.iter_mut().enumerate() {
            if *id != END {
                *id = order.len() as u32;
                order.push(i);
            }
        }
        let n = order.len();
        let mut graph = CscPattern {
            n,
            col_ptr: Vec::with_capacity(n + 1),
            row_idx: Vec::with_capacity(a.nnz()),
        };
        graph.col_ptr.push(0);
        for &i in &order {
            for &(j, _) in a.row(i) {
                let Some(&v) = inverse.get(j) else {
                    return Ok(None);
                };
                if v != END {
                    graph.row_idx.push(v as usize);
                }
            }
            graph.col_ptr.push(graph.row_idx.len());
        }
        // A connected ladder is a single wide AMD tree. peel_tree emits
        // both ends at every depth, breaking ties by increasing vertex ID.
        let neighbors = |j| graph.row_idx[graph.column(j)].iter().copied();
        let ladder =
            n >= 2048 && (0..n).all(|j| neighbors(j).eq(j.saturating_sub(1)..=(j + 1).min(n - 1)));
        let perm = if ladder {
            (0..n)
                .map(|k| if k % 2 == 0 { k / 2 } else { n - 1 - k / 2 })
                .collect()
        } else {
            ordering::btf_amd(&graph, &(0..n).collect::<Vec<_>>()).0
        };
        drop(graph);
        order = perm.into_iter().map(|j| order[j]).collect();
        for (j, &i) in order.iter().enumerate() {
            inverse[i] = j as u32;
        }

        let mut lists = Lists::new(n);
        let mut panels = Vec::<Panel>::with_capacity(n);
        let mut rows = Vec::<u32>::with_capacity(2 * n);
        let mut slots = 0;
        let mut column = Vec::new();
        let mut children = Vec::new();
        for (j, &i) in order.iter().enumerate() {
            column.clear();
            column.push(j as u32);
            column.extend(
                a.row(i)
                    .iter()
                    .map(|&(r, _)| inverse[r])
                    .filter(|&r| r != END && r as usize > j),
            );
            lists.drain(j, &mut children);
            for child in children.drain(..) {
                let p = &panels[child as usize];
                column.extend_from_slice(&rows[p.start + p.width as usize + 1..p.end]);
            }
            if column.len() > 2 {
                column.sort_unstable();
                column.dedup();
            }
            // Fundamental supernodes only. Identical trailing structure
            // guarantees that a child panel needs just one scatter map.
            if let Some(p) = panels.last_mut().filter(|p| {
                p.end - p.start > 2
                    && p.width < WIDTH as u32
                    && rows[p.start + p.width as usize..p.end] == column
            }) {
                p.width += 1;
                slots += p.end - p.start;
            } else {
                rows.try_reserve(column.len()).map_err(|_| over_budget())?;
                panels.push(Panel {
                    col: j as u32,
                    width: 1,
                    start: rows.len(),
                    end: rows.len() + column.len(),
                    offset: slots,
                });
                rows.extend_from_slice(&column);
                slots += column.len();
            }
            if slots > budget / 8 || slots * 8 + rows.len() * 4 + n * 96 > budget {
                return Err(over_budget());
            }
            if column.len() > 1 {
                lists.push(column[1], panels.len() - 1);
            }
        }
        let scalar_tree = panels.iter().all(|p| p.end - p.start <= 2);
        // Keep the original streaming lists if the extra index would
        // exceed the plan budget. Reuse the symbolic list heads as scratch.
        let updates = (!scalar_tree && slots * 8 + rows.len() * 8 + n * 104 <= budget)
            .then(|| Updates::new(&panels, &rows, lists.head));
        Ok(Some(Arc::new(Self {
            rails,
            order,
            inverse,
            scalar_tree,
            updates,
            panels,
            rows,
            slots,
        })))
    }

    pub(crate) fn histogram(&self) -> [usize; WIDTH] {
        let mut counts = [0; WIDTH];
        for p in &self.panels {
            counts[p.width as usize - 1] += 1;
        }
        counts
    }

    pub(crate) fn factor(self: &Arc<Self>, a: &Matrix, mut data: Vec<f64>) -> Option<Factor> {
        if a.dim() != self.inverse.len() {
            return None;
        }
        // Each nonzero upper entry must match a unique lower entry. Equal
        // counts exclude extra lower entries without a second reverse lookup.
        // Only positive zero may stand in for an absent coordinate.
        let mut balance = 0isize;
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                if j >= a.dim() || !v.is_finite() {
                    return None;
                }
                if i == j || v.to_bits() == 0 {
                    continue;
                }
                if i < j && v.to_bits() != entry(a, j, i).to_bits() {
                    return None;
                }
                balance += if i < j { 1 } else { -1 };
            }
        }
        if balance != 0 {
            return None;
        }
        for &(node, branch, sign) in &self.rails {
            if a.get(branch, node) != sign
                || a.row(branch).iter().any(|&(j, v)| j != node && v != 0.)
            {
                return None;
            }
        }
        if !self.scalar_tree || data.len() != self.slots {
            data.clear();
            data.try_reserve_exact(self.slots).ok()?;
            data.resize(self.slots, 0.);
        }
        let threshold = schur_warning_threshold(a.dim());
        // With at most one later neighbor per vertex, a scalar pivot
        // changes only the parent diagonal. No scatter map or update lists.
        if self.scalar_tree {
            for (p, &i) in self.panels.iter().zip(&self.order) {
                // Every slot is overwritten. Keep the unmodified diagonal
                // in the parent edge until the pivot check consumes it.
                let d = entry(a, i, i);
                data[p.offset] = d;
                if p.end - p.start == 2 {
                    data[p.offset + 1] = d;
                }
            }
            for (p, &i) in self.panels.iter().zip(&self.order) {
                let d = data[p.offset];
                let original = if p.end - p.start == 2 {
                    data[p.offset + 1]
                } else {
                    entry(a, i, i)
                };
                if !(d.is_finite() && d > 0. && d > threshold * original) {
                    return None;
                }
                if p.end - p.start == 2 {
                    let parent = self.rows[p.start + 1] as usize;
                    let v = entry(a, i, self.order[parent]);
                    let l = v / d;
                    if !l.is_finite() {
                        return None;
                    }
                    data[p.offset + 1] = l;
                    data[self.panels[parent].offset] -= l * v;
                }
            }
            return Some(Factor {
                plan: self.clone(),
                data,
            });
        }
        let mut map = vec![0u32; self.order.len()];
        let streaming = self.updates.is_none();
        let mut lists = Lists::new(if streaming { self.order.len() } else { 0 });
        let mut cursors = vec![0; self.panels.len()];
        let mut active = Vec::new();
        let mut diag = [0.; WIDTH];
        for (id, p) in self.panels.iter().enumerate() {
            let col = p.col as usize;
            let w = p.width as usize;
            let rows = &self.rows[p.start..p.end];
            for (i, &r) in rows.iter().enumerate() {
                map[r as usize] = i as u32;
            }
            let (done, todo) = data.split_at_mut(p.offset);
            let block = &mut todo[..rows.len() * w];
            for j in 0..w {
                for &(i, v) in a.row(self.order[col + j]) {
                    let r = self.inverse[i];
                    if r != END && r as usize >= col + j {
                        block[map[r as usize] as usize * w + j] = v;
                    }
                }
                diag[j] = block[j * w + j];
            }
            let children = if let Some(u) = &self.updates {
                &u.children[u.ends[id]..u.ends[id + 1]]
            } else {
                active.clear();
                for j in col..col + w {
                    lists.drain(j, &mut active);
                }
                active.sort_unstable();
                &active
            };
            for &child in children {
                let child = child as usize;
                let c = &self.panels[child];
                let cw = c.width as usize;
                let start = cursors[child];
                let tail = &self.rows[start..c.end];
                let values =
                    &done[c.offset + (start - c.start) * cw..c.offset + (c.end - c.start) * cw];
                let mut count = 0;
                for (j, &r) in tail
                    .iter()
                    .enumerate()
                    .take_while(|&(_, &r)| r < p.col + p.width)
                {
                    let target = map[r as usize] as usize;
                    count += 1;
                    if cw == 1 {
                        let scale = values[j] * done[c.offset];
                        for (&row, &v) in tail[j..].iter().zip(&values[j..]) {
                            block[map[row as usize] as usize * w + target] -= v * scale;
                        }
                    } else {
                        let mut scaled = [0.; WIDTH];
                        for k in 0..cw {
                            scaled[k] = values[j * cw + k] * done[c.offset + k * (cw + 1)];
                        }
                        for (&row, v) in tail[j..].iter().zip(values[j * cw..].chunks_exact(cw)) {
                            block[map[row as usize] as usize * w + target] -= dot(v, &scaled[..cw]);
                        }
                    }
                }
                cursors[child] += count;
                if streaming && count < tail.len() {
                    lists.push(tail[count], child);
                }
            }
            for j in 0..w {
                let d = block[j * w + j];
                if !(d.is_finite() && d > 0. && d > threshold * diag[j]) {
                    return None;
                }
                if w == 1 {
                    for v in &mut block[1..] {
                        *v /= d;
                    }
                    break;
                }
                for i in j + 1..rows.len() {
                    block[i * w + j] /= d;
                }
                for k in j + 1..w {
                    let scale = block[k * w + j] * d;
                    for row in block[k * w..].chunks_exact_mut(w) {
                        row[k] -= row[j] * scale;
                    }
                }
            }
            if w < rows.len() {
                cursors[id] = p.start + w;
                if streaming {
                    lists.push(rows[w], id);
                }
            }
        }
        all_finite(&data).then(|| Factor {
            plan: self.clone(),
            data,
        })
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let (a, at) = a.as_chunks::<4>();
    let (b, bt) = b.as_chunks::<4>();
    let mut lanes = [0.; 4];
    for (x, y) in a.iter().zip(b) {
        for i in 0..4 {
            lanes[i] += x[i] * y[i];
        }
    }
    at.iter().zip(bt).fold(
        (lanes[0] + lanes[1]) + (lanes[2] + lanes[3]),
        |s, (x, y)| s + x * y,
    )
}

// Short rows predominate in tree factors. Keep the same missing-entry
// and signed-zero semantics as Matrix::get, including for asymmetric stamps.
#[inline]
fn entry(a: &Matrix, i: usize, j: usize) -> f64 {
    match a.row(i) {
        [x, y, z] => {
            if y.0 == j {
                y.1
            } else if x.0 == j {
                x.1
            } else if z.0 == j {
                z.1
            } else {
                0.
            }
        }
        [x, y] => {
            if x.0 == j {
                x.1
            } else if y.0 == j {
                y.1
            } else {
                0.
            }
        }
        _ => a.get(i, j),
    }
}

impl Factor {
    pub(crate) fn into_data(self) -> Vec<f64> {
        self.data
    }

    #[cfg(test)]
    pub(crate) fn exchange_pivot(&mut self, d: f64) -> f64 {
        std::mem::replace(&mut self.data[0], d)
    }

    fn apply(&self, a: &Matrix, b: &[f64], mut x: Vec<f64>, work: &mut Vec<f64>) -> Vec<f64> {
        let p = &self.plan;
        x.resize(a.dim(), 0.);
        work.clear();
        work.extend(p.order.iter().map(|&i| b[i]));
        let y = work.as_mut_slice();
        for &(node, branch, sign) in &p.rails {
            x[node] = sign * b[branch];
            for &(j, v) in a.row(node) {
                let r = p.inverse[j];
                if r != END {
                    y[r as usize] -= v * x[node];
                }
            }
        }
        if p.scalar_tree {
            // Same panel order and arithmetic as the general width-one
            // loops below. At most one parent reads each unscaled pivot.
            for (col, panel) in p.panels.iter().enumerate() {
                let v = y[col];
                if panel.end - panel.start == 2 {
                    y[p.rows[panel.start + 1] as usize] -= self.data[panel.offset + 1] * v;
                }
                y[col] = v / self.data[panel.offset];
            }
            for (col, panel) in p.panels.iter().enumerate().rev() {
                if panel.end - panel.start == 2 {
                    y[col] -= self.data[panel.offset + 1] * y[p.rows[panel.start + 1] as usize];
                }
                x[p.order[col]] = y[col];
            }
        } else {
            for panel in &p.panels {
                let w = panel.width as usize;
                let col = panel.col as usize;
                let rows = &p.rows[panel.start..panel.end];
                let data = &self.data[panel.offset..];
                if w == 1 {
                    let v = y[col];
                    for (&r, &l) in rows[1..].iter().zip(&data[1..]) {
                        y[r as usize] -= l * v;
                    }
                    y[col] = v / data[0];
                    continue;
                }
                // Stream L by rows. Keep the unscaled forward solution in
                // the diagonal block until its last off-diagonal use.
                for (i, &r) in rows.iter().enumerate() {
                    let mut v = y[r as usize];
                    let end = i.min(w);
                    for (&l, &z) in data[i * w..i * w + end].iter().zip(&y[col..col + end]) {
                        v -= l * z;
                    }
                    y[r as usize] = v;
                }
                for j in 0..w {
                    y[col + j] /= data[j * (w + 1)];
                }
            }
            for panel in p.panels.iter().rev() {
                let w = panel.width as usize;
                let col = panel.col as usize;
                let rows = &p.rows[panel.start..panel.end];
                let data = &self.data[panel.offset..];
                if w == 1 {
                    let mut v = y[col];
                    for (&r, &l) in rows[1..].iter().zip(&data[1..]) {
                        v -= l * y[r as usize];
                    }
                    y[col] = v;
                    x[p.order[col]] = v;
                    continue;
                }
                for j in (0..w).rev() {
                    let mut v = y[col + j];
                    for (i, &r) in rows.iter().enumerate().skip(j + 1) {
                        v -= data[i * w + j] * y[r as usize];
                    }
                    y[col + j] = v;
                    x[p.order[col + j]] = v;
                }
            }
        }
        for &(node, branch, sign) in &p.rails {
            let mut kcl = b[node];
            for &(j, v) in a.row(node) {
                if j != branch {
                    kcl -= v * x[j];
                }
            }
            x[branch] = sign * kcl;
        }
        x
    }

    pub(crate) fn solve(
        &self,
        a: &Matrix,
        b: &[f64],
        workers: usize,
        buffer: Vec<f64>,
        work: &mut Vec<f64>,
    ) -> Option<(Vec<f64>, Metrics, f64)> {
        if a.dim() != self.plan.inverse.len() || b.len() != a.dim() || !all_finite(b) {
            return None;
        }
        let mut x = self.apply(a, b, buffer, work);
        let mut check = a.ldl_residual(&x, b, workers);
        if check.0 > 1e-13 || check.1 > RELATIVE_LIMIT {
            let mut r = vec![0.; a.dim()];
            a.compensated_residual(&x, b, &mut r);
            for (v, d) in x.iter_mut().zip(self.apply(a, &r, Vec::new(), work)) {
                *v += d;
            }
            check = a.ldl_residual(&x, b, workers);
        }
        (check.0 <= LDL_LIMIT && check.1 <= RELATIVE_LIMIT && x.iter().all(|v| v.is_finite()))
            .then_some((
                x,
                Metrics {
                    structural_nnz: a.nnz(),
                    factor_nnz: self.data.len(),
                    ..Default::default()
                },
                check.0,
            ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn checked_ldl_inputs_and_empty_systems() -> crate::Result<()> {
        for n in 0..=1 {
            let mut a = Matrix::new(n);
            assert!(Plan::build(&a, vec![(0, 1, 1.)])?.is_none());
            if n == 1 {
                a.add(0, 0, 2.);
            }
            let plan = Plan::build(&a, vec![])?.unwrap();
            let f = plan.factor(&a, vec![]).unwrap();
            let solve = |b: &[f64]| f.solve(&a, b, 1, vec![], &mut vec![]);
            assert_eq!(solve(&vec![4.; n]).unwrap().0, vec![2.; n]);
            assert!(solve(&[f64::NAN]).is_none());
        }
        for d in [0., -1., f64::INFINITY, f64::NAN] {
            let mut a = Matrix::new(1);
            a.add(0, 0, d);
            let plan = Plan::build(&a, vec![])?.unwrap();
            assert!(plan.factor(&a, vec![]).is_none());
        }
        let mut bad = Matrix::new(1);
        bad.add(0, usize::MAX, 1.);
        assert!(Plan::build(&bad, vec![])?.is_none());
        Ok(())
    }

    #[test]
    fn cached_children_match_streaming_factor_bits() -> crate::Result<()> {
        let mut a = Matrix::new(400);
        for i in 0..400 {
            a.add(i, i, 5.);
            for step in [1, 20] {
                if i >= step {
                    a.add(i, i - step, -0.7);
                    a.add(i - step, i, -0.7);
                }
            }
        }
        let mut plan = Plan::build(&a, vec![])?.unwrap();
        let cached = plan.factor(&a, vec![]).unwrap().into_data();
        assert!(Arc::get_mut(&mut plan).unwrap().updates.take().is_some());
        let streamed = plan.factor(&a, vec![]).unwrap().into_data();
        assert!(crate::sparse_lu::same_stamp(&cached, &streamed));
        Ok(())
    }

    #[test]
    fn pdn_1m_5m_uic_over_budget() {
        let mut a = Matrix::new(128);
        for i in 0..128 {
            for j in 0..128 {
                a.add(i, j, 1.);
            }
        }
        let err = Plan::limited(&a, vec![], 4096).unwrap_err();
        assert!(err.to_string().contains("budget"));

        // The input itself fits. Elimination of the grid exceeds the
        // remaining allowance during symbolic fill, before numeric allocation.
        let n = 64 * 64;
        let mut grid = Matrix::new(n);
        for i in 0..n {
            grid.add(i, i, 5.);
            for stride in [1, 64] {
                if i >= stride && (stride == 64 || i % 64 != 0) {
                    grid.add(i, i - stride, -1.);
                    grid.add(i - stride, i, -1.);
                }
            }
        }
        let budget = n * 256;
        assert!(grid.nnz() < budget / 32);
        assert!(Plan::limited(&grid, vec![], budget)
            .unwrap_err()
            .to_string()
            .contains("budget"));
    }
}
