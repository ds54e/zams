//! Left-looking real LU with nested dissection and threshold row pivoting.
//!
//! The symmetric graph determines the column panels, never the limits of
//! numeric fill. We keep row IDs in original coordinates so pivoting outside
//! the diagonal block does not require editing already completed panels.
//! Each panel stores a dense diagonal block and rectangular L tail. Its U
//! blocks above the diagonal carry only the target columns they reach.

use super::{healthy, max_abs, panel::WIDTH, CscPattern, LuStats, NdEliminationSummary, NONE};
use crate::linear::{all_finite, workers_for};
use crate::{error, Result};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::ops::Range;

const _: () = assert!(WIDTH > 0 && WIDTH <= u32::BITS as usize);

/// The symmetric elimination forest and panel boundaries in pivot coordinates.
/// Row pivoting can introduce additional, directed dependencies at factor time.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SupernodalOrder {
    /// Column permutation, inverse and postorder separator hierarchy.
    pub nd: NdEliminationSummary,
    /// First higher neighbor in the filled symmetric pattern, or None at roots.
    pub etree: Vec<Option<usize>>,
    /// Consecutive columns sharing a dense panel, in factorization order.
    pub supernodes: Vec<Range<usize>>,
}

/// Dissect A + Aᵀ with the CSC orderer's sorted graph, heavy-edge coarsening,
/// peripheral BFS, vertex FM and 64-vertex minimum-degree leaves. Dense hubs
/// go last. They participate in the same elimination and updates as every row.
pub fn nested_dissection_order(a: &CscPattern) -> Result<SupernodalOrder> {
    Ok(supernodes(a, a.nested_dissection()?))
}

fn supernodes(a: &CscPattern, nd: NdEliminationSummary) -> SupernodalOrder {
    // Orient every undirected edge toward its higher endpoint. For row k
    // of the symmetric lower triangle, follow the earlier columns' parent
    // chains. The first visit sets the parent. Shared paths and reciprocal
    // input slots count only once, without materializing the filled graph.
    let mut earlier = vec![Vec::new(); a.n];
    for (k, &j) in nd.perm.iter().enumerate() {
        for &r in &a.row_idx[a.column(j)] {
            let i = nd.inv_perm[r];
            if i != k {
                earlier[i.max(k)].push(i.min(k));
            }
        }
    }
    let mut etree = vec![None; a.n];
    let mut count = vec![0usize; a.n];
    let mut seen = vec![NONE; a.n];
    for (k, neighbors) in earlier.into_iter().enumerate() {
        for mut i in neighbors {
            while i < k && seen[i] != k {
                seen[i] = k;
                count[i] += 1;
                i = *etree[i].get_or_insert(k);
            }
        }
    }

    // On a chain i -> i+1, the tail of i after removing i+1 is a
    // subset of the next tail. Each new row pads every earlier column
    // of this panel. Bound just that padding, never the number of rows.
    const MAX_RELAX_ZEROS: usize = 8;
    let mut supernodes = Vec::new();
    let mut first = 0;
    while first < a.n {
        let mut end = first + 1;
        let mut padding = 0;
        while end < a.n && end - first < WIDTH && etree[end - 1] == Some(end) {
            padding += (end - first) * (count[end] + 1 - count[end - 1]);
            if padding > MAX_RELAX_ZEROS {
                break;
            }
            end += 1;
        }
        supernodes.push(first..end);
        first = end;
    }
    SupernodalOrder {
        nd,
        etree,
        supernodes,
    }
}

/// Structural counts follow the actual pivot sequence and include slots
/// whose numerical values cancel. Dense panel padding is reported separately.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SupernodalStats {
    /// L and U each include their diagonal, as in other sparse backends.
    pub lu: LuStats,
    /// Combined L + U with the diagonal counted once.
    pub nnz: usize,
    pub max_row_nnz: usize,
    pub supernode_count: usize,
    pub max_supernode_width: usize,
    /// Number of f64 slots, including padding and excluding workspace.
    pub stored_values: usize,
}

#[derive(Debug, PartialEq, Eq)]
struct Panel {
    first: usize,
    width: usize,
    // Original rows. The first width entries are the chosen pivots.
    rows: Vec<usize>,
    updates: Vec<Update>,
    // Row-major diagonal LU and L tail start here, just after the U blocks.
    offset: usize,
}

#[derive(Debug, PartialEq, Eq)]
struct Update {
    source: usize,
    // Target columns present in this block of U, in ascending bit order.
    columns: u32,
    offset: usize,
}

impl Panel {
    fn block<'a>(&self, data: &'a [f64]) -> &'a [f64] {
        &data[self.offset..self.offset + self.rows.len() * self.width]
    }
}

fn prefix(len: usize) -> u32 {
    // There are at most WIDTH = 32 columns in a panel.
    ((1u64 << len) - 1) as u32
}

fn indices(mut bits: u32) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if bits == 0 {
            return None;
        }
        let i = bits.trailing_zeros() as usize;
        bits &= bits - 1;
        Some(i)
    })
}

// Symbolic reach for one whole panel at a time. A bit in active[r]
// denotes a structural entry in one of the current columns at original
// row r. Only the fresh factorization needs this scratch and the masks
// of previously computed L rows.
struct Reach {
    active: Vec<u32>,
    owner: Vec<usize>,
    lower: Vec<Vec<u32>>,
    enqueued: Vec<bool>,
    queue: BinaryHeap<Reverse<usize>>,
    row_nnz: Vec<usize>,
    nnz_l: usize,
}

impl Reach {
    fn new(n: usize) -> Self {
        Self {
            active: vec![0; n],
            owner: vec![NONE; n],
            lower: Vec::new(),
            enqueued: vec![false; n],
            queue: BinaryHeap::new(),
            row_nnz: vec![0; n],
            nnz_l: n,
        }
    }

    fn touch(&mut self, r: usize, bits: u32, rows: &mut Vec<usize>) {
        if self.active[r] == 0 && bits != 0 {
            let id = self.owner[r];
            if id == NONE {
                rows.push(r);
            } else if !self.enqueued[id] {
                self.enqueued[id] = true;
                self.queue.push(Reverse(id));
            }
        }
        self.active[r] |= bits;
    }

    fn panel(
        &mut self,
        a: &CscPattern,
        perm: &[usize],
        cols: Range<usize>,
        done: &[Panel],
        mut offset: usize,
    ) -> Result<Panel> {
        let mut rows = Vec::new();
        for (j, &col) in perm[cols.clone()].iter().enumerate() {
            for &r in &a.row_idx[a.column(col)] {
                if self.active[r] & (1 << j) != 0 {
                    return Err(error("duplicate supernodal CSC row"));
                }
                self.touch(r, 1 << j, &mut rows);
            }
        }
        // Every tail row is unpivoted at its source, so edges only lead
        // to higher IDs. The min-heap visits each predecessor exactly once.
        let mut updates = Vec::new();
        while let Some(Reverse(id)) = self.queue.pop() {
            self.enqueued[id] = false;
            let source = &done[id];
            let mut u = [0; WIDTH];
            let mut columns = 0;
            for (i, &r) in source.rows.iter().enumerate() {
                let mask = self.lower[id][i];
                let from_l = if mask == prefix(i.min(source.width)) {
                    columns
                } else {
                    indices(mask).fold(0, |bits, j| bits | u[j])
                };
                if i < source.width {
                    u[i] = std::mem::take(&mut self.active[r]) | from_l;
                    self.row_nnz[r] += u[i].count_ones() as usize;
                    columns |= u[i];
                } else {
                    self.touch(r, from_l, &mut rows);
                }
            }
            updates.push(Update {
                source: id,
                columns,
                offset,
            });
            offset += source.width * columns.count_ones() as usize;
        }
        if rows.len() < cols.len() {
            return Err(error("structurally singular supernodal panel"));
        }
        // Fix the order of the L tail (and hence the Lᵀ sum) even if
        // equivalent CSC stamps enumerate their slots differently.
        rows.sort_unstable();
        Ok(Panel {
            first: cols.start,
            width: cols.len(),
            rows,
            updates,
            offset,
        })
    }

    // Replay the in-panel symbolic steps in final pivot order. L bits
    // select the source rows of later updates even on asymmetric stamps.
    fn finish(&mut self, panel: &Panel) {
        let mut lower = Vec::with_capacity(panel.rows.len());
        let mut upper = [0; WIDTH];
        for (i, &r) in panel.rows.iter().enumerate() {
            let mut bits = std::mem::take(&mut self.active[r]);
            let prior = i.min(panel.width);
            for (j, &u) in upper[..prior].iter().enumerate() {
                if bits & (1 << j) != 0 {
                    bits |= u;
                }
            }
            if i < panel.width {
                self.owner[r] = self.lower.len();
                upper[i] = bits & !prefix(i + 1);
            }
            let l = bits & prefix(prior);
            lower.push(l);
            self.nnz_l += l.count_ones() as usize;
            self.row_nnz[r] += bits.count_ones() as usize;
        }
        self.lower.push(lower);
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x * y).sum()
}

#[inline]
fn subtract(row: &mut [f64], scale: f64, source: &[f64]) {
    for (x, &y) in row.iter_mut().zip(source) {
        *x -= scale * y;
    }
}

fn gather(row: &[f64], mask: u32, packed: &mut [f64]) {
    if mask == prefix(packed.len()) {
        packed.copy_from_slice(&row[..packed.len()]);
    } else {
        for (j, dst) in indices(mask).zip(packed) {
            *dst = row[j];
        }
    }
}

fn scatter_sub(row: &mut [f64], mask: u32, packed: &[f64]) {
    if mask == prefix(packed.len()) {
        for (x, &v) in row.iter_mut().zip(packed) {
            *x -= v;
        }
    } else {
        for (j, &v) in indices(mask).zip(packed) {
            row[j] -= v;
        }
    }
}

// A tile holds at most 16 x 32 outputs. The two inner dimensions are
// bounded by the panel width, so the entire right operand fits in 8 KiB.
// Only the row tiles are independent. Each entry accumulates in increasing
// pivot order with the same loop and operands for any worker budget.
const TILE_ROWS: usize = 16;
const UPDATE_GRAIN: usize = 8192;

fn multiply(left: &[f64], right: &[f64], dst: &mut [f64], k: usize, n: usize) {
    dst.fill(0.);
    for (p, b) in right.chunks_exact(n).enumerate() {
        for (a, c) in left.chunks_exact(k).zip(dst.chunks_exact_mut(n)) {
            let scale = a[p];
            for (v, &y) in c.iter_mut().zip(b) {
                *v += scale * y;
            }
        }
    }
}

struct Workspace {
    // Sparse accumulator indexed by original row. Consume and clear only
    // reached rows before changing the stride for the next panel.
    x: Vec<f64>,
    product: Vec<f64>,
    workers: usize,
}

/// Execute disjoint dense updates. Offsets and reductions are fixed by the panel.
pub trait ChunkExecutor {
    fn parallel_chunks(
        values: &mut [f64],
        size: usize,
        workers: usize,
        op: impl Fn(usize, &mut [f64]) + Sync,
    ) -> Result<()>;
}

impl Workspace {
    // X[:,J] -= L[:,S] U[S,J]. Triangular part first, then one scatter
    // per output of the rectangular product, outside the reduction loop.
    fn apply<E: ChunkExecutor>(
        &mut self,
        source: &Panel,
        update: &Update,
        data: &mut [f64],
        w: usize,
    ) -> Result<()> {
        let k = source.width;
        let mask = update.columns;
        let n = mask.count_ones() as usize;
        let (done, rest) = data.split_at_mut(update.offset);
        let block = source.block(done);
        let upper = &mut rest[..k * n];
        for (i, &r) in source.rows[..k].iter().enumerate() {
            let row = &mut self.x[r * w..][..w];
            let (prev, dst) = upper.split_at_mut(i * n);
            let dst = &mut dst[..n];
            gather(row, mask, dst);
            row.fill(0.);
            for (&l, u) in block[i * k..][..i].iter().zip(prev.chunks_exact(n)) {
                subtract(dst, l, u);
            }
        }
        let rows = &source.rows[k..];
        let tail = &block[k * k..];
        if n == 1 {
            let j = mask.trailing_zeros() as usize;
            for (&r, l) in rows.iter().zip(tail.chunks_exact(k)) {
                self.x[r * w + j] -= dot(l, upper);
            }
        } else if k == 1 {
            for (&r, &l) in rows.iter().zip(tail) {
                let row = &mut self.x[r * w..][..w];
                if mask == prefix(n) {
                    subtract(row, l, upper);
                } else {
                    for (j, &v) in indices(mask).zip(upper.iter()) {
                        row[j] -= l * v;
                    }
                }
            }
        } else if !rows.is_empty() {
            let len = rows.len() * n;
            if self.product.len() < len {
                self.product.resize(len, 0.);
            }
            let workers = workers_for(self.workers, len * k, UPDATE_GRAIN);
            let product = &mut self.product[..len];
            E::parallel_chunks(product, TILE_ROWS * n, workers, |offset, tile| {
                let first = offset / n * k;
                multiply(&tail[first..], upper, tile, k, n);
            })?;
            for (&r, values) in rows.iter().zip(product.chunks_exact(n)) {
                scatter_sub(&mut self.x[r * w..][..w], mask, values);
            }
        }
        Ok(())
    }
}

enum Pivots<'a> {
    Search(&'a mut [usize]),
    Fixed(&'a [f64]),
}

struct Numeric<'a> {
    a: &'a CscPattern,
    perm: &'a [usize],
    values: &'a [f64],
    work: Workspace,
    data: Vec<f64>,
    min_ratio: f64,
}

impl<'a> Numeric<'a> {
    fn new(
        a: &'a CscPattern,
        perm: &'a [usize],
        values: &'a [f64],
        workers: usize,
        capacity: usize,
    ) -> Result<Self> {
        if values.len() != a.row_idx.len() || !all_finite(values) {
            return Err(error("wrong count or non-finite supernodal CSC values"));
        }
        Ok(Self {
            a,
            perm,
            values,
            work: Workspace {
                x: Vec::new(),
                product: Vec::new(),
                workers,
            },
            data: Vec::with_capacity(capacity),
            min_ratio: 1.,
        })
    }

    fn assemble<E: ChunkExecutor>(&mut self, panel: &Panel, done: &[Panel]) -> Result<()> {
        let w = panel.width;
        let len = self.a.n * w;
        if self.work.x.len() < len {
            self.work.x.resize(len, 0.);
        }
        for (j, &col) in self.perm[panel.first..][..w].iter().enumerate() {
            for s in self.a.column(col) {
                self.work.x[self.a.row_idx[s] * w + j] = self.values[s];
            }
        }
        self.data.resize(panel.offset, 0.);
        for update in &panel.updates {
            self.work
                .apply::<E>(&done[update.source], update, &mut self.data, w)?;
        }
        for &r in &panel.rows {
            let row = &mut self.work.x[r * w..][..w];
            self.data.extend_from_slice(row);
            row.fill(0.);
        }
        Ok(())
    }

    // Only the current panel is physically swapped. Its rectangular tail
    // includes every eligible row, including those outside the ND subtree.
    fn eliminate(
        &mut self,
        cols: Range<usize>,
        offset: usize,
        mut pivots: Pivots<'_>,
    ) -> Result<()> {
        let w = cols.len();
        let block = &mut self.data[offset..];
        for (j, &col) in self.perm[cols].iter().enumerate() {
            let start = j * w;
            let peak = max_abs(0., block[start + j..].iter().step_by(w).copied());
            // Compare against the original column to catch cancellation.
            // A fixed pivot also has its previous scale as a reference,
            // even in the final column with no competing rows.
            let old = match &pivots {
                Pivots::Search(_) => 0.,
                Pivots::Fixed(data) => data[offset + start + j],
            };
            let scale = max_abs(old, self.values[self.a.column(col)].iter().copied());
            let floor = (f64::EPSILON * scale).max(f64::MIN_POSITIVE);
            let acceptable = |v: f64| peak.is_finite() && v.abs() > floor && healthy(v, peak);
            if let Pivots::Search(rows) = &mut pivots {
                let mut best = j;
                for i in j..rows.len() {
                    let value = block[i * w + j];
                    if rows[i] == col && acceptable(value) {
                        best = i;
                        break;
                    }
                    if value.abs() == peak
                        && (block[best * w + j].abs() != peak || rows[i] < rows[best])
                    {
                        best = i;
                    }
                }
                if best != j {
                    rows.swap(best, j);
                    let (top, bottom) = block.split_at_mut(best * w);
                    top[start..][..w].swap_with_slice(&mut bottom[..w]);
                }
            }
            let (top, bottom) = block[start..].split_at_mut(w);
            let diag = top[j];
            if !acceptable(diag) {
                return Err(error(format!("supernodal pivot guard at column {col}")));
            }
            self.min_ratio = self.min_ratio.min(diag.abs() / peak);
            for row in bottom.chunks_exact_mut(w) {
                let l = row[j] / diag;
                row[j] = l;
                subtract(&mut row[j + 1..], l, &top[j + 1..]);
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<(Vec<f64>, f64)> {
        if !all_finite(&self.data) {
            return Err(error("non-finite supernodal factor"));
        }
        Ok((self.data, self.min_ratio))
    }
}

/// A factorization of P A Q = L U. All inputs and solutions use the original
/// matrix coordinates. The CSC slot order is fixed for the life of the factor.
#[derive(Debug)]
pub struct SupernodalLu<E> {
    executor: std::marker::PhantomData<E>,
    pattern: CscPattern,
    order: SupernodalOrder,
    panels: Vec<Panel>,
    data: Vec<f64>,
    stats: SupernodalStats,
    workers: usize,
}

impl<E: ChunkExecutor> SupernodalLu<E> {
    /// Analyze and factor one real CSC stamp on the caller.
    pub fn factor(a: &CscPattern, values: &[f64]) -> Result<Self> {
        Self::factor_with_workers(a, values, 1)
    }

    /// Use up to `workers` lanes for dense updates. Pivot decisions and
    /// the order of every reduction are independent of this budget.
    pub fn factor_with_workers(a: &CscPattern, values: &[f64], workers: usize) -> Result<Self> {
        Self::ordered(a, values, nested_dissection_order(a)?, workers)
    }

    fn ordered(
        a: &CscPattern,
        values: &[f64],
        order: SupernodalOrder,
        workers: usize,
    ) -> Result<Self> {
        let perm = &order.nd.perm;
        let mut numeric = Numeric::new(a, perm, values, workers, values.len())?;
        let mut reach = Reach::new(a.n);
        let mut panels = Vec::with_capacity(order.supernodes.len());
        for cols in &order.supernodes {
            let mut p = reach.panel(a, perm, cols.clone(), &panels, numeric.data.len())?;
            numeric.assemble::<E>(&p, &panels)?;
            numeric.eliminate(cols.clone(), p.offset, Pivots::Search(&mut p.rows))?;
            reach.finish(&p);
            panels.push(p);
        }
        let (data, min_pivot_ratio) = numeric.finish()?;
        let nnz = reach.row_nnz.iter().sum::<usize>();
        let stats = SupernodalStats {
            lu: LuStats {
                nnz_l: reach.nnz_l,
                nnz_u: nnz + a.n - reach.nnz_l,
                min_pivot_ratio,
                factor_calls: 1,
                ..LuStats::default()
            },
            nnz,
            max_row_nnz: reach.row_nnz.into_iter().max().unwrap_or(0),
            supernode_count: panels.len(),
            max_supernode_width: panels.iter().map(|p| p.width).max().unwrap_or(0),
            stored_values: data.len(),
        };
        Ok(Self {
            executor: std::marker::PhantomData,
            pattern: a.clone(),
            order,
            panels,
            data,
            stats,
            workers,
        })
    }

    pub fn order(&self) -> &SupernodalOrder {
        &self.order
    }

    /// Original pivot rows in elimination order.
    pub fn row_permutation(&self) -> impl Iterator<Item = usize> + '_ {
        self.panels
            .iter()
            .flat_map(|p| p.rows[..p.width].iter().copied())
    }

    pub fn stats(&self) -> SupernodalStats {
        self.stats
    }

    /// Repeat only numeric work with identical CSC slots, panels, reach
    /// and row pivots. A failed guard leaves the last good factor intact.
    /// Call `factor` on the new stamp to permit a new pivot sequence.
    pub fn refactor_values(&mut self, values: &[f64]) -> Result<()> {
        let mut numeric = Numeric::new(
            &self.pattern,
            &self.order.nd.perm,
            values,
            self.workers,
            self.data.len(),
        )?;
        for (cols, p) in self.order.supernodes.iter().zip(&self.panels) {
            numeric.assemble::<E>(p, &self.panels)?;
            numeric.eliminate(cols.clone(), p.offset, Pivots::Fixed(&self.data))?;
        }
        let (data, ratio) = numeric.finish()?;
        self.data = data;
        self.stats.lu.min_pivot_ratio = ratio;
        self.stats
            .lu
            .record_refactor(self.pattern.n as u64, self.pattern.n);
        Ok(())
    }

    fn check_rhs(&self, b: &[f64]) -> Result<()> {
        if b.len() != self.pattern.n || !all_finite(b) {
            return Err(error("invalid supernodal right-hand side"));
        }
        Ok(())
    }

    /// Solve A x = b. Addressing the intermediate vector by original
    /// pivot row applies P implicitly, including pivots between panels.
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>> {
        self.check_rhs(b)?;
        let mut y = b.to_vec();
        let mut panel = [0.; WIDTH];
        for p in &self.panels {
            let w = p.width;
            for (i, (&r, row)) in p
                .rows
                .iter()
                .zip(p.block(&self.data).chunks_exact(w))
                .enumerate()
            {
                let k = i.min(w);
                y[r] -= dot(&row[..k], &panel[..k]);
                if i < w {
                    panel[i] = y[r];
                }
            }
        }
        let mut x = vec![0.; b.len()];
        for p in self.panels.iter().rev() {
            let w = p.width;
            let block = p.block(&self.data);
            for j in (0..w).rev() {
                let row = &block[j * w..][..w];
                panel[j] = (y[p.rows[j]] - dot(&row[j + 1..], &panel[j + 1..w])) / row[j];
                x[self.order.nd.perm[p.first + j]] = panel[j];
            }
            for update in &p.updates {
                let src = &self.panels[update.source];
                let n = update.columns.count_ones() as usize;
                let mut packed = [0.; WIDTH];
                gather(&panel, update.columns, &mut packed[..n]);
                let upper = self.data[update.offset..].chunks_exact(n);
                for (&r, row) in src.rows[..src.width].iter().zip(upper) {
                    y[r] -= dot(row, &packed[..n]);
                }
            }
        }
        solution(x)
    }

    /// Solve Aᵀ x = b by applying Qᵀ, then Uᵀ and Lᵀ substitutions.
    pub fn solve_transpose(&self, b: &[f64]) -> Result<Vec<f64>> {
        self.check_rhs(b)?;
        let mut x = vec![0.; b.len()];
        let mut panel = [0.; WIDTH];
        for p in &self.panels {
            let w = p.width;
            for (j, &c) in self.order.nd.perm[p.first..][..w].iter().enumerate() {
                panel[j] = b[c];
            }
            for update in &p.updates {
                let src = &self.panels[update.source];
                let n = update.columns.count_ones() as usize;
                let mut packed = [0.; WIDTH];
                gather(&panel, update.columns, &mut packed[..n]);
                let upper = self.data[update.offset..].chunks_exact(n);
                for (&r, row) in src.rows[..src.width].iter().zip(upper) {
                    subtract(&mut packed[..n], x[r], row);
                }
                for (j, v) in indices(update.columns).zip(packed) {
                    panel[j] = v;
                }
            }
            let block = p.block(&self.data);
            for j in 0..w {
                let row = &block[j * w..][..w];
                let v = panel[j] / row[j];
                x[p.rows[j]] = v;
                subtract(&mut panel[j + 1..w], v, &row[j + 1..]);
            }
        }
        for p in self.panels.iter().rev() {
            let w = p.width;
            for (j, &r) in p.rows[..w].iter().enumerate() {
                panel[j] = x[r];
            }
            let block = p.block(&self.data);
            for (&r, row) in p.rows[w..].iter().zip(block[w * w..].chunks_exact(w)) {
                subtract(&mut panel[..w], x[r], row);
            }
            for j in (0..w).rev() {
                let v = panel[j];
                x[p.rows[j]] = v;
                subtract(&mut panel[..j], v, &block[j * w..][..j]);
            }
        }
        solution(x)
    }
}

fn solution(x: Vec<f64>) -> Result<Vec<f64>> {
    if !all_finite(&x) {
        return Err(error("non-finite supernodal solution"));
    }
    Ok(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{Csc, Matrix, RowMatrix};
    type SupernodalLu = super::SupernodalLu<Scoped>;
    #[derive(Debug)]
    struct Scoped;
    impl ChunkExecutor for Scoped {
        fn parallel_chunks(
            values: &mut [f64],
            size: usize,
            workers: usize,
            op: impl Fn(usize, &mut [f64]) + Sync,
        ) -> Result<()> {
            crate::linear::parallel_chunks(values, size, workers, op)
        }
    }
    use crate::sparse_lu::same_stamp;
    use std::time::Instant;

    fn stamp(m: &Matrix) -> (CscPattern, Vec<f64>) {
        let csc = Csc::from(m);
        (
            CscPattern {
                n: m.dim(),
                col_ptr: csc.offsets,
                row_idx: csc.row_indices,
            },
            csc.values,
        )
    }

    // Backward-Euler stamp of a metal grid with alternating preferred
    // directions, shunt capacitance, fringe coupling, vias and VCCS loads.
    fn mesh(w: usize, layers: usize, scale: f64, branches: bool) -> Matrix {
        let plane = w * w;
        let nodes = plane * layers;
        let mut a = Matrix::new(nodes + if branches { 2 } else { 0 });
        let dt = 2.5e-12;
        for i in 0..nodes {
            let (x, y, z) = (i % w, i / w % w, i / plane);
            let wire = scale * (1. + (i % 7) as f64 * 0.02);
            let (gx, gy) = if z % 2 == 0 { (3., 1.) } else { (1., 3.) };
            a.add(i, i, 0.001 + 90e-15 / dt);
            for (present, stride, g) in [
                (x > 0, 1, gx * wire + 8e-15 / dt),
                (y > 0, w, gy * wire + 6e-15 / dt),
                (y > 0 && x > 0, w + 1, 12e-15 / dt),
                (y > 0 && x + 1 < w, w - 1, 12e-15 / dt),
                (z > 0, plane, 2. * wire + 20e-15 / dt),
                (z > 0 && x > 0, plane + 1, 5e-15 / dt),
                (z > 0 && y > 0, plane + w, 5e-15 / dt),
            ] {
                if present {
                    let j = i - stride;
                    a.add(i, i, g);
                    a.add(j, j, g);
                    a.add(i, j, -g);
                    a.add(j, i, -g);
                }
            }
            if x + 2 < w && y + 1 < w && i % 5 == 0 {
                // I(i,i+1) = gm * (V(i+2) - V(i+w+2)).
                for (p, gm) in [(i, 0.013), (i + 1, -0.013)] {
                    a.add(p, i + 2, gm);
                    a.add(p, i + w + 2, -gm);
                }
            }
        }
        if branches {
            // Ideal grounded source and a DC inductor. The two branch
            // currents contribute KCL columns and zero-diagonal KVL rows.
            for (node, branch, sign) in [
                (0, nodes, 1.),
                (w - 1, nodes + 1, 1.),
                (nodes - 1, nodes + 1, -1.),
            ] {
                a.add(node, branch, sign);
                a.add(branch, node, sign);
            }
        }
        a
    }

    fn rhs(n: usize) -> Vec<f64> {
        (0..n).map(|i| (i * 43 % 251) as f64 / 128. - 1.).collect()
    }

    fn residual(a: &Matrix, x: &[f64], b: &[f64], transpose: bool) -> f64 {
        let mut norms = vec![0.; a.dim()];
        let mut ax = vec![0.; a.dim()];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                let (r, c) = if transpose { (j, i) } else { (i, j) };
                norms[r] += v.abs();
                ax[r] += v * x[c];
            }
        }
        let norm = |v: &[f64]| max_abs(0., v.iter().copied());
        let delta = max_abs(0., ax.iter().zip(b).map(|(v, b)| v - b));
        delta / (norm(&norms) * norm(x) + norm(b))
    }

    fn certify(a: &Matrix, lu: &SupernodalLu) -> Result<[f64; 2]> {
        let b = rhs(a.dim());
        let forward = residual(a, &lu.solve(&b)?, &b, false);
        let transpose = residual(a, &lu.solve_transpose(&b)?, &b, true);
        assert!(
            forward <= 1e-13 && transpose <= 1e-13,
            "{forward:e} {transpose:e}"
        );
        Ok([forward, transpose])
    }

    // Independent scalar Boolean elimination on packed rows. Keep lower
    // entries but propagate only the upper suffix of each pivot row.
    fn check_counts(m: &Matrix, lu: &SupernodalLu) -> Vec<usize> {
        let n = m.dim();
        let mut rows = vec![vec![0u64; n.div_ceil(64)]; n];
        for (row, r) in rows.iter_mut().zip(lu.row_permutation()) {
            for &(j, _) in m.row(r) {
                let c = lu.order.nd.inv_perm[j];
                row[c / 64] |= 1 << (c % 64);
            }
        }
        let mut nnz_l = n;
        for i in 0..n {
            let (top, below) = rows.split_at_mut(i + 1);
            let (word, bit) = (i / 64, 1u64 << (i % 64));
            let pivot = &top[i][word..];
            assert_ne!(pivot[0] & bit, 0);
            for row in below {
                if row[word] & bit != 0 {
                    nnz_l += 1;
                    row[word] |= pivot[0] & !(bit - 1);
                    for (dst, src) in row[word + 1..].iter_mut().zip(&pivot[1..]) {
                        *dst |= src;
                    }
                }
            }
        }
        let counts: Vec<usize> = rows
            .iter()
            .map(|r| r.iter().map(|v| v.count_ones() as usize).sum())
            .collect();
        let stats = lu.stats();
        assert_eq!(stats.nnz, counts.iter().sum::<usize>());
        assert_eq!(stats.max_row_nnz, counts.iter().copied().max().unwrap_or(0));
        assert_eq!(stats.lu.nnz_l, nnz_l);
        assert_eq!(stats.lu.nnz_u, stats.nnz + n - nnz_l);
        assert!(stats.stored_values >= stats.nnz);
        counts
    }

    #[test]
    fn pex_pdn_mesh_fill_and_both_residuals() -> Result<()> {
        for (w, layers) in [(32, 1), (48, 1), (12, 12)] {
            let m = mesh(w, layers, 1., false);
            let (a, v) = stamp(&m);
            assert_ne!(m.get(0, 2), m.get(2, 0));
            let natural = supernodes(
                &a,
                NdEliminationSummary {
                    perm: (0..a.n).collect(),
                    inv_perm: (0..a.n).collect(),
                    tree: Vec::new(),
                    hubs: a.n..a.n,
                },
            );
            let baseline = SupernodalLu::ordered(&a, &v, natural, 1)?;
            check_counts(&m, &baseline);
            let start = Instant::now();
            let mut lu = SupernodalLu::factor(&a, &v)?;
            let factor = start.elapsed();
            let s = lu.stats();
            let counts = check_counts(&m, &lu);
            let fresh = certify(&m, &lu)?;
            let next = mesh(w, layers, 1.025, false);
            let values = Csc::from(&next).values;
            let start = Instant::now();
            lu.refactor_values(&values)?;
            let refactor = start.elapsed();
            let reused = certify(&next, &lu)?;
            eprintln!("{w}x{w}x{layers} natural_nnz={} nnz={} max_row_nnz={} supernode_count={} max_supernode_width={} stored_values={} factor={factor:?} refactor={refactor:?} residuals={fresh:?} refactored={reused:?}",
                baseline.stats().nnz, s.nnz, s.max_row_nnz, s.supernode_count, s.max_supernode_width, s.stored_values);
            assert!(s.nnz < baseline.stats().nnz);
            let root = lu.order().nd.tree.last().unwrap();
            assert!(counts[root.separator.clone()].iter().any(|&nnz| nnz > 96));
            assert!((4..=WIDTH).contains(&s.max_supernode_width));
            assert!(lu.order().nd.tree.len() > 1);
        }
        Ok(())
    }

    #[test]
    fn fixed_refactor_reuses_structure_and_rejects_bad_pivots_atomically() -> Result<()> {
        let m = mesh(16, 1, 1., false);
        let (a, v) = stamp(&m);
        let mut lu = SupernodalLu::factor(&a, &v)?;
        let plan = lu.panels.as_ptr();
        let tree = lu.order.etree.as_ptr();
        let next = mesh(16, 1, 0.92, false);
        let values = Csc::from(&next).values;
        lu.refactor_values(&values)?;
        certify(&next, &lu)?;
        assert_eq!(plan, lu.panels.as_ptr());
        assert_eq!(tree, lu.order.etree.as_ptr());
        assert_eq!(lu.stats().lu.refactor_calls, 1);
        let good = lu.data.clone();
        let col = lu.order.nd.perm[0];
        let diag = a.column(col).find(|&s| a.row_idx[s] == col).unwrap();
        let mut bad = values.clone();
        bad[diag] = 1e-30;
        let failure = lu.refactor_values(&bad).unwrap_err().to_string();
        assert!(failure.contains("pivot guard"));
        assert_eq!(failure, lu.refactor_values(&bad).unwrap_err().to_string());
        let pivoted = SupernodalLu::factor(&a, &bad)?;
        assert_ne!(pivoted.row_permutation().next(), Some(col));
        let mut repivot = next.clone();
        repivot.add(col, col, -next.get(col, col));
        repivot.add(col, col, bad[diag]);
        certify(&repivot, &pivoted)?;
        bad[a.column(col)].fill(0.);
        assert!(lu.refactor_values(&bad).is_err());
        assert!(SupernodalLu::factor(&a, &bad).is_err());
        bad[diag] = f64::NAN;
        assert!(lu.refactor_values(&bad).is_err());
        // The last pivot always wins a relative maximum test. Collapse
        // its entire input column after the preceding panels have run.
        bad.copy_from_slice(&values);
        for s in a.column(lu.order.nd.perm[a.n - 1]) {
            bad[s] *= 1e-30;
        }
        assert!(lu.refactor_values(&bad).is_err());
        assert!(same_stamp(&good, &lu.data));
        certify(&next, &lu)?;
        Ok(())
    }

    #[test]
    fn indefinite_voltage_source_and_inductor() -> Result<()> {
        let m = mesh(12, 1, 1., true);
        let (a, v) = stamp(&m);
        for col in a.n - 2..a.n {
            assert!(!a.row_idx[a.column(col)].contains(&col));
        }
        let mut lu = SupernodalLu::factor(&a, &v)?;
        assert!(lu.row_permutation().ne(lu.order.nd.perm.iter().copied()));
        check_counts(&m, &lu);
        certify(&m, &lu)?;
        let changed = mesh(12, 1, 1.04, true);
        lu.refactor_values(&Csc::from(&changed).values)?;
        certify(&changed, &lu)?;
        Ok(())
    }

    #[test]
    fn d1_order_panels_factors_solutions_and_adjoint() -> Result<()> {
        let m = mesh(12, 12, 1., true);
        let (a, values) = stamp(&m);
        let b = rhs(a.n);
        let serial = SupernodalLu::factor_with_workers(&a, &values, 1)?;
        // At least one real panel product is large enough for eight lanes.
        assert!(serial.panels.iter().any(|p| p.updates.iter().any(|u| {
            let s = &serial.panels[u.source];
            let rows = s.rows.len() - s.width;
            rows >= 8 * TILE_ROWS
                && rows * s.width * u.columns.count_ones() as usize >= 8 * UPDATE_GRAIN
        })));
        let x = serial.solve(&b)?;
        let lambda = serial.solve_transpose(&b)?;
        for workers in [4, 8] {
            let mut lu = SupernodalLu::factor_with_workers(&a, &values, workers)?;
            assert_eq!(serial.order(), lu.order());
            assert_eq!(serial.panels, lu.panels);
            assert!(same_stamp(&serial.data, &lu.data));
            assert!(same_stamp(&x, &lu.solve(&b)?));
            assert!(same_stamp(&lambda, &lu.solve_transpose(&b)?));
            lu.refactor_values(&values)?;
            assert!(same_stamp(&serial.data, &lu.data));
            assert!(same_stamp(&x, &lu.solve(&b)?));
            assert!(same_stamp(&lambda, &lu.solve_transpose(&b)?));
        }
        Ok(())
    }

    #[test]
    fn asymmetric_equation_order_and_reversed_csc_slots() -> Result<()> {
        // Renumber the KCL and KVL equations independently of the unknowns.
        // This forces pivots across many panels on a structurally asymmetric graph.
        let grid = mesh(9, 2, 1., true);
        let n = grid.dim();
        let mut m = Matrix::new(n);
        for r in 0..n {
            for &(j, v) in grid.row(r) {
                m.add((37 * r + 9) % n, j, v);
            }
        }
        let (mut a, mut values) = stamp(&m);
        let lu = SupernodalLu::factor(&a, &values)?;
        check_counts(&m, &lu);
        certify(&m, &lu)?;

        // Cross-check the symbolic forest by explicitly completing each
        // symmetric neighborhood into a clique on this small graph.
        let order = lu.order();
        let mut edges = vec![vec![false; n]; n];
        for (i, &r) in order.nd.perm.iter().enumerate() {
            for &(c, _) in m.row(r) {
                let j = order.nd.inv_perm[c];
                edges[i.min(j)][i.max(j)] = true;
            }
        }
        for k in 0..n {
            let higher: Vec<_> = (k + 1..n).filter(|&j| edges[k][j]).collect();
            assert_eq!(order.etree[k], higher.first().copied());
            for (p, &i) in higher.iter().enumerate() {
                for &j in &higher[p + 1..] {
                    edges[i][j] = true;
                }
            }
        }
        for j in 0..n {
            let slots = a.column(j);
            a.row_idx[slots.clone()].reverse();
            values[slots].reverse();
        }
        let mut reversed = SupernodalLu::factor(&a, &values)?;
        assert_eq!(lu.order(), reversed.order());
        assert_eq!(lu.panels, reversed.panels);
        assert!(same_stamp(&lu.data, &reversed.data));
        reversed.refactor_values(&values)?;
        assert!(same_stamp(&lu.data, &reversed.data));
        Ok(())
    }

    #[test]
    fn empty_malformed_and_non_finite_inputs() -> Result<()> {
        let (empty, _) = stamp(&Matrix::new(0));
        let mut lu = SupernodalLu::factor(&empty, &[])?;
        lu.refactor_values(&[])?;
        assert!(lu.solve(&[])?.is_empty());
        assert!(lu.solve_transpose(&[])?.is_empty());
        let (mut a, mut v) = stamp(&mesh(5, 1, 1., false));
        let lu = SupernodalLu::factor(&a, &v)?;
        assert!(lu.solve(&[]).is_err());
        assert!(lu.solve_transpose(&vec![f64::INFINITY; a.n]).is_err());
        assert!(SupernodalLu::factor(&a, &v[1..]).is_err());
        v[0] = f64::INFINITY;
        assert!(SupernodalLu::factor(&a, &v).is_err());
        v[0] = 1.;
        a.row_idx[0] = a.row_idx[1];
        assert!(SupernodalLu::factor(&a, &v).is_err());
        a.row_idx[0] = a.n;
        assert!(nested_dissection_order(&a).is_err());
        a.col_ptr.pop();
        assert!(nested_dissection_order(&a).is_err());
        Ok(())
    }
}
