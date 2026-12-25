//! A zero-frequency block Lanczos RC macro. No transient driver opts in yet.
//!
//! Use t = k / k_max and T = k_max C throughout. In the coordinates
//! v_i = -X v_b + Q u, X = G_ii^-1 G_ib, the Galerkin pencil is
//!
//!     [ S0 + t Ce     t F' Q  ]
//!     [ t Q' F        I + t H ]
//!
//! S0 and Ce are the two DC moments. The starting block is G_ii^-1 F,
//! F = T_ib - T_ii X. Starting from X alone would miss capacitive inputs.
//! The short recurrence uses only the resistive factor. The displayed
//! pencil is the exact-arithmetic limit. In finite precision we bound
//! the discrepancy with the trial energy using local Lanczos identities.

#![cfg_attr(not(test), allow(dead_code))]

use crate::linear::ldl_railless::{LdlWorkspace, Plan};
use crate::linear::{all_finite, parallel_indexed_jobs, parallel_jobs, Matrix};
use crate::Complex64 as Complex;
use crate::{error, Result};
use std::ops::RangeInclusive;
use std::sync::Arc;
use std::time::{Duration, Instant};

#[derive(Default)]
struct Timings {
    validate: Duration,
    cw: Duration,
    dc: Duration,
    moments: Duration,
    solve: Duration,
    spmm: Duration,
    orthogonalize: Duration,
    project: Duration,
    eigen: Duration,
    bounds: Duration,
    band: Duration,
}

type Columns = Vec<Vec<f64>>;

// A fixed reduction tree even for the short last panel and a single worker.
fn dot(x: &[f64], y: &[f64]) -> f64 {
    debug_assert_eq!(x.len(), y.len());
    let (a, u) = x.as_chunks::<8>();
    let (b, v) = y.as_chunks::<8>();
    let mut acc = [0.; 8];
    for (a, b) in a.iter().zip(b) {
        for j in 0..8 {
            acc[j] += a[j] * b[j];
        }
    }
    acc.into_iter().sum::<f64>() + u.iter().zip(v).map(|(x, y)| x * y).sum::<f64>()
}

fn axpy(dst: &mut [f64], a: f64, x: &[f64]) {
    debug_assert_eq!(dst.len(), x.len());
    for (v, &u) in dst.iter_mut().zip(x) {
        *v += a * u;
    }
}

fn norm(x: &[f64]) -> f64 {
    dot(x, x).sqrt()
}

fn frob(x: &[Vec<f64>]) -> f64 {
    x.iter().map(|v| dot(v, v)).sum::<f64>().sqrt()
}

fn check(x: &[f64]) -> Result<()> {
    all_finite(x)
        .then_some(())
        .ok_or_else(|| error("nonfinite block Lanczos result"))
}

fn columns(
    n: usize,
    workers: usize,
    f: impl Fn(usize) -> Result<Vec<f64>> + Sync,
) -> Result<Columns> {
    let mut out = vec![vec![]; n];
    parallel_indexed_jobs(out.iter_mut(), workers, |j, col| {
        *col = f(j)?;
        check(col)
    })?;
    Ok(out)
}

fn symmetric(n: usize, mut entry: impl FnMut(usize, usize) -> f64) -> Result<Columns> {
    let mut a = vec![vec![0.; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let v = entry(i, j);
            a[i][j] = v;
            a[j][i] = v;
        }
        check(&a[i])?;
    }
    Ok(a)
}

/// The four interior blocks alone do not specify S. Each border includes
/// its direct bb stamp (including port shunts and port-to-port branches).
pub(crate) struct Border {
    pub(crate) ib: Columns,
    pub(crate) bb: Columns,
}

impl Border {
    /// Split a symmetric, boundary-first stamp, as used by PassiveSchur.
    pub(crate) fn split(a: &Matrix, p: usize) -> Result<(Matrix, Self)> {
        if p == 0 || p >= a.dim() {
            return Err(error("invalid block Lanczos port count"));
        }
        let n = a.dim() - p;
        let mut ii = Matrix::new(n);
        let mut ib = vec![vec![0.; n]; p];
        let mut bb = vec![vec![0.; p]; p];
        for i in 0..a.dim() {
            for &(j, v) in a.row(i) {
                if j >= a.dim() || a.get(j, i) != v {
                    return Err(error("asymmetric RC stamp"));
                }
                if i < p {
                    if j < p {
                        bb[i][j] = v;
                    } else {
                        ib[i][j - p] = v;
                    }
                } else if j >= p {
                    ii.add(i - p, j - p, v);
                }
            }
        }
        ii.freeze();
        Ok((ii, Self { ib, bb }))
    }

    fn validate(&self, a: &Matrix, p: usize) -> Result<()> {
        let n = a.dim();
        if self.ib.len() != p || self.bb.len() != p || self.bb.iter().any(|row| row.len() != p) {
            return Err(error("invalid RC border"));
        }
        let mut sums = vec![0.; n];
        for (i, col) in self.ib.iter().enumerate() {
            if col.len() != n || col.iter().any(|&v| !v.is_finite() || v > 0.) {
                return Err(error("invalid RC coupling"));
            }
            axpy(&mut sums, -1., col);
            let mut off = -col.iter().sum::<f64>();
            for (j, &v) in self.bb[i].iter().enumerate() {
                if i != j {
                    if v > 0. || v != self.bb[j][i] {
                        return Err(error("invalid direct RC stamp"));
                    }
                    off -= v;
                }
            }
            dominant(self.bb[i][i], off)?;
        }
        for (i, mut off) in sums.into_iter().enumerate() {
            for &(j, v) in a.row(i) {
                if j >= n || !v.is_finite() || (i != j && (v > 0. || a.get(j, i) != v)) {
                    return Err(error("invalid reciprocal RC interior"));
                }
                if i != j {
                    off -= v;
                }
            }
            dominant(a.get(i, i), off)?;
        }
        Ok(())
    }
}

fn dominant(diag: f64, off: f64) -> Result<()> {
    if !diag.is_finite() || !off.is_finite() || diag < off * (1. - 64. * f64::EPSILON) {
        return Err(error("negative RC shunt"));
    }
    Ok(())
}

struct Factor {
    plan: Arc<Plan>,
    ws: LdlWorkspace,
    #[cfg(test)]
    numeric: std::time::Duration,
    #[cfg(test)]
    total: std::time::Duration,
}

impl Factor {
    fn new(g: &Matrix) -> Result<Self> {
        #[cfg(test)]
        let total = std::time::Instant::now();
        // Symmetric CSR is CSC. Never introduce structural zeroes from T.
        let mut ptr = vec![0];
        let mut rows = Vec::new();
        let mut values = Vec::new();
        for i in 0..g.dim() {
            for &(j, v) in g.row(i) {
                if v != 0. {
                    rows.push(j);
                    values.push(v);
                }
            }
            ptr.push(values.len());
        }
        let plan = Plan::build_interior(g.dim(), &ptr, &rows)
            .map_err(|_| error("invalid resistive pattern"))?;
        let mut ws = LdlWorkspace::new(&plan);
        #[cfg(test)]
        let start = std::time::Instant::now();
        plan.factor_into(&values, &mut ws)
            .map_err(|_| error("singular RC interior"))?;
        Ok(Self {
            plan,
            ws,
            #[cfg(test)]
            numeric: start.elapsed(),
            #[cfg(test)]
            total: total.elapsed(),
        })
    }

    fn solve(&self, mut x: Vec<f64>) -> Result<Vec<f64>> {
        self.plan
            .apply_into(&self.ws, &mut x)
            .map_err(|_| error("RC solve failed"))?;
        check(&x)?;
        Ok(x)
    }

    // Share L across the RHS panel. Give the worker pool a whole
    // column per job so the 67-column case balances across mixed
    // cores without replicating the numeric workspace.
    fn solve_panel(&self, rhs: &[Vec<f64>], workers: usize) -> Result<Columns> {
        columns(rhs.len(), workers, |j| {
            let mut x = rhs[j].clone();
            self.plan
                .apply_into(&self.ws, &mut x)
                .map_err(|_| error("RC solve failed"))?;
            Ok(x)
        })
    }

    // For a symmetric Z-matrix, diagonal scaling by a positive w gives
    // left Gershgorin endpoints (G w)_i / w_i. Certify the SpMV itself,
    // including rounding of its absolute product. Inverse iteration makes
    // w closer to the Perron vector of G^-1. Every iterate must pass.
    fn alpha_cw(&self, g: &Matrix) -> Result<f64> {
        let mut w = vec![1.; g.dim()];
        let mut best = 0_f64;
        for _ in 0..2 {
            w = self.solve(w)?;
            let mut alpha = f64::INFINITY;
            for (i, &wi) in w.iter().enumerate() {
                let row = g.row(i);
                let mut product = 0.;
                let mut magnitude = 0.;
                for &(j, v) in row {
                    if (i != j && v > 0.) || g.get(j, i) != v {
                        return Err(error("non-Stieltjes RC interior"));
                    }
                    let term = v * w[j];
                    product += term;
                    magnitude += term.abs();
                }
                let mu = (row.len() + 2) as f64 * f64::EPSILON;
                let gamma = mu / (1. - mu);
                let underflow = (row.len() + 2) as f64 * f64::from_bits(1);
                let lower =
                    (product - (gamma * (magnitude / (1. - gamma)) + underflow)).next_down();
                let ratio = (lower / wi).next_down();
                if !(wi > 0. && lower > 0. && ratio > 0. && ratio.is_finite()) {
                    return Err(error("floating or unresolved resistive component"));
                }
                alpha = alpha.min(ratio);
            }
            best = best.max(alpha);
            let scale = w.iter().copied().fold(0., f64::max);
            for v in &mut w {
                *v /= scale;
            }
        }
        Ok(best)
    }
}

struct Projection {
    e: Columns,
    f: Columns,
    s0: Columns,
    ce: Columns,
    rounding: f64,
    capacitive: bool,
}

impl Projection {
    fn new(a: &Interior, gb: &Border, cb: &Border, times: &mut Timings) -> Result<Self> {
        let t = Instant::now();
        let p = gb.ib.len();
        let x = a.factor.solve_panel(&gb.ib, a.workers)?;
        times.dc += t.elapsed();
        let t = Instant::now();
        let e = columns(p, a.workers, |j| {
            let mut e = gb.ib[j].clone();
            axpy(&mut e, -1., &a.g.product(&x[j]));
            Ok(e)
        })?;
        let f = columns(p, a.workers, |j| {
            let mut f = cb.ib[j].clone();
            axpy(&mut f, -1., &a.c.product(&x[j]));
            for v in &mut f {
                *v *= a.high;
            }
            Ok(f)
        })?;
        // P' A P, P = [I; -X]. Include the computed DC solve defect.
        let moment = |b: &Border, v: &Columns, scale: f64| -> Result<Columns> {
            let inner = gram(&x, v, true, a.workers)?;
            // Border columns are usually supported on only a few taps.
            let taps: Vec<Vec<_>> =
                b.ib.iter()
                    .map(|col| {
                        col.iter()
                            .copied()
                            .enumerate()
                            .filter(|&(_, v)| v != 0.)
                            .collect()
                    })
                    .collect();
            symmetric(p, |i, j| {
                let feed: f64 = taps[j].iter().map(|&(k, val)| val * x[i][k]).sum();
                scale * (b.bb[i][j] - feed) - inner[i][j]
            })
        };
        let s0 = moment(gb, &e, 1.)?;
        let ce = moment(cb, &f, a.high)?;
        // Include the operands *before* cancellation of the DC feedthrough.
        // Account for both the tile sums and their ordered reduction.
        let nx = frob(&x);
        let additions = (a.g.dim().min(TILE) + a.g.dim().div_ceil(TILE) + 20) as f64;
        let product_error = |m: &Matrix, b: &Border| {
            let width = (0..m.dim()).map(|i| m.row(i).len()).max().unwrap_or(0);
            f64::EPSILON
                * ((width + 5) as f64 * max_row(m) * nx * nx
                    + additions.max(m.dim() as f64) * (frob(&b.bb) + nx * frob(&b.ib)))
        };
        let rounding = product_error(a.g, gb)
            + a.high * product_error(a.c, cb)
            + additions * f64::EPSILON * nx * (frob(&e) + frob(&f));
        times.moments += t.elapsed();
        let capacitive = gb.ib.iter().chain(&gb.bb).flatten().all(|&x| x == 0.);
        Ok(Self {
            e,
            f,
            s0,
            ce,
            rounding,
            capacitive,
        })
    }
}

struct Interior<'a> {
    g: &'a Matrix,
    c: &'a Matrix,
    high: f64,
    factor: Factor,
    alpha: f64,
    workers: usize,
}

impl Interior<'_> {
    fn t_product(&self, q: &[f64]) -> Vec<f64> {
        self.c.product_rows(q).map(|v| self.high * v).collect()
    }
}

// Packed 4 by 4 outer products. Keep the inner dimension in a
// prescribed order regardless of the number of workers.
type Quad = [f64; 4];

#[inline(always)]
fn micro(a: &[Quad], b: &[Quad]) -> [Quad; 4] {
    let mut tile = [[0.; 4]; 4];
    for (a, b) in a.iter().zip(b) {
        for j in 0..4 {
            for i in 0..4 {
                tile[j][i] += a[i] * b[j];
            }
        }
    }
    tile
}

const TILE: usize = 512;

fn pack(src: &[Vec<f64>], start: usize, n: usize) -> Vec<Quad> {
    let mut buf = vec![[0.; 4]; src.len().div_ceil(4) * n];
    for (tile, x) in buf.chunks_mut(n).zip(src.chunks(4)) {
        for (i, col) in x.iter().enumerate() {
            for (row, &v) in tile.iter_mut().zip(&col[start..start + n]) {
                row[i] = v;
            }
        }
    }
    buf
}

// Gram matrix in column order. For a symmetric product calculate
// only the upper triangle of tiles.
fn gram(x: &[Vec<f64>], y: &[Vec<f64>], sym: bool, workers: usize) -> Result<Columns> {
    if x.is_empty() {
        return Ok(vec![]);
    }
    let n = x[0].len();
    let mut parts = vec![vec![]; n.div_ceil(TILE)];
    let nx = x.len().div_ceil(4);
    let ny = y.len().div_ceil(4);
    parallel_indexed_jobs(parts.iter_mut(), workers, |i, dst| {
        let first = i * TILE;
        let rows = TILE.min(n - first);
        dst.reserve(if sym { ny * (ny + 1) / 2 } else { nx * ny });
        let a = pack(x, first, rows);
        let b = pack(y, first, rows);
        for (j, col) in b.chunks_exact(rows).enumerate() {
            for row in a.chunks_exact(rows).take(if sym { j + 1 } else { nx }) {
                dst.push(micro(row, col));
            }
        }
        Ok(())
    })?;
    let (first, rest) = parts.split_first_mut().unwrap();
    for v in rest {
        for (dst, src) in first.iter_mut().zip(v) {
            for i in 0..4 {
                for j in 0..4 {
                    dst[i][j] += src[i][j];
                }
            }
        }
    }
    let mut out = vec![vec![0.; x.len()]; y.len()];
    let mut tiles = first.iter();
    for j in 0..ny {
        for i in 0..if sym { j + 1 } else { nx } {
            let tile = tiles.next().unwrap();
            for (l, col) in tile.iter().enumerate() {
                for (k, &v) in col.iter().enumerate() {
                    let r = i * 4 + k;
                    let c = j * 4 + l;
                    if r < x.len() && c < y.len() && (!sym || r <= c) {
                        out[c][r] = v;
                        if sym {
                            out[r][c] = v;
                        }
                    }
                }
            }
        }
    }
    for col in &out {
        check(col)?;
    }
    Ok(out)
}

fn update(target: &mut [Vec<f64>], x: &[Vec<f64>], a: &Columns, workers: usize) -> Result<()> {
    let n = x[0].len();
    let w = x.len();
    let b = pack(a, 0, w);
    let mut jobs: Vec<_> = (0..n.div_ceil(TILE))
        .map(|_| Vec::with_capacity(target.len()))
        .collect();
    for col in target {
        for (part, job) in col.chunks_mut(TILE).zip(&mut jobs) {
            job.push(part);
        }
    }
    parallel_indexed_jobs(jobs.into_iter(), workers, |i, mut dst| {
        let first = i * TILE;
        let rows = TILE.min(n - first);
        let mut buf = vec![[0.; 4]; w];
        for r in (0..rows).step_by(4) {
            let take = (rows - r).min(4);
            for (row, col) in buf.iter_mut().zip(x) {
                row[..take].copy_from_slice(&col[first + r..first + r + take]);
            }
            for (d, c) in dst.chunks_mut(4).zip(b.chunks_exact(w)) {
                let tile = micro(&buf, c);
                for (out, v) in d.iter_mut().zip(tile) {
                    for k in 0..take {
                        out[r + k] += v[k];
                    }
                }
            }
        }
        Ok(())
    })
}

fn transpose(x: &Columns) -> Columns {
    (0..x[0].len())
        .map(|i| x.iter().map(|col| col[i]).collect())
        .collect()
}

fn product(a: &Columns, b: &Columns) -> Columns {
    b.iter()
        .map(|col| {
            let mut v = vec![0.; a[0].len()];
            for (&s, x) in col.iter().zip(a) {
                axpy(&mut v, s, x);
            }
            v
        })
        .collect()
}

fn subtract(x: &mut [Vec<f64>], y: &[Vec<f64>]) {
    for (x, y) in x.iter_mut().zip(y) {
        axpy(x, -1., y);
    }
}

fn shift_diagonal(a: &mut [Vec<f64>], s: f64) {
    for (i, col) in a.iter_mut().enumerate() {
        col[i] += s;
    }
}

// Thin Cholesky QR in the small Gram matrix. Work relative to the
// input column to retain weak independent ports.
// Keep the rectangular factor even when columns are dropped. Their
// actual defects enter the certificate before accepting the model.
fn qr(m: &Columns, limit: usize, scale: f64) -> Result<(Columns, Columns)> {
    let n = m.len();
    let mut r: Columns = vec![vec![]; n];
    let mut inv: Columns = vec![];
    let mut pivots = vec![];
    for j in 0..n {
        for (i, &k) in pivots.iter().enumerate() {
            let col: &Vec<f64> = &r[k];
            let h = (m[j][k] - dot(&r[j], &col[..i])) / col[i];
            r[j].push(h);
        }
        let d = m[j][j] - dot(&r[j], &r[j]);
        check(&[d])?;
        if d <= 64. * (n as f64) * f64::EPSILON * m[j][j] + 1e-24 * scale || inv.len() == limit {
            continue;
        }
        let root = d.sqrt();
        let mut u = vec![0.; n];
        u[j] = 1.;
        for (&v, col) in r[j].iter().zip(&inv) {
            axpy(&mut u, -v, col);
        }
        for v in &mut u {
            *v /= root;
        }
        check(&u)?;
        r[j].push(root);
        inv.push(u);
        pivots.push(j);
    }
    for col in &mut r {
        col.resize(inv.len(), 0.);
    }
    Ok((r, inv))
}

// Incremental block elimination at t=1 predicts when a full spectral
// audit is worthwhile. The next Gram is already available for QR.
// A prediction can only request an audit, never approve a model.
#[derive(Default)]
struct Predictor {
    inverse: Columns,
    z: Columns,
    schur: Columns,
}
impl Predictor {
    fn advance(&mut self, diag: &Columns, r: &Columns, p: &Projection) -> Result<()> {
        let mut d = diag.clone();
        shift_diagonal(&mut d, 1.);
        let load = if self.z.is_empty() {
            self.schur = p.s0.clone();
            for (s, c) in self.schur.iter_mut().zip(&p.ce) {
                axpy(s, 1., c);
            }
            r.clone()
        } else {
            let mut off = product(r, &self.z);
            for v in off.iter_mut().flatten() {
                *v = -*v;
            }
            subtract(&mut d, &product(r, &product(&self.inverse, &transpose(r))));
            off
        };
        let (_, u) = qr(&d, d.len(), 0.)?;
        if u.len() != d.len() {
            return Err(error("singular projected RC predictor"));
        }
        self.inverse = product(&u, &transpose(&u));
        self.z = product(&self.inverse, &load);
        subtract(&mut self.schur, &product(&transpose(&load), &self.z));
        Ok(())
    }

    fn promising(&self, m: &Columns, tol: f64) -> bool {
        let gram = product(&transpose(&self.z), &product(m, &self.z));
        frob(&gram) <= tol * frob(&self.schur)
    }
}

struct Panel {
    x: Columns,
    gram: Columns,
}
impl Panel {
    fn new(a: &Interior, rhs: &Columns, times: &mut Timings) -> Result<Self> {
        let now = Instant::now();
        let x = a.factor.solve_panel(rhs, a.workers)?;
        times.solve += now.elapsed();
        let now = Instant::now();
        let gram = gram(rhs, &x, true, a.workers)?;
        times.orthogonalize += now.elapsed();
        Ok(Self { x, gram })
    }
}

#[derive(Default)]
struct Basis {
    q: Columns,
    // Only the most recent block of GQ is live.
    gq: Columns,
    ends: Vec<usize>,
    h: Columns,
    y0: Columns,
    terminal: Columns,
    metric: f64,
    adjacent: f64,
    start_defect: f64,
    early2: f64,
    predictor: Predictor,
}

impl Basis {
    fn tail(&self) -> usize {
        self.ends.iter().rev().nth(1).copied().unwrap_or(0)
    }

    fn extend(
        &mut self,
        a: &Interior,
        p: &Projection,
        panel: Panel,
        times: &mut Timings,
    ) -> Result<bool> {
        let n = a.g.dim();
        let w = a.workers;
        let start = self.q.len();
        let previous = self.tail();
        let now = Instant::now();
        let scale = self.h[previous..].iter().map(|v| dot(v, v)).sum::<f64>();
        let (r, inv) = qr(&panel.gram, n - start, scale)?;
        if inv.is_empty() {
            return Ok(false);
        }
        let rank = inv.len();
        let mut q = columns(rank, w, |_| Ok(vec![0.; n]))?;
        update(&mut q, &panel.x, &inv, w)?;
        if start > 0 {
            // Local reorthogonalization. The small correction and any
            // deflation are charged to the measured recurrence defect.
            let cross = gram(&self.gq, &panel.x, false, w)?;
            let mut adjust = product(&cross, &inv);
            for v in adjust.iter_mut().flatten() {
                *v = -*v;
            }
            update(&mut q, &self.q[previous..], &adjust, w)?;
        } else {
            self.y0 = transpose(&r);
        }
        let gq = columns(rank, w, |j| Ok(a.g.product(&q[j])))?;
        times.orthogonalize += now.elapsed();
        let now = Instant::now();
        let mut z = columns(rank, w, |j| Ok(a.t_product(&q[j])))?;
        times.spmm += now.elapsed();
        let now = Instant::now();
        let mut diag = gram(&q, &z, true, w)?;
        let mut metric = gram(&q, &gq, true, w)?;
        shift_diagonal(&mut metric, -1.);
        self.metric = self.metric.max(frob(&metric));
        if start > 0 {
            let prev = gram(&self.gq, &q, false, w)?;
            self.adjacent = self.adjacent.max(frob(&prev));
        }
        if self.metric > 1e-7 || self.adjacent > 1e-7 {
            return Err(error("lost local Lanczos orthogonality"));
        }
        for col in &mut self.h {
            col.resize(start + rank, 0.);
        }
        for (i, col) in diag.iter().enumerate() {
            let mut next = vec![0.; start + rank];
            next[start..].copy_from_slice(col);
            if start > 0 {
                for (j, off) in r.iter().enumerate() {
                    next[previous + j] = off[i];
                    self.h[previous + j][start + i] = off[i];
                }
            }
            self.h.push(next);
        }
        self.predictor.advance(&diag, &r, p)?;
        times.project += now.elapsed();

        let now = Instant::now();
        for v in diag.iter_mut().flatten() {
            *v = -*v;
        }
        update(&mut z, &gq, &diag, w)?;
        let mut minus_r = r;
        for v in minus_r.iter_mut().flatten() {
            *v = -*v;
        }
        if start > 0 {
            update(&mut z, &self.gq, &transpose(&minus_r), w)?;
        }
        times.orthogonalize += now.elapsed();
        let now = Instant::now();
        // This is F-GQ Y0 on entry, TQ-GQ H on all subsequent blocks.
        // Measure the actual solve and normalization error, including
        // every column that failed the local rank test.
        update(&mut self.terminal, &gq, &minus_r, w)?;
        let defect = frob(&self.terminal);
        check(&[defect])?;
        if start == 0 {
            self.start_defect = defect;
        } else {
            self.early2 += defect * defect;
        }
        self.terminal = z;
        self.q.extend(q);
        self.gq = gq;
        self.ends.push(self.q.len());
        times.bounds += now.elapsed();
        Ok(true)
    }
}

// Symmetric Householder reduction followed by implicit shifted QL. Keep
// each eigenvector contiguous. The cubic operations stream complete rows.
fn diagonalize(mut h: Columns, workers: usize) -> Result<(Vec<f64>, Columns)> {
    let n = h.len();
    let mut d = vec![0.; n];
    let mut e = vec![0.; n];
    for k in 0..n {
        d[k] = h[k][k];
        let (top, sub) = h.split_at_mut(k + 1);
        let v = &mut top[k][k + 1..];
        let len = norm(v);
        if len == 0. {
            continue;
        }
        e[k] = -len.copysign(v[0]);
        v[0] -= e[k];
        let scale = norm(v).recip();
        for x in &mut *v {
            *x *= scale;
        }
        let mut w: Vec<_> = sub.iter().map(|row| 2. * dot(&row[k + 1..], v)).collect();
        let alpha = dot(v, &w);
        axpy(&mut w, -alpha, v);
        for (i, row) in sub.iter_mut().enumerate() {
            let (s, t) = (v[i], w[i]);
            for ((x, &a), &b) in row[k + 1..].iter_mut().zip(v.iter()).zip(&w) {
                *x -= s * b + t * a;
            }
        }
    }
    let mut u = vec![vec![0.; n]; n];

    let mut sweeps = vec![];
    let mut rotations = vec![];
    for l in 0..n {
        let mut iterations = 0;
        loop {
            let mut m = l;
            while m + 1 < n && e[m].abs() > f64::EPSILON * (d[m].abs() + d[m + 1].abs()) {
                m += 1;
            }
            if l == m {
                break;
            }
            iterations += 1;
            if iterations > 64 {
                return Err(error("RC symmetric QL did not converge"));
            }
            let half = 0.5 * (d[l + 1] - d[l]);
            let mut g = d[m] - d[l] + e[l] * (e[l] / (half + half.hypot(e[l]).copysign(half)));
            let (mut s, mut c, mut shift) = (1., 1., 0.);
            sweeps.push((m, rotations.len(), m - l));
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                let r = f.hypot(g);
                e[i + 1] = r;
                (s, c) = if r == 0. { (0., 1.) } else { (f / r, g / r) };
                g = d[i + 1] - shift;
                let t = (d[i] - g) * s + 2. * c * b;
                shift = s * t;
                d[i + 1] = g + shift;
                g = c * t - b;
                rotations.push((c, s));
            }
            d[l] -= shift;
            e[l] = g;
            e[m] = 0.;
        }
    }
    check(&d)?;
    // QL decisions are scalar. Replay the rotations in exactly the same
    // order on independent strips of the identity, keeping the carried
    // row in registers and the strip in private cache.
    const LANES: usize = 16;
    let mut panels = vec![vec![[0.; LANES]; n]; n.div_ceil(LANES)];
    parallel_indexed_jobs(panels.iter_mut(), workers, |k, panel| {
        for (i, row) in panel.iter_mut().skip(k * LANES).take(LANES).enumerate() {
            row[i] = 1.;
        }
        for &(m, start, len) in &sweeps {
            let mut y = panel[m];
            let rows = &mut panel[m - len..=m];
            for (i, &(c, s)) in (0..len).rev().zip(&rotations[start..start + len]) {
                let x = rows[i];
                for j in 0..LANES {
                    rows[i + 1][j] = s * x[j] + c * y[j];
                    y[j] = c * x[j] - s * y[j];
                }
            }
            panel[m - len] = y;
        }
        Ok(())
    })?;
    for (j, panel) in panels.iter().enumerate() {
        for (row, x) in u.iter_mut().zip(panel) {
            for (v, w) in row[j * LANES..].iter_mut().zip(x) {
                *v = *w;
            }
        }
    }

    parallel_jobs(u.iter_mut(), workers, |v| {
        for (k, row) in h.iter().enumerate().rev() {
            let w = &row[k + 1..];
            let x = &mut v[k + 1..];
            axpy(x, -2. * dot(x, w), w);
        }
        check(v)
    })?;
    Ok((d, u))
}

// Only the first block couples to F. Save the last rows of the rotation
// for the Lanczos remainder, including a possibly deflated last block.
struct Modes {
    lambda: Vec<f64>,
    y: Columns,
    last: Columns,
}

impl Modes {
    fn new(b: &Basis, ports: usize, workers: usize) -> Result<(Self, Columns)> {
        let (lambda, u) = diagonalize(b.h.clone(), workers)?;
        let y = columns(u.len(), workers, |j| {
            let mut row = vec![0.; ports];
            for (&w, y) in u[j].iter().zip(&b.y0) {
                axpy(&mut row, w, y);
            }
            Ok(row)
        })?;
        let last = u.iter().map(|v| v[b.tail()..].to_vec()).collect();
        Ok((Self { lambda, y, last }, u))
    }

    fn schur(&self, t: f64, s0: &Columns, ce: &Columns) -> Result<Columns> {
        let mut s = s0.clone();
        for (i, row) in s.iter_mut().enumerate() {
            axpy(&mut row[..=i], t, &ce[i][..=i]);
        }
        for (&lambda, y) in self.lambda.iter().zip(&self.y) {
            let gain = -t * t / (1. + t * lambda);
            for (i, row) in s.iter_mut().enumerate() {
                axpy(&mut row[..=i], gain * y[i], &y[..=i]);
            }
        }
        for i in 0..s.len() {
            check(&s[i])?;
            for j in 0..i {
                s[j][i] = s[i][j];
            }
        }
        Ok(s)
    }
}

// For a block B, X the computed solution and J = B-GX,
// B' G^-1 B = B' X + X' J + J' G^-1 J. Keep the small terminal
// Gram matrix so the certificate weights individual Lanczos directions.
struct DualGram {
    gram: Columns,
    slack: f64,
}

impl DualGram {
    fn new(a: &Interior, b: &Columns) -> Result<Self> {
        let x = a.factor.solve_panel(b, a.workers)?;
        let mut defects = vec![0.; b.len()];
        parallel_indexed_jobs(defects.iter_mut(), a.workers, |i, v| {
            *v = solve_defect(a.g, &b[i], &x[i]);
            Ok(())
        })?;
        let defect = defects.iter().sum::<f64>();
        let gram = gram(b, &x, true, a.workers)?;
        let slack = 2. * frob(&x) * (defect.sqrt() + a.g.dim() as f64 * f64::EPSILON * frob(b))
            + defect / a.alpha;
        check(&[slack])?;
        Ok(Self { gram, slack })
    }

    fn euclidean(a: &Interior, b: &Columns) -> Result<Self> {
        let gram = gram(b, b, true, a.workers)?;
        let slack = (a.g.dim() + 4) as f64 * f64::EPSILON * frob(b).powi(2);
        check(&[slack])?;
        Ok(Self { gram, slack })
    }

    fn norm(&self) -> f64 {
        (frob(&self.gram) + self.slack).sqrt()
    }

    // ||B X||_F, or the Schatten 4-norm when bounding the
    // Frobenius norm of X'B' A^-1 B X on the real axis.
    fn weighted(&self, x: &Columns, fourth: bool) -> f64 {
        if x.is_empty() {
            return 0.;
        }
        let xt = transpose(x);
        let v = product(&self.gram, &xt);
        let energy = if fourth {
            frob(&product(x, &v))
        } else {
            v.iter().zip(&xt).map(|(r, s)| dot(r, s)).sum::<f64>().abs()
        };
        let eps = self.slack + (x.len() + 1) as f64 * 8. * f64::EPSILON * frob(&self.gram);
        (energy + eps * frob(x).powi(2)).sqrt()
    }
    fn vector(&self, x: &[f64]) -> f64 {
        let energy: f64 = self
            .gram
            .iter()
            .zip(x)
            .map(|(row, &v)| v * dot(row, x))
            .sum();
        let eps = self.slack + (x.len() + 1) as f64 * 8. * f64::EPSILON * frob(&self.gram);
        (energy.abs() + eps * dot(x, x)).sqrt()
    }
}

fn max_row(m: &Matrix) -> f64 {
    (0..m.dim())
        .map(|i| m.row(i).iter().map(|(_, x)| x.abs()).sum())
        .fold(0., f64::max)
}

// Use the computed residual of the dual solve too. If Gx = b - r then
// b'G^-1 b = b'x + x'r + r'G^-1 r.
fn solve_defect(g: &Matrix, b: &[f64], x: &[f64]) -> f64 {
    let mut defect = 0.;
    for (i, &bi) in b.iter().enumerate() {
        let row = g.row(i);
        let mut r = bi;
        let mut scale = bi.abs();
        for &(j, v) in row {
            let term = v * x[j];
            r -= term;
            scale += term.abs();
        }
        defect += (r.abs() + (row.len() + 2) as f64 * f64::EPSILON * scale).powi(2);
    }
    defect
}

// Denote the (unrotated) port loads by Y, padded with zeroes, and put
// D = F-GQY, W = TQ-GQH. The trial lift for complex s is X+QZ.
// The exact excess of its energy over S is R' (G+sT)^-1 R with a
// plain transpose. For Re s >= 0 both 1/alpha and the tighter
// dual G norm are valid bounds. The terminal Grams also audit BE loads.
struct Bounds {
    e: f64,
    d: f64,
    early: f64, // Euclidean defects
    last: DualGram,
    history: DualGram,
    alpha: f64,
    q_norm: f64,
    load: f64,
    eigen: f64,
    local: f64,
    first: f64,
    moment: f64,
    spectral: f64,
    feed: f64,
    coupling: Columns,
    arithmetic: f64,
    capacitive: bool,
    g_norm: f64,
}

impl Bounds {
    fn new(a: &Interior, p: &Projection, b: &Basis, u: &Columns, m: &Modes) -> Result<Self> {
        let r = u.len();
        let fy = frob(&m.y);
        let ranges: Vec<_> = (0..r)
            .map(|j| {
                let k = b.ends.partition_point(|&e| e <= j);
                let lo = if k < 2 { 0 } else { b.ends[k - 2] };
                lo..b.ends.get(k + 1).copied().unwrap_or(r)
            })
            .collect();
        let mut defects = vec![[0.; 2]; r];
        parallel_indexed_jobs(defects.iter_mut(), a.workers, |i, v| {
            for j in 0..=i {
                v[0] += 2. * (dot(&u[i], &u[j]) - f64::from(i == j)).powi(2);
            }
            // H has only the diagonal and neighbouring blocks.
            for (j, (h, range)) in b.h.iter().zip(&ranges).enumerate() {
                v[1] +=
                    (dot(&u[i][range.clone()], &h[range.clone()]) - m.lambda[i] * u[i][j]).powi(2);
            }
            check(v)
        })?;
        let rotation = defects.iter().map(|v| v[0]).sum::<f64>().sqrt();
        let eigen = defects.iter().map(|v| v[1]).sum::<f64>().sqrt();
        if rotation > 1e-8 {
            return Err(error("lost modal orthogonality"));
        }
        let load = (rotation + 4. * (p.s0.len() + 1) as f64 * f64::EPSILON) * fy;
        let last = DualGram::new(a, &b.terminal)?;
        let history = DualGram::euclidean(a, &b.terminal)?;
        let leak = if r == 0 {
            0.
        } else {
            frob(&gram(&b.q[b.tail()..], &b.terminal, false, a.workers)?)
        };
        let e = frob(&p.e);
        let d = b.start_defect;
        let early = b.early2.sqrt();
        let root = a.alpha.sqrt();
        let q_norm = 1.001 * (b.ends.len() as f64).sqrt();
        let g_norm = max_row(a.g).sqrt();
        let moment = (d / root).powi(2) + 2.002 * d / root * fy + (b.metric + rotation) * fy * fy;
        let spectral = max_row(a.c) * a.high / a.alpha;

        // Local Lanczos identity (Paige). Write M=Q'GQ=I+B+B' with
        // B block upper triangular, half the defect on the diagonal.
        // J=BH-HB+Q'W is symmetric since MH+Q'W=Q'TQ. Thus only its
        // LOWER triangle matters. There BH-HB uses only the diagonal
        // and first superdiagonal of B. The last column of W contributes
        // only its own diagonal block. No assumption of global
        // orthogonality, even with repeated converged Ritz values.
        let local = 2_f64.sqrt()
            * ((b.metric + 2. * b.adjacent) * frob(&b.h) + leak + q_norm * early / root);
        let first = b.metric * fy;
        let arithmetic = p.rounding
            + (a.g.dim() + 8 * r + 32) as f64
                * f64::EPSILON
                * (frob(&p.s0) + frob(&p.ce) + fy * fy);
        let feed = d / root + 1.001 * fy;
        // F' Q U - Y_hat'. Repeated Ritz values may have appreciable
        // individual coefficients. Sum them before taking the norm.
        let mut coupling = Vec::with_capacity(r);
        for block in b.q.chunks(p.f.len()) {
            coupling.extend(gram(&p.f, block, false, a.workers)?);
        }
        let coupling = columns(r, a.workers, |i| {
            let mut out = vec![0.; p.f.len()];
            for (row, &v) in coupling.iter().zip(&u[i]) {
                axpy(&mut out, v, row);
            }
            axpy(&mut out, -1., &m.y[i]);
            Ok(out)
        })?;
        check(&[
            e,
            d,
            early,
            load,
            eigen,
            local,
            last.norm(),
            history.norm(),
            moment,
            spectral,
            arithmetic,
            feed,
            g_norm,
        ])?;
        Ok(Self {
            e,
            d,
            early,
            last,
            history,
            alpha: a.alpha,
            q_norm,
            load,
            eigen,
            local,
            first,
            moment,
            spectral,
            feed,
            coupling,
            arithmetic,
            capacitive: p.capacitive,
            g_norm,
        })
    }

    fn rounding(&self, t: f64) -> f64 {
        if self.capacitive {
            t * self.arithmetic
        } else {
            self.arithmetic
        }
    }

    // eta=sY-(I+sH)Z, R=E+s(D-WZ)+GQ eta. In the symmetric
    // part of the trial discrepancy the remote blocks cancel:
    // s Y'(M-I)Z - s Z'Q'WZ + Z'M eta
    //   -> sym(2s Z'BY + Z'(I+2B')eta) - s Z'JZ.
    // ||B|| <= m(1+max metric defect), by block Cauchy-Schwarz.
    fn error(&self, t: f64, z: f64, tail: f64, euclidean: f64) -> (f64, f64) {
        let eta = t * (self.load + self.eigen * z);
        let defect = self.e + t * (self.d + self.early * z);
        let modal = self.q_norm * eta;
        let cw = (defect + t * euclidean + self.g_norm * modal).powi(2) / self.alpha;
        let dual = (defect / self.alpha.sqrt() + modal + t * tail).powi(2);
        let leakage = z
            * (2. * self.q_norm * (self.e + t * self.d) / self.alpha.sqrt()
                + t * (self.first + self.load + self.local * z)
                + (1. + 2. * self.q_norm.powi(2)) * eta);
        (cw.min(dual) + leakage + self.rounding(t), cw)
    }
}

// Real coefficients are inverse step sizes. f_knee is in Hz. With only
// a real range specified, also cover the same upper angular frequency.
pub(crate) struct Band {
    pub(crate) k: RangeInclusive<f64>,
    pub(crate) f_knee: f64,
}
impl From<RangeInclusive<f64>> for Band {
    fn from(k: RangeInclusive<f64>) -> Self {
        Self {
            f_knee: *k.end() / std::f64::consts::TAU,
            k,
        }
    }
}

#[derive(Default, Clone, Copy)]
struct Audit {
    relative: f64,
    cw: f64,
    intervals: usize,
}
impl Audit {
    fn merge(&mut self, other: Self) {
        self.relative = self.relative.max(other.relative);
        self.cw = self.cw.max(other.cw);
        self.intervals += other.intervals;
    }
}

struct BandCheck<'a> {
    p: &'a Projection,
    m: &'a Modes,
    b: &'a Bounds,
    tol: f64,
    y: Vec<Quad>,
    last: Vec<Quad>,
}

impl<'a> BandCheck<'a> {
    fn new(p: &'a Projection, m: &'a Modes, b: &'a Bounds, tol: f64) -> Self {
        let panels = |matrix: &Columns| {
            if matrix.is_empty() {
                vec![]
            } else {
                pack(&transpose(matrix), 0, matrix.len())
            }
        };
        Self {
            p,
            m,
            b,
            tol,
            y: panels(&m.y),
            last: panels(&m.last),
        }
    }

    // U_last diag(coeff) Y in O(p^2 r). The same modal panels serve
    // every real endpoint and every Taylor coefficient on both axes.
    fn contract(&self, coeff: &[Complex], imag: bool, out: &mut Columns) {
        let n = coeff.len();
        if n == 0 {
            return;
        }
        let mut weighted = vec![[0.; 4]; n];
        for (src, rows) in self.last.chunks_exact(n).zip(out.chunks_mut(4)) {
            for ((x, w), d) in src.iter().zip(coeff).zip(&mut weighted) {
                let c = if imag { w.im } else { w.re };
                for k in 0..4 {
                    d[k] = x[k] * c;
                }
            }
            for (j, panel) in self.y.chunks_exact(n).enumerate() {
                for (tile, row) in micro(panel, &weighted).iter().zip(rows.iter_mut()) {
                    for (dst, &v) in row[4 * j..].iter_mut().zip(tile) {
                        *dst = v;
                    }
                }
            }
        }
    }

    // On each segment enclose s/(1+s lambda) by a midpoint power
    // series. Contract the terminal block BEFORE taking norms, to
    // retain modal cancellation. Re s >= 0, and the geometric tail
    // uses the actual ratio for each pole. A zero width is a point.
    fn enclose(&self, lo: f64, hi: f64, imag: bool) -> Result<(f64, f64, f64)> {
        let m = self.m;
        let s = |v| {
            if imag {
                Complex::new(0., v)
            } else {
                Complex::new(v, 0.)
            }
        };
        let mid = s((lo + hi) * 0.5);
        let half = s((hi - lo) * 0.5);
        let mut coeff = Vec::with_capacity(m.y.len());
        let mut slope = Vec::with_capacity(m.y.len());
        let mut ratio = Vec::with_capacity(m.y.len());
        let mut z2 = 0.;
        let one = Complex::new(1., 0.);
        for (&v, y) in m.lambda.iter().zip(&m.y) {
            let inv = one / (one + mid * v);
            let rho = half * inv * (-v);
            if !rho.is_finite() || rho.abs() >= 1. {
                return Err(error("unresolved Lanczos interval"));
            }
            ratio.push(rho);
            coeff.push(mid * inv);
            slope.push(half * inv * inv);
            z2 += (hi / (one + s(hi) * v).abs()).powi(2) * dot(y, y);
        }
        let mut real = vec![vec![0.; self.p.ce.len()]; m.last.first().map_or(0, Vec::len)];
        let mut imaginary = real.clone();
        let mut dual = 0.;
        let mut euclidean = 0.;
        let order = if lo == hi { 0 } else { 7 };
        for j in 0..=order {
            self.contract(&coeff, false, &mut real);
            if imag {
                self.contract(&coeff, true, &mut imaginary);
            }
            let weight = |g: &DualGram, fourth: bool| {
                let v = g.weighted(&real, fourth);
                if imag {
                    v.hypot(g.weighted(&imaginary, false))
                } else {
                    v
                }
            };
            dual += weight(&self.b.last, !imag);
            euclidean += weight(&self.b.history, false);
            if j == 0 {
                coeff.copy_from_slice(&slope);
            } else {
                for (w, rho) in coeff.iter_mut().zip(&ratio) {
                    *w = *w * *rho;
                }
            }
        }
        let remainder =
            m.y.iter()
                .zip(coeff)
                .zip(ratio)
                .map(|((y, c), rho)| (c.abs() / (1. - rho.abs())).powi(2) * dot(y, y))
                .sum::<f64>()
                .sqrt();
        let extra = 1.001 * remainder + 8. * (1 + m.y.len()) as f64 * f64::EPSILON * z2.sqrt();
        Ok((
            1.001 * z2.sqrt(),
            dual + self.b.last.norm() * extra,
            euclidean + self.b.history.norm() * extra,
        ))
    }

    fn interval(&self, lo: f64, hi: f64, imag: bool, depth: usize) -> Result<Audit> {
        let (z, dual, euclidean) = self.enclose(lo, hi, imag)?;
        let (err, cw) = self.b.error(hi, z, dual, euclidean);
        // S(t) is PSD and increasing for real t. On the imaginary
        // axis Re S is increasing, Im S / omega is decreasing.
        // For all-capacitive ports bound error/|s| at hi.
        let scale = if imag {
            let mut diag: Vec<_> = (0..self.p.s0.len())
                .map(|i| {
                    if self.b.capacitive {
                        hi * self.p.ce[i][i]
                    } else {
                        self.p.s0[i][i]
                    }
                })
                .collect();
            for (&v, y) in self.m.lambda.iter().zip(&self.m.y) {
                let gain = if self.b.capacitive {
                    -hi * hi * (hi * v) / (1. + (hi * v).powi(2))
                } else {
                    lo * lo / (1. + (lo * v).powi(2))
                };
                for (d, x) in diag.iter_mut().zip(y) {
                    *d += gain * x * x;
                }
            }
            norm(&diag)
        } else {
            frob(&self.m.schur(
                if self.b.capacitive { hi } else { lo },
                &self.p.s0,
                &self.p.ce,
            )?)
        };
        let mass = hi * hi * self.b.moment;
        check(&[err, cw, mass, scale])?;
        if let Ok(theta) = relative(err, scale) {
            if theta <= self.tol && mass <= self.tol * (scale - err) {
                return Ok(Audit {
                    relative: theta,
                    cw,
                    intervals: 1,
                });
            }
        }
        let mid = 0.5 * (lo + hi);
        if depth == 0 || mid <= lo || mid >= hi {
            return Err(error(format!("block Lanczos certificate failed at [{lo:e},{hi:e}] imaginary={imag}, error {err:e}, scale {scale:e}, mass {mass:e}")));
        }
        let mut high = self.interval(mid, hi, imag, depth - 1)?;
        high.merge(self.interval(lo, mid, imag, depth - 1)?);
        Ok(high)
    }

    fn certify(&self, band: &Band, workers: usize) -> Result<(Audit, Audit, [f64; 2])> {
        let low = *band.k.start() / *band.k.end();
        let omega = std::f64::consts::TAU * band.f_knee / *band.k.end();
        let mut segments = vec![(low, low, false), (1., 1., false)];
        for (min, mut hi, imag) in [(low, 1., false), (0., omega, true)] {
            loop {
                let lo = if hi * self.b.spectral <= 0.5 {
                    min
                } else {
                    (0.5 * hi).max(min)
                };
                segments.push((lo, hi, imag));
                if lo == min {
                    break;
                }
                hi = lo;
            }
        }
        let mut results = vec![Audit::default(); segments.len()];
        parallel_indexed_jobs(results.iter_mut(), workers, |i, v| {
            let (lo, hi, imag) = segments[i];
            *v = self.interval(lo, hi, imag, 8)?;
            Ok(())
        })?;
        let (mut real, mut ac) = (Audit::default(), Audit::default());
        let endpoints = [results[0].cw, results[1].cw];
        for ((_, _, imag), audit) in segments.into_iter().zip(results) {
            if imag {
                ac.merge(audit);
            } else {
                real.merge(audit);
            }
        }
        Ok((real, ac, endpoints))
    }
}

/// Storage and dense interface gates. Use division and checked sums
/// so overflow cannot qualify a block for reduction.
pub(crate) fn density_gate(
    nnz_rom: usize,
    nnz_block: usize,
    p: usize,
    q: usize,
    nnz_g: usize,
    nnz_c: usize,
) -> bool {
    nnz_rom <= nnz_block / 2
        && p.checked_add(q)
            .and_then(|n| n.checked_mul(n))
            .zip(nnz_g.checked_add(nnz_c))
            .is_some_and(|(dense, sparse)| dense <= sparse)
}

// Permit roundoff on a common-mode nullspace, never a resolved negative
// pivot. Checking S0 and Ce - Y' Lambda^-1 Y proves passivity for all t.
fn psd(mut h: Columns) -> Result<()> {
    let slack = 128. * f64::EPSILON * frob(&h);
    for k in 0..h.len() {
        let pivot = h[k][k] + slack;
        if !pivot.is_finite() || pivot < 0. {
            return Err(error("indefinite reduced RC pencil"));
        }
        for i in k + 1..h.len() {
            if pivot == 0. && h[i][k] == 0. {
                continue;
            }
            let t = h[i][k] / pivot;
            for j in k + 1..=i {
                h[i][j] -= t * h[j][k];
            }
        }
    }
    Ok(())
}

/// A (dense, symmetric) Loewner bracket. In exact arithmetic
/// S_hat - residual_gram <= S <= S_hat. Allow +/- slack I for
/// finite precision in the computed lift, projection and dual solve.
pub(crate) struct PortCertificate {
    pub(crate) residual_gram: Columns,
    pub(crate) slack: f64,
    pub(crate) relative: f64,
}

pub(crate) struct BlockLanczosModalRc<'a> {
    // The full-size arrays are used only by the independent point audit.
    interior: Interior<'a>,
    q: Columns,
    rotation: Columns,
    p: Projection,
    modes: Modes,
    bounds: Bounds,
    band: RangeInclusive<f64>,
    blocks: usize,
    relative: f64,
    state: Vec<f64>,
    state_error: Option<f64>,
    energy: f64,
    ac: Audit,
    endpoint_cw: [f64; 2],
    times: Timings,
}

fn relative(bound: f64, scale: f64) -> Result<f64> {
    if scale > bound && bound >= 0. && scale.is_finite() {
        Ok(bound / (scale - bound))
    } else if scale == 0. && bound == 0. {
        Ok(0.)
    } else {
        Err(error("unresolved Lanczos port scale"))
    }
}

impl<'a> BlockLanczosModalRc<'a> {
    /// Decline an ungrounded resistive interior, indefinite pencil, loss of
    /// rank/orthogonality or a missed band tolerance. No shifted refactor.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn build(
        g_ii: &'a Matrix,
        c_ii: &'a Matrix,
        g_ib: &Border,
        c_ib: &Border,
        band: impl Into<Band>,
        tol: f64,
        max_blocks: usize,
        workers: usize,
    ) -> Result<Self> {
        let band = band.into();
        let k_range = band.k.clone();
        let (low, high) = (*k_range.start(), *k_range.end());
        let ports = g_ib.ib.len();
        if !(low >= 0.
            && low <= high
            && high > 0.
            && high.is_finite()
            && band.f_knee > 0.
            && (std::f64::consts::TAU * band.f_knee / high).is_finite()
            && tol > 0.
            && tol.is_finite())
            || max_blocks == 0
            || workers == 0
            || ports == 0
            || g_ii.dim() == 0
            || c_ii.dim() != g_ii.dim()
        {
            return Err(error("invalid block Lanczos inputs"));
        }
        let mut times = Timings::default();
        let now = Instant::now();
        g_ib.validate(g_ii, ports)?;
        c_ib.validate(c_ii, ports)?;
        times.validate = now.elapsed();
        let factor = Factor::new(g_ii)?;
        let now = Instant::now();
        let interior = Interior {
            g: g_ii,
            c: c_ii,
            high,
            alpha: factor.alpha_cw(g_ii)?,
            factor,
            workers,
        };
        times.cw = now.elapsed();
        let p = Projection::new(&interior, g_ib, c_ib, &mut times)?;
        psd(p.s0.clone())?;
        let mut b = Basis {
            terminal: p.f.clone(),
            ..Basis::default()
        };
        let mut panel = Panel::new(&interior, &b.terminal, &mut times)?;
        loop {
            let extended = b.extend(&interior, &p, panel, &mut times)?;
            if !extended && b.q.is_empty() {
                b.start_defect = frob(&p.f);
                b.terminal.clear();
            }
            let done = !extended || b.ends.len() == max_blocks || b.q.len() == g_ii.dim();
            let next = if done {
                None
            } else {
                Some(Panel::new(&interior, &b.terminal, &mut times)?)
            };
            if done
                || next
                    .as_ref()
                    .is_some_and(|v| b.predictor.promising(&v.gram, tol))
            {
                let now = Instant::now();
                let (modes, rotation) = Modes::new(&b, ports, workers)?;
                times.eigen += now.elapsed();
                let now = Instant::now();
                let mut cinf = p.ce.clone();
                for (&lambda, y) in modes.lambda.iter().zip(&modes.y) {
                    if lambda <= 0. {
                        return Err(error("unresolved Lanczos time constant"));
                    }
                    for (row, &v) in cinf.iter_mut().zip(y) {
                        axpy(row, -v / lambda, y);
                    }
                }
                psd(cinf)?;
                let bounds = Bounds::new(&interior, &p, &b, &rotation, &modes)?;
                times.bounds += now.elapsed();
                let now = Instant::now();
                let certificate = BandCheck::new(&p, &modes, &bounds, tol).certify(&band, workers);
                times.band += now.elapsed();
                match certificate {
                    Ok((real, ac, endpoint_cw)) => {
                        return Ok(Self {
                            state: vec![0.; b.q.len()],
                            state_error: None,
                            energy: 0.,
                            blocks: b.ends.len(),
                            relative: real.relative.max(ac.relative),
                            ac,
                            endpoint_cw,
                            times,
                            interior,
                            q: b.q,
                            rotation,
                            p,
                            modes,
                            bounds,
                            band: k_range,
                        })
                    }
                    Err(e) if done => return Err(e),
                    Err(_) => {}
                }
            }
            panel = next.ok_or_else(|| error("exhausted Lanczos subspace"))?;
        }
    }

    fn normalized(&self, k: f64) -> Result<f64> {
        if self.band.contains(&k) {
            Ok(k / self.interior.high)
        } else {
            Err(error("outside certified RC interval"))
        }
    }

    pub(crate) fn eval_schur(&self, k: f64) -> Result<Columns> {
        self.modes
            .schur(self.normalized(k)?, &self.p.s0, &self.p.ce)
    }

    /// Audit one coefficient in original coordinates, independently of
    /// the three-term recurrence. This is intentionally off the step path.
    pub(crate) fn certify_port_admittance(&self, k: f64) -> Result<PortCertificate> {
        let t = self.normalized(k)?;
        let a = &self.interior;
        let ports = self.p.s0.len();
        let lift = columns(ports, a.workers, |j| {
            let mut z = vec![0.; self.q.len()];
            for ((u, &v), y) in self
                .rotation
                .iter()
                .zip(&self.modes.lambda)
                .zip(&self.modes.y)
            {
                axpy(&mut z, t * y[j] / (1. + t * v), u);
            }
            let mut x = vec![0.; a.g.dim()];
            for (&w, q) in z.iter().zip(&self.q) {
                axpy(&mut x, w, q);
            }
            Ok(x)
        })?;
        let residual = columns(ports, a.workers, |j| {
            let mut r = self.p.e[j].clone();
            axpy(&mut r, t, &self.p.f[j]);
            axpy(&mut r, -1., &a.g.product(&lift[j]));
            axpy(&mut r, -t, &a.t_product(&lift[j]));
            Ok(r)
        })?;
        let DualGram { gram, slack } = DualGram::new(a, &residual)?;
        let s = self.eval_schur(k)?;
        let discrepancy = symmetric(ports, |i, j| {
            let trial = self.p.s0[i][j] + t * self.p.ce[i][j]
                - dot(&lift[i], &self.p.e[j])
                - t * dot(&lift[i], &self.p.f[j])
                - dot(&residual[i], &lift[j]);
            s[i][j] - trial
        })?;
        let slack = frob(&discrepancy) + slack + self.bounds.rounding(t);
        let scale = frob(&s);
        let relative = relative(frob(&gram) + slack, scale)?;
        Ok(PortCertificate {
            residual_gram: gram,
            slack,
            relative,
        })
    }

    /// Boundary RHS before solving for v_new. This includes the direct
    /// p-by-p capacitance stamp. Repeated trials leave the state intact.
    pub(crate) fn history_rhs(&self, k: f64, v_b_hist: &[f64]) -> Result<Vec<f64>> {
        let t = self.normalized(k)?;
        if v_b_hist.len() != self.p.ce.len() {
            return Err(error("invalid RC voltage history"));
        }
        check(v_b_hist)?;
        let mut rhs: Vec<_> = self.p.ce.iter().map(|row| t * dot(row, v_b_hist)).collect();
        for (j, (&lambda, y)) in self.modes.lambda.iter().zip(&self.modes.y).enumerate() {
            axpy(
                &mut rhs,
                t / (1. + t * lambda) * (self.state[j] - t * dot(y, v_b_hist)),
                y,
            );
        }
        check(&rhs)?;
        Ok(rhs)
    }

    /// Accept one backward Euler step, starting at DC (zero dynamic
    /// state). The recurrence and audit cost O(p r). Returns an absolute
    /// 2-norm error bound for S_hat v_new - history_rhs, including the
    /// accumulated omitted interior state for this voltage sequence.
    pub(crate) fn step_modal_state(
        &mut self,
        k: f64,
        v_b_new: &[f64],
        v_b_hist: &[f64],
    ) -> Result<f64> {
        let t = self.normalized(k)?;
        let ports = self.p.ce.len();
        if v_b_new.len() != ports || v_b_hist.len() != ports {
            return Err(error("invalid RC voltage history"));
        }
        check(v_b_new)?;
        check(v_b_hist)?;
        let mut dv = v_b_new.to_vec();
        axpy(&mut dv, -1., v_b_hist);
        let mut next = Vec::with_capacity(self.state.len());
        let mut last = vec![0.; self.modes.last.first().map_or(0, Vec::len)];
        let mut change = 0.;
        let mut defect = 0.;
        let mut leakage = vec![0.; ports];
        for (j, (&lambda, y)) in self.modes.lambda.iter().zip(&self.modes.y).enumerate() {
            let gain = t / (1. + t * lambda);
            let old = self.state[j];
            let drive = dot(y, &dv);
            let u = gain * (lambda * old - drive);
            next.push(u);
            defect += (u + t * (lambda * (u - old) + drive)).powi(2);
            axpy(&mut leakage, u - old, &self.bounds.coupling[j]);
            axpy(&mut last, u - old, &self.modes.last[j]);
            change += (u - old).powi(2);
        }
        check(&next)?;
        // In G-whitened coordinates the homogeneous BE gain is <= rho.
        // For the accumulated voltage error use the original coordinates:
        // G e_n + C(e_n-e_prev)/h = rho_n. Test with h e_n, telescope
        // capacitor energy, then use Young's inequality. From zero error,
        // sum h ||e_n||^2 <= alpha^-2 sum h ||rho_n||^2. Include the
        // initial capacitor energy for a nonzero DC solve defect.
        let b = &self.bounds;
        let root = b.alpha.sqrt();
        let dv = norm(&dv);
        let change = change.sqrt();
        let rho = t * b.spectral / (1. + t * b.spectral);
        let base = b.e * norm(v_b_new) + t * (b.d * dv + 1.001 * b.early * change);
        let modal = b.q_norm * (defect.sqrt() + t * (b.load * dv + b.eigen * change));
        let residual = base + t * b.history.vector(&last) + b.g_norm * modal;
        let load = base / root + t * b.last.vector(&last) + modal;
        let prior = self
            .state_error
            .unwrap_or_else(|| b.e / root * norm(v_b_hist));
        let state_error = rho * prior + load;
        let initial = if self.state_error.is_none() {
            b.spectral * prior * prior / (self.interior.high * b.alpha)
        } else {
            0.
        };
        // k=0 establishes a fresh DC state for the next BE trajectory.
        let energy = if k > 0. {
            self.energy + initial + (residual / b.alpha).powi(2) / k
        } else {
            0.
        };

        let current_error = b.e / root * (state_error + 1.001 * b.q_norm * norm(&next))
            + t * (norm(&leakage) + b.feed * (prior + load))
            + b.rounding(t) * (norm(v_b_new) + norm(v_b_hist));
        check(&[state_error, current_error, energy])?;
        self.state = next;
        self.state_error = (k > 0.).then_some(state_error);
        self.energy = energy;
        Ok(current_error)
    }

    /// Bound on accumulated h-weighted squared interior voltage error.
    pub(crate) fn history_energy_bound(&self) -> f64 {
        self.energy
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PassiveSchur;
    use std::{hint::black_box, time::Instant};

    fn pex(preset: &str) -> Result<(Matrix, Matrix, usize)> {
        use std::{collections::BTreeSet, fs, process::Command};
        let dir = std::env::temp_dir().join(format!("lanczos3d-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let path = dir.join(format!("{preset}.sp"));
        let status = Command::new("python3")
            .arg("/tmp/gen_pex_bench.py")
            .args(["--preset", preset, "--out"])
            .arg(&path)
            .status()
            .unwrap();
        assert!(status.success());
        let deck = fs::read_to_string(&path).unwrap();
        fs::remove_file(path).unwrap();
        fs::remove_dir(dir).unwrap();
        // Keep only passive cards and the numerical shunt option. The
        // generator uses one-line M and V cards, all terminals are named.
        let mut ports = BTreeSet::new();
        let mut rc = String::new();
        let mut mos = 0;
        for line in deck.lines() {
            if line.starts_with(['R', 'C']) || line.starts_with(".option ") {
                rc.push_str(line);
                rc.push('\n');
            } else if line.starts_with(['M', 'V']) {
                let active = line.starts_with('M');
                mos += usize::from(active);
                ports.extend(
                    line.split_whitespace()
                        .skip(1)
                        .take(if active { 4 } else { 2 }),
                );
            }
        }
        assert_eq!(mos, 64);
        ports.remove("0");
        let circuit = crate::parse_netlist(&rc)?;
        let p = ports.len();
        let dim = circuit.initial().len();
        let mut index = vec![usize::MAX; dim];
        for (j, port) in ports.into_iter().enumerate() {
            index[circuit.node(port).unwrap().0] = j;
        }
        let mut next = p;
        for i in &mut index {
            if *i == usize::MAX {
                *i = next;
                next += 1;
            }
        }
        let stamp = |triples: Vec<(usize, usize, f64)>| {
            let mut m = Matrix::new(dim);
            for (i, j, v) in triples {
                m.add(index[i], index[j], v);
            }
            m
        };
        let stamps = circuit.passive_linear_decomposition();
        Ok((stamp(stamps.g_lin), stamp(stamps.c_lin), p))
    }

    fn compare(s: &Columns, exact: &Matrix) -> f64 {
        let mut err = s.clone();
        for (i, row) in err.iter_mut().enumerate() {
            for &(j, v) in exact.row(i) {
                row[j] -= v;
            }
        }
        let scale = (0..exact.dim())
            .flat_map(|i| exact.row(i))
            .map(|(_, x)| x * x)
            .sum::<f64>()
            .sqrt();
        frob(&err) / scale
    }

    fn edge(m: &mut Matrix, i: usize, j: usize, x: f64) {
        m.add(i, i, x);
        m.add(j, j, x);
        m.add(i, j, -x);
        m.add(j, i, -x);
    }

    fn grid(p: usize) -> (Matrix, Matrix) {
        let n = 5 * 4 * 3;
        let mut g = Matrix::new(p + n);
        let mut c = Matrix::new(p + n);
        for j in 0..n {
            let i = p + j;
            g.add(i, i, 0.2);
            c.add(i, i, (1 + j % 5) as f64 * 1e-16);
            if j % 5 != 0 {
                edge(&mut g, i, i - 1, 0.8);
            }
            if j / 5 % 4 != 0 {
                edge(&mut g, i, i - 5, 0.5);
            }
            if j >= 20 {
                edge(&mut c, i, i - 20, 1e-15);
                if j % 5 != 0 {
                    edge(&mut c, i, i - 21, 0.6e-15);
                }
            }
        }
        for j in 0..p {
            // Include a purely capacitive drive in the starting panel.
            if j + 1 < p {
                edge(&mut g, j, p + (13 * j) % n, 1. + j as f64 / 8.);
            }
            edge(&mut c, j, p + (17 * j + 3) % n, 2e-15);
        }
        edge(&mut c, 0, 1, 1e-15);
        (g, c)
    }

    fn build<'a>(
        g: &'a Matrix,
        c: &'a Matrix,
        gb: &Border,
        cb: &Border,
        workers: usize,
    ) -> Result<BlockLanczosModalRc<'a>> {
        BlockLanczosModalRc::build(g, c, gb, cb, 0. ..=1e13, 1e-6, 5, workers)
    }

    fn check_bracket(s: &Columns, exact: &Matrix, cert: &PortCertificate) -> Result<()> {
        psd(s.clone())?;
        let mut gap = s.clone();
        let mut upper = cert.residual_gram.clone();
        for i in 0..s.len() {
            for j in 0..s.len() {
                assert_eq!(s[i][j].to_bits(), s[j][i].to_bits());
                gap[i][j] -= exact.get(i, j);
                upper[i][j] -= gap[i][j];
            }
            gap[i][i] += cert.slack;
            upper[i][i] += cert.slack;
        }
        psd(gap)?;
        psd(upper)
    }

    #[test]
    fn grid_passivity_moments_and_residual_bracket() -> Result<()> {
        let p = 5;
        let (g, c) = grid(p);
        let (gi, gb) = Border::split(&g, p)?;
        let (ci, cb) = Border::split(&c, p)?;
        let model = build(&gi, &ci, &gb, &cb, 4)?;
        assert!((1..5).contains(&model.blocks));
        assert!(model.q.len() < gi.dim());
        let mut full = PassiveSchur::new(g, c, p, 1)?;
        let dc = model.eval_schur(0.)?;
        assert!(compare(&dc, full.h_red(0.)?) < 1e-13);
        let first = full.h_red(1e5)?;
        for (i, row) in dc.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                let diff = (first.get(i, j) - v) * 1e8 - model.p.ce[i][j];
                assert!(diff.abs() < 2e-7, "{diff:e}");
            }
        }
        for k in [0., 1e9, 1e10, 2.4e11, 1e12, 5e12, 9.3e12, 1e13] {
            let s = model.eval_schur(k)?;
            let cert = model.certify_port_admittance(k)?;
            let exact = full.h_red(k)?;
            let err = compare(&s, exact);
            assert!(err < 1e-6 && err <= cert.relative && err <= model.relative);
            check_bracket(&s, exact, &cert)?;
        }
        Ok(())
    }

    #[test]
    fn variable_step_history_matches_unreduced_currents() -> Result<()> {
        let p = 5;
        let (g, c) = grid(p);
        let (gi, gb) = Border::split(&g, p)?;
        let (ci, cb) = Border::split(&c, p)?;
        let mut model = build(&gi, &ci, &gb, &cb, 4)?;
        let mut full = PassiveSchur::new(g.clone(), c.clone(), p, 1)?;
        let mut prev = vec![0.; g.dim()];
        let mut voltage_energy = 0.;
        for (step, k) in [1e9, 1e13, 8e12, 1.3e11, 9.8e12, 4e12, 1e13]
            .into_iter()
            .enumerate()
        {
            let vb: Vec<_> = (0..p).map(|i| ((step + 3 * i) % 7) as f64 / 7.).collect();
            let mut hist = c.product(&prev);
            for v in &mut hist {
                *v *= k;
            }
            let mut new = vb.clone();
            new.extend(full.expand_passive_endpoint(k, &vb, &hist[p..])?);
            let mut current = g.product(&new);
            axpy(&mut current, k, &c.product(&new));
            axpy(&mut current, -1., &hist);
            let s = model.eval_schur(k)?;
            let rhs = model.history_rhs(k, &prev[..p])?;
            let bound = model.step_modal_state(k, &vb, &prev[..p])?;
            let diff: Vec<_> = (0..p)
                .map(|j| dot(&s[j], &vb) - rhs[j] - current[j])
                .collect();
            assert!(norm(&diff) < 1e-6);
            assert!(norm(&diff) <= bound + 1e-13);
            let mut rhs = vec![0.; gi.dim()];
            for (&v, col) in vb.iter().zip(&gb.ib) {
                axpy(&mut rhs, -v, col);
            }
            let mut lift = model.interior.factor.solve(rhs)?;
            let mut reduced = vec![0.; model.q.len()];
            for (&v, u) in model.state.iter().zip(&model.rotation) {
                axpy(&mut reduced, v, u);
            }
            for (&v, q) in reduced.iter().zip(&model.q) {
                axpy(&mut lift, v, q);
            }
            axpy(&mut lift, -1., &new[p..]);
            voltage_energy += dot(&lift, &lift) / k;
            assert!(voltage_energy <= model.history_energy_bound());
            prev = new;
        }
        Ok(())
    }

    #[test]
    fn deterministic_workers_and_rejected_state_is_atomic() -> Result<()> {
        let p = 20;
        let (g, c) = grid(p);
        let (gi, gb) = Border::split(&g, p)?;
        let (ci, cb) = Border::split(&c, p)?;
        let run = |workers| -> Result<Vec<u64>> {
            let mut model =
                BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, 1e9..=1e11, 1e-6, 2, workers)?;
            let mut values = model.modes.lambda.clone();
            values.extend([
                model.relative,
                model.interior.alpha,
                model.ac.relative,
                model.ac.cw,
            ]);
            values.extend(model.endpoint_cw);
            for k in [1e9, 1e11, 2e10] {
                values.extend(model.eval_schur(k)?.into_iter().flatten());
                let audit = model.certify_port_admittance(k)?;
                values.extend(audit.residual_gram.into_iter().flatten());
                values.push(audit.relative);
                let vb = vec![0.4; p];
                values.extend(model.history_rhs(k, &vec![0.; p])?);
                values.push(model.step_modal_state(k, &vb, &vec![0.; p])?);
                values.extend(&model.state);
                values.push(model.history_energy_bound());
                let before = model.state.clone();
                let energy = model.history_energy_bound();
                assert!(model.step_modal_state(k, &vec![f64::NAN; p], &vb).is_err());
                assert!(model.step_modal_state(k, &[0.], &vb).is_err());
                assert!(model.step_modal_state(k * 1e5, &vb, &vb).is_err());
                assert_eq!(model.state, before);
                assert_eq!(energy, model.history_energy_bound());
            }
            Ok(values.into_iter().map(f64::to_bits).collect())
        };
        let serial = run(1)?;
        for workers in [4, 8, 20] {
            assert_eq!(serial, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn rank_deflation_and_capacitive_only_ports() -> Result<()> {
        let mut g = Matrix::new(4);
        let mut c = Matrix::new(4);
        g.add(2, 2, 1.);
        g.add(3, 3, 1.);
        edge(&mut c, 0, 2, 1e-13);
        edge(&mut c, 1, 2, 1e-13);
        c.add(2, 2, 1e-13);
        let (gi, gb) = Border::split(&g, 2)?;
        let (ci, cb) = Border::split(&c, 2)?;
        let m = build(&gi, &ci, &gb, &cb, 1)?;
        assert_eq!(m.q.len(), 1);
        let mut full = PassiveSchur::new(g, c, 2, 1)?;
        assert!(compare(&m.eval_schur(1e13)?, full.h_red(1e13)?) < 1e-13);
        Ok(())
    }

    #[test]
    fn floating_bad_stamps_and_unresolved_tolerance_decline() -> Result<()> {
        let mut g = Matrix::new(3);
        let mut c = Matrix::new(3);
        edge(&mut g, 0, 1, 1.);
        edge(&mut c, 1, 2, 1e-15);
        let (gi, gb) = Border::split(&g, 1)?;
        let (ci, cb) = Border::split(&c, 1)?;
        assert!(build(&gi, &ci, &gb, &cb, 1).is_err());
        let (g, c) = grid(5);
        let (gi, gb) = Border::split(&g, 5)?;
        let (mut ci, mut cb) = Border::split(&c, 5)?;
        assert!(BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, 1e9..=1e13, 1e-10, 1, 1).is_err());
        assert!(build(&gi, &ci, &gb, &cb, 0).is_err());
        let model = build(&gi, &ci, &gb, &cb, 1)?;
        assert!(model.eval_schur(-1.).is_err());
        assert!(model.eval_schur(f64::NAN).is_err());
        assert!(model.certify_port_admittance(1.1e13).is_err());
        ci.add(0, 1, 1e-15);
        assert!(build(&gi, &ci, &gb, &cb, 1).is_err());
        cb.bb[1][1] = f64::INFINITY;
        assert!(build(&gi, &gi, &gb, &cb, 1).is_err());
        Ok(())
    }

    #[test]
    fn collatz_wielandt_and_density_are_fail_closed() -> Result<()> {
        let mut g = Matrix::new(2);
        edge(&mut g, 0, 1, 1.);
        g.add(0, 0, 1.);
        let factor = Factor::new(&g)?;
        let alpha = factor.alpha_cw(&g)?;
        let lambda_min = (3. - 5_f64.sqrt()) / 2.;
        // The first inverse iterate gives w=[2,3], the second [5,8]
        // up to scaling. The unweighted minimum gives at most 1/3.
        assert!(alpha > 1. / 3. && alpha <= lambda_min);
        let mut bad = Matrix::new(2);
        bad.add(0, 0, 2.);
        bad.add(1, 1, 2.);
        bad.add(0, 1, 1.);
        bad.add(1, 0, 1.);
        assert!(Factor::new(&bad)?.alpha_cw(&bad).is_err());
        let mut floating = Matrix::new(2);
        edge(&mut floating, 0, 1, 1.);
        assert!(factor.alpha_cw(&floating).is_err());
        assert!(density_gate(10, 20, 3, 2, 12, 13));
        assert!(!density_gate(10, 19, 3, 2, 12, 13));
        assert!(!density_gate(10, 20, 3, 2, 12, 12));
        assert!(!density_gate(0, 20, usize::MAX, 1, 12, 13));
        assert!(!density_gate(0, 20, usize::MAX, 0, 12, 13));
        assert!(!density_gate(0, 20, 1, 1, usize::MAX, 1));
        Ok(())
    }

    #[test]
    fn static_ports_with_no_dynamic_panel() -> Result<()> {
        let mut g = Matrix::new(2);
        edge(&mut g, 0, 1, 1.);
        g.add(1, 1, 1.);
        let mut c = Matrix::new(2);
        c.add(0, 0, 1e-13);
        let (gi, gb) = Border::split(&g, 1)?;
        let (ci, cb) = Border::split(&c, 1)?;
        let mut m = build(&gi, &ci, &gb, &cb, 1)?;
        assert_eq!(m.blocks, 0);
        assert_eq!(m.eval_schur(1e13)?[0][0], 1.5);
        m.step_modal_state(1e13, &[1.], &[0.])?;
        assert_eq!(m.history_energy_bound(), 0.);
        Ok(())
    }

    #[test]
    fn imaginary_axis_against_complex_interior_and_explicit_residual() -> Result<()> {
        use crate::linear::complex_ldl::{ComplexLdlWorkspace, ComplexSymPlan};
        let ports = 5;
        let (g, c) = grid(ports);
        let (gi, gb) = Border::split(&g, ports)?;
        let (ci, cb) = Border::split(&c, ports)?;
        let n = gi.dim();
        let m = build(&gi, &ci, &gb, &cb, 4)?;
        let ptr: Vec<_> = (0..=n).map(|j| j * n).collect();
        let rows: Vec<_> = (0..n).cycle().take(n * n).collect();
        let plan = ComplexSymPlan::build_interior(n, &ptr, &rows).unwrap();
        let mut ws = ComplexLdlWorkspace::new(&plan);
        let one = Complex::new(1., 0.);
        let audit = BandCheck::new(&m.p, &m.modes, &m.bounds, 1e-6);
        for i in 0..=13 {
            let t = i as f64 / 13.;
            let s = Complex::new(0., t);
            let omega = t * m.interior.high;
            let stamp = |a, b| Complex::new(a, omega * b);
            let mut values = vec![];
            for j in 0..n {
                for k in 0..n {
                    values.push(stamp(gi.get(k, j), ci.get(k, j)));
                }
            }
            plan.factor_into(&values, &mut ws).unwrap();
            let (mut err, mut scale, mut residual) = (0., 0., 0.);
            for j in 0..ports {
                let mut sol: Vec<_> = (0..n).map(|k| stamp(gb.ib[j][k], cb.ib[j][k])).collect();
                plan.apply_into(&ws, &mut sol).unwrap();
                let mut z = vec![Complex::default(); m.q.len()];
                let mut schur: Vec<_> = (0..ports)
                    .map(|k| Complex::new(m.p.s0[j][k], t * m.p.ce[j][k]))
                    .collect();
                for ((u, &v), y) in m.rotation.iter().zip(&m.modes.lambda).zip(&m.modes.y) {
                    let gain = s * y[j] / (one + s * v);
                    for (dst, &x) in z.iter_mut().zip(u) {
                        *dst += gain * x;
                    }
                    for (dst, &x) in schur.iter_mut().zip(y) {
                        *dst -= s * gain * x;
                    }
                }
                let mut lift = vec![Complex::default(); n];
                for (col, w) in m.q.iter().zip(z) {
                    for (dst, &x) in lift.iter_mut().zip(col) {
                        *dst += w * x;
                    }
                }
                for k in 0..n {
                    let mut r = Complex::new(m.p.e[j][k], t * m.p.f[j][k]);
                    for l in 0..n {
                        r -= values[k * n + l] * lift[l];
                    }
                    residual += r.abs().powi(2);
                }
                for (k, &v) in schur.iter().enumerate() {
                    let mut exact = stamp(gb.bb[j][k], cb.bb[j][k]);
                    for (l, &x) in sol.iter().enumerate() {
                        exact -= stamp(gb.ib[k][l], cb.ib[k][l]) * x;
                    }
                    scale += exact.abs().powi(2);
                    err += (v - exact).abs().powi(2);
                }
            }
            let point = audit.interval(t, t, true, 0)?;
            assert!((err / scale).sqrt() <= point.relative);
            assert!((err / scale).sqrt() <= m.ac.relative);
            assert!(residual / m.interior.alpha <= point.cw + 1e-26);
            assert!(point.cw <= m.ac.cw + 1e-26);
        }
        let invalid = Band {
            k: 0. ..=1e13,
            f_knee: f64::NAN,
        };
        assert!(BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, invalid, 1e-6, 5, 4).is_err());
        Ok(())
    }

    /// Requires /tmp/gen_pex_bench.py. Run with --release -- --ignored --nocapture.
    #[test]
    #[ignore = "real PEX decks and timed exact reference solves"]
    fn pex_release_benchmark() -> Result<()> {
        const HIGH: f64 = 1e13;
        const WORKERS: usize = 20;
        const RUNS: usize = 512;
        const TOL: f64 = 1e-6;
        // The large preset is 84*70*6 mesh nodes plus 64 internal
        // signal nodes, less 32 MOS taps promoted into the border.
        for (preset, n, blocks) in [("medium", 13_856, 8), ("large", 35_312, 12)] {
            let (g, c, p) = pex(preset)?;
            assert_eq!((g.dim() - p, p), (n, 67));
            let (gi, gb) = Border::split(&g, p)?;
            let (ci, cb) = Border::split(&c, p)?;
            let mut coupled = gi.clone();
            for i in 0..n {
                for &(j, x) in ci.row(i) {
                    coupled.add(i, j, HIGH * x);
                }
            }
            let shifted = Factor::new(&coupled)?;
            let shifted_nnz = shifted.plan.factor_nnz();
            let shifted_ms = shifted.numeric.as_secs_f64() * 1e3;
            let shifted_total = shifted.total.as_secs_f64() * 1e3;
            drop(shifted);
            let start = Instant::now();
            // The generated clock has a 100 ps transition. Use the
            // 0.5 / rise-time knee, independent of the BE k range.
            let band = || Band {
                k: 1e9..=HIGH,
                f_knee: 0.5 / 100e-12,
            };
            let mut m =
                BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, band(), TOL, blocks, WORKERS)?;
            let build = start.elapsed().as_secs_f64();
            let factor = &m.interior.factor;
            let ms = |t: Duration| t.as_secs_f64() * 1000.;
            let t = &m.times;
            let before = if preset == "medium" { 976. } else { 5793. };
            let other = build * 1000.
                - ms(t.validate
                    + t.cw
                    + factor.total
                    + t.dc
                    + t.moments
                    + t.solve
                    + t.spmm
                    + t.orthogonalize
                    + t.project
                    + t.eigen
                    + t.bounds
                    + t.band);
            eprintln!("{preset} before={before:.3}ms after={:.3}ms validate={:.3}ms CW={:.3}ms G_symbolic_setup={:.3}ms G_numeric={:.3}ms X0={:.3}ms DC_moments={:.3}ms Lanczos_solve={:.3}ms C_SpMM={:.3}ms reorth_QR_deflation={:.3}ms projection={:.3}ms eig={:.3}ms bounds={:.3}ms band={:.3}ms other={other:.3}ms",
            build*1e3,ms(t.validate),ms(t.cw),ms(factor.total-factor.numeric),ms(factor.numeric),ms(t.dc),ms(t.moments),ms(t.solve),ms(t.spmm),ms(t.orthogonalize),ms(t.project),ms(t.eigen),ms(t.bounds),ms(t.band));
            eprintln!("{preset} alpha_CW={:.8e} f_knee={:e}Hz j_omega_intervals={} j_omega_relative={:.6e} j_omega_CW_absolute={:.6e} k_endpoints_CW_absolute={:?}",
            m.interior.alpha,band().f_knee,m.ac.intervals,m.ac.relative,m.ac.cw,m.endpoint_cw);
            let nnz = factor.plan.factor_nnz();
            eprintln!("{preset} n={n} p={p} workers={WORKERS} numeric LDL G={:.3}ms G+kC={shifted_ms:.3}ms k={HIGH:e} L strict={nnz}/{shifted_nnz} including diagonal={}/{}",
                factor.numeric.as_secs_f64()*1e3,n+nnz,n+shifted_nnz);
            eprintln!(
                "{preset} including setup G={:.3}ms G+kC={shifted_total:.3}ms",
                factor.total.as_secs_f64() * 1e3
            );
            eprintln!("{preset} build={build:.6}s blocks={} rank={} band_relative_bound={:.6e} omitted_moment={:.6e}",
                m.blocks,m.q.len(),m.relative,m.bounds.moment);
            assert!(nnz < shifted_nnz && m.relative <= TOL);
            let mut exact = PassiveSchur::new(g, c, p, WORKERS)?;
            let mut worst = (HIGH, 0.);
            let grid: Vec<f64> = (0..=16).map(|i| 10_f64.powf(9. + i as f64 / 4.)).collect();
            for &k in &grid {
                let s = m.eval_schur(k)?;
                let reference = exact.h_red(k)?;
                let rel = compare(&s, reference);
                assert!(
                    rel <= m.relative && rel < TOL,
                    "{preset} k={k:e} error={rel:e}"
                );
                if rel > worst.1 {
                    worst = (k, rel);
                }
            }
            assert_eq!(exact.stats().cache_misses, grid.len() as u64);
            let audit = m.certify_port_admittance(worst.0)?;
            assert!(audit.relative <= TOL && worst.1 <= audit.relative);
            check_bracket(&m.eval_schur(worst.0)?, exact.h_red(worst.0)?, &audit)?;
            eprintln!("{preset} exact PassiveSchur samples={} max_relative_frobenius={:.6e} at k={:e} point_bound={:.6e}",
                grid.len(),worst.1,worst.0,audit.relative);
            drop(exact);

            let start = Instant::now();
            for i in 0..RUNS {
                black_box(m.eval_schur(black_box(grid[i % grid.len()]))?);
            }
            let schur = start.elapsed().as_secs_f64() / RUNS as f64;
            let endpoints = [vec![0.; p], (0..p).map(|i| i as f64 / p as f64).collect()];
            let start = Instant::now();
            for i in 0..RUNS {
                let k = grid[i % grid.len()];
                let old = &endpoints[i % 2];
                black_box(m.history_rhs(k, old)?);
                let step = m.step_modal_state(k, &endpoints[(i + 1) % 2], old)?;
                black_box(step);
            }
            let history = start.elapsed().as_secs_f64() / RUNS as f64;
            // Scenario only. The supplied profile measures 852 distinct
            // builds on medium. No large step count or non-Schur time
            // was supplied, so reuse BOTH medium assumptions explicitly.
            let projected = (73.74 - 70.73) + build + 852. * (schur + history);
            eprintln!("{preset} mean over {RUNS}: Schur={:.3}us history_rhs_and_update={:.3}us pair={:.3}us projected_852_pairs_plus_3.01s={projected:.4}s",schur*1e6,history*1e6,(schur+history)*1e6);

            // Repeat from DC outside the timing window. Compare every
            // scalar directly, including the sign of a floating-point zero.
            let trajectory = |mut model: BlockLanczosModalRc<'_>| -> Result<Vec<u64>> {
                model.state.fill(0.);
                model.state_error = None;
                model.energy = 0.;
                let mut values = model.modes.lambda.clone();
                values.extend([
                    model.relative,
                    model.interior.alpha,
                    model.ac.relative,
                    model.ac.cw,
                ]);
                values.extend(model.endpoint_cw);
                for (i, &k) in grid.iter().enumerate() {
                    let old = &endpoints[i % 2];
                    values.extend(model.eval_schur(k)?.into_iter().flatten());
                    values.extend(model.history_rhs(k, old)?);
                    values.push(model.step_modal_state(k, &endpoints[(i + 1) % 2], old)?);
                    values.extend(&model.state);
                    values.push(model.history_energy_bound());
                }
                Ok(values.into_iter().map(f64::to_bits).collect())
            };
            let reference = trajectory(m)?;
            for workers in [1, 4, 8] {
                let candidate =
                    BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, band(), TOL, blocks, workers)?;
                assert!(
                    trajectory(candidate)? == reference,
                    "{preset} {workers}T diverged"
                );
                eprintln!(
                    "{preset} {workers}T == {WORKERS}T at 0 ULP ({} values)",
                    reference.len()
                );
            }
        }
        Ok(())
    }
}
