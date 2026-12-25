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
//! The block recurrence uses only the resistive factor. A single symmetric
//! eigensolve turns H into independent first-order states.

#![cfg_attr(not(test), allow(dead_code))]

use crate::linear::ldl_railless::{LdlWorkspace, Plan};
use crate::linear::{all_finite, parallel_indexed_jobs, parallel_jobs, Matrix};
use crate::{error, Result};
use std::ops::RangeInclusive;
use std::sync::Arc;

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

    // A positive supersolution proves that this Z-matrix is a nonsingular
    // M-matrix, even if a rounded last pivot on a floating island was positive.
    // G w >= 1/2 implies ||G^-1||_2 <= ||G^-1||_inf <= 2 max(w).
    fn inverse_bound(&self, g: &Matrix) -> Result<f64> {
        let w = self.solve(vec![1.; g.dim()])?;
        for (i, x) in g.product_rows(&w).enumerate() {
            let margin = (g.row(i).len() + 2) as f64 * f64::EPSILON * 2. * g.get(i, i) * w[i];
            if !(w[i] > 0. && x - margin >= 0.5) {
                return Err(error("floating or unresolved resistive component"));
            }
        }
        Ok(2. * w.into_iter().fold(0., f64::max))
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
    fn new(a: &Interior, gb: &Border, cb: &Border) -> Result<Self> {
        let p = gb.ib.len();
        let x = columns(p, a.workers, |j| a.factor.solve(gb.ib[j].clone()))?;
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
        let s0 = symmetric(p, |i, j| {
            gb.bb[i][j] - dot(&gb.ib[i], &x[j]) - dot(&x[i], &e[j])
        })?;
        let ce = symmetric(p, |i, j| {
            a.high * (cb.bb[i][j] - dot(&cb.ib[i], &x[j])) - dot(&x[i], &f[j])
        })?;
        // Include the operands *before* cancellation of the DC feedthrough.
        // The tall dot products have eight independent accumulators.
        let nx = frob(&x);
        let product_error = |m: &Matrix, b: &Border| {
            let width = (0..m.dim()).map(|i| m.row(i).len()).max().unwrap_or(0);
            f64::EPSILON
                * ((width + 5) as f64 * max_row(m) * nx * nx
                    + (m.dim().div_ceil(8) + 20) as f64 * (frob(&b.bb) + nx * frob(&b.ib)))
        };
        let rounding = product_error(a.g, gb)
            + a.high * product_error(a.c, cb)
            + (a.g.dim().div_ceil(8) + 20) as f64 * f64::EPSILON * nx * (frob(&e) + frob(&f));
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
    inv: f64,
    workers: usize,
}

impl Interior<'_> {
    fn t_product(&self, q: &[f64]) -> Vec<f64> {
        self.c.product_rows(q).map(|v| self.high * v).collect()
    }
}

struct Candidate {
    x: Vec<f64>,
    scale: f64,
    energy: f64,
}

#[derive(Default)]
struct Basis {
    q: Columns,
    gq: Columns,
    // Block boundaries, including the final rank.
    ends: Vec<usize>,
}

impl Basis {
    fn build(a: &Interior, f: &[Vec<f64>], max_blocks: usize) -> Result<Self> {
        let mut b = Self::default();
        let mut start = 0;
        for _ in 0..max_blocks {
            let end = b.q.len();
            let count = if end == 0 { f.len() } else { end - start };
            let mut candidates = Vec::with_capacity(count);
            candidates.resize_with(count, || Candidate {
                x: vec![],
                scale: 0.,
                energy: 0.,
            });
            parallel_indexed_jobs(candidates.iter_mut(), a.workers, |j, col| {
                let rhs = if end == 0 {
                    f[j].clone()
                } else {
                    a.t_product(&b.q[start + j])
                };
                let mut x = a.factor.solve(rhs)?;
                col.scale = dot(&x, &a.g.product(&x));
                // Full reorthogonalization prevents ghost copies of the large
                // time constants. Only different RHSs may run out of order.
                for _ in 0..2 {
                    for (q, gq) in b.q.iter().zip(&b.gq) {
                        let h = dot(gq, &x);
                        axpy(&mut x, -h, q);
                    }
                }
                col.energy = dot(&x, &a.g.product(&x));
                col.x = x;
                check(&[col.scale, col.energy])
            })?;
            // Pivoted MGS within this block. Test dependence relative to the
            // original column so a weak, independent port can survive.
            while !candidates.is_empty() && b.q.len() < a.g.dim() {
                let pivot = candidates
                    .iter()
                    .enumerate()
                    .max_by(|(_, x), (_, y)| x.energy.total_cmp(&y.energy))
                    .unwrap()
                    .0;
                let Candidate { mut x, scale, .. } = candidates.swap_remove(pivot);
                for (q, gq) in b.q[end..].iter().zip(&b.gq[end..]) {
                    let h = dot(gq, &x);
                    axpy(&mut x, -h, q);
                }
                let mut gx = a.g.product(&x);
                let energy = dot(&gx, &x);
                check(&[energy])?;
                if energy <= 1e-22 * scale {
                    continue;
                }
                let s = energy.sqrt().recip();
                for v in x.iter_mut().chain(&mut gx) {
                    *v *= s;
                }
                check(&x)?;
                check(&gx)?;
                parallel_jobs(candidates.iter_mut(), a.workers, |col| {
                    let h = dot(&gx, &col.x);
                    axpy(&mut col.x, -h, &x);
                    // Only the pivot order uses this downdate. Refresh G x
                    // from the original stamp before accepting the vector.
                    col.energy -= h * h;
                    Ok(())
                })?;
                b.q.push(x);
                b.gq.push(gx);
            }
            if b.q.len() == end {
                break;
            }
            b.ends.push(b.q.len());
            if b.q.len() == a.g.dim() {
                break;
            }
            start = end;
        }
        Ok(b)
    }

    fn tail(&self) -> usize {
        self.ends.iter().rev().nth(1).copied().unwrap_or(0)
    }

    // Only the two neighbouring blocks couple to a diagonal block. Account
    // for the discarded (finite precision) entries in the full residual.
    fn tridiagonal(&self, a: &Interior) -> Result<Columns> {
        let r = self.q.len();
        let mut h = columns(r, a.workers, |j| {
            let tq = a.t_product(&self.q[j]);
            let mut row = vec![0.; r];
            let block = self.ends.partition_point(|&end| end <= j);
            let start = if block < 2 { 0 } else { self.ends[block - 2] };
            for i in start..=j {
                row[i] = dot(&self.q[i], &tq);
            }
            Ok(row)
        })?;
        for i in 0..r {
            for j in 0..i {
                h[j][i] = h[i][j];
            }
        }
        Ok(h)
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
    for (i, v) in u.iter_mut().enumerate() {
        v[i] = 1.;
    }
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
                let (left, right) = u.split_at_mut(i + 1);
                for (x, y) in left[i].iter_mut().zip(&mut right[0]) {
                    (*x, *y) = (c * *x - s * *y, s * *x + c * *y);
                }
            }
            d[l] -= shift;
            e[l] = g;
            e[m] = 0.;
        }
    }
    check(&d)?;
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
    fn new(h: &Columns, b: &Basis, f: &[Vec<f64>], workers: usize) -> Result<(Self, Columns)> {
        let (lambda, u) = diagonalize(h.clone(), workers)?;
        let first = b.ends.first().copied().unwrap_or_default();
        let y0 = columns(first, workers, |j| {
            Ok(f.iter().map(|x| dot(x, &b.q[j])).collect())
        })?;
        let y = columns(u.len(), workers, |j| {
            let mut row = vec![0.; f.len()];
            for (&w, y) in u[j].iter().zip(&y0) {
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

// Norms used by both the band certificate and the history recurrence.
// Interior loads are measured in the G^-1 norm, voltages in the G norm.
// Write L = Q U, U the orthogonal Ritz rotation, and define
// E = G_ib - G X, D = F - G L Y, W = T L - G L Lambda.
// For Z(t) = t (I + t Lambda)^-1 Y the full residual is exactly
// R = E + t (D - W Z). W is supported on the final block in exact
// arithmetic. Keep the leakage from *all* earlier blocks as well.
struct Bounds {
    e: f64,
    d: f64,
    w: f64,
    last: DualGram,
    // Operator norms of L' E, L' D and L' W, respectively.
    le: f64,
    ld: f64,
    lw: f64,
    // Mismatch between the projected and the stored modal port loads.
    coupling: f64,
    // Omitted second moment and a bound on ||G^-1/2 T G^-1/2||.
    moment: f64,
    spectral: f64,
    feed: f64,
    capacitive: bool,
    arithmetic: f64,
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
        let x = columns(b.len(), a.workers, |j| a.factor.solve(b[j].clone()))?;
        let mut defect = 0.;
        for (r, x) in b.iter().zip(&x) {
            defect += solve_defect(a.g, r, x);
        }
        let gram = symmetric(b.len(), |i, j| dot(&b[i], &x[j]))?;
        let slack = 2. * frob(&x) * (defect.sqrt() + a.g.dim() as f64 * f64::EPSILON * frob(b))
            + a.inv * defect;
        check(&[slack])?;
        Ok(Self { gram, slack })
    }

    fn norm(&self) -> f64 {
        (frob(&self.gram) + self.slack).sqrt()
    }

    fn weighted(&self, x: &Columns) -> f64 {
        let mut energy = 0.;
        for (i, row) in self.gram.iter().enumerate() {
            let mut y = vec![0.; x[i].len()];
            for (&w, col) in row.iter().zip(x) {
                axpy(&mut y, w, col);
            }
            energy += dot(&x[i], &y);
        }
        let eps = self.slack + (x.len() + 1) as f64 * 8. * f64::EPSILON * frob(&self.gram);
        (energy.abs() + eps * frob(x).powi(2)).sqrt()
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

fn dual(a: &Interior, b: &[f64]) -> Result<f64> {
    let x = a.factor.solve(b.to_vec())?;
    let defect = solve_defect(a.g, b, &x);
    let nx = norm(&x);
    let value = dot(&x, b)
        + nx * (defect.sqrt() + b.len() as f64 * f64::EPSILON * norm(b))
        + a.inv * defect;
    check(&[value.sqrt()])?;
    Ok(value)
}

fn dual_frob(a: &Interior, b: &[Vec<f64>]) -> Result<f64> {
    let mut energies = vec![0.; b.len()];
    parallel_indexed_jobs(energies.iter_mut(), a.workers, |j, v| {
        *v = dual(a, &b[j])?;
        Ok(())
    })?;
    Ok(energies.iter().sum::<f64>().sqrt())
}

impl Bounds {
    fn new(
        a: &Interior,
        p: &Projection,
        b: &Basis,
        h: &Columns,
        u: &Columns,
        m: &Modes,
    ) -> Result<Self> {
        let (r, ports) = (u.len(), p.s0.len());
        let tail = b.tail();
        // Measure the metric and rotation defects instead of assuming
        // either orthogonalization or the dense eigensolve was exact.
        let mut defects = vec![[0.; 3]; r];
        parallel_indexed_jobs(defects.iter_mut(), a.workers, |i, out| {
            for j in 0..=i {
                let one = f64::from(i == j);
                out[0] += 2. * (dot(&b.q[i], &b.gq[j]) - one).powi(2);
                out[1] += 2. * (dot(&u[i], &u[j]) - one).powi(2);
            }
            for (j, row) in h.iter().enumerate() {
                out[2] += (dot(row, &u[i]) - m.lambda[i] * u[i][j]).powi(2);
            }
            check(out)
        })?;
        let defect = |j: usize| defects.iter().map(|x| x[j]).sum::<f64>().sqrt();
        let (metric, rotation, eigen) = (defect(0), defect(1), defect(2));
        if metric > 1e-7 || rotation > 1e-8 {
            return Err(error("lost block Lanczos orthogonality"));
        }
        // ||Q||_G, ||U||, ||L||_G are all below 1.001.
        let d = columns(ports, a.workers, |j| {
            let mut v = p.f[j].clone();
            for (i, gq) in b.gq.iter().enumerate() {
                let y: f64 = u.iter().zip(&m.y).map(|(col, y)| col[i] * y[j]).sum();
                axpy(&mut v, -y, gq);
            }
            Ok(v)
        })?;
        let e = dual_frob(a, &p.e)?;
        let d = dual_frob(a, &d)?;
        // W = (TQ - GQ H) U + GQ (H U - U Lambda). Only the
        // terminal block can have a substantial non-Galerkin remainder.
        let mut defects = vec![0.; r];
        let mut terminal = vec![vec![]; r];
        parallel_indexed_jobs(
            defects.iter_mut().zip(&mut terminal),
            a.workers,
            |i, (out, col)| {
                let mut v = a.t_product(&b.q[i]);
                for (gq, &x) in b.gq.iter().zip(&h[i]) {
                    if x != 0. {
                        axpy(&mut v, -x, gq);
                    }
                }
                if i >= tail {
                    *out = b.q.iter().map(|q| dot(q, &v).powi(2)).sum();
                    *col = v;
                } else {
                    *out = dual(a, &v)?;
                }
                Ok(())
            },
        )?;
        let early = defects[..tail].iter().sum::<f64>().sqrt();
        let last = DualGram::new(a, &terminal.split_off(tail))?;
        let leak = defects[tail..].iter().sum::<f64>().sqrt();
        let w = 1.001 * (early + eigen);
        let coupling = 1.001 * d + (metric + rotation + metric * rotation) * frob(&m.y);
        // F' G^-1 F - Y'Y = D' G^-1 D + D' L Y + Y' L' D
        //                    + Y' (L' G L - I) Y.
        let fy = frob(&m.y);
        let moment = d * d + 2.002 * d * fy + (metric + rotation + metric * rotation) * fy * fy;
        let spectral = a.inv * (max_row(a.c) * a.high);
        let arithmetic = p.rounding
            + (a.g.dim() + 8 * r + 32) as f64
                * f64::EPSILON
                * (frob(&p.s0) + frob(&p.ce) + fy * fy);
        check(&[
            e,
            d,
            w,
            last.norm(),
            leak,
            coupling,
            moment,
            spectral,
            arithmetic,
        ])?;
        Ok(Self {
            e,
            d,
            w,
            last,
            le: 1.001 * e,
            ld: 1.001 * d,
            lw: 1.002 * (w + leak),
            coupling,
            moment,
            spectral,
            feed: d + 1.001 * fy,
            capacitive: p.capacitive,
            arithmetic,
        })
    }

    fn rounding(&self, t: f64) -> f64 {
        if self.capacitive {
            t * self.arithmetic
        } else {
            self.arithmetic
        }
    }

    // For the trial lift X+LZ the energy excess is R' A^-1 R. The
    // remaining terms bound the difference of this trial energy and
    // the computed Schur matrix (imperfect Galerkin orthogonality).
    fn error(&self, t: f64, z: f64, tail: f64) -> f64 {
        let residual = self.e + t * (self.d + self.w * z + tail);
        let leakage = z * (2. * self.le + t * (self.coupling + self.ld + self.lw * z));
        residual * residual + leakage + self.rounding(t)
    }
}

impl Modes {
    // Enclose the terminal residual in the dual G norm. Expand each scalar
    // t/(1+t lambda) about the midpoint, projecting BEFORE taking norms
    // to retain the cancellations between modes. The remaining geometric
    // series has ratio <= 1/3 on dyadic intervals away from zero.
    fn enclose(&self, lo: f64, hi: f64, last: &DualGram) -> (f64, f64) {
        let a = 0.5 * (lo + hi);
        let d = 0.5 * (hi - lo);
        let mut z2 = 0.;
        let mut coeff = Vec::new();
        let mut ratio = Vec::new();
        let mut slope = Vec::new();
        for (&v, y) in self.lambda.iter().zip(&self.y) {
            let den = 1. + a * v;
            z2 += (hi / (1. + hi * v)).powi(2) * dot(y, y);
            coeff.push(a / den);
            slope.push(d / den / den);
            ratio.push(-d * v / den);
        }
        let mut block = vec![
            vec![0.; self.y.first().map_or(0, Vec::len)];
            self.last.first().map_or(0, Vec::len)
        ];
        let mut tail = 0.;
        for order in 0..=8 {
            for row in &mut block {
                row.fill(0.);
            }
            for ((q, y), &weight) in self.last.iter().zip(&self.y).zip(&coeff) {
                for (row, &x) in block.iter_mut().zip(q) {
                    axpy(row, x * weight, y);
                }
            }
            tail += last.weighted(&block);
            if order == 0 {
                coeff.copy_from_slice(&slope);
            } else {
                for (w, rho) in coeff.iter_mut().zip(&ratio) {
                    *w *= rho;
                }
            }
        }
        let remainder = self
            .y
            .iter()
            .zip(coeff)
            .zip(ratio)
            .map(|((y, c), rho)| (c / (1. - rho.abs())).powi(2) * dot(y, y))
            .sum::<f64>()
            .sqrt();
        (z2.sqrt(), tail + 1.001 * last.norm() * remainder)
    }

    // S_hat is monotone: its derivative is C_inf plus a sum of PSD
    // rank-one terms. A single diagonal at lo thus suffices to lower
    // bound its norm throughout this interval.
    fn diagonal_scale(&self, t: f64, s0: &Columns, ce: &Columns) -> f64 {
        let mut diag: Vec<_> = (0..s0.len()).map(|i| s0[i][i] + t * ce[i][i]).collect();
        for (&v, y) in self.lambda.iter().zip(&self.y) {
            let gain = t * t / (1. + t * v);
            for (x, y) in diag.iter_mut().zip(y) {
                *x -= gain * y * y;
            }
        }
        diag.into_iter().fold(0., f64::max)
    }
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
        k_range: RangeInclusive<f64>,
        tol: f64,
        max_blocks: usize,
        workers: usize,
    ) -> Result<Self> {
        let (low, high) = (*k_range.start(), *k_range.end());
        let ports = g_ib.ib.len();
        if !(low >= 0.
            && low <= high
            && high > 0.
            && high.is_finite()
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
        g_ib.validate(g_ii, ports)?;
        c_ib.validate(c_ii, ports)?;
        let factor = Factor::new(g_ii)?;
        let interior = Interior {
            g: g_ii,
            c: c_ii,
            high,
            inv: factor.inverse_bound(g_ii)?,
            factor,
            workers,
        };
        let p = Projection::new(&interior, g_ib, c_ib)?;
        let b = Basis::build(&interior, &p.f, max_blocks)?;
        let h = b.tridiagonal(&interior)?;
        let (modes, rotation) = Modes::new(&h, &b, &p.f, workers)?;
        let mut cinf = p.ce.clone();
        for (&lambda, y) in modes.lambda.iter().zip(&modes.y) {
            if lambda <= 0. {
                return Err(error("unresolved Lanczos time constant"));
            }
            for (row, &v) in cinf.iter_mut().zip(y) {
                axpy(row, -v / lambda, y);
            }
        }
        psd(p.s0.clone())?;
        psd(cinf)?;
        let bounds = Bounds::new(&interior, &p, &b, &h, &rotation, &modes)?;
        let mut worst = 0_f64;
        let mut hi = 1.;
        loop {
            let lo = if hi * bounds.spectral <= 0.5 {
                low / high
            } else if hi > 0.75 {
                (hi - 0.125).max(low / high)
            } else {
                (0.5 * hi).max(low / high)
            };
            let (z, tail) = modes.enclose(lo, hi, &bounds.last);
            // If all inputs are capacitive then S(0)=0 exactly. Divide
            // by t: S_hat(t)/t decreases and error(t)/t is bounded at hi.
            let at = if bounds.capacitive { hi } else { lo };
            let scale = modes.diagonal_scale(at, &p.s0, &p.ce);
            let err = bounds.error(hi, z, tail);
            let theta = relative(err, scale)?;
            // Also gate the omitted history mass at its largest weight.
            let mass = hi * hi * bounds.moment;
            check(&[theta, mass])?;
            if theta > tol || mass > tol * (scale - err) {
                return Err(error(format!("block Lanczos certificate failed at [{lo:e},{hi:e}]: relative {theta:e}, tail {mass:e}")));
            }
            worst = worst.max(theta);
            if lo <= low / high {
                break;
            }
            hi = lo;
        }
        Ok(Self {
            state: vec![0.; b.q.len()],
            state_error: None,
            blocks: b.ends.len(),
            relative: worst,
            interior,
            q: b.q,
            rotation,
            p,
            modes,
            bounds,
            band: k_range,
        })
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
        let scale = (0..ports).map(|i| s[i][i]).fold(0., f64::max);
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
        for (j, (&lambda, y)) in self.modes.lambda.iter().zip(&self.modes.y).enumerate() {
            let gain = t / (1. + t * lambda);
            let old = self.state[j];
            let u = gain * (lambda * old - dot(y, &dv));
            next.push(u);
            axpy(&mut last, u - old, &self.modes.last[j]);
            change += (u - old).powi(2);
        }
        check(&next)?;
        // In G-whitened variables the omitted state obeys
        // (I+tB) e_new = t B e_old - E v_new - t(D dv + W du).
        // The homogeneous gain is bounded by rho for *any* step sequence.
        let b = &self.bounds;
        let rho = t * b.spectral / (1. + t * b.spectral);
        let load = b.e * norm(v_b_new)
            + t * (b.d * norm(&dv) + b.w * change.sqrt() + b.last.norm() * norm(&last));
        let prior = self.state_error.unwrap_or_else(|| b.e * norm(v_b_hist));
        let state_error = rho * prior + load;
        let current_error = b.e * state_error
            + b.le * norm(&next)
            + t * (b.coupling * change.sqrt() + b.feed * (prior + load))
            + b.rounding(t) * (norm(v_b_new) + norm(v_b_hist));
        check(&[state_error, current_error])?;
        self.state = next;
        self.state_error = Some(state_error);
        Ok(current_error)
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
        assert_eq!(model.blocks, 5);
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
            values.push(model.relative);
            for k in [1e9, 1e11, 2e10] {
                values.extend(model.eval_schur(k)?.into_iter().flatten());
                let audit = model.certify_port_admittance(k)?;
                values.extend(audit.residual_gram.into_iter().flatten());
                values.push(audit.relative);
                let vb = vec![0.4; p];
                values.extend(model.history_rhs(k, &vec![0.; p])?);
                values.push(model.step_modal_state(k, &vb, &vec![0.; p])?);
                values.extend(&model.state);
                let before = model.state.clone();
                assert!(model.step_modal_state(k, &vec![f64::NAN; p], &vb).is_err());
                assert!(model.step_modal_state(k, &[0.], &vb).is_err());
                assert!(model.step_modal_state(k * 1e5, &vb, &vb).is_err());
                assert_eq!(model.state, before);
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
            let mut m =
                BlockLanczosModalRc::build(&gi, &ci, &gb, &cb, 1e9..=HIGH, TOL, blocks, WORKERS)?;
            let build = start.elapsed().as_secs_f64();
            let factor = &m.interior.factor;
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
                assert!(rel < TOL, "{preset} k={k:e} error={rel:e}");
                if rel > worst.1 {
                    worst = (k, rel);
                }
            }
            assert_eq!(exact.stats().cache_misses, grid.len() as u64);
            let audit = m.certify_port_admittance(worst.0)?;
            assert!(audit.relative <= TOL);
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
                let mut values = model.modes.lambda.clone();
                values.push(model.relative);
                for (i, &k) in grid.iter().enumerate() {
                    let old = &endpoints[i % 2];
                    values.extend(model.eval_schur(k)?.into_iter().flatten());
                    values.extend(model.history_rhs(k, old)?);
                    values.push(model.step_modal_state(k, &endpoints[(i + 1) % 2], old)?);
                    values.extend(&model.state);
                }
                Ok(values.into_iter().map(f64::to_bits).collect())
            };
            let reference = trajectory(m)?;
            for workers in [1, 4, 8] {
                let candidate = BlockLanczosModalRc::build(
                    &gi,
                    &ci,
                    &gb,
                    &cb,
                    1e9..=HIGH,
                    TOL,
                    blocks,
                    workers,
                )?;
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
