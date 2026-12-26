//! Smoothed aggregation for a transient, passive power grid.
//!
//! Use the original [Edge] list in extraction order. Rows 0..n are free,
//! node n is the zero reference (e.g. ideal VDD in IR-drop coordinates).
//! Multiple bumps can connect to it through separate pad resistances.
//! Currents are signed from the first endpoint to the second.
//!
//! Build once, then [SaAmg::update_alpha] and [SaAmg::solve] each implicit
//! stage. All interpolation weights belong to the reference stage. Only
//! numeric values, smoother scales and the bottom factor change with h.
//! For a nodal RC [crate::Circuit], use [crate::Circuit::emir_amg] and
//! [crate::Circuit::emir_injection] to keep circuit and wire-trace indexing.

pub use crate::linear::amg_pcg::AmgError;
use crate::linear::amg_pcg::{certified_graph, dot, norms, positive, Cholesky, MAX_WORKERS};
use crate::linear::{all_finite, parallel_chunks, residual_row, Matrix};
use crate::passive::RcStamp;
use crate::sparse_lu::CscPattern;
use crate::ticer::{Branch, Edge};
use std::borrow::Cow;
use AmgError::*;

pub type Result<T> = std::result::Result<T, AmgError>;
const DIRECT: usize = 256;
const THETA: f64 = 0.05;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub tol_r: f64,
    pub tol_i: f64,
    pub max_iters: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tol_r: 1e-10,
            tol_i: 1e-6,
            max_iters: 64,
        }
    }
}

#[derive(Debug)]
pub struct Solution {
    pub voltage: Vec<f64>,
    pub currents: Vec<f64>,
    pub iterations: usize,
    /// Recomputed ||b - A v||₂ / ||b||₂.
    pub relative_residual: f64,
    /// Worst node imbalance divided by the sum of absolute incident
    /// currents, including the external injection. Zero flux requires exact KCL.
    pub relative_kcl: f64,
}

fn drop_at(x: &[f64], i: u32, j: u32) -> f64 {
    let v = |k: u32| x.get(k as usize).copied().unwrap_or(0.);
    v(i) - v(j)
}

/// Recover each original segment, including distinct parallel wires. The
/// reference is implicit at index `voltage.len()` and has zero derivative.
pub fn wire_currents(edges: &[Edge], voltage: &[f64], derivative: &[f64]) -> Result<Vec<f64>> {
    if derivative.len() != voltage.len() {
        return Err(InvalidInput);
    }
    if !all_finite(voltage) || !all_finite(derivative) {
        return Err(NonFinite);
    }
    edges
        .iter()
        .map(|&(i, j, b)| {
            b.validate(i, j, voltage.len() + 1)
                .map_err(|_| InvalidInput)?;
            let current = b.g * drop_at(voltage, i, j) + b.c * drop_at(derivative, i, j);
            current.is_finite().then_some(current).ok_or(NonFinite)
        })
        .collect()
}

// The two projected operators share the packed, sorted union pattern of a.
// In particular an entry zero at the reference stage must not be dropped.
struct Operator {
    a: Matrix,
    gc: Vec<Branch>,
    inv: Vec<f64>,
    bound: f64,
}

impl Operator {
    fn new(a: Matrix, gc: Vec<Branch>, alpha: f64) -> Result<Self> {
        let mut op = Self {
            inv: vec![0.; a.dim()],
            a,
            gc,
            bound: 0.,
        };
        op.refresh(alpha)?;
        Ok(op)
    }

    fn refresh(&mut self, alpha: f64) -> Result<()> {
        for ((_, v), b) in self.a.entries_mut().iter_mut().zip(&self.gc) {
            *v = b.g + alpha * b.c;
            if !v.is_finite() {
                return Err(NonFinite);
            }
        }
        // Gershgorin on D^-1 A, valid even when projected C introduces
        // positive off-diagonals away from the reference timestep.
        self.bound = 0.;
        for (i, inv) in self.inv.iter_mut().enumerate() {
            *inv = positive(positive(self.a.get(i, i))?.recip())?;
            let sum = self.a.row(i).iter().map(|e| e.1.abs()).sum::<f64>();
            self.bound = self.bound.max(positive(sum * *inv)?);
        }
        Ok(())
    }

    // Only whole rows move between workers. Reduction trees for inner
    // products are the same fixed trees used by the DC solver.
    fn apply(
        &self,
        x: &[f64],
        out: &mut [f64],
        workers: usize,
        f: impl Fn(usize, f64) -> f64 + Sync,
    ) -> Result<()> {
        parallel_chunks(out, 1024, workers, |start, part| {
            for (j, dst) in part.iter_mut().enumerate() {
                let i = start + j;
                *dst = f(i, self.a.boundary_product(i, x));
            }
        })
        .map_err(|_| Worker)
    }
}

// Two rounds of greedy pairwise matching on the strength graph. The second
// round uses the strongest edge between pairs. Sorted (row, column) order
// breaks ties, including when several neighbors have identical weights.
fn aggregate(a: &Matrix) -> (Vec<usize>, usize) {
    let n = a.dim();
    let d: Vec<_> = (0..n).map(|i| a.get(i, i).sqrt()).collect();
    let mut group: Vec<_> = (0..n).collect();
    let mut count = n;
    for _ in 0..2 {
        // The second round has at most two rows per aggregate.
        let mut members = vec![[n; 2]; count];
        for (i, &g) in group.iter().enumerate() {
            let slot = usize::from(members[g][0] != n);
            members[g][slot] = i;
        }
        let mut next = vec![usize::MAX; count];
        count = 0;
        for (g, rows) in members.iter().enumerate() {
            if next[g] != usize::MAX {
                continue;
            }
            next[g] = count;
            let mut best = 0.;
            let mut partner = g;
            for &i in rows {
                if i == n {
                    break;
                }
                for &(j, v) in a.row(i) {
                    let strength = v.abs() / (d[i] * d[j]);
                    if next[group[j]] == usize::MAX && strength >= THETA && strength > best {
                        partner = group[j];
                        best = strength;
                    }
                }
            }
            next[partner] = count;
            count += 1;
        }
        for g in &mut group {
            *g = next[*g];
        }
    }
    // Shunt-dominated or independent rows may have no strong edges at
    // all. Pair remaining aggregates in index order to guarantee progress.
    if count > 3 * n / 4 {
        for g in &mut group {
            *g /= 2;
        }
        count = count.div_ceil(2);
    }
    (group, count)
}

fn interpolation(op: &Operator, group: &[usize], smooth: bool) -> Option<Matrix> {
    let mut p = Matrix::new(group.len());
    // P0 reproduces the constant exactly. omega * rho(D^-1 A) < 1
    // keeps the smoothing map injective and contracts A-energy. For a
    // diagonally dominant M-matrix, omega <= 1/3 also preserves the signs
    // of the off-diagonals in (I - omega A D^-1) A (I - omega D^-1 A).
    let omega = (0.8 / op.bound).min(1. / 3.);
    for (i, &g) in group.iter().enumerate() {
        p.add(i, g, 1.);
        if smooth {
            for &(j, v) in op.a.row(i) {
                p.add(i, group[j], -omega * op.inv[i] * v);
                if p.row(i).len() > 16 {
                    return None;
                }
            }
            if p.row(i).iter().any(|e| !e.1.is_finite() || e.1 < 0.) {
                return None;
            }
        }
    }
    if p.nnz() > 6 * group.len() {
        return None;
    }
    p.freeze();
    Some(p)
}

// Accumulate one upper row of P' (G,C) P at a time in a sparse accumulator.
// Mirror once, so both triangles are identical down to the last bit.
fn galerkin(op: &Operator, p: &Matrix, n: usize, budget: usize) -> Option<(Matrix, Vec<Branch>)> {
    let mut columns = vec![Vec::new(); n];
    for i in 0..p.dim() {
        for &(j, v) in p.row(i) {
            columns[j].push((i, v));
        }
    }
    let mut rows = vec![Vec::new(); n];
    let mut sums = vec![Branch::default(); n];
    let mut mark = vec![usize::MAX; n];
    let mut touched = Vec::new();
    let mut nnz = 0;
    for (u, column) in columns.iter().enumerate() {
        for &(i, left) in column {
            for k in op.a.row_slots(i) {
                let b = op.gc[k];
                for &(v, right) in p.row(op.a.column_at(k)) {
                    if v < u {
                        continue;
                    }
                    if mark[v] != u {
                        nnz += if u == v { 1 } else { 2 };
                        if nnz > budget {
                            return None;
                        }
                        mark[v] = u;
                        sums[v] = Branch::default();
                        touched.push(v);
                    }
                    sums[v].g += left * b.g * right;
                    sums[v].c += left * b.c * right;
                }
            }
        }
        touched.sort_unstable();
        for v in touched.drain(..) {
            rows[u].push((v, sums[v]));
            if u != v {
                rows[v].push((u, sums[v]));
            }
        }
    }
    let mut col_ptr = vec![0];
    let mut row_idx = Vec::with_capacity(nnz);
    let mut gc = Vec::with_capacity(nnz);
    for row in rows {
        row_idx.extend(row.iter().map(|e| e.0));
        gc.extend(row.iter().map(|e| e.1));
        col_ptr.push(gc.len());
    }
    let pattern = CscPattern {
        n,
        col_ptr,
        row_idx,
    };
    Some((
        Matrix::from_transposed_csc(pattern, vec![0.; nnz], true),
        gc,
    ))
}

fn coarsen(op: &Operator, alpha: f64) -> Result<(Matrix, Operator)> {
    let (group, n) = aggregate(&op.a);
    // Bound smoothed fill both relative to the fine operator and per
    // coarse row on average. Never truncate a Galerkin stencil to fit.
    let smoothed = || {
        let p = interpolation(op, &group, true)?;
        let budget = (2 * op.a.nnz()).min(48 * n);
        let (a, gc) = galerkin(op, &p, n, budget)?;
        let coarse = Operator::new(a, gc, alpha).ok()?;
        let nonpositive = (0..n).all(|i| coarse.a.row(i).iter().all(|&(j, v)| i == j || v <= 0.));
        nonpositive.then_some((p, coarse))
    };
    if let Some(pair) = smoothed() {
        return Ok(pair);
    }
    let p = interpolation(op, &group, false).ok_or(InvalidInput)?;
    let (a, gc) = galerkin(op, &p, n, op.a.nnz()).ok_or(InvalidInput)?;
    Ok((p, Operator::new(a, gc, alpha)?))
}

struct Level {
    op: Operator,
    p: Matrix,
    tmp: Vec<f64>,
    rhs: Vec<f64>,
    correction: Vec<f64>,
}

// Three Richardson steps at the roots of the shifted Chebyshev polynomial
// on [0.1 rho, rho]. Its residual polynomial has |p(t)| < 1 on (0, rho].
// Reversing the steps after the coarse correction gives the adjoint sweep,
// so the cycle is SPD even when the coarse solve is itself a V-cycle.
fn cycle(
    levels: &mut [Level],
    last: &Cholesky,
    b: &[f64],
    x: &mut [f64],
    workers: usize,
) -> Result<()> {
    let Some((level, rest)) = levels.split_first_mut() else {
        last.solve(b, x);
        return Ok(());
    };
    let Level {
        op,
        p,
        tmp,
        rhs,
        correction,
    } = level;
    let offset = 0.225 * 3_f64.sqrt();
    let [hi, lo, mid] = [0.55 + offset, 0.55 - offset, 0.55].map(|root| (op.bound * root).recip());
    let sweep = |src: &[f64], dst: &mut [f64], w: f64| {
        op.apply(src, dst, workers, |i, ax| {
            src[i] + w * op.inv[i] * (b[i] - ax)
        })
    };
    for ((xi, bi), inv) in x.iter_mut().zip(b).zip(&op.inv) {
        *xi = hi * inv * bi;
    }
    sweep(x, tmp, lo)?;
    sweep(tmp, x, mid)?;
    op.apply(x, tmp, workers, |i, ax| b[i] - ax)?;
    rhs.fill(0.);
    for (i, &r) in tmp.iter().enumerate() {
        for &(j, v) in p.row(i) {
            rhs[j] += v * r;
        }
    }
    cycle(rest, last, rhs, correction, workers)?;
    for (i, t) in tmp.iter_mut().enumerate() {
        *t = x[i] + p.boundary_product(i, correction);
    }
    sweep(tmp, x, mid)?;
    sweep(x, tmp, lo)?;
    sweep(tmp, x, hi)
}

/// A fixed hierarchy with the original, unreduced extraction.
pub struct SaAmg<'a> {
    edges: Cow<'a, [Edge]>,
    pads: Vec<Branch>,
    workers: usize,
    levels: Vec<Level>,
    bottom: Operator,
    factor: Cholesky,
    alpha: Option<f64>,
}

fn check_grid(a: &Matrix, pads: &[Branch], alpha: f64) -> Result<()> {
    let grounded: Vec<_> = pads.iter().map(|b| b.g + alpha * b.c > 0.).collect();
    certified_graph(a, Some(&grounded)).map(drop)
}

impl<'a> SaAmg<'a> {
    /// Compile n free rows and a common reference at n. The reference
    /// stage must ground every connected component through a positive
    /// conductance or active capacitance. Worker budgets are 1 through 20.
    pub fn build(
        n: usize,
        edges: impl Into<Cow<'a, [Edge]>>,
        alpha: f64,
        workers: usize,
    ) -> Result<Self> {
        if n == 0
            || n >= u32::MAX as usize
            || !(1..=MAX_WORKERS).contains(&workers)
            || !alpha.is_finite()
            || alpha < 0.
        {
            return Err(InvalidInput);
        }
        let edges = edges.into();
        let (m, terms) = RcStamp::new(n + 1, &edges, &[n as u32])
            .map_err(|_| InvalidInput)?
            .into_parts();
        // Eliminate the known reference column, retaining its contribution
        // to the diagonal. The remaining matrix is symmetric.
        let mut pads = vec![Branch::default(); n];
        let mut gc = Vec::with_capacity(m.nnz());
        for (i, pad) in pads.iter_mut().enumerate() {
            for k in m.row_slots(i) {
                if m.column_at(k) == n {
                    *pad = Branch {
                        g: -terms[k].g,
                        c: -terms[k].c,
                    };
                } else {
                    gc.push(terms[k]);
                }
            }
        }
        let a = Matrix::frozen_pattern(n, |i| {
            let row = m.row(i);
            &row[..row.len() - usize::from(row.last().is_some_and(|e| e.0 == n))]
        });
        drop((m, terms));
        let mut op = Operator::new(a, gc, alpha)?;
        check_grid(&op.a, &pads, alpha)?;
        let mut levels = Vec::new();
        while op.a.dim() > DIRECT {
            let (p, coarse) = coarsen(&op, alpha)?;
            levels.push(Level {
                tmp: vec![0.; op.a.dim()],
                rhs: vec![0.; coarse.a.dim()],
                correction: vec![0.; coarse.a.dim()],
                op,
                p,
            });
            op = coarse;
        }
        let factor = Cholesky::factor(&op.a)?;
        Ok(Self {
            edges,
            pads,
            workers,
            levels,
            bottom: op,
            factor,
            alpha: Some(alpha),
        })
    }

    /// Operators in order from the original grid to the dense solve.
    pub fn operators(&self) -> impl Iterator<Item = &Matrix> {
        self.levels.iter().map(|l| &l.op.a).chain([&self.bottom.a])
    }

    /// Fine rows of P at this level. Column indices address the next operator.
    pub fn prolongator(&self, level: usize) -> Option<&Matrix> {
        self.levels.get(level).map(|l| &l.p)
    }

    fn fine(&self) -> &Operator {
        self.levels.first().map_or(&self.bottom, |l| &l.op)
    }

    /// O(sum nnz) numeric refresh plus the bottom Cholesky. A failed
    /// refresh disables solves until a subsequent successful refresh.
    pub fn update_alpha(&mut self, alpha: f64) -> Result<()> {
        if self.alpha == Some(alpha) {
            return Ok(());
        }
        self.alpha = None;
        if !alpha.is_finite() || alpha < 0. {
            return Err(InvalidInput);
        }
        for level in &mut self.levels {
            level.op.refresh(alpha)?;
        }
        self.bottom.refresh(alpha)?;
        check_grid(&self.fine().a, &self.pads, alpha)?;
        self.factor = Cholesky::factor(&self.bottom.a)?;
        self.alpha = Some(alpha);
        Ok(())
    }

    /// Solve G v + C (alpha v + history) = injection. History is the
    /// known part of dv/dt (e.g. -v_previous / h for backward Euler).
    /// Both tolerances must pass on the same returned iterate.
    pub fn solve(
        &mut self,
        injection: &[f64],
        history: &[f64],
        options: Options,
    ) -> Result<Solution> {
        let n = self.pads.len();
        let alpha = self.alpha.ok_or(InvalidInput)?;
        let Options {
            tol_r,
            tol_i,
            max_iters,
        } = options;
        if injection.len() != n
            || history.len() != n
            || max_iters == 0
            || !(tol_r > 0. && tol_r < 1. && tol_i > 0. && tol_i < 1.)
        {
            return Err(InvalidInput);
        }
        if !all_finite(injection) || !all_finite(history) {
            return Err(NonFinite);
        }
        let fine = self.fine();
        let mut b = injection.to_vec();
        for (i, bi) in b.iter_mut().enumerate() {
            let entries = fine
                .a
                .row_slots(i)
                .map(|k| (fine.a.column_at(k), fine.gc[k].c));
            *bi = crate::linear::compensated_row(entries, history, *bi).0;
        }
        let scale = norms(&b)?.0;
        let mut x = vec![0.; n];
        let mut r = b.clone();
        let mut z = vec![0.; n];
        let mut p = vec![0.; n];
        let mut ap = vec![0.; n];
        let mut previous = None;
        for iterations in 0..=max_iters {
            if iterations > 0 {
                cycle(&mut self.levels, &self.factor, &r, &mut z, self.workers)?;
                let rho = positive(dot(&r, &z))?;
                if let Some(old) = previous {
                    let beta = positive(rho / old)?;
                    for (pi, zi) in p.iter_mut().zip(&z) {
                        *pi = zi + beta * *pi;
                    }
                } else {
                    std::mem::swap(&mut p, &mut z);
                }
                self.fine().apply(&p, &mut ap, self.workers, |_, ax| ax)?;
                let step = positive(rho / positive(dot(&p, &ap))?)?;
                for i in 0..n {
                    x[i] += step * p[i];
                    r[i] -= step * ap[i];
                }
                previous = Some(rho);
            }
            if iterations < max_iters && norms(&r)?.0 > tol_r * scale {
                continue;
            }

            // Certify the true residual using both ordinary and compensated
            // products. Restart from the latter if either gate fails.
            let a = &self.fine().a;
            for i in 0..n {
                (r[i], _, _, ap[i]) = residual_row::<true>(a.row(i).iter().copied(), &x, b[i]);
            }
            let residual = norms(&r)?.0.max(norms(&ap)?.0);
            let relative_residual = if scale == 0. {
                residual
            } else {
                residual / scale
            };
            if relative_residual <= tol_r {
                for i in 0..n {
                    z[i] = alpha * x[i] + history[i];
                }
                let currents = wire_currents(&self.edges, &x, &z)?;
                let relative_kcl =
                    current_defect(&self.edges, &currents, injection, &mut z, &mut ap)?;
                if relative_kcl <= tol_i {
                    return Ok(Solution {
                        voltage: x,
                        currents,
                        iterations,
                        relative_residual,
                        relative_kcl,
                    });
                }
            }
            if r.iter().all(|&v| v == 0.) {
                return Err(Stagnation);
            }
            previous = None;
        }
        Err(IterationLimit)
    }
}

fn current_defect(
    edges: &[Edge],
    currents: &[f64],
    injection: &[f64],
    balance: &mut [f64],
    flux: &mut [f64],
) -> Result<f64> {
    balance.copy_from_slice(injection);
    for (total, load) in flux.iter_mut().zip(injection) {
        *total = load.abs();
    }
    for (&(i, j, _), &current) in edges.iter().zip(currents) {
        for (k, out) in [(i as usize, current), (j as usize, -current)] {
            if k < balance.len() {
                balance[k] -= out;
                flux[k] += out.abs();
            }
        }
    }
    if !all_finite(balance) || !all_finite(flux) {
        return Err(NonFinite);
    }
    let mut worst = 0_f64;
    for (&r, &s) in balance.iter().zip(flux.iter()) {
        if r != 0. {
            worst = worst.max(r.abs() / s);
        }
    }
    Ok(worst)
}
