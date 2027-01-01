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
    /// currents, including the external injection. With roundoff certification
    /// only imbalances above the local arithmetic noise floor contribute.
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

    // rhs -= C x. The stamped diagonal includes the reference edges, and
    // each coupling contributes to both endpoint rows with opposite signs.
    fn apply_c(&self, x: &[f64], rhs: &mut [f64]) {
        for (i, bi) in rhs.iter_mut().enumerate() {
            let entries = self
                .a
                .row_slots(i)
                .map(|k| (self.a.column_at(k), self.gc[k].c));
            *bi = crate::linear::compensated_row(entries, x, *bi).0;
        }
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
        self.solve_stage(injection, history, options, None)
    }

    /// Aim for `target_r` even when rounding the voltages prevents reaching it.
    /// Above that target both recomputed residuals must be at roundoff on
    /// every row. The reported relative residual still must meet `options.tol_r`.
    /// Apply the same local roundoff allowance to the physical KCL check.
    pub fn solve_with_roundoff(
        &mut self,
        injection: &[f64],
        history: &[f64],
        options: Options,
        target_r: f64,
    ) -> Result<Solution> {
        if !(target_r > 0. && target_r <= options.tol_r) {
            return Err(InvalidInput);
        }
        self.solve_stage(injection, history, options, Some(target_r))
    }

    fn solve_stage(
        &mut self,
        injection: &[f64],
        history: &[f64],
        options: Options,
        target_r: Option<f64>,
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
        let mut b = injection.to_vec();
        self.fine().apply_c(history, &mut b);
        self.solve_rhs(injection, b, options, target_r, |i, v| {
            alpha * v + history[i]
        })
    }

    // b already includes the capacitive history. Certify branch currents
    // against the original injection using the actual nodal derivative.
    fn solve_rhs(
        &mut self,
        injection: &[f64],
        b: Vec<f64>,
        options: Options,
        target_r: Option<f64>,
        derivative: impl Fn(usize, f64) -> f64,
    ) -> Result<Solution> {
        let n = injection.len();
        let Options {
            tol_r,
            tol_i,
            max_iters,
        } = options;
        let roundoff = target_r.is_some();
        let target_r = target_r.unwrap_or(tol_r);
        let scale = norms(&b)?.0;
        let mut x = vec![0.; n];
        let mut r = b.clone();
        let mut z = vec![0.; n];
        let mut p = vec![0.; n];
        let mut ap = vec![0.; n];
        let mut previous = None;
        // Each independent row has its own scale (e.g. Joule heat on
        // an unloaded wire). A coarse aggregate mixes unrelated loads,
        // so solve diagonal operators locally before the usual residual
        // and original-edge KCL checks. Positive diagonals are verified
        // on every refresh, hence nnz == n excludes all coupling.
        let diagonal = self.fine().a.nnz() == n;
        let max_iters = if diagonal {
            max_iters.min(1)
        } else {
            max_iters
        };
        for iterations in 0..=max_iters {
            if iterations > 0 && diagonal {
                for i in 0..n {
                    x[i] = b[i] / self.fine().a.get(i, i);
                }
            } else if iterations > 0 {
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
            if iterations < max_iters && norms(&r)?.0 > target_r * scale {
                continue;
            }

            // Certify the true residual using both ordinary and compensated
            // products. Restart from the latter if either gate fails.
            let a = &self.fine().a;
            // A restart discards the search direction. Reuse it for each
            // row's rounding scale |b| + |A| |x|, in current units. This
            // includes the large terms that cancel on a settled RC stub.
            let mut at_roundoff = roundoff;
            for i in 0..n {
                (r[i], p[i], _, ap[i]) = residual_row::<true>(a.row(i).iter().copied(), &x, b[i]);
                if roundoff {
                    if !p[i].is_finite() {
                        return Err(NonFinite);
                    }
                    p[i] *= 8. * f64::EPSILON;
                    at_roundoff &= r[i].abs().max(ap[i].abs()) <= p[i];
                } else {
                    p[i] = 0.;
                }
            }
            let residual = norms(&r)?.0.max(norms(&ap)?.0);
            let relative_residual = if scale == 0. {
                residual
            } else {
                residual / scale
            };
            if relative_residual <= tol_r && (relative_residual <= target_r || at_roundoff) {
                for i in 0..n {
                    z[i] = derivative(i, x[i]);
                }
                let currents = wire_currents(&self.edges, &x, &z)?;
                let relative_kcl =
                    current_defect(&self.edges, &currents, injection, &p, &mut z, &mut ap)?;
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
    roundoff: &[f64],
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
    for ((&r, &s), &floor) in balance.iter().zip(flux.iter()).zip(roundoff) {
        if r.abs() > floor {
            worst = worst.max(r.abs() / s);
        }
    }
    Ok(worst)
}

/// A precharged grid. Node `decap_f.len()` is the ideal supply. Wires
/// include pad resistors to that node, with positive G and zero C.
pub struct DynamicPdnSpec<'a> {
    pub vdd_v: f64,
    pub wires: &'a [Edge],
    /// Shunt capacitance in farads per free node, zero permitted.
    pub decap_f: &'a [f64],
}

#[derive(Debug)]
pub struct DynamicPdnReport {
    /// Absolute voltages and signed wire currents at each step end.
    /// Residuals are measured in droop coordinates, KCL includes decap.
    pub samples: Vec<Solution>,
    /// Magnitudes in original wire order, excluding decap currents.
    pub i_peak_a: Vec<f64>,
    pub i_rms_a: Vec<f64>,
    pub peak_droop_mv: f64,
    /// First node to attain the peak, including the initial zero drop.
    pub worst_node: usize,
}

impl DynamicPdnSpec<'_> {
    fn grid(&self, workers: usize) -> Result<SaAmg<'static>> {
        let n = self.decap_f.len();
        let invalid = |&(i, j, b): &Edge| i == j || b.g <= 0. || b.c != 0.;
        if !self.vdd_v.is_finite()
            || self.vdd_v <= 0.
            || n.saturating_add(self.wires.len()) >= crate::ticer::MAX_RECORDS
            || self.wires.iter().any(invalid)
        {
            return Err(InvalidInput);
        }
        let mut edges = self.wires.to_vec();
        for (i, &c) in self.decap_f.iter().enumerate() {
            if !c.is_finite() || c < 0. {
                return Err(InvalidInput);
            }
            if c > 0. {
                edges.push((i as u32, n as u32, Branch { g: 0., c }));
            }
        }
        // Certify G alone so decap cannot mask a floating component.
        SaAmg::build(n, edges, 0., workers)
    }

    /// Backward Euler from VDD. Each (dt in seconds, load in amperes per
    /// node) gives the load at the right endpoint, positive for a sink.
    /// RMS uses the same hold: sqrt(sum(dt * I_end²) / sum(dt)).
    pub fn solve(&self, steps: &[(f64, Vec<f64>)], workers: usize) -> Result<DynamicPdnReport> {
        let n = self.decap_f.len();
        let mut duration = 0.;
        for (dt, load) in steps {
            if !dt.is_finite() || *dt <= 0. || load.len() != n {
                return Err(InvalidInput);
            }
            if !all_finite(load) {
                return Err(NonFinite);
            }
            duration += dt;
        }
        if duration == 0. || !duration.is_finite() {
            return Err(InvalidInput);
        }
        let mut grid = self.grid(workers)?;
        let mut prev = vec![0.; n];
        let mut report = DynamicPdnReport {
            samples: Vec::with_capacity(steps.len()),
            i_peak_a: vec![0.; self.wires.len()],
            i_rms_a: vec![0.; self.wires.len()],
            peak_droop_mv: 0.,
            worst_node: 0,
        };
        let options = Options {
            tol_r: 1e-13,
            tol_i: 1e-8,
            ..Options::default()
        };
        for (dt, load) in steps {
            let alpha = dt.recip();
            grid.update_alpha(alpha)?;
            // d = VDD - v cancels G_pad VDD and avoids subtracting
            // nearly equal rail voltages when recovering wire currents.
            let rhs = (0..n)
                .map(|i| load[i] + self.decap_f[i] * alpha * prev[i])
                .collect();
            let mut s = grid.solve_rhs(load, rhs, options, None, |i, d| alpha * (d - prev[i]))?;
            for (i, v) in s.voltage.iter_mut().enumerate() {
                prev[i] = *v;
                let mv = 1e3 * *v;
                *v = self.vdd_v - *v;
                if !mv.is_finite() || !v.is_finite() {
                    return Err(NonFinite);
                }
                if mv > report.peak_droop_mv {
                    report.peak_droop_mv = mv;
                    report.worst_node = i;
                }
            }
            s.currents.truncate(self.wires.len());
            let weight = positive(dt / duration)?.sqrt();
            for (j, current) in s.currents.iter_mut().enumerate() {
                *current = -*current;
                report.i_peak_a[j] = report.i_peak_a[j].max(current.abs());
                report.i_rms_a[j] = report.i_rms_a[j].hypot(weight * *current);
            }
            report.samples.push(s);
        }
        for (rms, &peak) in report.i_rms_a.iter_mut().zip(&report.i_peak_a) {
            if !rms.is_finite() || (peak > 0. && *rms == 0.) {
                return Err(NonFinite);
            }
            *rms = rms.min(peak);
        }
        Ok(report)
    }
}

/// One resistive wire. ID indexes [Solution::currents] in the original extraction.
/// Supply positive density limits in A/m², including any length-dependent Blech derating.
#[derive(Clone, Copy, Debug)]
pub struct EmirWire {
    pub branch_id: usize,
    pub r0_ohm: f64,
    /// Nonnegative resistance coefficient in 1/K.
    pub alpha_r: f64,
    pub area_m2: f64,
    pub j_avg_limit: f64,
    pub j_rms_limit: f64,
    pub j_peak_limit: f64,
    pub max_delta_t_k: f64,
}

#[derive(Debug, Default, PartialEq)]
pub struct EmirBranchReport {
    pub branch_id: usize,
    pub i_avg_a: f64,
    pub i_rms_a: f64,
    pub i_peak_a: f64,
    /// Absolute average, RMS and peak densities in A/m².
    pub j_a_per_m2: [f64; 3],
    /// The initial DC pivot alone proves runaway, independent of the time mesh.
    pub initial_dc_runaway: bool,
    /// Nonpositive feedback pivot at DC, during a step or at full-window RMS.
    /// In this case thermal quantities are lower bounds without feedback.
    pub thermal_runaway: bool,
    /// Steady Joule power and rise at the full-window RMS current.
    pub power_w: f64,
    pub delta_t_k: f64,
    pub transient_peak_k: Option<f64>,
    /// Fractions of the average, RMS, peak and temperature limits, respectively.
    pub utilization: [f64; 4],
}

impl EmirBranchReport {
    pub fn worst_ratio(&self) -> f64 {
        if self.thermal_runaway {
            return f64::INFINITY;
        }
        self.utilization.into_iter().fold(0., f64::max)
    }
}

#[derive(Debug, PartialEq)]
pub struct EmirSelfHeatingReport {
    /// Thermal node order.
    pub branches: Vec<EmirBranchReport>,
    /// Violating branch IDs by decreasing worst ratio, then increasing ID.
    pub violators: Vec<usize>,
}

const THERMAL_SOLVE: Options = Options {
    tol_r: 1e-14,
    tol_i: 1e-6,
    max_iters: 64,
};

// Check Picard convergence per wire with no absolute floor that could hide low-power runaway.
fn heat(
    grid: &mut SaAmg<'_>,
    wires: &[EmirWire],
    mean_square: &[f64],
    prev: &[f64],
    tile_k: f64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    // Cache -C T_prev / dt in watts once per interval. Only the Joule
    // power changes during feedback. Steady state has alpha = 0.
    let alpha = grid.alpha.ok_or(InvalidInput)?;
    let mut history = vec![0.; wires.len()];
    if alpha > 0. {
        grid.fine().apply_c(prev, &mut history);
        for h in &mut history {
            *h *= alpha;
        }
    }
    // The thermal grid solves for rise relative to the tile. Resistance
    // is referenced to ambient, including at the first power estimate.
    let resistance = |w: &EmirWire, rise: f64| w.r0_ohm * (1. + w.alpha_r * (tile_k + rise));
    let mut power: Vec<_> = (0..wires.len())
        .map(|i| mean_square[i] * resistance(&wires[i], 0.))
        .collect();
    const WINDOW: usize = 128;
    let mut previous_step = f64::INFINITY;
    for iter in 0..8 * WINDOW {
        let rhs = power.iter().zip(&history).map(|(p, h)| p - h).collect();
        let mut rise = grid
            .solve_rhs(
                &power,
                rhs,
                THERMAL_SOLVE,
                Some(THERMAL_SOLVE.tol_r),
                |i, t| alpha * (t - prev[i]),
            )?
            .voltage;
        let tol = 1e-12 * rise.iter().copied().fold(1., f64::max);
        let mut step = 0_f64;
        for (i, w) in wires.iter().enumerate() {
            if rise[i] < -tol {
                return Err(NotPositiveDefinite);
            }
            rise[i] = rise[i].max(0.);
            let r = positive(resistance(w, rise[i]))?;
            let next = mean_square[i] * r;
            if !next.is_finite() || (mean_square[i] > 0. && next == 0.) {
                return Err(NonFinite);
            }
            let change = (next - power[i]).abs();
            if change > 1e-14 * next {
                step = step.max(change);
            }
            power[i] = next;
        }
        if step == 0. {
            return Ok((rise, power));
        }
        // A gain of 0.85 needs about 187 iterations. Extend the budget only
        // while the largest outstanding change in watts shrinks. At unit
        // gain the relative change falls even as power grows without bound.
        if iter % WINDOW == 0 {
            if step >= previous_step {
                return Err(IterationLimit);
            }
            previous_step = step;
        }
    }
    Err(IterationLimit)
}

/// Integrate signed current and squared current by trapezoids over increasing
/// times (seconds). Select wire currents only, excluding displacement currents.
/// The measured currents stay fixed during resistance feedback.
///
/// Thermal node `i` represents `wires[i]`, with ambient at `wires.len()`. Each
/// edge needs positive conductance (W/K) and nonnegative heat capacity (J/K).
/// With heat capacity, also step from ambient by backward Euler using each
/// interval's mean square. Grade the hotter of steady and transient.
pub fn analyze_emir_self_heating(
    wires: &[EmirWire],
    samples: &[(f64, Solution)],
    thermal: &[Edge],
    workers: usize,
) -> Result<EmirSelfHeatingReport> {
    analyze_emir_self_heating_at_tile(wires, samples, thermal, 0., workers)
}

/// As in [analyze_emir_self_heating], with the thermal reference held
/// `tile_k` above ambient. Report and grade total rises above ambient.
pub fn analyze_emir_self_heating_at_tile(
    wires: &[EmirWire],
    samples: &[(f64, Solution)],
    thermal: &[Edge],
    tile_k: f64,
    workers: usize,
) -> Result<EmirSelfHeatingReport> {
    self_heating(wires, samples, thermal, tile_k, workers, false)
}

/// As in [analyze_emir_self_heating_at_tile], for a trajectory starting
/// from DC equilibrium. Include the initial Joule rise in the peak and
/// carry it through the thermal history, including resistance feedback.
/// For independent ambient links, report runaway per wire. Coupled
/// thermal networks still require convergence of the complete system.
pub fn analyze_emir_self_heating_from_dc(
    wires: &[EmirWire],
    samples: &[(f64, Solution)],
    thermal: &[Edge],
    tile_k: f64,
    workers: usize,
) -> Result<EmirSelfHeatingReport> {
    self_heating(wires, samples, thermal, tile_k, workers, true)
}

fn self_heating(
    wires: &[EmirWire],
    samples: &[(f64, Solution)],
    thermal: &[Edge],
    tile_k: f64,
    workers: usize,
    from_dc: bool,
) -> Result<EmirSelfHeatingReport> {
    use crate::linear::two_sum;
    let n = wires.len();
    if n == 0 || samples.len() < 2 || thermal.is_empty() || !tile_k.is_finite() || tile_k < 0. {
        return Err(InvalidInput);
    }
    let mut transient = false;
    for &(i, j, b) in thermal {
        if i == j
            || i as usize > n
            || j as usize > n
            || !b.g.is_finite()
            || b.g <= 0.
            || !b.c.is_finite()
            || b.c < 0.
        {
            return Err(InvalidInput);
        }
        transient |= b.c > 0.;
    }
    let first = &samples[0].1;
    for (time, s) in samples {
        if !all_finite(&[*time, s.relative_residual, s.relative_kcl])
            || !all_finite(&s.voltage)
            || !all_finite(&s.currents)
        {
            return Err(NonFinite);
        }
        if s.currents.len() != first.currents.len() || s.voltage.len() != first.voltage.len() {
            return Err(InvalidInput);
        }
    }
    let mut seen = vec![false; first.currents.len()];
    let mut branches = Vec::with_capacity(n);
    for w in wires {
        let densities = [w.j_avg_limit, w.j_rms_limit, w.j_peak_limit];
        let physical = [w.r0_ohm, w.area_m2, w.max_delta_t_k];
        let valid = |x: f64| x.is_finite() && x > 0.;
        if !densities.into_iter().chain(physical).all(valid)
            || !w.alpha_r.is_finite()
            || w.alpha_r < 0.
            || w.branch_id >= seen.len()
            || seen[w.branch_id]
        {
            return Err(InvalidInput);
        }
        seen[w.branch_id] = true;
        branches.push(EmirBranchReport {
            branch_id: w.branch_id,
            ..Default::default()
        });
    }
    let duration = positive(samples[samples.len() - 1].0 - samples[0].0)?;
    // Require a conductive path to ambient in every component even in transient mode.
    let mut grid = SaAmg::build(n, thermal, 0., workers)?;
    // Independent ambient links have a scalar feedback equation. Solve
    // it directly, even near unit gain where Picard iteration is slow.
    // Never infer runaway from a linear solver's iteration budget.
    let independent = from_dc && grid.fine().a.nnz() == n;
    let mut advance = |alpha: f64, square: &[f64], prev: &[f64], out: &mut [EmirBranchReport]| {
        if !independent {
            grid.update_alpha(alpha)?;
            return heat(&mut grid, wires, square, prev, tile_k);
        }
        let mut rise = Vec::with_capacity(n);
        let mut power = Vec::with_capacity(n);
        for (i, w) in wires.iter().enumerate() {
            let pad = grid.pads[i];
            let history = alpha * pad.c;
            let cold = square[i] * w.r0_ohm;
            let feedback = cold * w.alpha_r;
            if !all_finite(&[history, cold, feedback]) {
                return Err(NonFinite);
            }
            // (G + C/h - I² R0 TCR) T = I² R(tile) + C/h Tprev.
            // A nonpositive pivot has no bounded nonnegative solution
            // on this mesh. Keep the no-feedback bound for this wire
            // and continue grading the other wires independently.
            let runaway = &mut out[i].thermal_runaway;
            *runaway |= feedback >= pad.g + history;
            let slope = if *runaway { 0. } else { feedback };
            let pivot = positive(pad.g + history - slope)?;
            let base = cold * (1. + w.alpha_r * tile_k);
            let t = (base + history * prev[i]) / pivot;
            let p = base + slope * t;
            if !all_finite(&[t, p]) || (square[i] > 0. && p == 0.) {
                return Err(NonFinite);
            }
            rise.push(t);
            power.push(p);
        }
        Ok((rise, power))
    };
    let mut prev = vec![0.; n];
    let mut square = vec![0.; n];
    let mut interval = vec![0.; n];
    if from_dc && (transient || independent) {
        for (q, w) in interval.iter_mut().zip(wires) {
            *q = first.currents[w.branch_id].powi(2);
        }
        (prev, _) = advance(0., &interval, &prev, &mut branches)?;
        for (b, &t) in branches.iter_mut().zip(&prev) {
            b.initial_dc_runaway = b.thermal_runaway;
            b.transient_peak_k = transient.then_some(tile_k + t);
        }
    }
    // Compensate both sums and enforce the peak bounds before grading flat traces.
    let mut tails = vec![[0.; 2]; n];
    for pair in samples.windows(2) {
        let dt = positive(pair[1].0 - pair[0].0).map_err(|_| InvalidInput)?;
        let weight = positive(dt / duration)?;
        for (i, b) in branches.iter_mut().enumerate() {
            let a = pair[0].1.currents[b.branch_id];
            let z = pair[1].1.currents[b.branch_id];
            let [avg_lo, sq_lo] = &mut tails[i];
            (b.i_avg_a, *avg_lo) = two_sum(b.i_avg_a, weight * (0.5 * (a + z)) + *avg_lo);
            b.i_peak_a = b.i_peak_a.max(a.abs()).max(z.abs());
            interval[i] = 0.5 * (a * a + z * z);
            (square[i], *sq_lo) = two_sum(square[i], weight * interval[i] + *sq_lo);
        }
        if transient {
            (prev, _) = advance(dt.recip(), &interval, &prev, &mut branches)?;
            for (b, &t) in branches.iter_mut().zip(&prev) {
                b.transient_peak_k = Some((tile_k + t).max(b.transient_peak_k.unwrap_or(0.)));
            }
        }
    }
    for (q, b) in square.iter_mut().zip(&mut branches) {
        b.i_avg_a = b.i_avg_a.clamp(-b.i_peak_a, b.i_peak_a);
        if q.is_finite() {
            *q = q.min(b.i_peak_a * b.i_peak_a);
        }
    }
    let (rise, power) = advance(0., &square, &prev, &mut branches)?;
    for (i, (b, w)) in branches.iter_mut().zip(wires).enumerate() {
        b.i_rms_a = square[i].sqrt();
        b.delta_t_k = tile_k + rise[i];
        b.power_w = power[i];
        b.j_a_per_m2 = [b.i_avg_a.abs(), b.i_rms_a, b.i_peak_a].map(|x| x / w.area_m2);
        let [avg, rms, peak] = b.j_a_per_m2;
        b.utilization = [
            avg / w.j_avg_limit,
            rms / w.j_rms_limit,
            peak / w.j_peak_limit,
            b.delta_t_k.max(b.transient_peak_k.unwrap_or(0.)) / w.max_delta_t_k,
        ];
        if !all_finite(&b.utilization) || (b.i_peak_a > 0. && square[i] == 0.) {
            return Err(NonFinite);
        }
    }
    let mut bad: Vec<_> = branches.iter().filter(|b| b.worst_ratio() > 1.).collect();
    bad.sort_unstable_by(|a, b| {
        b.worst_ratio()
            .total_cmp(&a.worst_ratio())
            .then(a.branch_id.cmp(&b.branch_id))
    });
    let violators = bad.into_iter().map(|b| b.branch_id).collect();
    Ok(EmirSelfHeatingReport {
        branches,
        violators,
    })
}

#[cfg(test)]
mod dynamic {
    use super::*;

    fn mesh(side: u32, layers: u32) -> Vec<Edge> {
        let plane = side * side;
        let n = plane * layers;
        let mut wires = Vec::new();
        let mut add = |i, j, g| wires.push((i, j, Branch { g, c: 0. }));
        for i in 0..n {
            let (x, y) = (i % side, i / side % side);
            if x > 0 {
                add(i, i - 1, if i < plane { 2. } else { 1. });
            }
            if y > 0 {
                add(i - side, i, if i < plane { 1. } else { 2. });
            }
            if i >= plane {
                add(i, i - plane, 3.);
            }
            if i + plane >= n && x % 8 == 2 && y % 8 == 2 {
                add(n, i, 10.);
            }
        }
        add(0, 1, 1.5); // parallel, reversed
        wires
    }

    fn pulse(n: usize, phase: usize) -> Vec<f64> {
        (0..n)
            .map(|i| {
                let active = phase != 0 && (i / 7 + phase) % 4 < 2;
                let idle = 0.001 + 0.0001 * ((13 * i + i / 11) % 19) as f64;
                idle + if active { 0.02 } else { 0. }
            })
            .collect()
    }

    #[test]
    fn multilayer_pulses_match_dense_backward_euler() -> Result<()> {
        let n = 12 * 12 * 2;
        let wires = mesh(12, 2);
        let caps: Vec<_> = (0..n).map(|i| (8 + i % 7) as f64 * 1e-13).collect();
        let spec = DynamicPdnSpec {
            vdd_v: 0.9,
            wires: &wires,
            decap_f: &caps,
        };
        let steps =
            [(1., 1), (1., 2), (3., 0), (2., 3), (1., 0)].map(|(h, p)| (h * 1e-12, pulse(n, p)));
        let r = spec.solve(&steps, 1)?;
        assert_eq!(r.samples.len(), steps.len());
        let mut v = vec![spec.vdd_v; n + 1];
        let mut peak = vec![0_f64; wires.len()];
        let mut i2_dt = peak.clone();
        let (mut drop, mut node) = (0., 0);
        let (mut dv, mut di) = (0_f64, 0_f64);
        for ((dt, load), s) in steps.iter().zip(&r.samples) {
            // Solve directly for the voltage increment. Stamp each old
            // branch flux (including pads at v[n]) before summation to
            // avoid cancellation of rail-sized terms in the dense RHS.
            let mut a = Matrix::new(n);
            let mut b: Vec<_> = load.iter().map(|x| -x).collect();
            for (i, c) in caps.iter().enumerate() {
                a.add(i, i, c / dt);
            }
            for &(u, w, t) in &wires {
                for (i, j) in [(u as usize, w as usize), (w as usize, u as usize)] {
                    if i < n {
                        a.add(i, i, t.g);
                        b[i] += t.g * (v[j] - v[i]);
                        if j < n {
                            a.add(i, j, -t.g);
                        }
                    }
                }
            }
            let mut delta = vec![0.; n];
            Cholesky::factor(&a)?.solve(&b, &mut delta);
            for (i, change) in delta.into_iter().enumerate() {
                v[i] += change;
                let x = v[i];
                dv = dv.max(((s.voltage[i] - x) / x).abs());
                if spec.vdd_v - x > drop {
                    (drop, node) = (spec.vdd_v - x, i);
                }
            }
            assert_eq!(s.currents.len(), wires.len());
            for (j, &(u, w, t)) in wires.iter().enumerate() {
                let i = t.g * (v[u as usize] - v[w as usize]);
                di = di.max(((s.currents[j] - i) / i).abs());
                peak[j] = peak[j].max(i.abs());
                i2_dt[j] += dt * i * i;
            }
        }
        let duration = steps.iter().map(|s| s.0).sum::<f64>();
        for j in 0..wires.len() {
            let rms = (i2_dt[j] / duration).sqrt();
            assert!((r.i_rms_a[j] / rms - 1.).abs() < 1e-8);
            assert!((r.i_peak_a[j] / peak[j] - 1.).abs() < 1e-8);
        }
        let mv = r.peak_droop_mv;
        eprintln!("max relative V={dv:e} I={di:e}, {mv} mV at {node}");
        assert!(dv < 1e-10 && di < 1e-8);
        assert_eq!(r.worst_node, node);
        assert!((mv / (1e3 * drop) - 1.).abs() < 1e-10);
        Ok(())
    }

    fn same_bits(a: &[f64], b: &[f64]) {
        let bits = |x: &f64| x.to_bits();
        assert!(a.iter().map(bits).eq(b.iter().map(bits)));
    }

    #[test]
    fn single_pad_mesh_certifies_rounded_voltages_and_keeps_worker_bits() -> Result<()> {
        const SIDE: u32 = 50;
        const N: u32 = SIDE * SIDE;
        let mut edges = vec![(0, N, G)];
        for i in 0..N {
            if i % SIDE != 0 {
                edges.push((i, i - 1, G));
            }
            if i >= SIDE {
                edges.push((i, i - SIDE, G));
            }
        }
        let load = vec![1e-5; N as usize];
        let history = vec![0.; N as usize];
        let run = |workers| {
            let mut s = SaAmg::build(load.len(), &edges, 0., workers)?;
            // A loose outer limit alone cannot certify an unfinished iterate.
            let loose = Options {
                tol_r: 0.9,
                tol_i: 0.9,
                max_iters: 1,
            };
            assert!(matches!(
                s.solve_with_roundoff(&load, &history, loose, 1e-12),
                Err(IterationLimit)
            ));
            s.solve_with_roundoff(&load, &history, Options::default(), 1e-12)
        };
        let x = run(1)?;
        assert!(x.relative_residual <= 1e-10);
        assert!((x.currents[0] - 0.025).abs() < 1e-12);
        assert!((x.currents[1] - 0.012495).abs() < 1e-12);
        let y = run(4)?;
        assert_eq!(x.iterations, y.iterations);
        assert_eq!(x.relative_residual.to_bits(), y.relative_residual.to_bits());
        assert_eq!(x.relative_kcl.to_bits(), y.relative_kcl.to_bits());
        same_bits(&x.voltage, &y.voltage);
        same_bits(&x.currents, &y.currents);
        Ok(())
    }

    #[test]
    fn linear_mesh_work_and_worker_bits() -> Result<()> {
        // 8192 rows exercise all eight 1024-row worker chunks.
        for (side, layers) in [(32, 1), (64, 1), (64, 2)] {
            let n = (side * side * layers) as usize;
            let spec = DynamicPdnSpec {
                vdd_v: 1.,
                wires: &mesh(side, layers),
                decap_f: &vec![1e-12; n],
            };
            let grid = spec.grid(1)?;
            let nnz: usize = grid
                .operators()
                .enumerate()
                .map(|(l, a)| a.nnz() + grid.prolongator(l).map_or(0, Matrix::nnz))
                .sum();
            assert!(!grid.levels.is_empty() && nnz <= 24 * n);
            let steps = [1, 2, 0, 3, 0].map(|p| (1e-12, pulse(n, p)));
            let r = spec.solve(&steps, 1)?;
            let it: Vec<_> = r.samples.iter().map(|s| s.iterations).collect();
            eprintln!("{n} nodes, {nnz} hierarchy entries, PCG iterations {it:?}");
            assert!(it.iter().all(|i| (1..=12).contains(i)));
            for workers in [4, 8] {
                let other = spec.solve(&steps, workers)?;
                assert_eq!(r.worst_node, other.worst_node);
                assert_eq!(r.peak_droop_mv.to_bits(), other.peak_droop_mv.to_bits());
                same_bits(&r.i_peak_a, &other.i_peak_a);
                same_bits(&r.i_rms_a, &other.i_rms_a);
                assert_eq!(other.samples.len(), steps.len());
                for (x, y) in r.samples.iter().zip(other.samples) {
                    assert_eq!(x.iterations, y.iterations);
                    assert_eq!(x.relative_residual.to_bits(), y.relative_residual.to_bits());
                    assert_eq!(x.relative_kcl.to_bits(), y.relative_kcl.to_bits());
                    same_bits(&x.voltage, &y.voltage);
                    same_bits(&x.currents, &y.currents);
                }
            }
        }
        Ok(())
    }

    const G: Branch = Branch { g: 1., c: 0. };
    const PAD: DynamicPdnSpec = DynamicPdnSpec {
        vdd_v: 1.,
        wires: &[(1, 0, G)],
        decap_f: &[0.],
    };

    #[test]
    fn idle_and_reversed_current_without_decap() -> Result<()> {
        let steps = [(1., vec![0.]), (1., vec![0.25]), (2., vec![-0.5])];
        let r = PAD.solve(&steps, 1)?;
        assert_eq!(r.samples[2].currents, [-0.5]);
        assert_eq!(r.peak_droop_mv, 250.);
        assert_eq!(r.i_peak_a, [0.5]);
        assert!((r.i_rms_a[0] - 0.375).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn rejects_bad_steps_and_floating_grids_even_with_decap() {
        let tiny = f64::from_bits(1);
        for bad in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY, tiny] {
            assert!(PAD.solve(&[(1., vec![1.]), (bad, vec![1.])], 1).is_err());
        }
        for bad in [-1., f64::NAN, f64::INFINITY] {
            let invalid = DynamicPdnSpec {
                decap_f: &[bad],
                ..PAD
            };
            assert!(invalid.solve(&[(1., vec![1.])], 1).is_err());
        }
        assert!(PAD.solve(&[], 1).is_err());
        assert!(PAD.solve(&[(1., vec![])], 1).is_err());
        assert!(PAD.solve(&[(1., vec![f64::NAN])], 1).is_err());
        let island = DynamicPdnSpec {
            wires: &[(0, 3, G), (1, 2, G)],
            decap_f: &[1.; 3],
            ..PAD
        };
        assert!(matches!(
            island.solve(&[(1., vec![0.; 3])], 1),
            Err(Disconnected)
        ));
    }
}

#[cfg(test)]
mod heating {
    use super::*;
    use crate::emir::analyze_emir_self_heating as analyze;
    const G: Branch = Branch { g: 1., c: 0. };
    const W: EmirWire = EmirWire {
        branch_id: 0,
        r0_ohm: 1.,
        alpha_r: 0.01,
        area_m2: 0.5,
        j_avg_limit: 1.5,
        j_rms_limit: 2.,
        j_peak_limit: 4.,
        max_delta_t_k: 1.1,
    };

    fn grid(side: u32, workers: usize) -> (EmirSelfHeatingReport, Matrix, Vec<f64>) {
        let n = side * side;
        let mut edges: Vec<_> = (0..n).map(|i| (i, n, G)).collect();
        for i in 0..n {
            if i >= side {
                edges.push((i, i - side, G));
            }
            if i % side != 0 {
                edges.push((i, i - 1, G));
            }
        }
        let resistors = edges.len();
        edges.extend((0..n).map(|i| (i, n, Branch { g: 0., c: 1. })));
        let n = n as usize;
        let wire = |branch_id| EmirWire { branch_id, ..W };
        let wires: Vec<_> = (0..n).map(wire).collect();
        let mut solver = SaAmg::build(n, &edges, 0., workers).unwrap();
        let v: Vec<_> = (0..n).map(|i| 1. + (i % 5) as f64).collect();
        let g = solver.operators().next().unwrap().clone();
        let rhs = g.product(&v);
        // Manufacture V = k v with unit shunt capacitors and nonuniform steps.
        let stages = [(0., 1., 0., 0.), (1., -1., 1., 1.), (4., 0., 1. / 3., -1.)];
        let samples = stages.map(|(t, k, alpha, prev)| {
            solver.update_alpha(alpha).unwrap();
            let hist: Vec<_> = v.iter().map(|x| -prev * alpha * x).collect();
            let load: Vec<_> = (0..n)
                .map(|i| k * rhs[i] + (k - prev) * alpha * v[i])
                .collect();
            (t, solver.solve(&load, &hist, THERMAL_SOLVE).unwrap())
        });
        edges[..n].iter_mut().for_each(|edge| edge.2.c = 1.);
        let r = analyze(&wires, &samples, &edges[..resistors], workers).unwrap();
        (r, g, v)
    }

    #[test]
    fn coupled_square_matches_dense_direct() {
        // Eliminate the feedback analytically: (G - diag(alpha P0)) T = P0.
        let (r, mut a, v) = grid(17, 1);
        let p: Vec<_> = v.iter().map(|x| 0.625 * x * x).collect();
        for (i, q) in p.iter().enumerate() {
            a.add(i, i, -W.alpha_r * q);
        }
        let mut t = vec![0.; a.dim()];
        Cholesky::factor(&a).unwrap().solve(&p, &mut t);
        for (i, b) in r.branches.iter().enumerate() {
            assert!((b.i_avg_a + 0.375 * v[i]).abs() < 1e-12);
            assert!((b.i_rms_a - p[i].sqrt()).abs() < 1e-12);
            assert!((b.i_peak_a - v[i]).abs() < 1e-12);
            assert!((b.delta_t_k - t[i]).abs() < 1e-12);
            assert!((b.power_w - p[i] * (1. + W.alpha_r * t[i])).abs() < 1e-12);
        }
    }

    #[test]
    fn independent_wires_keep_tiny_and_zero_power_local() -> Result<()> {
        for odd in [0., 10e-9] {
            let n = 257;
            let mut currents = vec![100e-6; n];
            currents[5] = odd;
            let wires: Vec<_> = (0..n)
                .map(|branch_id| EmirWire {
                    branch_id,
                    r0_ohm: 0.5,
                    alpha_r: 0.0039,
                    ..W
                })
                .collect();
            let edges: Vec<_> = (0..n as u32)
                .map(|i| (i, n as u32, Branch { g: 0.01, c: 1e-9 }))
                .collect();
            let samples: Vec<_> = (0..=20)
                .map(|k| {
                    (
                        k as f64 * 1e-9,
                        Solution {
                            voltage: Vec::new(),
                            currents: currents.clone(),
                            iterations: 0,
                            relative_residual: 0.,
                            relative_kcl: 0.,
                        },
                    )
                })
                .collect();
            let run = |workers| -> Result<_> {
                let report =
                    analyze_emir_self_heating_from_dc(&wires, &samples, &edges, 0., workers)?;
                Ok(report
                    .branches
                    .iter()
                    .map(|b| {
                        let i = currents[b.branch_id];
                        let rise = 50. * i * i;
                        let exact = rise / (1. - 0.0039 * rise);
                        assert!((b.delta_t_k - exact).abs() <= 1e-13 * exact);
                        [b.power_w, b.delta_t_k, b.transient_peak_k.unwrap()].map(f64::to_bits)
                    })
                    .collect::<Vec<_>>())
            };
            let one = run(1)?;
            assert_eq!(one, run(4)?);
            assert_eq!(one, run(8)?);
        }
        Ok(())
    }

    #[test]
    fn multilevel_worker_bits() {
        let reference = grid(96, 1).0;
        for workers in [4, 8] {
            let r = grid(96, workers).0;
            assert_eq!(r, reference);
            for (a, b) in r.branches.iter().zip(&reference.branches) {
                let bits = |x: &EmirBranchReport| {
                    let t = x.transient_peak_k.unwrap();
                    [x.i_avg_a, x.i_rms_a, x.i_peak_a, x.power_w, x.delta_t_k, t].map(f64::to_bits)
                };
                assert_eq!(bits(a), bits(b));
            }
        }
    }

    fn sample(t: f64, i: f64) -> (f64, Solution) {
        let mut s = SaAmg::build(1, &[(0, 1, G); 4], 0., 1).unwrap();
        (t, s.solve(&[4. * i], &[0.], Options::default()).unwrap())
    }

    #[test]
    fn independent_feedback_distinguishes_unit_gain_from_slow_convergence() -> Result<()> {
        // Cold initial current and finite Euler step, but mean square 2 A².
        let wave = [sample(0., 0.), sample(1., 2.)];
        let thermal = [(0, 1, Branch { g: 1., c: 4. })];
        for alpha_r in [0.499, 0.5] {
            let w = EmirWire { alpha_r, ..W };
            let run =
                |workers| analyze_emir_self_heating_from_dc(&[w], &wave, &thermal, 0., workers);
            let report = run(1)?;
            assert_eq!(report, run(4)?);
            assert_eq!(report, run(8)?);
            let b = &report.branches[0];
            assert_eq!(b.thermal_runaway, alpha_r == 0.5);
            let expected = if b.thermal_runaway {
                2.
            } else {
                2. / (1. - 2. * alpha_r)
            };
            assert_eq!(b.delta_t_k.to_bits(), expected.to_bits());
            assert_eq!(report.violators, [0]);
        }
        Ok(())
    }

    #[test]
    fn independent_runaway_at_a_step_or_at_zero_capacity_startup() -> Result<()> {
        let wires = [
            EmirWire { alpha_r: 1., ..W },
            EmirWire { branch_id: 1, ..W },
        ];
        // The ramp has a zero Euler pivot (1 + 1 - 2). The falling
        // load has unit DC gain even though its window mean square is 0.5.
        for (c, start, end) in [(1., 0., 2.), (0., 1., 0.)] {
            let thermal = [(0, 2, Branch { g: 1., c }), (1, 2, G)];
            let mut wave = [sample(0., start), sample(1., end)];
            for (_, s) in &mut wave {
                s.currents[1] = 0.25;
            }
            let run =
                |workers| analyze_emir_self_heating_from_dc(&wires, &wave, &thermal, 0., workers);
            let report = run(1)?;
            assert_eq!(report, run(4)?);
            assert_eq!(report, run(8)?);
            assert_eq!(report.violators, [0]);
            let hot = &report.branches[0];
            assert!(hot.thermal_runaway);
            assert_eq!(hot.initial_dc_runaway, start == 1.);
            assert_eq!(hot.i_rms_a, (0.5 * (start * start + end * end)).sqrt());
            assert_eq!(hot.transient_peak_k.is_some(), c > 0.);
            let cool = &report.branches[1];
            assert!(!cool.thermal_runaway);
            assert_eq!(cool.delta_t_k, 0.0625 / (1. - 0.0625 * W.alpha_r));
        }
        Ok(())
    }

    #[test]
    fn dc_heat_drives_the_first_step_and_its_adjoint() -> Result<()> {
        let wave = [sample(0., 1.), sample(1., 2.)];
        let thermal = [(0, 1, Branch { g: 1., c: 1. })];
        let report = analyze_emir_self_heating_from_dc(&[W], &wave, &thermal, 10., 1)?;
        let initial = 1.1 / 0.99;
        let next = (initial + 2.5 * 1.1) / (2. - 2.5 * W.alpha_r);
        assert!((report.branches[0].transient_peak_k.unwrap() - 10. - next).abs() < 1e-12);

        // Without feedback T1 = (I0² + (I0² + I1²)/2)/2. Both terms
        // depend on I0. Reversing the ramp makes DC itself the peak.
        let gradient = |a, b| {
            crate::thermal_adjoint::joule_adjoint(&[(0., a), (1., b)], 1., 0., 1., 1.).unwrap()
        };
        let up = gradient(1., 2.);
        assert_eq!(up.peak_time, Some(1.));
        assert_eq!(up.current, [1.5, 1.]);
        let down = gradient(2., 1.);
        assert_eq!(down.peak_time, Some(0.));
        assert_eq!(down.current, [4., 0.]);
        assert_eq!(down.r_th, 4.);
        Ok(())
    }

    #[test]
    fn tile_bias_is_present_before_the_first_thermal_step() {
        let run = |tile, current| {
            let samples = [sample(0., current), sample(1., current)];
            let thermal = [(0, 1, Branch { g: 1., c: 1. })];
            analyze_emir_self_heating_at_tile(&[W], &samples, &thermal, tile, 1)
        };
        let hot = run(10., 1.).unwrap();
        let b = &hot.branches[0];
        // Unit conductance, heat capacity and time step. Only the local
        // temperature increment contributes to the backward Euler history.
        assert!((b.power_w - 1.1 / 0.99).abs() < 1e-12);
        assert!((b.delta_t_k - 10. - b.power_w).abs() < 1e-12);
        assert!((b.transient_peak_k.unwrap() - 10. - 1.1 / 1.99).abs() < 1e-12);
        assert_eq!(run(10., 0.).unwrap().violators, [0]);
        assert!(run(W.max_delta_t_k, 0.).unwrap().violators.is_empty());
        for tile in [-1., f64::INFINITY, f64::NAN] {
            assert_eq!(run(tile, 1.), Err(InvalidInput));
        }
    }

    #[test]
    fn coupled_heat_capacity_matches_dense_backward_euler() {
        let wires = [W, EmirWire { branch_id: 1, ..W }];
        let thermal = [
            (0, 2, Branch { g: 1., c: 1e-9 }),
            (2, 1, Branch { g: 1.5, c: 2e-9 }),
            (1, 0, Branch { g: 0.25, c: 0.5e-9 }),
        ];
        let mut s = SaAmg::build(2, &[(0, 2, G), (1, 2, G)], 0., 1).unwrap();
        let wave = [(0., 1.), (0.4e-9, 1.5), (2e-9, 1.75), (2.25e-9, 2.)]
            .map(|(t, i)| (t, s.solve(&[i, 0.5], &[0.; 2], Options::default()).unwrap()));
        let mut prev = [0.; 2];
        for k in 1..wave.len() {
            // Direct dense 2x2 solve with linear feedback moved to the diagonal.
            // C in nJ/K is [[1.5, -0.5], [-0.5, 2.5]] including the shared edge.
            let h = 1e-9 / (wave[k].0 - wave[k - 1].0);
            let p = 0.5 * (wave[k - 1].1.currents[0].powi(2) + wave[k].1.currents[0].powi(2));
            let q = 0.25;
            let a = 1.25 + 1.5 * h - W.alpha_r * p;
            let b = -0.25 - 0.5 * h;
            let d = 1.75 + 2.5 * h - W.alpha_r * q;
            let x = p + h * (1.5 * prev[0] - 0.5 * prev[1]);
            let y = q + h * (2.5 * prev[1] - 0.5 * prev[0]);
            let det = a * d - b * b;
            let next = [(d * x - b * y) / det, (a * y - b * x) / det];

            // A rising trace exposes every step through the public peak report.
            let r = analyze(&wires, &wave[..=k], &thermal, 1).unwrap();
            for i in 0..2 {
                assert!(next[i] > prev[i]);
                let error = (r.branches[i].transient_peak_k.unwrap() - next[i]).abs();
                assert!(error < 1e-12, "step {k}, wire {i}, error {error:e} K");
            }
            prev = next;
        }
    }

    #[test]
    fn slow_stable_feedback_reaches_steady_state() {
        let w = EmirWire { alpha_r: 0.85, ..W };
        let wave = [sample(0., 1.), sample(1., 1.)];
        let r = analyze(&[w], &wave, &[(0, 1, G)], 1).unwrap();
        let expected = 1. / (1. - w.alpha_r);
        assert!((r.branches[0].delta_t_k - expected).abs() < 1e-12);
        assert!((r.branches[0].power_w - expected).abs() < 1e-12);
    }

    #[test]
    fn negative_rise_is_clamped_only_within_roundoff() {
        let wires = [0, 1, 2].map(|branch_id| EmirWire {
            branch_id,
            alpha_r: 0.,
            ..W
        });
        let edges = [
            (0, 3, G),
            (1, 3, G),
            (2, 3, G),
            (0, 1, Branch { g: 1., c: 1. }),
        ];
        let mut grid = SaAmg::build(3, &edges, 1., 1).unwrap();
        // The differential mode of G + C has eigenvalue 5. Drive the
        // first pair to (-d, d) and set the scale with an independent wire.
        let mut run = |d, hot| heat(&mut grid, &wires, &[0., 0., hot], &[0., 5. * d, 0.], 0.);
        for (d, hot) in [(5e-13, 0.), (5e-10, 1e3)] {
            let (rise, _) = run(d, hot).unwrap();
            assert_eq!(rise[0], 0.);
            assert!((rise[1] - d).abs() < 1e-12 * d);
            assert_eq!(run(4. * d, hot), Err(NotPositiveDefinite));
        }
    }

    #[test]
    fn invalid_thermal_networks_fail_closed() {
        let wave = [sample(0., 1.), sample(1., 1.)];
        for c in [-1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let edge = (0, 1, Branch { c, ..G });
            assert_eq!(analyze(&[W], &wave, &[edge], 1), Err(InvalidInput));
        }
        for edges in [&[][..], &[(0, 0, G)], &[(0, 2, G)]] {
            assert_eq!(analyze(&[W], &wave, edges, 1), Err(InvalidInput));
        }
        let wires = [W, EmirWire { branch_id: 1, ..W }];
        let floating = [(0, 1, Branch { g: 1., c: 1. })];
        assert_eq!(
            analyze(&wires, &wave, &floating, 1),
            Err(NotPositiveDefinite)
        );
    }

    #[test]
    fn positive_feedback_and_transient_peak() {
        let run = |i, alpha_r| {
            let w = EmirWire { alpha_r, ..W };
            let wave = [sample(0., i), sample(1., i)];
            let r = analyze(&[w], &wave, &[(0, 1, G)], 1).unwrap();
            r.branches[0].delta_t_k
        };
        assert!(run(1., 0.) < run(2., 0.));
        assert!(run(2., 0.) < run(2., W.alpha_r));
        let w = EmirWire { alpha_r: 0.5, ..W };
        let wave = [(0., 0.), (1., 1.), (3., 1.), (6., 0.)].map(|(t, i)| sample(t, i));
        let edges = [(0, 1, Branch { g: 1., c: 1. })];
        let r = analyze(&[w], &wave, &edges, 1).unwrap();
        let b = &r.branches[0];
        assert!((b.delta_t_k - 1.).abs() < 1e-12);
        assert!((b.transient_peak_k.unwrap() - 8. / 7.).abs() < 1e-12);
        assert_eq!(r.violators, [0]);
    }

    #[test]
    fn rank_by_density_then_original_id() {
        let mut wires = [3, 1, 2, 0].map(|branch_id| EmirWire { branch_id, ..W });
        wires[1].j_rms_limit = 0.5;
        wires[2].j_peak_limit = 0.25;
        let edges = [0, 1, 2, 3].map(|i| (i, 4, G));
        let wave: Vec<_> = (0..=100).map(|k| sample(k as f64, -1.)).collect();
        let r = analyze(&wires, &wave, &edges, 1).unwrap();
        assert_eq!(r.branches[0].j_a_per_m2, [2.; 3]);
        assert_eq!(r.violators, [2, 1, 0, 3]);
        wires[0].j_avg_limit = 2.;
        let r = analyze(&wires, &wave, &edges, 1).unwrap();
        assert_eq!(r.violators, [2, 1, 0]);
    }

    #[test]
    fn invalid_or_unstable_never_signs_off() {
        let check = |w, g, x| {
            let mut wave = [sample(0., 1.), sample(1., 1.)];
            wave[1].1.currents[0] = x;
            analyze(&[w], &wave, &[(0, 1, Branch { g, ..G })], 1)
        };
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(check(EmirWire { r0_ohm: bad, ..W }, 1., 1.).is_err());
            assert!(check(EmirWire { area_m2: bad, ..W }, 1., 1.).is_err());
            assert!(check(W, bad, 1.).is_err());
        }
        for bad in [f64::NAN, f64::INFINITY, f64::MAX] {
            assert!(check(EmirWire { alpha_r: bad, ..W }, 1., 1.).is_err());
            assert!(check(W, 1., bad).is_err());
        }
        for alpha_r in [1., 2.] {
            let runaway = check(EmirWire { alpha_r, ..W }, 1., 1.);
            assert_eq!(runaway, Err(IterationLimit));
        }
    }
}
