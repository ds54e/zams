//! Aggregation AMG for a single grounded passive RC block (G + a₀ C).
//!
//! Setup requires a connected symmetric conductance matrix with nonpositive
//! off-diagonals and a certifiable ground. It can conservatively reject an
//! SPD matrix outside this class. Only setup contracts the graph. Every RHS
//! starts from zero and uses the same symmetric V-cycle and reduction tree.
//! An unsuccessful solve leaves the caller's output untouched.

#![forbid(unsafe_code)]

use super::{
    all_finite, parallel_chunks, parallel_indexed_jobs, residual_row, two_sum, Matrix, INLINE_JOBS,
};

pub(crate) const MAX_WORKERS: usize = 20;
const DIRECT: usize = 64;
const UNASSIGNED: usize = usize::MAX;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmgError {
    InvalidInput,
    NonFinite,
    NotPositiveDefinite,
    Disconnected,
    Stagnation,
    IterationLimit,
    Worker,
}

use AmgError::*;
type Result<T> = std::result::Result<T, AmgError>;

impl std::fmt::Display for AmgError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            InvalidInput => "invalid AMG grid, stage or solver options",
            NonFinite => "non-finite AMG input or arithmetic",
            NotPositiveDefinite => "AMG could not establish positive definiteness",
            Disconnected => "AMG found an unreachable grid component",
            Stagnation => "AMG stagnated before certification",
            IterationLimit => "AMG iteration limit reached before certification",
            Worker => "AMG worker failed",
        })
    }
}

impl std::error::Error for AmgError {}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Report {
    pub(crate) iterations: usize,
    pub(crate) relative_l2: f64,
    /// Absolute worst current imbalance, in the units of the original RHS.
    pub(crate) kcl_inf: f64,
}

pub(crate) fn positive(v: f64) -> Result<f64> {
    if !v.is_finite() {
        Err(NonFinite)
    } else if v <= 0. {
        Err(NotPositiveDefinite)
    } else {
        Ok(v)
    }
}

/// Certify the form x'Ax = Σ g_ij (x_i-x_j)² + Σ s_i x_i². Merely
/// testing p'Ap cannot detect an unexcited nullspace or negative mode.
pub(crate) fn validate(a: &Matrix) -> Result<()> {
    certified_graph(a, None).map(drop)
}

// A single DC block must be connected. With explicit reference connections,
// allow several components, requiring a certified shunt in each one.
pub(crate) fn certified_graph(a: &Matrix, pads: Option<&[bool]>) -> Result<(Vec<usize>, Vec<f64>)> {
    let n = a.dim();
    if n == 0 || u32::try_from(n).is_err() || pads.is_some_and(|p| p.len() != n) {
        return Err(InvalidInput);
    }
    // Upper entries arrive in increasing source order in every target
    // row. Consume the matching lower entries once, skipping structural
    // zeros. Reuse these cursors as the connectivity queue.
    let mut queue = vec![0; n];
    let mut distance = vec![0.; n];
    let mut ground = 0.;
    let mut root = 0;
    let mut deficit = 0.;
    for i in 0..n {
        let row = a.row(i);
        let diag = positive(row.iter().find(|e| e.0 == i).map_or(0., |e| e.1))?;
        let mut sum = diag;
        let mut tail = 0.;
        let mut prev = None;
        for (slot, &(j, v)) in row.iter().enumerate() {
            if !v.is_finite() {
                return Err(NonFinite);
            }
            if j >= n || prev.is_some_and(|p| p >= j) {
                return Err(InvalidInput);
            }
            prev = Some(j);
            if j != i && v != 0. {
                if v > 0. {
                    return Err(InvalidInput);
                }
                if i < j {
                    let row = a.row(j);
                    let cursor = &mut queue[j];
                    while row.get(*cursor).is_some_and(|&(_, w)| w == 0.) {
                        *cursor += 1;
                    }
                    if row.get(*cursor) != Some(&(i, v)) {
                        return Err(InvalidInput);
                    }
                    *cursor += 1;
                } else if slot >= queue[i] {
                    return Err(InvalidInput);
                }
                let (s, low) = two_sum(sum, v);
                sum = s;
                if low != 0. {
                    tail = (tail + low).next_down();
                }
            }
        }
        // Lower bound on the effective shunt, including assembly roundoff.
        let shunt = (sum + tail).next_down();
        if !shunt.is_finite() {
            return Err(NonFinite);
        }
        if shunt > 32. * f64::EPSILON * diag && pads.is_none_or(|p| p[i]) {
            if pads.is_some() {
                distance[i] = shunt.recip().next_up();
            }
            if shunt > ground {
                ground = shunt;
                root = i;
            }
        }
        if shunt < 0. {
            deficit = (deficit - shunt).next_up();
        }
    }
    positive(ground)?;

    // Tiny negative row sums can occur even for a correctly stamped RC
    // mesh. Bound |x_i|² by the grounded tree energy times the resistance
    // on the path from ground to i (Cauchy-Schwarz).
    queue.clear();
    if pads.is_some() {
        queue.extend((0..n).filter(|&i| distance[i] != 0.));
    } else {
        distance[root] = ground.recip().next_up();
        queue.push(root);
    }
    let mut k = 0;
    while k < queue.len() {
        let i = queue[k];
        if !distance[i].is_finite() || distance[i] * deficit >= 1. {
            return Err(NotPositiveDefinite);
        }
        for &(j, v) in a.row(i) {
            if v < 0. && distance[j] == 0. {
                distance[j] = (distance[i] + (-v).recip().next_up()).next_up();
                queue.push(j);
            }
        }
        k += 1;
    }
    if queue.len() != n {
        return Err(Disconnected);
    }
    Ok((queue, distance))
}

/// Pair an unclaimed seed with its strongest available neighbour above
/// θ times its largest coupling. Equal weights favour the lowest column.
/// A stranded seed joins its strongest existing aggregate, so even a star
/// contracts and every level has at most half as many unknowns.
fn aggregate_into(a: &Matrix, theta: f64, group: &mut [usize]) -> usize {
    group.fill(UNASSIGNED);
    let mut count = 0;
    for i in 0..a.dim() {
        if group[i] != UNASSIGNED {
            continue;
        }
        let mut strongest = (0., i);
        let mut free = (0., i);
        for &(j, v) in a.row(i) {
            if -v > strongest.0 {
                strongest = (-v, j);
            }
            if -v > free.0 && group[j] == UNASSIGNED {
                free = (-v, j);
            }
        }
        if free.0 > 0. && free.0 >= theta * strongest.0 {
            group[i] = count;
            group[free.1] = count;
            count += 1;
        } else {
            group[i] = group[strongest.1];
        }
    }
    count
}

/// P has one unit entry per fine row. Sum each upper-triangle edge once
/// and mirror its contribution in the same order for bitwise symmetry.
fn galerkin(a: &Matrix, group: &[usize], n: usize) -> Result<Matrix> {
    // Each fine off-diagonal can produce at most one entry in its
    // aggregate's row. Reserve one extra slot for the coarse diagonal.
    let mut offsets = vec![0; n + 1];
    for (i, &u) in group.iter().enumerate() {
        offsets[u + 1] += a.row(i).len() - 1;
    }
    for i in 0..n {
        offsets[i + 1] += offsets[i] + 1;
    }
    let mut entries = vec![(0, 0.); offsets[n]];
    let mut cursor = offsets[..n].to_vec();
    let mut diagonal = vec![(0., 0.); n];
    for (i, &u) in group.iter().enumerate() {
        for &(j, v) in a.row(i) {
            let w = group[j];
            if u == w {
                // Both copies of an internal edge cancel against diagonals.
                let (sum, tail) = &mut diagonal[u];
                let (s, low) = two_sum(*sum, v);
                *sum = s;
                *tail += low;
            } else if i < j && v != 0. {
                entries[cursor[u]] = (w, v);
                cursor[u] += 1;
                entries[cursor[w]] = (u, v);
                cursor[w] += 1;
            }
        }
    }
    // Stable ordering retains the fine traversal order for equal columns
    // in both triangles. Compact in place, always behind unread entries.
    let mut dst = 0;
    for (i, (sum, tail)) in diagonal.into_iter().enumerate() {
        let start = offsets[i];
        let end = cursor[i];
        offsets[i] = dst;
        entries[end] = (i, positive(sum + tail)?);
        entries[start..=end].sort_by_key(|e| e.0);
        let mut last = UNASSIGNED;
        for k in start..=end {
            let (j, v) = entries[k];
            if j == last {
                entries[dst - 1].1 += v;
            } else {
                entries[dst] = (j, v);
                dst += 1;
                last = j;
            }
        }
    }
    entries.truncate(dst);
    offsets[n] = dst;
    Ok(Matrix {
        rows: Vec::new(),
        flat: Some(super::FlatRows {
            rank_stamp: Default::default(),
            offsets: offsets.into(),
            entries,
        }),
    })
}

pub(crate) struct Cholesky {
    lower: Vec<f64>,
}

impl Cholesky {
    pub(crate) fn factor(a: &Matrix) -> Result<Self> {
        let n = a.dim();
        let mut lower = vec![0.; n * n];
        for i in 0..n {
            for j in 0..=i {
                let mut v = a.get(i, j);
                for k in 0..j {
                    v -= lower[i * n + k] * lower[j * n + k];
                }
                lower[i * n + j] = if i == j {
                    positive(v)?.sqrt()
                } else {
                    v / lower[j * n + j]
                };
            }
        }
        Ok(Self { lower })
    }

    pub(crate) fn solve(&self, b: &[f64], x: &mut [f64]) {
        let n = b.len();
        for (i, row) in self.lower.chunks_exact(n).enumerate() {
            let mut s = b[i];
            for j in 0..i {
                s -= row[j] * x[j];
            }
            x[i] = s / row[i];
        }
        for (i, row) in self.lower.chunks_exact(n).enumerate().rev() {
            x[i] /= row[i];
            for j in 0..i {
                x[j] -= row[j] * x[i];
            }
        }
    }
}

// The lower triangle suffices for both sweeps and both transfers. Cache
// P's column for the far endpoint so neither sweep gathers a second map.
struct Edge {
    column: u32,
    group: u32,
    value: f64,
}

struct Level {
    // End of each strict lower row, and its reciprocal diagonal.
    diagonal: Vec<(usize, f64)>,
    edges: Vec<Edge>,
    rhs: Vec<f64>,
    correction: Vec<f64>,
}

impl Level {
    fn build(a: &Matrix, theta: f64, group: &mut [usize]) -> Result<(Self, Matrix)> {
        let n = aggregate_into(a, theta, group);
        let coarse = galerkin(a, group, n)?;
        let mut diagonal = Vec::with_capacity(a.dim());
        let mut edges = Vec::with_capacity((a.nnz() - a.dim()) / 2);
        for i in 0..a.dim() {
            for &(j, value) in a.row(i) {
                if j == i {
                    diagonal.push((edges.len(), positive(value.recip())?));
                    break;
                }
                if value != 0. {
                    edges.push(Edge {
                        column: j as u32,
                        group: group[j] as u32,
                        value,
                    });
                }
            }
        }
        let level = Self {
            diagonal,
            edges,
            rhs: vec![0.; n],
            correction: vec![0.; n],
        };
        Ok((level, coarse))
    }
}

/// Write A = D + L + Lᵀ. A forward Gauss-Seidel sweep from zero gives
/// (D+L)y = b. Fuse restriction of b-Ay = -Lᵀy into that sweep.
fn cycle(levels: &mut [Level], last: &Cholesky, b: &[f64], x: &mut [f64]) {
    let Some((level, rest)) = levels.split_first_mut() else {
        last.solve(b, x);
        return;
    };
    level.rhs.fill(0.);
    // The most recent solution is often the last lower neighbour on
    // a mesh. Forward it directly across this dependency when present.
    let mut prev = 0.;
    let mut start = 0;
    for (i, &(end, inv)) in level.diagonal.iter().enumerate() {
        let row = &level.edges[start..end];
        let mut s = b[i];
        if let Some((last, rest)) = row.split_last() {
            for e in rest {
                s -= e.value * x[e.column as usize];
            }
            let j = last.column as usize;
            s -= last.value * if j + 1 == i { prev } else { x[j] };
        }
        let y = s * inv;
        prev = y;
        x[i] = y;
        for e in row {
            level.rhs[e.group as usize] -= e.value * y;
        }
        start = end;
    }
    cycle(rest, last, &level.rhs, &mut level.correction);

    // Reverse Gauss-Seidel from y + P c solves
    // (D+Lᵀ)x = b - L(y+P c) = D y - L P c. Apply each upper entry by
    // scattering its transpose to a yet-unvisited row. The two sweeps
    // are adjoints, giving an SPD cycle for positive D and SPD coarse solve.
    // A scatter to i-1 can go directly to the next iteration. Its
    // diagonal scaling still precedes that row's own correction.
    let mut pending = None;
    for (i, &(end, inv)) in level.diagonal.iter().enumerate().rev() {
        let start = if i == 0 { 0 } else { level.diagonal[i - 1].0 };
        let row = &level.edges[start..end];
        let mut s = 0.;
        for e in row {
            s -= e.value * level.correction[e.group as usize];
        }
        let mut y = x[i];
        if let Some(v) = pending.take() {
            y -= v * inv;
        }
        let xi = y + inv * s;
        x[i] = xi;
        let scatter =
            if let Some((e, rest)) = row.split_last().filter(|(e, _)| e.column as usize + 1 == i) {
                pending = Some(e.value * xi);
                rest
            } else {
                row
            };
        for e in scatter {
            let j = e.column as usize;
            x[j] -= e.value * xi * level.diagonal[j].1;
        }
    }
}

// Leaves and joins depend only on the vector length, never on a worker ID.
// Eight independent accumulators allow SIMD without reassociation.
pub(crate) fn dot(x: &[f64], y: &[f64]) -> f64 {
    if x.len() > 256 {
        let mid = x.len() / 2;
        return dot(&x[..mid], &y[..mid]) + dot(&x[mid..], &y[mid..]);
    }
    let (a, u) = x.as_chunks::<8>();
    let (b, v) = y.as_chunks::<8>();
    let mut sums = [0.; 8];
    for (a, b) in a.iter().zip(b) {
        for j in 0..8 {
            sums[j] += a[j] * b[j];
        }
    }
    for (j, (&a, &b)) in u.iter().zip(v).enumerate() {
        sums[j] += a * b;
    }
    let [a, b, c, d, e, f, g, h] = sums;
    ((a + b) + (c + d)) + ((e + f) + (g + h))
}

// Keep the products in row order within each leaf and pair adjacent leaves
// at each join. A different worker budget changes only who writes each slot.
fn reduce<I: ExactSizeIterator>(
    jobs: I,
    workers: usize,
    op: impl Fn(usize, I::Item) -> f64 + Sync,
) -> Result<f64>
where
    I::Item: Send,
{
    let mut partials = [0.; INLINE_JOBS];
    let tree = &mut partials[..jobs.len()];
    parallel_indexed_jobs(jobs.zip(&mut *tree), workers, |index, (part, slot)| {
        *slot = op(index, part);
        Ok(())
    })
    .map_err(|_| Worker)?;
    let mut stride = 1;
    while stride < tree.len() {
        for i in (stride..tree.len()).step_by(2 * stride) {
            tree[i - stride] += tree[i];
        }
        stride *= 2;
    }
    Ok(tree[0])
}

fn peak(x: &[f64]) -> f64 {
    x.iter().fold(0_f64, |m, v| m.max(v.abs()))
}

pub(crate) fn norms(x: &[f64]) -> Result<(f64, f64)> {
    if !all_finite(x) {
        return Err(NonFinite);
    }
    let peak = peak(x);
    if peak == 0. {
        return Ok((0., 0.));
    }
    let squared = dot(x, x);
    let norm = if squared.is_normal() {
        squared.sqrt()
    } else {
        // Avoid accepting an underflowed zero or an infinite denominator.
        let sum = x.iter().map(|&v| (v / peak).powi(2)).sum::<f64>();
        peak * sum.sqrt()
    };
    Ok((positive(norm)?, peak))
}

pub(crate) struct AmgPcg<'a> {
    a: &'a Matrix,
    levels: Vec<Level>,
    last: Cholesky,
    workers: usize,
    trial: Vec<f64>,
    r: Vec<f64>,
    z: Vec<f64>,
    p: Vec<f64>,
    ap: Vec<f64>,
}

// Stay in the pool's inline job storage, including on very large grids.
fn chunk(n: usize) -> usize {
    n.div_ceil(INLINE_JOBS).max(384)
}

impl<'a> AmgPcg<'a> {
    /// Build and reuse on the same thread, as with the linear worker pool.
    pub(crate) fn build(a: &'a Matrix, theta: f64, workers: usize) -> Result<Self> {
        if !(0.0..=1.0).contains(&theta) || !(1..=MAX_WORKERS).contains(&workers) {
            return Err(InvalidInput);
        }
        let (mut group, mut ap) = certified_graph(a, None)?;
        let n = a.dim();
        let mut levels = Vec::new();
        let mut coarse = None;
        let last = loop {
            let current = coarse.as_ref().unwrap_or(a);
            if current.dim() <= DIRECT {
                break Cholesky::factor(current)?;
            }
            let (level, next) = Level::build(current, theta, &mut group[..current.dim()])?;
            levels.push(level);
            coarse = Some(next);
        };
        // Provision the caller's pool and reusable job descriptors at setup.
        let workers = super::workers_for(workers, n, chunk(n));
        if workers > 1 {
            parallel_chunks(&mut ap, chunk(n), workers, |_, _| {}).map_err(|_| Worker)?;
        }
        Ok(Self {
            a,
            levels,
            last,
            workers,
            ap,
            trial: vec![0.; n],
            r: vec![0.; n],
            z: vec![0.; n],
            p: vec![0.; n],
        })
    }

    /// Check b-Ax using both compensated arithmetic and the caller's usual
    /// sparse product. Restore the compensated residual for a possible restart.
    fn certify(
        &mut self,
        b: &[f64],
        scale: (f64, f64),
        tol: f64,
        iterations: usize,
    ) -> Result<Option<Report>> {
        let a = self.a;
        let x = &self.trial;
        let size = chunk(b.len());
        let jobs = self.r.chunks_mut(size).zip(self.ap.chunks_mut(size));
        parallel_indexed_jobs(jobs, self.workers, |k, (r, plain)| {
            for (j, (ri, pi)) in r.iter_mut().zip(plain).enumerate() {
                let i = k * size + j;
                (*ri, _, _, *pi) = residual_row::<true>(a.row(i).iter().copied(), x, b[i]);
            }
            Ok(())
        })
        .map_err(|_| Worker)?;
        let (l2, inf) = norms(&self.r)?;
        let (plain_l2, plain_inf) = norms(&self.ap)?;
        let relative_l2 = l2.max(plain_l2) / scale.0;
        let kcl_inf = inf.max(plain_inf);
        Ok(
            (relative_l2 <= tol && kcl_inf / scale.1 <= tol).then_some(Report {
                iterations,
                relative_l2,
                kcl_inf,
            }),
        )
    }

    /// Require both ||b-Ax||₂ / ||b||₂ and ||b-Ax||∞ / ||b||∞ ≤ tol.
    pub(crate) fn solve_into(
        &mut self,
        b: &[f64],
        x: &mut [f64],
        tol: f64,
        limit: usize,
    ) -> Result<Report> {
        let n = self.a.dim();
        if b.len() != n || x.len() != n || !(tol > 0. && tol < 1.) || limit == 0 {
            return Err(InvalidInput);
        }
        let scale = norms(b)?;
        if scale.1 == 0. {
            x.fill(0.);
            return Ok(Report {
                iterations: 0,
                relative_l2: 0.,
                kcl_inf: 0.,
            });
        }
        self.trial.fill(0.);
        self.r.copy_from_slice(b);
        let mut previous = None;
        let size = chunk(n);
        // Keep the same reduction leaves. Cheap vector passes need
        // more work per helper than a sparse product.
        let vector_workers = super::workers_for(self.workers, n, 8192);
        for iteration in 1..=limit {
            cycle(&mut self.levels, &self.last, &self.r, &mut self.z);
            let parts = self.r.chunks(size).zip(self.z.chunks(size));
            let rho = positive(reduce(parts, vector_workers, |_, (r, z)| dot(r, z))?)?;
            if let Some(old) = previous {
                let beta = positive(rho / old)?;
                for (p, z) in self.p.iter_mut().zip(&self.z) {
                    *p = z + beta * *p;
                }
            } else {
                // The next cycle overwrites z, even on a restart.
                std::mem::swap(&mut self.p, &mut self.z);
            }
            let p = &self.p;
            let a = self.a;
            let parts = self.ap.chunks_mut(size).zip(p.chunks(size));
            let curvature = positive(reduce(parts, self.workers, |k, (out, pk)| {
                for (i, v) in out.iter_mut().enumerate() {
                    // Unroll the common five- and seven-point stencils
                    // without changing the order of the CSR sum.
                    let row = a.row(k * size + i);
                    let term = |&(j, a): &(usize, f64)| a * p[j];
                    *v = match row {
                        [a, b, c, d, e] => term(a) + term(b) + term(c) + term(d) + term(e),
                        [a, b, c, d, e, f, g] => {
                            term(a) + term(b) + term(c) + term(d) + term(e) + term(f) + term(g)
                        }
                        _ => row.iter().map(term).sum(),
                    };
                }
                dot(pk, out)
            })?)?;
            let alpha = positive(rho / curvature)?;
            let mut changed = [false; INLINE_JOBS];
            let updates = self.trial.chunks_mut(size).zip(self.r.chunks_mut(size));
            let steps = p.chunks(size).zip(self.ap.chunks(size));
            let parts = updates.zip(steps).zip(&mut changed);
            let residual = reduce(parts, vector_workers, |_, (((x, r), (p, ap)), moved)| {
                let mut any = false;
                for ((xi, ri), (pi, api)) in x.iter_mut().zip(&mut *r).zip(p.iter().zip(ap)) {
                    let next = *xi + alpha * pi;
                    any |= next != *xi;
                    *xi = next;
                    *ri -= alpha * api;
                }
                *moved = any;
                dot(r, r)
            })?
            .sqrt();
            if !residual.is_finite() {
                return Err(NonFinite);
            }
            // CG's Euclidean residual can increase for many iterations.
            // Check whether the step actually changes a representable value.
            let stalled = !changed.contains(&true);
            // A failed certificate replaces r and discards conjugacy. Check
            // the local imbalance too, scanning only once L2 is small.
            let ready = residual / scale.0 <= tol && peak(&self.r) / scale.1 <= tol;
            if iteration == limit || stalled || ready {
                if let Some(report) = self.certify(b, scale, tol, iteration)? {
                    x.copy_from_slice(&self.trial);
                    return Ok(report);
                }
                // A fresh direction from the true residual that cannot
                // change any coordinate would exactly repeat after restart.
                if stalled && previous.is_none() {
                    return Err(Stagnation);
                }
                previous = None;
            } else {
                previous = Some(rho);
            }
        }
        Err(IterationLimit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::workspace_tests::ALLOCATIONS;
    use crate::linear::SparseFactor;
    use std::time::{Duration, Instant};

    const TOL: f64 = 1e-12;
    const THETA: f64 = 0.25;

    fn aggregate(a: &Matrix, theta: f64) -> (Vec<usize>, usize) {
        let mut group = vec![0; a.dim()];
        let n = aggregate_into(a, theta, &mut group);
        (group, n)
    }

    fn branch(a: &mut Matrix, i: usize, j: usize, g: f64) {
        a.add(i, i, g);
        a.add(j, j, g);
        a.add(i, j, -g);
        a.add(j, i, -g);
    }

    // Alternating preferred metal directions, periodic top-layer supply
    // taps, three via resistances, and backward Euler C/dt to the reference.
    fn mesh(nx: usize, ny: usize, nz: usize, shunt: f64) -> Matrix {
        let mut a = Matrix::new(nx * ny * nz);
        for z in 0..nz {
            let (gx, gy) = if z % 2 == 0 { (1., 0.125) } else { (0.125, 1.) };
            for y in 0..ny {
                for x in 0..nx {
                    let i = (z * ny + y) * nx + x;
                    if x > 0 {
                        branch(&mut a, i, i - 1, gx);
                    }
                    if y > 0 {
                        branch(&mut a, i, i - nx, gy);
                    }
                    if z > 0 {
                        let via = [0.0625, 1e-3, 1e-6][(x + 2 * y + z) % 3];
                        branch(&mut a, i, i - nx * ny, via);
                    }
                    if z == nz - 1 && x % 8 == 0 && y % 8 == 0 {
                        a.add(i, i, 1.);
                    }
                    a.add(i, i, shunt);
                }
            }
        }
        a.freeze();
        a
    }

    fn load(n: usize, step: usize) -> Vec<f64> {
        (0..n)
            .map(|i| {
                let v = ((i + step * n) as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
                0.25 + 0.75 * ((v ^ (v >> 31)) as u32 as f64 / u32::MAX as f64)
            })
            .collect()
    }

    fn check(a: &Matrix, b: &[f64], x: &[f64]) {
        let ax = a.product(x);
        let mut err = 0.;
        let mut ref2 = 0.;
        let mut peak = 0_f64;
        for (&v, &rhs) in ax.iter().zip(b) {
            err += (v - rhs).powi(2);
            ref2 += rhs * rhs;
            peak = peak.max((v - rhs).abs());
        }
        assert!((err / ref2).sqrt() <= TOL);
        assert!(peak <= TOL * b.iter().fold(0_f64, |m, v| m.max(v.abs())));
    }

    fn measured_solve(s: &mut AmgPcg<'_>, b: &[f64], x: &mut [f64]) -> (Report, Duration) {
        ALLOCATIONS.set(Some(0));
        let start = Instant::now();
        let result = s.solve_into(b, x, TOL, 100);
        let elapsed = start.elapsed();
        assert_eq!(ALLOCATIONS.take(), Some(0));
        let report = result.unwrap();
        check(s.a, b, x);
        assert!(report.relative_l2 <= TOL);
        assert!(report.kcl_inf <= TOL * b.iter().fold(0_f64, |m, v| m.max(v.abs())));
        (report, elapsed)
    }

    #[test]
    fn heavy_edges_threshold_ties_and_star() {
        let mut a = Matrix::new(4);
        branch(&mut a, 0, 2, 8.);
        branch(&mut a, 0, 1, 8.);
        branch(&mut a, 2, 3, 1.);
        assert_eq!(aggregate(&a, 0.125), (vec![0, 0, 1, 1], 2));
        assert_eq!(aggregate(&a, THETA), (vec![0, 0, 0, 0], 1));

        let mut a = Matrix::new(129);
        for i in 1..129 {
            branch(&mut a, 0, i, 1.);
        }
        a.add(0, 0, 1.);
        let mut solver = AmgPcg::build(&a, THETA, 1).unwrap();
        assert_eq!(solver.levels.len(), 1);
        assert_eq!(solver.last.lower, [1.]);
        let mut x = [0.; 129];
        solver.solve_into(&[1.; 129], &mut x, TOL, 30).unwrap();
        assert!((x[0] - 129.).abs() < 1e-10);
        assert!(x[1..].iter().all(|v| (v - 130.).abs() < 1e-10));
    }

    #[test]
    fn galerkin_identity_and_symmetric_positive_cycle() {
        let a = mesh(17, 13, 5, 0.);
        let mut s = AmgPcg::build(&a, THETA, 1).unwrap();
        let mut fine = a.clone();
        for level in &s.levels {
            let (group, n) = aggregate(&fine, THETA);
            assert_eq!(n, level.rhs.len());
            let ac = galerkin(&fine, &group, n).unwrap();
            assert!(2 * ac.dim() <= fine.dim());
            let v = load(ac.dim(), 1);
            let pv = group.iter().map(|&g| v[g]).collect::<Vec<_>>();
            let mut reference = vec![0.; ac.dim()];
            for (&g, y) in group.iter().zip(fine.product(&pv)) {
                reference[g] += y;
            }
            for (i, y) in ac.product(&v).into_iter().enumerate() {
                assert!((y - reference[i]).abs() < 1e-12);
                for &(j, value) in ac.row(i) {
                    assert_eq!(value.to_bits(), ac.get(j, i).to_bits());
                }
            }
            fine = ac;
        }
        assert!(fine.dim() <= DIRECT);
        let u = load(a.dim(), 0);
        let v = load(a.dim(), 2);
        let mut bu = vec![f64::NAN; a.dim()];
        let mut bv = bu.clone();
        cycle(&mut s.levels, &s.last, &u, &mut bu);
        cycle(&mut s.levels, &s.last, &v, &mut bv);
        let uv = dot(&u, &bv);
        assert!((uv - dot(&v, &bu)).abs() <= 1e-13 * uv.abs());
        assert!(dot(&u, &bu) > 0. && dot(&v, &bv) > 0.);
    }

    #[test]
    fn exact_coarse_solve_and_reused_scratch_match_direct() {
        for a in [mesh(4, 4, 4, 0.25), mesh(10, 11, 3, 1. / 64.)] {
            let n = a.dim();
            let mut s = AmgPcg::build(&a, THETA, 4).unwrap();
            let mut lu = SparseFactor::analyze(&a).unwrap();
            lu.factor(&a).unwrap();
            let mut x = vec![f64::NAN; n];
            let mut work = vec![0.; n];
            for step in 0..10 {
                let mut b = load(n, step);
                for value in &mut b {
                    *value -= 0.5;
                }
                let (report, _) = measured_solve(&mut s, &b, &mut x);
                if n <= DIRECT {
                    assert_eq!(report.iterations, 1);
                }
                lu.solve(&mut b, &mut work);
                assert!(x.iter().zip(b).all(|(v, w)| (v - w).abs() < 1e-10));
            }
            let report = s.solve_into(&vec![0.; n], &mut x, TOL, 1).unwrap();
            assert_eq!(report.iterations, 0);
            assert!(x.iter().all(|v| *v == 0.));
        }
    }

    #[test]
    fn rejects_non_spd_floating_and_disconnected_before_any_rhs() {
        let rejected = |a: &Matrix| AmgPcg::build(a, THETA, 1).err().unwrap();
        assert_eq!(rejected(&Matrix::new(0)), InvalidInput);
        let mut a = Matrix::new(2);
        branch(&mut a, 0, 1, 1.);
        assert_eq!(rejected(&a), NotPositiveDefinite);
        a.add(0, 0, 1.);
        a.add(1, 1, -0.75); // Positive diagonals, negative determinant.
        assert_eq!(rejected(&a), NotPositiveDefinite);
        a.add(1, 1, -1.);
        assert_eq!(rejected(&a), NotPositiveDefinite);
        let mut islands = Matrix::new(4);
        branch(&mut islands, 0, 1, 2.);
        branch(&mut islands, 2, 3, 3.);
        islands.add(1, 1, 1.);
        assert_eq!(rejected(&islands), Disconnected);
        islands.add(3, 3, 1.);
        islands.add(1, 2, -1.);
        islands.add(1, 2, 1.); // A cancelled structural entry is no bridge.
        assert_eq!(rejected(&islands), Disconnected);
        islands.add(1, 2, -1.);
        assert_eq!(rejected(&islands), InvalidInput);
        islands.add(2, 1, f64::NAN);
        assert!(AmgPcg::build(&islands, THETA, 1).is_err());
        let mut malformed = Matrix::new(1);
        malformed.add(0, 0, 1.);
        malformed.add(0, 1, -1.);
        assert_eq!(rejected(&malformed), InvalidInput);
    }

    #[test]
    fn interleaved_aggregates_keep_duplicate_edge_order() {
        let mut a = Matrix::new(64);
        let group: Vec<_> = (0..64).map(|i| i % 3).collect();
        for i in 0..63 {
            // Each half-ulp rounds away individually after the first
            // unit edge. Combining small edges first would change it.
            branch(&mut a, i, i + 1, if i < 3 { 1. } else { f64::EPSILON / 2. });
            a.add(i, i, 1.);
        }
        let coarse = galerkin(&a, &group, 3).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                if i != j {
                    assert_eq!(coarse.get(i, j).to_bits(), (-1_f64).to_bits());
                }
            }
        }
    }

    #[test]
    fn singleton_reuse_and_unmatched_lower_edge() {
        let mut a = Matrix::new(1);
        a.add(0, 0, 4.);
        for workers in [1, 4, 8] {
            let mut s = AmgPcg::build(&a, THETA, workers).unwrap();
            let mut x = [7.];
            assert_eq!(
                s.solve_into(&[f64::INFINITY], &mut x, TOL, 1),
                Err(NonFinite)
            );
            assert_eq!(x, [7.]);
            assert_eq!(s.solve_into(&[-0.], &mut x, TOL, 1).unwrap().iterations, 0);
            assert_eq!(x[0].to_bits(), 0);
            assert_eq!(s.solve_into(&[-3.], &mut x, TOL, 1).unwrap().iterations, 1);
            assert_eq!(x, [-0.75]);
        }

        let mut a = Matrix::new(3);
        branch(&mut a, 0, 1, 1.);
        branch(&mut a, 1, 2, 1.);
        a.add(0, 0, 2.);
        a.add(2, 0, -0.5);
        assert_eq!(validate(&a), Err(InvalidInput));
        a.add(2, 0, 0.5);
        assert_eq!(validate(&a), Ok(()));
    }

    #[test]
    fn fails_closed_on_invalid_data_limit_and_stagnation() {
        let a = mesh(6, 6, 3, 1. / 64.);
        assert!(AmgPcg::build(&a, f64::NAN, 1).is_err());
        assert!(AmgPcg::build(&a, THETA, 0).is_err());
        let mut s = AmgPcg::build(&a, THETA, 1).unwrap();
        let mut x = vec![-7.; a.dim()];
        let mut b = load(a.dim(), 0);
        assert_eq!(s.solve_into(&b, &mut x, TOL, 1), Err(IterationLimit));
        assert_eq!(s.solve_into(&b, &mut x, TOL, 0), Err(InvalidInput));
        assert_eq!(s.solve_into(&b, &mut x, f64::NAN, 1), Err(InvalidInput));
        assert_eq!(s.solve_into(&b[1..], &mut x, TOL, 1), Err(InvalidInput));
        assert_eq!(s.solve_into(&b, &mut x[1..], TOL, 1), Err(InvalidInput));
        for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            b[1] = invalid;
            assert_eq!(s.solve_into(&b, &mut x, TOL, 30), Err(NonFinite));
        }
        assert!(x.iter().all(|&v| v == -7.));
        measured_solve(&mut s, &load(a.dim(), 0), &mut x);

        // Plain arithmetic rounds 3 * (1/3) to 1. The compensated
        // certificate must catch the unrepresentable requested accuracy.
        let mut a = Matrix::new(1);
        a.add(0, 0, 3.);
        let mut s = AmgPcg::build(&a, THETA, 1).unwrap();
        let mut x = [7.];
        assert_eq!(s.solve_into(&[1.], &mut x, 1e-20, 100), Err(Stagnation));
        assert_eq!(x, [7.]);
    }

    #[test]
    fn nonmonotone_residual_on_single_ended_feeder() {
        // With only one path to ground the two-norm can stay above its
        // initial value for many steps while the voltages keep improving.
        let n = 4097;
        let mut a = Matrix::new(n);
        a.add(0, 0, 1.);
        for i in 1..n {
            branch(&mut a, i - 1, i, 1.);
        }
        let mut s = AmgPcg::build(&a, THETA, 1).unwrap();
        let mut x = vec![0.; n];
        let report = s.solve_into(&vec![1.; n], &mut x, 1e-7, 200).unwrap();
        eprintln!("single-ended feeder {report:?}");
        assert!(report.iterations <= 100, "{report:?}");
        assert!(a.product(&x).iter().all(|v| (v - 1.).abs() <= 1e-7));
        assert!((x[0] - n as f64).abs() <= 1e-7 * n as f64);
    }

    #[test]
    fn negative_curvature_and_local_kcl_violation_cannot_pass() {
        let a = mesh(4, 4, 4, 1.);
        let mut s = AmgPcg::build(&a, THETA, 1).unwrap();
        let mut b = a.product(&[1.; 64]);
        s.trial.fill(1.);
        b[0] += 4e-6; // Relative L2 below 1e-6, worst node above it.
        assert!(s
            .certify(&b, norms(&b).unwrap(), 1e-6, 1)
            .unwrap()
            .is_none());
        // Exercise the runtime curvature check independently of setup
        // by injecting a negative operator after building the preconditioner.
        let mut negative = Matrix::new(64);
        for i in 0..64 {
            negative.add(i, i, -1.);
        }
        s.a = &negative;
        let mut x = [9.; 64];
        assert_eq!(s.solve_into(&b, &mut x, TOL, 30), Err(NotPositiveDefinite));
        assert_eq!(x, [9.; 64]);
    }

    fn compare_workers(a: &Matrix, case: &str) -> usize {
        let n = a.dim();
        let b = load(n, 0);
        let mut x = vec![0.; n];
        let mut reference: Option<(Report, Vec<f64>)> = None;
        for workers in [1, 4, 8, 20] {
            let t = Instant::now();
            let mut s = AmgPcg::build(a, THETA, workers).unwrap();
            let build = t.elapsed();
            assert_eq!(s.workers, workers);
            let (report, time) = measured_solve(&mut s, &b, &mut x);
            eprintln!(
                "{case} n={n} workers={workers} bytes={} setup={build:?} solve={time:?} {report:?}",
                storage(&s)
            );
            assert!(report.iterations <= 30);
            if let Some((expected, y)) = &reference {
                assert_eq!(report.iterations, expected.iterations);
                assert_eq!(report.relative_l2.to_bits(), expected.relative_l2.to_bits());
                assert_eq!(report.kcl_inf.to_bits(), expected.kcl_inf.to_bits());
                assert!(x.iter().zip(y).all(|(v, w)| v.to_bits() == w.to_bits()));
            } else {
                reference = Some((report, x.clone()));
            }
        }
        reference.unwrap().0.iterations
    }

    fn grid_pair(nx: usize, ny: usize) -> [usize; 2] {
        let rc = compare_workers(&mesh(nx, ny, 10, 1. / 64.), "RC");
        // DC has no capacitive shunt. Supply pillars contact all ten
        // layers at the same eight-site pitch as the top-layer taps.
        let mut dc = mesh(nx, ny, 10, 0.);
        for z in 0..9 {
            for y in (0..ny).step_by(8) {
                for x in (0..nx).step_by(8) {
                    let i = (z * ny + y) * nx + x;
                    dc.add(i, i, 1.);
                }
            }
        }
        [rc, compare_workers(&dc, "DC")]
    }

    #[test]
    fn ten_thousand_node_worker_bits_and_allocations() {
        grid_pair(25, 40);
    }

    #[test]
    #[ignore = "release 3D grid scaling and bitwise worker comparison"]
    fn large_grid_scaling() {
        let small = grid_pair(25, 40);
        for (nx, ny) in [(50, 100), (100, 100)] {
            let counts = grid_pair(nx, ny);
            for (k, base) in counts.into_iter().zip(small) {
                assert!(k.abs_diff(base) <= 3);
            }
        }
        let k = compare_workers(&mesh(200, 250, 10, 1. / 64.), "RC");
        assert!(k.abs_diff(small[0]) <= 3);
    }

    // Retained solver data, excluding the common matrix, caller buffers,
    // transient setup storage and the thread pool. Use capacities throughout.
    fn storage(s: &AmgPcg<'_>) -> usize {
        let mut bytes =
            size_of_val(s) + s.last.lower.capacity() * 8 + s.levels.capacity() * size_of::<Level>();
        for v in [&s.ap, &s.p, &s.r, &s.z, &s.trial] {
            bytes += v.capacity() * 8;
        }
        for l in &s.levels {
            bytes += l.edges.capacity() * size_of::<Edge>()
                + l.diagonal.capacity() * size_of::<(usize, f64)>()
                + (l.rhs.capacity() + l.correction.capacity()) * 8;
        }
        bytes
    }

    // Single worker on both sides. Measure the first RHS including all
    // analysis and factorization, then reuse both solvers for the same loads.
    fn compare_lu(a: Matrix, steps: usize) {
        let n = a.dim();
        let mut x = vec![0.; n];
        let mut work = vec![0.; n];
        let t = Instant::now();
        let mut s = AmgPcg::build(&a, THETA, 1).unwrap();
        let setup = t.elapsed();
        let bytes = storage(&s);
        let mut total = Duration::ZERO;
        let mut first = Duration::ZERO;
        for step in 0..steps {
            let b = load(n, step);
            let (report, elapsed) = measured_solve(&mut s, &b, &mut x);
            if step == 0 {
                first = elapsed;
            }
            total += elapsed;
            assert!(report.iterations <= 30);
            eprintln!("AMG n={n} step={step} solve={elapsed:?} {report:?}");
        }
        let amortized = (setup + total) / steps as u32;
        eprintln!("AMG bytes={bytes} setup={setup:?} solves={total:?} amortized={amortized:?}");

        let t = Instant::now();
        let mut lu = SparseFactor::analyze(&a).unwrap();
        let analyze = t.elapsed();
        eprintln!("LU analyze={analyze:?}");
        let t = Instant::now();
        lu.factor(&a).unwrap();
        let factor = t.elapsed();
        let stats = lu.stats();
        // Lower bound for LU: even just the numeric factor slots (diagonal
        // counted once) omit indices, symbolic maps and all work arrays.
        let slots = stats.nnz_l + stats.nnz_u + stats.nnz_off_block - n;
        let lu_bytes = slots * size_of::<f64>();
        eprintln!("LU factor={factor:?} slots={slots} values_bytes={lu_bytes}");
        let mut raw = Duration::ZERO;
        let mut certified = Duration::ZERO;
        let mut corrections = 0;
        for step in 0..steps {
            let b = load(n, step);
            // Share only the certificate and its scratch. Time the bare
            // substitutions separately from any required refinement.
            let start = Instant::now();
            let scale = norms(&b).unwrap();
            s.trial.copy_from_slice(&b);
            let t = Instant::now();
            lu.solve(&mut s.trial, &mut work);
            let solve = t.elapsed();
            raw += solve;
            if s.certify(&b, scale, TOL, 0).unwrap().is_none() {
                lu.solve(&mut s.r, &mut work);
                for (v, delta) in s.trial.iter_mut().zip(&s.r) {
                    *v += delta;
                }
                corrections += 1;
                assert!(s.certify(&b, scale, TOL, 1).unwrap().is_some());
            }
            certified += start.elapsed();
            check(&a, &b, &s.trial);
            if step == 0 {
                // Even omit LU's checks and refinement from the cold ratio.
                let cold = (analyze + factor + solve).as_secs_f64() / (setup + first).as_secs_f64();
                eprintln!("LU first_substitution={solve:?} cold_speedup={cold:.2}x");
                assert!(cold >= 5.);
            }
        }
        let speedup = (analyze + factor + certified).as_secs_f64() / (setup + total).as_secs_f64();
        eprintln!("LU steps={steps} raw={raw:?} corrections={corrections} certified={certified:?} total_speedup={speedup:.2}x");
        assert!(lu_bytes > 5 * bytes);
        assert!(speedup >= 5.);
    }

    #[test]
    #[ignore = "release 50k sparse LU comparison and 10 transient loads"]
    fn large_grid_lu_and_reuse() {
        compare_lu(mesh(50, 100, 10, 1. / 64.), 10);
    }

    #[test]
    #[ignore = "release 100k thick 3D grid, large direct factor and long runtime"]
    fn large_grid_thick_lu() {
        compare_lu(mesh(50, 50, 40, 1. / 64.), 3);
    }
}
