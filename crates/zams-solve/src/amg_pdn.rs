//! Aggregation AMG for a fixed nodal power grid or substrate stamp `G + α C`.
//!
//! Build one [AmgHierarchy] per matrix and reuse it across stimuli. The
//! original matrix stays borrowed for every PCG product and certificate.
//! Only the independent right-hand sides are scheduled in parallel.

use crate::{
    error,
    linear::{
        all_finite,
        amg_pcg::{certified_graph, dot, Cholesky},
        residual_row, two_sum, Matrix,
    },
    sparse_lu::ldl,
    BranchPool, Result,
};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

const DIRECT: usize = 64;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Aggregation {
    /// One damped Jacobi step on the aggregate indicators where fill permits.
    #[default]
    Smoothed,
    /// Piecewise constant interpolation at every level.
    Unsmoothed,
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Tolerance on the normwise scaled backward error.
    pub tol: f64,
    pub max_iters: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tol: 1e-12,
            max_iters: 100,
        }
    }
}

impl Options {
    fn validate(self) -> Result<()> {
        if self.max_iters == 0 || !self.tol.is_finite() || self.tol <= 0. {
            return Err(error("invalid AMG-PCG tolerance or iteration limit"));
        }
        Ok(())
    }
}

#[derive(Debug)]
pub struct Solution {
    pub x: Vec<f64>,
    pub iterations: usize,
    /// ||b - Ax||∞ / (||A||∞ ||x||∞ + ||b||∞), zero for the homogeneous solve.
    pub backward_error: f64,
}

#[derive(Debug)]
pub struct Sweep {
    /// In stimulus order, independent of the worker count.
    pub solutions: Vec<Solution>,
    pub levels: usize,
    pub operator_complexity: f64,
    pub max_backward_error: f64,
    pub sha256: String,
}

struct Level {
    sweeps: usize,
    inv_diag: Vec<f64>,
    p: Matrix,
    coarse: Matrix,
}

/// Shared read-only hierarchy, including the factor of the last operator.
pub struct AmgHierarchy<'a> {
    fine: &'a Matrix,
    norm: f64,
    levels: Vec<Level>,
    factor: Cholesky,
    complexity: f64,
}

fn positive(v: f64) -> Result<f64> {
    if !v.is_finite() || v <= 0. {
        return Err(error("nonpositive or nonfinite AMG-PCG pivot or curvature"));
    }
    Ok(v)
}

// A positive diagonal and positive curvature along one Krylov trajectory
// cannot exclude a negative eigenvalue in an unexcited subspace.
fn validate(a: &Matrix) -> Result<(f64, usize)> {
    let n = a.dim();
    if n == 0 {
        return Err(error("empty AMG matrix"));
    }
    let mut norm = 0_f64;
    let mut nnz = 0;
    for i in 0..n {
        positive(a.get(i, i))?;
        let mut sum = 0.;
        for &(j, v) in a.row(i) {
            if j >= n || !v.is_finite() || v != a.get(j, i) {
                return Err(error("AMG requires a finite symmetric matrix"));
            }
            sum += v.abs();
            nnz += usize::from(v != 0.);
        }
        norm = norm.max(positive(sum)?);
    }
    // Linear-time energy certificate for grounded RC components. For more
    // general SPD stamps check sparse LDLᵀ pivots once, discarding the factor.
    if certified_graph(a, Some(&vec![true; n])).is_err()
        && ldl::Plan::build(a, Vec::new())?
            .and_then(|plan| plan.factor(a, Vec::new()))
            .is_none()
    {
        return Err(error("AMG matrix is singular or not positive definite"));
    }
    Ok((norm, nnz))
}

// Visit seeds and their neighbours in index order. An edge is strong if
// its magnitude is at least a quarter of the strongest edge at the seed.
// Two passes use the *sum* of connections between pairs on the second
// pass, forming 2x2 aggregates on a uniform sheet without coordinates.
fn pair(a: &Matrix) -> (Vec<usize>, usize) {
    let mut group = vec![usize::MAX; a.dim()];
    let mut count = 0;
    for i in 0..a.dim() {
        if group[i] != usize::MAX {
            continue;
        }
        let mut peak = 0_f64;
        let mut best = 0.;
        let mut partner = i;
        for &(j, v) in a.row(i) {
            if i != j {
                peak = peak.max(v.abs());
                if group[j] == usize::MAX && v.abs() > best {
                    best = v.abs();
                    partner = j;
                }
            }
        }
        group[i] = count;
        if best >= 0.25 * peak {
            group[partner] = count;
        }
        count += 1;
    }
    // Independent nodes and stars can leave almost every seed unmatched.
    // Pair whole aggregates in order to guarantee geometric contraction.
    if count > 3 * a.dim() / 4 {
        for g in &mut group {
            *g /= 2;
        }
        count = count.div_ceil(2);
    }
    (group, count)
}

fn interpolation(a: &Matrix, group: &[usize], inv_diag: &[f64], omega: f64) -> Matrix {
    let mut p = Matrix::new(a.dim());
    for (i, &g) in group.iter().enumerate() {
        p.add(i, g, 1.);
        if omega != 0. {
            for &(j, v) in a.row(i) {
                p.add(i, group[j], -omega * inv_diag[i] * v);
            }
        }
    }
    p.freeze();
    p
}

// Form one upper row of Pᵀ A P at a time. Mirror the rounded result once
// for exact symmetry. Compensate cancellation of intra-aggregate edges
// against the diagonal and retain every nonzero, including weak fill.
fn galerkin(a: &Matrix, p: &Matrix, n: usize, budget: usize) -> Result<Option<Matrix>> {
    let mut nnz = 0;
    let mut columns = vec![Vec::new(); n];
    for i in 0..p.dim() {
        for &(j, v) in p.row(i) {
            columns[j].push((i, v));
        }
    }
    let mut coarse = Matrix::new(n);
    let mut sums = vec![(usize::MAX, 0., 0.); n];
    let mut touched = Vec::new();
    for (u, column) in columns.iter().enumerate() {
        for &(i, left) in column {
            for &(j, aij) in a.row(i) {
                for &(v, right) in p.row(j) {
                    if v < u {
                        continue;
                    }
                    let (mark, sum, tail) = &mut sums[v];
                    if *mark != u {
                        *mark = u;
                        *sum = 0.;
                        *tail = 0.;
                        touched.push(v);
                    }
                    let (next, low) = two_sum(*sum, left * aij * right);
                    *sum = next;
                    *tail += low;
                }
            }
        }
        touched.sort_unstable();
        for v in touched.drain(..) {
            let (_, sum, tail) = sums[v];
            let entry = sum + tail;
            if !entry.is_finite() {
                return Err(error("nonfinite AMG Galerkin entry"));
            }
            if entry == 0. {
                continue;
            }
            nnz += if u == v { 1 } else { 2 };
            if nnz > budget {
                // Abandon the entire transfer. Never drop selected entries.
                return Ok(None);
            }
            coarse.add(u, v, entry);
            if u != v {
                coarse.add(v, u, entry);
            }
        }
        positive(coarse.get(u, u))?;
    }
    coarse.freeze();
    Ok(Some(coarse))
}

// The Jacobi step contracts energy since ω ρ(D⁻¹A) ≤ 1.6. Also
// keep one strictly diagonally dominant row of P per aggregate. Those
// rows form a nonsingular submatrix, so P has full column rank, even
// when I - ω D⁻¹A alone would be singular.
fn damping(a: &Matrix, inv_diag: &[f64], group: &[usize], n: usize) -> Result<f64> {
    let mut bound = 0_f64;
    let mut representative = vec![f64::INFINITY; n];
    for (i, &g) in group.iter().enumerate() {
        let mut norm = 0.;
        let mut row = 0.;
        for &(j, v) in a.row(i) {
            norm += v.abs();
            row += if g == group[j] { v } else { v.abs() };
        }
        bound = bound.max(positive(norm * inv_diag[i])?);
        representative[g] = representative[g].min(row * inv_diag[i]);
    }
    let worst = representative.into_iter().fold(1., f64::max);
    Ok((1.6 / bound).min(0.95 / worst))
}

fn coarsen(a: &Matrix, mode: Aggregation, depth: usize) -> Result<Level> {
    let inv_diag = (0..a.dim())
        .map(|i| positive(a.get(i, i).recip()))
        .collect::<Result<Vec<_>>>()?;
    let (mut group, mut n) = pair(a);
    let smooth = mode == Aggregation::Smoothed && (0..a.dim()).all(|i| a.row(i).len() <= 32);
    let nnz = a.nnz();
    let mut passes = 1;
    let (p, coarse) = loop {
        if passes >= 2 && smooth {
            let omega = damping(a, &inv_diag, &group, n)?;
            let p = interpolation(a, &group, &inv_diag, omega);
            // Try a third matching pass on highly connected layers. Bound
            // fill even after that pass, falling back to plain indicators.
            let budget = if passes == 2 && n > DIRECT {
                4 * nnz / 5
            } else {
                2 * nnz
            };
            if let Some(coarse) = galerkin(a, &p, n, budget)? {
                break (p, coarse);
            }
        }
        let p = interpolation(a, &group, &inv_diag, 0.);
        // Indicators map each nonzero to just one coarse coordinate.
        let coarse = galerkin(a, &p, n, nnz)?
            .ok_or_else(|| error("unexpected fill in aggregate indicators"))?;
        if passes == 3 || (passes == 2 && !smooth) {
            break (p, coarse);
        }
        // Match on the original summed connections, before smoothing.
        let (blocks, count) = pair(&coarse);
        for g in &mut group {
            *g = blocks[*g];
        }
        n = count;
        passes += 1;
    };
    // A variable V-cycle spends more sweeps on the smaller operators.
    // On 2x2 aggregates the work in rows still halves at each descent.
    Ok(Level {
        sweeps: 1 << depth.min(4),
        inv_diag,
        p,
        coarse,
    })
}

struct Correction {
    rhs: Vec<f64>,
    x: Vec<f64>,
}

// Forward Gauss-Seidel and its reverse adjoint bracket a symmetric
// coarse correction. For S=(D+L)⁻¹, S+Sᵀ-SᵀAS = SᵀDS > 0. Repeated
// sweeps retain positivity, and P B Pᵀ contributes a PSD correction.
fn cycle(
    a: &Matrix,
    levels: &[Level],
    factor: &Cholesky,
    buffers: &mut [Correction],
    b: &[f64],
    x: &mut [f64],
) {
    let Some((level, rest)) = levels.split_first() else {
        factor.solve(b, x);
        return;
    };
    let (work, deeper) = buffers.split_first_mut().unwrap();
    let relax = |i: usize, x: &mut [f64]| {
        x[i] += level.inv_diag[i] * (b[i] - a.boundary_product(i, x));
    };
    x.fill(0.);
    for _ in 0..level.sweeps {
        for i in 0..a.dim() {
            relax(i, x);
        }
    }
    work.rhs.fill(0.);
    for (i, &bi) in b.iter().enumerate() {
        let r = bi - a.boundary_product(i, x);
        for &(j, v) in level.p.row(i) {
            work.rhs[j] += v * r;
        }
    }
    cycle(&level.coarse, rest, factor, deeper, &work.rhs, &mut work.x);
    for (i, xi) in x.iter_mut().enumerate() {
        *xi += level.p.boundary_product(i, &work.x);
    }
    for _ in 0..level.sweeps {
        for i in (0..a.dim()).rev() {
            relax(i, x);
        }
    }
}

fn peak(x: &[f64]) -> Result<f64> {
    if !all_finite(x) {
        return Err(error("nonfinite AMG-PCG vector"));
    }
    Ok(x.iter().fold(0_f64, |m, v| m.max(v.abs())))
}

fn pcg(
    a: &Matrix,
    norm: f64,
    b: &[f64],
    options: Options,
    mut precondition: impl FnMut(&[f64], &mut [f64]),
) -> Result<Solution> {
    let n = a.dim();
    if b.len() != n {
        return Err(error("wrong AMG-PCG stimulus length"));
    }
    let b_norm = peak(b)?;
    // Keep the Krylov products in units of the stimulus. Squaring a
    // finite, very small or large RHS can otherwise underflow or overflow.
    // Accumulate x and check b - Ax in the caller's original units.
    let unit = if b_norm == 0. { 1. } else { b_norm };
    let mut x = vec![0.; n];
    let mut r: Vec<_> = b.iter().map(|v| v / unit).collect();
    let mut z = vec![0.; n];
    let mut p = vec![0.; n];
    let mut ap = vec![0.; n];
    let mut previous = None;
    for iterations in 0..=options.max_iters {
        let scale = norm * peak(&x)? + b_norm;
        if !scale.is_finite() {
            return Err(error("nonfinite AMG-PCG backward error scale"));
        }
        // The recurrence only triggers a check. Require both the caller's
        // ordinary sparse product and the compensated residual to pass.
        if peak(&r)? * unit <= options.tol * scale || iterations == options.max_iters {
            for i in 0..n {
                (r[i], _, _, ap[i]) = residual_row::<true>(a.row(i).iter().copied(), &x, b[i]);
            }
            let residual = peak(&ap)?;
            let compensated = peak(&r)?;
            let backward_error = if scale == 0. { 0. } else { residual / scale };
            if backward_error <= options.tol && compensated <= options.tol * scale {
                return Ok(Solution {
                    x,
                    iterations,
                    backward_error,
                });
            }
            // Restart from the true residual after loss of orthogonality.
            for ri in &mut r {
                *ri /= unit;
            }
            previous = None;
        }
        if iterations == options.max_iters {
            break;
        }
        precondition(&r, &mut z);
        let rho = positive(dot(&r, &z))?;
        if let Some(old) = previous {
            let beta = positive(rho / old)?;
            for (pi, zi) in p.iter_mut().zip(&z) {
                *pi = zi + beta * *pi;
            }
        } else {
            p.copy_from_slice(&z);
        }
        for (i, api) in ap.iter_mut().enumerate() {
            *api = a.boundary_product(i, &p);
        }
        let alpha = positive(rho / positive(dot(&p, &ap))?)?;
        for i in 0..n {
            x[i] += alpha * p[i] * unit;
            r[i] -= alpha * ap[i];
        }
        previous = Some(rho);
    }
    Err(error(
        "AMG-PCG iteration limit reached without certification",
    ))
}

impl<'a> AmgHierarchy<'a> {
    /// Build a smoothed aggregation hierarchy for a symmetric positive
    /// definite stamp. Every free component must have a reference.
    pub fn build(a: &'a Matrix) -> Result<Self> {
        Self::with_aggregation(a, Aggregation::default())
    }

    pub fn with_aggregation(a: &'a Matrix, mode: Aggregation) -> Result<Self> {
        let (norm, fine_nnz) = validate(a)?;
        let mut total = fine_nnz;
        let mut levels: Vec<Level> = Vec::new();
        let factor = loop {
            let current = levels.last().map_or(a, |l| &l.coarse);
            if current.dim() <= DIRECT {
                break Cholesky::factor(current).map_err(|_| error("singular AMG coarse grid"))?;
            }
            let level = coarsen(current, mode, levels.len())?;
            total += level.coarse.nnz();
            levels.push(level);
        };
        Ok(Self {
            fine: a,
            norm,
            levels,
            factor,
            complexity: total as f64 / fine_nnz as f64,
        })
    }

    /// Level count including the fine matrix and the dense solve.
    pub fn levels(&self) -> usize {
        self.levels.len() + 1
    }

    /// Sum of numerical operator nonzeros divided by the fine-grid count.
    pub fn operator_complexity(&self) -> f64 {
        self.complexity
    }

    /// Fine to coarse, including both endpoints.
    pub fn operators(&self) -> impl Iterator<Item = &Matrix> {
        std::iter::once(self.fine).chain(self.levels.iter().map(|l| &l.coarse))
    }

    /// Rows of P at this level. Columns index the next operator.
    pub fn prolongator(&self, level: usize) -> Option<&Matrix> {
        self.levels.get(level).map(|l| &l.p)
    }

    fn buffers(&self) -> Vec<Correction> {
        self.levels
            .iter()
            .map(|l| Correction {
                rhs: vec![0.; l.coarse.dim()],
                x: vec![0.; l.coarse.dim()],
            })
            .collect()
    }

    fn run(&self, b: &[f64], options: Options, buffers: &mut [Correction]) -> Result<Solution> {
        pcg(self.fine, self.norm, b, options, |r, z| {
            cycle(self.fine, &self.levels, &self.factor, buffers, r, z);
        })
    }

    /// Start from zero and certify against the original matrix.
    pub fn solve(&self, b: &[f64], options: Options) -> Result<Solution> {
        options.validate()?;
        self.run(b, options, &mut self.buffers())
    }

    /// Solve independent stimuli with one private set of cycle buffers per lane.
    /// The digest covers the dimensions, telemetry and ordered solutions,
    /// including the sign of every zero. The worker count is excluded.
    pub fn solve_many<B: AsRef<[f64]> + Sync>(
        &self,
        rhs: &[B],
        options: Options,
        workers: usize,
    ) -> Result<Sweep> {
        options.validate()?;
        let solutions = BranchPool::map_sweep(
            rhs.len(),
            workers,
            || Ok(self.buffers()),
            |buffers, i| self.run(rhs[i].as_ref(), options, buffers),
        )?;
        let max_backward_error = solutions.iter().fold(0_f64, |m, s| m.max(s.backward_error));

        // Versioned little-endian u64 counts and raw binary64 bits. Hash
        // each voltage vector separately to bound extra storage by O(n + S).
        let mut bytes = b"zams.amg_pdn/1\0".to_vec();
        for count in [self.fine.dim(), self.levels(), solutions.len()] {
            bytes.extend_from_slice(&(count as u64).to_le_bytes());
        }
        bytes.extend_from_slice(&self.complexity.to_le_bytes());
        bytes.extend_from_slice(&max_backward_error.to_le_bytes());
        let mut voltages = Vec::new();
        for solution in &solutions {
            bytes.extend_from_slice(&(solution.iterations as u64).to_le_bytes());
            bytes.extend_from_slice(&solution.backward_error.to_le_bytes());
            voltages.clear();
            for x in &solution.x {
                voltages.extend_from_slice(&x.to_le_bytes());
            }
            bytes.extend_from_slice(&portable_sha::sha256_bytes(&voltages));
        }
        Ok(Sweep {
            solutions,
            levels: self.levels(),
            operator_complexity: self.complexity,
            max_backward_error,
            sha256: portable_sha::hex(&portable_sha::sha256_bytes(&bytes)),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse_lu::{scatter_csr_values, CscPattern, HelixLu};

    // Five-point sheets, grounded along the perimeter through unit edges.
    // Couple adjacent layers with unit vias. The small capacitive shunt
    // leaves the long-wavelength modes of the resistive mesh challenging.
    fn mesh(side: usize, layers: usize) -> Matrix {
        let area = side * side;
        let mut a = Matrix::new(area * layers);
        for i in 0..a.dim() {
            let x = i % side;
            let y = i / side % side;
            let z = i / area;
            let mut diag = 4. + 1. / 262144.;
            if x > 0 {
                a.add(i, i - 1, -1.);
            }
            if x + 1 < side {
                a.add(i, i + 1, -1.);
            }
            if y > 0 {
                a.add(i, i - side, -1.);
            }
            if y + 1 < side {
                a.add(i, i + side, -1.);
            }
            if z > 0 {
                a.add(i, i - area, -1.);
                diag += 1.;
            }
            if z + 1 < layers {
                a.add(i, i + area, -1.);
                diag += 1.;
            }
            a.add(i, i, diag);
        }
        a.freeze();
        a
    }

    fn loads(n: usize, k: usize) -> Vec<f64> {
        (0..n)
            .map(|i| {
                let load = (i * 37 + k * 53) % 101;
                (1. + load as f64) / 128. + if (i + k).is_multiple_of(257) { 3. } else { 0. }
            })
            .collect()
    }

    fn helix(a: &Matrix, b: &[f64]) -> Result<Vec<f64>> {
        let map = CscPattern::from_matrix(a)?;
        let csr: Vec<_> = (0..a.dim())
            .flat_map(|i| a.row(i).iter().map(|e| e.1))
            .collect();
        let mut values = vec![0.; a.nnz()];
        scatter_csr_values(&csr, &map.csr_to_csc, &mut values);
        let mut lu = HelixLu::analyze(&map.pattern, &values, 1)?;
        lu.factor(&values)?;
        let mut x = b.to_vec();
        lu.solve(&mut x, &mut vec![0.; a.dim()]);
        Ok(x)
    }

    fn measured(a: &Matrix, x: &[f64], b: &[f64]) -> f64 {
        let ax = a.product(x);
        let norm = (0..a.dim())
            .map(|i| a.row(i).iter().map(|e| e.1.abs()).sum())
            .fold(0., f64::max);
        let residual: Vec<_> = b.iter().zip(ax).map(|(bi, ai)| bi - ai).collect();
        peak(&residual).unwrap() / (norm * peak(x).unwrap() + peak(b).unwrap())
    }

    #[test]
    fn mesh_scaling_and_helix_parity() -> Result<()> {
        for layers in [1, 4] {
            let mut counts = Vec::new();
            for size in [32, 64, 128, 200] {
                let side = if layers == 1 { size } else { size / 2 };
                let a = mesh(side, layers);
                let b = loads(a.dim(), 0);
                let h = AmgHierarchy::build(&a)?;
                let opts = Options::default();
                let solution = h.solve(&b, opts)?;
                let inv: Vec<_> = (0..a.dim()).map(|i| a.get(i, i).recip()).collect();
                let baseline = Options {
                    max_iters: 2000,
                    ..opts
                };
                let cg = pcg(&a, h.norm, &b, baseline, |r, z| z.copy_from_slice(r))?;
                let jacobi = pcg(&a, h.norm, &b, baseline, |r, z| {
                    for i in 0..r.len() {
                        z[i] = r[i] * inv[i];
                    }
                })?;
                let error = measured(&a, &solution.x, &b);
                println!(
                    "{side}x{side}x{layers} n={} levels={} complexity={:.6} \
                     AMG={} Jacobi={} CG={} backward={error:.5e}",
                    a.dim(),
                    h.levels(),
                    h.operator_complexity(),
                    solution.iterations,
                    jacobi.iterations,
                    cg.iterations,
                );
                if a.dim() == 4096 {
                    let direct = helix(&a, &b)?;
                    let diff: Vec<_> = solution.x.iter().zip(&direct).map(|(x, y)| x - y).collect();
                    let relative = peak(&diff)? / peak(&direct)?;
                    let l2 = (dot(&diff, &diff) / dot(&direct, &direct)).sqrt();
                    println!("HelixLu relative errors infinity={relative:.6e} L2={l2:.6e}");
                    assert!(relative.max(l2) <= 1e-11);
                }
                assert_eq!(error.to_bits(), solution.backward_error.to_bits());
                assert!(error <= 1e-12);
                assert!(h.operators().last().unwrap().dim() <= 64);
                assert!(h.operator_complexity() <= 2.5);
                assert!(solution.iterations <= 25);
                assert!(5 * solution.iterations <= jacobi.iterations);
                if a.dim() == 40000 {
                    assert!(cg.iterations >= 200);
                }
                counts.push(solution.iterations);
            }
            assert!(
                counts.iter().max().unwrap() - counts.iter().min().unwrap() <= 3,
                "{counts:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn branch_pool_bit_exact_in_stimulus_order() -> Result<()> {
        let a = mesh(32, 4);
        let h = AmgHierarchy::build(&a)?;
        let mut rhs: Vec<_> = (0..9).map(|k| loads(a.dim(), k)).collect();
        rhs[1].fill(0.);
        rhs[3].fill(0.);
        rhs[3][135] = -1.;
        let opts = Options::default();
        let serial = h.solve_many(&rhs, opts, 1)?;
        let parallel = h.solve_many(&rhs, opts, 4)?;
        assert_eq!(serial.solutions.len(), rhs.len());
        assert_eq!(parallel.solutions.len(), rhs.len());
        assert_eq!(serial.levels, parallel.levels);
        assert_eq!(
            serial.operator_complexity.to_bits(),
            parallel.operator_complexity.to_bits()
        );
        assert_eq!(
            serial.max_backward_error.to_bits(),
            parallel.max_backward_error.to_bits()
        );
        assert_eq!(serial.sha256, parallel.sha256);
        assert_eq!(serial.sha256.len(), 64);
        assert_eq!(serial.solutions[1].iterations, 0);
        let mut worst = 0_f64;
        for ((s, t), b) in serial.solutions.iter().zip(&parallel.solutions).zip(&rhs) {
            assert_eq!(s.iterations, t.iterations);
            assert_eq!(s.backward_error.to_bits(), t.backward_error.to_bits());
            assert!(s
                .x
                .iter()
                .map(|x| x.to_bits())
                .eq(t.x.iter().map(|x| x.to_bits())));
            if s.iterations == 0 {
                assert!(b.iter().chain(&s.x).all(|&v| v == 0.));
                assert_eq!(s.backward_error, 0.);
            } else {
                assert_eq!(measured(&a, &s.x, b).to_bits(), s.backward_error.to_bits());
            }
            worst = worst.max(s.backward_error);
        }
        assert_eq!(worst.to_bits(), serial.max_backward_error.to_bits());
        assert!(worst <= 1e-12);
        println!(
            "1T == 4T n={} rhs={} levels={} complexity={:.6} iterations={:?} \
             max_backward={worst:.5e} sha256={}",
            a.dim(),
            rhs.len(),
            serial.levels,
            serial.operator_complexity,
            serial
                .solutions
                .iter()
                .map(|s| s.iterations)
                .collect::<Vec<_>>(),
            serial.sha256,
        );
        rhs.swap(0, 1);
        assert_ne!(h.solve_many(&rhs, opts, 4)?.sha256, serial.sha256);
        Ok(())
    }

    #[test]
    fn rejects_invalid_stamps_controls_and_uncertified_solves() -> Result<()> {
        assert!(AmgHierarchy::build(&Matrix::new(0)).is_err());
        let mut a = mesh(10, 1);
        a.add(1, 0, f64::EPSILON);
        assert!(AmgHierarchy::build(&a).is_err());
        let mut a = mesh(10, 1);
        a.add(0, a.dim(), 1.);
        assert!(AmgHierarchy::build(&a).is_err());
        for v in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut a = Matrix::new(1);
            a.add(0, 0, v);
            assert!(AmgHierarchy::build(&a).is_err());
        }
        // A floating island or indefinite principal block can be invisible
        // to an RHS supported only on the remaining nodes.
        for v in [-1., -2., 2., f64::NAN, f64::INFINITY] {
            let mut a = Matrix::new(130);
            for i in 0..a.dim() {
                a.add(i, i, 1.);
            }
            a.add(0, 1, v);
            a.add(1, 0, v);
            assert!(AmgHierarchy::build(&a).is_err());
        }

        let tiny = mesh(2, 1);
        let exact = AmgHierarchy::build(&tiny)?;
        for scale in [1e-200, 1e200] {
            let b = [scale, -scale, 0., scale];
            let solved = exact.solve(&b, Options::default())?;
            assert!(measured(&tiny, &solved.x, &b) <= 1e-12);
        }

        let a = mesh(16, 1);
        let h = AmgHierarchy::build(&a)?;
        let b = loads(a.dim(), 0);
        let opts = Options::default();
        for tol in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(h.solve(&b, Options { tol, ..opts }).is_err());
        }
        for max_iters in [0, 1] {
            assert!(h.solve(&b, Options { max_iters, ..opts }).is_err());
        }
        assert!(h.solve(&b[..b.len() - 1], opts).is_err());
        assert!(h.solve_many(&[&b], opts, 0).is_err());
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut bad = b.clone();
            bad[7] = v;
            assert!(h.solve_many(&[&b, &bad, &b], opts, 4).is_err());
        }
        Ok(())
    }

    #[test]
    fn galerkin_identity_and_symmetric_positive_cycle() -> Result<()> {
        let mut a = mesh(19, 2);
        // SPD rank-one update with a positive off-diagonal. This is
        // outside the grounded M-matrix certificate's domain.
        for i in [3, 11] {
            for j in [3, 11] {
                a.add(i, j, 2.);
            }
        }
        let b = loads(a.dim(), 1);
        let c = loads(a.dim(), 2);
        for mode in [Aggregation::Smoothed, Aggregation::Unsmoothed] {
            let h = AmgHierarchy::with_aggregation(&a, mode)?;
            let operators: Vec<_> = h.operators().collect();
            let nnz: usize = operators.iter().map(|m| m.nnz()).sum();
            assert_eq!(h.operator_complexity(), nnz as f64 / a.nnz() as f64);
            for (i, matrices) in operators.windows(2).enumerate() {
                let (fine, coarse) = (matrices[0], matrices[1]);
                let p = h.prolongator(i).unwrap();
                let x = loads(coarse.dim(), i);
                let mut projected = vec![0.; coarse.dim()];
                for (u, ax) in fine.product(&p.product(&x)).into_iter().enumerate() {
                    for &(j, v) in p.row(u) {
                        projected[j] += v * ax;
                    }
                }
                for (u, ax) in coarse.product(&x).into_iter().enumerate() {
                    assert!((projected[u] - ax).abs() <= 1e-12 * (1. + ax.abs()));
                    for &(v, value) in coarse.row(u) {
                        assert_eq!(value.to_bits(), coarse.get(v, u).to_bits());
                    }
                }
            }
            let apply = |rhs: &[f64]| {
                let mut x = vec![0.; a.dim()];
                cycle(&a, &h.levels, &h.factor, &mut h.buffers(), rhs, &mut x);
                x
            };
            let (mb, mc) = (apply(&b), apply(&c));
            assert!(dot(&b, &mb) > 0. && dot(&c, &mc) > 0.);
            let left = dot(&b, &mc);
            assert!((left - dot(&c, &mb)).abs() <= 1e-13 * left.abs());
            assert!(h.solve(&b, Options::default())?.backward_error <= 1e-12);
        }
        Ok(())
    }
}
