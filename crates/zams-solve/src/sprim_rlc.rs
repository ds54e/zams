//! Multi-point block SPRIM for reciprocal RLC ports (Freund, 2004).
//!
//! The split projection V intertwines the branch signs J V = V Jᵣ.
//! Thus J A(s) is symmetric before and after projection. With B = [Bv, 0]ᵀ,
//! JB = B, so the transfer is symmetric. For A(jω)x = Bz the real port
//! power is vᴴGv ≥ 0, since the incidence terms contribute only imaginary
//! power. Congruence preserves these energy inequalities at every order.
//!
//! At a regular shift, q Krylov blocks give state error R = O((s-s₀)^q).
//! Galerkin orthogonality for J A gives transfer error Rᵀ J A R, hence
//! 2q matched coefficients in exact arithmetic without numerical deflation.
//! Use [`Rlc::new`], [`Rlc::reduce`] and [`SprimModel::certify`] in order.
//! Sweeps return row-major open-circuit impedance matrices in ohms for
//! current-injection ports. Frequencies are in rad/s for sweeps and Hz for
//! [Touchstone export](crate::wide_touchstone::export_sprim_touchstone).

use crate::complex::ComplexSum;
use crate::linear::{all_finite, compensated_row, parallel, symmetric_jacobi, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, HelixLu, SparseLuBackend};
use crate::Complex64 as Z;
use std::collections::BTreeMap;

type Columns = Vec<Vec<f64>>;
type Result<T> = std::result::Result<T, SprimError>;
use SprimError::*;

#[derive(Clone, Debug, PartialEq)]
pub enum SprimError {
    PortCount(usize),
    Dimensions,
    NonFinite,
    Asymmetric(&'static str),
    NotPassive(&'static str),
    InvalidOptions,
    SingularShift(f64),
    SingularFrequency(f64),
    Reciprocity { omega: f64, defect: f64, limit: f64 },
    Numerical(String),
}

impl std::fmt::Display for SprimError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Numerical(detail) => write!(f, "SPRIM numerical failure in {detail}"),
            Self::Reciprocity { omega, defect, limit } => write!(
                f,
                "SPRIM impedance reciprocity check failed at {:e} Hz (defect {defect:e}, limit {limit:e})",
                omega / std::f64::consts::TAU
            ),
            _ => write!(f, "SPRIM {self:?}"),
        }
    }
}
impl std::error::Error for SprimError {}

/// Validated sparse RLC blocks in the pencil [G + sC, Eᵀ; -E, sL].
/// E has one row per branch, indexed by node. Each column of Bv injects
/// a unit port current. Reading out Bvᵀv gives Z(s) = Bᵀ A(s)⁻¹ B in ohms.
#[derive(Clone, Debug)]
pub struct Rlc {
    g: Matrix,
    c: Matrix,
    l: Matrix,
    e: Matrix,
    b_v: Columns,
}

#[derive(Debug)]
pub struct SprimModel {
    reduced: Rlc,
    stiffness: Columns,
    // Projected DC transfer before rotating the Krylov basis. A singular
    // DC solve need only fail sweeps which actually request DC.
    dc: Option<Result<Vec<Z>>>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SprimCertificate {
    pub min_eig_g: f64,
    pub min_eig_c: f64,
    pub min_eig_l: f64,
    pub max_reciprocity_defect: f64,
    pub min_passivity_margin: f64,
    pub max_relative_error: f64,
}

fn finite(x: &[f64]) -> Result<()> {
    all_finite(x).then_some(()).ok_or(NonFinite)
}

// Sparse right-looking Cholesky. Allow only diagonal-relative roundoff in
// semidefinite tests, on a private copy. Zero energy rows must be zero.
// L gets no padding, and even a numerically zero pivot fails closed.
fn cholesky(a: &Matrix, name: &'static str) -> Result<Matrix> {
    let strict = name == "L";
    let mut r = a.clone();
    for i in 0..a.dim() {
        let d = a.get(i, i);
        for &(j, v) in a.row(i) {
            if j >= a.dim() {
                return Err(Dimensions);
            }
            if !v.is_finite() {
                return Err(NonFinite);
            }
            if a.get(j, i) != v {
                return Err(Asymmetric(name));
            }
            if d <= 0. && v != 0. {
                return Err(NotPassive(name));
            }
        }
        if !strict {
            r.add(i, i, 64. * f64::EPSILON * d);
        }
    }
    for i in 0..a.dim() {
        let d = r.get(i, i);
        if !strict && a.get(i, i) == 0. {
            continue;
        }
        if !d.is_finite() || d <= 4. * f64::EPSILON * a.get(i, i) {
            return Err(NotPassive(name));
        }
        let mut row = vec![(i, d.sqrt())];
        for &(j, x) in r.row(i) {
            if j > i && x != 0. {
                row.push((j, x / row[0].1));
            }
        }
        for (k, &(j, x)) in row.iter().enumerate().skip(1) {
            for &(h, y) in &row[k..] {
                r.add(j, h, -x * y);
            }
        }
        r.replace_row(i, row);
    }
    Ok(r)
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

// Normalize before comparing the residual to tol. A Krylov step in SI
// units can have a norm of picoseconds even at full numerical rank.
fn append(q: &mut Columns, mut v: Vec<f64>, tol: f64) -> Result<()> {
    finite(&v)?;
    let norm = |v: &[f64]| v.iter().fold(0_f64, |a, b| a.hypot(*b));
    let scale = norm(&v);
    if scale == 0. || q.len() == v.len() {
        return Ok(());
    }
    for x in &mut v {
        *x /= scale;
    }
    for _ in 0..2 {
        for u in q.iter() {
            let d = dot(u, &v);
            for (x, y) in v.iter_mut().zip(u) {
                *x -= d * y;
            }
        }
    }
    let h = norm(&v);
    if !h.is_finite() || !scale.is_finite() {
        return Err(NonFinite);
    }
    if h >= tol {
        for x in &mut v {
            *x /= h;
        }
        q.push(v);
    }
    Ok(())
}

fn project(a: &Matrix, left: &Columns, right: &Columns, symmetric: bool) -> Result<Matrix> {
    let mut out = Matrix::new(left.len());
    // On a low-resistance line, adjacent voltages in a DC basis vector
    // nearly coincide. Recover the product tails before the large branch
    // currents cancel. Refining the reduced solve cannot repair a lost
    // port current in the projected matrix.
    let av: Columns = right
        .iter()
        .map(|x| {
            (0..a.dim())
                .map(|i| -compensated_row(a.row(i).iter().copied(), x, 0.).0)
                .collect()
        })
        .collect();
    for (i, u) in left.iter().enumerate() {
        let width = if symmetric { i + 1 } else { av.len() };
        for (j, v) in av[..width].iter().enumerate() {
            let mut x = dot(u, v);
            if symmetric {
                x = x.midpoint(dot(&right[j], &av[i]));
            }
            if !x.is_finite() {
                return Err(NonFinite);
            }
            out.add(i, j, x);
            if symmetric && j != i {
                out.add(j, i, x);
            }
        }
    }
    Ok(out)
}

// Return the nonnegative diagonal and columns of Q for X = Q Λ Qᵀ.
// Bound roundoff by the spectral radius of this block in its own units.
fn psd_modes(x: &Matrix, block: &str) -> Result<(Matrix, Columns)> {
    let n = x.dim();
    let mut h = vec![vec![0.; n]; n];
    for (i, row) in h.iter_mut().enumerate() {
        for &(j, value) in x.row(i) {
            row[j] = value;
        }
    }
    let q = symmetric_jacobi(&mut h).ok_or_else(|| {
        Numerical(format!(
            "projected {block} Jacobi eigensolve (did not converge)"
        ))
    })?;
    let scale = (0..n).map(|i| h[i][i].abs()).fold(0., f64::max);
    let roundoff = 64. * f64::EPSILON * n as f64 * scale;
    let mut diagonal = Matrix::new(n);
    for (i, row) in h.iter().enumerate() {
        let lambda = row[i];
        if !lambda.is_finite() {
            return Err(NonFinite);
        }
        if lambda < -roundoff {
            return Err(NotPassive("projection"));
        }
        diagonal.add(i, i, lambda.max(0.));
    }
    Ok((diagonal, q))
}

impl Rlc {
    pub fn new(g: Matrix, c: Matrix, l: Matrix, e: Matrix, b_v: Columns) -> Result<Self> {
        if !(1..=512).contains(&b_v.len()) {
            return Err(PortCount(b_v.len()));
        }
        let n = g.dim();
        if n == 0 || c.dim() != n || e.dim() != l.dim() || b_v.iter().any(|b| b.len() != n) {
            return Err(Dimensions);
        }
        for b in &b_v {
            finite(b)?;
        }
        for i in 0..e.dim() {
            for &(j, x) in e.row(i) {
                if j >= n {
                    return Err(Dimensions);
                }
                if !x.is_finite() {
                    return Err(NonFinite);
                }
            }
        }
        cholesky(&g, "G")?;
        cholesky(&c, "C")?;
        cholesky(&l, "L")?;
        Ok(Self { g, c, l, e, b_v })
    }

    /// The five blocks G, C, L, E and Bv in input coordinates.
    pub fn blocks(&self) -> (&Matrix, &Matrix, &Matrix, &Matrix, &[Vec<f64>]) {
        (&self.g, &self.c, &self.l, &self.e, &self.b_v)
    }

    pub fn states(&self) -> usize {
        self.g.dim() + self.l.dim()
    }

    // Row sign change J = diag(I,-I) allows symmetric CSC assembly for
    // both solvers. Store the constant and linear coefficients together.
    fn pencil(&self, dc: bool) -> (CscPattern, Vec<Z>) {
        let n = self.g.dim();
        let mut cols = vec![BTreeMap::new(); self.states()];
        for (a, offset, sign) in [(&self.g, 0, 0.), (&self.c, 0, 1.), (&self.l, n, -1.)] {
            if dc && sign != 0. {
                continue;
            }
            for i in 0..a.dim() {
                for &(j, v) in a.row(i) {
                    let z = cols[offset + i].entry(offset + j).or_insert(Z::default());
                    if sign == 0. {
                        z.re = v;
                    } else {
                        z.im = sign * v;
                    }
                }
            }
        }
        for i in 0..self.e.dim() {
            for &(j, v) in self.e.row(i) {
                cols[j].insert(n + i, Z::new(v, 0.));
                cols[n + i].insert(j, Z::new(v, 0.));
            }
        }
        let mut pat = CscPattern {
            n: cols.len(),
            col_ptr: vec![0],
            row_idx: vec![],
        };
        let mut stamps = vec![];
        for col in cols {
            for (i, z) in col {
                pat.row_idx.push(i);
                stamps.push(z);
            }
            pat.col_ptr.push(stamps.len());
        }
        (pat, stamps)
    }

    fn factor(&self, shift: f64, workers: usize) -> Result<HelixLu> {
        if !shift.is_finite() || shift < 0. {
            return Err(InvalidOptions);
        }
        let (pattern, stamps) = self.pencil(shift == 0.);
        let a: Vec<_> = stamps.iter().map(|z| z.re + shift * z.im).collect();
        finite(&a)?;
        let mut lu = HelixLu::analyze(&pattern, &a, workers).map_err(|_| SingularShift(shift))?;
        lu.factor(&a).map_err(|_| SingularShift(shift))?;
        if lu.rank_warning(pattern.n) {
            return Err(SingularShift(shift));
        }
        lu.set_workers(1);
        Ok(lu)
    }

    fn step(&self, lu: &HelixLu, prev: Option<&[Vec<f64>]>, workers: usize) -> Result<Columns> {
        let mut block = vec![vec![]; prev.map_or(self.b_v.len(), <[_]>::len)];
        parallel(&mut block, workers, 1, |i, b| {
            if let Some(q) = prev {
                let (v, j) = q[i].split_at(self.g.dim());
                b.extend(self.c.product_rows(v).map(|x| -x));
                b.extend(self.l.product_rows(j));
            } else {
                b.extend_from_slice(&self.b_v[i]);
                b.resize(self.states(), 0.);
            }
            lu.solve(b, &mut vec![0.; self.states()]);
            Ok(())
        })
        .map_err(|err| Numerical(format!("Krylov block solve ({err})")))?;
        Ok(block)
    }

    /// Taylor coefficients Bᵀ(-A⁻¹D)^k A⁻¹B, starting with k = 0.
    pub fn moments(&self, shift: f64, count: usize) -> Result<Columns> {
        let lu = self.factor(shift, 1)?;
        let mut prev = None;
        let mut out = vec![];
        for _ in 0..count {
            let x = self.step(&lu, prev.as_deref(), 1)?;
            for u in &x {
                finite(u)?;
            }
            let m: Vec<_> = self
                .b_v
                .iter()
                .flat_map(|b| x.iter().map(|u| dot(b, u)))
                .collect();
            finite(&m)?;
            out.push(m);
            prev = Some(x);
        }
        Ok(out)
    }

    fn project_ports(&self, v: &Columns) -> Result<Columns> {
        let b_v: Columns = self
            .b_v
            .iter()
            .map(|b| v.iter().map(|u| dot(u, b)).collect())
            .collect();
        for b in &b_v {
            finite(b)?;
        }
        Ok(b_v)
    }

    // At DC only the row space of E matters: E v = 0 and Eᵀ i supplies
    // the constraint forces. Split projection can leave almost redundant
    // rows. Orthonormalize them before solving the reduced saddle system.
    // A residual below sqrt(eps) contributes below roundoff to the Gram
    // matrix. At nonzero frequency L couples the currents, so keep them all.
    fn projected_dc(&self, v: &Columns, j: &Columns) -> Result<Vec<Z>> {
        let incidence = project(&self.e, j, v, false)?;
        let mut rows = Vec::new();
        for i in 0..incidence.dim() {
            let row = (0..v.len()).map(|k| incidence.get(i, k)).collect();
            append(&mut rows, row, f64::EPSILON.sqrt())?;
        }
        let mut e = Matrix::new(rows.len());
        for (i, row) in rows.into_iter().enumerate() {
            for (k, value) in row.into_iter().enumerate() {
                e.add(i, k, value);
            }
        }
        // The DC pencil omits both dynamic blocks.
        let dc = Rlc {
            g: project(&self.g, v, v, true)?,
            c: Matrix::new(v.len()),
            l: Matrix::new(e.dim()),
            e,
            b_v: self.project_ports(v)?,
        };
        Ok(dc.coupled_sweep(&[0.], true)?.remove(0))
    }

    // On a fine line the smooth port voltages dissipate very little power,
    // while a voltage across a single segment sees a large conductance.
    // Rotating both into the C eigenbasis can bury the former in roundoff.
    // Equilibrate the diagonal of Vᵀ(G + sC)V at the largest real shift
    // before mixing the columns. Bound the scaling for null directions.
    // This is a change of coordinates only, with no loading or deflation.
    fn equilibrate_voltage(&self, v: &mut Columns, shift: f64) -> Result<()> {
        let energy: Vec<_> = v
            .iter()
            .map(|u| {
                let quadratic =
                    |a: &Matrix| a.product_rows(u).zip(u).map(|(x, y)| x * y).sum::<f64>();
                quadratic(&self.g) + shift * quadratic(&self.c)
            })
            .collect();
        finite(&energy)?;
        let max = energy.iter().copied().fold(0., f64::max);
        let min = energy
            .iter()
            .copied()
            .fold(max, f64::min)
            .max(max * f64::EPSILON.sqrt());
        if min > 0. {
            for (u, d) in v.iter_mut().zip(energy) {
                let scale = (min / d.max(min)).sqrt();
                for x in u {
                    *x *= scale;
                }
            }
        }
        Ok(())
    }

    /// Each (nonnegative real shift, positive block count) generates a
    /// local Arnoldi space. A column is deflated when its residual norm
    /// is below `tol_deflate` times its starting norm.
    /// The two split bases span the union in caller order. Independent port
    /// solves share a factor, while all orthogonalizations have fixed order.
    pub fn reduce(
        &self,
        points: &[(f64, usize)],
        tol_deflate: f64,
        workers: usize,
    ) -> Result<SprimModel> {
        if points.is_empty() || !(0. < tol_deflate && tol_deflate < 1.) || workers == 0 {
            return Err(InvalidOptions);
        }
        let (mut v, mut j) = (vec![], vec![]);
        let n = self.g.dim();
        for &(shift, count) in points {
            if count == 0 {
                return Err(InvalidOptions);
            }
            let lu = self.factor(shift, workers)?;
            let mut q = vec![];
            let mut start = 0;
            for k in 0..count {
                let block = self.step(&lu, (k != 0).then_some(&q[start..]), workers)?;
                start = q.len();
                for x in block {
                    append(&mut q, x, tol_deflate)?;
                }
                if start == q.len() {
                    break;
                }
                for x in &q[start..] {
                    append(&mut v, x[..n].to_vec(), tol_deflate)?;
                    append(&mut j, x[n..].to_vec(), tol_deflate)?;
                }
            }
            // At zero E v₀ = 0 and E vₖ₊₁ = L iₖ. Retain the final
            // voltage image so the last currents have DC constraints too.
            if shift == 0. && start < q.len() {
                for x in self.step(&lu, Some(&q[start..]), workers)? {
                    append(&mut v, x[..n].to_vec(), tol_deflate)?;
                }
            }
        }
        if v.is_empty() {
            return Err(Numerical("Krylov projection (empty voltage basis)".into()));
        }
        // Evaluate the zero-shift interpolation in its original coordinates.
        // Mixing the DC voltage with high-conductance directions in the C
        // eigenspace can lose the last digits of an open port's impedance.
        let dc = (!j.is_empty() && points.iter().any(|&(s, _)| s == 0.))
            .then(|| self.projected_dc(&v, &j));
        self.equilibrate_voltage(&mut v, points.iter().map(|p| p.0).fold(0., f64::max))?;
        // Keep every voltage direction, including the nullspace of C.
        // Using V Q_c for G, E and Bv leaves C exactly diagonal.
        let (c, q) = psd_modes(&project(&self.c, &v, &v, true)?, "C")?;
        v = q
            .iter()
            .map(|column| {
                let mut rotated = vec![0.; n];
                for (&weight, u) in column.iter().zip(&v) {
                    for (x, y) in rotated.iter_mut().zip(u) {
                        *x += weight * y;
                    }
                }
                rotated
            })
            .collect();
        // Reconstruct Q_g Λ_g Q_gᵀ in the same voltage coordinates.
        let (d, q) = psd_modes(&project(&self.g, &v, &v, true)?, "G")?;
        let qt: Columns = (0..q.len())
            .map(|i| q.iter().map(|u| u[i]).collect())
            .collect();
        let g = project(&d, &qt, &qt, true)?;
        let b_v = self.project_ports(&v)?;
        let reduced = Rlc {
            g,
            c,
            l: project(&self.l, &j, &j, true)?,
            e: project(&self.e, &j, &v, false)?,
            b_v,
        };
        let stiffness = reduced.stiffness()?;
        Ok(SprimModel {
            reduced,
            stiffness,
            dc,
        })
    }

    // L = RᵀR. Form the Gram matrix of R⁻ᵀE once, without inverting L.
    fn stiffness(&self) -> Result<Columns> {
        let r = cholesky(&self.l, "L")?;
        let mut f = vec![vec![0.; r.dim()]; self.g.dim()];
        for (j, x) in f.iter_mut().enumerate() {
            for i in 0..r.dim() {
                let (d, tail) = r.row(i).split_first().unwrap();
                x[i] = (self.e.get(i, j) + x[i]) / d.1;
                for &(k, u) in tail {
                    x[k] -= u * x[i];
                }
            }
        }
        let mut k = vec![];
        for x in &f {
            let row: Vec<_> = f.iter().map(|y| dot(x, y)).collect();
            finite(&row)?;
            k.push(row);
        }
        Ok(k)
    }

    /// Compute Z(jω) by direct complex MNA including DC, with one symbolic analysis.
    pub fn sweep(&self, omega: &[f64]) -> Result<Vec<Vec<Z>>> {
        self.coupled_sweep(omega, false)
    }

    fn coupled_sweep(&self, omega: &[f64], refine: bool) -> Result<Vec<Vec<Z>>> {
        finite(omega)?;
        let (mut pattern, stamps) = self.pencil(omega.iter().all(|&w| w == 0.));
        // Pair branch equations with incident nodes before sparse ordering.
        // A diagonal in sL is structural but disappears at DC. Matching on
        // it can lead to extensive fill from numerical row exchanges.
        let mut perm: Vec<_> = (0..pattern.n).collect();
        for i in 0..self.e.dim() {
            if let Some(&(j, _)) = self
                .e
                .row(i)
                .iter()
                .find(|&&(j, x)| perm[j] == j && x != 0.)
            {
                perm.swap(j, self.g.dim() + i);
            }
        }
        for i in &mut pattern.row_idx {
            *i = perm[*i];
        }
        let mut lu = ComplexGpLu::analyze(&pattern)
            .map_err(|err| Numerical(format!("coupled MNA symbolic analysis ({err})")))?;
        let mut a = stamps.clone();
        let mut work = vec![Z::default(); self.states()];
        let mut rhs = work.clone();
        let mut refinement =
            refine.then(|| (vec![ComplexSum::default(); self.states()], work.clone()));
        let ports: Vec<Vec<_>> = self
            .b_v
            .iter()
            .map(|b| {
                b.iter()
                    .copied()
                    .enumerate()
                    .filter(|&(_, x)| x != 0.)
                    .collect()
            })
            .collect();
        let p = ports.len();
        let mut out = Vec::with_capacity(omega.len());
        for &w in omega {
            for (z, s) in a.iter_mut().zip(&stamps) {
                z.im = w * s.im;
            }
            lu.factor_frequency(&a).map_err(|_| SingularFrequency(w))?;
            let mut impedance = vec![Z::default(); p * p];
            for (k, b) in ports.iter().enumerate() {
                rhs.fill(Z::default());
                for &(i, x) in b {
                    rhs[perm[i]].re = x;
                }
                lu.solve(&mut rhs, &mut work);
                // In the rotated voltage basis, large conductance terms can
                // nearly cancel. Recover the low bits of P(B - AX) before
                // reusing the same factor for one correction per excitation.
                if let Some((residual, correction)) = &mut refinement {
                    residual.fill(ComplexSum::default());
                    for &(i, x) in b {
                        residual[perm[i]] = Z::new(x, 0.).into();
                    }
                    for (col, &x) in pattern.col_ptr.windows(2).zip(&rhs) {
                        for t in col[0]..col[1] {
                            residual[pattern.row_idx[t]].add_product(a[t], x * -1.);
                        }
                    }
                    for (d, &r) in correction.iter_mut().zip(residual.iter()) {
                        *d = r.value();
                    }
                    lu.solve(correction, &mut work);
                    for (x, &d) in rhs.iter_mut().zip(correction.iter()) {
                        *x += d;
                    }
                }
                if rhs.iter().any(|z| !z.is_finite()) {
                    return Err(NonFinite);
                }
                for (i, u) in ports.iter().enumerate() {
                    impedance[i * p + k] = u.iter().fold(Z::default(), |s, &(j, v)| s + rhs[j] * v);
                }
            }
            if impedance.iter().any(|x| !x.is_finite()) {
                return Err(NonFinite);
            }
            out.push(impedance);
        }
        Ok(out)
    }
}

fn eigen_bounds(block: &str, n: usize, entry: impl Fn(usize, usize) -> Z) -> Result<(f64, f64)> {
    let a = (0..n)
        .map(|i| (0..n).map(|j| entry(i, j)).collect())
        .collect();
    let roots = crate::passive::eigen(a)
        .map_err(|err| Numerical(format!("{block} eigenvalue check ({err})")))?;
    let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
    for z in roots {
        if !z.is_finite() {
            return Err(Numerical(format!(
                "{block} eigenvalue check (nonfinite root)"
            )));
        }
        min = min.min(z.re);
        max = max.max(z.re);
    }
    Ok((min, max))
}

// Frobenius norms of Z and Z - Zᵀ, using both independent port readouts.
fn impedance_norms(z: &[Z], p: usize) -> (f64, f64) {
    let (mut norm, mut defect) = (0_f64, 0_f64);
    for (k, &x) in z.iter().enumerate() {
        norm = norm.hypot(x.abs());
        defect = defect.hypot((x - z[k % p * p + k / p]).abs());
    }
    (norm, defect)
}

impl SprimModel {
    pub fn reduced(&self) -> &Rlc {
        &self.reduced
    }

    pub fn ports(&self) -> usize {
        self.reduced.b_v.len()
    }

    /// Compute Z(jω) in ohms. Near DC the 1/ω term can
    /// overwhelm the conductive part, so solve the coupled equations there.
    pub fn sweep(&self, omega: &[f64]) -> Result<Vec<Vec<Z>>> {
        finite(omega)?;
        let a = &self.reduced;
        let n = a.g.dim();
        let p = self.ports();
        let mut rows = vec![vec![Z::default(); n + p]; n];
        let k = (0..n).map(|i| self.stiffness[i][i]).fold(0., f64::max);
        let g = (0..n).map(|i| a.g.get(i, i)).fold(0., f64::max);
        let c = (0..n).map(|i| a.c.get(i, i)).fold(0., f64::max);
        let mut out = Vec::with_capacity(omega.len());
        let mut coupled = Vec::new();
        for &w in omega {
            if w == 0. {
                if let Some(dc) = &self.dc {
                    out.push(dc.clone()?);
                } else {
                    out.extend(a.coupled_sweep(&[w], true)?);
                }
                continue;
            }
            if k * f64::EPSILON.sqrt() > w.abs() * (g + w.abs() * c) {
                out.extend(a.coupled_sweep(&[w], true)?);
                continue;
            }
            for (i, row) in rows.iter_mut().enumerate() {
                for (z, &h) in row.iter_mut().zip(&self.stiffness[i]) {
                    *z = Z::new(0., -h / w);
                }
                for &(j, x) in a.g.row(i) {
                    row[j].re = x;
                }
                for &(j, x) in a.c.row(i) {
                    row[j].im += w * x;
                }
                for (z, b) in row[n..].iter_mut().zip(&a.b_v) {
                    *z = Z::new(b[i], 0.);
                }
            }
            // Partial pivoting on [G + j(ωC - K/ω) | Bv]. Each row
            // update handles all ports, retaining independent readouts.
            for i in 0..n {
                let pivot = (i..n)
                    .max_by_key(|&j| {
                        let z = rows[j][i];
                        z.re.abs().max(z.im.abs()).to_bits()
                    })
                    .unwrap();
                rows.swap(i, pivot);
                let (top, tail) = rows[i..].split_first_mut().unwrap();
                let inv = Z::new(1., 0.) / top[i];
                if !inv.is_finite() {
                    return Err(SingularFrequency(w));
                }
                for y in &mut top[i + 1..] {
                    *y = *y * inv;
                }
                for row in tail {
                    let f = row[i];
                    for (x, &y) in row[i + 1..].iter_mut().zip(&top[i + 1..]) {
                        *x -= f * y;
                    }
                }
            }
            let mut impedance = vec![Z::default(); p * p];
            let mut sensitivity = 0.;
            for i in (0..n).rev() {
                let (head, tail) = rows.split_at_mut(i + 1);
                let (u, x) = head[i].split_at_mut(n);
                for (&f, row) in u[i + 1..].iter().zip(tail) {
                    for (z, &v) in x.iter_mut().zip(&row[n..]) {
                        *z -= f * v;
                    }
                }
                // For symmetric A and X = A⁻¹B, dZ = -Xᵀ(dA)X. Both K/ω
                // near DC and G on finely segmented lines can have large
                // cancelling terms. Estimate diagonal roundoff in ohms
                // before cancellation between the three blocks.
                let weight =
                    (a.g.get(i, i) + w.abs() * a.c.get(i, i) + self.stiffness[i][i] / w.abs())
                        .sqrt();
                if weight > 0. {
                    sensitivity += x.iter().map(|&z| (z * weight).norm2()).sum::<f64>();
                }
                for (row, b) in impedance.chunks_exact_mut(p).zip(&a.b_v) {
                    for (z, &v) in row.iter_mut().zip(x.iter()) {
                        *z += v * b[i];
                    }
                }
            }
            if impedance.iter().any(|x| !x.is_finite()) {
                return Err(NonFinite);
            }
            if sensitivity > 0. {
                // Diagonal sensitivity can miss elimination error. If the
                // two directions disagree beyond readout roundoff, refine
                // both independently. A genuine skew still reaches certify.
                let (norm, defect) = impedance_norms(&impedance, p);
                if f64::EPSILON * sensitivity > 1e-12 * norm || defect > 16. * f64::EPSILON * norm {
                    coupled.push(out.len());
                    out.push(Vec::new());
                    continue;
                }
            }
            out.push(impedance);
        }
        // Keep the branch currents at sensitive frequencies. Share one
        // symbolic analysis and restore the caller's sample order.
        if !coupled.is_empty() {
            let frequencies: Vec<_> = coupled.iter().map(|&i| omega[i]).collect();
            for (i, z) in coupled
                .into_iter()
                .zip(a.coupled_sweep(&frequencies, true)?)
            {
                out[i] = z;
            }
        }
        Ok(out)
    }

    /// Check the stored blocks independently of the projection. Allow
    /// roundoff `eps` relative to the largest eigenvalue of G. C must be
    /// nonnegative and L positive definite (+∞ minimum for no currents).
    /// At each frequency the Hermitian margin may be negative by at most
    /// `eps * ‖Z‖_F` and the raw transpose defect at most `eps * max(1, ‖Z‖_F)`.
    /// Z is the reduced impedance. Relative error uses the full impedance.
    pub fn certify(&self, full: &Rlc, omega: &[f64], eps: f64) -> Result<SprimCertificate> {
        if omega.is_empty() || !eps.is_finite() || eps < 0. {
            return Err(InvalidOptions);
        }
        let a = &self.reduced;
        let p = self.ports();
        if p != full.b_v.len() {
            return Err(Dimensions);
        }
        let bounds =
            |block, m: &Matrix| eigen_bounds(block, m.dim(), |i, j| Z::new(m.get(i, j), 0.));
        let (min_eig_g, max_eig_g) = bounds("reduced G", &a.g)?;
        let mut cert = SprimCertificate {
            min_eig_g,
            min_eig_c: bounds("reduced C", &a.c)?.0,
            min_eig_l: if a.l.dim() == 0 {
                f64::INFINITY
            } else {
                bounds("reduced L", &a.l)?.0
            },
            min_passivity_margin: f64::INFINITY,
            max_reciprocity_defect: 0.,
            max_relative_error: 0.,
        };
        if min_eig_g < -eps * max_eig_g || cert.min_eig_c < 0. || cert.min_eig_l <= 0. {
            return Err(NotPassive("projection"));
        }
        for (&w, (z, r)) in omega
            .iter()
            .zip(self.sweep(omega)?.into_iter().zip(full.sweep(omega)?))
        {
            let (margin, _) = eigen_bounds("Hermitian port impedance", p, |i, j| {
                (z[i * p + j] + z[j * p + i].conj()) * 0.5
            })?;
            cert.min_passivity_margin = cert.min_passivity_margin.min(margin);
            let (z_norm, defect) = impedance_norms(&z, p);
            let mut delta = 0_f64;
            let mut norm = 0_f64;
            for (&x, &target) in z.iter().zip(&r) {
                delta = delta.hypot((x - target).abs());
                norm = norm.hypot(target.abs());
            }
            if !z_norm.is_finite() || !norm.is_finite() || !defect.is_finite() {
                return Err(Numerical(format!(
                    "impedance norms at {:e} Hz (reduced {z_norm:e}, full {norm:e}, reciprocity defect {defect:e})",
                    w / std::f64::consts::TAU
                )));
            }
            if margin < -eps * z_norm {
                return Err(NotPassive("port transfer"));
            }
            let limit = eps * z_norm.max(1.);
            if defect > limit {
                return Err(Reciprocity {
                    omega: w,
                    defect,
                    limit,
                });
            }
            if delta != 0. && !(delta / norm).is_finite() {
                return Err(Numerical(format!(
                    "relative impedance error at {:e} Hz (difference {delta:e}, full norm {norm:e})",
                    w / std::f64::consts::TAU
                )));
            }
            cert.max_reciprocity_defect = cert.max_reciprocity_defect.max(defect);
            if delta != 0. {
                cert.max_relative_error = cert.max_relative_error.max(delta / norm);
            }
        }
        Ok(cert)
    }
}

#[cfg(test)]
mod segmented;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wide_touchstone::*;
    use crate::{linear::Backend, Circuit, CircuitBuilder, GROUND};
    use std::{f64::consts::TAU, fmt::Write};

    fn diagonal(values: &[f64]) -> Matrix {
        let mut a = Matrix::new(values.len());
        for (i, &x) in values.iter().enumerate() {
            a.add(i, i, x);
        }
        a
    }

    // Ten coupled sections with unit current injections at the near ends
    // and unequal resistive loads at the far ends.
    fn coupled_bus(ports: usize) -> Result<Rlc> {
        let m = 10 * ports;
        let n = m + ports;
        let mut g = Matrix::new(n);
        let mut c = diagonal(&vec![7e-15; n]);
        let mut l = diagonal(&vec![18e-12; m]);
        let mut e = Matrix::new(m);
        let mut b = vec![vec![0.; n]; ports];
        for (i, port) in b.iter_mut().enumerate() {
            port[i] = 1.;
            g.add(m + i, m + i, 1. / (38. + 2. * i as f64));
        }
        for i in 0..m {
            e.add(i, i, 1.);
            e.add(i, i + ports, -1.);
            if i % ports != 0 {
                for (u, v) in [(i, i - 1), (i - 1, i)] {
                    l.add(u, v, 3e-12);
                    c.add(u, v, -1e-15);
                }
            }
        }
        Rlc::new(g, c, l, e, b)
    }

    #[test]
    fn export_matches_touchstone_2_z_and_s_ri() -> Result<()> {
        let hz = [0., 2.5e6, 3.125e9, 20e9];
        for n in [1, 2, 4] {
            let model = coupled_bus(n)?.reduce(&[(0., 3)], 1e-11, 1)?;
            let direct = export_sprim_touchstone(&model, &hz, 37.25).unwrap();
            let sweep = model.sweep(&hz.map(|f| f * TAU))?;
            for kind in [Parameter::Z, Parameter::S] {
                let mut text =
                    format!("[Version] 2.0\n# Hz {kind:?} RI R 37.25\n[Number of Ports] {n}\n");
                if n == 2 {
                    text.push_str("[Two-Port Data Order] 12_21\n");
                }
                writeln!(text, "[Number of Frequencies] {}\n[Network Data]", hz.len()).unwrap();
                for (f, z) in hz.into_iter().zip(&sweep) {
                    write!(text, "{f}").unwrap();
                    for x in convert(z, Parameter::Z, kind, direct.references()).unwrap() {
                        write!(text, " {:.17e} {:.17e}", x.re, x.im).unwrap();
                    }
                    text.push('\n');
                }
                text.push_str("[End]\n");
                let parsed = parse_touchstone(&text, Some(n)).unwrap();
                assert_eq!(direct, parsed);
            }
        }
        Ok(())
    }

    #[test]
    fn touchstone_coupled_buses_match_full_mna_through_20_ghz() -> Result<()> {
        let hz: [_; 41] = std::array::from_fn(|i| i as f64 * 0.5e9);
        let omega = hz.map(|f| TAU * f);
        let relative = |a: &[Z], b: &[Z]| {
            let diff = a.iter().zip(b).map(|(&x, &y)| (x - y).norm2()).sum::<f64>();
            (diff / b.iter().map(|z| z.norm2()).sum::<f64>()).sqrt()
        };
        for n in [8, 16] {
            let full = coupled_bus(n)?;
            let model = full.reduce(&[(0., 4), (TAU * 12e9, 2)], 1e-11, 1)?;
            assert!(model.reduced().states() < full.states());
            let net = export_sprim_touchstone(&model, &hz, 50.).unwrap();
            assert_eq!(net.references(), vec![50.; n]);
            assert_eq!(net.samples().len(), hz.len());
            for i in 0..n {
                let load = 38. + 2. * i as f64;
                let dc = Z::new((load - 50.) / (load + 50.), 0.);
                assert!((net.samples()[0].s[i * n + i] - dc).abs() < 1e-11);
            }
            assert!(net.samples().last().unwrap().s[1].abs() > 1e-4);
            let cert = certify_sprim_touchstone(&net, 1e-12).unwrap();
            assert!(cert.max_sigma < 1. && cert.max_reciprocity_defect < 1e-12);
            for (sample, z) in net.samples().iter().zip(full.sweep(&omega)?) {
                let s = convert(&z, Parameter::Z, Parameter::S, net.references()).unwrap();
                let back =
                    convert(&sample.s, Parameter::S, Parameter::Z, net.references()).unwrap();
                assert!(relative(&back, &z) < 1e-8);
                assert!(relative(&sample.s, &s) < 1e-8);
            }
        }
        Ok(())
    }

    fn repeated_ports(n: usize) -> Result<SprimModel> {
        let g = diagonal(&[1.]);
        let c = diagonal(&[1e-9]);
        let rc = Rlc::new(g, c, Matrix::new(0), Matrix::new(0), vec![vec![1.]; n])?;
        rc.reduce(&[(0., 1)], 1e-12, 1)
    }

    fn check_export<const N: usize>(
        model: &SprimModel,
        dut: Circuit,
        z0: f64,
        analytic: impl Fn(f64) -> [Z; N],
    ) -> crate::Result<()> {
        let hz = [1e6, 1e8, 1e9, 20e9];
        let net = export_sprim_touchstone(model, &hz, z0)?;
        let ac = dut.port_sweep_with_workers(&hz, 1, &Backend::Auto)?;
        for (i, f) in hz.into_iter().enumerate() {
            let s = &net.samples()[i].s;
            assert_eq!(s.len(), N);
            for (k, exact) in analytic(TAU * f).into_iter().enumerate() {
                let rf = ac[i].s[k / net.ports()][k % net.ports()];
                assert!((s[k] - exact).abs() < 1e-11, "{f} Hz, S[{k}] vs exact");
                assert!((s[k] - rf).abs() < 1e-11, "{f} Hz, S[{k}] vs Circuit");
            }
        }
        Ok(())
    }

    #[test]
    fn touchstone_parallel_rc_matches_analytic_and_circuit() -> crate::Result<()> {
        let model = repeated_ports(1).unwrap();
        for z0 in [0.125, 1., 37.25, 1e6] {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.rf_port(p, GROUND, z0, 0.)?;
            b.resistor(p, GROUND, 1.);
            b.capacitor(p, GROUND, 1e-9);
            check_export(&model, b.build()?, z0, |w| {
                let x = w * 1e-9 * z0;
                [Z::new(1. - z0, -x) / Z::new(1. + z0, x)]
            })?;
        }
        Ok(())
    }

    #[test]
    fn touchstone_asymmetric_rlc_matches_analytic_and_circuit() -> crate::Result<()> {
        let (r1, r2, l, c, z0) = (31., 83., 3.3e-9, 1.2e-12, 50.);
        let mut dut = CircuitBuilder::new();
        let (p, q) = (dut.node("p"), dut.node("q"));
        dut.rf_port(p, GROUND, z0, 0.)?;
        dut.rf_port(q, GROUND, z0, 0.)?;
        dut.resistor(p, GROUND, r1);
        dut.inductor(p, q, l);
        dut.resistor(q, GROUND, r2);
        dut.capacitor(q, GROUND, c);

        let mut e = diagonal(&[1.]);
        e.add(0, 1, -1.);
        let ports = vec![vec![1., 0.], vec![0., 1.]];
        let g = diagonal(&[1. / r1, 1. / r2]);
        let full = Rlc::new(g, diagonal(&[0., c]), diagonal(&[l]), e, ports).unwrap();
        let model = full.reduce(&[(0., 2)], 1e-12, 1).unwrap();
        check_export(&model, dut.build()?, z0, |w| {
            // Cascade shunt R1, series L and shunt R2 || C in normalized ABCD form.
            let one = Z::new(1., 0.);
            let b = Z::new(0., w * l / z0);
            let y2 = Z::new(z0 / r2, w * c * z0);
            let a = one + b * y2;
            let c = a * (z0 / r1) + y2;
            let d = one + b * (z0 / r1);
            let sum = a + b + c + d;
            let t = one * 2. / sum;
            let s11 = (a + b - c - d) / sum;
            let s22 = (d + b - c - a) / sum;
            assert!((s11 - s22).abs() > 1e-5);
            [s11, t, t, s22]
        })
    }

    #[test]
    fn touchstone_port_limits_and_common_mode_match() -> Result<()> {
        // Z is all ones. Z₀ = n matches the uniform mode and S = Z/n - I.
        let model = repeated_ports(256)?;
        let net = export_sprim_touchstone(&model, &[0.], 256.).unwrap();
        assert_eq!(net.ports(), 256);
        for (k, &s) in net.samples()[0].s.iter().enumerate() {
            let expected = 1. / 256. - f64::from(k / 256 == k % 256);
            assert!((s - Z::new(expected, 0.)).abs() < 1e-12);
        }
        certify_sprim_touchstone(&net, 1e-12).unwrap();
        assert!(export_sprim_touchstone(&repeated_ports(257)?, &[0.], 50.).is_err());
        Ok(())
    }

    #[test]
    fn touchstone_rejects_bad_grids_references_and_singular_solve() -> Result<()> {
        let mut model = repeated_ports(1)?;
        for grid in [&[][..], &[-0.], &[-1.], &[0., 0.], &[2., 1.]] {
            assert!(export_sprim_touchstone(&model, grid, 50.).is_err());
        }
        for f in [f64::NAN, f64::INFINITY, f64::MAX] {
            assert!(export_sprim_touchstone(&model, &[0., f], 50.).is_err());
        }
        for z0 in [0., -0., -1., f64::NAN, f64::INFINITY] {
            assert!(export_sprim_touchstone(&model, &[0.], z0).is_err());
        }
        // A negative conductance makes Z + Z₀I singular only for Z₀ = 50 Ω.
        model.reduced.g = diagonal(&[-0.02]);
        assert_eq!(model.sweep(&[0.])?[0], [Z::new(-50., 0.)]);
        assert!(export_sprim_touchstone(&model, &[0.], 50.).is_err());
        assert!(export_sprim_touchstone(&model, &[0.], 0.02).is_ok());
        Ok(())
    }

    #[test]
    fn projected_modes_clip_only_relative_roundoff() -> Result<()> {
        for scale in [1e-18, 1e-13, 1e6] {
            // Eigenvalues are scale ± coupling even though both diagonals are positive.
            let pair = |coupling| {
                let mut a = diagonal(&[scale, scale]);
                a.add(0, 1, coupling);
                a.add(1, 0, coupling);
                a
            };
            let (d, _) = psd_modes(&pair(scale * (1. + 8. * f64::EPSILON)), "C")?;
            assert_eq!(d.nnz(), 1);
            assert!(((d.get(0, 0) + d.get(1, 1)) / scale - 2.).abs() < 1e-14);
            assert_eq!(
                psd_modes(&pair(scale * (1. + 512. * f64::EPSILON)), "C").unwrap_err(),
                NotPassive("projection")
            );
        }
        Ok(())
    }

    #[test]
    fn certificate_rejects_negative_femtofarads_in_a_singular_rc_model() -> Result<()> {
        let mut c = diagonal(&[5e-14, 5e-14]);
        c.add(0, 1, -5e-14);
        c.add(1, 0, -5e-14);
        let full = Rlc::new(
            diagonal(&[1., 1.]),
            c,
            Matrix::new(0),
            Matrix::new(0),
            vec![vec![1., 0.], vec![0., 1.]],
        )?;
        let mut rom = full.reduce(&[(0., 1)], 1e-12, 1)?;
        let cert = rom.certify(&full, &[0., 1e13], 1e-13)?;
        assert_eq!(cert.min_eig_c, 0.);
        assert_eq!(cert.min_eig_l, f64::INFINITY);
        assert!(cert.max_relative_error < 1e-13);

        // Corrupt the stored block after reduction. A DC sweep alone cannot see C.
        rom.reduced.c = diagonal(&[1e-13, -1e-15]);
        assert_eq!(
            rom.certify(&full, &[0.], 1e-13),
            Err(NotPassive("projection"))
        );
        rom.reduced.c = diagonal(&[1e-13, 0.]);
        rom.reduced.g = diagonal(&[1e-13, -1e-15]);
        assert_eq!(
            rom.certify(&full, &[0.], 1e-13),
            Err(NotPassive("projection"))
        );
        Ok(())
    }

    #[test]
    fn reciprocity_tolerance_scales_with_the_port_transfer() -> Result<()> {
        // The two evaluation orders of 3 * (1/3) * 7 differ by one ulp.
        let full = Rlc::new(
            diagonal(&[3.]),
            Matrix::new(1),
            Matrix::new(0),
            Matrix::new(0),
            vec![vec![3. * 1024.], vec![7. * 1024.]],
        )?;
        let rom = full.reduce(&[(0., 1)], 1e-12, 1)?;
        let cert = rom.certify(&full, &[1.], 1e-13)?;
        assert!(cert.max_reciprocity_defect > 1e-13);
        Ok(())
    }

    #[test]
    fn deflation_is_relative_and_reorthogonalized() -> Result<()> {
        let mut q = vec![];
        for x in [
            [1., 1., 0.],
            [1e-24, 1e-24, 1e-38],
            [1., 1., 1e-9],
            [1., -1., 1.],
        ] {
            append(&mut q, x.to_vec(), 1e-12)?;
        }
        assert_eq!(q.len(), 3);
        for (i, x) in q.iter().enumerate() {
            for (j, y) in q.iter().enumerate() {
                assert!((dot(x, y) - f64::from(i == j)).abs() < 1e-14);
            }
        }
        Ok(())
    }

    #[test]
    fn hermitian_margin_includes_imaginary_coupling() {
        let h = [
            Z::new(1., 0.),
            Z::new(0., 2.),
            Z::new(0., -2.),
            Z::new(1., 0.),
        ];
        assert!((eigen_bounds("H", 2, |i, j| h[2 * i + j]).unwrap().0 + 1.).abs() < 1e-14);
    }

    #[test]
    fn near_dc_cancellation_can_affect_both_transmission_directions_equally() -> Result<()> {
        let mut e = diagonal(&[1.]);
        e.add(0, 1, -1.);
        let full = Rlc::new(
            diagonal(&[1., 1.]),
            diagonal(&[0., 1.]),
            diagonal(&[1.]),
            e,
            vec![vec![1., 0.], vec![0., 1.]],
        )?;
        let rom = full.reduce(&[(0., 1)], 1e-11, 1)?;
        let grid = [1e-7, 1., -1e-7, 0., 0.1];
        let cert = rom.certify(&full, &grid, 1e-13)?;
        assert!(cert.max_relative_error < 1e-13);
        Ok(())
    }

    #[test]
    fn one_branch_dc_and_repeated_ports() -> Result<()> {
        let scalar = |x| {
            let mut a = Matrix::new(1);
            a.add(0, 0, x);
            a
        };
        let a = Rlc::new(
            scalar(2.),
            scalar(0.5),
            scalar(3.),
            scalar(1.),
            vec![vec![1.], vec![2.]],
        )?;
        let rom = a.reduce(&[(0., 3), (0., 3)], 1e-12, 1)?;
        assert_eq!(rom.reduced.states(), 2);
        let y = rom.sweep(&[0., 2., -2.])?;
        assert_eq!(y[0], vec![Z::default(); 4]);
        let exact = Z::new(1., 0.) / Z::new(2., 1. - 1. / 6.);
        for (k, &scale) in [1., 2., 2., 4.].iter().enumerate() {
            assert!((y[1][k] - exact * scale).abs() < 1e-14);
            assert_eq!(y[2][k], y[1][k].conj());
        }
        Ok(())
    }

    #[test]
    fn conductive_cancellation_refines_both_port_solutions() -> Result<()> {
        // A strong link between two unit shunts. Keep these coordinates
        // to expose the cancellation even when both readouts agree.
        let link = 1e7;
        let mut g = diagonal(&[link + 1.; 2]);
        g.add(0, 1, -link);
        g.add(1, 0, -link);
        let full = Rlc::new(
            g,
            Matrix::new(2),
            Matrix::new(0),
            Matrix::new(0),
            vec![vec![1., 0.], vec![0., 1.]],
        )?;
        let mut rom = SprimModel {
            reduced: full.clone(),
            stiffness: full.stiffness()?,
            dc: None,
        };
        let differential = 1. / (2. * link + 1.);
        let z = rom.sweep(&[TAU])?;
        for (i, &value) in z[0].iter().enumerate() {
            let sign = if i == 0 || i == 3 { 1. } else { -1. };
            let exact = 0.5 * (1. + sign * differential);
            assert!((value - Z::new(exact, 0.)).abs() < 1e-14);
        }

        // A genuine skew must still reach the certificate.
        rom.reduced.g.add(0, 1, 0.01);
        let err = rom.certify(&full, &[TAU], 1e-12).unwrap_err();
        assert!(
            matches!(err, Reciprocity { omega, defect, limit } if omega == TAU && defect > limit)
        );
        assert!(err
            .to_string()
            .contains("reciprocity check failed at 1e0 Hz"));
        Ok(())
    }
}
