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
//! All port matrices are row-major. Frequencies are angular (rad/s).

use crate::linear::{all_finite, parallel, Matrix};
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
    Numerical,
}

impl std::fmt::Display for SprimError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "SPRIM {self:?}")
    }
}
impl std::error::Error for SprimError {}

/// Validated sparse RLC blocks in the pencil [G + sC, Eᵀ; -E, sL].
/// E has one row per branch, indexed by node. Each dense column of Bv
/// is one port, with one entry per node. The transfer is Bᵀ A(s)⁻¹ B.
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
    let av: Columns = right.iter().map(|x| a.product(x)).collect();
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
        .map_err(|_| Numerical)?;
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
            return Err(Numerical);
        }
        let b_v: Columns = self
            .b_v
            .iter()
            .map(|b| v.iter().map(|u| dot(u, b)).collect())
            .collect();
        for b in &b_v {
            finite(b)?;
        }
        let reduced = Rlc {
            g: project(&self.g, &v, &v, true)?,
            c: project(&self.c, &v, &v, true)?,
            l: project(&self.l, &j, &j, true)?,
            e: project(&self.e, &j, &v, false)?,
            b_v,
        };
        let stiffness = reduced.stiffness()?;
        Ok(SprimModel { reduced, stiffness })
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

    /// Direct complex MNA solve including DC, with one symbolic analysis.
    pub fn sweep(&self, omega: &[f64]) -> Result<Vec<Vec<Z>>> {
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
        let mut lu = ComplexGpLu::analyze(&pattern).map_err(|_| Numerical)?;
        let mut a = stamps.clone();
        let mut work = vec![Z::default(); self.states()];
        let mut rhs = work.clone();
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
            let mut y = vec![Z::default(); p * p];
            for (k, b) in ports.iter().enumerate() {
                rhs.fill(Z::default());
                for &(i, x) in b {
                    rhs[perm[i]].re = x;
                }
                lu.solve(&mut rhs, &mut work);
                if rhs.iter().any(|z| !z.is_finite()) {
                    return Err(NonFinite);
                }
                for (i, u) in ports.iter().enumerate() {
                    y[i * p + k] = u.iter().fold(Z::default(), |s, &(j, v)| s + rhs[j] * v);
                }
            }
            if y.iter().any(|x| !x.is_finite()) {
                return Err(NonFinite);
            }
            out.push(y);
        }
        Ok(out)
    }
}

fn min_eigen(n: usize, entry: impl Fn(usize, usize) -> Z) -> Result<f64> {
    let a = (0..n)
        .map(|i| (0..n).map(|j| entry(i, j)).collect())
        .collect();
    let roots = crate::passive::eigen(a).map_err(|_| Numerical)?;
    Ok(roots.iter().map(|z| z.re).fold(f64::INFINITY, f64::min))
}

impl SprimModel {
    pub fn reduced(&self) -> &Rlc {
        &self.reduced
    }

    /// Eliminate the inductors away from DC. Near zero the 1/ω term can
    /// overwhelm the conductive part, so solve the coupled equations there.
    pub fn sweep(&self, omega: &[f64]) -> Result<Vec<Vec<Z>>> {
        finite(omega)?;
        let a = &self.reduced;
        let n = a.g.dim();
        let p = a.b_v.len();
        let mut rows = vec![vec![Z::default(); n + p]; n];
        let k = (0..n).map(|i| self.stiffness[i][i]).fold(0., f64::max);
        let g = (0..n).map(|i| a.g.get(i, i)).fold(0., f64::max);
        let c = (0..n).map(|i| a.c.get(i, i)).fold(0., f64::max);
        let mut out = Vec::with_capacity(omega.len());
        for &w in omega {
            if w == 0. || k * f64::EPSILON.sqrt() > w.abs() * (g + w.abs() * c) {
                out.extend(a.sweep(&[w])?);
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
            let mut y = vec![Z::default(); p * p];
            for i in (0..n).rev() {
                let (head, tail) = rows.split_at_mut(i + 1);
                let (u, x) = head[i].split_at_mut(n);
                for (&f, row) in u[i + 1..].iter().zip(tail) {
                    for (z, &v) in x.iter_mut().zip(&row[n..]) {
                        *z -= f * v;
                    }
                }
                for (row, b) in y.chunks_exact_mut(p).zip(&a.b_v) {
                    for (z, &v) in row.iter_mut().zip(x.iter()) {
                        *z += v * b[i];
                    }
                }
            }
            if y.iter().any(|x| !x.is_finite()) {
                return Err(NonFinite);
            }
            out.push(y);
        }
        Ok(out)
    }

    /// Check eigenvalues, raw transpose defect and the Hermitian part of
    /// the port transfer. Allow absolute roundoff `eps` in the PSD and
    /// reciprocity checks. L must be strictly positive definite. The
    /// relative error uses Frobenius norms at each frequency. An empty
    /// current space has minimum eigenvalue +∞.
    pub fn certify(&self, full: &Rlc, omega: &[f64], eps: f64) -> Result<SprimCertificate> {
        if omega.is_empty() || !eps.is_finite() || eps < 0. {
            return Err(InvalidOptions);
        }
        let a = &self.reduced;
        let p = a.b_v.len();
        if p != full.b_v.len() {
            return Err(Dimensions);
        }
        let minimum = |m: &Matrix| min_eigen(m.dim(), |i, j| Z::new(m.get(i, j), 0.));
        let mut cert = SprimCertificate {
            min_eig_g: minimum(&a.g)?,
            min_eig_c: minimum(&a.c)?,
            min_eig_l: minimum(&a.l)?,
            min_passivity_margin: f64::INFINITY,
            max_reciprocity_defect: 0.,
            max_relative_error: 0.,
        };
        if cert.min_eig_g < -eps || cert.min_eig_c < -eps || cert.min_eig_l <= 0. {
            return Err(NotPassive("projection"));
        }
        for (y, r) in self.sweep(omega)?.into_iter().zip(full.sweep(omega)?) {
            let margin = min_eigen(p, |i, j| (y[i * p + j] + y[j * p + i].conj()) * 0.5)?;
            cert.min_passivity_margin = cert.min_passivity_margin.min(margin);
            let mut defect = 0_f64;
            let mut delta = 0_f64;
            let mut norm = 0_f64;
            for (k, (&x, &target)) in y.iter().zip(&r).enumerate() {
                defect = defect.hypot((x - y[k % p * p + k / p]).abs());
                delta = delta.hypot((x - target).abs());
                norm = norm.hypot(target.abs());
            }
            if margin < -eps {
                return Err(NotPassive("port transfer"));
            }
            if defect > eps || !norm.is_finite() || (delta != 0. && !(delta / norm).is_finite()) {
                return Err(Numerical);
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
mod tests {
    use super::*;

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
        assert!((min_eigen(2, |i, j| h[2 * i + j]).unwrap() + 1.).abs() < 1e-14);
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
}
