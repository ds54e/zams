//! GCRO-DR in independent real Fourier coordinates (Parks et al., 2006,
//! doi:10.1137/040607277). The operator can include a fixed right inverse.
use super::{newton::norm, Z};

type Vector = Vec<f64>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GcroError {
    InvalidParameters,
    NonFinite,
    Singular,
    Stagnation,
    IterationLimit,
}

/// Work for one linear solve. Matvecs include refreshed images and checks.
#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub struct KrylovWork {
    pub matvecs: usize,
    pub iterations: usize,
    pub restarts: usize,
    /// Number of independent vectors carried in from the preceding solve.
    pub recycled: usize,
    /// HB retried with a full-width restart after a short cycle failed.
    pub fallback: bool,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn add(x: &mut [f64], a: f64, y: &[f64]) {
    for (x, y) in x.iter_mut().zip(y) {
        *x += a * y;
    }
}

fn divide(x: &mut [f64], d: f64) {
    for a in x {
        *a /= d;
    }
}

// Paired columns with A U = C and C' C = I. Apply every change of basis
// to both sides, even when the new operator changes the rank.
#[derive(Default)]
struct Space {
    u: Vec<Vector>,
    c: Vec<Vector>,
}

impl Space {
    fn insert(&mut self, mut u: Vector, mut c: Vector) {
        let scale = norm(&c);
        for _ in 0..2 {
            for (p, q) in self.u.iter().zip(&self.c) {
                let t = dot(q, &c);
                add(&mut u, -t, p);
                add(&mut c, -t, q);
            }
        }
        let d = norm(&c);
        if d.is_finite() && d > 64. * f64::EPSILON * scale {
            divide(&mut u, d);
            divide(&mut c, d);
            if u.iter().all(|a| a.is_finite()) {
                self.u.push(u);
                self.c.push(c);
            }
        }
    }

    // The augmented Arnoldi relation after QR is A Z = Q R. We already
    // have Y = Z R^-1 and Q in (u,c). The harmonic condition
    // Q' (Q z - theta Y z) = 0 gives the reciprocal pencil Q' Y,
    // including the old recycle columns. No normal equations or extra A.
    fn harmonic(&self, k: usize, m: usize) -> Self {
        let mut next = Self::default();
        if k == 0 || self.u.is_empty() {
            return next;
        }
        let a: Vec<Vec<Z>> = self
            .c
            .iter()
            .map(|q| self.u.iter().map(|y| Z::new(dot(q, y), 0.)).collect())
            .collect();
        let Ok(mut roots) = crate::passive::eigen(a.clone()) else {
            // An unresolved projection restarts as ordinary GMRES.
            return next;
        };
        roots.sort_by(|x, y| y.abs().total_cmp(&x.abs()));
        for mut root in roots {
            if next.u.len() >= k || root.abs() == 0. {
                break;
            }
            if root.im.abs() <= 128. * f64::EPSILON * root.abs() {
                root.im = 0.;
            }
            // A conjugate pair spans two real directions. Keep both when
            // there is room for the pair and one more Arnoldi direction.
            if root.im < 0. || (root.im > 0. && next.u.len() + 2 >= m) {
                continue;
            }
            let Some(z) = eigenvector(&a, root) else {
                continue;
            };
            for imag in [false, true]
                .into_iter()
                .take(1 + usize::from(root.im != 0.))
            {
                let combine = |cols: &[Vector]| {
                    let mut v = vec![0.; cols[0].len()];
                    for (q, w) in cols.iter().zip(&z) {
                        add(&mut v, if imag { w.im } else { w.re }, q);
                    }
                    v
                };
                next.insert(combine(&self.u), combine(&self.c));
            }
        }
        next
    }
}

// Complete pivoting on the tiny shifted matrix. Set the least constrained
// coordinate to one and check the omitted equation in original order.
fn eigenvector(a: &[Vec<Z>], root: Z) -> Option<Vec<Z>> {
    let n = a.len();
    let mut t = a.to_vec();
    let mut perm: Vec<_> = (0..n).collect();
    for (i, row) in t.iter_mut().enumerate() {
        row[i] -= root;
    }
    for j in 0..n - 1 {
        let (mut p, mut q, mut best) = (j, j, 0.);
        for (i, row) in t.iter().enumerate().skip(j) {
            for (l, z) in row.iter().enumerate().skip(j) {
                let size = z.re.abs().max(z.im.abs());
                if size > best {
                    (p, q, best) = (i, l, size);
                }
            }
        }
        if best == 0. {
            break;
        }
        t.swap(j, p);
        for row in &mut t {
            row.swap(j, q);
        }
        perm.swap(j, q);
        let (pivot, rest) = t[j..].split_first_mut()?;
        for row in rest {
            let f = row[j] / pivot[j];
            for i in j + 1..n {
                row[i] -= f * pivot[i];
            }
        }
    }
    let mut v = vec![Z::default(); n];
    v[perm[n - 1]].re = 1.;
    for i in (0..n - 1).rev() {
        if t[i][i] != Z::default() {
            let mut s = Z::default();
            for j in i + 1..n {
                s -= t[i][j] * v[perm[j]];
            }
            v[perm[i]] = s / t[i][i];
        }
    }
    for (row, &x) in a.iter().zip(&v) {
        let mut r = root * x;
        let mut scale = root.abs();
        for (&b, &y) in row.iter().zip(&v) {
            r -= b * y;
            scale += b.abs() * y.abs();
        }
        if !r.is_finite() || r.abs() > 1e-8 * scale {
            return None;
        }
    }
    Some(v)
}

/// A solve-local sequence of real GCRO-DR(m,k) systems. Reuse this object
/// for consecutive operators in the same coordinates. Setting k=0 selects
/// restarted GMRES(m). A conjugate pair can take one extra slot. Always
/// reserve an Arnoldi direction. A dimension change drops the saved space.
pub struct GcroDr {
    m: usize,
    k: usize,
    saved: Vec<Vector>,
    work: KrylovWork,
}

impl GcroDr {
    pub fn new(m: usize, k: usize) -> Self {
        Self {
            m,
            k,
            saved: Vec::new(),
            work: KrylovWork::default(),
        }
    }

    pub fn work(&self) -> KrylovWork {
        self.work
    }

    // A short restart can stall on a steep junction. Spend only the
    // remaining Newton budget on a clean, wider cycle with the same test.
    pub(super) fn solve_hb(
        &mut self,
        b: &[f64],
        mut apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<Vector, GcroError> {
        let result = self.solve(b, 1e-10, 16 * self.m, &mut apply);
        let left = 16 * super::NEWTON_RESTART - self.work.iterations;
        if left == 0
            || !matches!(
                result,
                Err(GcroError::IterationLimit | GcroError::Stagnation)
            )
        {
            return result;
        }
        let mut plain = Self::new(super::NEWTON_RESTART, 0);
        // A high impedance can put the KCL target below cancellation
        // noise in the KVL products. Only the Newton retry may return a
        // stalled direction, subject to the same guard as block GMRES.
        let retry = plain.solve_with_stall_limit(b, 1e-10, left, super::NEWTON_STALL_RTOL, apply);
        self.work.matvecs += plain.work.matvecs;
        self.work.iterations += plain.work.iterations;
        self.work.restarts += 1 + plain.work.restarts;
        self.work.fallback = true;
        retry
    }

    /// Start at zero. max_iters counts Arnoldi steps. Only a fresh product
    /// satisfying ||b - Ax|| / ||b|| <= tol can accept a nonzero RHS.
    pub fn solve(
        &mut self,
        b: &[f64],
        tol: f64,
        max_iters: usize,
        apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<Vector, GcroError> {
        self.solve_with_stall_limit(b, tol, max_iters, 0., apply)
    }

    fn solve_with_stall_limit(
        &mut self,
        b: &[f64],
        tol: f64,
        max_iters: usize,
        stall_rtol: f64,
        mut apply: impl FnMut(&[f64], &mut [f64]),
    ) -> Result<Vector, GcroError> {
        use GcroError::*;
        self.work = KrylovWork::default();
        let saved = std::mem::take(&mut self.saved);
        let n = b.len();
        if n == 0 || self.k >= self.m || !(tol > 0. && tol < 1.) {
            return Err(InvalidParameters);
        }
        if max_iters == 0 {
            return Err(IterationLimit);
        }
        let m = self.m.min(n);
        let keep = self.k.min(m - 1);
        let rhs = norm(b);
        if !rhs.is_finite() {
            return Err(NonFinite);
        }
        let mut x = vec![0.; n];
        if rhs == 0. {
            return Ok(x);
        }
        let mut product = |v: &[f64]| -> Result<Vector, GcroError> {
            if !v.iter().all(|a| a.is_finite()) {
                return Err(NonFinite);
            }
            let mut w = vec![f64::NAN; n];
            self.work.matvecs += 1;
            apply(v, &mut w);
            if !w.iter().all(|a| a.is_finite()) {
                return Err(NonFinite);
            }
            Ok(w)
        };
        let mut space = Space::default();
        for u in saved.into_iter().filter(|v| v.len() == n) {
            let c = product(&u)?;
            space.insert(u, c);
        }
        self.work.recycled = space.u.len();
        let mut residual = b.to_vec();
        let mut before = rhs;
        let mut stalled = false;
        loop {
            let k = space.u.len();
            for _ in 0..2 {
                for (u, c) in space.u.iter().zip(&space.c) {
                    let a = dot(c, &residual);
                    add(&mut residual, -a, c);
                    add(&mut x, a, u);
                }
            }
            let mut beta = norm(&residual);
            if !beta.is_finite() {
                return Err(NonFinite);
            }
            let mut breakdown = false;
            if beta / rhs > tol {
                divide(&mut residual, beta);
                let mut tail = residual.clone();
                let mut v = vec![residual];
                let mut rotations = Vec::new();
                for j in 0..(m - k).min(max_iters - self.work.iterations) {
                    let mut w = product(&v[j])?;
                    self.work.iterations += 1;
                    let scale = norm(&w);
                    let mut h = vec![0.; k + j + 1];
                    for _ in 0..2 {
                        for (a, q) in h.iter_mut().zip(space.c[..k].iter().chain(&v)) {
                            let t = dot(q, &w);
                            *a += t;
                            add(&mut w, -t, q);
                        }
                    }
                    let sub = norm(&w);
                    for (i, &(c, s)) in rotations.iter().enumerate() {
                        let p = k + i;
                        (h[p], h[p + 1]) = (c * h[p] + s * h[p + 1], c * h[p + 1] - s * h[p]);
                    }
                    let d = h[k + j].hypot(sub);
                    if !d.is_finite() || !scale.is_finite() {
                        return Err(NonFinite);
                    }
                    if d <= 32. * f64::EPSILON * scale {
                        return Err(Singular);
                    }
                    let (c, s) = (h[k + j] / d, sub / d);
                    rotations.push((c, s));
                    // Incremental augmented QR. The triangular update
                    // includes -U (C' A V), which cancels the projected part.
                    let mut y = v[j].clone();
                    for (q, &a) in space.u.iter().zip(&h) {
                        add(&mut y, -a, q);
                    }
                    divide(&mut y, d);
                    add(&mut x, c * beta, &y);
                    space.u.push(y);
                    if sub != 0. {
                        divide(&mut w, sub);
                    }
                    let mut q = tail.clone();
                    for ((a, t), &b) in q.iter_mut().zip(&mut tail).zip(&w) {
                        (*a, *t) = (c * *a + s * b, c * b - s * *a);
                    }
                    space.c.push(q);
                    beta *= -s;
                    breakdown = sub <= 32. * f64::EPSILON * scale;
                    if breakdown || beta.abs() / rhs <= tol {
                        break;
                    }
                    v.push(w);
                }
            }
            residual = product(&x)?;
            for (r, &b) in residual.iter_mut().zip(b) {
                *r = b - *r;
            }
            let after = norm(&residual);
            if !after.is_finite() {
                return Err(NonFinite);
            }
            if after / rhs <= tol {
                self.saved = space.harmonic(keep, m).u;
                return Ok(x);
            }
            if self.work.iterations == max_iters {
                return Err(IterationLimit);
            }
            if after >= before * (1. - 32. * f64::EPSILON) {
                if stalled || breakdown {
                    if after <= stall_rtol * rhs {
                        return Ok(x);
                    }
                    return Err(Stagnation);
                }
                stalled = true;
                space = Space::default();
            } else {
                stalled = false;
                space = space.harmonic(keep, m);
            }
            before = after;
            self.work.restarts += 1;
        }
    }
}
