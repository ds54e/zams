use super::*;
use crate::passive::eigen;

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(x, y)| x * y).sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0., |r, &a| r.hypot(a))
}

// Hermitian inner products on packed Bloch vectors keep Arnoldi in the
// selected k sector. Ordinary real vectors have an empty imaginary block.
fn orthogonalize(
    v: &mut [f64],
    basis: &[Vec<f64>],
    n: usize,
    mut coefficient: impl FnMut(usize, Complex64),
) {
    for _ in 0..2 {
        for (i, q) in basis.iter().enumerate() {
            let (qr, qi) = q.split_at(n);
            let (vr, vi) = v.split_at(n);
            let h = Complex64::new(dot(qr, vr) + dot(qi, vi), dot(qr, vi) - dot(qi, vr));
            coefficient(i, h);
            for (x, &y) in v.iter_mut().zip(q) {
                *x -= h.re * y;
            }
            if h.im != 0. {
                let (vr, vi) = v.split_at_mut(n);
                for ((r, i), (&a, &b)) in vr.iter_mut().zip(vi).zip(qr.iter().zip(qi)) {
                    *r += h.im * b;
                    *i -= h.im * a;
                }
            }
        }
    }
}

impl Monodromy {
    /// Largest eight Ritz values by modulus (all values for dimension < 8).
    /// `krylov_dim` sets the maximum number of M*v products. Use the full
    /// dimension for an exact projection on small problems; increase it to
    /// check convergence on large ones. A Bloch solve returns the spectrum
    /// of the selected k sector with its algebraic multiplicity.
    pub fn top_multipliers(&self, krylov_dim: usize) -> Result<Vec<Complex64>> {
        let n = self.cell_dimension();
        let m = n.min(krylov_dim);
        if m < n.min(8) || m == 0 {
            return Err(
                error("Floquet Krylov dimension must cover the requested top eight").into(),
            );
        }
        // A deterministic dense start also excites antisymmetric modes.
        let mut seed: Vec<_> = (0..self.dimension())
            .map(|i| ((i + 1) as f64 * std::f64::consts::SQRT_2).sin())
            .collect();
        let mut basis = Vec::with_capacity(m);
        let mut h = vec![vec![Complex64::default(); m]; m];
        let mut axis = 0;
        for j in 0..m {
            let length = norm(&seed);
            for x in &mut seed {
                *x /= length;
            }
            basis.push(seed);
            let mut v = self.apply(&basis[j])?;
            let scale = norm(&v);
            if !scale.is_finite() {
                return Err(error("Arnoldi product norm overflow").into());
            }
            orthogonalize(&mut v, &basis, n, |i, a| h[i][j] += a);
            if j + 1 == m {
                break;
            }
            let residual = norm(&v);
            if residual > 64. * f64::EPSILON * scale {
                h[j + 1][j].re = residual;
            } else {
                // Invariant subspace. Continue in its orthogonal complement
                // to retain repeated eigenvalues and the null space of a DAE.
                loop {
                    if axis == n {
                        return Err(error("Arnoldi basis lost rank").into());
                    }
                    v.fill(0.);
                    v[axis] = 1.;
                    axis += 1;
                    orthogonalize(&mut v, &basis, n, |_, _| {});
                    if norm(&v) > f64::EPSILON.sqrt() {
                        break;
                    }
                }
            }
            seed = v;
        }
        let mut values = eigen(h)?;
        values.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
        values.truncate(8);
        Ok(values)
    }
}
