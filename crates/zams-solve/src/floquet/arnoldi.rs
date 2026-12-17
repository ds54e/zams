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

// For H y = mu y the Arnoldi relation gives ||M V y - mu V y||
// = beta |y_last|. Recover y backwards from the upper Hessenberg rows,
// and include the unused first equation in the residual check. A zero
// subdiagonal splits off an invariant leading block. Earlier blocks have
// no Arnoldi tail, and omitting their components from the normalization
// of a later block is conservative.
fn converged(h: &[Vec<Complex64>], mu: Complex64, beta: f64) -> bool {
    let mut y = vec![Complex64::default(); h.len()];
    let mut end = h.len();
    while end > 0 {
        y[end - 1] = Complex64::new(1., 0.);
        let mut length = 1_f64;
        for i in (0..end).rev() {
            let mut r = mu * y[i];
            for (&a, &v) in h[i][i..end].iter().zip(&y[i..end]) {
                r -= a * v;
            }
            if i == 0 || h[i][i - 1] == Complex64::default() {
                let tail = if end == h.len() { beta } else { 0. };
                let residual = r.abs().hypot(tail) / length;
                // An overflowing Ritz vector norm would make even a large
                // finite residual look exactly zero.
                if length.is_finite() && residual <= 1e-9 * mu.abs().max(1.) {
                    return true;
                }
                end = i;
                break;
            }
            y[i - 1] = r / h[i][i - 1];
            length = length.hypot(y[i - 1].abs());
        }
    }
    false
}

fn leading(h: Vec<Vec<Complex64>>) -> Result<Vec<Complex64>> {
    if h.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite Floquet Arnoldi projection").into());
    }
    let mut values = eigen(h)?;
    if values.iter().any(|z| !z.abs().is_finite()) {
        return Err(error("non-finite Floquet multiplier magnitude").into());
    }
    values.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
    values.truncate(8);
    Ok(values)
}

impl Monodromy {
    /// Largest eight Ritz values by modulus (all values for dimension < 8).
    /// Start with `krylov_dim` products and allow up to two doublings
    /// for unresolved Ritz pairs. After breakdown allow up to eight
    /// chains of the initial dimension. A full projection gives
    /// the selected sector's spectrum with algebraic multiplicity.
    pub fn top_multipliers(&self, krylov_dim: usize) -> Result<Vec<Complex64>> {
        let n = self.cell_dimension();
        let mut m = n.min(krylov_dim);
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
        let mut starts = 1;
        let mut axis = 0;
        let mut limit = n.min(m.saturating_mul(4));
        let restart_limit = n.min(m.saturating_mul(8));
        for j in 0..restart_limit {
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
            if j + 1 == n {
                return leading(h);
            }
            let residual = norm(&v);
            let breakdown = residual <= 64. * f64::EPSILON * scale;
            if breakdown {
                limit = restart_limit;
            }
            if j + 1 == m {
                // One invariant Krylov chain can supply only one copy of
                // each semisimple eigenvalue. A zero tail alone does not
                // establish multiplicity. Allow up to eight independent starts.
                if (!breakdown && starts == 1) || starts >= 8 {
                    let values = leading(h.clone())?;
                    if values.iter().all(|&mu| converged(&h, mu, residual)) {
                        return Ok(values);
                    }
                }
                if m == limit {
                    break;
                }
                m = limit.min(m.saturating_mul(2));
                h.resize_with(m, Vec::new);
                for row in &mut h {
                    row.resize(m, Complex64::default());
                }
            }
            if !breakdown {
                h[j + 1][j].re = residual;
            } else {
                // Coordinate vectors can repeatedly sample the same eigenspace
                // when equal modes occupy contiguous rows. Use a reproducible
                // dense start across the whole complement, with axes as a
                // rank fallback. Leave the Hessenberg subdiagonal zero.
                let key = crate::noise::mix(starts);
                starts += 1;
                for (i, x) in v.iter_mut().enumerate() {
                    *x = crate::noise::normal(key ^ i as u64);
                }
                orthogonalize(&mut v, &basis, n, |_, _| {});
                while norm(&v) <= f64::EPSILON.sqrt() {
                    if axis == n {
                        return Err(error("Arnoldi basis lost rank").into());
                    }
                    v.fill(0.);
                    v[axis] = 1.;
                    axis += 1;
                    orthogonalize(&mut v, &basis, n, |_, _| {});
                }
            }
            seed = v;
        }
        Err(error(format!(
            "Floquet Arnoldi did not converge in {limit} products"
        ))
        .into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, GROUND};

    #[test]
    fn overflow_cannot_certify_a_ritz_pair() {
        // Back substitution at mu=0 yields (a, a, 1), whose norm overflows.
        // Its relative residual is about 1/sqrt(2).
        let a = 1.3e308;
        let h = [[0., 1., 0.], [1., -1., 0.], [0., 1., -a]]
            .map(|row| row.map(|v| Complex64::new(v, 0.)).to_vec());
        assert!(!converged(&h, Complex64::default(), 0.));
        assert!(leading(vec![vec![Complex64::new(f64::NAN, 0.)]]).is_err());
    }

    #[test]
    fn repeated_leading_rc_modes_survive_early_breakdown() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for i in 0..40 {
            let node = b.node(&format!("v{i}"));
            b.capacitor(node, GROUND, 1.);
            b.resistor(node, GROUND, if i < 32 { 1. / 3. } else { 1. });
        }
        check_repeated_modes(b, 0.5)
    }

    #[test]
    fn eight_krylov_chains_recover_all_leading_rc_modes() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for i in 0..64 {
            let node = b.node(&format!("v{i}"));
            // A unit BE step gives R/(R+1) = 1/16, 3/16, ..., 15/16.
            let k = (2 * (i / 8) + 1) as f64;
            b.capacitor(node, GROUND, 1.);
            b.resistor(node, GROUND, k / (16. - k));
        }
        check_repeated_modes(b, 15. / 16.)
    }

    fn check_repeated_modes(b: CircuitBuilder, expected: f64) -> Result<()> {
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            let orbit = PeriodicOrbit::settle(
                &mut sim,
                WarmStart {
                    period: 1.,
                    max_periods: 1,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
            )?;
            let map = orbit.monodromy(Boundary::Periodic)?;
            let mut bits = Vec::new();
            for dim in [8, 32] {
                let values = map.top_multipliers(dim)?;
                assert_eq!(values.len(), 8);
                assert!(
                    values
                        .iter()
                        .all(|&v| (v - Complex64::new(expected, 0.)).abs() < 1e-12),
                    "{values:?}"
                );
                bits.extend(values.iter().map(|v| [v.re.to_bits(), v.im.to_bits()]));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }
}
