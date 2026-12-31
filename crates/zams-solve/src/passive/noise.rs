use crate::detmath;
use crate::{error, Complex64 as C, Result};

/// Columns of a square root of the one-sided Bosma covariance. Work in
/// dimensionless power units until after checking the loss eigenvalues.
pub(super) fn bosma_modes(s: &[C], n: usize, amplitude: f64) -> Result<Vec<Vec<C>>> {
    let mut loss = vec![vec![C::default(); n]; n];
    let mut modes = loss.clone(); // Eigenvectors stored as columns.
    let mut scale = 0.0_f64;
    for i in 0..n {
        modes[i][i].re = 1.;
        for j in 0..=i {
            let product = s[i * n..(i + 1) * n]
                .iter()
                .zip(&s[j * n..(j + 1) * n])
                .fold(C::default(), |sum, (&x, &y)| sum + x * y.conj());
            let value = C::new(f64::from(i == j), 0.) - product;
            if !value.is_finite() {
                return Err(error("non-finite Bosma covariance"));
            }
            loss[i][j] = value;
            loss[j][i] = value.conj();
            scale = scale.max(value.abs());
        }
    }

    // Cyclic Hermitian Jacobi, U^H loss U. The rotations use a fixed order
    // and need no pivot choices for repeated or exactly zero eigenvalues.
    for _ in 0..32 {
        let mut rotated = false;
        for q in 1..n {
            for p in 0..q {
                let z = loss[p][q];
                let b = z.abs();
                if b <= f64::EPSILON * scale {
                    continue;
                }
                rotated = true;
                let d = 0.5 * (loss[q][q].re - loss[p][p].re);
                let t = b.copysign(d) / (d.abs() + detmath::hypot(d, b));
                let c = 1. / detmath::hypot(t, 1.);
                let phase = C::new(z.re / b, z.im / b) * (t * c);
                let rotate = |x: C, y: C| (x * c - y * phase.conj(), x * phase + y * c);
                loss[p][p].re -= t * b;
                loss[q][q].re += t * b;
                loss[p][q] = C::default();
                loss[q][p] = C::default();
                for k in 0..n {
                    (modes[p][k], modes[q][k]) = rotate(modes[p][k], modes[q][k]);
                    if k != p && k != q {
                        let (x, y) = rotate(loss[k][p], loss[k][q]);
                        loss[k][p] = x;
                        loss[p][k] = x.conj();
                        loss[k][q] = y;
                        loss[q][k] = y.conj();
                    }
                }
            }
        }
        if !rotated {
            // lambda_min(I - S S^H) = 1 - ||S||_2^2.
            let min = (0..n).map(|i| loss[i][i].re).fold(f64::INFINITY, f64::min);
            // The fitted response is certified up to GAIN_LIMIT in amplitude.
            // Allow the same slack in power, plus Gram/Jacobi roundoff.
            let gain = super::passivity::GAIN_LIMIT;
            let tol = (gain * gain - 1.) + 16. * n as f64 * f64::EPSILON * (1. - min).max(1.);
            if min < -tol || !min.is_finite() {
                return Err(error(format!(
                    "non-passive scattering matrix: minimum loss eigenvalue {min}"
                )));
            }
            for (i, mode) in modes.iter_mut().enumerate() {
                let gain = amplitude * detmath::sqrt(loss[i][i].re.max(0.));
                for entry in mode {
                    *entry = *entry * gain;
                }
            }
            return Ok(modes);
        }
    }
    Err(error("Bosma covariance eigensolver did not converge"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_collective_gain_with_passive_diagonals() {
        // Both rows have power below one. Their correlation creates gain.
        let s = [C::new(0.8, 0.), C::default(), C::new(0., 0.8), C::default()];
        assert!(bosma_modes(&s, 2, 1.)
            .unwrap_err()
            .to_string()
            .contains("non-passive"));
    }

    #[test]
    fn only_negative_roundoff_is_clamped() -> Result<()> {
        let mode = |s| bosma_modes(&[C::new(s, 0.)], 1, 1.);
        assert_eq!(mode(1. + f64::EPSILON)?[0][0], C::default());
        assert!(mode(1. - f64::EPSILON)?[0][0].re > 0.);
        assert!(mode(1. + 1e-12).is_err());
        Ok(())
    }

    #[test]
    fn shunt_preserves_even_mode_noise_at_a_lossless_odd_mode() -> Result<()> {
        // S11 + S12 = 1/2, S11 - S12 = -1 up to fit roundoff.
        let modes = |delta| {
            let r = C::new(-0.25 - delta, 0.);
            let t = C::new(0.75 + delta, 0.);
            bosma_modes(&[r, t, t, r], 2, 1.)
        };
        let waves = modes(16. * f64::EPSILON)?;
        for wave in &waves {
            assert_eq!(wave[0], wave[1]);
        }
        let variance: f64 = waves.iter().map(|w| w[0].norm2()).sum();
        assert!((variance - 0.375).abs() < 1e-14);
        assert!(modes(1e-12).is_err());
        Ok(())
    }

    #[test]
    fn widest_covariance_is_reconstructed() -> Result<()> {
        let n = crate::passive::MAX_PORTS;
        let s: Vec<_> = (0..n * n)
            .map(|k| C::unit_degrees((k * k % 360) as f64) * (0.9 / n as f64))
            .collect();
        let modes = bosma_modes(&s, n, 1.)?;
        for i in 0..n {
            for j in 0..n {
                let got = modes
                    .iter()
                    .fold(C::default(), |sum, m| sum + m[i] * m[j].conj());
                let want = (0..n).fold(C::new(f64::from(i == j), 0.), |sum, k| {
                    sum - s[i * n + k] * s[j * n + k].conj()
                });
                assert!((got - want).abs() < 1e-12, "{i}, {j}");
            }
        }
        Ok(())
    }
}
