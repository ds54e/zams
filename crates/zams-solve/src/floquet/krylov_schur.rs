//! Thick restart in a real invariant subspace. The complementary power
//! norm is a deterministic estimate, not a spectral enclosure.
use super::*;
use crate::{api::AmsError::FloquetUnresolved, Complex64 as Z};
const CRITICAL: f64 = 0.95;
const WIDTH: usize = 32;

fn unresolved(message: &str) -> CellError {
    FloquetUnresolved(message.into()).into()
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn normalize(x: &mut [f64]) -> f64 {
    let norm = dot(x, x).sqrt();
    if norm > 0. {
        for a in x {
            *a /= norm;
        }
    }
    norm
}
fn project(x: &mut [f64], q: &[Vec<f64>]) {
    for _ in 0..2 {
        for y in q {
            let h = dot(x, y);
            for (a, b) in x.iter_mut().zip(y) {
                *a -= h * b;
            }
        }
    }
}

fn seed(n: usize, k: u64) -> Vec<f64> {
    let key = crate::noise::mix(k);
    (0..n)
        .map(|i| crate::noise::normal(key ^ i as u64))
        .collect()
}

// Inverse iteration on the small dense projection after thick restart.
fn vector(h: &[Vec<Z>], mu: Z, seed: usize) -> Result<Vec<Z>> {
    let n = h.len();
    let mut x: Vec<_> = (0..n)
        .map(|i| Z::new((((i + 1) * (seed + 1)) as f64).cos(), 0.))
        .collect();
    for _ in 0..3 {
        let mut a = h.to_vec();
        for (i, row) in a.iter_mut().enumerate() {
            row[i] -= mu;
            row[i].re += 1e-12 * mu.abs().max(1.);
        }
        for j in 0..n {
            let pivot = (j..n)
                .max_by(|&i, &k| a[i][j].abs().total_cmp(&a[k][j].abs()))
                .unwrap();
            a.swap(pivot, j);
            x.swap(pivot, j);
            let (top, rest) = a.split_at_mut(j + 1);
            for (i, row) in rest.iter_mut().enumerate() {
                let t = row[j] / top[j][j];
                for (v, &w) in row[j..].iter_mut().zip(&top[j][j..]) {
                    *v -= t * w;
                }
                x[j + i + 1] = x[j + i + 1] - t * x[j];
            }
        }
        for i in (0..n).rev() {
            let mut r = x[i];
            for (&u, &v) in a[i][i + 1..].iter().zip(&x[i + 1..]) {
                r -= u * v;
            }
            x[i] = r / a[i][i];
        }
        let length = x.iter().fold(0_f64, |acc, z| acc.hypot(z.abs()));
        if !length.is_finite() || length == 0. {
            return Err(unresolved("singular Ritz iteration"));
        }
        for v in &mut x {
            *v = *v * (1. / length);
        }
    }
    Ok(x)
}

// Large event maps cannot be assembled for QR balancing. Estimate row
// and column norms with the same deterministic probes in both directions.
// The unit floor handles algebraic coordinates with zero columns.
struct Balanced<'a> {
    map: &'a Monodromy,
    scale: Vec<f64>,
}

impl<'a> Balanced<'a> {
    fn new(map: &'a Monodromy) -> Result<Self> {
        let n = map.dimension();
        let mut norms = vec![(1_f64, 1_f64); n];
        for key in [0, 1] {
            let x = seed(n, key);
            let y = map.apply(&x)?;
            let z = map.apply_transpose(&x)?;
            for ((row, col), (a, b)) in norms.iter_mut().zip(y.into_iter().zip(z)) {
                *row = row.max(a.abs());
                *col = col.max(b.abs());
            }
        }
        // Keep the original iteration if roundoff is below the tolerance
        // for a unit Ritz value. Otherwise use powers of two so applying
        // the change of coordinates introduces no extra rounding.
        let scale = if norms.iter().any(|&(r, c)| r.max(c) * f64::EPSILON > 1e-9) {
            norms
                .into_iter()
                .map(|(r, c)| 2_f64.powi((0.5 * (r.log2() - c.log2())).round() as i32))
                .collect()
        } else {
            Vec::new()
        };
        Ok(Self { map, scale })
    }

    fn product(&self, x: &[f64], transpose: bool) -> Result<Vec<f64>> {
        // B = D^-1 M D, B^T = D M^T D^-1. Deflate in this same metric.
        let scaled;
        let v = if self.scale.is_empty() {
            x
        } else {
            scaled = x
                .iter()
                .zip(&self.scale)
                .map(|(&a, &d)| if transpose { a / d } else { a * d })
                .collect::<Vec<_>>();
            &scaled
        };
        let mut y = if transpose {
            self.map.apply_transpose(v)?
        } else {
            self.map.apply(v)?
        };
        for (a, &d) in y.iter_mut().zip(&self.scale) {
            *a = if transpose { *a * d } else { *a / d };
        }
        Ok(y)
    }

    // Power iteration on (B^k)' B^k, B=P Phi P after orthogonal
    // deflation. Normalize each step to avoid underflow in fast modes.
    fn remainder(&self, locked: &[Vec<f64>], transpose: bool) -> Result<f64> {
        let mut v = seed(self.map.dimension(), 91 + u64::from(transpose));
        project(&mut v, locked);
        normalize(&mut v);
        let mut estimate = 0.;
        for k in [6, 18, 48] {
            for direction in [transpose, !transpose] {
                let mut log_norm = 0.;
                for _ in 0..k {
                    v = self.product(&v, direction)?;
                    project(&mut v, locked);
                    let norm = normalize(&mut v);
                    if !norm.is_finite() {
                        return Err(unresolved("nonfinite deflated product"));
                    }
                    if norm == 0. {
                        return Ok(0.);
                    }
                    log_norm += norm.ln();
                }
                estimate = (log_norm / k as f64).exp();
            }
            if estimate < CRITICAL - 1e-6 {
                break;
            }
        }
        Ok(estimate)
    }

    fn direction(&self, transpose: bool) -> Result<(Vec<Z>, f64)> {
        let n = self.map.dimension();
        let mut locked = vec![];
        let mut retained = vec![];
        let mut key = u64::from(transpose);
        for _ in 0..4 {
            let mut q = locked.clone();
            q.append(&mut retained);
            let mut images = vec![];
            let mut v = seed(n, key);
            for j in 0..WIDTH {
                if j == q.len() {
                    project(&mut v, &q);
                    if normalize(&mut v) < 1e-12 {
                        key += 2;
                        v = seed(n, key);
                        project(&mut v, &q);
                        normalize(&mut v);
                    }
                    q.push(v);
                }
                let y = self.product(&q[j], transpose)?;
                v = y.clone();
                images.push(y);
            }
            let h: Vec<Vec<_>> = q
                .iter()
                .map(|r| images.iter().map(|c| Z::new(dot(r, c), 0.)).collect())
                .collect();
            let mut roots =
                crate::passive::eigen(h.clone()).map_err(|e| FloquetUnresolved(e.to_string()))?;
            if roots.iter().any(|z| !z.abs().is_finite()) {
                return Err(unresolved("nonfinite event spectrum"));
            }
            roots.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
            let critical = roots.iter().take_while(|z| z.abs() >= CRITICAL).count();
            if critical >= WIDTH - 4 {
                return Err(unresolved(
                    "near-unit Floquet cluster exceeds restart capacity",
                ));
            }
            if critical == 0 {
                let estimate = self.remainder(&locked, transpose)?;
                if estimate < CRITICAL {
                    arnoldi::keep_conjugates(&mut roots);
                    return Ok((roots, estimate));
                }
                // A nonnormal leading pair just below the cutoff can keep
                // the finite power norm above it. Verify and deflate its
                // real Schur block before testing the complement again.
            }
            let mut pending = vec![];
            let mut converged = true;
            for (i, &mu) in roots.iter().take(critical.max(1)).enumerate() {
                let w = vector(&h, mu, i)?;
                let mut x = vec![Z::default(); n];
                let mut r = x.clone();
                for ((&a, b), y) in w.iter().zip(&q).zip(&images) {
                    for k in 0..n {
                        x[k] += a * b[k];
                        r[k] += a * y[k] - mu * (a * b[k]);
                    }
                }
                let residual = r.iter().fold(0_f64, |v, z| v.hypot(z.abs()));
                let resolved = residual.is_finite() && residual <= 1e-9 * mu.abs().max(1.);
                converged &= resolved;
                // The orthonormalized real/imaginary columns span the
                // real Schur block, independent of conjugate ordering.
                for mut col in [
                    x.iter().map(|z| z.re).collect::<Vec<_>>(),
                    x.iter().map(|z| z.im).collect(),
                ] {
                    project(&mut col, &locked);
                    if normalize(&mut col) > 1e-8 {
                        if resolved {
                            locked.push(col);
                        } else {
                            pending.push(col);
                        }
                    }
                }
            }
            if converged {
                let estimate = self.remainder(&locked, transpose)?;
                if estimate >= CRITICAL {
                    return Err(unresolved(
                        "deflated power-norm estimate did not exclude critical modes",
                    ));
                }
                if critical <= 8 {
                    arnoldi::keep_conjugates(&mut roots);
                } else {
                    roots.truncate(critical);
                }
                return Ok((roots, estimate));
            }
            for mut col in pending {
                project(&mut col, &locked);
                project(&mut col, &retained);
                if normalize(&mut col) > 1e-8 {
                    retained.push(col);
                }
            }
            if locked.len() + retained.len() >= WIDTH - 2 {
                break;
            }
        }
        Err(unresolved(
            "unresolved critical event multipliers after thick restart",
        ))
    }
}

impl Monodromy {
    pub(super) fn clustered(&self) -> Result<(Vec<Z>, Option<f64>)> {
        let balanced = Balanced::new(self)?;
        let (right, r) = balanced.direction(false)?;
        let (mut left, l) = balanced.direction(true)?;
        for z in right.iter().filter(|z| z.abs() >= CRITICAL) {
            let Some(i) = left
                .iter()
                .position(|v| (*v - *z).abs() <= 1e-9 * z.abs().max(1.))
            else {
                return Err(unresolved("unmatched critical right Ritz value"));
            };
            left.swap_remove(i);
        }
        if left.iter().any(|z| z.abs() >= CRITICAL) {
            return Err(unresolved("unmatched critical left Ritz value"));
        }
        Ok((right, Some(r.max(l))))
    }
}
