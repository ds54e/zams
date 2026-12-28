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
            let h = if v.len() == n {
                Complex64::new(dot(q, v), 0.)
            } else {
                let (qr, qi) = q.split_at(n);
                let (vr, vi) = v.split_at(n);
                Complex64::new(dot(qr, vr) + dot(qi, vi), dot(qr, vi) - dot(qi, vr))
            };
            coefficient(i, h);
            for (x, &y) in v.iter_mut().zip(q) {
                *x -= h.re * y;
            }
            if h.im != 0. {
                let (qr, qi) = q.split_at(n);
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
fn converged(h: &[Vec<Complex64>], mu: Complex64, beta: f64, y: &mut [Complex64]) -> bool {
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

#[derive(Clone, Copy)]
enum Selection {
    Full,
    TopEight,
    CheckedTopEight,
}

// The event map is real. QR can reverse a pair's order between meshes,
// or interleave other modes of the same modulus. Match each member once.
pub(super) fn keep_conjugates(values: &mut Vec<Complex64>) {
    if values.len() <= 8 {
        return;
    }
    let mut keep = vec![false; values.len()];
    for i in 0..8 {
        if keep[i] {
            continue;
        }
        keep[i] = true;
        let target = values[i].conj();
        let distance = |j: usize| (values[j] - target).abs();
        // Roundoff can give a real root a tiny imaginary part. Only pair
        // roots closer to the conjugate than it is to the real axis.
        if let Some(j) = (i + 1..values.len())
            .filter(|&j| !keep[j] && distance(j) < target.im.abs())
            .min_by(|&j, &k| distance(j).total_cmp(&distance(k)))
        {
            keep[j] = true;
        }
    }
    let mut keep = keep.into_iter();
    values.retain(|_| keep.next().unwrap());
}

fn leading(h: Vec<Vec<Complex64>>, spectrum: Selection) -> Result<Vec<Complex64>> {
    if h.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite Floquet Arnoldi projection").into());
    }
    let mut values = eigen(h)?;
    if values.iter().any(|z| !z.abs().is_finite()) {
        return Err(error("non-finite Floquet multiplier magnitude").into());
    }
    values.sort_by(|a, b| b.abs().total_cmp(&a.abs()));
    match spectrum {
        Selection::Full => (),
        Selection::TopEight | Selection::CheckedTopEight => values.truncate(8),
    }
    Ok(values)
}

impl Monodromy {
    /// Largest eight Ritz values by modulus (all values for dimension < 8).
    /// Start with `krylov_dim` products and allow up to two doublings
    /// for unresolved Ritz pairs. After breakdown allow up to eight
    /// chains of the initial dimension. A full projection gives
    /// the selected sector's spectrum with algebraic multiplicity.
    pub fn top_multipliers(&self, krylov_dim: usize) -> Result<Vec<Complex64>> {
        projected_values(self.cell_dimension(), self.dimension(), krylov_dim, |v| {
            self.apply(v)
        })
    }

    pub(super) fn event_multipliers(&self) -> Result<(Vec<Complex64>, Option<f64>)> {
        let n = self.dimension();
        if n > 256 {
            return self.clustered();
        }
        Ok((leading(self.event_matrix()?, Selection::Full)?, None))
    }

    pub(super) fn event_matrix(&self) -> Result<Vec<Vec<Complex64>>> {
        let n = self.dimension();
        // A full projection already costs n products. Form the map in its
        // original coordinates so eigen() can isolate algebraic modes and
        // balance charge and voltage scales *before* mixing their columns.
        // Arnoldi on a raw ddt(C*V) state can lose the physical mode to
        // cancellation between entries of order 1/C.
        let mut map = vec![vec![Complex64::default(); n]; n];
        let mut axis = vec![0.; n];
        for j in 0..n {
            axis[j] = 1.;
            for (row, value) in map.iter_mut().zip(self.apply(&axis)?) {
                row[j].re = value;
            }
            axis[j] = 0.;
        }
        Ok(map)
    }
}

// Real section maps have dimension n. Bloch maps pack two n-vectors.
pub(crate) fn projected_values(
    n: usize,
    dimension: usize,
    krylov_dim: usize,
    mut apply: impl FnMut(&[f64]) -> Result<Vec<f64>>,
) -> Result<Vec<Complex64>> {
    // On a full real projection, use the physical coordinate axes. A ddt
    // unknown can be larger than its voltage by a factor of omega. Mixing
    // the two in an orthogonal basis loses the small reciprocal entries
    // before the eigensolver can balance the matrix. This costs n products
    // either way. Packed complex Bloch vectors still need their own basis.
    if n > 0 && dimension == n && krylov_dim >= n {
        let mut matrix = vec![vec![Complex64::default(); n]; n];
        let mut axis = vec![0.; n];
        for j in 0..n {
            axis[j] = 1.;
            let column = apply(&axis)?;
            axis[j] = 0.;
            if column.len() != n {
                return Err(error("invalid Floquet product dimension").into());
            }
            for (row, value) in matrix.iter_mut().zip(column) {
                row[j].re = value;
            }
        }
        return leading(matrix, Selection::TopEight);
    }
    Ok(arnoldi(n, dimension, krylov_dim, Selection::TopEight, apply)?.values)
}

pub(crate) struct Spectrum {
    pub values: Vec<Complex64>,
    pub residuals: Vec<f64>,
    pub products: usize,
}

#[derive(Default)]
struct RitzWork {
    matrix: Vec<Vec<Complex64>>,
    elimination: Vec<(bool, Complex64)>,
    start: Vec<Complex64>,
    x: Vec<Complex64>,
    residual: Vec<Complex64>,
}

// Inverse iteration on the small projection also handles split Hessenberg
// blocks. Verify in full MNA coordinates using the saved products, so
// roundoff in the Arnoldi relation and at restarts counts in the residual.
fn ritz_residual(
    h: &[Vec<Complex64>],
    mu: Complex64,
    basis: &[Vec<f64>],
    images: &[Vec<f64>],
    work: &mut RitzWork,
) -> f64 {
    let n = h.len();
    let RitzWork {
        matrix: a,
        elimination,
        start,
        x,
        residual,
    } = work;
    x.clone_from(start);
    // The shift is fixed for all three inverse iterations. Factor once,
    // replaying each adjacent pivot immediately before its RHS update.
    h.clone_into(a);
    let shift = 1e-12 * mu.abs().max(1.);
    for (i, row) in a.iter_mut().enumerate() {
        row[i] -= mu;
        row[i].re += shift;
    }
    elimination.clear();
    for j in 0..n - 1 {
        let swap = a[j + 1][j].abs() > a[j][j].abs();
        if swap {
            a.swap(j, j + 1);
        }
        let t = a[j + 1][j] / a[j][j];
        elimination.push((swap, t));
        let (top, bottom) = a.split_at_mut(j + 1);
        for (v, &u) in bottom[0][j..].iter_mut().zip(&top[j][j..]) {
            *v -= t * u;
        }
    }
    for _ in 0..3 {
        for (j, &(swap, t)) in elimination.iter().enumerate() {
            if swap {
                x.swap(j, j + 1);
            }
            x[j + 1] = x[j + 1] - t * x[j];
        }
        for i in (0..n).rev() {
            let mut r = x[i];
            for (&u, &v) in a[i][i + 1..].iter().zip(&x[i + 1..]) {
                r -= u * v;
            }
            x[i] = r / a[i][i];
        }
        let length = x.iter().fold(0_f64, |r, v| r.hypot(v.abs()));
        if !length.is_finite() || length == 0. {
            return f64::INFINITY;
        }
        for v in x.iter_mut() {
            *v = *v * (1. / length);
        }
    }
    residual.clear();
    residual.resize(basis[0].len(), Complex64::default());
    for ((&w, q), aq) in x.iter().zip(basis).zip(images) {
        let scale = mu * w;
        for ((r, &v), &a) in residual.iter_mut().zip(q).zip(aq) {
            *r += w * a - scale * v;
        }
    }
    residual.iter().fold(0_f64, |acc, z| acc.hypot(z.abs()))
}

fn arnoldi(
    n: usize,
    dimension: usize,
    krylov_dim: usize,
    spectrum: Selection,
    mut apply: impl FnMut(&[f64]) -> Result<Vec<f64>>,
) -> Result<Spectrum> {
    let checked = matches!(spectrum, Selection::CheckedTopEight);
    let finish = |h: &[Vec<Complex64>],
                  values: Vec<Complex64>,
                  basis: &[Vec<f64>],
                  images: &[Vec<f64>]|
     -> Result<Spectrum> {
        let residuals = if checked {
            let mut work = RitzWork {
                start: (1..=h.len())
                    .map(|i| Complex64::new((i as f64).cos(), 0.))
                    .collect(),
                ..Default::default()
            };
            values
                .iter()
                .map(|&mu| ritz_residual(h, mu, basis, images, &mut work))
                .collect()
        } else {
            Vec::new()
        };
        Ok(Spectrum {
            values,
            residuals,
            products: h.len(),
        })
    };
    let mut m = n.min(krylov_dim);
    if m < n.min(8) || m == 0 {
        return Err(error("Floquet Krylov dimension must cover the requested top eight").into());
    }
    if dimension != n && n.checked_mul(2) != Some(dimension) {
        return Err(error("invalid Floquet Arnoldi vector dimension").into());
    }
    // A deterministic dense start also excites antisymmetric modes.
    let mut seed: Vec<_> = (0..dimension)
        .map(|i| ((i + 1) as f64 * std::f64::consts::SQRT_2).sin())
        .collect();
    let mut basis = Vec::with_capacity(m);
    let mut images = Vec::with_capacity(if checked { m } else { 0 });
    let mut y = Vec::new();
    let mut h = vec![vec![Complex64::default(); m]; m];
    let mut starts = 1;
    let mut axis = 0;
    // Tightly spaced, well damped modes may need a much larger space
    // to separate the eighth root from its neighbors. The saved images
    // and basis cost at most 16 * 384 * n bytes for checked real maps.
    let extended = checked && n > super::shooting::DENSE_FALLBACK;
    let mut limit = n.min(m.saturating_mul(if extended { 16 } else { 4 }));
    let restart_limit = if checked {
        limit
    } else {
        n.min(m.saturating_mul(8))
    };
    let mut length = norm(&seed);
    for j in 0..restart_limit {
        if !length.is_finite() || length == 0. {
            return Err(error("invalid Arnoldi basis norm").into());
        }
        for x in &mut seed {
            *x /= length;
        }
        basis.push(seed);
        let mut v = apply(&basis[j])?;
        if v.len() != dimension {
            return Err(error("invalid Arnoldi product dimension").into());
        }
        if checked {
            images.push(v.clone());
        }
        let scale = norm(&v);
        if !scale.is_finite() {
            return Err(error("Arnoldi product norm overflow").into());
        }
        if scale != 0. {
            orthogonalize(&mut v, &basis, n, |i, a| h[i][j] += a);
        }
        if j + 1 == n {
            if !checked {
                return Ok(Spectrum {
                    values: leading(h, spectrum)?,
                    residuals: Vec::new(),
                    products: n,
                });
            }
            return finish(&h, leading(h.clone(), spectrum)?, &basis, &images);
        }
        let residual = if scale == 0. { 0. } else { norm(&v) };
        if !residual.is_finite() {
            return Err(error("non-finite Arnoldi residual norm").into());
        }
        let breakdown = residual <= 64. * f64::EPSILON * scale;
        if breakdown {
            limit = restart_limit;
        }
        if j + 1 == m {
            // One invariant Krylov chain can supply only one copy of
            // each semisimple eigenvalue. A zero tail alone does not
            // establish multiplicity. Allow up to eight independent starts.
            if (!breakdown && starts == 1) || starts >= 8 {
                let values = leading(h.clone(), spectrum)?;
                if checked {
                    // Back substitution from the last component is ill
                    // conditioned for clustered Ritz values. Test the actual
                    // residuals before deciding whether to expand the space.
                    let trial = finish(&h, values, &basis, &images)?;
                    let largest_unresolved = trial
                        .values
                        .iter()
                        .zip(&trial.residuals)
                        .filter_map(|(mu, &r)| {
                            let radius = mu.abs();
                            (!r.is_finite() || r > 1e-9 * radius.max(1.)).then_some(radius)
                        })
                        .max_by(f64::total_cmp);
                    let Some(radius) = largest_unresolved else {
                        return Ok(trial);
                    };
                    // A resolved leader does not limit the work available
                    // to separate its well-damped neighbors.
                    if extended && m >= 96 && radius >= 0.99 {
                        limit = m;
                    }
                } else {
                    // Back substitution overwrites the active suffix before reading it.
                    y.resize(m, Complex64::default());
                    if values.iter().all(|&mu| converged(&h, mu, residual, &mut y)) {
                        return finish(&h, values, &basis, &images);
                    }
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
        // The orthogonalized product (or restart vector) is the next seed.
        length = residual;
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
            length = norm(&v);
            while length <= f64::EPSILON.sqrt() {
                if axis == n {
                    return Err(error("Arnoldi basis lost rank").into());
                }
                v.fill(0.);
                v[axis] = 1.;
                axis += 1;
                orthogonalize(&mut v, &basis, n, |_, _| {});
                length = norm(&v);
            }
        }
        seed = v;
    }
    Err(error(format!(
        "Floquet Arnoldi did not converge in {limit} products"
    ))
    .into())
}

/// Check independent right and transpose projections. Pair one-to-one
/// (including conjugate pairs cut by the eighth-place tie).
pub(crate) fn checked_multipliers(
    n: usize,
    mut product: impl FnMut(&[f64], bool) -> Vec<f64>,
) -> crate::Result<Spectrum> {
    use crate::api::AmsError::FloquetUnresolved;
    let mut run = |transpose| {
        arnoldi(n, n, 24, Selection::CheckedTopEight, |v| {
            Ok(product(v, transpose))
        })
        .map_err(|e| FloquetUnresolved(e.to_string()))
    };
    let mut right = run(false)?;
    let left = run(true)?;
    right.products += left.products;
    let mut remaining: Vec<_> = left.values.iter().zip(left.residuals).collect();
    for (&mu, residual) in right.values.iter().zip(&mut right.residuals) {
        let distance = |z: Complex64| (mu - z).abs().min((mu - z.conj()).abs());
        let index = (0..remaining.len())
            .min_by(|&i, &j| distance(*remaining[i].0).total_cmp(&distance(*remaining[j].0)))
            .unwrap();
        let (&other, r) = remaining.swap_remove(index);
        let tol = 1e-9 * mu.abs().max(1.);
        if !residual.is_finite()
            || !r.is_finite()
            || *residual > tol
            || r > tol
            || distance(other) > tol
        {
            return Err(FloquetUnresolved(format!(
                "right/left Ritz mismatch {mu:?} vs {other:?}, residuals {residual} and {r}"
            )));
        }
        *residual = residual.max(r);
    }
    Ok(right)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, GROUND};

    #[test]
    fn full_real_projection_preserves_multipliers_in_derivative_units() -> Result<()> {
        // A diagonal change of units on [[.75, .25], [.25, .75]].
        let omega = 3e8;
        let roots = projected_values(2, 2, 24, |v| {
            Ok(vec![
                0.75 * v[0] + 0.25 * v[1] / omega,
                0.25 * omega * v[0] + 0.75 * v[1],
            ])
        })?;
        assert_eq!(roots.len(), 2);
        for (root, expected) in roots.iter().zip([1., 0.5]) {
            assert!((*root - Complex64::new(expected, 0.)).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn event_cutoff_keeps_interleaved_conjugates() {
        let a = Complex64::new(0.3, 0.4);
        let b = Complex64::new(0.4, 0.3);
        let mut values = vec![Complex64::new(0.9, 0.); 6];
        values.extend([a, b, a.conj(), b.conj(), Complex64::default()]);
        keep_conjugates(&mut values);
        assert_eq!(&values[6..], &[a, b, a.conj(), b.conj()]);
    }

    #[test]
    fn overflow_cannot_certify_a_ritz_pair() {
        // Back substitution at mu=0 yields (a, a, 1), whose norm overflows.
        // Its relative residual is about 1/sqrt(2).
        let a = 1.3e308;
        let h = [[0., 1., 0.], [1., -1., 0.], [0., 1., -a]]
            .map(|row| row.map(|v| Complex64::new(v, 0.)).to_vec());
        assert!(!converged(
            &h,
            Complex64::default(),
            0.,
            &mut [Complex64::default(); 3]
        ));
        assert!(leading(vec![vec![Complex64::new(f64::NAN, 0.)]], Selection::Full).is_err());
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
