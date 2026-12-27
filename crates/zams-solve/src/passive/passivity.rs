use super::{linalg::real_eigen, PassiveModel};
use crate::{error, Complex64 as C, Result};

pub(super) const GAIN_LIMIT: f64 = 1. + 64. * f64::EPSILON;

// Reserve half the interval budget to resolve a near-lossless plateau
// after a small DC-preserving correction. GAIN_LIMIT remains the sole
// acceptance threshold, including on the corrected model.
const INTERVAL_BUDGET: usize = 100_000;
const FIT_HEADROOM: f64 = 1e-7;

/// One-sided complex Jacobi SVD. Gershgorin on the final Gram matrix
/// gives an upper bound even if a cluster did not fully diagonalize.
pub(crate) fn sigma(h: &[C], n: usize) -> f64 {
    jacobi(h, n, None)
}

fn rotate_columns(v: &mut [C], w: &mut [C], c: f64, s: C) {
    for (v, w) in v.iter_mut().zip(w) {
        let (x, y) = (*v, *w);
        *v = x * c - y * s.conj();
        *w = x * s + y * c;
    }
}

fn jacobi(h: &[C], n: usize, mut vectors: Option<&mut [Vec<C>]>) -> f64 {
    if n.checked_mul(n) != Some(h.len()) || h.iter().any(|z| !z.is_finite()) {
        return f64::INFINITY;
    }
    let scale = h
        .iter()
        .map(|z| z.re.abs().max(z.im.abs()))
        .fold(0., f64::max);
    if scale == 0. {
        return 0.;
    }
    // Keep columns contiguous across sweeps. Small port matrices need no
    // heap scratch even when sampled thousands of times by the bound.
    let (mut small, mut sums) = ([C::default(); 16], [0.; 8]);
    let (mut storage, mut work);
    let (cols, scratch) = if n <= 4 {
        (&mut small[..h.len()], &mut sums[..2 * n])
    } else {
        storage = vec![C::default(); h.len()];
        work = vec![0.; 2 * n];
        (storage.as_mut_slice(), work.as_mut_slice())
    };
    let (norm, off) = scratch.split_at_mut(n);
    for (j, col) in cols.chunks_exact_mut(n).enumerate() {
        for (x, row) in col.iter_mut().zip(h.chunks_exact(n)) {
            let z = row[j];
            *x = C::new(z.re / scale, z.im / scale);
        }
        norm[j] = col.iter().map(|z| z.norm2()).sum();
    }
    for _ in 0..32 {
        off.fill(0.);
        let mut changed = false;
        // Bound the accumulated correlation of nearly orthogonal ports,
        // but do not chase roundoff in the null space of a deficient matrix.
        let floor = f64::EPSILON * norm.iter().copied().fold(0., f64::max);
        for j in 1..n {
            let (left, right) = cols.split_at_mut(j * n);
            let w = &mut right[..n];
            for (i, v) in left.chunks_exact_mut(n).enumerate() {
                let z = v
                    .iter()
                    .zip(w.iter())
                    .fold(C::default(), |s, (&v, &w)| s + v.conj() * w);
                let b = z.abs();
                off[i] += b;
                off[j] += b;
                if b <= (f64::EPSILON * (norm[i] * norm[j]).sqrt()).max(floor) {
                    continue;
                }
                let d = (norm[j] - norm[i]) / (2. * b);
                let t = d.signum() / (d.abs() + d.hypot(1.));
                let c = 1. / t.hypot(1.);
                let s = z * (t * c / b);
                rotate_columns(v, w, c, s);
                if let Some(ref mut vectors) = vectors {
                    let (l, r) = vectors.split_at_mut(j);
                    rotate_columns(&mut l[i], &mut r[0], c, s);
                }
                norm[i] = (norm[i] - t * b).max(0.);
                norm[j] = (norm[j] + t * b).max(0.);
                changed = true;
            }
        }
        if !changed {
            let bound = norm
                .iter()
                .zip(off.iter())
                .map(|(a, b)| a + b)
                .fold(0., f64::max);
            return scale * bound.sqrt();
        }
    }
    // Entries measured during rotations do not describe one Gram matrix.
    // Recompute the row sums if the sweep limit was reached.
    let mut bound = 0.;
    for (i, v) in cols.chunks_exact(n).enumerate() {
        let row = cols
            .chunks_exact(n)
            .enumerate()
            .map(|(j, w)| {
                if j == i {
                    norm[i]
                } else {
                    v.iter()
                        .zip(w)
                        .fold(C::default(), |a, (&x, &y)| a + x.conj() * y)
                        .abs()
                }
            })
            .sum();
        bound = f64::max(bound, row);
    }
    scale * bound.sqrt()
}

const DIRECT_LIMIT: f64 = 1. - 1e-4;

fn eliminate(r: &mut [Vec<f64>], n: usize) -> Result<()> {
    for k in 0..n {
        let pivot = (k..n)
            .max_by(|&i, &j| r[i][k].abs().total_cmp(&r[j][k].abs()))
            .unwrap();
        r.swap(k, pivot);
        let d = r[k][k];
        if !d.is_finite() || d.abs() < 1e-12 {
            return Err(error("singular Hamiltonian port block"));
        }
        for x in &mut r[k][k..] {
            *x /= d;
        }
        let (before, tail) = r.split_at_mut(k);
        let (row, after) = tail.split_first_mut().unwrap();
        for v in before.iter_mut().chain(after) {
            let f = v[k];
            for (x, y) in v[k..].iter_mut().zip(&row[k..]) {
                *x -= f * y;
            }
        }
    }
    Ok(())
}

// Track right rotations only when vectors are needed. Columns of H V
// are sigma_i u_i, including the complete repeated singular subspaces.
fn triplets(h: &[C], n: usize) -> Vec<(f64, Vec<C>, Vec<C>)> {
    let mut v = vec![vec![C::default(); n]; n];
    for (i, col) in v.iter_mut().enumerate() {
        col[i].re = 1.;
    }
    jacobi(h, n, Some(&mut v));
    v.into_iter()
        .map(|v| {
            let mut u: Vec<_> = h
                .chunks_exact(n)
                .map(|row| {
                    row.iter()
                        .zip(&v)
                        .fold(C::default(), |s, (&h, &v)| s + h * v)
                })
                .collect();
            let s = u.iter().fold(0_f64, |s, z| s.hypot(z.abs()));
            if s > 0. {
                for z in &mut u {
                    *z = *z * (1. / s);
                }
            }
            (s, u, v)
        })
        .collect()
}
fn project(h: &mut [C], n: usize, gain: f64, limit: f64) -> Result<()> {
    // Finite entries can have an unrepresentable gain. Check before
    // reconstructing the singular vectors and before every rescale.
    if !gain.is_finite() {
        return Err(error("unrepresentable scattering gain"));
    }
    if gain <= limit {
        return Ok(());
    }
    for (s, u, v) in triplets(h, n) {
        if s > limit {
            for (i, x) in h.iter_mut().enumerate() {
                *x -= u[i / n] * v[i % n].conj() * (s - limit);
            }
        }
    }
    // Rescaling can move residual correlations across the Jacobi rotation
    // floor. Certify the rounded matrix again, even after the last rescale.
    let mut remaining = 12;
    loop {
        let gain = super::scattering_sigma_max(n, h)?;
        if gain <= limit {
            return Ok(());
        }
        if remaining == 0 {
            return Err(error("unresolved scattering gain after projection"));
        }
        remaining -= 1;
        let scale = (limit / gain).next_down();
        for z in h.iter_mut() {
            *z = *z * scale;
        }
    }
}
/// Project a measured matrix onto the spectral-norm unit ball.
pub fn clip_scattering(h: &mut [C], n: usize) -> Result<()> {
    let gain = super::scattering_sigma_max(n, h)?;
    project(h, n, gain, 1.)
}

impl PassiveModel {
    fn direct_complex(&self) -> Vec<C> {
        self.direct.iter().map(|&x| C::new(x, 0.)).collect()
    }
    // A unit contact may belong to a smaller singular value when
    // another channel is already active. Follow its ordered singular
    // value locally, including for the top branch. The Gershgorin upper
    // bound used for certification can sit above unity even at a genuine
    // contact when the two largest singular values nearly coincide.
    fn refine_contact(&self, unit: f64, w: f64, scale: f64) -> Result<Option<f64>> {
        let n = self.ports();
        let spectrum = |h: &[C]| {
            let mut s: Vec<_> = triplets(h, n).into_iter().map(|t| t.0).collect();
            s.sort_by(|x, y| y.total_cmp(x));
            s
        };
        let s = spectrum(&self.core(unit * w));
        let rank = (0..n)
            .min_by(|&i, &j| (s[i] - 1.).abs().total_cmp(&(s[j] - 1.).abs()))
            .unwrap();
        let residual = |gain: f64| -> Result<f64> {
            if !gain.is_finite() {
                return Err(error("nonfinite Hamiltonian contact gain"));
            }
            Ok(gain - 1.)
        };
        let value = |x: f64| residual(spectrum(&self.core(unit * x))[rank]);
        let f = residual(s[rank])?;
        let mut below_unit = f < 0.;
        let ulp = w.next_up() - w;
        let mut radius = 16. * ulp.max(f64::EPSILON * scale);
        // Expand in both directions from the eigenvalue, so even two
        // close crossings on opposite sides of a resonance stay separate.
        while radius <= 1e-4 * scale {
            let lo = (w - radius).max(0.);
            let hi = w + radius;
            let (left, right) = (value(lo)?, value(hi)?);
            below_unit &= left < 0. && right < 0.;
            let slope = (right - left).abs() / (hi - lo);
            // At a tangency there is no sign change. Only accept a
            // residual consistent with roundoff at this local slope.
            if f.abs() <= 64. * f64::EPSILON + 4. * ulp * slope {
                return Ok(Some(w));
            }
            for (mut a, mut b, mut fa, mut fb) in [(lo, w, left, f), (w, hi, f, right)] {
                if fa == 0. || fb == 0. {
                    return Ok(Some(if fa == 0. { a } else { b }));
                }
                if fa.signum() == fb.signum() {
                    continue;
                }
                for _ in 0..80 {
                    let mid = a + 0.5 * (b - a);
                    if mid == a || mid == b {
                        return Ok(Some(if fa.abs() < fb.abs() { a } else { b }));
                    }
                    let fm = value(mid)?;
                    if fm == 0. {
                        return Ok(Some(mid));
                    }
                    if fm.signum() == fa.signum() {
                        a = mid;
                        fa = fm;
                    } else {
                        b = mid;
                        fb = fm;
                    }
                }
                return Err(error("Hamiltonian contact bisection did not converge"));
            }
            radius *= 2.;
        }
        // A damped high-Q mode can fall inside the axis tolerance even
        // though its singular value stays below unity throughout the search.
        if below_unit {
            return Ok(None);
        }
        Err(error(format!(
            "unresolved Hamiltonian unit contact near {} rad/s",
            unit * w
        )))
    }

    fn confirm(
        &self,
        unit: f64,
        slowest: f64,
        roots: impl Iterator<Item = f64>,
    ) -> Result<Vec<f64>> {
        let mut contacts = roots
            .filter_map(|w| self.refine_contact(unit, w, w.max(slowest)).transpose())
            .collect::<Result<Vec<_>>>()?;
        contacts.sort_by(f64::total_cmp);
        contacts.dedup_by(|a, b| (*a - *b).abs() <= 8. * f64::EPSILON * a.abs());
        Ok(contacts.into_iter().map(|w| w / (1. + w)).collect())
    }
    fn hamiltonian_crossings(&self, unit: f64) -> Result<Vec<f64>> {
        self.crossings_with_budget(unit, 128)
    }

    pub(super) fn crossings_with_budget(&self, unit: f64, budget: usize) -> Result<Vec<f64>> {
        let n = self.ports();
        let states = self.pole_count() * n;
        if states == 0 {
            return Ok(vec![]);
        }
        if !unit.is_finite() || unit <= 0. {
            return Err(error("invalid Hamiltonian frequency scale"));
        }
        if sigma(&self.direct_complex(), n) > DIRECT_LIMIT + 1e-12 {
            return Err(error("Hamiltonian feedthrough lacks margin"));
        }
        // Independent ports form an exact block permutation of P. Avoid
        // mixing repeated eigenvalues from unrelated blocks in the QR sweep.
        if n > 1
            && (0..n * n).all(|k| {
                k / n == k % n
                    || (self.direct[k] == 0.
                        && self.modes.iter().all(|m| m.residue[k] == C::default()))
            })
        {
            let mut roots = vec![];
            for k in (0..n * n).step_by(n + 1) {
                let scalar = Self::validated(
                    vec![0.],
                    vec![self.direct[k]],
                    self.modes
                        .iter()
                        .map(|m| super::Mode {
                            pole: m.pole,
                            residue: vec![m.residue[k]],
                        })
                        .collect(),
                    None,
                )?;
                roots.extend(scalar.crossings_with_budget(unit, budget)?);
            }
            roots.sort_by(f64::total_cmp);
            return Ok(roots);
        }
        // Allow sqrt(eps) splitting at tangencies on the root's own
        // scale. Near DC use the slowest pole, in the same units as w.
        let slowest = self
            .modes
            .iter()
            .map(|m| m.pole.abs() / unit)
            .fold(f64::INFINITY, f64::min);
        let axis_tol = 8. * f64::EPSILON.sqrt();
        let reciprocal = (0..n * n).all(|k| {
            let j = k % n * n + k / n;
            self.direct[k] == self.direct[j]
                && self.modes.iter().all(|m| m.residue[k] == m.residue[j])
        });
        let mut a = vec![vec![0.; states]; states];
        let mut b = vec![vec![0.; n]; states];
        let mut c = vec![vec![0.; states]; n];
        let mut offset = 0;
        for m in &self.modes {
            let p = C::new(m.pole.re / unit, m.pole.im / unit);
            for j in 0..n {
                let k = offset;
                a[k][k] = p.re;
                b[k][j] = -p.re;
                let pair = p.im != 0.;
                if pair {
                    a[k][k + 1] = -p.im;
                    a[k + 1][k] = p.im;
                    a[k + 1][k + 1] = p.re;
                }
                for (i, row) in c.iter_mut().enumerate() {
                    let r = m.residue[i * n + j];
                    row[k] = if pair { 2. * r.re } else { r.re };
                    if pair {
                        row[k + 1] = -2. * r.im;
                    }
                }
                offset += 1 + usize::from(pair);
            }
        }
        if reciprocal {
            let mut r = vec![vec![0.; n + states]; n];
            let mut factor = |shift: f64, mut out: Vec<Vec<f64>>| -> Result<Vec<Vec<f64>>> {
                for (i, row) in r.iter_mut().enumerate() {
                    row[..n].copy_from_slice(&self.direct[i * n..(i + 1) * n]);
                    row[i] += shift;
                    row[n..].copy_from_slice(&c[i]);
                }
                eliminate(&mut r, n)?;
                for (row, weights) in out.iter_mut().zip(&b) {
                    for (j, &w) in weights.iter().enumerate().filter(|(_, w)| **w != 0.) {
                        for (x, y) in row.iter_mut().zip(&r[j][n..]) {
                            *x -= w * y;
                        }
                    }
                }
                Ok(out)
            };
            let mut product = factor(-1., a.clone())?;
            let right = factor(1., a)?;
            // Each output row consumes just its own left factor row.
            let mut weights = vec![0.; states];
            for row in &mut product {
                std::mem::swap(row, &mut weights);
                row.fill(0.);
                for (&w, r) in weights.iter().zip(&right).filter(|(w, _)| **w != 0.) {
                    for (x, y) in row.iter_mut().zip(r) {
                        *x += w * y;
                    }
                }
            }
            let roots = real_eigen(product, budget)?;
            return self.confirm(
                unit,
                slowest,
                roots
                    .into_iter()
                    .filter(|z| {
                        z.re <= 0. && z.im.abs() <= axis_tol * z.re.abs().max(slowest * slowest)
                    })
                    .map(|z| (-z.re).sqrt()),
            );
        }
        let mut r = vec![vec![0.; n + 2 * states]; n];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, v) in row[..n].iter_mut().enumerate() {
                *v = f64::from(i == j)
                    - (0..n)
                        .map(|k| self.direct[k * n + i] * self.direct[k * n + j])
                        .sum::<f64>();
            }
            for k in 0..states {
                row[n + k] = (0..n).map(|j| self.direct[j * n + i] * c[j][k]).sum();
                row[n + states + k] = b[k][i];
            }
        }
        eliminate(&mut r, n)?;
        let mut ham = vec![vec![0.; 2 * states]; 2 * states];
        let mut y = vec![0.; n];
        for j in 0..2 * states {
            for (i, yi) in y.iter_mut().enumerate() {
                let cx = if j < states { c[i][j] } else { 0. };
                *yi = cx
                    + (0..n)
                        .map(|k| self.direct[i * n + k] * r[k][n + j])
                        .sum::<f64>();
            }
            for i in 0..states {
                ham[i][j] = if j < states { a[i][j] } else { 0. }
                    + (0..n).map(|k| b[i][k] * r[k][n + j]).sum::<f64>();
                ham[i + states][j] = if j >= states { -a[j - states][i] } else { 0. }
                    - (0..n).map(|k| c[k][i] * y[k]).sum::<f64>();
            }
        }
        // Balance the B B' and C' C blocks by a diagonal similarity.
        // Narrow modes have tiny B but order-one C. Without balancing,
        // roundoff in the upper block can exceed the resonance linewidth.
        let norm = |rows: &[Vec<f64>], start: usize| {
            rows.iter()
                .flat_map(|r| &r[start..start + states])
                .map(|x| x.abs())
                .fold(0., f64::max)
        };
        let upper = norm(&ham[..states], states);
        let lower = norm(&ham[states..], 0);
        if upper > 0. && lower > 0. {
            let scale = lower.sqrt() / upper.sqrt();
            for row in &mut ham[..states] {
                for x in &mut row[states..] {
                    *x *= scale;
                }
            }
            for row in &mut ham[states..] {
                for x in &mut row[..states] {
                    *x /= scale;
                }
            }
        }
        let roots = real_eigen(ham, budget)?;
        self.confirm(
            unit,
            slowest,
            roots
                .into_iter()
                .filter(|z| z.im >= 0. && z.re.abs() <= axis_tol * z.im.max(slowest))
                .map(|z| z.im),
        )
    }

    // A series-loss line has a nearly lossless even mode near DC. Small
    // fit errors can put it just outside the unit disk. Retry with a
    // transmission correction -epsilon s/(s+a) at the slowest real pole
    // -a. This leaves DC and the wavefront time intact. Limit the correction
    // to 10 ppm, well below the 0.002 scattering error budget. Every candidate
    // still has to pass the full-band bound and the RLGC holdout tests.
    pub(super) fn enforce_delayed(&mut self, td: f64) -> Result<()> {
        let Err(failure) = self.check_delayed_passivity(td) else {
            return Ok(());
        };
        let Some((index, _)) = self
            .modes
            .iter()
            .enumerate()
            .filter(|(_, m)| m.pole.im == 0.)
            .max_by(|(_, a), (_, b)| a.pole.re.total_cmp(&b.pole.re))
        else {
            return Err(failure);
        };
        let mut previous = 0.;
        for epsilon in [1e-8, 1e-7, 1e-6, 1e-5] {
            for k in [1, 2] {
                self.direct[k] -= epsilon - previous;
                self.modes[index].residue[k].re += epsilon - previous;
            }
            if self.check_delayed_passivity(td).is_ok() {
                return Ok(());
            }
            previous = epsilon;
        }
        Err(failure)
    }

    // A delayed symmetric two-port has gains r +/- exp(-jx)t, x = w td.
    // Delaying only t changes singular values, so the ordinary rational
    // bounded-real test on the undelayed matrix would be insufficient.
    fn check_delayed_passivity(&self, td: f64) -> Result<()> {
        let failure = || error("unresolved delayed RLGC passivity");
        let mut terms = Vec::new();
        let mut end = 1_f64;
        for m in &self.modes {
            let p = m.pole * td;
            let weight = -p.re * (m.residue[0].abs() + m.residue[1].abs());
            terms.push((p, weight));
            if p.im != 0. {
                terms.push((p.conj(), weight));
            }
            end = end.max(p.abs());
        }
        // Beyond the last pole, bound the entire tail by the feedthrough
        // and the decreasing magnitudes of the individual pole terms.
        let direct = self.direct[0].abs() + self.direct[1].abs();
        // With no poles this triangle bound covers every delay phase,
        // including the unit-gain through at a lossless line's native Z.
        if terms.is_empty() && direct <= 1. {
            return Ok(());
        }
        if direct >= 1. {
            return Err(failure());
        }
        while end.is_finite() {
            let tail = terms
                .iter()
                .map(|(p, w)| w / p.re.hypot(end - p.im))
                .sum::<f64>();
            if direct + tail <= 1. {
                break;
            }
            end *= 2.;
        }
        if !end.is_finite() {
            return Err(failure());
        }
        let sample = |x: f64| {
            let h = self.core(x / td);
            let (s, c) = (-x).sin_cos();
            let t = h[1] * C::new(c, s);
            let peak = (h[0] + t).abs().max((h[0] - t).abs());
            (peak, h[0].abs() + h[1].abs(), h[1])
        };
        let mut work = vec![(0., end, sample(0.), sample(end))];
        for _ in 0..100_000 {
            let Some((a, b, left, right)) = work.pop() else {
                return Ok(());
            };
            let peak = left.0.max(right.0);
            if peak > GAIN_LIMIT {
                return Err(failure());
            }
            let dx = b - a;
            // Bound the error of the linear chords of r and t by
            // dx² sup(|r''| + |t''|)/8, independent of the delay phase.
            let curvature = terms
                .iter()
                .map(|(p, w)| {
                    let dist = p.re.hypot(p.im - p.im.clamp(a, b));
                    2. * w / dist.powi(3)
                })
                .sum::<f64>();
            // For the chord T of t, |(exp(-jx)T)''| <= |T| + 2|T'|.
            // Use the phase-independent triangle bound when it is tighter.
            let phase = left.2.abs().max(right.2.abs()) + 2. * (right.2 - left.2).abs() / dx;
            let chord = left.1.max(right.1).min(peak + dx * dx * phase / 8.);
            if chord + dx * dx * curvature / 8. <= GAIN_LIMIT {
                continue;
            }
            let mid = a + 0.5 * dx;
            if mid == a || mid == b {
                return Err(failure());
            }
            let center = sample(mid);
            work.push((a, mid, left, center));
            work.push((mid, b, center, right));
        }
        Err(failure())
    }

    // In verification mode refine right up to unity, including near
    // a lossless DC endpoint. A sampled violation rejects a candidate
    // immediately. Otherwise estimate a conservative gain for rescaling.
    fn gain_bound(&self, unit: f64, at_inf: f64, verify: bool, peak: &mut f64) -> Result<f64> {
        let n = self.ports();
        if !at_inf.is_finite() || !unit.is_finite() {
            return Err(error("unrepresentable passive realization"));
        }
        // A polynomial certificate also covers exact all-pass contacts for
        // which positive chord error would require unbounded subdivision.
        if verify && super::modal_bound::bounded(self, unit) {
            return Ok(GAIN_LIMIT);
        }
        let mut upper = at_inf;
        let mut sampled = at_inf;

        if unit > 0. {
            // Compactify [0,infinity] with u=w/(unit+w). A pole term becomes
            // R b (1-u)/d(u), d=-p+(p+j)u, with dimensionless p and b.
            // Bound the chord interpolation error in spectral norm by
            // (du)^2 sup ||H''||/8. This covers narrow unsampled peaks.
            let mut terms = vec![];
            let mut cuts = vec![0., 1.];
            for m in &self.modes {
                let p = C::new(m.pole.re / unit, m.pole.im / unit);
                let norm = sigma(&m.residue, n);
                for pole in [Some(p), (p.im != 0.).then(|| p.conj())]
                    .into_iter()
                    .flatten()
                {
                    let slope = pole + C::new(0., 1.);
                    let weight = 2. * norm * (-pole.re) * slope.abs();
                    if weight != 0. {
                        // Minimize |slope*u - pole| once, then restrict u to
                        // each subinterval. A constant term attains it at lo.
                        let square = slope.norm2();
                        let u = if square == 0. {
                            0.
                        } else {
                            (pole * slope.conj()).re / square
                        };
                        terms.push((pole, slope, weight, u));
                    }
                }
                let w = p.im.abs().max(-p.re);
                cuts.push(w / (1. + w));
            }
            if !verify {
                cuts.extend(self.hamiltonian_crossings(unit)?);
            }
            cuts.sort_by(f64::total_cmp);
            cuts.dedup();
            let value = |u: f64| {
                if u == 1. {
                    at_inf
                } else {
                    sigma(&self.core(unit * u / (1. - u)), n)
                }
            };
            let mut left = value(0.);
            sampled = sampled.max(left);
            let mut visits = 0;
            let mut work = Vec::new();
            for pair in cuts.windows(2) {
                let right = value(pair[1]);
                if right > sampled {
                    *peak = pair[1];
                }
                sampled = sampled.max(right);
                work.push((pair[0], pair[1], left, right, 0));
                while let Some((lo, hi, vl, vr, depth)) = work.pop() {
                    visits += 1;
                    if visits > INTERVAL_BUDGET {
                        return Err(error("unresolved passivity interval bound"));
                    }
                    if verify && sampled.max(upper) > GAIN_LIMIT {
                        return Ok(sampled.max(upper));
                    }
                    let du = hi - lo;
                    let curvature: f64 = terms
                        .iter()
                        .map(|&(p, d, weight, u)| {
                            let closest = u.clamp(lo, hi);
                            weight / (d * closest - p).abs().powi(3)
                        })
                        .sum();
                    let bound = vl.max(vr) + du * du * curvature / 8.;
                    if !bound.is_finite() {
                        return Err(error("unrepresentable passivity bound"));
                    }
                    let target = upper.max(GAIN_LIMIT);
                    // Nearly lossless fits can keep the largest singular
                    // value within roundoff of unity over a whole band.
                    // Continue with a conservative upper bound instead of
                    // exhausting the subdivision budget on that plateau.
                    // An excess still requires correction and recertification.
                    if bound <= target
                        || (verify && visits > INTERVAL_BUDGET / 2 && bound <= 1. + FIT_HEADROOM)
                        || (!verify && bound - vl.max(vr) <= 2e-5 * target)
                        || depth == 48
                        || (hi + lo) * 0.5 == lo
                        || (hi + lo) * 0.5 == hi
                    {
                        upper = upper.max(bound);
                    } else {
                        let mid = (lo + hi) * 0.5;
                        let vm = value(mid);
                        if vm > sampled {
                            *peak = mid;
                        }
                        sampled = sampled.max(vm);
                        upper = upper.max(vm);
                        work.push((mid, hi, vm, vr, depth + 1));
                        work.push((lo, mid, vl, vm, depth + 1));
                    }
                }
                left = right;
            }
        }
        if !upper.is_finite() {
            return Err(error("nonfinite scattering gain"));
        }
        // The chord error can be positive even for a lossless all-pass.
        // Never allow a polynomial certificate to override a sampled peak.
        if !verify
            && sampled <= GAIN_LIMIT
            && upper > GAIN_LIMIT
            && upper <= 1. + 2e-5
            && super::modal_bound::bounded(self, unit)
        {
            return Ok(GAIN_LIMIT);
        }
        Ok(upper)
    }

    fn scale_core(&mut self, scale: f64) {
        self.scale = scale;
        for v in &mut self.direct {
            *v *= scale;
        }
        for m in &mut self.modes {
            for z in &mut m.residue {
                *z = *z * scale;
            }
        }
    }

    // Real residue coordinates. For a conjugate pair the two derivatives
    // are a+b and j(a-b). Eliminate D so every update vanishes at DC.
    fn derivatives(&self, omega: f64) -> Vec<C> {
        let mut cols = Vec::new();
        for m in &self.modes {
            let p = m.pole;
            let f = |pole: C| {
                if omega.is_infinite() {
                    C::default()
                } else {
                    C::new(-p.re, 0.) / (C::new(0., omega) - pole)
                }
            };
            if p.im == 0. {
                cols.push(f(p));
            } else {
                let (a, b) = (f(p), f(p.conj()));
                cols.push(a + b);
                cols.push(C::new(0., 1.) * (a - b));
            }
        }
        cols
    }
    fn perturb(&mut self, omega: f64, target: f64) -> Result<()> {
        let n = self.ports();
        let dc = self.derivatives(0.);
        let mut derivatives = self.derivatives(omega);
        for (b, d) in derivatives.iter_mut().zip(&dc) {
            *b -= *d;
        }
        let h = if omega.is_infinite() {
            self.direct_complex()
        } else {
            self.core(omega)
        };
        let mut rows = Vec::new();
        let mut rhs = Vec::new();
        for (s, u, v) in triplets(&h, n) {
            if s <= target {
                continue;
            }
            let mut row = Vec::with_capacity(dc.len() * n * n);
            for &b in &derivatives {
                for x in &u {
                    for y in &v {
                        row.push((x.conj() * *y * b).re);
                    }
                }
            }
            let norm = row.iter().map(|x| x * x).sum::<f64>().sqrt();
            if !norm.is_finite() || norm == 0. {
                return Err(error("singular DC-constrained residue update"));
            }
            for x in &mut row {
                *x /= norm;
            }
            rows.push(row);
            rhs.push((s - target) / norm);
        }
        // Dual NNLS coordinate descent for min ||delta||²/2 subject to
        // J delta <= -rhs. Maintain delta = -J' lambda incrementally.
        let mut lambda = vec![0.; rows.len()];
        let mut delta = vec![0.; dc.len() * n * n];
        for _ in 0..256 {
            let mut max_change = 0_f64;
            for ((row, &r), l) in rows.iter().zip(&rhs).zip(&mut lambda) {
                let gap = r + row.iter().zip(&delta).map(|(a, b)| a * b).sum::<f64>();
                let step = gap.max(-*l);
                *l += step;
                max_change = max_change.max(step.abs());
                for (d, a) in delta.iter_mut().zip(row) {
                    *d -= step * a;
                }
            }
            if max_change < 1e-14 {
                break;
            }
        }
        let mut cols = delta.chunks_exact(n * n).zip(dc);
        for m in &mut self.modes {
            for imag in [false, true] {
                if imag && m.pole.im == 0. {
                    continue;
                }
                let (col, d) = cols.next().unwrap();
                for ((r, a), &x) in m.residue.iter_mut().zip(&mut self.direct).zip(col) {
                    if imag {
                        r.im += x;
                    } else {
                        r.re += x;
                    }
                    *a -= d.re * x;
                }
            }
        }
        Ok(())
    }

    // A small excess in a nearly lossless fit can be much larger than
    // the error budget of a weak reflection. Correct all entries by the
    // same relative factor. The shelf (a*s + b)/(s + b) has unit DC gain
    // and tends to a below the first fitted mode. Partial fractions scale
    // each old residue by the shelf at its pole. DC fixes the new residue.
    fn attenuate_fit(&mut self, a: f64) {
        let b = self
            .modes
            .iter()
            .map(|m| m.pole.abs())
            .fold(f64::INFINITY, f64::min)
            * 1e-3;
        let mut residue = self.core(0.);
        for d in &mut self.direct {
            *d *= a;
        }
        for mode in &mut self.modes {
            let gain = C::new(a, 0.) + C::new((1. - a) * b, 0.) / (mode.pole + C::new(b, 0.));
            for r in &mut mode.residue {
                *r = *r * gain;
            }
        }
        for (r, dc) in residue.iter_mut().zip(self.core(0.)) {
            *r -= dc;
        }
        self.modes.push(super::Mode {
            pole: C::new(-b, 0.),
            residue,
        });
        self.scale = self.scale.min(a);
    }

    pub(super) fn enforce(&mut self, fitted_dc: Option<&[f64]>) -> Result<()> {
        let unit = self.modes.iter().map(|m| m.pole.abs()).fold(0., f64::max);
        let n = self.ports();
        // Restore the measured DC after cancellation in a multi-pole fit.
        if let Some(target) = fitted_dc {
            let actual = self.core(0.);
            for ((d, &want), got) in self.direct.iter_mut().zip(target).zip(actual) {
                *d += want - got.re;
            }
        }
        let mut dc = self.core(0.);
        let original = sigma(&dc, n);
        if original > GAIN_LIMIT {
            let old_dc = dc.clone();
            project(
                &mut dc,
                n,
                original,
                if unit == 0. {
                    1. - 64. * f64::EPSILON
                } else {
                    1. - 1e-6
                },
            )?;
            for ((d, v), old) in self.direct.iter_mut().zip(dc).zip(old_dc) {
                if unit == 0. {
                    *d = v.re;
                } else {
                    *d += v.re - old.re;
                }
            }
            self.scale = sigma(&self.core(0.), n) / original;
        }
        // Static contractions and exactly certified lossless channels need
        // no Hamiltonian. This preserves ideal throughs and all-pass sections.
        if unit == 0. {
            return Ok(());
        }
        let mut d = sigma(&self.direct_complex(), n);
        if !unit.is_finite() || !d.is_finite() {
            return Err(error("unrepresentable passive realization"));
        }
        if d > DIRECT_LIMIT && super::modal_bound::bounded(self, unit) {
            return Ok(());
        }
        if d > DIRECT_LIMIT && d <= 1.001 {
            // Move the small feedthrough correction beyond the fitted
            // band. Adding the removed part at a fast pole preserves DC.
            let mut projected = self.direct_complex();
            project(&mut projected, n, d, DIRECT_LIMIT - 1e-10)?;
            let residue = self
                .direct
                .iter_mut()
                .zip(projected)
                .map(|(a, b)| {
                    let r = C::new(*a - b.re, 0.);
                    *a = b.re;
                    r
                })
                .collect();
            self.modes.push(super::Mode {
                pole: C::new(-unit * 1e5, 0.),
                residue,
            });
            d = sigma(&self.direct_complex(), n);
        }
        let unit = self.modes.iter().map(|m| m.pole.abs()).fold(unit, f64::max);
        for iteration in 0..40 {
            if iteration > 0 {
                d = sigma(&self.direct_complex(), n);
            }
            if d > DIRECT_LIMIT {
                self.scale = self.scale.min(DIRECT_LIMIT / d);
                self.perturb(f64::INFINITY, DIRECT_LIMIT - 1e-10)?;
                continue;
            }
            let mut peak = 0.;
            let verified = self.gain_bound(unit, d, true, &mut peak)?;
            if verified <= GAIN_LIMIT {
                return Ok(());
            }
            if iteration == 0 && fitted_dc.is_some() && verified <= 1. + FIT_HEADROOM {
                self.attenuate_fit(1. - 2. * FIT_HEADROOM);
                continue;
            }
            let upper = self.gain_bound(unit, d, false, &mut peak)?;
            self.scale = self.scale.min(1. / upper);
            if iteration == 0 && fitted_dc.is_some() && upper <= 1.001 && peak > 0. && peak < 1. {
                self.attenuate_fit((1. - 1e-6) / upper);
                // Verify the full axis again, including the new low pole.
                continue;
            }
            if upper <= 1. + 1e-6 {
                self.scale_core((1. - 64. * f64::EPSILON) / upper);
                d = sigma(&self.direct_complex(), n);
                if self.gain_bound(unit, d, true, &mut peak)? <= GAIN_LIMIT {
                    return Ok(());
                }
            }
            if peak <= 0. || peak >= 1. {
                break;
            }
            self.perturb(unit * peak / (1. - peak), 1. - 1e-6)?;
        }
        Err(error("unresolved DC-preserving passivity correction"))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::passive::{noise::bosma_modes, Mode};

    #[test]
    fn hamiltonian_rejects_bad_second_pivot() {
        for d in [1., 1. + 1e-14, f64::INFINITY, f64::NAN] {
            let mut rows = [vec![1., 1., 0.], vec![1., d, 1.]];
            assert!(eliminate(&mut rows, 2).is_err());
        }
    }

    #[test]
    fn coherent_gain_across_64_ports_is_clipped_before_thermal_noise() -> Result<()> {
        // Sweep weak correlations including 4.9e-15, 1e-14 and 1.63e-14.
        // The uniform incident wave has gain 1 + 63 * coupling.
        let n = 64;
        for k in (40..=166).step_by(3) {
            let coupling = f64::from(k) / 1e16;
            let mut h = vec![C::new(coupling, 0.); n * n];
            for d in h.iter_mut().step_by(n + 1) {
                d.re = 1.;
            }
            assert!(sigma(&h, n) > GAIN_LIMIT);
            assert!(bosma_modes(&h, n, 1.).is_err());
            let model =
                PassiveModel::from_modes(vec![0.; n], h.iter().map(|z| z.re).collect(), vec![])?;
            assert!(model.passivity_scale() < 1.);
            clip_scattering(&mut h, n)?;
            for (s, limit) in [(h, 1.), (model.scattering(0.), 1. - 64. * f64::EPSILON)] {
                let gain = sigma(&s, n);
                assert!(
                    gain <= limit,
                    "coupling {coupling:e}, gain {gain} > {limit}"
                );
                let common = crate::circuit::compensated_sum(s.iter().map(|z| z.re)) / n as f64;
                assert!(common <= GAIN_LIMIT, "common-mode gain {common}");
                bosma_modes(&s, n, 1.)?;
            }
        }
        Ok(())
    }

    #[test]
    fn projection_bounds_near_unitary_and_rank_deficient_64_ports() -> Result<()> {
        let n = 64;
        for seed in 0..8 {
            // Random row phases preserve Fourier orthogonality. Repeating
            // each column twice gives 32 null directions at the same peak gain.
            let phases: Vec<_> = (0..n)
                .map(|i| {
                    let key = (seed * n + i) as u64;
                    C::unit_degrees((crate::noise::mix(key) % 360) as f64)
                })
                .collect();
            for rank in [n, n / 2] {
                let scale = (1. + 1e-12) * (rank as f64).sqrt() / n as f64;
                let mut h: Vec<_> = (0..n * n)
                    .map(|k| {
                        let (i, j) = (k / n, k % rank);
                        phases[i] * C::unit_degrees(360. * (i * j) as f64 / n as f64) * scale
                    })
                    .collect();
                assert!(sigma(&h, n) > 1.);
                clip_scattering(&mut h, n)?;
                let gain = sigma(&h, n);
                assert!(gain <= 1., "seed {seed}, rank {rank}, gain {gain}");
            }
        }
        Ok(())
    }

    #[test]
    fn overflowing_static_gain_is_rejected() {
        assert!(PassiveModel::from_modes(vec![0.; 2], vec![1e308; 4], vec![]).is_err());
    }

    #[test]
    fn projection_covers_residual_correlations_below_the_rotation_floor() -> Result<()> {
        for k in 9..16 {
            let coupling = f64::from(k) * f64::EPSILON / 32.;
            let mut h = [C::new(coupling, 0.); 16];
            for d in h.iter_mut().step_by(5) {
                d.re = 1.;
            }
            assert!(sigma(&h, 4) > 1.);
            clip_scattering(&mut h, 4)?;
            assert!(sigma(&h, 4) <= 1.);
        }
        Ok(())
    }

    #[test]
    fn asymmetric_rc_fit_preserves_dc_and_certifies_lossless_contact() -> Result<()> {
        // Series R = Z0, shunt C. The dissipative resistor has a null
        // direction at every frequency, so the top singular value is one.
        let hz: Vec<_> = (0..=40).map(|k| 1e6 * 10f64.powf(k as f64 / 10.)).collect();
        let response = |f: f64| {
            let y = C::new(0., std::f64::consts::TAU * f * 1e-10);
            let one = C::new(1., 0.);
            let den = one * 3. + y * 2.;
            [
                one / den,
                one * 2. / den,
                one * 2. / den,
                (one - y * 2.) / den,
            ]
        };
        let samples: Vec<_> = hz.iter().copied().flat_map(response).collect();
        let model = PassiveModel::fit(2, &hz, &samples, 1, Some(&[0., 0.]))?;
        for (z, want) in model.scattering(0.).into_iter().zip(response(0.)) {
            assert!((z - want).abs() < 1e-12);
        }
        for i in -20..=80 {
            let f = 1e6 * 10f64.powf(i as f64 / 10.);
            let fit = model.scattering(f);
            assert!(sigma(&fit, 2) <= GAIN_LIMIT);
            // The fast feedthrough correction is outside the measured
            // band. Only passivity is required there.
            if (hz[0]..=hz[40]).contains(&f) {
                for (z, want) in fit.into_iter().zip(response(f)) {
                    assert!((z - want).abs() < 1e-6, "{f} Hz: {z:?} vs {want:?}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn enforcing_a_multipole_three_port_keeps_dc_and_bounds_the_peak() -> Result<()> {
        // A cyclic through connection with a lossless DC singular space,
        // two real poles and an active high-frequency feedthrough.
        let permutation = [0., 1., 0., 0., 0., 1., 1., 0., 0.];
        for dc in [0.25, 1.] {
            let make_mode = |rate: f64, gain: f64| Mode {
                pole: C::new(-rate, 0.),
                residue: permutation.map(|r| C::new(r * gain, 0.)).to_vec(),
            };
            let model = PassiveModel::from_modes(
                vec![0.; 3],
                permutation.map(|d| 1.25 * d).to_vec(),
                vec![make_mode(1., -0.125), make_mode(10., dc - 1.125)],
            )?;
            assert!(model.passivity_scale() < 1.);
            for (s, target) in model.scattering(0.).iter().zip(permutation) {
                assert!((s.re - dc * target).abs() <= 4. * f64::EPSILON);
            }
            for i in -80..=80 {
                assert!(sigma(&model.scattering(10_f64.powf(i as f64 / 10.)), 3) <= 1. + 1e-13);
            }
        }
        Ok(())
    }

    #[test]
    fn through_phase_can_break_passivity_of_a_rational_core() -> Result<()> {
        // r = 0.8/(1+s), t = s r. The undelayed gains both have
        // magnitude 0.8. A quarter-cycle delay aligns r and t at w = 1.
        let model = PassiveModel::from_modes(
            vec![0.; 2],
            vec![0., 0.8, 0.8, 0.],
            vec![Mode {
                pole: C::new(-1., 0.),
                residue: [0.8, -0.8, -0.8, 0.8].map(|v| C::new(v, 0.)).to_vec(),
            }],
        )?;
        assert_eq!(model.passivity_scale(), 1.);
        assert!(model
            .check_delayed_passivity(std::f64::consts::FRAC_PI_2)
            .is_err());
        Ok(())
    }

    #[test]
    fn unresolved_active_contact_is_an_error() {
        let raw = PassiveModel::validated(
            vec![0.],
            vec![0.],
            vec![Mode {
                pole: C::new(-1., 0.),
                residue: vec![C::new(2., 0.)],
            }],
            None,
        )
        .unwrap();
        // Gain is strictly above one around w = 1 and below it around w = 2.
        assert!(raw.refine_contact(1., 1., 1.).is_err());
        assert_eq!(raw.refine_contact(1., 2., 2.).unwrap(), None);
    }

    #[test]
    fn bounded_real_hamiltonian_finds_level_crossing() {
        // H_11(s) = 1/4 + 2/(1+s) reaches unit gain at sqrt(65/15).
        let raw = PassiveModel {
            delays: vec![0.; 2],
            direct: vec![0.25, 0., 0., 0.],
            modes: vec![Mode {
                pole: C::new(-1., 0.),
                residue: vec![C::new(2., 0.), C::default(), C::default(), C::default()],
            }],
            scale: 1.,
            delay_tap: None,
            through: None,
            rlgc: None,
            sample_band: None,
        };
        let w = (65.0_f64 / 15.).sqrt();
        let cuts = raw.hamiltonian_crossings(1.).unwrap();
        assert!(
            cuts.iter().any(|u| (u - w / (1. + w)).abs() < 1e-11),
            "{cuts:?}"
        );
    }

    #[test]
    fn jacobi_svd_sees_coupled_nonreciprocal_gain() {
        let h = [
            C::new(0.7, 0.2),
            C::new(-0.1, 0.9),
            C::new(0.6, 0.4),
            C::new(-0.1, 0.2),
        ];
        let trace: f64 = h.iter().map(|z| z.norm2()).sum();
        let det = (h[0] * h[3] - h[1] * h[2]).norm2();
        let expected = (0.5 * (trace + (trace * trace - 4. * det).sqrt())).sqrt();
        for scale in [1e-200, 1., 1e200] {
            assert!((sigma(&h.map(|v| v * scale), 2) / scale - expected).abs() < 1e-13);
        }
    }
}
