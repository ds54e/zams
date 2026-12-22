use super::{linalg::eigen, PassiveModel};
use crate::{error, Complex64 as C, Result};

pub(super) const GAIN_LIMIT: f64 = 1. + 64. * f64::EPSILON;

/// One-sided complex Jacobi SVD. Gershgorin on the final Gram matrix
/// gives an upper bound even if a cluster did not fully diagonalize.
pub(crate) fn sigma(h: &[C], n: usize) -> f64 {
    if h.iter().any(|z| !z.is_finite()) {
        return f64::INFINITY;
    }
    let scale = h
        .iter()
        .map(|z| z.re.abs().max(z.im.abs()))
        .fold(0., f64::max);
    if scale == 0. {
        return 0.;
    }
    let mut cols: Vec<Vec<C>> = (0..n)
        .map(|j| {
            (0..n)
                .map(|i| {
                    let z = h[i * n + j];
                    C::new(z.re / scale, z.im / scale)
                })
                .collect()
        })
        .collect();
    let mut norm: Vec<f64> = cols
        .iter()
        .map(|c| c.iter().map(|z| z.norm2()).sum())
        .collect();
    let mut bound = 0.;
    for _ in 0..16 {
        let mut off = vec![0.; n];
        let mut changed = false;
        for j in 1..n {
            for i in 0..j {
                let (left, right) = cols.split_at_mut(j);
                let (v, w) = (&mut left[i], &mut right[0]);
                let z = v
                    .iter()
                    .zip(w.iter())
                    .fold(C::default(), |s, (&v, &w)| s + v.conj() * w);
                let b = z.abs();
                off[i] += b;
                off[j] += b;
                if b <= 1e-14 * (norm[i] * norm[j]).sqrt() || b == 0. {
                    continue;
                }
                let d = (norm[j] - norm[i]) / (2. * b);
                let t = d.signum() / (d.abs() + d.hypot(1.));
                let c = 1. / t.hypot(1.);
                let s = z * (t * c / b);
                for (v, w) in v.iter_mut().zip(w) {
                    let (x, y) = (*v, *w);
                    *v = x * c - y * s.conj();
                    *w = x * s + y * c;
                }
                norm[i] = (norm[i] - t * b).max(0.);
                norm[j] += t * b;
                changed = true;
            }
        }
        bound = norm.iter().zip(off).map(|(a, b)| a + b).fold(0., f64::max);
        if !changed {
            return scale * bound.sqrt();
        }
    }
    // Entries measured during rotations do not describe one Gram matrix.
    // Recompute the row sums if the sweep limit was reached.
    for (i, v) in cols.iter().enumerate() {
        let row = cols
            .iter()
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

impl PassiveModel {
    // Imaginary eigenvalues of the scattering bounded-real Hamiltonian
    // locate unit-singular-value crossings. For large systems its port
    // Schur complement is I-H(jw)* H(jw); certify that form directly below.
    fn hamiltonian_crossings(&self, unit: f64) -> Vec<f64> {
        let n = self.ports();
        let states = self.pole_count() * n;
        if states == 0 || states > 24 {
            return vec![];
        }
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
        // Eliminate u from u = B' z + D'(Cx + Du), using pivoted
        // elimination on the port block. Feedthrough at unity is handled by
        // the interval test, which is regular at infinity.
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
        for k in 0..n {
            let pivot = (k..n)
                .max_by(|&i, &j| r[i][k].abs().total_cmp(&r[j][k].abs()))
                .unwrap();
            r.swap(k, pivot);
            let d = r[k][k];
            if d.abs() < 1e-10 {
                return vec![];
            }
            for x in &mut r[k][k..] {
                *x /= d;
            }
            let row = r[k].clone();
            for (i, v) in r.iter_mut().enumerate() {
                if i != k {
                    let f = v[k];
                    for (x, &y) in v[k..].iter_mut().zip(&row[k..]) {
                        *x -= f * y;
                    }
                }
            }
        }
        let mut ham = vec![vec![C::default(); 2 * states]; 2 * states];
        for j in 0..2 * states {
            let y: Vec<_> = (0..n)
                .map(|i| {
                    let cx = if j < states { c[i][j] } else { 0. };
                    cx + (0..n)
                        .map(|k| self.direct[i * n + k] * r[k][n + j])
                        .sum::<f64>()
                })
                .collect();
            for i in 0..states {
                ham[i][j].re = if j < states { a[i][j] } else { 0. }
                    + (0..n).map(|k| b[i][k] * r[k][n + j]).sum::<f64>();
                ham[i + states][j].re = if j >= states { -a[j - states][i] } else { 0. }
                    - (0..n).map(|k| c[k][i] * y[k]).sum::<f64>();
            }
        }
        eigen(ham)
            .unwrap_or_default()
            .into_iter()
            .filter(|z| z.im > 0. && z.re.abs() < 1e-7 * (1. + z.im))
            .map(|z| z.im / (1. + z.im))
            .collect()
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
    fn gain_bound(&self, unit: f64, verify: bool) -> Result<f64> {
        let n = self.ports();
        let direct: Vec<_> = self.direct.iter().map(|&v| C::new(v, 0.)).collect();
        let at_inf = sigma(&direct, n);
        if !at_inf.is_finite() || !unit.is_finite() {
            return Err(error("unrepresentable passive realization"));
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
                    terms.push((pole, slope, 2. * norm * (-pole.re) * slope.abs()));
                }
                let w = p.im.abs().max(-p.re);
                cuts.push(w / (1. + w));
            }
            if !verify {
                cuts.extend(self.hamiltonian_crossings(unit));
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
            for pair in cuts.windows(2) {
                let right = value(pair[1]);
                sampled = sampled.max(right);
                let mut work = vec![(pair[0], pair[1], left, right, 0)];
                while let Some((lo, hi, vl, vr, depth)) = work.pop() {
                    if verify && sampled.max(upper) > GAIN_LIMIT {
                        return Ok(sampled.max(upper));
                    }
                    let du = hi - lo;
                    let curvature: f64 = terms
                        .iter()
                        .filter(|v| v.2 != 0.)
                        .map(|&(p, d, weight)| {
                            let closest = if d.norm2() == 0. {
                                lo
                            } else {
                                ((p * d.conj()).re / d.norm2()).clamp(lo, hi)
                            };
                            weight / (d * closest - p).abs().powi(3)
                        })
                        .sum();
                    let bound = vl.max(vr) + du * du * curvature / 8.;
                    if !bound.is_finite() {
                        return Err(error("unrepresentable passivity bound"));
                    }
                    let target = upper.max(GAIN_LIMIT);
                    if bound <= target
                        || (!verify && bound - vl.max(vr) <= 2e-5 * target)
                        || depth == 48
                        || (hi + lo) * 0.5 == lo
                        || (hi + lo) * 0.5 == hi
                    {
                        upper = upper.max(bound);
                    } else {
                        let mid = (lo + hi) * 0.5;
                        let vm = value(mid);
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

    pub(super) fn enforce(&mut self, fitted_dc: Option<&[f64]>) -> Result<()> {
        let unit = self.modes.iter().map(|m| m.pole.abs()).fold(0., f64::max);
        let upper = self.gain_bound(unit, false)?;
        if upper <= GAIN_LIMIT {
            return Ok(());
        }
        let core_dc = self.core(0.);
        let dc = match fitted_dc {
            Some(values) => values.iter().map(|&v| C::new(v, 0.)).collect(),
            None => core_dc.clone(),
        };
        let margin = 1. - 64. * f64::EPSILON;
        let scale = margin / upper;
        if sigma(&dc, self.ports()) > GAIN_LIMIT {
            // An active DC sample cannot be preserved.
            self.scale_core(scale);
            return Ok(());
        }

        // Start the low-pass a decade below the slowest pole. At and
        // above that pole it passes at most 1/10 of the DC correction.
        // Reserving b of gain reduces the scale by b/upper, increasing
        // the residual norm by at most b since ||H(0)|| <= upper.
        // Thus (||dc - scale * H(0)|| + b) / 10 <= b suffices.
        const RATIO: f64 = 10.;
        let correction = |core: &[C], alpha: f64| -> Vec<C> {
            dc.iter()
                .zip(core)
                .map(|(d, h)| C::new(d.re - alpha * h.re, 0.))
                .collect()
        };
        let budget = sigma(&correction(&core_dc, scale), self.ports()) / (RATIO - 1.);
        self.scale_core((margin - budget) / upper);

        // Use the realized residual so cancellation in the fitted
        // coefficients does not leak through a high-impedance DC load.
        let residual = correction(&self.core(0.), 1.);
        if residual.iter().all(|z| z.re == 0.) {
            return Ok(());
        }
        let slowest = self.modes.iter().map(|m| m.pole.abs()).fold(unit, f64::min);
        let mut rate = slowest / RATIO;
        self.modes.push(super::Mode {
            pole: C::new(-rate, 0.),
            residue: residual,
        });
        // Lower the corner until the full-band bound also certifies
        // the transition back to the original DC matrix.
        for _ in 0..20 {
            if rate <= 0. {
                break;
            }
            self.modes.last_mut().unwrap().pole.re = -rate;
            if self.gain_bound(unit, true)? <= GAIN_LIMIT {
                return Ok(());
            }
            rate /= RATIO;
        }
        Err(error("unresolved DC-preserving passivity correction"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::passive::Mode;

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
        };
        let w = (65.0_f64 / 15.).sqrt();
        let cuts = raw.hamiltonian_crossings(1.);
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
