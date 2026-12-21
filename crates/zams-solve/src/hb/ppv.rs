//! The periodic timing adjoint of an autonomous, lumped HB solution.
use super::*;
use crate::floquet::PhaseDiffusion;
use std::collections::{BTreeMap, BTreeSet};

/// Residual-row perturbation projection vector (PPV), normalized in time units.
/// An injected current advances the oscillator clock by v1(t)^T i(t) dt.
#[derive(Clone, Debug)]
pub struct HbAdjoint {
    /// Same real Fourier series convention and time origin as the orbit.
    pub harmonics: Vec<Vec<Z>>,
    /// Multiplier of the phase condition in the bordered transpose solve.
    pub mu: f64,
    /// Maximum sampled |v1(t)^T C(t) x_dot(t) - 1|.
    pub normalization_error: f64,
    /// df0/dp per declared DC source value (before multiplication), in Hz/V or Hz/A.
    pub source_sensitivities: BTreeMap<String, f64>,
    frequency_hz: f64,
}

impl HbAdjoint {
    /// df0/dp for a parameter with known partial derivative of the physical
    /// HB residual (flow + dQ/dt - drive) at fixed state and frequency.
    /// Supply its DC through K coefficients in the orbit's Fourier convention.
    /// Every parameter reuses the same adjoint.
    pub fn frequency_sensitivity(&self, residual_partial: &[Vec<Z>]) -> Result<f64> {
        if residual_partial.len() != self.harmonics.len() {
            return Err(error("HB residual partial has wrong harmonic order"));
        }
        let mut mean = 0.;
        for (h, (a, b)) in self.harmonics.iter().zip(residual_partial).enumerate() {
            if a.len() != b.len() || (h == 0 && b.iter().any(|z| z.im != 0.)) {
                return Err(error("invalid HB residual partial"));
            }
            let inner: f64 = a
                .iter()
                .zip(b)
                .map(|(v, p)| v.re * p.re + v.im * p.im)
                .sum();
            mean += if h == 0 { inner } else { 2. * inner };
        }
        let df = -self.frequency_hz * mean;
        if !df.is_finite() {
            return Err(error("non-finite HB frequency sensitivity"));
        }
        Ok(df)
    }
}

// LU fill can be dense across all real harmonic coordinates. Limit the
// complete bordered order before allocating sampling or factor workspaces.
fn bordered_order(k: usize, dim: usize) -> Result<usize> {
    const MAX_ORDER: usize = 2048;
    k.checked_mul(2)
        .and_then(|n| n.checked_add(1))
        .and_then(|n| n.checked_mul(dim))
        .and_then(|n| n.checked_add(1))
        .filter(|&n| n <= MAX_ORDER)
        .ok_or_else(|| error("autonomous HB bordered adjoint exceeds the dense dimension limit"))
}

// Assemble the transpose in real, independent Fourier coordinates. For l>0
// both +l and -l change when Re(X_l) or Im(X_l) changes. Each output bin h
// differentiates charge at its own frequency, including for time-varying C.
fn bordered_transpose(jacs: &[Jacobian], b: &[Vec<Z>], x: &[Vec<Z>], omega: f64) -> Result<Matrix> {
    let k = x.len() - 1;
    let dim = x[0].len();
    let order = bordered_order(k, dim)?;
    let size = order - 1;
    let mut matrix = Matrix::new(order);
    let re = |h: usize| (2 * h).saturating_sub(1) * dim;
    for row in 0..dim {
        let cols: BTreeSet<_> = jacs
            .iter()
            .flat_map(|(g, c)| g.row(row).iter().chain(c.row(row)).map(|&(col, _)| col))
            .collect();
        for col in cols {
            let coefficients = |charge| {
                let mut a: Vec<_> = jacs
                    .iter()
                    .map(|(g, c)| Z::new(if charge { c } else { g }.get(row, col), 0.))
                    .collect();
                fft(&mut a, false);
                a
            };
            let g = coefficients(false);
            let c = coefficients(true);
            for h in 0..=k {
                let coeff = |index: usize| g[index] + Z::new(0., h as f64 * omega) * c[index];
                for l in 0..=k {
                    let plus = coeff((h + g.len() - l) % g.len());
                    let minus = if l == 0 { Z::default() } else { coeff(h + l) };
                    let real = plus + minus;
                    let diff = plus - minus;
                    matrix.add(re(l) + col, re(h) + row, real.re);
                    if h > 0 {
                        matrix.add(re(l) + col, 2 * h * dim + row, real.im);
                    }
                    if l > 0 {
                        matrix.add(2 * l * dim + col, re(h) + row, -diff.im);
                        if h > 0 {
                            matrix.add(2 * l * dim + col, 2 * h * dim + row, diff.re);
                        }
                    }
                }
            }
        }
    }
    // g fixes one quadrature of the strongest fundamental component.
    // Scale the phase condition so g^T dX/dtheta = 1.
    let (i, &z) = x[1]
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
        .ok_or_else(|| error("empty autonomous HB state"))?;
    let (slot, tangent) = if z.re.abs() >= z.im.abs() {
        (2 * dim + i, z.re)
    } else {
        (dim + i, -z.im)
    };
    if !tangent.recip().is_finite() {
        return Err(error("autonomous HB requires a nonzero fundamental"));
    }
    matrix.add(slot, size, tangent.recip());
    for (i, v) in pack(b).into_iter().enumerate() {
        matrix.add(size, i, v);
    }
    Ok(matrix)
}

impl Circuit {
    /// Solve `[J^T g; b^T 0] [w; mu] = [0; 1]`, with `b = dR/d(log f0)`.
    /// Returns the timing PPV and all independent DC-source sensitivities after
    /// verifying the physical orbit and a single neutral Floquet multiplier.
    /// The complete bordered solve is limited to 2048 real coordinates.
    pub fn hb_auto_adjoint(&self, orbit: &HarmonicBalance) -> Result<HbAdjoint> {
        let x = &orbit.harmonics;
        let k = x.len().saturating_sub(1);
        let omega = TAU * orbit.frequency_hz;
        let dim = self.core.init.len();
        let bias = self.autonomous_bias()?;
        if !(1..=MAX_HARMONICS).contains(&k)
            || dim == 0
            || omega <= 0.
            || !(omega * k as f64).is_finite()
            || !orbit.frequency_hz.recip().is_finite()
            || x.iter()
                .any(|v| v.len() != dim || v.iter().any(|z| !z.is_finite()))
            || x[0].iter().any(|z| z.im != 0.)
        {
            return Err(error("invalid autonomous HB orbit"));
        }
        bordered_order(k, dim)?;
        let n = 2 * pac::conversion_grid(k);
        let mut circuit = self.hb_biased_worker(bias)?;
        let dc_drive = circuit.take_hb_dc_drive();
        circuit.hb_instantaneous();
        let system = System {
            drive_bin: 1,
            load: None,
            workers: circuit.into_phase_workers(n)?,
            omega,
            n,
            dc_drive,
            drive: vec![vec![Z::default(); dim]],
            waves: vec![vec![]; k + 1],
        };
        let mut b = vec![vec![Z::default(); dim]; n / 2 + 1];
        let e = system.evaluate_grid(x, 0., SampleMode::Newton, n, n / 2, Some(&mut b))?;
        if scaled_peak(&e.residual, &e.scale, &e.roundoff, omega, 1e-6) > 1. {
            return Err(error("unresolved autonomous HB orbit residual"));
        }
        let ncheck = 2 * n + 1;
        let check = system.evaluate_grid(x, 0., SampleMode::Verify, ncheck, ncheck / 2, None)?;
        if scaled_peak(&check.residual, &check.scale, &check.roundoff, omega, 1e-6) > 1. {
            return Err(error(
                "unresolved autonomous HB orbit residual on coprime grid",
            ));
        }
        stability::check_autonomous(&e.jacobians, orbit.frequency_hz, |theta| {
            let mut state: Vec<_> = x[0].iter().map(|z| z.re).collect();
            for (h, band) in x.iter().enumerate().skip(1) {
                let rotation = phase(h as f64 * theta);
                for (value, z) in state.iter_mut().zip(band) {
                    *value += 2. * (rotation * *z).re;
                }
            }
            system.workers[0].transient_jacobians(0., &state)
        })?;
        let matrix = bordered_transpose(&e.jacobians, &b[..=k], x, omega)?;
        let mut rhs = vec![0.; matrix.dim()];
        *rhs.last_mut().unwrap() = 1.;
        let (mut w, _) = crate::linear::solve(&matrix, &rhs, &Backend::Sparse)?;
        let mu = w.pop().unwrap();
        if !mu.is_finite() || mu.abs() > 1e-9 {
            return Err(error(format!(
                "unresolved autonomous HB phase multiplier {mu:e}"
            )));
        }
        let mut v1 = unpack(&w, dim);
        // Packed transpose weights multiply Re/Im once. Parseval counts each
        // non-DC bin twice when reconstructing the physical periodic adjoint.
        for z in v1.iter_mut().skip(1).flatten() {
            *z = *z * 0.5;
        }
        let xdot = time_derivative(x, omega);
        let states = synthesize(x, ncheck);
        let rates = synthesize(&xdot, ncheck);
        let weights = synthesize(&v1, ncheck);
        let mut normalization_error = 0_f64;
        for ((state, rate), weight) in states.iter().zip(rates).zip(weights) {
            let (_, c) = system.workers[0].transient_jacobians(0., state)?;
            let norm: f64 = c
                .product(&rate)
                .iter()
                .zip(weight)
                .map(|(q, w)| q * w)
                .sum();
            if !norm.is_finite() || (norm - 1.).abs() > 1e-6 {
                return Err(error(format!(
                    "unresolved autonomous HB PPV normalization {norm:e}"
                )));
            }
            normalization_error = normalization_error.max((norm - 1.).abs());
        }
        let mut source_sensitivities = BTreeMap::new();
        for (name, source) in &self.core.named_sources {
            let (p, n) = self.source_rows(source.index);
            let dc = |r: crate::Node| v1[0].get(r.0).map_or(0., |v| v.re);
            // The PPV differentiates total injection. A unit change on the
            // source card changes every parallel copy by that amount.
            let df = source
                .multiplier
                .apply(orbit.frequency_hz * (dc(p) - dc(n)))
                .map_err(|_| error("non-finite HB source sensitivity"))?;
            source_sensitivities.insert(name.clone(), df);
        }
        Ok(HbAdjoint {
            harmonics: v1,
            mu,
            normalization_error,
            source_sensitivities,
            frequency_hz: orbit.frequency_hz,
        })
    }

    /// Free-running white timing diffusion. Use [PhaseDiffusion::l_dbc_per_hz]
    /// for the SSB Lorentzian at any offset. A declared flicker process is
    /// unsupported even when its power is zero at the sampled biases.
    /// Use [Self::hb_auto_pnoise_at] for the linearized spectrum including flicker.
    pub fn hb_auto_pnoise(&self, orbit: &HarmonicBalance) -> Result<PhaseDiffusion> {
        self.require_white_declarations("autonomous HB PNoise", true)?;
        let ppv = self.hb_auto_adjoint(orbit)?;
        let average = |n, shift| -> Result<f64> {
            let states = synthesize(&shifted_harmonics(&orbit.harmonics, shift), n);
            let weights = synthesize(&shifted_harmonics(&ppv.harmonics, shift), n);
            let mut power = 0.;
            for (i, (x, w)) in states.iter().zip(weights).enumerate() {
                for device in &self.core.devices {
                    let local = super::super::terminal_bias(device.0.as_ref(), x);
                    if !device.flicker_sources(&local, x.len())?.is_empty() {
                        return Err(error(
                            "autonomous HB PNoise does not support declared 1/f flicker noise",
                        ));
                    }
                }
                let t = (i as f64 / n as f64 + shift / TAU) / orbit.frequency_hz;
                power += self.phase_noise_power(t, x, &w)?;
            }
            // The noise hooks supply one-sided densities. Timing variance
            // integrates the two-sided white intensity, half the one-sided PSD.
            Ok(0.5 * (power / n as f64))
        };
        let n = orbit.pnoise_sample_count();
        let c = average(n, 0.)?;
        let check = average(
            n + 1,
            TAU * std::f64::consts::FRAC_1_SQRT_2 / (n + 1) as f64,
        )?;
        if !c.is_finite() || !check.is_finite() || (c - check).abs() > 1e-8 * c.max(check) {
            return Err(error("unresolved autonomous HB white noise average"));
        }
        Ok(PhaseDiffusion {
            c,
            f0_hz: orbit.frequency_hz,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn limits_coupled_order_including_border() {
        assert_eq!(bordered_order(31, 32).unwrap(), 2017);
        assert!(bordered_order(31, 33).is_err());
        assert!(bordered_order(1, usize::MAX).is_err());
        assert!(bordered_order(usize::MAX, 1).is_err());
    }
}
