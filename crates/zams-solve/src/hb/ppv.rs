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
    /// Absolute frequency correction from the independent residual, with a roundoff floor.
    pub df_unc_hz: f64,
    /// Largest transverse multiplier magnitude and its distance below one.
    pub transverse_radius: f64,
    pub transverse_margin: f64,
    frequency_hz: f64,
}

impl HbAdjoint {
    pub fn q_eff(&self) -> f64 {
        std::f64::consts::PI / -self.transverse_radius.ln()
    }

    /// Require both a part per billion and a thousandth of the linewidth.
    pub fn check_frequency(&self) -> Result<()> {
        let limit = self.frequency_hz * 1e-9_f64.min(1e-3 / self.q_eff());
        if self.df_unc_hz > limit {
            return Err(error(format!(
                "unresolved HB frequency: df_unc_hz={} exceeds {limit}",
                self.df_unc_hz
            )));
        }
        Ok(())
    }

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

fn bordered_order(k: usize, dim: usize) -> Result<usize> {
    k.checked_mul(2)
        .and_then(|n| n.checked_add(1))
        .and_then(|n| n.checked_mul(dim))
        .and_then(|n| n.checked_add(1))
        .ok_or_else(|| error("autonomous HB bordered adjoint order overflow"))
}

// Assemble the transpose in real, independent Fourier coordinates. For l>0
// both +l and -l change when Re(X_l) or Im(X_l) changes. Each output bin h
// differentiates charge at its own frequency, including for time-varying C.
fn bordered_transpose(jacs: &[Jacobian], b: &[Vec<Z>], x: &[Vec<Z>], omega: f64) -> Result<Matrix> {
    let k = x.len() - 1;
    let dim = x[0].len();
    let order = bordered_order(k, dim)?;
    let size = order - 1;
    let mut matrix = harmonic_transpose(jacs, k, omega, false);
    let (slot, tangent) = phase_border(x)?;
    matrix.add(slot, size, tangent.recip());
    for (i, v) in pack(b).into_iter().enumerate() {
        matrix.add(size, i, v);
    }
    Ok(matrix)
}

fn harmonic_transpose(jacs: &[Jacobian], k: usize, omega: f64, charge: bool) -> Matrix {
    let dim = jacs[0].0.dim();
    let mut matrix = Matrix::new((2 * k + 1) * dim + 1);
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
                let coeff = |index: usize| {
                    if charge {
                        c[index]
                    } else {
                        g[index] + Z::new(0., h as f64 * omega) * c[index]
                    }
                };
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
    matrix
}

#[path = "deflated.rs"]
mod deflated;

fn phase_border(x: &[Vec<Z>]) -> Result<(usize, f64)> {
    let dim = x[0].len();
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
    Ok((slot, tangent))
}

// In real waveform coordinates the transpose is G^T v - C^T dv/dt.
// Parseval doubles the nonzero bands of b and halves the phase row g.
// Equilibrate both borders before iteration, then undo the change of
// variables. No normalization is inferred from the computed waveform.
fn iterative_adjoint(
    system: &System,
    mut jacs: Vec<Jacobian>,
    b: &[Vec<Z>],
    x: &[Vec<Z>],
) -> Result<(Spectrum, f64)> {
    let dim = x[0].len();
    let mut blocks = Blocks::new(&jacs[0].0, x.len())?;
    system.factor(&mut blocks, &jacs)?;
    // Form I + P*(J - mean J) so large constant LC terms cancel
    // before transforms instead of after an ill-conditioned band solve.
    for (g, c) in &mut jacs {
        for col in 0..dim {
            for i in blocks.pattern.col_ptr[col]..blocks.pattern.col_ptr[col + 1] {
                let row = blocks.pattern.row_idx[i];
                let (dg, dc) = blocks.mean[i];
                g.add(row, col, -dg);
                c.add(row, col, -dc);
            }
        }
    }
    let mut work = Vec::new();
    let mut precondition =
        |v: &mut Spectrum| blocks.solve_bands(0, v, &mut work, Operator::Adjoint);
    let mut row = pack(b);
    let n = row.len();
    for a in &mut row[dim..] {
        *a *= 2.;
    }
    let norm = |v: &[f64]| v.iter().fold(0_f64, |r, a| r.hypot(*a));
    let r = norm(&row);
    let (slot, tangent) = phase_border(x)?;
    let mut g = vec![0.; n];
    g[slot] = 0.5 / tangent;
    let mut col = unpack(&g, dim);
    precondition(&mut col);
    let col = pack(&col);
    let c = norm(&col);
    if !(r > 0. && c > 0. && r.is_finite() && c.is_finite()) {
        return Err(error("singular HB adjoint border"));
    }
    let mut input = Spectrum::new();
    let mut result = vec![vec![Z::default(); dim]; x.len()];
    let mut grid = PhaseGrid::default();
    let mut rhs = vec![0.; n + 1];
    rhs[n] = 1.;
    let mut workspace = GmresWorkspace::default();
    let solution = workspace.solve(&rhs, 1e-14, 1e-12, 96, |v, out| {
        unpack_into(&v[..n], dim, &mut input);
        tangent::Tangent::adjoint_spectrum(
            system.omega,
            &input,
            &jacs,
            None,
            &mut grid,
            &mut result,
        );
        precondition(&mut result);
        pack_into(&result, &mut out[..n]);
        for ((z, a), w) in out.iter_mut().zip(&col).zip(v) {
            *z += w + v[n] * (a / c);
        }
        out[n] = row.iter().zip(v).map(|(a, w)| (a / r) * w).sum();
    })?;
    let mut ppv = unpack(&solution[..n], dim);
    for a in ppv.iter_mut().flatten() {
        *a = *a * r.recip();
    }
    Ok((ppv, solution[n] / r / c))
}

#[derive(Debug)]
pub(in crate::circuit) struct AdjointCache {
    core: std::sync::Weak<crate::circuit::Core>,
    orbit: HarmonicBalance,
    result: Arc<std::sync::OnceLock<Result<Arc<HbAdjoint>>>>,
}

impl Circuit {
    /// Solve `[J^T g; b^T 0] [w; mu] = [0; 1]`, with `b = dR/d(log f0)`.
    /// Returns the timing PPV and all independent DC-source sensitivities after
    /// verifying the physical orbit and a single neutral Floquet multiplier.
    pub fn hb_auto_adjoint(&self, orbit: &HarmonicBalance) -> Result<HbAdjoint> {
        self.cached_adjoint(orbit).map(|p| (*p).clone())
    }

    pub(super) fn cached_adjoint(&self, orbit: &HarmonicBalance) -> Result<Arc<HbAdjoint>> {
        let bias = self.autonomous_bias()?;
        // Public coefficients are editable. Never reuse a result across
        // changes to the spectrum or to the model behind a COW clone.
        let result = {
            let mut workspace = self.workspace.lock().unwrap();
            let core = Arc::downgrade(&self.core);
            let cache = &mut workspace.hb_adjoint;
            if cache
                .as_ref()
                .is_none_or(|v| !v.core.ptr_eq(&core) || !stability::same_orbit(&v.orbit, orbit))
            {
                *cache = Some(AdjointCache {
                    core,
                    orbit: orbit.clone(),
                    result: Default::default(),
                });
            }
            cache.as_ref().unwrap().result.clone()
        };
        result
            .get_or_init(|| self.compute_adjoint(orbit, bias, false).map(Arc::new))
            .clone()
    }

    pub(super) fn autonomous_system(
        &self,
        bias: Vec<f64>,
        omega: f64,
        k: usize,
        n: usize,
    ) -> Result<System> {
        let dim = self.core.init.len();
        let mut circuit = self.hb_biased_worker(bias)?;
        let dc_drive = circuit.take_hb_dc_drive();
        circuit.hb_instantaneous();
        Ok(System {
            drive_bin: 1,
            load: None,
            workers: circuit.into_phase_workers(n)?,
            omega,
            n,
            dc_drive,
            drive: vec![vec![Z::default(); dim]],
            waves: vec![vec![]; k + 1],
        })
    }

    pub(super) fn compute_adjoint(
        &self,
        orbit: &HarmonicBalance,
        bias: Vec<f64>,
        refine_margin: bool,
    ) -> Result<HbAdjoint> {
        let x = &orbit.harmonics;
        let k = x.len().saturating_sub(1);
        self.check_lumped_band(orbit.frequency_hz, k as f64 * orbit.frequency_hz)?;
        let omega = TAU * orbit.frequency_hz;
        let dim = self.core.init.len();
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
        let system = self.autonomous_system(bias, omega, k, n)?;
        let mut b = vec![vec![Z::default(); dim]; n / 2 + 1];
        let mut e = system.evaluate_grid(x, 0., SampleMode::Newton, n, n / 2, Some(&mut b))?;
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
        let mesh = stability::check_autonomous(
            &e.jacobians,
            &self.capacitor_shunts(),
            orbit.frequency_hz,
            refine_margin,
            |theta| {
                let mut state: Vec<_> = x[0].iter().map(|z| z.re).collect();
                for (h, band) in x.iter().enumerate().skip(1) {
                    let rotation = phase(h as f64 * theta);
                    for (value, z) in state.iter_mut().zip(band) {
                        *value += 2. * (rotation * *z).re;
                    }
                }
                system.workers[0].transient_jacobians(0., &state)
            },
        )?;
        // Preserve the established rounding of small high-Q reference
        // problems. Unresolved pairs also need the assembled pencil.
        let deflate = matches!(mesh, stability::AutonomousMesh::UnresolvedPair);
        if deflate && bordered_order(k, dim)? > 2048 {
            return Err(error(
                "autonomous transverse Floquet deflation exceeds order limit",
            ));
        }
        let (v1, mu) = if bordered_order(k, dim)? <= 128 || deflate {
            let matrix = bordered_transpose(&e.jacobians, &b[..=k], x, omega)?;
            let mut rhs = vec![0.; matrix.dim()];
            *rhs.last_mut().unwrap() = 1.;
            let (mut w, _) =
                crate::linear::solve(&matrix, &rhs, &Backend::Sparse).map_err(|e| {
                    if deflate {
                        error(format!("undecidable transverse Floquet phase border: {e}"))
                    } else {
                        e
                    }
                })?;
            let mu = w.pop().unwrap();
            let mut v1 = unpack(&w, dim);
            // Packed transpose weights multiply Re/Im once. Parseval counts each
            // non-DC bin twice when reconstructing the physical periodic adjoint.
            for z in v1.iter_mut().skip(1).flatten() {
                *z = *z * 0.5;
            }
            (v1, mu)
        } else {
            iterative_adjoint(&system, std::mem::take(&mut e.jacobians), &b[..=k], x)?
        };
        if !mu.is_finite() || mu.abs() > 1e-9 {
            return Err(error(format!(
                "unresolved autonomous HB phase multiplier {mu:e}"
            )));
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
        let (transverse_radius, transverse_margin) = match mesh {
            stability::AutonomousMesh::Resolved(r) => (r, 1. - r),
            stability::AutonomousMesh::UnresolvedPair => {
                deflated::certify(&e.jacobians, x, &v1, &b[..=k], orbit.frequency_hz)
                    .map_err(|e| error(format!("autonomous transverse Floquet deflation: {e}")))?
            }
        };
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
        let mut adjoint = HbAdjoint {
            df_unc_hz: 0.,
            harmonics: v1,
            transverse_radius,
            transverse_margin,
            mu,
            normalization_error,
            source_sensitivities,
            frequency_hz: orbit.frequency_hz,
        };
        adjoint.df_unc_hz = adjoint.frequency_sensitivity(&check.residual[..=k])?.abs()
            + 32. * f64::EPSILON * orbit.frequency_hz;
        Ok(adjoint)
    }

    /// Free-running white timing diffusion. Use [PhaseDiffusion::l_dbc_per_hz]
    /// for the SSB Lorentzian at any offset. A declared flicker process is
    /// unsupported even when its power is zero at the sampled biases.
    /// Use [Self::hb_auto_pnoise_at] for the linearized spectrum including flicker.
    pub fn hb_auto_pnoise(&self, orbit: &HarmonicBalance) -> Result<PhaseDiffusion> {
        self.require_white_declarations("autonomous HB PNoise", true)?;
        // A reversing junction needs product integration of |I| on both
        // grids. Reuse the same quadrature as its signed sideband powers.
        if !self.core.diodes.is_empty() {
            return Ok(PhaseDiffusion {
                c: self.hb_auto_frequency_noise(orbit)?.h0 * 0.5,
                f0_hz: orbit.frequency_hz,
            });
        }
        let ppv = self.cached_adjoint(orbit)?;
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
        let em =
            self.lumped_phase_power(orbit.frequency_hz, 0., ppv.harmonics.len() - 1, |k, row| {
                ppv.harmonics[k][row.0]
            })?;
        Ok(PhaseDiffusion {
            c: c + 0.5 * em,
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
        assert_eq!(bordered_order(31, 33).unwrap(), 2080);
        assert!(bordered_order(1, usize::MAX).is_err());
        assert!(bordered_order(usize::MAX, 1).is_err());
    }
}
