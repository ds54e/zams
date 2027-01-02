//! The periodic timing adjoint of an autonomous, lumped HB solution.
use super::*;
use crate::floquet::PhaseDiffusion;
use std::collections::BTreeMap;

/// Residual-row perturbation projection vector (PPV), normalized in time units.
/// An injected current advances the oscillator clock by v1(t)^T i(t) dt.
#[derive(Clone, Debug)]
pub struct HbAdjoint {
    /// Same Fourier convention, time origin and reported order as the orbit.
    pub harmonics: Vec<Vec<Z>>,
    /// Multiplier of the phase condition in the bordered transpose solve.
    pub mu: f64,
    /// Maximum sampled |v1(t)^T C(t) x_dot(t) - 1| at the solve order.
    pub normalization_error: f64,
    /// df0/dp per declared DC source value (before multiplication), in Hz/V or Hz/A.
    pub source_sensitivities: BTreeMap<String, f64>,
    /// Absolute frequency correction from the independent residual, with a roundoff floor.
    pub df_unc_hz: f64,
    /// Largest transverse multiplier magnitude and its distance below one.
    pub transverse_radius: f64,
    pub transverse_margin: f64,
    // Keep the checked, full-order tangent for both PXF sidebands.
    pub(super) conversion: Option<Arc<pac::PreparedConversion>>,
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

fn check_normalization(norm: f64) -> Result<f64> {
    let deviation = (norm - 1.).abs();
    if !norm.is_finite() || deviation > 1e-6 {
        return Err(error(format!(
            "unresolved autonomous HB PPV normalization {norm:e}"
        )));
    }
    Ok(deviation)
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
fn bordered_transpose(jacs: &[Jacobian], b: &[Vec<Z>], border: (usize, f64), omega: f64) -> Matrix {
    let mut matrix = harmonic_transpose(jacs, b.len() - 1, omega, false);
    let size = matrix.dim() - 1;
    let (slot, tangent) = border;
    matrix.add(slot, size, tangent.recip());
    for (i, v) in pack(b).into_iter().enumerate() {
        matrix.add(size, i, v);
    }
    matrix
}

fn harmonic_transpose(jacs: &[Jacobian], k: usize, omega: f64, charge: bool) -> Matrix {
    harmonic_columns(jacs, k, omega, charge, k)
}

// For the slow bias response only the DC output columns of C^T are
// needed. Keep all input harmonics for conversion into those columns.
fn harmonic_columns(jacs: &[Jacobian], k: usize, omega: f64, charge: bool, last: usize) -> Matrix {
    let dim = jacs[0].0.dim();
    let mut matrix = Matrix::new((2 * k + 1) * dim + 1);
    let re = |h: usize| (2 * h).saturating_sub(1) * dim;
    let mut seen = vec![usize::MAX; dim];
    let mut cols = Vec::new();
    let mut g = vec![Z::default(); jacs.len()];
    let mut c = g.clone();
    for row in 0..dim {
        // Stamps can move between phases. Form the union once per row.
        cols.clear();
        for (flow, cap) in jacs {
            for &(col, _) in flow.row(row).iter().chain(cap.row(row)) {
                if seen[col] != row {
                    seen[col] = row;
                    cols.push(col);
                }
            }
        }
        cols.sort_unstable();
        for &col in &cols {
            for (i, (flow, cap)) in jacs.iter().enumerate() {
                if !charge {
                    g[i] = Z::new(flow.get(row, col), 0.);
                }
                c[i] = Z::new(cap.get(row, col), 0.);
            }
            if !charge {
                fft(&mut g, false);
            }
            fft(&mut c, false);
            for h in 0..=last {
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

#[path = "bias.rs"]
mod bias;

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
    if !tangent.is_finite() || !tangent.recip().is_finite() {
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
    (slot, tangent): (usize, f64),
) -> Result<(Spectrum, f64)> {
    let dim = b[0].len();
    let mut blocks = Blocks::new(&jacs[0].0, b.len())?;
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
    let mut g = vec![0.; n];
    g[slot] = 0.5 / tangent;
    let mut result = unpack(&g, dim);
    precondition(&mut result);
    pack_into(&result, &mut g);
    let col = g;
    let c = norm(&col);
    if !(r > 0. && c > 0. && r.is_finite() && c.is_finite()) {
        return Err(error("singular HB adjoint border"));
    }
    let mut input = Spectrum::new();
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
    unpack_into(&solution[..n], dim, &mut input);
    for a in input.iter_mut().flatten() {
        *a = *a * r.recip();
    }
    Ok((input, solution[n] / r / c))
}

// Real part of fft's odd-grid inverse, in increasing input-bin order.
// The gap between +K and -K is padding. Adding its zero terms cannot
// change a sum started at +0, even when the terms have a negative sign.
fn synthesize_odd(x: &[Vec<Z>], samples: &mut [Vec<f64>], roots: &[Z]) {
    let n = roots.len();
    let k = x.len() - 1;
    for (i, state) in samples.iter_mut().enumerate() {
        state.fill(0.);
        for h in (0..=k).chain(n - k..n) {
            let w = roots[h * i % n];
            let band = &x[h.min(n - h)];
            for (s, &z) in state.iter_mut().zip(band) {
                let z = if h > k { z.conj() } else { z };
                *s += (z * w).re;
            }
        }
    }
}

#[derive(Debug)]
pub(in crate::circuit) struct AdjointCache {
    core: std::sync::Weak<crate::circuit::Core>,
    truncation: Option<f64>,
    orbit: HarmonicBalance,
    refined: Option<Arc<HarmonicBalance>>,
    result: Arc<std::sync::OnceLock<Result<Arc<HbAdjoint>>>>,
}

impl AdjointCache {
    fn matches(&self, circuit: &Circuit, orbit: &HarmonicBalance) -> bool {
        self.core.ptr_eq(&Arc::downgrade(&circuit.core))
            && self.truncation == circuit.hb_truncation
            && stability::same_orbit(&self.orbit, orbit)
    }
}

impl Circuit {
    // Keep the verified orbit in the same cache as its public projection.
    // The single-ended retry must rotate the entire series before this step.
    pub(super) fn project_auto(&self, orbit: HarmonicBalance, k: usize) -> HarmonicBalance {
        if orbit.harmonics.len() <= k + 1 {
            return orbit;
        }
        let public = HarmonicBalance {
            frequency_hz: orbit.frequency_hz,
            fft_size: orbit.fft_size,
            harmonics: orbit.harmonics[..=k].to_vec(),
        };
        self.workspace.lock().unwrap().hb_adjoint = Some(AdjointCache {
            core: Arc::downgrade(&self.core),
            truncation: self.hb_truncation,
            orbit: public.clone(),
            refined: Some(Arc::new(orbit)),
            result: Default::default(),
        });
        public
    }

    pub(super) fn auto_refinement(
        &self,
        orbit: &HarmonicBalance,
    ) -> Result<Option<Arc<HarmonicBalance>>> {
        let workspace = self.workspace.lock().unwrap();
        let cache = workspace
            .hb_adjoint
            .as_ref()
            .filter(|v| v.matches(self, orbit))
            .ok_or_else(|| error("missing verified autonomous HB spectrum"))?;
        Ok(cache.refined.clone())
    }

    /// Solve `[J^T g; b^T 0] [w; mu] = [0; 1]`, with `b = dR/d(log f0)`.
    /// Returns the timing PPV and all independent DC-source sensitivities after
    /// verifying the physical orbit and a single neutral Floquet multiplier.
    pub fn hb_auto_adjoint(&self, orbit: &HarmonicBalance) -> Result<HbAdjoint> {
        self.cached_adjoint(orbit).map(|p| (*p).clone())
    }

    pub(super) fn cached_adjoint(&self, orbit: &HarmonicBalance) -> Result<Arc<HbAdjoint>> {
        if orbit.harmonics.len() > MAX_HARMONICS + 1 {
            return Err(error("invalid autonomous HB orbit"));
        }
        let bias = self.autonomous_bias()?;
        // Public coefficients are editable. Never reuse a result across
        // changes to the spectrum or to the model behind a COW clone.
        let (result, refined) = {
            let mut workspace = self.workspace.lock().unwrap();
            let core = Arc::downgrade(&self.core);
            let cache = &mut workspace.hb_adjoint;
            if cache.as_ref().is_none_or(|v| !v.matches(self, orbit)) {
                // Checking an edited spectrum or another policy must not evict the only
                // copy of the original orbit's verified cutoff tail.
                if cache
                    .as_ref()
                    .is_some_and(|v| v.core.ptr_eq(&core) && v.refined.is_some())
                {
                    drop(workspace);
                    return self.compute_adjoint(orbit, bias, false).map(Arc::new);
                }
                *cache = Some(AdjointCache {
                    core,
                    truncation: self.hb_truncation,
                    orbit: orbit.clone(),
                    refined: None,
                    result: Default::default(),
                });
            }
            let cache = cache.as_ref().unwrap();
            (cache.result.clone(), cache.refined.clone())
        };
        result
            .get_or_init(|| {
                let mut adjoint =
                    self.compute_adjoint(refined.as_deref().unwrap_or(orbit), bias, false)?;
                adjoint.harmonics.truncate(orbit.harmonics.len());
                Ok(Arc::new(adjoint))
            })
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
        if !(1..=REFINED_HARMONICS).contains(&k)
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
        let order = bordered_order(k, dim)?;
        let border = phase_border(x)?;
        let n = 2 * pac::conversion_grid(k);
        let system = self.autonomous_system(bias, omega, k, n)?;
        let mut b = vec![vec![Z::default(); dim]; n / 2 + 1];
        let mut grid = PhaseGrid::default();
        let samples = system.phase_samples(x, 0., SampleMode::Newton, n, &mut grid)?;
        let mut e = system.balance_samples(x, 0., n / 2, Some(&mut b), samples, &mut grid)?;
        let mut verification = Verification::default();
        if self.hb_truncation_defect(&mut verification, &mut e, omega) > 1. {
            return Err(error("unresolved autonomous HB orbit residual"));
        }
        let ncheck = 2 * n + 1;
        grid.residual = e.residual;
        grid.spare.scale = e.scale;
        grid.spare.roundoff = e.roundoff;
        // Newton and Verify compute identical scales. Retain the coprime
        // stamps for C*x_dot only on small nonlinear problems. Larger ones
        // keep streaming, and linear storage needs just one base stamp.
        let constant = self.traits().can_prove_clear();
        let retain = !constant && dim.saturating_pow(2) <= (1 << 19) / ncheck;
        let mode = if retain {
            SampleMode::Newton
        } else {
            SampleMode::Verify
        };
        let samples = system.phase_samples(x, 0., mode, ncheck, &mut grid)?;
        let mut check = system.balance_samples(x, 0., ncheck / 2, None, samples, &mut grid)?;
        if self.hb_truncation_defect(&mut verification, &mut check, omega) > 1. {
            return Err(error(
                "unresolved autonomous HB orbit residual on coprime grid",
            ));
        }
        let roots: Vec<_> = (0..ncheck)
            .map(|i| phase(TAU * i as f64 / ncheck as f64))
            .collect();
        synthesize_odd(&time_derivative(x, omega), &mut grid.flow, &roots);
        for (i, rate) in grid.flow.iter().enumerate() {
            let stamp;
            let c = if constant {
                &e.jacobians[0].1
            } else if retain {
                &check.jacobians[i].1
            } else {
                stamp = system.workers[0].transient_jacobians(0., &grid.states[i])?;
                &stamp.1
            };
            grid.states[i].clear();
            grid.states[i].extend(c.product_rows(rate));
        }
        drop(check.jacobians);
        let scratch = std::cell::RefCell::new(grid.flow.into_iter().next().unwrap());
        let last = x
            .iter()
            .rposition(|v| v.iter().any(|&z| z != Z::default()))
            .unwrap();
        // Use the same conserved KCL rows on every stability grid.
        // Leave the physical PPV and conversion Jacobians unchanged.
        let plan = stability::FloatingPlan::build(self, &e.jacobians);
        let samples = plan.project(&e.jacobians)?;
        let mesh = stability::check_autonomous(
            &samples,
            &self.capacitor_shunts(),
            orbit.frequency_hz,
            refine_margin,
            |theta| {
                let mut state = scratch.borrow_mut();
                for (s, z) in state.iter_mut().zip(&x[0]) {
                    *s = z.re;
                }
                for (h, band) in x.iter().enumerate().skip(1) {
                    // A zero term could change -0 to +0 at a device input.
                    if h > last && !state.iter().any(|v| v.to_bits() == (-0_f64).to_bits()) {
                        break;
                    }
                    let rotation = phase(h as f64 * theta);
                    for (value, z) in state.iter_mut().zip(band) {
                        *value += 2. * (rotation * *z).re;
                    }
                }
                let mut j = system.workers[0].transient_jacobians(0., &state)?;
                plan.apply_one(&mut j)?;
                Ok(j)
            },
        )?;
        // Preserve the established rounding of small high-Q reference
        // problems. Unresolved pairs also need the assembled pencil.
        let deflate = matches!(mesh, stability::AutonomousMesh::UnresolvedPair);
        const MAX_ASSEMBLED_ORDER: usize = 2048;
        if deflate && order > MAX_ASSEMBLED_ORDER {
            return Err(error(
                "autonomous transverse Floquet deflation exceeds order limit",
            ));
        }
        // Only MOS cutoff requires the split quadrature. A smooth
        // oscillator uses the same uniform adjoint mesh at every order.
        let conversion = if k > MAX_HARMONICS && !self.core.mos1_group.is_empty() {
            let plan = pac::PreparedConversion::refined(&system.workers[0], orbit)?;
            plan.resample(&mut e.jacobians);
            Some(Arc::new(plan))
        } else {
            None
        };
        let assemble = |jacs: &[Jacobian]| bordered_transpose(jacs, &b[..=k], border, omega);
        let solve_assembled = |matrix: &Matrix| -> Result<_> {
            let mut rhs = vec![0.; matrix.dim()];
            *rhs.last_mut().unwrap() = 1.;
            let (mut w, _) = crate::linear::solve(matrix, &rhs, &Backend::Sparse).map_err(|e| {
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
            Ok((v1, mu))
        };
        let assembled = (order <= 128 || deflate).then(|| assemble(&e.jacobians));
        let (v1, mu) = if let Some(matrix) = &assembled {
            solve_assembled(matrix)?
        } else {
            match iterative_adjoint(&system, std::mem::take(&mut e.jacobians), &b[..=k], border) {
                Err(err) if order <= MAX_ASSEMBLED_ORDER && gmres_exhausted(&err) => {
                    // A narrow resonance can also stall the adjoint. The
                    // iterative solve subtracted the mean stamps in place.
                    // Recover the original pencil only on this bounded retry.
                    let mut samples = system.phase_samples(
                        x,
                        0.,
                        SampleMode::Newton,
                        n,
                        &mut PhaseGrid::default(),
                    )?;
                    if let Some(plan) = &conversion {
                        plan.resample(&mut samples.jacobians);
                    }
                    solve_assembled(&assemble(&samples.jacobians))?
                }
                result => result?,
            }
        };
        if !mu.is_finite() || mu.abs() > 1e-9 {
            return Err(error(format!(
                "unresolved autonomous HB phase multiplier {mu:e}"
            )));
        }
        synthesize_odd(&v1, &mut grid.charge, &roots);
        let mut normalization_error = 0_f64;
        for (rate, weight) in grid.states.iter().zip(&grid.charge) {
            let norm: f64 = rate.iter().zip(weight).map(|(q, w)| q * w).sum();
            normalization_error = normalization_error.max(check_normalization(norm)?);
        }
        let (transverse_radius, transverse_margin) = match mesh {
            stability::AutonomousMesh::Resolved(r) => (r, 1. - r),
            stability::AutonomousMesh::UnresolvedPair => {
                let j = assembled.as_ref().unwrap();
                let c = harmonic_transpose(&e.jacobians, k, 0., true);
                deflated::certify(j, &c, dim, border.0, orbit.frequency_hz)
                    .map_err(|e| error(format!("autonomous transverse Floquet deflation: {e}")))?
            }
        };
        if !(transverse_margin > 0. && transverse_margin <= 1. && transverse_radius.is_finite()) {
            return Err(error("unresolved autonomous transverse Floquet margin"));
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
        let mut adjoint = HbAdjoint {
            conversion,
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

    /// Long-term white timing diffusion. Use [Self::hb_phase_response] for
    /// the bias correction to the SSB Lorentzian at nonzero offsets.
    /// A flicker process must be disabled at every bias. Zero power at just
    /// the sampled biases is insufficient.
    /// Use [Self::hb_auto_pnoise_at] for the linearized spectrum including flicker.
    pub fn hb_auto_pnoise(&self, orbit: &HarmonicBalance) -> Result<PhaseDiffusion> {
        self.require_white_declarations("autonomous HB PNoise", false)?;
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
            let mut local = Vec::new();
            for (i, (x, w)) in states.iter().zip(weights).enumerate() {
                for device in &self.core.devices {
                    local.clear();
                    local.extend(device.0.nodes().iter().map(|&n| crate::voltage(x, n)));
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
    fn loose_orbit_tolerance_cannot_relax_ppv_normalization() -> Result<()> {
        let c = crate::parse_netlist("R1 x 0 1\n.options reltol=1e-3")?;
        assert_eq!(c.hb_truncation_rtol(), 1e-4);
        assert_eq!(check_normalization(1.)?, 0.);
        assert!(check_normalization(1.0005).is_err());
        Ok(())
    }

    #[test]
    fn coprime_synthesis_matches_full_dft_words() {
        for k in [1, 4, 8, 16, 31] {
            let n = 4 * pac::conversion_grid(k) + 1;
            let roots: Vec<_> = (0..n).map(|i| phase(TAU * i as f64 / n as f64)).collect();
            let x: Spectrum = (0..=k)
                .map(|h| {
                    vec![
                        phase(h as f64 * 0.73),
                        Z::new(-0., 0.),
                        Z::new(f64::from_bits(h as u64), -0.),
                    ]
                })
                .collect();
            let mut actual = vec![vec![1.; 3]; n];
            synthesize_odd(&x, &mut actual, &roots);
            for (a, b) in actual
                .iter()
                .flatten()
                .zip(synthesize(&x, n).iter().flatten())
            {
                assert_eq!(a.to_bits(), b.to_bits());
            }
        }
    }

    #[test]
    fn limits_coupled_order_including_border() {
        assert_eq!(bordered_order(31, 32).unwrap(), 2017);
        assert_eq!(bordered_order(31, 33).unwrap(), 2080);
        assert!(bordered_order(1, usize::MAX).is_err());
        assert!(bordered_order(usize::MAX, 1).is_err());
    }
}
