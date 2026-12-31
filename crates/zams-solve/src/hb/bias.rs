//! Baseband charge dynamics of the periodic timing adjoint.
use super::*;
use crate::floquet::{AutonomousOrbit, PhaseResponse};
use crate::linear::LinearLu;

use super::super::pnoise::signed;

fn adjoint_bins(x: &[f64], dim: usize) -> Vec<Z> {
    let mut h = unpack(&x[..x.len() - 1], dim);
    for z in h[1..].iter_mut().flatten() {
        *z = *z * 0.5;
    }
    signed(&h)
}

impl Circuit {
    /// Prepare the offset-dependent timing response of a verified HB orbit.
    /// A zero mean timing weight on all storage rows needs no correction.
    pub fn hb_phase_response<'a>(
        &'a self,
        orbit: &HarmonicBalance,
    ) -> Result<Option<PhaseResponse<'a>>> {
        let ppv = self.cached_adjoint(orbit)?;
        let n = orbit.pnoise_sample_count();
        let k = orbit.harmonics.len() - 1;
        let omega = TAU * orbit.frequency_hz;
        let system = self.autonomous_system(self.autonomous_bias()?, omega, k, n)?;
        let mut grid = PhaseGrid::default();
        let samples =
            system.phase_samples(&orbit.harmonics, 0., SampleMode::Newton, n, &mut grid)?;
        let mut b = vec![vec![Z::default(); self.core.init.len()]; k + 1];
        let e =
            system.balance_samples(&orbit.harmonics, 0., k, Some(&mut b), samples, &mut grid)?;
        self.bias_response(
            orbit,
            &e.jacobians,
            &b,
            Some(&ppv.harmonics),
            ppv.transverse_radius,
        )
    }

    /// Linearize the mean charges on the verified uniform shooting mesh.
    /// Both the orbit and its frequency column come from the actual samples.
    pub fn shooting_phase_response<'a>(
        &'a self,
        orbit: &AutonomousOrbit,
    ) -> Result<Option<PhaseResponse<'a>>> {
        self.reject_bjt_ptf("shooting phase noise")?;
        let radius = orbit.transverse_radius()?;
        // The slowest transverse decay is -ln(rho) * f0 / (2 pi).
        // If it lies above the entire period-noise band [0, f0/2],
        // keep the full shooting adjoint. A short Fourier expansion can
        // lose fast edges and distort even the zero-offset sensitivity.
        if -radius.ln() >= std::f64::consts::PI {
            return Ok(None);
        }
        let n = orbit.samples().count().saturating_sub(1);
        let k = MAX_HARMONICS.min(n.saturating_sub(1) / 4);
        if k == 0 {
            return Err(error("invalid autonomous noise mesh"));
        }
        bordered_order(k, self.core.init.len())?;
        let mut states = Vec::with_capacity(n);
        let mut jac = Vec::with_capacity(n);
        let mut charge = Vec::with_capacity(n);
        for (t, x) in orbit.samples().take(n) {
            if x.len() != self.core.init.len() {
                return Err(error("invalid autonomous noise mesh"));
            }
            states.push(x.to_vec());
            jac.push(self.transient_jacobians(t, x)?);
            charge.push(self.charges_at(t, x)?);
        }
        let hb = HarmonicBalance {
            frequency_hz: orbit.period.recip(),
            harmonics: pnoise_adjoint::spectrum(&states, k),
            fft_size: n,
        };
        let b = time_derivative(&pnoise_adjoint::spectrum(&charge, k), TAU * hb.frequency_hz);
        self.bias_response(&hb, &jac, &b, None, radius)
    }

    // Let A be the phase-bordered periodic Jacobian, E insert a DC current
    // and D extract the mean incremental charge. The slow derivative adds
    // s E D to A. Factor A^T once for the PPV w and the rows W = D A^-1.
    // Only I+s W E changes with offset. Keeping all columns of W includes
    // conversion into the bias network from every signed input sideband.
    fn bias_response<'a>(
        &'a self,
        hb: &HarmonicBalance,
        jac: &[Jacobian],
        b: &Spectrum,
        ppv: Option<&Spectrum>,
        radius: f64,
    ) -> Result<Option<PhaseResponse<'a>>> {
        let dim = self.core.init.len();
        let k = hb.harmonics.len() - 1;
        let rows: Vec<_> = (0..dim)
            .filter(|&i| {
                jac.iter()
                    .any(|(_, c)| c.row(i).iter().any(|&(_, v)| v != 0.))
            })
            .collect();
        // Ignore numerical DC leakage of an antisymmetric timing vector.
        // Compare harmonics of the same equation to preserve its units.
        let active = |w: &[Z]| {
            rows.iter().any(|&i| {
                let peak = w.chunks_exact(dim).map(|h| h[i].abs()).fold(0., f64::max);
                w[k * dim + i].abs() > 1e-8 * peak
            })
        };
        let known = ppv.map(|p| signed(p));
        if known.as_ref().is_some_and(|w| !active(w)) {
            return Ok(None);
        }
        let matrix =
            bordered_transpose(jac, b, phase_border(&hb.harmonics)?, TAU * hb.frequency_hz);
        let mut lu = LinearLu::factor(&matrix, &Backend::Sparse, 1)?;
        let mut rhs = vec![0.; matrix.dim()];
        let timing = if let Some(w) = known {
            w
        } else {
            *rhs.last_mut().unwrap() = 1.;
            let w = adjoint_bins(&lu.solve(&rhs)?, dim);
            if !active(&w) {
                return Ok(None);
            }
            w
        };
        let ct = harmonic_columns(jac, k, 0., true, 0);
        let mut charge = Vec::with_capacity(rows.len());
        for &row in &rows {
            for (i, r) in rhs.iter_mut().enumerate() {
                *r = ct.get(i, row);
            }
            charge.push(adjoint_bins(&lu.solve(&rhs)?, dim));
        }
        let center = rows.into_iter().map(|i| k * dim + i).collect();
        let decay_hz = -radius.ln() * hb.frequency_hz / TAU;
        Ok(Some(PhaseResponse {
            circuit: self,
            orbit: hb.clone(),
            decay_hz,
            timing,
            charge,
            center,
        }))
    }
}

impl PhaseResponse<'_> {
    pub(in crate::circuit::hb) fn weights(&self, hz: f64) -> Result<Vec<Z>> {
        let omega = TAU * hz;
        let n = self.center.len();
        let mut a = Matrix::new(2 * n);
        let mut rhs = vec![0.; 2 * n];
        for (i, &row) in self.center.iter().enumerate() {
            a.add(i, i, 1.);
            a.add(i + n, i + n, 1.);
            rhs[i] = self.timing[row].re;
            for (j, w) in self.charge.iter().enumerate() {
                let v = omega * w[row].re;
                a.add(i, j + n, v);
                a.add(i + n, j, -v);
            }
        }
        let (u, _) = crate::linear::solve(&a, &rhs, &Backend::Auto)?;
        let mut result = self.timing.clone();
        // Hermitian weights, hence conj(s) = -j omega.
        for (i, w) in self.charge.iter().enumerate() {
            let scale = Z::new(-omega * u[i + n], omega * u[i]);
            for (dst, &v) in result.iter_mut().zip(w) {
                *dst += scale * v;
            }
        }
        // Avoid subtracting nearly equal terms far above a bias pole.
        for (i, &row) in self.center.iter().enumerate() {
            result[row] = Z::new(u[i], u[i + n]);
        }
        Ok(result)
    }
}
