use super::{
    Circuit, HbInputDiagnostic as Diagnostic, QpHarmonicBalance, QpLattice, QpOptions, Torus, Z,
};
use crate::{Node, Result, GROUND};
use std::sync::{Arc, Weak};

/// Immutable solution of the original lattice, checked against independent
/// order and sampling refinements. Only an IM3 certification carries products.
#[derive(Debug)]
pub struct CertifiedQp {
    core: Weak<crate::circuit::Core>,
    channels: Weak<[crate::passive::Channel]>,
    orbit: QpHarmonicBalance,
    im3: Option<[f64; 2]>,
}

impl CertifiedQp {
    pub fn orbit(&self) -> &QpHarmonicBalance {
        &self.orbit
    }

    /// Differential Fourier magnitudes at (2,-1) and (-1,2), in axis order.
    pub fn im3(&self) -> Result<[f64; 2]> {
        self.im3
            .ok_or_else(|| Diagnostic::UnresolvedIm3.error("no resolved IM3 certificate"))
    }

    /// Check a caller's copy, including signs of zero and the defect report.
    pub fn validate(&self, circuit: &Circuit, orbit: &QpHarmonicBalance) -> Result<()> {
        let saved = &self.orbit;
        if !self.core.ptr_eq(&Arc::downgrade(&circuit.core))
            || !self.channels.ptr_eq(&Arc::downgrade(&circuit.channels))
            || saved.frequencies_hz.map(f64::to_bits) != orbit.frequencies_hz.map(f64::to_bits)
            || saved.fft_size != orbit.fft_size
            || saved.indices != orbit.indices
            || saved.truncation_defect.to_bits() != orbit.truncation_defect.to_bits()
            || saved.harmonics.len() != orbit.harmonics.len()
            || !saved.harmonics.iter().zip(&orbit.harmonics).all(|(a, b)| {
                a.len() == b.len()
                    && a.iter().zip(b).all(|(u, v)| {
                        u.re.to_bits() == v.re.to_bits() && u.im.to_bits() == v.im.to_bits()
                    })
            })
        {
            return Err(Diagnostic::InvalidCertificate
                .error("QP certificate does not match circuit and orbit bits"));
        }
        Ok(())
    }
}

fn products(orbit: &QpHarmonicBalance, (p, n): (Node, Node)) -> Result<[f64; 2]> {
    let amplitude = |(a, b)| {
        let at = |node| {
            if node == GROUND {
                Some(Z::default())
            } else {
                orbit.coefficient(a, b, node)
            }
        };
        Some((at(p)? - at(n)?).abs())
    };
    let [a, b, x, y] = [(1, 0), (0, 1), (2, -1), (-1, 2)].map(|k| amplitude(k).unwrap_or_default());
    let floor = a.max(b) * 1e-12;
    if [a, b, x, y].iter().any(|v| !v.is_finite() || *v <= floor) {
        return Err(Diagnostic::UnresolvedIm3
            .error("no resolved QPHB fundamental and IM3 pair on both sides"));
    }
    Ok([x, y])
}

/// Remove the leading finite-drive error in a dBm intercept. The independent
/// variable is available input power in mW, so the ratio is 10^(ΔdBm/10).
pub fn qp_zero_drive_iip3(pins_dbm: [f64; 2], intercepts_dbm: [f64; 2]) -> Result<f64> {
    let [p, q] = pins_dbm;
    let [a, b] = intercepts_dbm;
    let delta = ((q - p) * std::f64::consts::LN_10 / 10.).exp_m1();
    let value = a + (a - b) / delta;
    if !value.is_finite() || !p.is_finite() || !q.is_finite() || q <= p {
        return Err(Diagnostic::UnresolvedIm3.error("expected two increasing resolved IM3 powers"));
    }
    Ok(value)
}

impl Circuit {
    /// Certify an orbit for conversion noise, including the zero-second-tone
    /// limit where there can be no IM3 claim.
    pub fn certify_qp(&self, f1: f64, f2: f64, lattice: QpLattice) -> Result<CertifiedQp> {
        self.refine_qp([f1, f2], lattice, None)
    }

    /// Require both IM3 products to be resolved and stable to 0.1 dB.
    pub fn certify_qp_im3(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
        probe: impl Into<(Node, Node)>,
    ) -> Result<CertifiedQp> {
        self.refine_qp([f1, f2], lattice, Some(probe.into()))
    }

    fn refine_qp(
        &self,
        hz: [f64; 2],
        lattice: QpLattice,
        probe: Option<(Node, Node)>,
    ) -> Result<CertifiedQp> {
        let [f1, f2] = hz;
        if let Some(control) = self.hb_transient_control {
            return Err(crate::error(format!("QP HB does not support {control}")));
        }
        let options = QpOptions {
            max_samples: super::limits::MAX_SAMPLES,
            ..Default::default()
        };
        let size = lattice.grid_size(options.max_samples)?;
        let higher = match lattice {
            QpLattice::Diamond { order } => QpLattice::Diamond { order: order + 2 },
            QpLattice::Box { k1_max, k2_max } => QpLattice::Box {
                k1_max: k1_max + 2,
                k2_max: k2_max + 2,
            },
        };
        let expanded = higher.grid_size(options.max_samples)?;
        let twice = size.map(|n| 2 * n);
        // Preflight even the high-order Touchstone bins and collision
        // checks before DC. Do not let a change in K mask aliasing at N.
        let mut plans = Vec::new();
        for (shape, dims) in [
            (lattice, size),
            (higher, expanded),
            (lattice, twice),
            (higher, twice),
        ] {
            if plans.len() == 3 && expanded == twice {
                break;
            }
            let (_, workers) = options.check_size(self, shape, dims, true)?;
            let mut grid = Torus::from_size(f1, f2, shape, dims)?;
            self.check_qp_band(&grid, hz)?;
            grid.refined = true;
            plans.push((shape, grid, workers));
        }
        let mut solves = plans
            .into_iter()
            .map(|(shape, grid, workers)| self.solve_on_grid(hz, shape, grid, workers));
        let orbit = solves.next().unwrap()?;
        // Only the original lattice supplies the reported products. The
        // other solves measure truncation error. Noise has its own strict gate.
        if probe.is_some() {
            super::super::stability::driven_qp(self, &orbit)?;
        }
        let im3 = probe.map(|p| products(&orbit, p)).transpose()?;
        for other in solves {
            let other = other?;
            if let (Some(probe), Some(base)) = (probe, im3) {
                for (i, (a, b)) in base.into_iter().zip(products(&other, probe)?).enumerate() {
                    let drift = 20. * (a.log10() - b.log10()).abs();
                    if drift > 0.1 {
                        return Err(Diagnostic::Im3Drift.error(format!(
                            "QP IM3 side {} drift {drift} dB exceeds 0.1 dB",
                            i + 1
                        )));
                    }
                }
            } else {
                // Check the retained spectrum row by row. Bias is excluded
                // from the AC scale to protect small driven signals.
                for j in 0..orbit.harmonics[0].len() {
                    let scale = orbit.harmonics[1..]
                        .iter()
                        .map(|h| h[j].abs())
                        .fold(0., f64::max);
                    let bias = orbit.harmonics[0][j].abs();
                    for (&(a, b), block) in orbit.indices.iter().zip(&orbit.harmonics) {
                        let error = (block[j] - other.coefficient(a, b, Node(j)).unwrap()).abs();
                        if error > 1e-6 * scale + 128. * f64::EPSILON * bias {
                            return Err(Diagnostic::InvalidCertificate
                                .error(format!("QP orbit unresolved at ({a},{b}) row {j}")));
                        }
                    }
                }
            }
        }
        Ok(CertifiedQp {
            core: Arc::downgrade(&self.core),
            channels: Arc::downgrade(&self.channels),
            orbit,
            im3,
        })
    }
}
