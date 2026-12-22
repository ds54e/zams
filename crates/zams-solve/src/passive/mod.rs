//! [`RcStamp`] assembles extracted RC networks and power grids for sparse solves.
//!
//! Power-wave scattering macromodels with explicit reference-plane delays.
//! Matrices are row-major (outgoing port, incident port). Frequencies are Hz,
//! delays seconds, and continuous-time poles radians/second.
//!
//! [`PassiveModel::fit`] removes a diagonal delay on each side of the
//! scattering matrix before relocating common poles and fitting residues.
//! The lossless delay factors preserve singular values. Enforcement bounds
//! the largest singular value over the full band and retains passive DC
//! scattering, using a stable low-pass correction when necessary.
//!
//! [`WaveState::advance`] integrates with the actual interval length. At fixed
//! port count each midpoint update is linear in the pole count. Delayed input
//! edges subdivide the interval; the output is its mean power wave.
//! [`crate::CircuitBuilder::passive_nport`] connects the model to MNA.
//! For undelayed resonant nports, MNA uses trapezoidal endpoint waves
//! with a common bilinear map, prewarped for a lone conjugate pole pair.
//! In noise and RF port sweeps the model emits correlated power waves with
//! one-sided covariance `k_B T (I - S S^H)` at the circuit temperature.
//! Simulator snapshots share delay cells. Each branch prunes its history at
//! the longest reference-plane delay behind its accepted time.
mod fit;
mod linalg;
mod modal_bound;
pub(crate) use linalg::{eigen, eigen_block, eigen_blocks};
mod noise;
mod passivity;
pub(crate) use passivity::sigma;

/// Upper bound on the largest singular value of a square power-wave sample.
pub fn scattering_gain(sample: &[crate::Complex64], ports: usize) -> Option<f64> {
    (ports > 0 && ports.checked_mul(ports) == Some(sample.len())).then(|| sigma(sample, ports))
}
mod rc;
pub use rc::RcStamp;
mod rlgc;
mod segmented;
pub(crate) use rlgc::LegacyLines;
pub use rlgc::{DjordjevicSarkar, ModalLine, RlgcLine, RlgcModel};
mod transient;
pub(crate) use transient::Channel;
pub use transient::WaveState;

use crate::{error, Complex64 as C, Result};
use std::f64::consts::TAU;

/// Largest singular value of one row-major power-wave scattering sample.
/// Check the measured sample before fitting, which can scale away excess gain.
pub fn scattering_sigma_max(ports: usize, sample: &[C]) -> Result<f64> {
    if !(1..=16).contains(&ports) || sample.len() != ports * ports {
        return Err(error(
            "expected a square scattering matrix for 1..=16 ports",
        ));
    }
    let gain = sigma(sample, ports);
    if !gain.is_finite() {
        return Err(error("unrepresentable scattering gain"));
    }
    Ok(gain)
}

/// Handle returned when a channel is connected to a circuit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChannelId(pub(crate) usize);

/// A non-real pole represents itself and its conjugate. The residue here is
/// the physical residue divided by -Re(p), keeping the state well scaled.
#[derive(Clone, Debug)]
pub struct Mode {
    pub pole: C,
    pub residue: Vec<C>,
}

#[derive(Clone, Debug)]
pub struct PassiveModel {
    delays: Vec<f64>,
    direct: Vec<f64>,
    modes: Vec<Mode>,
    scale: f64,
    // A matched, reciprocal static core transports each launch in one flight.
    delay_tap: Option<segmented::WaveTap>,
    // Dispersive lines have a local reflection and a delayed transmission.
    through: Option<Through>,
    // Physical frequency response for channels synthesized from a distributed line.
    rlgc: Option<Box<rlgc::Distributed>>,
}

#[derive(Clone, Copy, Debug)]
struct Through {
    td: f64,
    // Reflection at the lossless junction from the requested to native Z.
    mismatch: f64,
    dc: f64,
}

impl PassiveModel {
    /// Validate a real, stable pole-residue realization and enforce bounded
    /// realness over the full imaginary axis, including DC and feedthrough.
    pub fn from_modes(delays: Vec<f64>, direct: Vec<f64>, modes: Vec<Mode>) -> Result<Self> {
        Self::realize(delays, direct, modes, None, None)
    }

    fn realize(
        delays: Vec<f64>,
        direct: Vec<f64>,
        modes: Vec<Mode>,
        through: Option<Through>,
        fitted_dc: Option<&[f64]>,
    ) -> Result<Self> {
        let n = delays.len();
        if !(1..=16).contains(&n)
            || direct.len() != n * n
            || delays.iter().any(|t| !t.is_finite() || *t < 0.)
            || direct.iter().any(|v| !v.is_finite())
            || modes.iter().any(|m| {
                !m.pole.is_finite()
                    || m.pole.re >= 0.
                    || m.pole.im < 0.
                    || m.residue.len() != n * n
                    || m.residue
                        .iter()
                        .any(|r| !r.is_finite() || (m.pole.im == 0. && r.im != 0.))
            })
        {
            return Err(error(
                "invalid passive channel dimensions, delay, pole or residue",
            ));
        }
        let mut model = Self {
            delays,
            direct,
            modes,
            scale: 1.,
            delay_tap: None,
            through,
            rlgc: None,
        };
        if let Some(line) = through {
            model.enforce_delayed(line.td)?;
        } else {
            model.enforce(fitted_dc)?;
            // Collapse the two reference planes only when neither can
            // reflect. Use the enforced gain, including any passivity scaling.
            if let [0., forward, reverse, 0.] = model.direct[..] {
                let td = model.delays[0] + model.delays[1];
                if model.modes.is_empty() && forward == reverse && td.is_finite() && td > 0. {
                    model.delay_tap = Some((td, 0., forward));
                }
            }
        }
        Ok(model)
    }

    /// Common-pole vector fit. Supply calibrated reference-plane flight times,
    /// or estimate them from high-frequency unwrapped phase increments.
    /// Automatic fitting also tries zero delays for unresolved reflections
    /// and keeps the smaller peak sample error after passivity enforcement.
    /// Extraction assumes the tail resolves the asymptotic group delay and
    /// adjacent phase increments are less than pi. A through-only pair
    /// identifies a total delay, split equally between its reference planes.
    /// Supply 1..=16 ports and contiguous matrices in strictly increasing
    /// frequency order. Without a DC sample, the lowest positive frequencies
    /// must resolve the real-even and imaginary-odd response near zero.
    /// The residue fit and full-band passivity enforcement preserve the
    /// measured or extrapolated DC matrix when it is passive.
    pub fn fit(
        ports: usize,
        hz: &[f64],
        samples: &[C],
        poles: usize,
        delays: Option<&[f64]>,
    ) -> Result<Self> {
        fit::fit(ports, hz, samples, poles, delays, None)
    }

    /// Reference-plane delays. For dispersive RLGC lines these split the
    /// through flight time equally, while same-end reflections remain local.
    pub fn delays(&self) -> &[f64] {
        &self.delays
    }
    pub fn ports(&self) -> usize {
        self.delays.len()
    }
    pub fn pole_count(&self) -> usize {
        self.modes
            .iter()
            .map(|m| if m.pole.im == 0. { 1 } else { 2 })
            .sum()
    }
    /// Gain applied to the original core before any DC correction.
    pub fn passivity_scale(&self) -> f64 {
        self.scale
    }

    fn core(&self, omega: f64) -> Vec<C> {
        let mut h: Vec<_> = self.direct.iter().map(|&v| C::new(v, 0.)).collect();
        let s = C::new(0., omega);
        for m in &self.modes {
            let a = C::new(-m.pole.re, 0.) / (s - m.pole);
            let b = C::new(-m.pole.re, 0.) / (s - m.pole.conj());
            for (v, &r) in h.iter_mut().zip(&m.residue) {
                *v += r * a;
                if m.pole.im != 0. {
                    *v += r.conj() * b;
                }
            }
        }
        h
    }

    fn dc_scattering(&self) -> Vec<C> {
        self.realization_scattering(0.)
    }

    /// Scattering of this realization. Frequency-only lines return NaNs for
    /// unrepresentable inputs. Use `frequency_scattering` for checked evaluation.
    pub fn scattering(&self, hz: f64) -> Vec<C> {
        if self.frequency_only() {
            return self
                .frequency_scattering(hz)
                .unwrap_or_else(|_| vec![C::new(f64::NAN, f64::NAN); self.direct.len()]);
        }
        self.realization_scattering(hz)
    }

    fn realization_scattering(&self, hz: f64) -> Vec<C> {
        if let Some(line) = self.segmented() {
            return line.scattering(hz);
        }
        let omega = TAU * hz;
        let mut h = self.core(omega);
        if let Some(line) = self.through {
            let (sin, cos) = (-omega * line.td).sin_cos();
            let t = h[1] * C::new(cos, sin);
            if line.mismatch == 0. {
                return vec![h[0], t, t, h[0]];
            }
            // A lossless change of reference maps each even/odd eigenvalue
            // s to (rho + s)/(1 + rho s).
            let rho = line.mismatch;
            let change = |s: C| (C::new(rho, 0.) + s) / (C::new(1., 0.) + s * rho);
            let even = change(h[0] + t);
            let odd = change(h[0] - t);
            let (r, t) = ((even + odd) * 0.5, (even - odd) * 0.5);
            return vec![r, t, t, r];
        }
        for (k, v) in h.iter_mut().enumerate() {
            let phase = -omega * (self.delays[k / self.ports()] + self.delays[k % self.ports()]);
            let (sin, cos) = phase.sin_cos();
            *v = *v * C::new(cos, sin);
        }
        h
    }
}
