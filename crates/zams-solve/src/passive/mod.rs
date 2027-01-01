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
//! For stiff current-driven ports, shift the midpoint weight slightly
//! toward the new endpoint and restart with backward Euler after a
//! source corner to avoid ringing from an imposed current slope change.
//! In noise and RF port sweeps the model emits correlated power waves with
//! one-sided covariance `k_B T (I - S S^H)` at the circuit temperature.
//! Simulator snapshots share delay cells. Each branch prunes its history at
//! the longest reference-plane delay behind its accepted time.
mod fit;
mod lumped;
pub mod sampled_clique_schur;
pub mod step;
pub mod touchstone64;
pub const MAX_PORTS: usize = 64;
mod linalg;
mod modal_bound;
pub(crate) use linalg::{eigen, eigen_block, eigen_blocks};
mod noise;
#[cfg(test)]
mod nonlinear_load;
mod passivity;
pub use passivity::clip_scattering;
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
pub use transient::WaveState;
pub(crate) use transient::{arrival_roundoff, Channel};

use crate::detmath;
use crate::{error, Complex64 as C, Result};
use std::f64::consts::TAU;

/// Largest singular value of one row-major power-wave scattering sample.
/// Check the measured sample before fitting, which can scale away excess gain.
pub fn scattering_sigma_max(ports: usize, sample: &[C]) -> Result<f64> {
    if !(1..=MAX_PORTS).contains(&ports) || sample.len() != ports * ports {
        return Err(error(
            "expected a square scattering matrix for 1..=64 ports",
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
    sample_band: Option<(f64, f64)>,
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
        let mut model = Self::validated(delays, direct, modes, through)?;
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

    /// Candidate unit-gain contacts of a raw stable realization, in rad/s.
    /// The QR iteration limit is per deflation. This diagnostic does not
    /// replace the interval certificate used by from_modes.
    pub fn unit_gain_crossings(
        ports: usize,
        direct: Vec<f64>,
        modes: Vec<Mode>,
        iterations: usize,
    ) -> Result<Vec<f64>> {
        if !(1..=MAX_PORTS).contains(&ports) {
            return Err(error("invalid port count"));
        }
        let model = Self::validated(vec![0.; ports], direct, modes, None)?;
        let unit = model.modes.iter().map(|m| m.pole.abs()).fold(0., f64::max);
        model
            .crossings_with_budget(unit, iterations)
            .map(|roots| roots.into_iter().map(|u| unit * u / (1. - u)).collect())
    }

    fn validated(
        delays: Vec<f64>,
        direct: Vec<f64>,
        modes: Vec<Mode>,
        through: Option<Through>,
    ) -> Result<Self> {
        let n = delays.len();
        if !(1..=MAX_PORTS).contains(&n)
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
        Ok(Self {
            delays,
            direct,
            modes,
            scale: 1.,
            delay_tap: None,
            through,
            rlgc: None,
            sample_band: None,
        })
    }
    /// Common-pole vector fit. Supply calibrated reference-plane flight times,
    /// or estimate them from high-frequency unwrapped phase increments.
    /// At order zero, automatic fitting can also identify a lossless line
    /// with prompt reflections and repeated flights at a mismatched reference.
    /// Automatic fitting also tries zero delays for unresolved reflections
    /// and keeps the smaller peak sample error after passivity enforcement.
    /// Extraction assumes the tail resolves the asymptotic group delay and
    /// adjacent phase increments are less than pi. A through-only pair
    /// identifies a total delay, split equally between its reference planes.
    /// Supply 1..=64 ports and contiguous matrices in strictly increasing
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
        let mut model = fit::fit(ports, hz, samples, poles, delays, None, None)?;
        model.sample_band = Some((hz[0], hz[hz.len() - 1]));
        Ok(model)
    }

    /// Record the measured upper frequency for a static Touchstone model.
    pub fn with_measured_band(mut self, hz: f64) -> Result<Self> {
        if !hz.is_finite() || hz < 0. {
            return Err(error("invalid Touchstone band"));
        }
        let (min, max) = self.sample_band.unwrap_or((0., hz));
        if hz < min {
            return Err(error("Touchstone upper limit below first sample"));
        }
        self.sample_band = Some((min, max.min(hz)));
        Ok(self)
    }

    /// Like [Self::fit], with a relative mean squared error function for
    /// comparing sparse fits after passivity enforcement. The score may
    /// include held-out samples, which never enter the pole or residue solve.
    pub fn fit_with_validation(
        ports: usize,
        hz: &[f64],
        samples: &[C],
        poles: usize,
        delays: Option<&[f64]>,
        score: impl Fn(&Self) -> f64,
    ) -> Result<Self> {
        let mut model = fit::fit(ports, hz, samples, poles, delays, None, Some(&score))?;
        model.sample_band = Some((hz[0], hz[hz.len() - 1]));
        Ok(model)
    }

    /// Mark a static model measured at a single frequency.
    pub fn with_sample_band(mut self, hz: f64) -> Result<Self> {
        if !hz.is_finite() || hz < 0. || self.rlgc.is_some() || self.sample_band.is_some() {
            return Err(error("invalid measured bandwidth"));
        }
        self.sample_band = Some((hz, hz));
        Ok(self)
    }
    /// Reference-plane delays. For distributed lines these split the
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
    /// Ratio of the target gain to the largest offending gain (one if unchanged).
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
            let (sin, cos) = detmath::sin_cos(-omega * line.td);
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
            let (sin, cos) = detmath::sin_cos(phase);
            *v = *v * C::new(cos, sin);
        }
        h
    }
}

// Subtracted Kramers-Kronig: Im H(w) = 2w/pi integral
// (Re H(f)-Re H(w))/(f²-w²) df. Remove the principal-value singularity
// before quadrature. Bound both missing tails by integrating the kernel
// analytically with |Re H| <= max(1, observed gain).
pub fn check_sample_causality(hz: &[f64], raw: &[C], n: usize) -> Result<()> {
    if !(1..=MAX_PORTS).contains(&n)
        || hz.len().checked_mul(n * n) != Some(raw.len())
        || hz.iter().any(|f| !f.is_finite() || *f < 0.)
        || hz.windows(2).any(|p| p[0] >= p[1])
        || raw.iter().any(|z| !z.is_finite())
    {
        return Err(error("invalid raw scattering grid"));
    }
    let count = hz.len();
    if count < 6 {
        return Ok(());
    }
    // An isolated DC anchor fixes the static gain but cannot resolve
    // the integral up to the measured band. With more than a 2:1 step
    // ratio, coarsening the first two panels barely changes the wide
    // trapezoid. Bound that interval as a missing low-frequency tail.
    let first = usize::from(hz[0] == 0. && hz[1] > 2. * (hz[2] - hz[1]));
    let end = hz[count - 1];
    let x: Vec<_> = hz.iter().map(|f| f / end).collect();
    let bound = raw[first * n * n..]
        .iter()
        .map(|z| z.abs())
        .fold(1., f64::max);
    // Keep every panel, even far from the singularity. A fixed stride
    // can sample the same phase of a causal delay on every panel.
    let last = count - 1;
    for k in 0..n * n {
        let at = |i: usize| raw[i * n * n + k];
        for i in 2..count - 2 {
            let w = x[i];
            let z = at(i);
            let slope = |d: usize| {
                // At row two the wider secant must also stay in-band.
                let left = (i - d).max(first);
                (at(i + d).re - at(left).re) / (x[i + d] - x[left])
            };
            let val = |j: usize| {
                if i == j {
                    slope(1)
                } else {
                    (at(j).re - z.re) / (x[j] - w) * (2. * w / (x[j] + w))
                }
            };
            // Compare each pair of trapezoids with its coarse panel before
            // summing. Opposite errors on the flanks of a narrow resonance
            // can cancel almost exactly in a whole-band comparison.
            let mut fine = 0.;
            let mut uncertainty = 0.;
            let mut left = (x[first], val(first));
            let mut mid = left;
            let mut previous = 0.;
            for (j, &frequency) in x.iter().enumerate().skip(first + 1) {
                let right = (frequency, val(j));
                let area = (right.0 - mid.0) * (mid.1 + right.1) * 0.5;
                fine += area;
                // An odd final interval shares the preceding interval for
                // the error estimate only. Count each area exactly once.
                if (j - first) % 2 == 0 || j == last {
                    let coarse = (right.0 - left.0) * (left.1 + right.1) * 0.5;
                    uncertainty += (previous + area - coarse).abs();
                }
                previous = area;
                left = mid;
                mid = right;
            }
            // The removable singularity uses a numerical derivative. Account
            // separately for its own grid error with its trapezoidal weight.
            uncertainty += (slope(1) - slope(2)).abs() * (x[i + 1] - x[i - 1]) * 0.5;
            let low = 2. * detmath::atanh(x[first] / w);
            let high = 2. * detmath::atanh(w);
            let residual = std::f64::consts::PI * z.im - fine + z.re * (high - low);
            let allowance = bound * (low + high) + 2. * uncertainty + 0.01;
            if residual.abs() > allowance {
                return Err(error(format!(
                    r#"nport_noncausal: {{"code":"nport_noncausal","frequency_hz":{},"output_port":{},"input_port":{}}}"#,
                    hz[i],
                    k / n + 1,
                    k % n + 1
                )));
            }
        }
    }
    Ok(())
}

#[test]
fn isolated_dc_accepts_a_delay_with_a_32_sample_period() {
    let hz: Vec<_> = std::iter::once(0.)
        .chain((9..=8200).map(|mhz| f64::from(mhz) * 1e6))
        .collect();
    for step in [1, 2] {
        let grid: Vec<_> = hz.iter().step_by(step).copied().collect();
        let raw: Vec<_> = grid
            .iter()
            .map(|&f| {
                let (sin, cos) = detmath::sin_cos(-TAU * f * 31.25e-9);
                C::new(cos, sin) * 0.8
            })
            .collect();
        check_sample_causality(&grid, &raw, 1).unwrap();
    }
}

#[test]
fn isolated_dc_preserves_interior_phase_checks() {
    for (count, index, phase) in [
        (501, 38, 0.0045),
        (501, 39, 0.0045),
        (4097, 301, 0.0045),
        (6, 2, -0.65),
        (6, 3, 0.65),
    ] {
        let mut hz: Vec<_> = (0..count).map(|i| (i as f64).powi(3) + 20.).collect();
        hz[0] = 0.;
        let mut raw = vec![C::new(0.5, 0.); count];
        check_sample_causality(&hz, &raw, 1).unwrap();
        raw[index].im = phase;
        let err = check_sample_causality(&hz, &raw, 1).unwrap_err();
        assert!(
            err.to_string()
                .contains(&format!(r#""frequency_hz":{},"#, hz[index])),
            "{err}"
        );
    }
}

#[test]
fn isolated_dc_allows_a_one_pole_response_with_a_wide_last_interval() {
    let hz = [0., 3., 4., 5., 6., 8., 200.];
    let raw = hz.map(|f| C::new(1., 0.) / C::new(1., f / 3.));
    check_sample_causality(&hz, &raw, 1).unwrap();
}
