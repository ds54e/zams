//! Time-averaged, one-sided white noise about a single-tone forced HB orbit.
use super::{fft, pac::conversion_grid, synthesize, Circuit, HarmonicBalance, GROUND, Z};
use crate::floquet::NoiseSource;
use crate::{error, Node, Result};

/// Time-averaged PSD and its sideband truncation diagnostic.
#[derive(Clone, Copy, Debug)]
pub struct HbNoisePoint {
    /// Output PSD per Hz, including all input sidebands from -K through K.
    pub output_psd: f64,
    /// Same orbit, adjoint and sources, retaining only |h| <= floor(K/2)
    /// in the fold. Compare with output_psd to diagnose sideband truncation.
    /// Cyclostationary cross terms can make this value larger than the full PSD.
    pub half_band_psd: f64,
}

impl HarmonicBalance {
    /// Number of uniform samples in the PSD and attribution grid. The source
    /// callback sees these phases first, then a verification pass of M+1 phases.
    pub fn pnoise_sample_count(&self) -> usize {
        2 * conversion_grid(self.harmonics.len().saturating_sub(1))
    }
}

impl Circuit {
    /// Continuous, time-averaged PSD at `hz` for a stable forced HB orbit.
    /// The callback supplies independent one-sided white sources at each
    /// (time in seconds, instantaneous MNA bias) over one period from time zero.
    /// It may select a subset for attribution. Passive channel thermal noise is
    /// included automatically. Active flicker noise is unsupported.
    ///
    /// One adjoint solve supplies all signed input bands f_h = hz + h*f0.
    /// The time-domain correlation uses M = 2N >= 8K+2 samples, where N is
    /// the conversion Jacobian grid. The caller's density and row modulation
    /// must give consistent averages on this grid and a second grid of M+1 phases.
    pub fn hb_pnoise(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        probe: Node,
        mut sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<HbNoisePoint> {
        if !hz.is_finite() || hz < 0. || probe.0 >= self.core.init.len() {
            return Err(error("invalid HB PNoise frequency or probe"));
        }
        if !orbit.frequency_hz.recip().is_finite() {
            return Err(error("HB PNoise requires a finite orbit period"));
        }
        if self.has_diode_flicker() {
            return Err(error("HB PNoise does not support diode 1/f flicker noise"));
        }
        let system = self.hb_sideband_system(orbit, hz, false)?;
        let selector = self.output_selector((probe, GROUND))?;
        let lambda = system.readout_adjoint(&selector)?;
        let k = orbit.harmonics.len() - 1;
        let dim = selector.len();
        let m = orbit.pnoise_sample_count();
        let mut average = |m| -> Result<_> {
            let full = envelope(&lambda, dim, m, k);
            let half = envelope(&lambda, dim, m, k / 2);
            let mut power = [0.; 2];
            let mut roundoff = [0.; 2];

            // For a source with real injection vector b(t) and one-sided S(t),
            // Parseval gives mean(S(t) |b(t)^T Σ_h λ_h exp(+jhωt)|²).
            // Every row shares the same realization, including time-varying weights.
            for (i, bias) in synthesize(&orbit.harmonics, m).iter().enumerate() {
                let t = (i as f64 / m as f64) / orbit.frequency_hz;
                self.require_white_device_noise(bias, "HB PNoise")?;
                self.visit_native_white_noise(t, bias, "HB PNoise", |_| {})?;
                for source in sources(t, bias)? {
                    let amplitude = source.white_density(dim)?.sqrt();
                    let mut gain = [Z::default(); 2];
                    let mut magnitude = [0.; 2];
                    for (node, weight) in source.rows {
                        let row = self.residual_row(node);
                        if row != GROUND {
                            gain[0] += full[row.0][i] * weight;
                            gain[1] += half[row.0][i] * weight;
                            magnitude[0] += full[row.0][i].abs() * weight.abs();
                            magnitude[1] += half[row.0][i].abs() * weight.abs();
                        }
                    }
                    for j in 0..2 {
                        power[j] += (gain[j] * amplitude).norm2();
                        roundoff[j] += (32. * f64::EPSILON * magnitude[j] * amplitude).powi(2);
                    }
                }
            }
            for sum in power.iter_mut().chain(&mut roundoff) {
                *sum /= m as f64;
            }

            Ok((power, roundoff))
        };
        let (mut power, floor) = average(m)?;
        let (check, check_floor) = average(m + 1)?;
        for j in 0..2 {
            if !check[j].is_finite()
                || !floor[j].is_finite()
                || !check_floor[j].is_finite()
                || (power[j] - check[j]).abs()
                    > 1e-8 * power[j].max(check[j]) + floor[j] + check_floor[j]
            {
                return Err(error(format!(
                    "unresolved HB PNoise white-noise average on {m} and {} samples",
                    m + 1
                )));
            }
        }

        // Stationary sources correlate only h=h'. Each Bosma mode is
        // coherent across its wave rows. At negative frequency the physical
        // scattering matrix and its noise amplitudes are complex conjugated.
        for (j, (fh, block)) in system
            .frequencies()
            .zip(lambda.chunks_exact(dim))
            .enumerate()
        {
            for channel in self.channels.iter() {
                let scattering = channel.scattering(fh.abs())?;
                for mode in channel.noise_modes(&scattering, self.core.temperature)? {
                    let mut gain = Z::default();
                    for (&row, amplitude) in channel.waves.iter().zip(mode) {
                        let amplitude = if fh < 0. { amplitude.conj() } else { amplitude };
                        gain += block[row.0].conj() * amplitude;
                    }
                    let psd = gain.norm2();
                    power[0] += psd;
                    if j.abs_diff(k) <= k / 2 {
                        power[1] += psd;
                    }
                }
            }
        }
        if power.iter().any(|s| !s.is_finite()) {
            return Err(error("non-finite HB PNoise spectrum"));
        }
        Ok(HbNoisePoint {
            output_psd: power[0],
            half_band_psd: power[1],
        })
    }
}

// The adjoint envelope is complex. Negative and positive bins are independent.
fn envelope(lambda: &[Z], dim: usize, m: usize, limit: usize) -> Vec<Vec<Z>> {
    let k = (lambda.len() / dim) / 2;
    (0..dim)
        .map(|row| {
            let mut bins = vec![Z::default(); m];
            for j in k - limit..=k + limit {
                bins[(j + m - k) % m] = lambda[j * dim + row];
            }
            fft(&mut bins, true);
            bins
        })
        .collect()
}

#[cfg(test)]
#[path = "pnoise_tests.rs"]
mod tests;
