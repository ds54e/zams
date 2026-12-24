use crate::Result;
use std::collections::BTreeSet;
use zams_solve::Complex64;
pub(crate) struct Spectrum {
    pub samples: usize,
    pub bin: usize,
    pub harmonics: usize,
    pub hann: bool,
    pub osr: usize,
    pub codes: Vec<Complex64>,
}
impl Spectrum {
    pub fn validate(&self) -> Result<()> {
        // With four samples even bin 1 aliases HD3 and HD5 onto the tone.
        if !(8..=1 << 20).contains(&self.samples) || !self.samples.is_power_of_two() {
            return Err("adc_spectrum samples must be a power of two in 8..=1048576".into());
        }
        if !(1..self.samples / 2).contains(&self.bin) {
            return Err("adc_spectrum bin must be above DC and below Nyquist".into());
        }
        if self.bin.is_multiple_of(2) {
            return Err("adc_spectrum bin must be odd (coprime to samples)".into());
        }
        if !(2..=1024).contains(&self.harmonics) {
            return Err("adc_spectrum harmonics must be in 2..=1024".into());
        }
        if self.osr == 0 || self.osr > self.samples / 2 {
            return Err("adc_spectrum osr must be in 1..=samples/2".into());
        }
        if self.osr > 1 && !self.hann {
            return Err("adc_spectrum osr > 1 requires a Hann window".into());
        }
        if self.hann {
            let nyquist = self.samples / 2;
            let band = nyquist / self.osr;
            let fits = |k: usize| k >= 2 && k + 1 < nyquist && k < band;
            if !fits(self.bin) {
                return Err(
                    "ADC Hann mainlobe must fit above DC, below Nyquist and inside the signal band"
                        .into(),
                );
            }
            for k in retained_harmonics(self.samples, self.bin, self.harmonics, band) {
                if !fits(k) || k.abs_diff(self.bin) <= 2 {
                    return Err(format!("ADC Hann harmonic at bin {k} needs a complete in-band lobe disjoint from the fundamental, DC and Nyquist").into());
                }
            }
        }
        Ok(())
    }
}

fn retained_harmonics(
    n: usize,
    bin: usize,
    harmonics: usize,
    band: usize,
) -> impl Iterator<Item = usize> {
    (2..=harmonics)
        .map(move |h| {
            let k = h * bin % n;
            k.min(n - k)
        })
        .filter(move |&k| k > 0 && k <= band && k != bin)
}

impl Spectrum {
    // A large coherent tone can still leak a few floating-point ulps into
    // residual bins. Circular first differences between adjacent tone phases
    // are exact for integer ADC codes and attenuate the tone before the FFT.
    // Use them only if even the largest inverse difference gain keeps roundoff
    // bounded by the original code excursion.
    fn difference_lag(&self) -> Option<usize> {
        let (mut lo, mut hi) = (self.codes[0].re, self.codes[0].re);
        for z in &self.codes {
            lo = lo.min(z.re);
            hi = hi.max(z.re);
        }
        let span = hi - lo;
        if span * f64::EPSILON < 0.01 {
            return None; // FFT roundoff is well below a code step.
        }
        let mask = self.samples - 1;
        let lag = (1..self.samples)
            .step_by(2)
            .find(|i| i.wrapping_mul(self.bin) & mask == 1)?;
        let max_delta = span * (2. * (std::f64::consts::PI / self.samples as f64).sin());
        self.codes
            .iter()
            .enumerate()
            .all(|(i, z)| (self.codes[(i + lag) & mask].re - z.re).abs() <= max_delta)
            .then_some(lag)
    }

    pub fn finish(mut self) -> Result<[Option<f64>; 5]> {
        if self.codes.len() != self.samples {
            return Err(format!(
                "incomplete ADC aperture: collected {} of {} samples",
                self.codes.len(),
                self.samples
            )
            .into());
        }
        let lag = if self.hann {
            None
        } else {
            self.difference_lag()
        };
        if let Some(lag) = lag {
            let mut i = 0;
            let mut previous = self.codes[i].re;
            for _ in 0..self.samples {
                i = (i + lag) & (self.samples - 1);
                let code = self.codes[i].re;
                self.codes[i].re = code - previous;
                previous = code;
            }
        } else {
            let offset = self.codes[0].re;
            for sample in &mut self.codes {
                sample.re -= offset;
            }
        }
        crate::four::fft(&mut self.codes);
        let nyquist = self.samples / 2;
        let band = nyquist / self.osr;
        if self.hann {
            // Remove DC exactly, then convolve with the periodic Hann's three
            // Fourier coefficients. Empty bands of a repeating code stay zero
            // without imposing a noise floor on high-resolution conversions.
            let mut left = Complex64::default();
            for k in 1..=band {
                let center = self.codes[k];
                self.codes[k] = center * 0.5 - (left + self.codes[k + 1]) * 0.25;
                left = center;
            }
        }
        let radius = usize::from(self.hann);
        let aliases: BTreeSet<_> = retained_harmonics(self.samples, self.bin, self.harmonics, band)
            .flat_map(|k| k.saturating_sub(radius)..=k + radius)
            .collect();
        let (mut signal, mut residual, mut spur, mut distortion) = (0., 0., 0.0_f64, 0.);
        let mut previous = [0.; 2];
        let mut noise = 0.;
        for (k, z) in self.codes.iter().enumerate().take(band + 1).skip(1) {
            let mut power = (z.re * z.re + z.im * z.im) * if k == nyquist { 1. } else { 2. };
            if let Some(lag) = lag {
                // Undo |1 - exp(-2 pi i k lag/N)|^2 at every non-DC bin.
                let phase = k.wrapping_mul(lag) & (self.samples - 1);
                let folded = phase.min(self.samples - phase);
                let gain = 2. * (std::f64::consts::PI * folded as f64 / self.samples as f64).sin();
                power /= gain * gain;
            }
            if k.abs_diff(self.bin) <= radius {
                signal += power;
                previous = [0.; 2];
            } else {
                residual += power;
                spur = spur.max(power + previous[0] + previous[1]);
                if self.hann {
                    previous = [previous[1], power];
                }
                if aliases.contains(&k) {
                    distortion += power;
                } else {
                    noise += power;
                }
            }
        }
        let db = |a: f64, b: f64| {
            (a > 0. && b > 0.)
                .then(|| 10. * (a / b).log10())
                .filter(|v| v.is_finite())
        };
        let sinad = db(signal, residual);
        Ok([
            sinad.map(|v| (v - 1.76) / 6.02),
            sinad,
            db(signal, spur),
            db(distortion, signal),
            db(signal, noise),
        ])
    }
}
