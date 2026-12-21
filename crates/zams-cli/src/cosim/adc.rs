//! One coherently sampled ADC aperture per cosim trial.
use super::{map::identifier, Result};
use std::collections::BTreeSet;
use zams_solve::Complex64;

pub(super) const LABELS: [&str; 4] = ["adc_enob", "adc_sinad_db", "adc_sfdr_dbc", "adc_thd_dbc"];

pub(super) const FOM_LABELS: [&str; 3] = [
    "adc_fom_walden_j",
    "adc_fom_walden_2bw_j",
    "adc_fom_schreier_db",
];

/// Neumaier summation preserves small contributions between opposing rail currents.
#[derive(Clone, Copy, Default)]
pub(super) struct Energy {
    pub sum: f64,
    pub correction: f64,
}

impl Energy {
    pub fn add(&mut self, value: f64) {
        let next = self.sum + value;
        self.correction += if self.sum.abs() >= value.abs() {
            (self.sum - next) + value
        } else {
            (value - next) + self.sum
        };
        self.sum = next;
    }

    fn total(self) -> f64 {
        self.sum + self.correction
    }
}

pub(super) struct Request {
    pub code: String,
    pub strobe: String,
    pub samples: usize,
    pub bin: usize,
    pub harmonics: usize,
    pub signed: bool,
    pub osr: usize,
    pub hann: bool,
}

impl Request {
    pub fn validate(&self) -> Result<()> {
        identifier(&self.code)?;
        identifier(&self.strobe)?;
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

// Keep electrical and RNM fields in their original order and spelling.
pub(super) fn split_frame(bits: &str) -> Result<(&str, &str, &str)> {
    let (prefix, code) = bits.rsplit_once(' ').ok_or("missing ADC code")?;
    let (pins, strobe) = prefix.rsplit_once(' ').ok_or("missing ADC strobe")?;
    // Check framing even when the code is not being sampled. X/Z are
    // valid on an idle bus. The aperture requires known bits at the edge.
    let logic = |word: &str| word.bytes().all(|b| b"01xz".contains(&b));
    if strobe.len() != 1 || !logic(strobe) {
        return Err("invalid ADC strobe field".into());
    }
    if !(1..=53).contains(&code.len()) || !logic(code) {
        return Err("invalid ADC code field".into());
    }
    Ok((pins, strobe, code))
}

pub(super) struct Aperture {
    n: usize,
    bin: usize,
    harmonics: usize,
    signed: bool,
    osr: usize,
    hann: bool,
    high: Option<bool>,
    first_edge: Option<u64>,
    last_edge: Option<u64>,
    period: Option<u64>,
    codes: Vec<Complex64>,
}

impl Aperture {
    pub fn new(req: &Request) -> Self {
        Self {
            n: req.samples,
            bin: req.bin,
            harmonics: req.harmonics,
            signed: req.signed,
            osr: req.osr,
            hann: req.hann,
            high: None,
            first_edge: None,
            last_edge: None,
            period: None,
            codes: Vec::new(),
        }
    }

    pub fn observe(&mut self, tick: u64, strobe: &str, code: &str) -> Result<()> {
        if self.codes.len() == self.n {
            return Ok(());
        }
        let high = match strobe {
            "0" => false,
            "1" => true,
            _ => {
                return Err(
                    format!("ADC strobe must be 0 or 1 at tick {tick}, got {strobe:?}").into(),
                )
            }
        };
        if self.high.replace(high) != Some(false) || !high {
            return Ok(());
        }
        if code.len() > 53 || code.is_empty() || !code.bytes().all(|b| matches!(b, b'0' | b'1')) {
            return Err(format!(
                "invalid ADC code at tick {tick}: expected 1..53 known bits, got {code:?}"
            )
            .into());
        }
        let mut value = i64::from_str_radix(code, 2)?;
        if self.signed && code.starts_with('1') {
            value -= 1_i64 << code.len();
        }
        self.first_edge.get_or_insert(tick);
        if let Some(last) = self.last_edge.replace(tick) {
            let dt = tick.checked_sub(last).ok_or("ADC strobe moved backwards")?;
            if dt == 0 || *self.period.get_or_insert(dt) != dt {
                return Err(format!("nonuniform ADC strobe at tick {tick}").into());
            }
        }
        self.codes.push(Complex64::new(value as f64, 0.));
        Ok(())
    }

    // The first conversion opens the window immediately. By the time the
    // second interval is committed the peer has supplied its period.
    fn end_tick(&self) -> Option<u128> {
        Some(u128::from(self.first_edge?) + self.n as u128 * u128::from(self.period?))
    }

    pub fn window(&self) -> Option<[super::PhysTime; 2]> {
        let at = |tick| super::PhysTime::at(super::SvTick(tick));
        Some([
            at(self.first_edge?),
            self.end_tick()
                .and_then(|t| u64::try_from(t).ok())
                .map(at)
                .unwrap_or(super::PhysTime(u128::MAX)),
        ])
    }

    pub fn finish_with_fom(
        self,
        include_fom: bool,
        energy: Option<Energy>,
        stop: u64,
    ) -> Result<Vec<(String, Option<f64>)>> {
        let osr = self.osr as f64;
        let end = self.end_tick();
        let per_sample = end
            .filter(|&t| t <= u128::from(stop))
            .and(energy)
            .map(|e| e.total() / self.n as f64)
            .filter(|&e| e > 0. && e.is_finite());
        let spectrum = if include_fom
            && self.codes.len() < self.n
            && end.is_some_and(|t| t > u128::from(stop))
        {
            [None; 4]
        } else {
            self.finish()?
        };
        let mut result: Vec<_> = LABELS.map(String::from).into_iter().zip(spectrum).collect();
        if include_fom {
            let walden = per_sample.zip(spectrum[0]).map(|(e, enob)| e / enob.exp2());
            let schreier = per_sample
                .zip(spectrum[1])
                .map(|(e, sinad)| sinad - 10. * (2. * osr * e).log10());
            result.extend(FOM_LABELS.map(String::from).into_iter().zip([
                walden,
                walden.map(|w| w * osr),
                schreier,
            ]));
        }
        Ok(result)
    }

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
        let mask = self.n - 1;
        let lag = (1..self.n)
            .step_by(2)
            .find(|i| i.wrapping_mul(self.bin) & mask == 1)?;
        let max_delta = span * (2. * (std::f64::consts::PI / self.n as f64).sin());
        self.codes
            .iter()
            .enumerate()
            .all(|(i, z)| (self.codes[(i + lag) & mask].re - z.re).abs() <= max_delta)
            .then_some(lag)
    }

    pub fn finish(mut self) -> Result<[Option<f64>; 4]> {
        if self.codes.len() != self.n {
            return Err(format!(
                "incomplete ADC aperture: collected {} of {} samples",
                self.codes.len(),
                self.n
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
            for _ in 0..self.n {
                i = (i + lag) & (self.n - 1);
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
        let nyquist = self.n / 2;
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
        let aliases: BTreeSet<_> = retained_harmonics(self.n, self.bin, self.harmonics, band)
            .flat_map(|k| k.saturating_sub(radius)..=k + radius)
            .collect();
        let (mut signal, mut residual, mut spur, mut distortion) = (0., 0., 0.0_f64, 0.);
        let mut previous = [0.; 2];
        for (k, z) in self.codes.iter().enumerate().take(band + 1).skip(1) {
            let mut power = (z.re * z.re + z.im * z.im) * if k == nyquist { 1. } else { 2. };
            if let Some(lag) = lag {
                // Undo |1 - exp(-2 pi i k lag/N)|^2 at every non-DC bin.
                let phase = k.wrapping_mul(lag) & (self.n - 1);
                let folded = phase.min(self.n - phase);
                let gain = 2. * (std::f64::consts::PI * folded as f64 / self.n as f64).sin();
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
                }
            }
        }
        let db = |a: f64, b: f64| (a > 0. && b > 0.).then(|| 10. * (a / b).log10());
        let sinad = db(signal, residual);
        Ok([
            sinad.map(|v| (v - 1.76) / 6.02),
            sinad,
            db(signal, spur),
            db(distortion, signal),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    #[test]
    fn aperture_energy_retains_small_rails_across_cancellation() {
        for rails in [[1e20, 1., -1e20], [1., -1e20, 1e20]] {
            let mut energy = Energy::default();
            for rail in rails {
                energy.add(rail);
            }
            assert_eq!(energy.total(), 1.);
        }
    }

    fn analyze(n: usize, bin: usize, harmonics: usize, code: impl Fn(usize) -> u64) -> [f64; 4] {
        let req = Request {
            code: "code".into(),
            strobe: "ready".into(),
            samples: n,
            bin,
            harmonics,
            signed: false,
            osr: 1,
            hann: false,
        };
        req.validate().unwrap();
        let mut adc = Aperture::new(&req);
        for i in 0..n {
            adc.observe(2 * i as u64, "0", "x").unwrap();
            adc.observe(2 * i as u64 + 1, "1", &format!("{:b}", code(i)))
                .unwrap();
        }
        adc.finish().unwrap().map(Option::unwrap)
    }

    #[test]
    fn sky130_sar_256_ideal_quantization_at_coherent_bins() {
        // B01 stimulus, 1.8 V reference and 90% of full scale. The quarter
        // phase step keeps every ideal sample away from a code boundary.
        // Direct DFT of floor(2048 * Vin / 1.8) at bin 31, with HD2..HD5
        // at 62, 93, 124 and 101. Odd bins permute the same 256 phases.
        let expected = [10.9761744402, 67.8365701300, 79.7421485524, -81.3539879875];
        for bin in [1, 31, 127] {
            let metrics = analyze(256, bin, 5, |i| {
                let phase = TAU * (((i * bin) % 256) as f64 + 0.25) / 256.;
                u64::from(crate::ideal_sar_code(0.9 + 0.81 * phase.sin(), 1.8, 11))
            });
            for ((name, value), reference) in LABELS.into_iter().zip(metrics).zip(expected) {
                assert!(
                    (value - reference).abs() < 1e-8,
                    "bin {bin} {name}: {value} vs {reference}"
                );
            }
        }
    }

    #[test]
    fn ideal_full_scale_16_bit_quantizer() {
        let n = 1 << 18;
        let bin = 997;
        let [enob, sinad, _, _] = analyze(n, bin, 5, |i| {
            let phase = TAU * (((i * bin) % n) as f64 + 0.25) / n as f64;
            (32768. * (1. + phase.sin())).floor() as u64
        });
        eprintln!("16-bit quantizer: ENOB {enob:.7}, SINAD {sinad:.6} dB");
        assert!((sinad - (6.02 * 16. + 1.76)).abs() < 0.00602);
        assert!((enob - 16.).abs() < 1e-3);
    }

    #[test]
    fn hann_rejects_overlapping_and_truncated_harmonic_lobes() {
        for (samples, bin, harmonics, osr, folded) in [
            (256, 85, 2, 1, 86),
            (1024, 341, 2, 1, 342),
            (256, 35, 21, 2, 33), // Lobes share one sidebin.
            (256, 3, 43, 1, 127), // Upper sidebin touches Nyquist.
            (256, 9, 2, 7, 18),   // Upper sidebin exceeds the OSR band.
        ] {
            let req = Request {
                code: "code".into(),
                strobe: "ready".into(),
                samples,
                bin,
                harmonics,
                signed: false,
                hann: true,
                osr,
            };
            let err = req.validate().unwrap_err().to_string();
            assert!(err.contains(&format!("harmonic at bin {folded} ")), "{err}");
        }
    }

    #[test]
    fn hann_centering_avoids_a_dc_spur_on_52_bit_codes() {
        let req = Request {
            code: "code".into(),
            strobe: "ready".into(),
            samples: 1 << 16,
            bin: 7,
            harmonics: 2,
            signed: false,
            hann: true,
            osr: 1,
        };
        req.validate().unwrap();
        let mut aperture = Aperture::new(&req);
        let amplitude = ((1_u64 << 51) - 1) as f64;
        // Opposite halves sum to twice the offset exactly. Any residual DC
        // from centering would appear as a spur in bin 1 after windowing.
        for sign in [1., -1.] {
            for i in 0..req.samples / 2 {
                let t = TAU * ((i * req.bin) % req.samples) as f64 / req.samples as f64;
                let code = amplitude + sign * (amplitude * t.cos()).round();
                aperture.codes.push(Complex64::new(code, 0.));
            }
        }
        let sfdr = aperture.finish().unwrap()[2].unwrap();
        assert!(sfdr > 310., "{sfdr} dBc");
    }

    #[test]
    fn hann_collects_tone_and_harmonic_lobes_inside_the_band() {
        for osr in [1, 2] {
            let req = Request {
                code: "code".into(),
                strobe: "ready".into(),
                samples: 256,
                bin: 9,
                harmonics: 3,
                signed: true,
                hann: true,
                osr,
            };
            req.validate().unwrap();
            let mut aperture = Aperture::new(&req);
            for i in 0..req.samples {
                let t = TAU * i as f64 / req.samples as f64;
                let code = 1e9 * (9. * t).cos()
                    + 1e7 * (27. * t).sin()
                    + 5e7 * (31. * t).cos()
                    + 2e8 * (97. * t).sin()
                    + 1e7;
                aperture.codes.push(Complex64::new(code.round(), 0.));
            }
            let [_, sinad, sfdr, thd] = aperture.finish().unwrap().map(Option::unwrap);
            let outside = if osr == 1 { 0.2_f64 } else { 0. };
            let noise = 0.01_f64.powi(2) + 0.05_f64.powi(2) + outside.powi(2);
            assert!((sinad + 10. * noise.log10()).abs() < 1e-6);
            assert!((sfdr + 20. * outside.max(0.05).log10()).abs() < 1e-6);
            assert!((thd + 40.).abs() < 1e-6);
        }
    }

    #[test]
    fn high_resolution_coherent_tone_preserves_quantization_noise() {
        let n = 1 << 18;
        let bin = 997;
        let amplitude = (1_u64 << 40) as f64;
        let [_, sinad, _, _] = analyze(n, bin, 5, |i| {
            let phase = TAU * ((i * bin) % n) as f64 / n as f64;
            (amplitude + (amplitude * phase.cos()).round()) as u64
        });
        // RMS quantization error is 1/sqrt(12) for a unit code step.
        let expected = 10. * (6. * amplitude.powi(2)).log10();
        assert!((sinad - expected).abs() < 0.1, "{sinad} vs {expected} dB");
    }

    #[test]
    fn high_resolution_52_bit_codes() {
        let n = 1 << 18;
        let bin = 997;
        let amplitude = ((1_u64 << 51) - 1) as f64;
        let [_, sinad, _, _] = analyze(n, bin, 5, |i| {
            // Reduce phase in integer sample coordinates before converting
            // to radians, so generating the tone does not dominate its noise.
            let phase = (i * bin) % n;
            let quadrant = phase / (n / 4);
            let angle = TAU * (phase % (n / 4)) as f64 / n as f64;
            let tone = match quadrant {
                0 => angle.cos(),
                1 => -angle.sin(),
                2 => -angle.cos(),
                _ => angle.sin(),
            };
            (amplitude + (amplitude * tone).round()) as u64
        });
        eprintln!("52-bit SINAD {sinad:.2} dB");
        // 64-decimal-digit reference: project these rounded codes onto DC,
        // cos and sin, then use Parseval for the remaining power.
        assert!((sinad - 314.32704).abs() < 0.05, "{sinad} dB");
    }

    #[test]
    fn folded_hd3_and_nonharmonic_spur() {
        let n = 256;
        let bin = 61;
        // HD3 lands at 256 - 183 = 73. An unrelated, larger spur sets SFDR.
        for scale in [1., 1e6] {
            let [_, sinad, sfdr, thd] = analyze(n, bin, 5, |i| {
                let t = TAU * i as f64 / n as f64;
                let code = 2e9
                    + 1e9 * (bin as f64 * t).sin()
                    + 1e6 * (3. * bin as f64 * t).sin()
                    + 1e7 * (7. * t).cos();
                (scale * code).round() as u64
            });
            assert!((sinad + 10. * (1e-4_f64 + 1e-6).log10()).abs() < 1e-5);
            assert!((sfdr - 40.).abs() < 1e-5);
            assert!((thd + 60.).abs() < 1e-5);
        }
    }

    #[test]
    fn nyquist_is_single_sided_and_harmonic_aliases_count_once() {
        let n = 16;
        let amplitude = 1e8;
        let [_, sinad, sfdr, thd] = analyze(n, 3, 24, |i| {
            let tone = (amplitude * (TAU * (3 * i) as f64 / n as f64).cos()).round();
            (2e8 + tone + if i % 2 == 0 { 1e6 } else { -1e6 }) as u64
        });
        // Harmonics 8 and 24 both fold to the single-sided Nyquist bin.
        let db = 10. * (amplitude.powi(2) / (2. * 1e12)).log10();
        for v in [sinad, sfdr, -thd] {
            assert!((v - db).abs() < 1e-7);
        }
    }

    #[test]
    fn adc_framing_is_checked_even_with_an_idle_strobe() -> Result<()> {
        assert_eq!(split_frame("01 0 xz")?, ("01", "0", "xz"));
        for bad in ["0 0 ", "0 0 2", "0 00 1", "0  1", "0 0 1\r"] {
            assert!(split_frame(bad).is_err(), "{bad:?}");
        }
        assert!(split_frame(&format!("0 0 {}", "1".repeat(54))).is_err());
        Ok(())
    }
}
