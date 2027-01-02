//! One coherently sampled ADC aperture per cosim trial.
use super::{map::identifier, Result};
use crate::spectrum::Spectrum;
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
        Spectrum {
            samples: self.samples,
            bin: self.bin,
            harmonics: self.harmonics,
            hann: self.hann,
            osr: self.osr,
            codes: vec![],
        }
        .validate()
    }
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

// Quantizing one clock with arbitrary phase requires all t[i] - i*period
// to fit in a common one-tick interval. If two residuals differ by at
// least a tick, their order tells us which way to adjust the period.
fn uniform(edges: &[u64]) -> bool {
    let n = edges.len() as i128;
    let span = i128::from(edges[edges.len() - 1] - edges[0]);
    // Even a single long or short interval can result from rounding.
    // No nominal period is declared, so test feasibility over all periods.
    // Each pair gives strict period bounds (dt +/- 1) / di. Distinct
    // bounds differ by at least 1/(n-1)^2, so this integer search cannot
    // skip a feasible period. n <= 2^20 keeps all products within i128.
    let scale = n * n;
    let mut lo = (span - 1) * scale / (n - 1);
    let mut hi = (span + 1) * scale / (n - 1);
    'search: while lo <= hi {
        let period = (lo + hi) / 2;
        let (mut min, mut max) = (0, 0);
        for (i, &tick) in edges.iter().enumerate() {
            let phase = i128::from(tick - edges[0]) * scale - i as i128 * period;
            if phase - min >= scale {
                lo = period + 1;
                continue 'search;
            }
            if max - phase >= scale {
                hi = period - 1;
                continue 'search;
            }
            min = min.min(phase);
            max = max.max(phase);
        }
        return true;
    }
    false
}

pub(super) struct Aperture {
    n: usize,
    bin: usize,
    harmonics: usize,
    signed: bool,
    osr: usize,
    hann: bool,
    high: Option<bool>,
    edges: Vec<u64>,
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
            edges: Vec::new(),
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
            // The first known level establishes the baseline for a 0-to-1 edge.
            "x" | "z" if self.high.is_none() => return Ok(()),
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
        if let Some(&last) = self.edges.last() {
            let dt = tick.checked_sub(last).ok_or("ADC strobe moved backwards")?;
            if dt == 0 || (self.edges.len() >= 2 && dt.abs_diff(self.edges[1] - self.edges[0]) > 1)
            {
                return Err(format!("nonuniform ADC strobe at tick {tick}").into());
            }
        }
        self.edges.push(tick);
        if self.edges.len() == self.n {
            self.validate_clock()?;
        }
        self.codes.push(Complex64::new(value as f64, 0.));
        Ok(())
    }

    fn validate_clock(&self) -> Result<()> {
        if self.edges.len() >= 2 && !uniform(&self.edges) {
            let tick = self.edges.last().unwrap();
            return Err(format!("nonuniform ADC strobe at tick {tick}").into());
        }
        Ok(())
    }

    // Extrapolate the full aperture from the observed span. Round only
    // the final endpoint, never each period independently.
    fn end_tick(&self) -> Option<u128> {
        let intervals = self.edges.len().checked_sub(1)? as u128;
        if intervals == 0 {
            return None;
        }
        let first = self.edges[0];
        let span = u128::from(self.edges.last()? - first);
        Some(u128::from(first) + (span * self.n as u128 + intervals / 2) / intervals)
    }

    pub fn window(&self) -> Option<[super::PhysTime; 2]> {
        let at = |tick| super::PhysTime::at(super::SvTick(tick));
        Some([
            at(*self.edges.first()?),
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
            // A short run can leave metrics unresolved only if the observed
            // edges could still be samples of one clock.
            self.validate_clock()?;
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

    pub fn finish(self) -> Result<[Option<f64>; 4]> {
        let [enob, sinad, sfdr, thd, _] = Spectrum {
            samples: self.n,
            bin: self.bin,
            harmonics: self.harmonics,
            hann: self.hann,
            osr: self.osr,
            codes: self.codes,
        }
        .finish()?;
        Ok([enob, sinad, sfdr, thd])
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

    #[test]
    fn strobe_rounding_requires_one_grid_and_extrapolates_the_mean() {
        for numerator in [10_000_u64, 62_500, 2_500, 10_000_000] {
            let mut adc = Aperture::new(&Request {
                code: "code".into(),
                strobe: "ready".into(),
                samples: 32,
                bin: 5,
                harmonics: 5,
                signed: false,
                osr: 1,
                hann: false,
            });
            let start = 1 << 60;
            for i in 0..32 {
                let t = start + (i * numerator + 1) / 3;
                adc.observe(t - 1, "0", "x").unwrap();
                adc.observe(t, "1", "1").unwrap();
            }
            let span = (31 * numerator + 1) / 3;
            assert_eq!(
                adc.end_tick(),
                Some(u128::from(start + (32 * span + 15) / 31))
            );
        }
        assert!(!uniform(&[0, 3, 6, 9, 12, 16, 20, 24]));
        assert!(!uniform(&[0, 5, 10, 14, 18, 22, 26, 30]));
        assert!(uniform(&[0, 5, 9, 13, 17, 21, 25, 29]));
        assert!(uniform(&[0, 3, 7, 10, 14, 17, 21, 24]));
    }

    #[test]
    fn fractional_122_88_mhz_clock_has_one_long_interval_in_32_samples() {
        // Round 10 ps + (i + 1/2) * 390625/48 ps on the 1 ps grid.
        let edges: Vec<_> = (0..32)
            .map(|i| 10 + ((2 * i + 1) * 390625 + 48) / 96)
            .collect();
        assert_eq!(edges[31] - edges[0], 31 * 8138 + 1);
        assert!(uniform(&edges));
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
