//! Fourier projection of independent sources onto the requested phase axes.
use super::{error, phase, Circuit, HbInputDiagnostic, Result, Source, Spectrum, GROUND, Z};
use crate::complex::ComplexSum;
use crate::{Node, PulseWaveform};
use std::f64::consts::{PI, TAU};

fn duty(p: &PulseWaveform) -> f64 {
    (p.width + 0.5 * (p.rise + p.fall)) / p.period
}

// Represent a wide pulse by its low interval, starting at the falling
// edge of the preceding cycle. Its area can survive even when the high
// duty rounds to exactly one. Subtract the width before the short edges.
fn shorter_pulse(p: PulseWaveform) -> PulseWaveform {
    if duty(&p) <= 0.5 {
        return p;
    }
    let remaining = p.period - p.width - p.rise;
    PulseWaveform {
        lo: p.hi,
        hi: p.lo,
        delay: p.delay % p.period - remaining,
        rise: p.fall,
        fall: p.rise,
        width: (remaining - p.fall).max(0.),
        period: p.period,
    }
}

// The derivative is a pair of opposite rectangular pulses. Factor out
// their common phase before subtracting, so a very narrow pulse retains
// its area even when the two edge phasors would round to the same value.
fn pulse_harmonic(p: &PulseWaveform, h: usize) -> Z {
    let h = h as f64;
    let sinc = |duration: f64| {
        let cycles = h * (duration / p.period);
        if cycles == 0. {
            1.
        } else if cycles == cycles.round() {
            0.
        } else {
            (PI * cycles).sin() / (PI * cycles)
        }
    };
    let rise = sinc(p.rise);
    let fall = if p.rise == p.fall { rise } else { sinc(p.fall) };
    let separation = h * duty(p);
    let (s, c) = (PI * separation).sin_cos();
    let s = if separation == separation.round() {
        0.
    } else {
        s
    };
    let center = p.delay % p.period / p.period + 0.5 * (p.rise / p.period + duty(p));
    phase(-TAU * h * center)
        * Z::new((rise + fall) * s, (fall - rise) * c)
        * ((p.hi - p.lo) / (TAU * h))
}

impl Source {
    /// Number of complete cycles in one HB period. A delayed or prefixed
    /// repeating suffix does not describe the original source at the strobe.
    pub fn pwl_cycles(&self, f0: f64) -> Option<usize> {
        let Source::RepeatingPwl(w) = self else {
            return None;
        };
        let cycles = (f0 * w.period).recip();
        (w.points[w.repeat].0 == 0. && cycles >= 0.5 && crate::circuit::whole_cycles(cycles))
            .then(|| cycles.round() as usize)
    }
}

fn pwl_kernel(x: f64) -> (f64, f64) {
    if x.abs() < 1e-4 {
        (1. - x * x / 6., x * (x * x / 30. - 1. / 3.))
    } else {
        let sinc = x.sin() / x;
        (sinc, (x.cos() - sinc) / x)
    }
}

// Integral over each affine segment in coordinates centered at its midpoint.
// The constant and linear terms transform to sinc and i*sinc' respectively.
// Zero-width steps have zero area, including at the periodic seam.
fn pwl_term(w: &crate::RepeatingPwl, cycles: usize, k: usize) -> Z {
    if !k.is_multiple_of(cycles) {
        return Z::default();
    }
    let h = (k / cycles) as f64;
    let mut sum = ComplexSum::default();
    // Sampled waveforms often have long runs of identical widths. Only
    // reuse the kernel for an exact match, keeping every midpoint phase.
    let mut width = 0.;
    let mut kernel = (0., 0.);
    for pair in w.points[w.repeat..].windows(2) {
        let [(t, a), (u, b)] = [pair[0], pair[1]];
        let dt = (u - t) / w.period;
        if dt == 0. {
            continue;
        }
        if dt != width {
            width = dt;
            kernel = pwl_kernel(PI * h * dt);
        }
        let (sinc, deriv) = kernel;
        let rotation = if k == 0 {
            Z::new(1., -0.)
        } else {
            phase(-TAU * h * (t / w.period + 0.5 * dt))
        };
        sum.add(rotation * Z::new((a + b) * sinc, (b - a) * deriv) * (0.5 * dt));
    }
    sum.value()
}

impl Circuit {
    /// Parseval's identity gives the relative RMS of *all* omitted drive
    /// harmonics, including those between very narrow pulse edges.
    pub fn check_channel_drive(&self, f0: f64, k: usize) -> Result<f64> {
        super::driven_grid(self.core.has_behavioral_sources, f0, k, 1)?;
        let mut worst = 0_f64;
        for (_, _, source) in &self.core.sources {
            let (power, kept) = match source {
                Source::Pulse(p) if p.lo != p.hi => {
                    let p = shorter_pulse(*p);
                    let variance = (p.width + (p.rise + p.fall) / 3.) / p.period - duty(&p).powi(2);
                    (
                        (p.hi - p.lo).powi(2) * variance,
                        (1..=k)
                            .map(|h| 2. * pulse_harmonic(&p, h).abs().powi(2))
                            .sum::<f64>(),
                    )
                }
                Source::RepeatingPwl(w) => {
                    let Some(cycles) = source.pwl_cycles(f0) else {
                        continue;
                    };
                    let mean = pwl_term(w, cycles, 0).re;
                    let power = w
                        .points
                        .windows(2)
                        .map(|p| {
                            let (a, b) = (p[0].1 - mean, p[1].1 - mean);
                            (p[1].0 - p[0].0) / w.period * (a * a + a * b + b * b) / 3.
                        })
                        .sum();
                    (
                        power,
                        (1..=k)
                            .map(|h| 2. * pwl_term(w, cycles, h).abs().powi(2))
                            .sum(),
                    )
                }
                _ => continue,
            };
            if power > 0. {
                worst = worst.max((1. - kept / power).max(0.).sqrt());
            }
        }
        if worst > 0.01 {
            use zams_api::support::{support, Kind};
            let refusal = support(self.channel_element(Kind::Truncated), "hb").unwrap_err();
            return Err(error(format!(
                "{refusal} engine=hb harmonics={k} harmonic_tail={worst:.8e}"
            )));
        }
        Ok(worst)
    }

    pub(super) fn hb_sin_quadratures(&self, (p, n): (Node, Node), mut tone: Z, degrees: f64) -> Z {
        // A voltage source owns its KVL row. Keep the waveform's Fourier
        // coefficient and its derivatives bit-exact on that branch.
        if n == GROUND && p != GROUND && self.source_branch(p.0) {
            return tone;
        }
        // Current sources add in KCL. Trig roundoff at an exact quarter
        // turn can survive cancellation and look like a weak excitation.
        match degrees.abs() {
            90. | 270. => tone.im = 0.,
            180. => tone.re = 0.,
            _ => {}
        }
        tone
    }

    // Each axis holds positive orders starting at one. Keep SIN-only
    // circuits at one block per axis, independent of the truncation order.
    pub(super) fn hb_drives<const N: usize>(
        &self,
        frequencies: [f64; N],
        orders: [usize; N],
    ) -> Result<(Vec<f64>, [Spectrum; N])> {
        if N == 0 || orders.contains(&0) {
            return Err(
                HbInputDiagnostic::InvalidHarmonics.error("HB drive requires positive orders")
            );
        }
        if frequencies.iter().any(|&f| !f.is_finite() || f <= 0.) {
            return Err(HbInputDiagnostic::InvalidFrequency
                .error("HB drive requires finite positive frequencies"));
        }
        self.hb_validate_devices()?;
        if self.core.sources.is_empty() {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires a SIN or PULSE excitation, but the circuit has no sources",
            ));
        }
        let mut bias = Vec::with_capacity(self.core.sources.len());
        let dim = self.core.init.len();
        // Opposing sources can cancel after a much weaker source was
        // stamped on the same row. Keep its low word through the sum.
        let mut drives: [_; N] = std::array::from_fn(|_| vec![vec![ComplexSum::default(); dim]]);
        let mut assigned = [None; N];
        for (index, (p, n, source)) in self.core.sources.iter().enumerate() {
            let mut pwl = None;
            let mut pulse = None;
            let (axis, dc, fundamental, hz) = match source {
                Source::Dc(v) => (0, *v, Z::default(), 0.),
                Source::Analytic(w) => {
                    let (i, dc, tone) = w.hb_tone(&frequencies).map_err(|e| {
                        if N == 2 && e.to_string().contains("differs from requested") {
                            HbInputDiagnostic::ToneCount
                                .error(format!("QP HB requires exactly two tones: {e}"))
                        } else {
                            e
                        }
                    })?;
                    let tone = w.hb_sin_parameters(frequencies[i]).map_or(tone, |sin| {
                        self.hb_sin_quadratures((*p, *n), tone, sin.phase_degrees)
                    });
                    (i, dc, tone, w.max_frequency())
                }
                Source::Pulse(w) if w.lo == w.hi => (0, w.lo, Z::default(), 0.),
                Source::Pulse(w) => {
                    let hz = w.period.recip();
                    let i = frequencies.iter().position(|&f| {
                        if N == 1 {
                            (hz - f).abs() <= 1e-12 * f
                        } else {
                            hz == f || hz == f.next_up() || hz == f.next_down()
                        }
                    }).ok_or_else(|| error(format!(
                        "PULSE frequency {hz} Hz differs from requested harmonic balance frequencies {frequencies:?}"
                    )))?;
                    drives[i].resize_with(orders[i], || vec![ComplexSum::default(); dim]);
                    let w = shorter_pulse(*w);
                    pulse = Some(w);
                    (
                        i,
                        w.lo + (w.hi - w.lo) * duty(&w),
                        pulse_harmonic(&w, 1),
                        hz,
                    )
                }
                Source::Pwl(_) | Source::RepeatingPwl(_) => {
                    let axis = frequencies
                        .iter()
                        .enumerate()
                        .find_map(|(i, &f)| source.pwl_cycles(f).map(|cycles| (i, cycles)));
                    let (Source::RepeatingPwl(w), Some((i, cycles))) = (source, axis) else {
                        use zams_api::support::{support, Element, Kind};
                        let name = self
                            .core
                            .named_sources
                            .iter()
                            .find(|(_, s)| s.index == index)
                            .map_or("PWL", |(name, _)| name);
                        return Err(error(
                            support(
                                Element {
                                    kind: Kind::Pwl,
                                    name,
                                    origin: None,
                                },
                                "hb",
                            )
                            .unwrap_err()
                            .to_string(),
                        ));
                    };
                    drives[i].resize_with(orders[i], || vec![ComplexSum::default(); dim]);
                    pwl = Some((w, cycles));
                    (
                        i,
                        pwl_term(w, cycles, 0).re,
                        pwl_term(w, cycles, 1),
                        w.period.recip(),
                    )
                }
            };
            if N > 1
                && fundamental != Z::default()
                && assigned[axis].replace(hz).is_some_and(|old| old != hz)
            {
                let kind = if matches!(source, Source::Pulse(_)) {
                    "PULSE"
                } else {
                    "SIN"
                };
                return Err(error(format!(
                    "distinct frequencies assigned to QP axis {} ({kind} frequency {hz} Hz)",
                    frequencies[axis]
                )));
            }
            bias.push(dc);
            let rows = [(self.residual_row(*p), 1.), (self.residual_row(*n), -1.)];
            let stamp = |block: &mut [ComplexSum], tone: Z| {
                for (row, sign) in rows {
                    if row != GROUND {
                        block[row.0].add(tone * sign);
                    }
                }
            };
            stamp(&mut drives[axis][0], fundamental);
            if let Some((w, cycles)) = pwl {
                for (j, block) in drives[axis].iter_mut().enumerate().skip(1) {
                    stamp(block, pwl_term(w, cycles, j + 1));
                }
            }
            if let Some(w) = pulse {
                for (j, block) in drives[axis].iter_mut().enumerate().skip(1) {
                    stamp(block, pulse_harmonic(&w, j + 1));
                }
            }
        }
        let mut finite = true;
        let mut excited = false;
        let mut coefficient = |sum: ComplexSum| {
            let z = sum.value();
            finite &= z.is_finite();
            excited |= z != Z::default();
            z
        };
        let drives = drives.map(|axis| -> Spectrum {
            axis.into_iter()
                .map(|block| block.into_iter().map(&mut coefficient).collect())
                .collect()
        });
        if !finite {
            return Err(error("non-finite harmonic drive"));
        }
        if !excited {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires nonzero forcing from a SIN or PULSE source (use autonomous HB for unforced circuits)",
            ));
        }
        Ok((bias, drives))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CircuitBuilder;

    #[test]
    fn voltage_phasor_and_derivative_survive_opposing_current_drives() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let sine =
            |angle| crate::AnalyticWaveform::parse("sin", &[0., 1., 1., 0., 0., angle], 1e-3, 1.);
        let voltage = sine(90.)?;
        let (_, _, expected) = voltage.hb_tone(&[1.])?;
        let branch = b.named_voltage("v1", out, GROUND, Source::Analytic(voltage), Z::default())?;
        for angle in [90., 270.] {
            b.current(GROUND, out, Source::Analytic(sine(angle)?));
        }
        let circuit = b.build()?;
        let orbit = circuit.harmonic_balance(1., 1)?;
        assert_eq!(orbit.harmonics[1][branch.0], Z::default());
        assert_eq!(orbit.harmonics[1][out.0], expected);
        let axes = [crate::HbMismatchParameter::Primitive("v1.amplitude".into())];
        let report = circuit.hb_mismatch(&orbit, &[1], (out, GROUND), &axes, &[[(0, 1.)]], None)?;
        assert_eq!(report.points[0].derivatives, [expected]);
        Ok(())
    }

    #[test]
    fn opposed_cardinal_sines_cancel_without_erasing_small_phase_offsets() -> Result<()> {
        let circuit = |a, b| {
            let mut builder = CircuitBuilder::new();
            let out = builder.node("out");
            builder.resistor(out, GROUND, 1.);
            for angle in [a, b] {
                let wave =
                    crate::AnalyticWaveform::parse("sin", &[0., 1., 1., 0., 0., angle], 1e-3, 1.)?;
                builder.current(GROUND, out, Source::Analytic(wave));
            }
            builder.build()
        };
        for (a, b) in [(0., 180.), (-90., 90.), (90., 270.)] {
            let err = circuit(a, b)?.harmonic_balance(1., 1).unwrap_err();
            assert_eq!(
                HbInputDiagnostic::from_error(&err),
                Some(HbInputDiagnostic::EmptyExcitation)
            );
        }
        let weak = circuit(0., 180. + 1e-10)?.harmonic_balance(1., 1)?;
        assert!((weak.harmonics[1][0].re + 0.5 * 1e-10_f64.to_radians()).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn nearly_full_duty_preserves_the_low_triangle() -> Result<()> {
        let edge = 2_f64.powi(-54);
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        b.current(
            GROUND,
            out,
            Source::Pulse(PulseWaveform {
                lo: 1.,
                hi: 0.,
                delay: 0.25,
                rise: edge,
                fall: edge,
                width: 1. - 2. * edge,
                period: 1.,
            }),
        );
        let orbit = b.build()?.harmonic_balance(1., 3)?;
        for (h, block) in orbit.harmonics.iter().enumerate() {
            let expected = phase(-TAU * 0.25 * h as f64) * edge;
            assert!((block[out.0] - expected).abs() < 1e-14 * edge);
        }
        Ok(())
    }

    #[test]
    fn periodic_pulse_sub_grid_area_and_empty_drive_diagnostics() -> Result<()> {
        let edge = 2_f64.powi(-60);
        let pulse = PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 2.25,
            rise: edge,
            width: edge,
            fall: edge,
            period: 1.,
        };
        let circuit = |sources: &[PulseWaveform]| {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.resistor(out, GROUND, 1.);
            for &source in sources {
                b.current(GROUND, out, Source::Pulse(source));
            }
            b.build()
        };
        let c = circuit(&[pulse])?;
        let orbit = c.harmonic_balance(1., 3)?;
        for (h, block) in orbit.harmonics.iter().enumerate() {
            let expected = phase(-0.25 * TAU * h as f64) * (2. * edge);
            assert!((block[0] - expected).abs() < 1e-14 * edge);
        }
        let err = c.harmonic_balance(1.1, 3).unwrap_err();
        assert!(err.to_string().contains("PULSE frequency"), "{err}");
        for c in [
            circuit(&[PulseWaveform { hi: 0., ..pulse }])?,
            circuit(&[pulse, PulseWaveform { hi: -1., ..pulse }])?,
        ] {
            let err = c.harmonic_balance(1., 3).unwrap_err();
            assert_eq!(
                HbInputDiagnostic::from_error(&err),
                Some(HbInputDiagnostic::EmptyExcitation)
            );
        }
        Ok(())
    }
}
