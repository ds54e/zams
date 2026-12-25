//! Analytic independent sources. Frequencies are in Hz and deck phases in degrees.
use crate::{error, fingerprint::Digest, Result};
use std::f64::consts::{LN_2, TAU};

/// A parsed SIN, EXP, SFFM or AM waveform.
#[derive(Clone, Debug)]
pub struct AnalyticWaveform {
    shape: Shape,
    // A delay is a fixed integration boundary. EXP also has a return delay.
    delays: [f64; 2],
}

pub(crate) struct HbSin {
    pub offset: f64,
    pub amplitude: f64,
    pub phase_degrees: f64,
    pub unit_tone: Option<crate::Complex64>,
}

#[derive(Clone, Debug)]
enum Shape {
    Sin {
        offset: f64,
        amplitude: f64,
        tone: Tone,
        damping: f64,
    },
    Exp {
        initial: f64,
        pulsed: f64,
        rise: f64,
        fall: f64,
    },
    Sffm {
        offset: f64,
        amplitude: f64,
        carrier: Tone,
        index: f64,
        modulation: Tone,
    },
    Am {
        offset: f64,
        envelope: f64,
        amplitude: f64,
        modulation: Tone,
        carrier: Tone,
    },
}

#[derive(Clone, Copy, Debug)]
struct Tone {
    hz: f64,
    phase: f64,
}
impl Tone {
    fn new(hz: f64, degrees: f64) -> Self {
        Self {
            hz,
            phase: (degrees % 360.).to_radians(),
        }
    }
    fn angle(self, t: f64) -> f64 {
        TAU * (self.hz * t) + self.phase
    }
}

impl AnalyticWaveform {
    /// Construct a waveform using SPICE positional parameters and .tran defaults.
    /// The modulated forms follow the repository's ngspice 47 oracle:
    /// `SFFM(VO VA FC MDI FS TD PHASEM PHASEC)` and
    /// `AM(VO ENVELOPE AMPLITUDE FM FC TD PHASEM PHASEC)`.
    pub fn parse(name: &str, args: &[f64], step: f64, stop: f64) -> Result<Self> {
        if !step.is_finite() || !stop.is_finite() || step <= 0. || stop <= 0. {
            return Err(error("invalid transient interval for waveform defaults"));
        }
        let lower = name.to_ascii_lowercase();
        let name = lower.as_str();
        let max = match name {
            "sin" | "exp" => 6,
            "sffm" | "am" => 8,
            _ => return Err(error(format!("unknown analytic source {name}"))),
        };
        if !(2..=max).contains(&args.len()) || args.iter().any(|x| !x.is_finite()) {
            return Err(error(format!(
                "expected 2 to {max} finite {name} parameters"
            )));
        }
        let arg = |i, default| args.get(i).copied().unwrap_or(default);
        let nonzero = |i, default| match arg(i, default) {
            0. => default,
            x => x,
        };
        let (a, b) = (args[0], args[1]);
        let (shape, td, end) = match name {
            "sin" => {
                let tone = Tone::new(nonzero(2, 1. / stop), arg(5, 0.));
                if !tone.hz.is_finite() || tone.hz < 0. {
                    return Err(error("invalid SIN frequency"));
                }
                let delay = arg(3, 0.);
                (
                    Shape::Sin {
                        offset: a,
                        amplitude: b,
                        tone,
                        damping: arg(4, 0.),
                    },
                    delay,
                    delay,
                )
            }
            "exp" => {
                let td = nonzero(2, step);
                let rise = nonzero(3, step);
                let fall = nonzero(5, step);
                if rise <= 0. || fall <= 0. {
                    return Err(error("invalid EXP time constant"));
                }
                (
                    Shape::Exp {
                        initial: a,
                        pulsed: b,
                        rise,
                        fall,
                    },
                    td,
                    nonzero(4, td + step),
                )
            }
            "sffm" | "am" => {
                let frequency_modulated = name == "sffm";
                let (carrier, modulation) = if frequency_modulated {
                    (arg(2, 5. / stop), nonzero(4, 500. / stop))
                } else {
                    (arg(4, 500. / stop), arg(3, 5. / stop))
                };
                if [carrier, modulation]
                    .iter()
                    .any(|x| !x.is_finite() || (!frequency_modulated && *x < 0.))
                {
                    return Err(error("invalid modulation or carrier frequency"));
                }
                let carrier = Tone::new(carrier, arg(7, 0.));
                let modulation = Tone::new(modulation, arg(6, 0.));
                let shape = if frequency_modulated {
                    Shape::Sffm {
                        offset: a,
                        amplitude: b,
                        carrier,
                        index: arg(3, 90.).max(0.).min(carrier.hz / modulation.hz),
                        modulation,
                    }
                } else {
                    Shape::Am {
                        offset: a,
                        envelope: b,
                        amplitude: arg(2, 1.),
                        modulation,
                        carrier,
                    }
                };
                let delay = arg(5, 0.);
                (shape, delay, delay)
            }
            _ => unreachable!(),
        };
        if td < 0. || end < td || !end.is_finite() {
            return Err(error("invalid source delays"));
        }
        Ok(Self {
            shape,
            delays: [td, end],
        })
    }

    pub(crate) fn absolute_bound(&self) -> Option<f64> {
        match self.shape {
            Shape::Sin {
                offset,
                amplitude,
                damping,
                ..
            } if damping >= 0. => Some(offset.abs() + amplitude.abs()),
            _ => None,
        }
    }

    /// Closed-form derivative of a sinusoidal drive on its active interval.
    /// The caller handles the left limit at a delayed onset.
    pub(crate) fn sine_derivative(&self) -> Option<Self> {
        let Shape::Sin {
            amplitude,
            mut tone,
            damping,
            ..
        } = self.shape
        else {
            return None;
        };
        let omega = TAU * tone.hz;
        tone.phase += omega.atan2(-damping);
        Some(Self {
            shape: Shape::Sin {
                offset: 0.,
                amplitude: amplitude * omega.hypot(damping),
                tone,
                damping,
            },
            delays: self.delays,
        })
    }

    pub(crate) fn scale_drive(&mut self, gain: f64) -> bool {
        if let Shape::Sin { amplitude, .. } = &mut self.shape {
            // Report a scalable drive even when removing it to find the bias.
            let driven = *amplitude != 0.;
            *amplitude *= gain;
            return driven;
        }
        false
    }

    /// Differentiate the normalized fundamental per unit amplitude. A zero
    /// amplitude SIN can supply DC even if its tone is outside the HB grid.
    pub(crate) fn hb_sin_parameters(&self, hz: f64) -> Option<HbSin> {
        let mut unit = self.clone();
        let Shape::Sin {
            offset,
            amplitude,
            tone,
            ..
        } = &mut unit.shape
        else {
            return None;
        };
        let offset = *offset;
        let phase_degrees = tone.phase.to_degrees();
        let amplitude = std::mem::replace(amplitude, 1.);
        Some(HbSin {
            offset,
            amplitude,
            phase_degrees,
            unit_tone: unit.hb_tone(&[hz]).ok().map(|(_, _, z)| z),
        })
    }

    /// Index of the matching requested tone, DC offset, and normalized Fourier coefficient.
    pub(crate) fn hb_tone(&self, frequencies: &[f64]) -> Result<(usize, f64, crate::Complex64)> {
        if let Shape::Sin {
            offset,
            amplitude,
            tone,
            damping,
        } = self.shape
        {
            if amplitude == 0. {
                return Ok((0, offset, crate::Complex64::default()));
            }
            // Allow reciprocal or parsing roundoff. The two QP axes are
            // separated by at least 64 eps, so their one-ulp windows are disjoint.
            let matching = frequencies.iter().position(|&hz| {
                if frequencies.len() == 1 {
                    (tone.hz - hz).abs() <= 1e-12 * hz
                } else {
                    tone.hz == hz || tone.hz == hz.next_up() || tone.hz == hz.next_down()
                }
            });
            if let Some(i) = matching {
                if damping == 0. && self.delays[0] == 0. {
                    let (s, c) = tone.phase.sin_cos();
                    return Ok((i, offset, crate::Complex64::new(s, -c) * (0.5 * amplitude)));
                }
            } else if frequencies.len() > 1 {
                return Err(error(format!("SIN frequency {} Hz differs from requested harmonic balance frequencies {frequencies:?}", tone.hz)));
            }
        }
        Err(error(
            "harmonic balance requires undamped single-tone SIN forcing at a requested frequency",
        ))
    }

    pub(crate) fn repeats(&self, start: f64, period: f64) -> bool {
        let repeats = |tone: Tone| super::circuit::whole_cycles(tone.hz.abs() * period);
        let active = start >= self.delays[0];
        match self.shape {
            Shape::Sin {
                amplitude,
                damping,
                tone,
                ..
            } => amplitude == 0. || active && damping == 0. && repeats(tone),
            Shape::Exp { .. } => self.exp_edges().is_none(),
            Shape::Sffm {
                offset,
                amplitude,
                carrier,
                modulation,
                index,
            } => {
                if amplitude == 0. {
                    active || offset == 0.
                } else {
                    active && repeats(carrier) && (index == 0. || repeats(modulation))
                }
            }
            Shape::Am {
                offset,
                envelope,
                amplitude,
                carrier,
                modulation,
            } => {
                let sidebands = [carrier.hz + modulation.hz, carrier.hz - modulation.hz];
                offset == 0. && envelope == 0. && amplitude == 0.
                    || active
                        && (envelope == 0. || repeats(carrier))
                        && (amplitude == 0.
                            || sidebands
                                .iter()
                                .all(|hz| super::circuit::whole_cycles(hz.abs() * period)))
            }
        }
    }

    pub(crate) fn max_frequency(&self) -> f64 {
        match self.shape {
            Shape::Sin { tone, .. } => tone.hz,
            // Upper significant FM sideband (Carson bandwidth).
            Shape::Sffm {
                carrier,
                modulation,
                index,
                ..
            } => carrier.hz.abs() + (index.abs() + 1.) * modulation.hz.abs(),
            Shape::Am {
                carrier,
                modulation,
                ..
            } => carrier.hz + modulation.hz,
            Shape::Exp { .. } => 0.,
        }
    }

    /// Delay and time constant for each nonconstant EXP contribution.
    pub(crate) fn exp_edges(&self) -> Option<[(f64, f64); 2]> {
        let Shape::Exp {
            initial,
            pulsed,
            rise,
            fall,
        } = self.shape
        else {
            return None;
        };
        let [up, down] = self.delays;
        (initial != pulsed && (up != down || rise != fall)).then_some([(up, rise), (down, fall)])
    }

    pub(crate) fn transient_bandwidth(&self) -> f64 {
        match self.shape {
            Shape::Exp { .. } => self
                .exp_edges()
                .map_or(0., |[(_, rise), (_, fall)]| (TAU * rise.min(fall)).recip()),
            Shape::Sin {
                amplitude,
                tone,
                damping,
                ..
            } if amplitude != 0. => tone.hz.max(damping.abs() / TAU),
            Shape::Sin { .. } | Shape::Sffm { amplitude: 0., .. } => 0.,
            Shape::Sffm {
                index: 0., carrier, ..
            } => carrier.hz.abs(),
            Shape::Am {
                envelope: 0.,
                amplitude: 0.,
                ..
            } => 0.,
            Shape::Am {
                amplitude: 0.,
                carrier,
                ..
            } => carrier.hz,
            _ => self.max_frequency(),
        }
    }

    // At most one turning point lies inside a source-limited step.
    // For a damped sine, omega*cos(theta) = damping*sin(theta).
    pub(crate) fn sin_extremum(&self, start: f64, end: f64) -> Option<f64> {
        let Shape::Sin {
            amplitude,
            tone,
            damping,
            ..
        } = self.shape
        else {
            return None;
        };
        let delay = self.delays[0];
        if amplitude == 0. || tone.hz == 0. || end <= delay {
            return None;
        }
        let phase = ((TAU * tone.hz).atan2(damping) - tone.phase) / TAU;
        let middle = start + 0.5 * (end - start);
        let half_cycles = (2. * (tone.hz * (middle - delay) - phase)).round();
        let time = delay + (phase + 0.5 * half_cycles) / tone.hz;
        // Avoid a separate DAE solve a few ulps from an existing sample.
        let margin = (8. * f64::EPSILON * end).min(0.25 * (end - start));
        (time > delay && time - start > margin && end - time > margin).then_some(time)
    }

    pub(crate) fn max_step(&self) -> f64 {
        let rate = match self.shape {
            Shape::Sin { tone, damping, .. } => tone.hz.max(damping.abs()),
            _ => self.max_frequency(),
        };
        (20. * rate).recip()
    }

    pub(crate) fn breaks(&self) -> &[f64] {
        &self.delays
    }

    // AM and SFFM are zero before TD, even for a nonzero starting phase.
    pub(crate) fn onset_jump(&self) -> Option<f64> {
        let td = self.delays[0];
        (td > 0.
            && matches!(self.shape, Shape::Am { .. } | Shape::Sffm { .. })
            && self.sample(td).0 != 0.)
            .then_some(td)
    }

    // The slope at a corner is the right-hand derivative, as for PWL.
    pub(crate) fn sample(&self, time: f64) -> (f64, f64) {
        let t = time - self.delays[0];
        match self.shape {
            Shape::Sin {
                offset,
                amplitude,
                tone,
                damping,
            } => {
                if t < 0. {
                    return (offset + amplitude * tone.phase.sin(), 0.);
                }
                // cos(±pi/2) roundoff at a quadrature onset would turn
                // a smooth extremum into a fictitious slope discontinuity.
                let (s, mut c) = tone.angle(t).sin_cos();
                if t == 0. && tone.phase.abs() % std::f64::consts::PI == std::f64::consts::FRAC_PI_2
                {
                    c = 0.;
                }
                let a = amplitude * (-damping * t).exp();
                (offset + a * s, a * (TAU * tone.hz * c - damping * s))
            }
            Shape::Exp {
                initial,
                pulsed,
                rise,
                fall,
            } => {
                let t2 = time - self.delays[1];
                let amplitude = pulsed - initial;
                if t2 >= 0. {
                    let a = -t / rise;
                    let b = -t2 / fall;
                    // Once both edges exceed half height, subtract their
                    // remaining tails. Both exp_m1 values eventually round to -1.
                    if a < -LN_2 && b < -LN_2 {
                        let (r, f) = (a.exp(), b.exp());
                        if r == 0. && f == 0. {
                            return (initial, 0.);
                        }
                        return (
                            initial + amplitude * (f - r),
                            amplitude * (r / rise - f / fall),
                        );
                    }
                }
                let edge = |t: f64, tau: f64| {
                    if t < 0. {
                        (0., 0.)
                    } else {
                        let e = -t / tau;
                        (-e.exp_m1(), e.exp() / tau)
                    }
                };
                let (u, du) = edge(t, rise);
                let (v, dv) = edge(t2, fall);
                (initial + amplitude * (u - v), amplitude * (du - dv))
            }
            Shape::Sffm {
                offset,
                amplitude,
                carrier,
                index,
                modulation,
            } => {
                if t < 0. {
                    return (0., 0.);
                }
                let (m, dm) = modulation.angle(t).sin_cos();
                let (s, c) = (carrier.angle(t) + index * m).sin_cos();
                (
                    offset + amplitude * s,
                    amplitude * c * TAU * (carrier.hz + index * modulation.hz * dm),
                )
            }
            Shape::Am {
                offset,
                envelope,
                amplitude,
                modulation,
                carrier,
            } => {
                if t < 0. {
                    return (0., 0.);
                }
                let (m, dm) = modulation.angle(t).sin_cos();
                let (s, c) = carrier.angle(t).sin_cos();
                let env = envelope + amplitude * m;
                (
                    offset + env * s,
                    TAU * (env * carrier.hz * c + amplitude * modulation.hz * dm * s),
                )
            }
        }
    }

    pub(crate) fn fingerprint(&self, digest: &mut Digest) {
        match self.shape {
            Shape::Sin {
                offset,
                amplitude,
                tone,
                damping,
            } => {
                digest.word(3);
                digest.numbers(&[offset, amplitude, tone.hz, damping, tone.phase]);
            }
            Shape::Exp {
                initial,
                pulsed,
                rise,
                fall,
            } => {
                digest.word(4);
                digest.numbers(&[initial, pulsed, rise, fall]);
            }
            Shape::Sffm {
                offset,
                amplitude,
                carrier,
                index,
                modulation,
            } => {
                digest.word(5);
                digest.numbers(&[
                    offset,
                    amplitude,
                    carrier.hz,
                    index,
                    modulation.hz,
                    carrier.phase,
                    modulation.phase,
                ]);
            }
            Shape::Am {
                offset,
                envelope,
                amplitude,
                modulation,
                carrier,
            } => {
                digest.word(6);
                digest.numbers(&[
                    offset,
                    envelope,
                    amplitude,
                    modulation.hz,
                    carrier.hz,
                    modulation.phase,
                    carrier.phase,
                ]);
            }
        }
        // Older checkpoints held the phase-shifted source value before TD.
        // Only delayed modulated sources changed their pre-delay law.
        if self.delays[0] > 0. && matches!(self.shape, Shape::Am { .. } | Shape::Sffm { .. }) {
            digest.bytes(b"zero-before-TD");
        }
        digest.numbers(&self.delays);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_spice_str, Simulator};

    #[test]
    fn exp_resolves_the_tail_until_both_edges_underflow() -> Result<()> {
        let wave = AnalyticWaveform::parse("exp", &[-0., 1., 1., 1., 2., 1.], 1., 1000.)?;
        // exp(-t) - exp(-t-1), evaluated with 100 decimal digits. Allow
        // two ULPs for rounding the separate exponentials, even below MIN_POSITIVE.
        for (t, expected) in [
            (50., 1.2192024317354473e-22_f64),
            (709., 7.6915212805591e-309),
        ] {
            let (value, slope) = wave.sample(2. + t);
            assert!(
                value.to_bits().abs_diff(expected.to_bits()) <= 2,
                "{t}: {value}"
            );
            assert!(
                (-slope).to_bits().abs_diff(expected.to_bits()) <= 2,
                "{t}: {slope}"
            );
        }
        let (value, slope) = wave.sample(1000.);
        assert_eq!(value.to_bits(), (-0.0_f64).to_bits());
        assert_eq!(slope, 0.);

        // A faster falling edge leaves a negative tail.
        let fast = AnalyticWaveform::parse("exp", &[0., 1., 1., 1., 2., 0.5], 1., 100.)?;
        let (value, slope) = fast.sample(51.);
        let expected = 1.9287498479639178e-22_f64;
        assert!((-value).to_bits().abs_diff(expected.to_bits()) <= 2);
        assert!(slope.to_bits().abs_diff(expected.to_bits()) <= 2);
        Ok(())
    }

    #[test]
    fn exp_preserves_pre_fall_and_small_argument_bits() -> Result<()> {
        for (rise, fall) in [(0.01, 2.), (2., 0.01), (1024., 1024.)] {
            let (initial, pulsed) = (0., -3.);
            let wave =
                AnalyticWaveform::parse("exp", &[initial, pulsed, 1., rise, 2., fall], 1., 3.)?;
            for time in [
                0.,
                1.,
                1_f64.next_up(),
                1.5,
                2_f64.next_down(),
                2.,
                2_f64.next_up(),
                2.125,
            ] {
                // Original independent edge calculation, including both corners.
                let edge = |dt: f64, tau: f64| {
                    if dt < 0. {
                        (0., 0.)
                    } else {
                        let e = -dt / tau;
                        (-e.exp_m1(), e.exp() / tau)
                    }
                };
                let (u, du) = edge(time - 1., rise);
                let (v, dv) = edge(time - 2., fall);
                let (value, slope) = wave.sample(time);
                assert_eq!(
                    value.to_bits(),
                    (initial + (pulsed - initial) * (u - v)).to_bits()
                );
                assert_eq!(slope.to_bits(), ((pulsed - initial) * (du - dv)).to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn damped_sine_extrema_respect_phase_delay_and_step_endpoints() -> Result<()> {
        // Damping equals angular frequency, so the first maximum is at
        // 45 degrees. Starting at -45 degrees gives a quarter-cycle delay.
        let wave = AnalyticWaveform::parse("sin", &[0., 1., 1., 1., TAU, -45.], 1e-3, 2.)?;
        assert_eq!(wave.sin_extremum(0.749, 0.751), None);
        for t in [1.25, 1.75] {
            assert_eq!(wave.sin_extremum(t - 0.001, t + 0.001), Some(t));
            assert_eq!(wave.sin_extremum(t - 0.001, t), None);
            assert_eq!(wave.sin_extremum(t, t + 0.001), None);
            assert!(wave.sample(t).1.abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn hb_tone_accepts_reciprocal_roundoff() -> Result<()> {
        let period = 1e-9_f64;
        let f0 = 1e9_f64;
        assert_eq!(period.recip(), f0.next_down());
        let sin = AnalyticWaveform::parse("sin", &[0., 1., period.recip()], period, period)?;
        assert_eq!(sin.hb_tone(&[f0])?.2, crate::Complex64::new(0., -0.5));
        assert!(sin.hb_tone(&[f0 * (1. + 1e-9)]).is_err());
        Ok(())
    }

    #[test]
    fn values_and_slopes_match_modulated_and_exponential_sources() {
        let t = 0.25_f64;
        for (kind, args, want) in [
            (
                "sin",
                vec![2., 3., 1., 0.125, 2., 45.],
                2. + 3. * (-0.25_f64).exp(),
            ),
            (
                "exp",
                vec![1., 3., 0.05, 0.1, 0.2, 0.05],
                1. + 2. * ((-1_f64).exp() - (-2_f64).exp()),
            ),
            (
                "sffm",
                vec![2., 3., 4., 0.7, 1., 0.125, 45., 30.],
                2. + 3. * (TAU / 2. + TAU / 12. + 0.7).sin(),
            ),
            (
                "am",
                vec![2., 3., 0.5, 1., 4., 0.125, 45., 30.],
                2. + 3.5 * (TAU / 2. + TAU / 12.).sin(),
            ),
        ] {
            let wave = AnalyticWaveform::parse(kind, &args, 1e-3, 1.).unwrap();
            let (value, slope) = wave.sample(t);
            assert!((value - want).abs() < 1e-12, "{kind}: {value} vs {want}");
            let h = 1e-7;
            let diff = (wave.sample(t + h).0 - wave.sample(t - h).0) / (2. * h);
            assert!((slope - diff).abs() < 1e-7, "{kind}: {slope} vs {diff}");
            assert_eq!(wave.sample(0.).1, 0.);
        }
    }

    #[test]
    fn ngspice47_source_defaults_and_explicit_positions() -> Result<()> {
        let sample = |kind, args: &[f64], t| {
            Ok::<_, crate::api::AmsError>(AnalyticWaveform::parse(kind, args, 0.1, 1.)?.sample(t).0)
        };
        // wrdata samples at an accepted ngspice-47 time, .tran .1 1 0 .00001.
        let t = 1.0005999999999762e-2;
        for (args, expected) in [
            (&[0., 1.][..], 0.3093755016526561),
            (&[0., 1., 7., 0.5, 2.], 0.48187289919139803),
            (&[0., 1., 0., 0.5, 2.], 0.),
            (&[0., 1., 50000.], -0.4256883916720307),
            (&[0., 1., -7., 0.5, 2.], -0.7701109076656472),
            (&[0., 1., 7., 0.5, -2.], 0.7701109076656472),
            (&[0., 1., 7., 0.5, 0.], 0.42625677457178307),
            (&[0., 1., 7., -0.5, 2.], 0.426018054970419),
        ] {
            assert!(
                (sample("sffm", args, t)? - expected).abs() < 1e-12,
                "{args:?}"
            );
        }
        let default = AnalyticWaveform::parse("sffm", &[0., 1.], 0.1, 2.)?;
        assert!((default.sample(t).0 - 0.15643446641832898).abs() < 1e-14);
        for args in [&[0., 1.][..], &[0., 1., 0., 0., 0., 0.]] {
            assert_eq!(sample("exp", args, 0.05)?, 0.);
            assert!((sample("exp", args, 0.15)? - 0.3934693402873666).abs() < 1e-14);
            assert!((sample("exp", args, 0.25)? - 0.3834004995642036).abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn modulated_sources_apply_phase_after_delay() -> Result<()> {
        for (name, args, expected) in [
            (
                "sffm",
                [2., 3., 7., 0.5, 2., 0.25, 90., 30.],
                2. + 3. * (TAU / 12. + 0.5).sin(),
            ),
            ("am", [2., 3., 0.5, 2., 7., 0.25, 90., 30.], 3.75),
        ] {
            let w = AnalyticWaveform::parse(name, &args, 1., 1.)?;
            for t in [0., 0.125, 0.25_f64.next_down()] {
                assert_eq!(w.sample(t), (0., 0.));
            }
            assert!((w.sample(0.25).0 - expected).abs() < 1e-14);
            assert_ne!(w.sample(0.25).1, 0.);
            assert!((w.sample(0.25_f64.next_up()).0 - expected).abs() < 1e-13);
        }
        Ok(())
    }

    #[test]
    fn delayed_voltage_and_current_carriers_are_quiet_until_td() -> Result<()> {
        let deck = parse_spice_str(
            "burst\nVfm fm 0 SFFM(0 1 5 0.5 1 0.25 0 90)\nIam 0 am AM(0 1 0.5 1 5 0.25 0 90)\nRfm fm 0 1\nRam am 0 1\n.tran .01 .3",
            None,
        )?;
        let run = |workers| -> Result<_> {
            let c = unsafe { deck.build_circuit()? };
            let nodes = ["fm", "am"].map(|name| c.node(name).unwrap());
            let mut cfg = deck.transient_config()?;
            cfg.osdi_workers = workers;
            let mut sim = Simulator::new(c, cfg, vec![], true)?;
            let mut trace = vec![];
            loop {
                let values = nodes.map(|node| sim.voltage(node));
                trace.push((sim.time.to_bits(), values.map(f64::to_bits)));
                if sim.time == 0.25 {
                    assert_eq!(values, [1.; 2]);
                    break;
                }
                assert_eq!(values, [0.; 2]);
                sim.step(0.25)?;
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn exp_edges_affect_transient_resolution_only() -> Result<()> {
        for (pulsed, delay, fall, constant) in [
            (0., 3., 0.01, true),
            (1., 1., 0.1, true),
            (1., 1., 0.01, false),
            (1., 3., 0.1, false),
        ] {
            let wave =
                AnalyticWaveform::parse("exp", &[0., pulsed, 1., 0.1, delay, fall], 1., 10.)?;
            assert_eq!(wave.breaks(), &[1., delay]);
            assert_eq!(wave.max_frequency(), 0.);
            assert!(wave.max_step().is_infinite());
            assert_eq!(wave.repeats(0., 1.), constant);
            assert_eq!(wave.exp_edges().is_none(), constant);
            assert_eq!(
                wave.transient_bandwidth(),
                if constant { 0. } else { (TAU * fall).recip() }
            );
        }
        Ok(())
    }

    #[test]
    fn accepted_steps_land_on_all_analytic_corners_exactly() -> Result<()> {
        let deck = parse_spice_str("corners\nI1 0 n EXP(0 1 .123 .1 .329 .2)\nI2 0 n AC 1 SIN(0 1 3 .153)\nV3 f 0 SFFM(0 1 3 1 2 .22)\nV4 a 0 AM(0 1 1 2 3 .251)\nR1 n 0 1\n.tran .13 .5", None)?;
        let circuit = unsafe { deck.build_circuit()? };
        let corners = [0.123, 0.153, 0.22, 0.251, 0.329];
        let mut t = 0.;
        for expected in corners {
            assert_eq!(circuit.next_break(t), Some(expected));
            t = expected;
        }
        assert_eq!(circuit.next_break(t), None);
        // SFFM reaches 3 + (1 + 1) * 2 Hz, AM reaches 3 + 2 Hz.
        assert_eq!(circuit.max_source_frequency(), 7.);
        let mut sim = Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
        assert!(sim.config.max_step <= 1. / (20. * 7.));
        let mut hit = Vec::new();
        while sim.time < 0.5 {
            let end = sim.step(0.5)?.0.end;
            if corners.contains(&end) {
                hit.push(end);
            }
        }
        assert_eq!(hit, corners);
        Ok(())
    }
}
