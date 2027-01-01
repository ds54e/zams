//! Independent source sampling. Frequencies are in Hz and deck phases in degrees.
use crate::detmath;
use crate::{error, fingerprint::Digest, Complex64, Result, Source};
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
        phase_sin: f64,
        extremum_phase: f64,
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

impl Shape {
    // Both constants are independent of drive scaling. Rebuild them when
    // differentiating a drive, since that changes the phase.
    fn sin(offset: f64, amplitude: f64, tone: Tone, damping: f64) -> Self {
        Self::Sin {
            offset,
            amplitude,
            tone,
            damping,
            phase_sin: detmath::sin(tone.phase),
            extremum_phase: (detmath::atan2(TAU * tone.hz, damping) - tone.phase) / TAU,
        }
    }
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
        let Some((name, max)) = [("sin", 6), ("exp", 6), ("sffm", 8), ("am", 8)]
            .into_iter()
            .find(|(kind, _)| name.eq_ignore_ascii_case(kind))
        else {
            return Err(error(format!(
                "unknown analytic source {}",
                name.to_ascii_lowercase()
            )));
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
                (Shape::sin(a, b, tone, arg(4, 0.)), delay, delay)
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

    /// High level for supply domains and swing references. Use the specified
    /// EXP levels and the AM envelope, independent of the simulation window.
    /// A growing sinusoid has no finite full-swing reference.
    pub fn high_level(&self) -> Option<f64> {
        self.levels().map(|(_, high)| high)
    }

    pub(crate) fn levels(&self) -> Option<(f64, f64)> {
        let bounds = |base: f64, span: f64| (base - span, base + span);
        let (low, high) = match self.shape {
            Shape::Sin {
                offset,
                amplitude,
                damping,
                ..
            } => {
                if damping < 0. && amplitude != 0. {
                    return None;
                }
                bounds(offset, amplitude.abs())
            }
            Shape::Exp {
                initial, pulsed, ..
            } => (initial.min(pulsed), initial.max(pulsed)),
            Shape::Sffm {
                offset,
                amplitude,
                carrier,
                ..
            } => {
                if carrier.hz == 0. {
                    bounds(self.sample(self.delays[0]).0, 0.)
                } else {
                    bounds(offset, amplitude.abs())
                }
            }
            Shape::Am {
                offset,
                envelope,
                amplitude,
                modulation,
                carrier,
            } => {
                let (base, swing) = if modulation.hz == 0. {
                    (envelope + amplitude * detmath::sin(modulation.phase), 0.)
                } else {
                    (envelope, amplitude.abs())
                };
                if carrier.hz == 0. {
                    let s = detmath::sin(carrier.phase);
                    bounds(offset + base * s, swing * s.abs())
                } else {
                    bounds(offset, base.abs() + swing)
                }
            }
        };
        let initial = self.sample(0.).0;
        (low.is_finite() && high.is_finite()).then_some((low.min(initial), high.max(initial)))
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

    /// Right curvature of an EXP drive, including at the first sample.
    pub(crate) fn exp_curvature(&self, time: f64) -> Option<f64> {
        let Shape::Exp {
            initial,
            pulsed,
            rise,
            fall,
        } = self.shape
        else {
            return None;
        };
        let tail = |delay: f64, tau: f64| {
            if time < delay {
                0.
            } else {
                detmath::exp((delay - time) / tau) / tau / tau
            }
        };
        Some((pulsed - initial) * (tail(self.delays[1], fall) - tail(self.delays[0], rise)))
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
        tone.phase += detmath::atan2(omega, -damping);
        Some(Self {
            shape: Shape::sin(
                0.,
                amplitude * detmath::hypot(omega, damping),
                tone,
                damping,
            ),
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
            ..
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
                    let (s, c) = detmath::sin_cos(tone.phase);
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

    // Square root of the normalized curvature bound at a launch time.
    // An exponential edge contributes only after its own delay and decays
    // independently of the other edge, including across long plateaus.
    pub(crate) fn interpolation_rate(&self, time: f64) -> f64 {
        if time < self.delays[0] {
            return 0.;
        }
        if let Some(edges) = self.exp_edges() {
            return edges
                .into_iter()
                .filter(|&(start, _)| start <= time)
                .map(|(start, tau)| detmath::exp(-0.5 * ((time - start) / tau)) / tau)
                .sum();
        }
        if let Shape::Sin {
            amplitude,
            tone,
            damping,
            ..
        } = self.shape
        {
            if amplitude == 0. {
                return 0.;
            }
            let omega = TAU * tone.hz;
            return detmath::sqrt(omega * omega + damping * damping)
                * detmath::exp(-0.5 * damping.max(0.) * (time - self.delays[0]));
        }
        TAU * self.transient_bandwidth(f64::INFINITY)
    }

    pub(crate) fn transient_bandwidth(&self, stop: f64) -> f64 {
        if self.delays[0] >= stop {
            return 0.;
        }
        match self.shape {
            Shape::Exp { .. } => self.exp_edges().map_or(0., |[(_, rise), (end, fall)]| {
                let tau = if end < stop { rise.min(fall) } else { rise };
                (TAU * tau).recip()
            }),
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
            extremum_phase: phase,
            ..
        } = self.shape
        else {
            return None;
        };
        let delay = self.delays[0];
        if amplitude == 0. || tone.hz == 0. || end <= delay {
            return None;
        }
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
                phase_sin,
                ..
            } => {
                if t < 0. {
                    return (offset + amplitude * phase_sin, 0.);
                }
                // cos(±pi/2) roundoff at a quadrature onset would turn
                // a smooth extremum into a fictitious slope discontinuity.
                let (s, mut c) = detmath::sin_cos(tone.angle(t));
                if t == 0. && tone.phase.abs() % std::f64::consts::PI == std::f64::consts::FRAC_PI_2
                {
                    c = 0.;
                }
                let a = if damping == 0. && t.is_finite() {
                    amplitude
                } else {
                    amplitude * detmath::exp(-damping * t)
                };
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
                        let (r, f) = (detmath::exp(a), detmath::exp(b));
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
                        (-detmath::expm1(e), detmath::exp(e) / tau)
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
                let (m, dm) = detmath::sin_cos(modulation.angle(t));
                let (s, c) = detmath::sin_cos(carrier.angle(t) + index * m);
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
                let (m, dm) = detmath::sin_cos(modulation.angle(t));
                let (s, c) = detmath::sin_cos(carrier.angle(t));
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
                ..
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

impl Source {
    // Validate raw PWL sources once, including knots outside the requested
    // window. The cursor always points past the last knot reached so far.
    fn sampler(&self) -> Result<impl FnMut(f64) -> Result<f64> + '_> {
        if matches!(self, Self::Pulse(p) if !p.valid())
            || matches!(self, Self::Dc(v) if !v.is_finite())
        {
            return Err(error("invalid waveform source"));
        }
        if let Self::Pwl(points) = self {
            let mut last = 0.;
            if points.is_empty() {
                return Err(error("empty PWL"));
            }
            for &(t, v) in points {
                if !t.is_finite() || t < last || !v.is_finite() {
                    return Err(error(
                        "expected finite, nonnegative, nondecreasing PWL times and finite levels",
                    ));
                }
                last = t;
            }
        }
        let mut next = 0;
        Ok(move |t: f64| {
            if !t.is_finite() {
                return Err(error("non-finite sample time"));
            }
            let value = if let Self::Pwl(p) = self {
                while next < p.len() && p[next].0 <= t {
                    next += 1;
                }
                let (left, right) = p.split_at(next);
                match (left.last(), right.first()) {
                    (None, _) => p[0].1,
                    // Search only on a rewind. Leave the forward cursor intact.
                    (Some(&(a, _)), _) if t < a => crate::circuit::pwl_value(left, t),
                    (Some(&(_, v)), None) => v,
                    (Some(&(a, v)), Some(&(b, w))) => {
                        // Keep pwl_value's arithmetic order and signed-zero rules.
                        if t == a || v.to_bits() == w.to_bits() {
                            v
                        } else {
                            v + (w - v) * ((t - a) / (b - a))
                        }
                    }
                }
            } else {
                self.value(t)
            };
            if !value.is_finite() {
                return Err(error("non-finite waveform sample"));
            }
            Ok(value)
        })
    }

    /// Sample finite times into caller storage. Ordered PWL queries take a
    /// single forward pass. As in [Self::value], the last coincident knot wins
    /// and the endpoints are held outside the table. Discard output on error.
    pub fn resample_into(&self, times: &[f64], values: &mut [f64]) -> Result<()> {
        if times.len() != values.len() {
            return Err(error("waveform output length differs from time grid"));
        }
        let mut sample = self.sampler()?;
        for (&t, value) in times.iter().zip(values) {
            *value = sample(t)?;
        }
        Ok(())
    }

    /// Prepare a radix-two FFT input in place, without a time or sample
    /// buffer. Entry i is the value at start + i * step seconds multiplied
    /// by `window[i]`, with zero imaginary part. Discard output on error.
    pub fn prepare_fft_input(
        &self,
        start: f64,
        step: f64,
        window: &[f64],
        bins: &mut [Complex64],
    ) -> Result<()> {
        let n = bins.len();
        if n < 2 || !n.is_power_of_two() || window.len() != n || !step.is_finite() || step <= 0. {
            return Err(error("invalid FFT grid or window length"));
        }
        let mut sample = self.sampler()?;
        let mut last = f64::NEG_INFINITY;
        for (i, (z, &weight)) in bins.iter_mut().zip(window).enumerate() {
            let t = start + i as f64 * step;
            let v = sample(t)? * weight;
            if t <= last || !v.is_finite() {
                return Err(error("invalid FFT interval or windowed sample"));
            }
            *z = Complex64::new(v, 0.);
            last = t;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_spice_str, Simulator};

    #[test]
    fn high_levels_use_the_active_waveform_and_signed_offsets() -> Result<()> {
        let high = |kind, params: &[f64]| {
            AnalyticWaveform::parse(kind, params, 0.01, 1.).map(|w| w.high_level())
        };
        assert_eq!(high("sin", &[-1., -2., 1., 0., 0., 90.])?, Some(1.));
        assert_eq!(high("sin", &[0., 1., 1., 0., -1.])?, None);
        assert_eq!(high("exp", &[2., 0.])?, Some(2.));
        assert_eq!(high("sffm", &[1., -2., 10., 1., 1., 3.])?, Some(3.));
        assert_eq!(high("sffm", &[1., 2., 0.])?, Some(1.));
        assert_eq!(high("am", &[-1., -2., -3.])?, Some(4.));
        assert_eq!(high("am", &[1., 2., 3., 0., 1.])?, Some(3.));
        assert_eq!(high("am", &[1., 2., 3., 1., 0.])?, Some(1.));
        Ok(())
    }

    #[test]
    fn sine_constants_follow_derivative_and_drive_scaling() -> Result<()> {
        for damping in [-0., 0.125] {
            let w = AnalyticWaveform::parse("sin", &[0.2, 0.5, 3., 1., damping, -23.], 0.1, 2.)?;
            for mut wave in [w.sine_derivative().unwrap(), w] {
                assert!(wave.scale_drive(-2.));
                let Shape::Sin {
                    offset,
                    amplitude,
                    tone,
                    ..
                } = wave.shape
                else {
                    unreachable!()
                };
                let held = offset + amplitude * detmath::sin(tone.phase);
                assert_eq!(wave.sample(0.).0.to_bits(), held.to_bits());
                let phase = (detmath::atan2(TAU * tone.hz, damping) - tone.phase) / TAU;
                let peak = 1. + (phase + 0.5) / tone.hz;
                assert_eq!(wave.sin_extremum(peak - 0.01, peak + 0.01), Some(peak));
                for t in [1., 1_f64.next_up(), peak, 1.75] {
                    let dt = t - 1.;
                    let (s, c) = detmath::sin_cos(tone.angle(dt));
                    let a = amplitude * detmath::exp(-damping * dt);
                    let (value, slope) = wave.sample(t);
                    assert_eq!(value.to_bits(), (offset + a * s).to_bits());
                    assert_eq!(
                        slope.to_bits(),
                        (a * (TAU * tone.hz * c - damping * s)).to_bits()
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn waveform_window_preserves_scalar_fft_bits() -> Result<()> {
        let step = 1. / 256.;
        let wave = Source::Analytic(AnalyticWaveform::parse("SIN", &[0., 2., 7.], step, 1.)?);
        let weights =
            std::array::from_fn::<_, 256, _>(|i| 0.5 - 0.5 * detmath::cos(TAU * i as f64 * step));
        let mut bins = [Complex64::default(); 256];
        wave.prepare_fft_input(0., step, &weights, &mut bins)?;
        let mut scalar = std::array::from_fn::<_, 256, _>(|i| {
            Complex64::new(wave.value(i as f64 * step) * weights[i], 0.)
        });
        crate::circuit::fft(&mut scalar, false);
        crate::circuit::fft(&mut bins, false);
        for (z, expected) in bins.iter().zip(scalar) {
            assert_eq!(z.re.to_bits(), expected.re.to_bits());
            assert_eq!(z.im.to_bits(), expected.im.to_bits());
        }
        assert!(bins[7].re.abs() < 1e-11 && (bins[7].im + 0.5).abs() < 1e-11);
        Ok(())
    }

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
                        (-detmath::expm1(e), detmath::exp(e) / tau)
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
                2. + 3. * detmath::exp(-0.25),
            ),
            (
                "exp",
                vec![1., 3., 0.05, 0.1, 0.2, 0.05],
                1. + 2. * (detmath::exp(-1.) - detmath::exp(-2.)),
            ),
            (
                "sffm",
                vec![2., 3., 4., 0.7, 1., 0.125, 45., 30.],
                2. + 3. * detmath::sin(TAU / 2. + TAU / 12. + 0.7),
            ),
            (
                "am",
                vec![2., 3., 0.5, 1., 4., 0.125, 45., 30.],
                2. + 3.5 * detmath::sin(TAU / 2. + TAU / 12.),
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
        for args in [&[0., 1.][..], &[0., 1., 0., 0., 0., 0.], &[0., 1., 0., 0.1]] {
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
                2. + 3. * detmath::sin(TAU / 12. + 0.5),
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
                wave.transient_bandwidth(10.),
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
