//! Fourier projection of independent sources onto the requested phase axes.
use super::{error, phase, Circuit, HbInputDiagnostic, Result, Source, Spectrum, GROUND, Z};
use crate::PulseWaveform;
use std::f64::consts::{PI, TAU};

fn duty(p: &PulseWaveform) -> f64 {
    (p.width + 0.5 * (p.rise + p.fall)) / p.period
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
    let (rise, fall) = (sinc(p.rise), sinc(p.fall));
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

impl Circuit {
    // Each axis holds positive orders starting at one. Keep SIN-only
    // circuits at one block per axis, independent of the truncation order.
    pub(super) fn hb_drives<const N: usize>(
        &self,
        frequencies: [f64; N],
        orders: [usize; N],
    ) -> Result<(Vec<f64>, [Spectrum; N])> {
        self.hb_validate_devices()?;
        if self.core.sources.is_empty() {
            return Err(HbInputDiagnostic::EmptyExcitation.error(
                "driven harmonic balance requires a SIN or PULSE excitation, but the circuit has no sources",
            ));
        }
        let mut bias = Vec::with_capacity(self.core.sources.len());
        let dim = self.core.init.len();
        let mut drives = std::array::from_fn(|_| vec![vec![Z::default(); dim]]);
        let mut assigned = [None; N];
        for (p, n, source) in &self.core.sources {
            let (axis, dc, fundamental, hz) = match source {
                Source::Dc(v) => (0, *v, Z::default(), 0.),
                Source::Analytic(w) => {
                    let (i, dc, tone) = w.hb_tone(&frequencies)?;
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
                    drives[i].resize_with(orders[i], || vec![Z::default(); dim]);
                    (i, w.lo + (w.hi - w.lo) * duty(w), pulse_harmonic(w, 1), hz)
                }
                _ => {
                    return Err(error(
                        "harmonic balance requires DC, single-tone SIN or periodic PULSE sources",
                    ))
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
            let stamp = |block: &mut [Z], tone: Z| {
                for (row, sign) in rows {
                    if row != GROUND {
                        block[row.0] += tone * sign;
                    }
                }
            };
            stamp(&mut drives[axis][0], fundamental);
            if let Source::Pulse(w) = source {
                for (j, block) in drives[axis].iter_mut().enumerate().skip(1) {
                    stamp(block, pulse_harmonic(w, j + 1));
                }
            }
        }
        let mut coefficients = drives.iter().flatten().flatten();
        if coefficients.clone().any(|z| !z.is_finite()) {
            return Err(error("non-finite harmonic drive"));
        }
        if coefficients.all(|z| *z == Z::default()) {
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
