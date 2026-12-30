//! Timing sensitivity of a stable autonomous switched orbit.
use super::*;
use crate::{
    adjoint::{Event, GuardId},
    Logic,
};

#[derive(Debug)]
pub struct HybridEvent {
    /// Index into the strobe tape's path. Simultaneous complementary contacts
    /// share a single affine crossing and one threshold sample.
    pub index: usize,
    pub time: f64,
    pub before: Vec<f64>,
    pub after: Vec<f64>,
    pub normalization: [f64; 2],
    /// Signed period change per volt of threshold displacement.
    pub threshold_weight: f64,
}

#[derive(Debug)]
pub struct HybridInterval {
    pub start: f64,
    pub end: f64,
    /// Integral of the residual-row PPV for a constant current injection.
    pub gain: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct ThresholdNoise {
    pub guard: GuardId,
    pub rms_v: f64,
    pub bandwidth_hz: f64,
}

struct GridNoise {
    diffusion: PhaseDiffusion,
    white_variance: f64,
    pair_loss: f64,
}

pub struct HybridOrbit {
    section: CellTape,
    coarse: CellTape,
    pub tape: CellTape,
    pub period: f64,
    pub coarse_period: f64,
    pub multipliers: Vec<Complex64>,
    pub p0: Vec<f64>,
    pub border_error: f64,
    pub events: Vec<HybridEvent>,
    pub intervals: Vec<HybridInterval>,
}

impl HybridOrbit {
    pub fn shoot(sim: &Simulator, cfg: Shooting, section: (GuardId, Logic)) -> Result<Self> {
        let (pair, tape) = PeriodicOrbit::event_pair(sim, cfg, Some(section), true)?;
        let [coarse, tape] = tape.unwrap();
        let period = pair.refined.period;
        tape.strobe_circuit()
            .check_lumped_band(period.recip(), period.recip())?;
        let (p0, border_error) = Self::phase_border(&tape, 1e-6)?;
        let (events, intervals) = tape.timing_trace(&p0)?;
        if events.is_empty() {
            return Err(error("missing hybrid guard crossings").into());
        }
        Ok(Self {
            section: pair.refined.tape,
            coarse,
            tape,
            period,
            coarse_period: pair.coarse.period,
            multipliers: pair.refined_multipliers,
            p0,
            border_error,
            events,
            intervals,
        })
    }

    fn phase_border(tape: &CellTape, tolerance: f64) -> Result<(Vec<f64>, f64)> {
        let velocity = tape.period_velocity()?;
        let n = velocity.len();
        // Scale the border to a unit vector. Apply Phi^T directly by tape
        // reversal, retaining the time adjoint through each moving interval.
        let scale = velocity.iter().fold(0_f64, |norm, x| norm.hypot(*x));
        if !scale.is_finite() || scale == 0. {
            return Err(error("singular hybrid phase border").into());
        }
        let unit: Vec<_> = velocity.iter().map(|v| v / scale).collect();
        let mut rhs = vec![0.; n + 1];
        rhs[n] = 1.;
        let solution = gmres(
            &rhs,
            8. * f64::EPSILON * tape.step_count() as f64,
            1e-10,
            |v, out| {
                let Ok(back) = tape.backward(&v[..n], tape.path()) else {
                    out.fill(f64::NAN);
                    return;
                };
                for i in 0..n {
                    out[i] = v[i] - back[i] + v[n] * unit[i];
                }
                out[n] = v.iter().zip(&unit).map(|(a, b)| a * b).sum();
            },
        )?;
        let p0: Vec<_> = solution[..n].iter().map(|v| v / scale).collect();
        let normalization: f64 = p0.iter().zip(&velocity).map(|(p, v)| p * v).sum();
        let border_error = solution[n].abs().max((normalization - 1.).abs());
        if !normalization.is_finite() || border_error > tolerance {
            return Err(error(format!(
                "unresolved hybrid PPV border {border_error:e}, refine the mesh"
            ))
            .into());
        }
        Ok((p0, border_error))
    }

    /// Independent band-limited threshold samples, including the wraparound
    /// separation between the last landing and the next cycle's first.
    pub fn threshold_variance(&self, sources: &[ThresholdNoise]) -> Result<f64> {
        Self::threshold_variance_on(&self.tape, self.period, &self.events, sources)
    }

    fn threshold_variance_on(
        tape: &CellTape,
        period: f64,
        events: &[HybridEvent],
        sources: &[ThresholdNoise],
    ) -> Result<f64> {
        let mut variance = 0.;
        for (i, s) in sources.iter().enumerate() {
            if !(s.rms_v.is_finite()
                && s.rms_v >= 0.
                && s.bandwidth_hz.is_finite()
                && s.bandwidth_hz > 0.)
                || sources[..i].iter().any(|a| a.guard == s.guard)
            {
                return Err(error(
                    "expected one finite threshold RMS and positive bandwidth per guard",
                )
                .into());
            }
            let mut first = None;
            let mut previous = 0.;
            let mut spacing = period;
            for e in events {
                if matches!(&tape.path().events[e.index],Event::Guard{id,..} if id==&s.guard) {
                    if first.is_some() {
                        spacing = spacing.min(e.time - previous);
                    }
                    first.get_or_insert(e.time);
                    previous = e.time;
                    variance += (e.threshold_weight * s.rms_v).powi(2);
                }
            }
            let first =
                first.ok_or_else(|| error("threshold noise guard has no isolated crossing"))?;
            spacing = spacing.min(period - (previous - first));
            if s.bandwidth_hz * spacing < 3. {
                return Err(
                    error("threshold bandwidth times minimum sample spacing must be >= 3").into(),
                );
            }
        }
        if !variance.is_finite() {
            return Err(error("nonfinite threshold variance").into());
        }
        Ok(variance)
    }

    pub fn phase_diffusion(&self, sources: &[ThresholdNoise]) -> Result<PhaseDiffusion> {
        self.diffusion(sources).map(|(total, _)| total)
    }

    /// Long-term phase diffusion and RMS jitter of one return to the
    /// selected section. Only the latter separates adjacent threshold samples.
    pub fn timing_noise(&self, sources: &[ThresholdNoise]) -> Result<(PhaseDiffusion, f64)> {
        let (diffusion, mut variance) = self.diffusion(sources)?;
        if sources.iter().any(|s| s.rms_v > 0.) {
            let rms: Vec<_> = self
                .section
                .path()
                .events
                .iter()
                .map(|event| {
                    sources
                        .iter()
                        .find(|s| matches!(event, Event::Guard { id, .. } if id == &s.guard))
                        .map_or(0., |s| s.rms_v)
                })
                .collect();
            variance += self.section.section_threshold_variance(&rms)?;
        }
        if !variance.is_finite() {
            return Err(error("nonfinite hybrid timing noise").into());
        }
        Ok((diffusion, variance.sqrt()))
    }

    /// White phase noise from the section-to-section transfer. For
    /// x' = A x + B e and dT = h x + d e, the noise gain at z is
    /// d + h (zI - A)^-1 B. Keep the linewidth set by long-term diffusion.
    pub fn phase_noise_level(
        &self,
        diffusion: PhaseDiffusion,
        sources: &[ThresholdNoise],
        hz: f64,
    ) -> Result<f64> {
        let level = diffusion.l_dbc_per_hz(hz)?;
        if hz == 0. {
            return Ok(level);
        }
        let tape = &self.section;
        let n = self.p0.len();
        let mut weights = vec![0.; tape.path().events.len()];
        let (mut h, _) = tape.section_trace(&vec![0.; n], 1., &mut weights)?;
        h.resize(2 * n, 0.);
        let (sin, cos) = (std::f64::consts::TAU * (hz * self.period).fract()).sin_cos();
        // Pack real and imaginary parts. Each reverse pass applies A^T
        // without materializing the full section map.
        let state = gmres(
            &h,
            8. * f64::EPSILON * tape.step_count() as f64,
            1e-10,
            |v, out| {
                let (re, im) = v.split_at(n);
                let (Ok(a), Ok(b)) = (
                    tape.backward(re, tape.path()),
                    tape.backward(im, tape.path()),
                ) else {
                    out.fill(f64::NAN);
                    return;
                };
                for i in 0..n {
                    out[i] = cos * re[i] - sin * im[i] - a[i];
                    out[i + n] = sin * re[i] + cos * im[i] - b[i];
                }
            },
        )?;
        let mut c = 0.;
        for (part, seed) in [(&state[..n], 1.), (&state[n..], 0.)] {
            let (_, intervals) = tape.section_trace(part, seed, &mut weights)?;
            let threshold = tape
                .path()
                .events
                .iter()
                .zip(&weights)
                .map(|(event, w)| {
                    sources
                        .iter()
                        .find(|s| matches!(event, Event::Guard { id, .. } if id == &s.guard))
                        .map_or(0., |s| (w * s.rms_v).powi(2))
                })
                .sum();
            c += Self::grid_diffusion(tape, self.period, &intervals, threshold)?
                .diffusion
                .c;
        }
        if diffusion.c == 0. {
            return Ok(PhaseDiffusion { c, ..diffusion }.l_dbc_per_hz(hz)?);
        }
        Ok(level + 10. * (c.log10() - diffusion.c.log10()))
    }

    fn diffusion(&self, sources: &[ThresholdNoise]) -> Result<(PhaseDiffusion, f64)> {
        let fine = Self::grid_diffusion(
            &self.tape,
            self.period,
            &self.intervals,
            self.threshold_variance(sources)?,
        )?;
        // Closing the section on both grids only checks the period. A fast
        // noise path can be invisible in the orbit, so independently solve
        // the coarse adjoint when (and only when) noise is requested.
        // Only the fine PPV is published. Allow the comparison grid a
        // larger border defect, still well below the diffusion tolerance.
        let (p0, _) = Self::phase_border(&self.coarse, 1e-5)?;
        let (events, intervals) = self.coarse.timing_trace(&p0)?;
        let variance =
            Self::threshold_variance_on(&self.coarse, self.coarse_period, &events, sources)?;
        let coarse = Self::grid_diffusion(&self.coarse, self.coarse_period, &intervals, variance)?;
        let (a, b) = (coarse.diffusion.c, fine.diffusion.c);
        // Limit the change in noise power to 3% (about 0.13 dB).
        // The symmetric test also covers zero on either or both meshes.
        const RTOL: f64 = 0.03;
        if (a - b).abs() > RTOL * a.abs().max(b.abs()) {
            return Err(error(format!(
                "hybrid timing diffusion disagrees on refined mesh ({a:e} vs {b:e} s), reduce the .tran maximum step"
            )).into());
        }
        // Both grids can share the same short last interval at a guard.
        // Also estimate the variance missed by treating the noise gain as
        // constant within a step. For a linear gain of slope m, the loss
        // is m²h³/12 per step vs m²h³/2 per overlapping pair on a uniform grid.
        if !fine.pair_loss.is_finite() || fine.pair_loss / 6. > RTOL * fine.white_variance {
            return Err(error(format!(
                "hybrid timing diffusion unresolved within steps ({a:e} vs {b:e} s), reduce the .tran maximum step"
            )).into());
        }
        Ok((fine.diffusion, fine.white_variance))
    }

    // Retain the original summation order for c. Accumulate device
    // noise separately to avoid subtracting nearly equal variances.
    fn grid_diffusion(
        tape: &CellTape,
        period: f64,
        intervals: &[HybridInterval],
        mut variance: f64,
    ) -> Result<GridNoise> {
        let mut white = 0.;
        let mut pair_loss = 0.;
        let mut previous: Option<(f64, f64)> = None;
        tape.visit_timing_intervals(intervals, |c, t, x, interval, first| {
            let h = interval.end - interval.start;
            let power = c.phase_noise_power(t, x, &interval.gain)? / (2. * h);
            // Merging two adjacent bins loses w*h/(w+h) times the squared
            // difference of their RMS gains. Never average across a jump.
            if let Some((w, p)) = previous.filter(|_| !first) {
                let span = w + h;
                pair_loss += ((p * (h / span)).sqrt() - (power * (w / span)).sqrt()).powi(2);
            }
            previous = Some((h, power));
            variance += power;
            white += power;
            Ok(())
        })?;
        let circuit = tape.strobe_circuit();
        let f0 = period.recip();
        let order = circuit.shooting_noise_order(f0, 0., intervals.len())?;
        let em = circuit.lumped_phase_power(f0, 0., order, |k, row| {
            let mut sum = crate::complex::ComplexSum::default();
            let start = intervals[0].start;
            for step in intervals {
                let mid = 0.5 * (step.start + step.end) - start;
                let theta = -std::f64::consts::TAU * k as f64 * f0 * mid;
                let (s, c) = theta.sin_cos();
                sum.add(Complex64::new(c, s) * step.gain[row.0]);
            }
            sum.value() * f0
        })?;
        let c = variance / period + 0.5 * em;
        if !c.is_finite() {
            return Err(error("nonfinite hybrid phase diffusion").into());
        }
        let white_variance = (white / period + 0.5 * em) * period;
        Ok(GridNoise {
            diffusion: PhaseDiffusion { c, f0_hz: f0 },
            white_variance,
            pair_loss,
        })
    }
}
