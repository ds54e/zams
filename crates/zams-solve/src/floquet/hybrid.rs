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

pub struct HybridOrbit {
    section: CellTape,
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
        let tape = tape.unwrap();
        let period = pair.refined.period;
        tape.strobe_circuit()
            .check_lumped_band(period.recip(), period.recip())?;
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
        if !normalization.is_finite() || border_error > 1e-6 {
            return Err(error(format!(
                "unresolved hybrid PPV border {border_error:e}, refine the mesh"
            ))
            .into());
        }
        let (events, intervals) = tape.timing_trace(&p0)?;
        if events.is_empty() {
            return Err(error("missing hybrid guard crossings").into());
        }
        Ok(Self {
            section: pair.refined.tape,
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

    /// Independent band-limited threshold samples, including the wraparound
    /// separation between the last landing and the next cycle's first.
    pub fn threshold_variance(&self, sources: &[ThresholdNoise]) -> Result<f64> {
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
            let mut spacing = self.period;
            for e in &self.events {
                if matches!(&self.tape.path().events[e.index],Event::Guard{id,..} if id==&s.guard) {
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
            spacing = spacing.min(self.period - (previous - first));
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
        self.diffusion(self.threshold_variance(sources)?)
            .map(|(total, _)| total)
    }

    /// Long-term phase diffusion and RMS jitter of one return to the
    /// selected section. Only the latter separates adjacent threshold samples.
    pub fn timing_noise(&self, sources: &[ThresholdNoise]) -> Result<(PhaseDiffusion, f64)> {
        let (diffusion, mut variance) = self.diffusion(self.threshold_variance(sources)?)?;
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

    // Retain the original summation order for c. Accumulate device
    // noise separately to avoid subtracting nearly equal variances.
    fn diffusion(&self, mut variance: f64) -> Result<(PhaseDiffusion, f64)> {
        let mut white = 0.;
        self.tape
            .visit_timing_intervals(&self.intervals, |c, t, x, interval| {
                let power = c.phase_noise_power(t, x, &interval.gain)?
                    / (2. * (interval.end - interval.start));
                variance += power;
                white += power;
                Ok(())
            })?;
        let circuit = self.tape.strobe_circuit();
        let f0 = self.period.recip();
        let order = circuit.shooting_noise_order(f0, 0., self.intervals.len())?;
        let em = circuit.lumped_phase_power(f0, 0., order, |k, row| {
            let mut sum = crate::complex::ComplexSum::default();
            let start = self.intervals[0].start;
            for step in &self.intervals {
                let mid = 0.5 * (step.start + step.end) - start;
                let theta = -std::f64::consts::TAU * k as f64 * f0 * mid;
                let (s, c) = theta.sin_cos();
                sum.add(Complex64::new(c, s) * step.gain[row.0]);
            }
            sum.value() * f0
        })?;
        let c = variance / self.period + 0.5 * em;
        if !c.is_finite() {
            return Err(error("nonfinite hybrid phase diffusion").into());
        }
        let white_variance = (white / self.period + 0.5 * em) * self.period;
        Ok((PhaseDiffusion { c, f0_hz: f0 }, white_variance))
    }
}
