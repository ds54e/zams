//! Collect flow integrals only on continuous steps. Jump partials are
//! point evaluations and cannot be assigned a white-noise bandwidth.
use super::*;
use crate::floquet::{HybridEvent, HybridInterval};

pub(super) enum Timing<'a> {
    Phase(&'a mut PhaseTrace),
    Section {
        time_seed: f64,
        weights: &'a mut [f64],
        trace: Option<&'a mut PhaseTrace>,
    },
}

#[derive(Default)]
pub(super) struct PhaseTrace {
    events: Vec<HybridEvent>,
    intervals: Vec<HybridInterval>,
    post: Option<(Vec<f64>, f64)>,
}

impl PhaseTrace {
    pub(super) fn outgoing(&mut self, segment: &Segment, p: &[f64]) -> Result<()> {
        let step = segment.steps.first().ok_or(CellError::SingularProjection)?;
        let h = step.end.t - segment.start.t;
        // Right derivative of the first smooth interpolant after projection.
        let rate = p
            .iter()
            .enumerate()
            .map(|(i, w)| {
                let a = segment.start.x[i];
                let chord = step.end.x[i] - a;
                let dx = if let Some(mid) = step.middle() {
                    let u = step.fraction;
                    ((mid.x[i] - a) / u - u * chord) / (1. - u)
                } else {
                    chord
                };
                w * (dx / h)
            })
            .sum();
        self.post = Some((p.to_vec(), rate));
        Ok(())
    }

    pub(super) fn incoming(
        &mut self,
        guard: &Guard,
        end: &Point,
        p: &[f64],
        velocity: &[f64],
        multiplier: f64,
    ) -> Result<()> {
        let (after, right) = self
            .post
            .take()
            .ok_or(CellError::PathChanged(guard.event))?;
        let left = dot(p, velocity);
        if !multiplier.is_finite()
            || [left, right]
                .iter()
                .any(|v| !v.is_finite() || (v - 1.).abs() > 1e-3)
        {
            return Err(error(format!(
                "unresolved saltation normalization at event {} ({left:e}, {right:e})",
                guard.event
            ))
            .into());
        }
        self.events.push(HybridEvent {
            index: guard.event,
            time: end.t,
            before: p.to_vec(),
            after,
            normalization: [left, right],
            threshold_weight: -multiplier,
        });
        Ok(())
    }

    pub(super) fn interval(
        &mut self,
        start: &Point,
        step: &Step,
        weights: &[(Vec<f64>, Vec<f64>)],
    ) -> Result<()> {
        let mut gain = vec![0.; start.x.len()];
        for (flow, _) in weights {
            for (v, w) in gain.iter_mut().zip(flow) {
                *v -= w;
            }
        }
        if !gain.iter().all(|v| v.is_finite()) {
            return Err(error("nonfinite hybrid PPV").into());
        }
        self.intervals.push(HybridInterval {
            start: start.t,
            end: step.end.t,
            gain,
        });
        Ok(())
    }
}

impl CellTape {
    pub(crate) fn interior_strobe(&self) -> Result<f64> {
        let steps = &self.segments[0].steps;
        if steps.len() < 3 {
            return Err(error("unresolved smooth interval after section").into());
        }
        Ok(steps[steps.len() / 2 - 1].end.t)
    }

    pub(crate) fn period_velocity(&self) -> Result<Vec<f64>> {
        let segment = self.segments.last().unwrap();
        let mut steps = segment.steps.iter().rev();
        let mut step = steps.next().ok_or(CellError::SingularProjection)?.clone();
        step.moving_end = true;
        let start = steps.next().map_or(&segment.start, |s| &s.end);
        let points: Vec<_> = std::iter::once(start)
            .chain(step.middle())
            .chain([&step.end])
            .collect();
        let (biases, stages) = linearize_step(
            &segment.circuit,
            &points,
            &step,
            step.end.t - start.t,
            |m| m,
        )?;
        endpoint_velocity(&biases, &stages, &mut vec![0.; start.x.len()])
    }

    pub(crate) fn timing_trace(
        &self,
        p: &[f64],
    ) -> Result<(Vec<HybridEvent>, Vec<HybridInterval>)> {
        let mut trace = PhaseTrace::default();
        self.reverse_with_pool(
            p,
            self.path(),
            &mut |_, _, _, _| Ok(()),
            None,
            Some(&mut Timing::Phase(&mut trace)),
            &mut AdjointPool::new(self.workers),
        )?;
        trace.events.reverse();
        trace.intervals.reverse();
        Ok((trace.events, trace.intervals))
    }

    /// Pull back a linear combination of landing time and landed state.
    /// Unlike the phase trace, this section adjoint has no unit normalization.
    pub(crate) fn section_trace(
        &self,
        state: &[f64],
        time_seed: f64,
        weights: &mut [f64],
    ) -> Result<(Vec<f64>, Vec<HybridInterval>)> {
        let mut trace = PhaseTrace::default();
        let initial = self.reverse_with_pool(
            state,
            self.path(),
            &mut |_, _, _, _| Ok(()),
            None,
            Some(&mut Timing::Section {
                time_seed,
                weights,
                trace: Some(&mut trace),
            }),
            &mut AdjointPool::new(self.workers),
        )?;
        trace.intervals.reverse();
        Ok((initial, trace.intervals))
    }

    /// Reverse the return time once, then the state dependence of that
    /// return time through earlier, independent section-to-section tapes.
    /// For x' = A x + B e and dT = h x + d e, the noise weights are
    /// d, h B, h A B, ... . Square each before summing across cycles.
    pub(crate) fn section_threshold_variance(&self, rms: &[f64]) -> Result<f64> {
        let mut pool = AdjointPool::new(self.workers);
        let mut state = vec![0.; self.segments[0].start.x.len()];
        let mut variance = 0.;
        let mut initial_norm = 0.;
        let mut weights = vec![0.; self.path.events.len()];
        for lag in 0..1024 {
            state = self.reverse_with_pool(
                &state,
                self.path(),
                &mut |_, _, _, _| Ok(()),
                None,
                Some(&mut Timing::Section {
                    time_seed: f64::from(lag == 0),
                    weights: &mut weights,
                    trace: None,
                }),
                &mut pool,
            )?;
            for (w, sigma) in weights.iter().zip(rms) {
                variance += (w * sigma).powi(2);
            }
            if !variance.is_finite() {
                return Err(error("nonfinite threshold period variance").into());
            }
            // Test the whole adjoint, since a single zero noise projection
            // can be followed by nonzero ones in a multi-state oscillator.
            let norm = state.iter().fold(0_f64, |a, v| a.max(v.abs()));
            if lag == 0 {
                initial_norm = norm;
            }
            if norm <= 1e-10 * initial_norm {
                return Ok(variance);
            }
        }
        Err(error("threshold period variance did not converge").into())
    }

    /// Visit each smooth interval with the actual switch word and frozen
    /// noise bias. A jump has no duration and receives no flow weight.
    pub(crate) fn visit_timing_intervals(
        &self,
        intervals: &[HybridInterval],
        mut visit: impl FnMut(&Circuit, f64, &[f64], &HybridInterval, bool) -> crate::Result<()>,
    ) -> Result<()> {
        let mut intervals = intervals.iter();
        for segment in &self.segments {
            let c = &segment.circuit;
            c.require_white_declarations("hybrid phase diffusion", true)?;
            for (i, step) in segment.steps.iter().enumerate() {
                if let Some(g) = &step.guard {
                    let p = &step.end;
                    let sources = c.periodic_model_noise(p.t, &p.x, false)?;
                    c.check_white_guard(p.t, &p.x, &g.normal, &sources)?;
                }
                let interval = intervals
                    .next()
                    .ok_or_else(|| error("missing hybrid PPV interval"))?;
                let bias = step.middle().unwrap_or(&step.end);
                visit(c, bias.t, &bias.x, interval, i == 0)?;
            }
        }
        Ok(())
    }

    pub(crate) fn strobe_circuit(&self) -> &Circuit {
        &self.segments[0].circuit
    }
}
