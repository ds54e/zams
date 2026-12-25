//! Single-pass current moments on the accepted dense trajectory.
use crate::{voltage, Circuit, DenseStep, Node, Quadratic, Simulator, GROUND};

#[derive(Debug, Clone, Copy)]
pub struct WireTrace {
    p: Node,
    n: Node,
    current: (Node, Node, f64),
    integral: f64,
    square: f64,
    pub peak: f64,
    pub peak_time: f64,
    pub drop_v: f64,
    /// Estimated current uncertainty from subtracting nearly equal voltages.
    pub cancellation_a: f64,
}
impl Circuit {
    /// Input order is extraction order, including parallel resistors.
    pub fn wire_traces(&self, edges: &[(Node, Node, f64)]) -> Vec<WireTrace> {
        let rows = self.stiff_currents();
        edges
            .iter()
            .map(|&(p, n, r)| {
                let current = match rows.get(&(p, n, r.to_bits())) {
                    Some(&i) => (i, GROUND, 1.),
                    None if r > 0. && p != n => (p, n, r.recip()),
                    // An ideal short has no measured current.
                    None => (GROUND, GROUND, f64::NAN),
                };
                WireTrace {
                    p,
                    n,
                    current,
                    integral: 0.,
                    square: 0.,
                    peak: 0.,
                    peak_time: 0.,
                    drop_v: 0.,
                    cancellation_a: 0.,
                }
            })
            .collect()
    }
}
impl Simulator {
    /// Land on sinusoidal drive extrema before interpolating wire
    /// currents. The periodic step cap brackets at most one per source.
    pub fn emir_step_limit(&self, stop: f64) -> f64 {
        let end = stop.min(self.time + self.circuit.max_source_step());
        self.circuit
            .source_extrema(self.time, end)
            .fold(stop, f64::min)
    }

    /// Dense samples can miss a nonlinear current spike between steps.
    /// Even with DC sources, stored charge can drive a transient.
    pub fn emir_time_resolved(&self) -> bool {
        !self.circuit.traits().nonlinear()
            && !self.circuit.has_opaque_time_law()
            && self
                .circuit
                .exp_step_limit(self.time)
                .min(self.circuit.max_source_step())
                >= self.config.min_step.max(self.time.next_up() - self.time)
    }
}
fn peak(q: Quadratic, endpoint: f64) -> f64 {
    let u = -0.5 * q.b / q.a;
    let mut m = q.c.abs().max(endpoint.abs());
    if u > 0. && u < 1. {
        m = m.max(q.at(u).abs());
    }
    m
}
/// Maximum absolute voltage between two rows, including a possible right limit.
pub fn peak_voltage(step: &DenseStep, right: &[f64], p: Node, n: Node) -> f64 {
    let v = |x: &[f64]| voltage(x, p) - voltage(x, n);
    peak(step.sample_polynomial(v), v(&step.last)).max(v(right).abs())
}
impl WireTrace {
    /// Roundoff in a single current sample due to voltage cancellation.
    pub fn current_roundoff(&self, x: &[f64]) -> f64 {
        let (p, n, g) = self.current;
        let (a, b) = (voltage(x, p), voltage(x, n));
        // When the drop is smaller than both potentials, the rounding
        // scale is set by the operands. A direct current row has b = 0.
        if (a - b).abs() < a.abs().min(b.abs()) {
            (f64::EPSILON * a.abs() + f64::EPSILON * b.abs()) * g.abs()
        } else {
            0.
        }
    }

    pub fn dc(&self, x: &[f64], pad: Node) -> (f64, f64) {
        let (p, n, g) = self.current;
        let drop = |i| (voltage(x, pad) - voltage(x, i)).abs();
        (
            (voltage(x, p) - voltage(x, n)) * g,
            drop(self.p).max(drop(self.n)),
        )
    }
    pub fn observe(&mut self, step: &DenseStep, right: &[f64], pad: Node) {
        let (p, n, g) = self.current;
        if !g.is_finite() {
            self.integral = f64::NAN;
            self.square = f64::NAN;
            self.peak = f64::NAN;
            return;
        }
        let mut current = |x: &[f64]| {
            self.cancellation_a = self.cancellation_a.max(self.current_roundoff(x));
            (voltage(x, p) - voltage(x, n)) * g
        };
        let last = current(&step.last);
        let q = Quadratic::through(
            current(&step.first),
            current(&step.stage),
            last,
            step.middle,
        );
        let settled = current(right);
        let dt = step.end - step.start;
        // Orthogonal shifted Legendre basis. Squaring then integrating
        // leaves only the diagonal moments, even across a sign change.
        let mean = q.c + q.b / 2. + q.a / 3.;
        let linear = (q.b + q.a) / 2.;
        self.integral += dt * mean;
        self.square += dt * (mean * mean + linear * linear / 3. + q.a * q.a / 180.);
        let vertex = -0.5 * q.b / q.a;
        self.sample(step.start, q.c);
        if vertex > 0. && vertex < 1. {
            self.sample(step.time_at(vertex), q.at(vertex));
        }
        self.sample(step.end, last);
        self.sample(step.end, settled);
        for end in [self.p, self.n] {
            self.drop_v = self.drop_v.max(peak_voltage(step, right, pad, end));
        }
    }
    fn sample(&mut self, time: f64, current: f64) {
        if current.abs() > self.peak || (current.abs() == self.peak && time < self.peak_time) {
            self.peak = current.abs();
            self.peak_time = time;
        }
    }

    /// Any observed current excess is binding. For IR drop prefer the
    /// complete replay to coarse interpolation of a ringing package.
    pub fn merge_replay(&mut self, fine: &Self, replay: &PeakReplay, refined_moments: bool) {
        self.sample(fine.peak_time, fine.peak);
        self.cancellation_a = self.cancellation_a.max(fine.cancellation_a);
        if replay.capped {
            self.drop_v = self.drop_v.max(fine.drop_v);
            return;
        }
        self.drop_v = fine.drop_v;
        if refined_moments {
            self.integral = fine.integral;
            self.square = fine.square;
        }
    }

    pub fn moments(&self, duration: f64) -> (f64, f64) {
        // Roundoff in either integral can push a constant current above
        // its own peak. Enforce the physical bounds only on finite results.
        let avg = self.integral / duration;
        let rms = (self.square / duration).sqrt();
        if avg.is_finite() && rms.is_finite() && self.peak.is_finite() {
            (avg.clamp(-self.peak, self.peak), rms.min(self.peak))
        } else {
            (avg, rms)
        }
    }
}

pub struct PeakReplay {
    pub steps: usize,
    pub capped: bool,
}

impl Simulator {
    /// Follow a private, continuous trajectory so package energy excited by
    /// a narrow pulse persists after its enclosing coarse step. Report only
    /// accepted substeps, including the right limit of each switching event.
    pub fn replay_peaks(
        &self,
        stop: f64,
        visit: impl FnMut(&DenseStep, &[f64]) -> crate::Result<()>,
    ) -> crate::Result<PeakReplay> {
        self.with_isolated_replay(self.snapshot()?.as_ref(), &mut None, |sim| {
            sim.refine_steps(stop, visit)
        })
    }

    pub(crate) fn refine_steps(
        &mut self,
        stop: f64,
        mut visit: impl FnMut(&DenseStep, &[f64]) -> crate::Result<()>,
    ) -> crate::Result<PeakReplay> {
        // Count rejected trials too. A discontinuity must not exhaust the
        // entire replay budget by repeatedly bisecting one tiny interval.
        const MAX_TRIALS: usize = 32_768;
        const MAX_BISECTIONS: usize = 32;
        // Small package oscillations can persist below the voltage split
        // threshold after the channel stops switching.
        if self.circuit.has_inductors() {
            let spacing = ((stop - self.time) / 1024.).max(self.config.min_step);
            self.config.max_step = self.config.max_step.min(spacing);
        }
        let mut trials = 0;
        let mut steps = 0;
        let floor = self.config.min_step.max((stop - self.time) * 1e-10);
        while self.time < stop {
            let left = self.snapshot()?;
            let mut limit = stop;
            let mut splits = 0;
            loop {
                if trials == MAX_TRIALS {
                    return Ok(PeakReplay {
                        steps,
                        capped: true,
                    });
                }
                trials += 1;
                let (step, _) = self.step(limit)?;
                let mid = step.time_at(0.5);
                let staged = matches!(
                    step.method,
                    crate::Method::TrBdf2 | crate::Method::Trapezoidal
                );
                if mid > step.start + floor
                    && mid < step.end
                    && (self.circuit.split_peak_step(&step.first, &step.last)
                        || staged && self.circuit.split_peak_step(&step.first, &step.stage))
                {
                    if splits == MAX_BISECTIONS {
                        return Ok(PeakReplay {
                            steps,
                            capped: true,
                        });
                    }
                    splits += 1;
                    self.restore(&left)?;
                    limit = mid;
                    continue;
                }
                visit(&step, &self.x)?;
                steps += 1;
                break;
            }
        }
        Ok(PeakReplay {
            steps,
            capped: false,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn dense_wire_vertex_and_moments() {
        // i(u) = 1 - (u - 1/4)^2. The maximum is between all three samples.
        let step = DenseStep {
            start: 0.,
            end: 2.,
            middle: 0.5,
            first: vec![0.9375].into(),
            stage: vec![0.9375],
            last: vec![0.4375].into(),
            method: crate::Method::Trapezoidal,
        };
        let mut b = crate::CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        let mut trace = b.build().unwrap().wire_traces(&[(p, GROUND, 1.)])[0];
        trace.observe(&step, &step.last, GROUND);
        let (avg, rms) = trace.moments(2.);
        assert_eq!(trace.peak, 1.);
        assert!((avg - 41. / 48.).abs() < 1e-15);
        assert!(
            (rms * rms - (1. - 2. * 7. / 48. + (0.75f64.powi(5) + 0.25f64.powi(5)) / 5.)).abs()
                < 1e-15
        );
    }
}
