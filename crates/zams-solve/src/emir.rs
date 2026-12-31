//! Single-pass current moments on the accepted dense trajectory.
pub mod amg;
pub use amg::{analyze_emir_self_heating, EmirBranchReport, EmirSelfHeatingReport, EmirWire};

use crate::{voltage, Circuit, DenseStep, Node, Quadratic, Simulator, GROUND};

/// History for the signed wire current on consecutive accepted steps.
#[derive(Debug, Clone, Copy, Default)]
pub struct CurrentHistory {
    dt: f64,
    delta: f64,
}

impl CurrentHistory {
    /// Return the stage and, when limited, its derivatives with respect
    /// to the previous start, shared endpoint and current end currents.
    pub fn stage(
        &mut self,
        step: &DenseStep,
        [first, stage, last, settled]: [f64; 4],
    ) -> (f64, Option<[f64; 3]>) {
        let h = step.end - step.start;
        let delta = last - first;
        let previous = *self;
        *self = if settled == last {
            Self { dt: h, delta }
        } else {
            Self::default()
        };
        // Only the interpolated SpiceTrap and Gear2 stages use the half step.
        if previous.dt == 0.
            || step.middle != 0.5
            || !matches!(step.method, crate::Method::SpiceTrap | crate::Method::Gear2)
        {
            return (stage, None);
        }
        // Independent voltage limiting can turn common-mode curvature into
        // a large IR drop. Bound damping by the wire's own quadratic.
        let chord = 0.5 * (first + last);
        let change = delta / h - previous.delta / previous.dt;
        let k = 0.25 * h * (h / (h + previous.dt));
        let mid = chord - k * change;
        if !stage.is_finite() || !mid.is_finite() {
            return (stage, None);
        }
        let limited = stage.clamp(chord.min(mid), chord.max(mid));
        let weights = if limited == stage {
            None
        } else if limited == chord {
            Some([0., 0.5, 0.5])
        } else {
            // mid = chord - k * ((last - first)/h - (first - older)/dt)
            let (now, prior) = (k / h, k / previous.dt);
            Some([-prior, 0.5 + now + prior, 0.5 - now])
        };
        (limited, weights)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct WireTrace {
    p: Node,
    n: Node,
    current: (Node, Node, f64),
    history: CurrentHistory,
    integral: f64,
    square: f64,
    pub peak: f64,
    pub peak_time: f64,
    pub drop_v: f64,
    /// Estimated current uncertainty from subtracting nearly equal voltages.
    pub cancellation_a: f64,
}
impl Circuit {
    /// Keep a continuous source corner and a coincident pulse or requested
    /// endpoint on one TR-BDF2 step. Use the adaptive solver's guards so a
    /// second explicit PWL knot or a short pulse cannot disappear.
    pub fn emir_amg_step_limit(&self, start: f64, stop: f64, dt: f64) -> f64 {
        let Some(corner) = self.next_break(start).filter(|&t| t < stop) else {
            return stop;
        };
        let slack = (crate::circuit::SOURCE_SNAP_REL * corner).min(0.25 * dt.min(corner - start));
        let end = self.coincident_pulse_end(corner, (corner + slack).min(stop), true);
        if stop - end <= slack && self.isolated_source_break(end, stop) {
            stop
        } else {
            end
        }
    }

    /// Constant mutual flux uses a device charge stamp, but the same fixed
    /// Jacobian proof used for LU reuse lets us refine it as a linear circuit.
    pub fn emir_peak_refinement(&self) -> Option<&'static str> {
        // Switches have separate state and can cross their thresholds
        // between samples even when all other stamps are linear.
        self.peak_refinement()
            .or_else(|| (!self.switches.is_empty()).then_some("voltage_split"))
            .filter(|_| !self.is_purely_linear_for_lu_reuse())
    }

    /// Accumulate the wire statistics and return this step's ground bounce.
    /// A flat behavioral law that changes levels invalidates the dense
    /// polynomial across that edge. Keep only the solved states there.
    pub fn observe_emir_step(
        &self,
        traces: &mut [WireTrace],
        step: &DenseStep,
        right: &[f64],
        pad: Node,
        ground: Node,
        previous_jump: &mut bool,
    ) -> f64 {
        let interpolated = matches!(step.method, crate::Method::SpiceTrap | crate::Method::Gear2);
        let jump = self.has_behavioral_sources()
            && !step.first.is_empty()
            && !step.stage.is_empty()
            && self.behavioral_jump([
                (step.start, &step.first),
                (step.time_at(step.middle), &step.stage),
                (step.end, &step.last),
            ]);
        // The history-based midpoint on the next step still uses the
        // pre-jump slope, even when both endpoints are on a flat plateau.
        let after_jump = std::mem::replace(previous_jump, jump);
        if jump || (interpolated && after_jump) {
            let mut bounce = 0_f64;
            let mut sample = |time, state: &[f64], previous: Option<(f64, &[f64])>| {
                bounce = bounce.max(voltage(state, ground).abs());
                for trace in &mut *traces {
                    let (i, drop) = trace.dc(state, pad);
                    trace.sample(time, i);
                    trace.drop_v = trace.drop_v.max(drop);
                    trace.cancellation_a = trace.cancellation_a.max(trace.current_roundoff(state));
                    trace.history = CurrentHistory::default();
                    if let Some((t, x)) = previous {
                        // Integrate each chord without extending a slope
                        // through a jump or into the next history midpoint.
                        let j = trace.dc(x, pad).0;
                        trace.integral += (time - t) * (i + j) / 2.;
                        trace.square += (time - t) * (i * i + i * j + j * j) / 3.;
                    }
                }
            };
            let mut previous = (step.start, step.first.as_ref());
            sample(step.start, &step.first, None);
            if !interpolated {
                let time = step.time_at(step.middle);
                sample(time, &step.stage, Some(previous));
                previous = (time, &step.stage);
            }
            sample(step.end, &step.last, Some(previous));
            if !right.is_empty() {
                sample(step.end, right, None);
            }
            return bounce;
        }
        for trace in traces {
            trace.observe(step, right, pad);
        }
        peak_voltage(step, right, ground, GROUND)
    }

    /// Input order is extraction order, including parallel resistors.
    pub fn wire_traces(&self, edges: &[(Node, Node, f64)]) -> Vec<WireTrace> {
        let rows = self.stiff_currents();
        edges
            .iter()
            .map(|&(p, n, r)| {
                let current = match rows.get(&(p, n, r.to_bits())) {
                    Some(&i) => (i, GROUND, 1.),
                    None if r > 0. && r.is_finite() && p != n => (p, n, r.recip()),
                    // An ideal short has no measured current.
                    None => (GROUND, GROUND, f64::NAN),
                };
                let initial = if current.2.is_finite() { 0. } else { f64::NAN };
                WireTrace {
                    p,
                    n,
                    current,
                    history: CurrentHistory::default(),
                    integral: initial,
                    square: initial,
                    peak: initial,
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
        self.circuit.emir_peak_refinement().is_none()
            && !self.circuit.has_opaque_time_law()
            && self
                .circuit
                .exp_step_limit(self.time)
                .min(self.circuit.max_source_step())
                >= self.config.min_step.max(self.time.next_up() - self.time)
    }
}
// Read each wire terminal once, including the settled limit after a jump.
fn samples(step: &DenseStep, right: &[f64], node: Node) -> [f64; 4] {
    if node == GROUND {
        return [0.; 4];
    }
    let i = node.0;
    let right = if right.is_empty() { &step.last } else { right };
    [step.first[i], step.stage[i], step.last[i], right[i]]
}

fn peak_drop(p: [f64; 4], n: [f64; 4], middle: f64) -> f64 {
    let [first, stage, last, right] = std::array::from_fn(|i| p[i] - n[i]);
    let mut m = first.abs().max(last.abs());
    if first != last || stage != last {
        let q = Quadratic::through(first, stage, last, middle);
        let u = -0.5 * q.b / q.a;
        if u > 0. && u < 1. {
            m = m.max(q.at(u).abs());
        }
    }
    m.max(right.abs())
}
/// Maximum absolute voltage between two rows, including a possible right limit.
pub fn peak_voltage(step: &DenseStep, right: &[f64], p: Node, n: Node) -> f64 {
    if p == n || step.end <= step.start || step.first.is_empty() {
        return 0.;
    }
    peak_drop(
        samples(step, right, p),
        samples(step, right, n),
        step.middle,
    )
}
impl WireTrace {
    /// Roundoff in a single current sample due to voltage cancellation.
    pub fn current_roundoff(&self, x: &[f64]) -> f64 {
        let (p, n, g) = self.current;
        Self::roundoff(voltage(x, p), voltage(x, n), g)
    }

    fn roundoff(a: f64, b: f64, g: f64) -> f64 {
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
    /// An empty right limit means the endpoint is already settled.
    pub fn observe(&mut self, step: &DenseStep, right: &[f64], pad: Node) {
        let (p, n, g) = self.current;
        if !g.is_finite() || step.end <= step.start || step.first.is_empty() {
            return;
        }
        let a = samples(step, right, self.p);
        let b = samples(step, right, self.n);
        let [first, stage, last, settled] = if (p, n) == (self.p, self.n) {
            std::array::from_fn(|i| {
                self.cancellation_a = self.cancellation_a.max(Self::roundoff(a[i], b[i], g));
                (a[i] - b[i]) * g
            })
        } else {
            // Stiff links report the current row directly (unit scale).
            samples(step, right, p)
        };
        let (stage, _) = self.history.stage(step, [first, stage, last, settled]);
        let pad_v = samples(step, right, pad);
        if pad != self.p {
            self.drop_v = self.drop_v.max(peak_drop(pad_v, a, step.middle));
        }
        if pad != self.n {
            self.drop_v = self.drop_v.max(peak_drop(pad_v, b, step.middle));
        }
        let dt = step.end - step.start;
        if first == last && stage == last {
            self.integral += dt * first;
            self.square += dt * (first * first);
            self.sample(step.start, first);
            self.sample(step.end, settled);
            return;
        }
        let q = Quadratic::through(first, stage, last, step.middle);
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

    /// Average and RMS are unavailable (NaN) without a positive finite duration.
    pub fn moments(&self, duration: f64) -> (f64, f64) {
        if duration <= 0. || !duration.is_finite() {
            return (f64::NAN, f64::NAN);
        }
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
        if stop == self.time {
            return Ok(PeakReplay {
                steps: 0,
                capped: false,
            });
        }
        if !stop.is_finite() || stop < self.time {
            return Err(crate::error("invalid EMIR replay stop time"));
        }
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
    fn amg_preserves_distinct_pwl_knots_at_the_stop() {
        let mut b = crate::CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        let stop = 1_f64.next_up();
        let points = vec![(0., 1.), (1., 2.), (stop, 3.)];
        b.current(p, GROUND, crate::Source::Pwl(points));
        let c = b.build().unwrap();
        assert_eq!(c.emir_amg_step_limit(0., stop, 1.), 1.);
    }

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
