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
    pub drop_v: f64,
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
                    drop_v: 0.,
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
        let current = |x: &[f64]| (voltage(x, p) - voltage(x, n)) * g;
        let q = step.sample_polynomial(current);
        let dt = step.end - step.start;
        // Orthogonal shifted Legendre basis. Squaring then integrating
        // leaves only the diagonal moments, even across a sign change.
        let mean = q.c + q.b / 2. + q.a / 3.;
        let linear = (q.b + q.a) / 2.;
        self.integral += dt * mean;
        self.square += dt * (mean * mean + linear * linear / 3. + q.a * q.a / 180.);
        self.peak = self
            .peak
            .max(peak(q, current(&step.last)))
            .max(current(right).abs());
        for end in [self.p, self.n] {
            self.drop_v = self.drop_v.max(peak_voltage(step, right, pad, end));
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
