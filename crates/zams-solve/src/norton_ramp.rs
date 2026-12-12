//! External Norton drive, interpolated in conductance and injected current.
use crate::{error, Result};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct NortonRamp {
    pub from: (f64, f64),
    pub target: (f64, f64),
    pub start: f64,
    pub end: f64,
}

impl NortonRamp {
    pub fn constant(target: (f64, f64)) -> Self {
        Self {
            from: target,
            target,
            ..Self::default()
        }
    }

    pub fn new(start: f64, duration: f64, from: (f64, f64), target: (f64, f64)) -> Result<Self> {
        if duration == 0. {
            return Ok(Self::constant(target));
        }
        if from == target {
            // Preemption can stop a moving stamp exactly where it is. Only the
            // change of slope at the accepted time is a corner in that case.
            return Ok(Self {
                start,
                end: start,
                from,
                target,
            });
        }
        let end = start + duration;
        if !end.is_finite() || end <= start {
            return Err(error("Norton ramp end is outside solver time resolution"));
        }
        Ok(Self {
            start,
            end,
            from,
            target,
        })
    }

    pub fn at(self, time: f64) -> (f64, f64) {
        if time >= self.end {
            return self.target;
        }
        if time <= self.start {
            return self.from;
        }
        let s = (time - self.start) / (self.end - self.start);
        let affine = |a: f64, b: f64| {
            let delta = b - a;
            let v = if delta.is_finite() {
                s.mul_add(delta, a)
            } else {
                // Opposite, finite current extremes can overflow their difference.
                (1. - s) * a + s * b
            };
            v.clamp(a.min(b), a.max(b))
        };
        (
            affine(self.from.0, self.target.0),
            affine(self.from.1, self.target.1),
        )
    }

    /// Right-hand time derivatives on the active affine segment.
    pub fn slopes(self, time: f64) -> (f64, f64) {
        if time < self.start || time >= self.end {
            return (0., 0.);
        }
        let duration = self.end - self.start;
        let slope = |a: f64, b: f64| {
            let delta = b - a;
            if delta.is_finite() {
                delta / duration
            } else {
                b / duration - a / duration
            }
        };
        (
            slope(self.from.0, self.target.0),
            slope(self.from.1, self.target.1),
        )
    }

    pub fn next_break(self, t: f64) -> Option<f64> {
        if self.end == 0. {
            None
        } else if t < self.start {
            Some(self.start)
        } else {
            (t < self.end).then_some(self.end)
        }
    }

    pub fn current(
        self,
        step: &crate::DenseStep,
        port: &crate::circuit::NortonPort,
        u: f64,
    ) -> f64 {
        self.terminal_current(step.time_at(u), port.dense_voltage(step, u))
    }

    pub fn terminal_current(self, time: f64, voltage: f64) -> f64 {
        let (g, j) = self.at(time);
        g * voltage - j
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn affine_stamp_has_exact_endpoints_and_constant_conductance() -> Result<()> {
        let g = 1e-3;
        let drive = NortonRamp::new(3., 10., (g, -2.), (g, 3.))?;
        assert_eq!(drive.at(2.), drive.from);
        assert_eq!(drive.at(3.), drive.from);
        for i in 1..100 {
            let t = 3. + i as f64 / 10.;
            let (gs, js) = drive.at(t);
            assert_eq!(gs.to_bits(), g.to_bits());
            assert!((js - (-2. + 0.5 * (t - 3.))).abs() < 1e-15);
        }
        assert_eq!(drive.at(13.), drive.target);
        assert_eq!(drive.at(14.), drive.target);
        assert_eq!(drive.next_break(2.), Some(3.));
        assert_eq!(drive.next_break(3.), Some(13.));
        assert_eq!(drive.next_break(13.), None);
        Ok(())
    }

    #[test]
    fn conservation_on_a_quadratic_pad_and_affine_norton_stamp() -> Result<()> {
        use crate::{
            CircuitBuilder, Config, Conservation, Method, NortonDirection, Simulator, GROUND,
        };

        // The independent clamp enforces Vpad=t² and its MNA branch supplies
        // the opposite terminal current. The receiver senses Vpad-2.
        let mut b = CircuitBuilder::new();
        let control = b.node("control");
        let pad = b.node("pad");
        let reference = b.node("ref");
        b.voltage(reference, GROUND, crate::Source::Dc(2.));
        b.resistor(control, GROUND, 1.);
        b.smooth_current(GROUND, control, |t| (t * t, 2. * t));
        let clamp = b.vcvs(pad, GROUND, control, GROUND, 1.);
        let port = b.norton_port_with_ramp(pad, None, 1., 0., 1.)?;
        b.set_norton_observer(port, reference, vec![], NortonDirection::Both, None)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        sim.set_norton_drive(port, 1., 0.25)?;
        let step = sim.step(1.)?.0;
        assert_eq!((step.start, step.end), (0., 1.));
        let drive = sim.circuit.norton_drives[port.0];
        let port = &sim.circuit.norton_ports()[port.0];
        for u in [0., step.middle, 1.] {
            let i = u.powi(3) - 0.25 * u;
            assert!((step.node_at(clamp, u) + i).abs() <= 2e-15);
            assert!((drive.current(&step, port, u) - i).abs() <= 2e-15);
        }
        let stats = sim.conservation_stats;
        assert_eq!(stats.intervals, 2);
        assert_eq!(
            [stats.r_v, stats.r_i, stats.r_q, stats.r_e].map(f64::to_bits),
            [0; 4]
        );

        // Open the comparison port to measure nonzero Q and E. The quadrature
        // must integrate both the cubic current and quintic power on any slice.
        for (a, b) in [(0., 0.25), (0.375, 0.875), (0., 1.)] {
            let mut one_side = Conservation::default();
            one_side.observe(a, b, |t| {
                [
                    (step.node_at(pad, t), drive.current(&step, port, t)),
                    (0., 0.),
                ]
            });
            let q = |t: f64| t.powi(4) / 4. - t.powi(2) / 8.;
            let e = |t: f64| t.powi(6) / 6. - t.powi(4) / 16.;
            // In these slices |V| and |I| attain their sampled maxima
            // at the rightmost Gauss point (the first slice has I < 0).
            let right = a + (b - a) * (1. + (3_f64 / 5.).sqrt()) / 2.;
            for (actual, expected) in [
                (one_side.r_v, right.powi(2)),
                (one_side.r_i, (right.powi(3) - right / 4.).abs()),
                (one_side.r_q, (q(b) - q(a)).abs()),
                (one_side.r_e, (e(b) - e(a)).abs()),
            ] {
                assert!(
                    (actual - expected).abs() <= 2e-14 * expected,
                    "{actual} vs {expected}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn extreme_stamps_remain_finite_and_passive() -> Result<()> {
        let drive = NortonRamp::new(0., 1., (f64::MAX, -f64::MAX), (0., f64::MAX))?;
        for t in [0., 0_f64.next_up(), 0.25, 0.5, 0.75, 1_f64.next_down(), 1.] {
            let (g, j) = drive.at(t);
            assert!(g.is_finite() && g >= 0. && j.is_finite());
        }
        assert_eq!(drive.at(0.5), (0.5 * f64::MAX, 0.));
        assert!(NortonRamp::new(1., f64::MIN_POSITIVE, (0., 0.), (1., 0.)).is_err());
        assert!(NortonRamp::new(f64::MAX, f64::MAX, (0., 0.), (1., 0.)).is_err());
        Ok(())
    }
}
