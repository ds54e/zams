//! Transient operators for event-driven Verilog-AMS voltage contributions.
use crate::{
    circuit::{pwl_slope, pwl_value},
    error, Logic, Node, Result, SourceLine,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TransitionId(pub(crate) usize);

#[derive(Clone, Debug)]
pub(crate) struct Assignment {
    pub id: TransitionId,
    pub target: f64,
    pub source: Option<SourceLine>,
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Transition {
    pub(crate) branch: Node,
    delay: f64,
    rise: f64,
    fall: f64,
    target: f64,
    // The active ramp and all transport-delayed changes still in flight.
    points: Vec<(f64, f64)>,
    // An assignment starts driving after its transport delay.
    writers: Vec<(f64, Option<SourceLine>)>,
}

impl Transition {
    pub(crate) fn bandwidth(&self) -> f64 {
        0.35 / self.rise.min(self.fall)
    }
    pub(crate) fn hash_params(&self, h: &mut crate::fingerprint::Digest) {
        h.numbers(&[self.delay, self.rise, self.fall]);
    }
    pub(crate) fn point_bytes(&self) -> usize {
        self.points.capacity() * std::mem::size_of::<(f64, f64)>()
            + self.writers.capacity() * std::mem::size_of::<(f64, Option<SourceLine>)>()
    }
    pub(crate) fn new(branch: Node, initial: f64, delay: f64, rise: f64, fall: f64) -> Self {
        Self {
            branch,
            delay,
            rise,
            fall,
            target: initial,
            points: vec![(0., initial)],
            writers: Vec::new(),
        }
    }
    pub(crate) fn value(&self, t: f64) -> f64 {
        pwl_value(&self.points, t)
    }
    pub(crate) fn slope(&self, t: f64) -> f64 {
        pwl_slope(&self.points, t)
    }
    pub(crate) fn next_break(&self, t: f64) -> Option<f64> {
        self.points
            .get(self.points.partition_point(|p| p.0 <= t))
            .map(|p| p.0)
    }
    pub(crate) fn is_corner(&self, t: f64) -> bool {
        self.points.binary_search_by(|p| p.0.total_cmp(&t)).is_ok()
    }
    pub(crate) fn writer_at(&self, t: f64) -> Option<&SourceLine> {
        self.writers[..self.writers.partition_point(|p| p.0 <= t)]
            .last()?
            .1
            .as_ref()
    }
    pub(crate) fn drive(
        &mut self,
        t: f64,
        target: f64,
        min_step: f64,
        initial: bool,
        writer: Option<&SourceLine>,
    ) -> Result<bool> {
        if self.target == target {
            return Ok(false);
        }
        if initial {
            self.points = vec![(0., target)];
        } else {
            let start = t + self.delay;
            let from = self.value(start);
            let duration = if target >= from { self.rise } else { self.fall };
            let end =
                (start + if duration == 0. { min_step } else { duration }).max(start.next_up());
            if !end.is_finite() {
                return Err(error("transition time overflow"));
            }

            // Preserve earlier queued edges. A new ramp interrupts the old one
            // at its interpolated value, even when both changes are delayed.
            let expired = self.points.partition_point(|p| p.0 <= t).saturating_sub(1);
            self.points.drain(..expired);
            self.points
                .truncate(self.points.partition_point(|p| p.0 < start));
            self.points.push((start, from));
            if from != target {
                self.points.push((end, target));
            }
        }
        if writer.is_some() || !self.writers.is_empty() {
            let start = if initial { 0. } else { t + self.delay };
            let expired = self.writers.partition_point(|p| p.0 <= t).saturating_sub(1);
            self.writers.drain(..expired);
            self.writers
                .truncate(self.writers.partition_point(|p| p.0 < start));
            self.writers.push((start, writer.cloned()));
        }
        self.target = target;
        Ok(true)
    }
}

/// Direction of a Verilog-AMS event. Above also fires at an initially positive DC bias.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventKind {
    Rising,
    Falling,
    Either,
    Above,
}

impl EventKind {
    pub(crate) fn accepts(self, side: Logic) -> bool {
        match self {
            Self::Rising | Self::Above => side == Logic::High,
            Self::Falling => side == Logic::Low,
            Self::Either => matches!(side, Logic::Low | Logic::High),
        }
    }
}

/// Split a dense, affine-in-voltage guard at its turning point, then refine
/// each sign change with a bracketed secant. This also finds a pair of roots
/// inside a step whose endpoints have the same sign.
pub(crate) fn cuts(p: crate::Quadratic, tol: f64, cuts: &mut Vec<f64>) {
    let vertex = -p.b / (2. * p.a);
    let mut lo = 0.;
    for hi in Some(vertex)
        .filter(|v| *v > 0. && *v < 1.)
        .into_iter()
        .chain([1.])
    {
        let (mut a, mut b) = (lo, hi);
        lo = hi;
        let (mut fa, mut fb) = (p.at(a), p.at(b));
        if fb == 0. {
            cuts.push(b);
        }
        if fa == 0. || fb == 0. || fa.is_sign_positive() == fb.is_sign_positive() {
            continue;
        }
        // Bisect after an unproductive secant to guarantee bracket contraction.
        let mut bisect = false;
        loop {
            let width = b - a;
            let secant = a - width * (fa / (fb - fa));
            let mid = a + width * 0.5;
            if mid == a || mid == b || width <= tol {
                cuts.push(mid);
                break;
            }
            let x = if !bisect && secant > a && secant < b {
                secant
            } else {
                mid
            };
            let fx = p.at(x);
            if fx == 0. {
                cuts.push(x);
                break;
            }
            if fx.is_sign_positive() == fa.is_sign_positive() {
                a = x;
                fa = fx;
            } else {
                b = x;
                fb = fx;
            }
            bisect = b - a > width * 0.75;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        api::{AmsDriverHandle, AmsSignalId},
        cross, CircuitBuilder, Config, DenseStep, Method, Simulator, Source, Threshold, GROUND,
    };

    fn guard(node: Node, level: f64, kind: EventKind) -> crate::SsE2l {
        cross(
            node,
            Threshold::Absolute {
                low: level,
                high: level,
            },
            0,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        )
        .vams_event(kind, 0.)
        .unwrap()
    }

    #[test]
    fn secant_isolates_both_directions_in_one_step() {
        let step = DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            first: vec![0.].into(),
            stage: vec![1.],
            last: vec![0.].into(),
            method: Method::Trapezoidal,
        };
        for (kind, expected) in [
            (EventKind::Rising, vec![0.25]),
            (EventKind::Above, vec![0.25]),
            (EventKind::Falling, vec![0.75]),
            (EventKind::Either, vec![0.25, 0.75]),
        ] {
            let mut g = guard(Node(0), 0.75, kind);
            g.initialize(&step.first);
            let events = g.observe(&step).unwrap();
            assert_eq!(events.len(), expected.len());
            for (e, t) in events.iter().zip(expected) {
                assert!((e.time - t).abs() < 1e-14);
            }
        }
        let mut touch = guard(Node(0), 1., EventKind::Either);
        touch.initialize(&step.first);
        assert!(touch.observe(&step).unwrap().is_empty());
    }

    #[test]
    fn delayed_reversal_preserves_the_queued_pulse() -> Result<()> {
        let mut tr = Transition::new(Node(0), 0., 10., 4., 8.);
        tr.drive(1., 1., 0.01, false, None)?;
        tr.drive(3., 0., 0.01, false, None)?;
        assert_eq!(tr.next_break(3.), Some(11.));
        assert_eq!(tr.value(12.), 0.25);
        assert_eq!(tr.value(13.), 0.5);
        assert_eq!(tr.value(17.), 0.25);
        assert_eq!(tr.value(21.), 0.);
        Ok(())
    }

    #[test]
    fn edge_on_outgoing_pwl_segment_drives_once() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let vin = b.node("in");
        let out = b.node("out");
        // Touch at 1, return below, then pass through zero at a corner at 3.
        b.voltage(
            vin,
            GROUND,
            Source::Pwl(vec![(0., -1.), (1., 0.), (2., -1.), (3., 0.), (5., 0.5)]),
        );
        let id = b.transition_voltage(out, GROUND, 0., 0., 0.25, 0.5)?;
        let mut g = guard(vin, 0., EventKind::Rising);
        g.drive_transition(id, 1.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                initial_step: 2.,
                max_step: 2.,
                adaptive: false,
                ..Config::default()
            },
            vec![g],
            true,
        )?;
        assert!(sim.advance(3.)?.is_empty());
        let mark = sim.snapshot()?;
        for _ in 0..2 {
            let events = sim.advance(3.125)?;
            assert_eq!(events.len(), 1);
            assert_eq!(events[0].time, 3.);
            assert_eq!(sim.voltage(out), 0.5);
            sim.restore(&mark)?;
        }
        Ok(())
    }

    #[test]
    fn above_at_dc_and_equal_threshold() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        b.voltage(input, GROUND, Source::Dc(1.));
        let id = b.transition_voltage(out, GROUND, 0., 0.5, 0.25, 1.)?;
        let mut high = guard(input, 0.5, EventKind::Above);
        high.drive_transition(id, 2.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config::default(),
            vec![high, guard(input, 1., EventKind::Above)],
            true,
        )?;
        assert_eq!(sim.voltage(out), 2.);
        assert_eq!(sim.initial_events().count(), 1);
        assert!(sim.advance(1e-10)?.is_empty());
        Ok(())
    }
}
