//! Transient operators for event-driven Verilog-AMS voltage contributions.
use crate::{
    circuit::{pwl_slope, pwl_value},
    error, Logic, Node, Result, SourceLine,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TransitionId(pub(crate) usize);

#[derive(Clone, Copy, Debug)]
pub(crate) enum Target {
    Constant(f64),
    Voltage(Node, Node),
}

impl Target {
    pub(crate) fn sample(self, x: &[f64]) -> Result<f64> {
        match self {
            Self::Constant(v) => Ok(v),
            Self::Voltage(p, n) => {
                if [p, n]
                    .iter()
                    .any(|&pin| pin != crate::GROUND && pin.0 >= x.len())
                {
                    return Err(error("unknown VAMS sample node"));
                }
                let v = crate::voltage(x, p) - crate::voltage(x, n);
                if !v.is_finite() {
                    return Err(error("non-finite VAMS voltage sample"));
                }
                Ok(v)
            }
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) enum Assignment {
    Drive {
        id: TransitionId,
        target: Target,
        source: Option<SourceLine>,
    },
    Event {
        model: usize,
        event: usize,
    },
}

// Multiple event rounds at one input time can replace the same delayed edge.
// Keep the interrupted swing even if an intermediate write cancels the ramp.
#[derive(Clone, Copy, Debug, PartialEq)]
struct InterruptedRamp {
    time: f64,
    from: f64,
    origin: f64,
    target: f64,
}

// Optional record before the point count, which cannot be this large.
const INTERRUPTED_RAMP: &[u8; 8] = b"VAMSRMP1";

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Transition {
    pub(crate) branch: Node,
    delay: f64,
    rise: f64,
    fall: f64,
    initial: f64,
    // Full-swing endpoints of the last scheduled ramp. Its first PWL
    // point can be an interruption partway through that swing.
    origin: f64,
    target: f64,
    interrupted: Option<InterruptedRamp>,
    // The active ramp and all transport-delayed changes still in flight.
    points: Vec<(f64, f64)>,
    // An assignment starts driving after its transport delay.
    writers: Vec<(f64, Option<SourceLine>)>,
}

impl Transition {
    pub(crate) fn encode(&self, w: &mut crate::disk_io::Encoder) -> Result<()> {
        w.float(self.target);
        w.float(self.origin);
        if let Some(ramp) = self.interrupted {
            w.0.extend_from_slice(INTERRUPTED_RAMP);
            w.float(ramp.time);
            w.float(ramp.from);
            w.float(ramp.origin);
            w.float(ramp.target);
        }
        w.word(self.points.len() as u64);
        for &(time, value) in &self.points {
            w.float(time);
            w.float(value);
        }
        w.word(self.writers.len() as u64);
        for (time, writer) in &self.writers {
            w.float(*time);
            w.flag(writer.is_some());
            if let Some(source) = writer {
                w.blob(
                    source
                        .file
                        .to_str()
                        .ok_or_else(|| error("non-UTF-8 transition source path"))?
                        .as_bytes(),
                );
                w.word(source.line as u64);
            }
        }
        Ok(())
    }
    pub(crate) fn decode(&mut self, r: &mut crate::disk_io::Decoder) -> Result<()> {
        use crate::disk_io::invalid;
        self.target = r.finite()?;
        self.origin = r.finite()?;
        self.interrupted = if let Some(rest) = r.0.strip_prefix(INTERRUPTED_RAMP) {
            r.0 = rest;
            Some(InterruptedRamp {
                time: r.nonnegative()?,
                from: r.finite()?,
                origin: r.finite()?,
                target: r.finite()?,
            })
        } else {
            None
        };
        self.points = (0..r.count(16)?)
            .map(|_| Ok((r.float()?, r.float()?)))
            .collect::<Result<_>>()?;
        if self.points.is_empty()
            || !self
                .points
                .iter()
                .all(|(t, v)| t.is_finite() && v.is_finite())
            || self.points.windows(2).any(|p| p[0].0 >= p[1].0)
        {
            return Err(invalid());
        }
        self.writers = (0..r.count(9)?)
            .map(|_| {
                let time = r.nonnegative()?;
                let writer = r
                    .flag()?
                    .then(|| {
                        let path = std::str::from_utf8(r.blob()?).map_err(|_| invalid())?;
                        Ok(SourceLine {
                            file: std::path::Path::new(path).into(),
                            line: r.size()?,
                        })
                    })
                    .transpose()?;
                Ok((time, writer))
            })
            .collect::<Result<_>>()?;
        Ok(())
    }

    pub(crate) fn bandwidth(&self) -> f64 {
        0.35 / self.rise.min(self.fall)
    }
    pub(crate) fn hash_params(&self, h: &mut crate::fingerprint::Digest) {
        // Including the declared origin versions the checkpoint layout while
        // keeping the key independent of the ramp in flight.
        h.numbers(&[self.delay, self.rise, self.fall, self.initial]);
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
            initial,
            origin: initial,
            target: initial,
            interrupted: None,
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
        if self.target.to_bits() == target.to_bits() {
            return Ok(false);
        }
        if initial {
            self.origin = target;
            self.interrupted = None;
            self.points = vec![(0., target)];
        } else {
            let start = t + self.delay;
            let interrupted = match self.interrupted {
                Some(ramp) if ramp.time == t => Some(ramp),
                _ => match self.points.as_slice() {
                    [.., (begin, _), (end, _)] if *begin < start && start < *end => {
                        Some(InterruptedRamp {
                            time: t,
                            from: self.value(start),
                            origin: self.origin,
                            target: self.target,
                        })
                    }
                    _ => None,
                },
            };
            let from = interrupted.map_or_else(|| self.value(start), |ramp| ramp.from);
            let changes_level = from.to_bits() != target.to_bits();
            let duration = if target >= from { self.rise } else { self.fall };
            let duration = if duration == 0. { min_step } else { duration };

            // With a fixed delay only the last queued ramp can be interrupted.
            // LRM 2.4 §4.5.8 keeps its origin while moving in the same
            // direction and uses its destination as the origin on reversal.
            let origin = match interrupted {
                Some(ramp) if changes_level => {
                    if (target > from) == (ramp.target > ramp.origin) {
                        ramp.origin
                    } else {
                        ramp.target
                    }
                }
                _ => from,
            };
            let remaining = if origin.to_bits() == from.to_bits() {
                duration
            } else {
                duration * (target - from) / (target - origin)
            };
            let end = (start + remaining).max(start.next_up());
            if !end.is_finite() {
                return Err(error("transition time overflow"));
            }

            // Preserve earlier queued edges. A new ramp interrupts the old one
            // at its interpolated value, even when both changes are delayed.
            self.origin = origin;
            self.interrupted = interrupted;
            // Remove superseded points first so a zero-delay rewrite cannot
            // evict the sample immediately before this timestamp.
            self.points
                .truncate(self.points.partition_point(|p| p.0 < start));
            let expired = self.points.partition_point(|p| p.0 <= t).saturating_sub(1);
            self.points.drain(..expired);
            self.points.push((start, from));
            if changes_level {
                self.points.push((end, target));
            }
        }
        if writer.is_some() || !self.writers.is_empty() {
            let start = if initial { 0. } else { t + self.delay };
            self.writers
                .truncate(self.writers.partition_point(|p| p.0 < start));
            let expired = self.writers.partition_point(|p| p.0 <= t).saturating_sub(1);
            self.writers.drain(..expired);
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
pub(crate) fn cuts(p: crate::Quadratic, tol: f64, mut push: impl FnMut(f64)) {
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
            push(b);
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
                push(mid);
                break;
            }
            let x = if !bisect && secant > a && secant < b {
                secant
            } else {
                mid
            };
            let fx = p.at(x);
            if fx == 0. {
                push(x);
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

/// Immutable VM adapter. Persistent values live in the circuit's copy-on-write
/// transition bank, alongside the transport ramps they control.
pub trait EventEvaluator: std::fmt::Debug + Send + Sync {
    fn fire(&self, event: usize, time: f64, x: &[f64], slots: &mut [f64]) -> Result<Vec<f64>>;
}

#[derive(Clone, Debug)]
pub enum Trigger {
    Frozen,
    Initial,
    Final,
    Timer { start: f64, period: Option<f64> },
    Guard(crate::SsE2l),
}

impl Trigger {
    // Reconstruct from the epoch, never from the previous rounded tick.
    pub(crate) fn next_tick(&self, t: f64) -> Option<f64> {
        let Self::Timer { start, period } = *self else {
            return None;
        };
        if t < start {
            return Some(start);
        }
        let period = period?;
        let k = ((t - start) / period).floor();
        [k, k + 1., k + 2.]
            .into_iter()
            .map(|n| start + n * period)
            .find(|u| u.is_finite() && *u > t)
    }
}

#[derive(Clone, Debug)]
pub(crate) struct EventBinding {
    triggers: Vec<Trigger>,
    slots: Vec<TransitionId>,
    ramps: Vec<TransitionId>,
    evaluator: std::sync::Arc<dyn EventEvaluator>,
}

impl crate::CircuitBuilder {
    pub fn bind_events(
        &mut self,
        mut triggers: Vec<Trigger>,
        slots: Vec<TransitionId>,
        ramps: Vec<TransitionId>,
        evaluator: std::sync::Arc<dyn EventEvaluator>,
    ) -> Result<()> {
        if slots
            .iter()
            .chain(&ramps)
            .any(|id| id.0 >= self.transitions.len())
        {
            return Err(error("unknown event slot or transition"));
        }
        let model = self.event_bindings.len();
        for (event, trigger) in triggers.iter_mut().enumerate() {
            if let Trigger::Guard(g) = trigger {
                g.add_action(Assignment::Event { model, event })?;
            }
        }
        self.event_bindings.push(EventBinding {
            triggers,
            slots,
            ramps,
            evaluator,
        });
        Ok(())
    }
}

impl crate::Circuit {
    pub(crate) fn typed_guards(&self) -> impl Iterator<Item = &crate::SsE2l> {
        self.event_bindings
            .iter()
            .flat_map(|b| b.triggers.iter())
            .filter_map(|t| {
                if let Trigger::Guard(g) = t {
                    Some(g)
                } else {
                    None
                }
            })
    }

    pub(crate) fn next_timer(&self, t: f64) -> Option<f64> {
        self.event_bindings
            .iter()
            .flat_map(|b| b.triggers.iter())
            .filter_map(|e| e.next_tick(t))
            .min_by(f64::total_cmp)
    }

    pub(crate) fn schedule_events(
        &self,
        actions: &mut Vec<Assignment>,
        due: impl Fn(&Trigger) -> bool,
    ) {
        for (model, b) in self.event_bindings.iter().enumerate() {
            for (event, trigger) in b.triggers.iter().enumerate() {
                if due(trigger) {
                    actions.push(Assignment::Event { model, event });
                }
            }
        }
        // Preserve source order for coincident timers, above and cross.
        actions.sort_by_key(|a| match *a {
            Assignment::Event { model, event } => (model, event),
            _ => (usize::MAX, 0),
        });
    }

    pub(crate) fn fire_event(
        &mut self,
        model: usize,
        event: usize,
        time: f64,
        x: &[f64],
        min_step: f64,
        initial: bool,
    ) -> Result<bool> {
        let b = &self.event_bindings[model];
        let mut slots: Vec<_> = b
            .slots
            .iter()
            .map(|id| self.transitions[id.0].target)
            .collect();
        let levels = b.evaluator.fire(event, time, x, &mut slots)?;
        if levels.len() != b.ramps.len() || slots.iter().chain(&levels).any(|v| !v.is_finite()) {
            return Err(error("invalid event outputs"));
        }
        let bank = std::sync::Arc::make_mut(&mut self.transitions);
        let mut changed = false;
        // A held slot is an ideal constant source. Its new value is projected
        // at fixed charge, while transition() uses the physical ramp engine.
        for (id, value) in b.slots.iter().zip(slots) {
            changed |= bank[id.0].drive(time, value, min_step, true, None)?;
        }
        for (id, value) in b.ramps.iter().zip(levels) {
            changed |= bank[id.0].drive(time, value, min_step, initial, None)?;
        }
        Ok(changed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        api::{AmsDriverHandle, AmsSignalId},
        cross, CircuitBuilder, Config, DenseStep, Method, Simulator, Source, Threshold, GROUND,
    };

    #[test]
    fn timer_ticks_are_epoch_relative_even_on_replay() {
        let start = 7.1e-12;
        let period = 13.7e-12;
        let timer = Trigger::Timer {
            start,
            period: Some(period),
        };
        let mut t = 0.;
        for k in 0..10000 {
            let tick = start + f64::from(k) * period;
            assert_eq!(timer.next_tick(t), Some(tick));
            assert_eq!(timer.next_tick(tick.next_down()), Some(tick));
            t = tick;
        }
        let once = Trigger::Timer {
            start,
            period: None,
        };
        assert_eq!(once.next_tick(0.), Some(start));
        assert_eq!(once.next_tick(start), None);
    }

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
    fn transition_distinguishes_signed_zero_targets() -> Result<()> {
        let mut tr = Transition::new(Node(0), 0., 0., 2., 2.);
        assert!(tr.drive(0., -0., 0.01, true, None)?);
        assert_eq!(tr.value(0.).to_bits(), (-0.0_f64).to_bits());
        for (time, target) in [(1., 0.), (3., -0.)] {
            assert!(tr.drive(time, target, 0.01, false, None)?);
            assert!(!tr.drive(time, target, 0.01, false, None)?);
            assert_eq!(tr.value(time).to_bits(), (-target).to_bits());
            assert_eq!(tr.value(time + 2.).to_bits(), target.to_bits());
        }
        Ok(())
    }

    #[test]
    fn delayed_transition_preserves_negative_zero_at_interior_knots_and_holds() -> Result<()> {
        let mut tr = Transition::new(Node(0), -0., 10., 2., 2.);
        tr.drive(0., 1., 0.01, false, None)?;
        tr.drive(2., -0., 0.01, false, None)?;
        tr.drive(6., 1., 0.01, false, None)?;
        assert_eq!(tr.value(12.), 1.);
        for t in [0., 5., 10., 14., 15., 16.] {
            assert_eq!(tr.value(t).to_bits(), (-0.0_f64).to_bits(), "t={t}");
        }
        Ok(())
    }

    #[test]
    fn delayed_reversal_preserves_the_queued_pulse() -> Result<()> {
        let mut tr = Transition::new(Node(0), 0., 10., 4., 8.);
        tr.drive(1., 1., 0.01, false, None)?;
        tr.drive(3., 0., 0.01, false, None)?;
        assert_eq!(tr.next_break(3.), Some(11.));
        assert_eq!(tr.value(12.), 0.25);
        assert_eq!(tr.value(13.), 0.5);
        assert_eq!(tr.slope(13.), -0.125);
        assert_eq!(tr.next_break(13.), Some(17.));
        assert_eq!(tr.value(17.), 0.);
        assert_eq!(tr.value(21.), 0.);
        Ok(())
    }

    #[test]
    fn same_time_reversal_survives_cancellation_and_checkpoint() -> Result<()> {
        use crate::disk_io::{Decoder, Encoder};
        let fresh = || Transition::new(Node(0), -0., 3., 8., 4.);
        let mut tr = fresh();
        tr.drive(0., 4., 0.01, false, None)?;
        tr.drive(2., 1., 0.01, false, None)?;
        assert_eq!(tr.next_break(5.), None);
        let mut bytes = Encoder(Vec::new());
        tr.encode(&mut bytes)?;
        let mut restored = fresh();
        restored.decode(&mut Decoder(&bytes.0))?;
        assert_eq!(
            restored.interrupted.unwrap().origin.to_bits(),
            (-0.0_f64).to_bits()
        );
        restored.drive(2., 0., 0.01, false, None)?;
        assert_eq!(restored.next_break(5.), Some(6.));
        restored.drive(2.5, 8., 0.01, false, None)?;
        assert_eq!(restored.value(5.5), 0.5);
        assert_eq!(restored.slope(5.5), 1.);
        Ok(())
    }

    #[test]
    fn successive_retargets_preserve_the_full_swing_until_completion() -> Result<()> {
        let mut tr = Transition::new(Node(0), 0., 0., 8., 4.);
        tr.drive(0., 4., 0.01, false, None)?;
        tr.drive(2., 8., 0.01, false, None)?;
        assert_eq!(tr.value(2.), 1.);
        assert_eq!(tr.slope(2.), 1.);
        tr.drive(3., 16., 0.01, false, None)?;
        assert_eq!(tr.value(3.), 2.);
        assert_eq!(tr.slope(3.), 2.);
        tr.drive(4., 0., 0.01, false, None)?;
        assert_eq!(tr.value(4.), 4.);
        assert_eq!(tr.slope(4.), -4.);
        tr.drive(4.5, 8., 0.01, false, None)?;
        assert_eq!(tr.value(4.5), 2.);
        assert_eq!(tr.slope(4.5), 1.);
        assert_eq!(tr.next_break(4.5), Some(10.5));
        tr.drive(10.5, 12., 0.01, false, None)?;
        assert_eq!(tr.next_break(10.5), Some(18.5));
        Ok(())
    }

    #[test]
    fn interrupting_at_the_current_level_cancels_the_ramp() -> Result<()> {
        let mut tr = Transition::new(Node(0), 0., 0., 4., 8.);
        tr.drive(0., 1., 0.01, false, None)?;
        tr.drive(2., 0.5, 0.01, false, None)?;
        assert_eq!(tr.next_break(2.), None);
        assert_eq!(tr.value(3.), 0.5);
        tr.drive(3., -0., 0.01, false, None)?;
        assert_eq!(tr.next_break(3.), Some(11.));
        assert_eq!(tr.value(11.).to_bits(), (-0.0_f64).to_bits());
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
        let held = b.node("held");
        let sampled = b.transition_voltage(held, GROUND, -1., 0., 0.25, 0.5)?;
        let mut g = guard(vin, 0., EventKind::Rising);
        g.drive_transition(id, 1.)?;
        g.drive_transition_sampled_at(sampled, vin, GROUND, None)?;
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
            assert_eq!(sim.voltage(held), -0.5);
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

    #[test]
    fn sampled_transition_uses_dc_and_right_limit_jump_voltages() -> Result<()> {
        let build = |reverse| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [p, n, out] = ["p", "n", "out"].map(|name| b.node(name));
            b.voltage(n, GROUND, Source::Dc(0.25));
            b.resistor(p, n, 1.);
            let port = b.norton_port_between(p, n, None, 1., 0.)?;
            let id = b.transition_voltage(out, GROUND, -1., 0.5, 0.25, 0.25)?;
            let mut above = guard(n, 0., EventKind::Above);
            above.drive_transition_sampled_at(id, GROUND, n, None)?;
            let mut edge = guard(p, 0.5, EventKind::Rising);
            let (p, n) = if reverse { (n, p) } else { (p, n) };
            edge.drive_transition_sampled_at(id, p, n, None)?;
            let sim = Simulator::new(
                b.build()?,
                Config {
                    adaptive: false,
                    initial_step: 0.25,
                    max_step: 0.25,
                    ..Default::default()
                },
                vec![above, edge],
                true,
            )?;
            Ok((sim, port, out))
        };
        let (mut sim, port, out) = build(false)?;
        assert_eq!(sim.voltage(out), -0.25);
        sim.advance(0.25)?;
        assert_eq!(sim.set_norton_drive(port, 0., 1.)?.len(), 1);
        sim.advance(0.5)?;
        // The input moves again during the delay, without another rising edge.
        assert!(sim.set_norton_drive(port, 0., 2.)?.is_empty());
        sim.advance(1.)?;
        assert_eq!(sim.voltage(out), 1.);

        let original = crate::AnalogSolverBridge::new(build(false)?.0, 1., 2)?;
        let mut reversed = crate::AnalogSolverBridge::new(build(true)?.0, 1., 2)?;
        assert!(reversed
            .restore_checkpoint(&original.checkpoint()?)
            .is_err());
        Ok(())
    }
}
