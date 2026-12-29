//! Transient operators for event-driven Verilog-AMS voltage contributions.
use crate::{
    circuit::{pwl_slope, pwl_value},
    error, Logic, Node, Result, SourceLine,
};
use std::sync::Arc;

mod rng;
mod runtime;
pub use rng::VamsRng;
use runtime::VamsRuntime;
pub use runtime::{StatefulEventEvaluator, VamsEvent};

// Epoch-based timer ticks and accumulated ramp ends can round differently.
const EVENT_ULPS: u64 = 4;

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
    // The first bank entry carries the shared instance table and output log.
    // The bank is already part of every trial, snapshot and disk checkpoint.
    runtime: Option<Arc<VamsRuntime>>,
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
        if let Some(runtime) = &self.runtime {
            runtime.encode(w);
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
        if let Some(runtime) = &mut self.runtime {
            Arc::make_mut(runtime).decode(r)?;
        }
        Ok(())
    }

    pub(crate) fn bandwidth(&self) -> f64 {
        0.35 / self.rise.min(self.fall)
    }
    pub(crate) fn hash_params(&self, h: &mut crate::fingerprint::Digest) {
        // Including the declared origin versions the checkpoint layout while
        // keeping the key independent of the ramp in flight.
        h.numbers(&[self.delay, self.rise, self.fall, self.initial]);
        if let Some(runtime) = &self.runtime {
            runtime.hash_params(h);
        }
    }
    pub(crate) fn point_bytes(&self) -> usize {
        self.points.capacity() * std::mem::size_of::<(f64, f64)>()
            + self.writers.capacity() * std::mem::size_of::<(f64, Option<SourceLine>)>()
            + self.runtime.as_deref().map_or(0, VamsRuntime::point_bytes)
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
            runtime: None,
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
            let (from, interrupted) = match (self.interrupted, self.points.as_slice()) {
                (Some(ramp), _) if ramp.time == t => (ramp.from, Some(ramp)),
                (_, [.., (begin, _), (end, _)]) if *begin < start && start < *end => {
                    // A coincident tick completes the full swing. Use the exact
                    // destination as the origin of the next ramp.
                    if end.to_bits() - start.to_bits() <= EVENT_ULPS {
                        (self.target, None)
                    } else {
                        let ramp = InterruptedRamp {
                            time: t,
                            from: self.value(start),
                            origin: self.origin,
                            target: self.target,
                        };
                        (ramp.from, Some(ramp))
                    }
                }
                _ => (self.value(start), None),
            };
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
    /// Slot image before the first event when the initial voltage sources
    /// include provisional values needed only for the first bias solve.
    fn initial_slots(&self) -> Option<&[f64]> {
        None
    }

    /// Output terminals of charges controlled by held slots or ramps.
    fn charge_branches(&self) -> &[(Node, Node)] {
        &[]
    }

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
enum Evaluator {
    Plain(Arc<dyn EventEvaluator>),
    Stateful(usize, Arc<dyn StatefulEventEvaluator>),
}

#[derive(Clone, Debug)]
pub(crate) struct EventBinding {
    triggers: Vec<Trigger>,
    slots: Vec<TransitionId>,
    ramps: Vec<TransitionId>,
    evaluator: Evaluator,
    charge_nodes: Vec<(Node, TransitionId)>,
}

impl EventBinding {
    pub(crate) fn bind_charge_nodes(&mut self, node: impl Fn(TransitionId) -> Option<Node>) {
        self.charge_nodes = self
            .slots
            .iter()
            .chain(&self.ramps)
            .filter_map(|&id| Some((node(id)?, id)))
            .collect();
    }
}

impl crate::CircuitBuilder {
    pub fn bind_events(
        &mut self,
        triggers: Vec<Trigger>,
        slots: Vec<TransitionId>,
        ramps: Vec<TransitionId>,
        evaluator: Arc<dyn EventEvaluator>,
    ) -> Result<()> {
        self.bind_evaluator(triggers, slots, ramps, |_| Ok(Evaluator::Plain(evaluator)))
    }

    /// Bind one instance with a solver-owned random stream and `$strobe`
    /// history. Use the full hierarchical path, independent of work order.
    pub fn bind_stateful_events(
        &mut self,
        instance_path: &str,
        base_seed: u64,
        triggers: Vec<Trigger>,
        slots: Vec<TransitionId>,
        ramps: Vec<TransitionId>,
        evaluator: Arc<dyn StatefulEventEvaluator>,
    ) -> Result<()> {
        if instance_path.is_empty() {
            return Err(error("empty VAMS instance path"));
        }
        self.bind_evaluator(triggers, slots, ramps, |builder| {
            if builder.transitions.is_empty() {
                // A monitor with no voltage outputs still needs checkpoint
                // storage. One private held zero serves the whole bank.
                let node = builder.private_node();
                builder.transition_voltage(node, crate::GROUND, 0., 0., f64::MAX, f64::MAX)?;
            }
            let runtime = builder.transitions[0].runtime.get_or_insert_default();
            let instance = Arc::make_mut(runtime).register(instance_path.into(), base_seed)?;
            Ok(Evaluator::Stateful(instance, evaluator))
        })
    }

    fn bind_evaluator(
        &mut self,
        mut triggers: Vec<Trigger>,
        slots: Vec<TransitionId>,
        ramps: Vec<TransitionId>,
        bind: impl FnOnce(&mut Self) -> Result<Evaluator>,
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
        let evaluator = bind(self)?;
        self.event_bindings.push(EventBinding {
            triggers,
            slots,
            ramps,
            evaluator,
            charge_nodes: Vec::new(),
        });
        Ok(())
    }
}

impl crate::Circuit {
    fn triggers(&self) -> impl Iterator<Item = &Trigger> {
        self.event_bindings.iter().flat_map(|b| b.triggers.iter())
    }

    pub(crate) fn typed_guards(&self) -> impl Iterator<Item = &crate::SsE2l> {
        self.triggers().filter_map(|t| {
            if let Trigger::Guard(g) = t {
                Some(g)
            } else {
                None
            }
        })
    }

    fn first_tick_after(&self, t: f64) -> Option<f64> {
        self.triggers()
            .filter_map(|e| e.next_tick(t))
            .min_by(f64::total_cmp)
    }

    // Independent start + n * period calculations can round a common tick
    // differently. Land on the earliest tick and consume its whole group.
    // Reconstruct that boundary from the epochs, including on replay or at
    // an intervening stop. A stop just before the first tick consumes none.
    fn timer_cutoff(&self, t: f64) -> f64 {
        if t <= 0. {
            return t;
        }
        let before = f64::from_bits(t.to_bits().saturating_sub(EVENT_ULPS + 1));
        let Some(first) = self.first_tick_after(before).filter(|&tick| tick <= t) else {
            return t;
        };
        let mut through =
            f64::from_bits((first.to_bits() + EVENT_ULPS).min(f64::INFINITY.to_bits()));
        // Never merge successive ticks of the same clock.
        for trigger in self.triggers() {
            if let Some(next) = trigger
                .next_tick(before)
                .filter(|&tick| tick <= through)
                .and_then(|tick| trigger.next_tick(tick))
            {
                through = through.min(next.next_down());
            }
        }
        through.max(t)
    }

    pub(crate) fn next_timer(&self, t: f64) -> Option<f64> {
        self.first_tick_after(self.timer_cutoff(t))
    }

    pub(crate) fn schedule_timers(&self, actions: &mut Vec<Assignment>, start: f64, end: f64) {
        let after = self.timer_cutoff(start);
        let through = self.timer_cutoff(end);
        self.schedule_events(actions, |_, e| {
            e.next_tick(after).is_some_and(|tick| tick <= through)
        });
    }

    pub(crate) fn charge_guard(&self, guard: &crate::SsE2l) -> bool {
        guard.actions().iter().any(|a| {
            matches!(a, Assignment::Event { model, .. } if !self.event_bindings[*model].charge_nodes.is_empty())
        })
    }

    pub(crate) fn uic_event_branches(&self) -> impl Iterator<Item = (Node, Node)> + '_ {
        self.event_bindings.iter().flat_map(|b| match &b.evaluator {
            Evaluator::Plain(vm) => vm.charge_branches().iter().copied(),
            Evaluator::Stateful(..) => [].iter().copied(),
        })
    }

    pub(crate) fn seed_uic_event_nodes(&self, state: &mut [f64]) {
        for b in self.event_bindings.iter() {
            for &(node, id) in &b.charge_nodes {
                state[node.0] = self.transitions[id.0].target;
            }
        }
    }

    pub(crate) fn schedule_events(
        &self,
        actions: &mut Vec<Assignment>,
        due: impl Fn(bool, &Trigger) -> bool,
    ) {
        for (model, b) in self.event_bindings.iter().enumerate() {
            for (event, trigger) in b.triggers.iter().enumerate() {
                if due(!b.charge_nodes.is_empty(), trigger) {
                    actions.push(Assignment::Event { model, event });
                }
            }
        }
        Self::order_events(actions);
    }

    pub(crate) fn order_events(actions: &mut [Assignment]) {
        // Preserve source order for coincident timers, above and cross.
        actions.sort_by_key(|a| match *a {
            Assignment::Event { model, event } => (model, event),
            _ => (usize::MAX, 0),
        });
    }

    // Restore provisional DC seeds before any blocking assignments run.
    // Only the first batch for this model contains an initial_step.
    pub(crate) fn restore_initial_slots(
        &mut self,
        actions: &[Assignment],
        min_step: f64,
    ) -> Result<bool> {
        let mut changed = false;
        for action in actions {
            let Assignment::Event { model, event } = *action else {
                continue;
            };
            let b = &self.event_bindings[model];
            if !matches!(b.triggers[event], Trigger::Initial) {
                continue;
            }
            let Evaluator::Plain(vm) = &b.evaluator else {
                continue;
            };
            if let Some(values) = vm.initial_slots() {
                if values.len() != b.slots.len() {
                    return Err(error("invalid initial VAMS slot count"));
                }
                let bank = Arc::make_mut(&mut self.transitions);
                for (id, &value) in b.slots.iter().zip(values) {
                    changed |= bank[id.0].drive(0., value, min_step, true, None)?;
                }
            }
        }
        Ok(changed)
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
        let mut effects = None;
        let levels = match &b.evaluator {
            Evaluator::Plain(vm) => vm.fire(event, time, x, &mut slots)?,
            Evaluator::Stateful(instance, vm) => {
                let runtime = self.transitions[0].runtime.as_ref().unwrap();
                let mut trial = runtime.begin(*instance, time)?;
                let levels = vm.fire(event, time, x, &mut slots, &mut trial)?;
                effects = Some(trial);
                levels
            }
        };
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
        if let Some(trial) = effects {
            let effects_changed = Arc::make_mut(bank[0].runtime.as_mut().unwrap()).commit(trial);
            // Initialization edits the live bank. Only drive changes need
            // another DC solve. Transient endpoints publish the trial bank
            // via event projection, even for a monitor. Timers are scheduled
            // once per endpoint and settling consumes each guard edge once.
            changed |= !initial && effects_changed;
        }
        Ok(changed)
    }
}

#[cfg(test)]
#[path = "vams_tests.rs"]
mod tests;
