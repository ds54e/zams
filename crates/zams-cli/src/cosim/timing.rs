//! Minimum setup and hold margins for committed analog and delivered logic edges.
use super::{
    checkpoint, jitter::Crossings, AnalogSolverBridge, Logic, Node, PhysTime, Result, SvTick, Tick,
};
use std::io::Read;
use zams_solve::{voltage, CommittedSegment, STARTUP_VNTOL};

pub(super) struct Request {
    pub name: String,
    pub kind: Kind,
    pub pins: [String; 2], // data, clock
    pub edges: [Option<bool>; 2],
    pub limits_ps: [Option<f64>; 2],
    pub report_only: bool, // setup, hold
}

fn labels(name: &str, kind: Kind) -> impl Iterator<Item = String> + '_ {
    ["physical", "wire"].into_iter().flat_map(move |domain| {
        kind.names()
            .map(|check| format!("timing_{name}_{domain}_{check}_slack_s"))
    })
}

impl Request {
    pub fn labels(&self) -> impl Iterator<Item = String> + '_ {
        labels(&self.name, self.kind)
    }
}

pub(super) struct Pin {
    pub wire_only: bool,
    pub receiver: bool,
    pub transfer: super::map::Transfer,
    pub group: usize,
    pub slot: usize,
    pub pad: Node,
    pub reference: Node,
    pub rail: Option<Node>, // Live span for ratiometric receivers
    pub levels: [f64; 2],   // falling and rising
}

impl Pin {
    fn initial_level(&self, values: [f64; 3]) -> Option<bool> {
        if self.residual(values, true) >= 0. {
            Some(true)
        } else if self.residual(values, false) <= 0. {
            Some(false)
        } else {
            None
        }
    }

    fn startup(&self, values: [f64; 3]) -> Transition {
        // Equality initializes a level but does not confirm a crossing.
        if self.residual(values, true) > 0. {
            Transition::SupplyRise
        } else {
            Transition::Initial(self.initial_level(values))
        }
    }

    fn startup_on_segment(&self, seg: &CommittedSegment<'_>) -> Option<PhysTime> {
        fn first_positive(
            seg: &CommittedSegment<'_>,
            value: impl Fn(&[f64]) -> f64,
        ) -> Option<PhysTime> {
            let mut first = None;
            Crossings(Some(false)).segment(seg, value, &mut |at, rising| {
                if rising {
                    first.get_or_insert(at);
                }
            });
            first
        }
        // Leakage of either sign can persist while the rails coincide.
        // A pad following VDD may never cross either threshold. A capacitive
        // pull-up that lags below VIL by more than 1 µV confirms a real low.
        let low = first_positive(seg, |x| {
            -self.residual(self.nodes().map(|n| voltage(x, n)), false) - STARTUP_VNTOL
        });
        let clear = first_positive(seg, |x| {
            voltage(x, self.pad) - voltage(x, self.reference) - STARTUP_VNTOL
        });
        low.into_iter().chain(clear).min()
    }

    fn residual(&self, [pad, reference, rail]: [f64; 3], high: bool) -> f64 {
        let level = self.levels[usize::from(high)];
        pad - reference
            - if self.rail.is_some() {
                level * (rail - reference)
            } else {
                level
            }
    }

    fn nodes(&self) -> [Node; 3] {
        [
            self.pad,
            self.reference,
            self.rail.unwrap_or(self.reference),
        ]
    }
}

struct Signal {
    pin: Pin,
    edge: Option<bool>,
    sides: [Crossings; 2],
    delivered: Option<bool>,
    level: Option<bool>,
    startup: Startup,
    departure: Option<PhysTime>,
    peak: f64,
    runt: Option<(f64, PhysTime)>,
    runts: u64,
}

// A clock or enable can clear the leakage limit before
// reaching VIH. Its receiver may respond several exchanges later.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Startup {
    Normal,
    InBand,
    // An active-high enable still has its provisional wire low. Wait
    // through startup X, then count a real rise from that low.
    AwaitKnown,
    AwaitReceiver,
    FellBeforeDelivery,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum DataState {
    Stable,
    Departing,
    InTransition,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Kind {
    SetupHold,
    Pulse,
    NonOverlap,
}
impl Kind {
    fn names(self) -> [&'static str; 2] {
        match self {
            Self::SetupHold => ["setup", "hold"],
            Self::Pulse => ["high", "low"],
            Self::NonOverlap => ["non_overlap_ab", "non_overlap_ba"],
        }
    }
}

#[derive(Clone, Copy)]
struct Row {
    data: PhysTime,
    clock: PhysTime,
    cycle: u64,
}
impl Row {
    fn gap(self, setup: bool, tick: Tick) -> f64 {
        if setup {
            self.clock.diff_sec(self.data, tick.seconds())
        } else {
            self.data.diff_sec(self.clock, tick.seconds())
        }
    }
}
#[derive(Default)]
struct History {
    last: [Option<PhysTime>; 2],
    // Previous data arrival for setup, or the peer fall before a provisional high.
    prior: Option<PhysTime>,
    cycles: u64,
    rows: [[Option<Row>; 5]; 2],
    // Setup waits for an arrival or runt. For non-overlap these slots
    // hold the worst peer pulses that ended against a provisional high.
    pending: [Option<Row>; 5],
    // Start of a high phase for non-overlap, or an X/Z interval for wire setup/hold.
    // For physical setup/hold, retain the first data departure and the
    // corresponding launch tick until the in-flight clock resolves.
    since: [Option<PhysTime>; 2],
    provisional: [bool; 2],
    end: PhysTime,
}

impl History {
    fn record(&mut self, k: usize, row: Row, kind: Kind) {
        Self::insert(&mut self.rows[k], row, kind == Kind::SetupHold && k == 0);
    }

    fn insert(rows: &mut [Option<Row>; 5], row: Row, setup: bool) {
        let key = |r: Row| r.gap(setup, Tick::Ps);
        let mut next = Some(row);
        for slot in rows {
            let Some(r) = next else { break };
            if slot.is_none_or(|s| (key(r), r.clock) < (key(s), s.clock)) {
                std::mem::swap(slot, &mut next);
            }
        }
    }

    fn depart(&mut self, at: PhysTime) {
        // A departure closes the hold window even if the data never
        // reaches the opposite threshold. Only setup needs the arrival.
        if let Some(clock) = self.last[1].take() {
            self.record(
                1,
                Row {
                    data: at,
                    clock,
                    cycle: self.cycles,
                },
                Kind::SetupHold,
            );
        }
    }
    fn arrive(&mut self, at: PhysTime, runt: bool) {
        // The first five captures suffice for worst setup, but only
        // the latest capture can coincide with the data arrival.
        if !runt {
            if let Some(clock) = self.last[1].filter(|&t| super::jitter::coincident(at, t)) {
                self.depart(clock);
            }
        }
        for row in std::mem::take(&mut self.pending).into_iter().flatten() {
            // A capture inside a runt waits for the return to a valid
            // level. The return is not a new edge for later captures.
            let arrival = if super::jitter::coincident(at, row.clock) {
                self.last[0]
            } else {
                Some(at)
            };
            if let Some(data) = arrival {
                self.record(0, Row { data, ..row }, Kind::SetupHold)
            }
        }
        if !runt {
            self.prior = self.last[0].replace(at);
        }
    }

    // A finite-slew output may have both departed and arrived during
    // replay. Use the arrival before launch for setup and the first
    // departure at or after launch for hold.
    fn capture_launch(&mut self, clock: PhysTime, departure: Option<PhysTime>) {
        self.cycles += 1;
        self.last[1] = Some(clock);
        let setup = if self.last[0].is_some_and(|t| t >= clock) {
            self.prior
        } else {
            self.last[0]
        };
        if let Some(data) = setup {
            self.record(
                0,
                Row {
                    data,
                    clock,
                    cycle: self.cycles,
                },
                Kind::SetupHold,
            );
        }
        if let Some(at) = departure {
            self.depart(at);
        }
    }

    fn seed_high(&mut self, i: usize, at: PhysTime) {
        if self.since[i].is_none() {
            self.since[i] = Some(at);
            self.provisional[i] = true;
            // A later peer pulse may replace last before delivery. Only a
            // confirmed peer can have fallen, so at most one pin needs this.
            self.prior = self.last[1 - i];
        }
    }

    fn resolve_high(&mut self, i: usize, keep: bool) {
        if !std::mem::take(&mut self.provisional[i]) {
            return;
        }
        let prior = self.prior.take();
        if keep {
            // A filtered rise from the band leaves the wire asserted. Its
            // first VIL starts a real phase, unlike the seed at tick zero.
            self.last[1 - i] = prior;
            if let Some(at) = self.since[i].filter(|&t| t != PhysTime(0)) {
                self.edge(Kind::NonOverlap, i, true, at, at, DataState::Stable);
            }
            for row in std::mem::take(&mut self.pending).into_iter().flatten() {
                self.record(1 - i, row, Kind::NonOverlap);
            }
        } else {
            self.since[i] = None;
            self.pending.fill(None);
        }
    }

    fn overlap(&mut self, falling: usize, at: PhysTime) {
        let [Some(a), Some(b)] = self.since else {
            return;
        };
        // Only the interval where both phases are high is an overlap.
        let row = Row {
            data: a.max(b),
            clock: at,
            cycle: self.cycles,
        };
        if self.provisional[1 - falling] {
            Self::insert(&mut self.pending, row, false);
        } else {
            self.record(falling, row, Kind::NonOverlap);
        }
    }

    fn edge(
        &mut self,
        kind: Kind,
        i: usize,
        high: bool,
        near: PhysTime,
        at: PhysTime,
        data: DataState,
    ) {
        match kind {
            Kind::SetupHold if i == 0 => self.arrive(at, false),
            Kind::SetupHold => {
                self.cycles += 1;
                self.last[1] = Some(at);
                let row = Row {
                    data: at,
                    clock: at,
                    cycle: self.cycles,
                };
                if data == DataState::InTransition {
                    if let Some(slot) = self.pending.iter_mut().find(|r| r.is_none()) {
                        *slot = Some(row)
                    }
                } else if self.last[0].is_some_and(|t| super::jitter::coincident(t, at)) {
                    self.record(1, row, kind);
                    if let Some(data) = self.prior {
                        self.record(0, Row { data, ..row }, kind)
                    }
                    self.last[1] = None;
                } else if let Some(data) = self.last[0] {
                    self.record(0, Row { data, ..row }, kind)
                }
                // At the instant of departure the old level still supplies
                // setup, but the new hold window has zero width.
                if data == DataState::Departing {
                    self.depart(at);
                }
            }
            Kind::Pulse => {
                if i != 0 {
                    return;
                }
                self.cycles += 1;
                if let Some(clock) = self.last[0].replace(at) {
                    self.record(
                        usize::from(high),
                        Row {
                            data: near,
                            clock,
                            cycle: self.cycles,
                        },
                        kind,
                    )
                }
            }
            Kind::NonOverlap => {
                let other = 1 - i;
                if high {
                    self.cycles += 1;
                    self.since[i] = Some(near);
                    if let Some(clock) = self.last[other].take() {
                        self.record(
                            other,
                            Row {
                                clock,
                                data: near,
                                cycle: self.cycles,
                            },
                            kind,
                        )
                    }
                } else {
                    self.overlap(i, at);
                    // Retain the gap origin in case the peer follows VDD.
                    if self.since[other].is_none() || self.provisional[other] {
                        self.last[i] = Some(at)
                    }
                    self.since[i] = None;
                }
            }
        }
    }
}

enum Transition {
    Initial(Option<bool>),
    SupplyRise,
    Departure { rising: bool, voltage: f64 },
    Arrival(bool),
}

impl Transition {
    fn crossing(high: bool, rising: bool, voltage: f64) -> Self {
        if high == rising {
            Self::Arrival(rising)
        } else {
            Self::Departure { rising, voltage }
        }
    }
}

pub(super) struct Check {
    name: String,
    kind: Kind,
    signals: [Signal; 2],
    limits: [Option<PhysTime>; 2],
    binding: bool,
    physical: History,
    wire: History,
    wire_sample: Option<[Option<Logic>; 2]>,
    pending: Vec<(PhysTime, usize, Transition)>,
    extrema: Vec<(PhysTime, usize, f64)>,
}
impl Check {
    pub fn bind(req: &Request, quantum: Tick, pin: impl Fn(&str) -> Result<Pin>) -> Result<Self> {
        let signal = |i: usize| -> Result<_> {
            Ok(Signal {
                pin: pin(&req.pins[i])?,
                edge: req.edges[i],
                sides: Default::default(),
                delivered: None,
                level: None,
                startup: Startup::Normal,
                departure: None,
                peak: 0.,
                runt: None,
                runts: 0,
            })
        };
        let limit = |ps| PhysTime::from_sec(ps, 1. / quantum.per_ps() as f64);
        Ok(Self {
            name: req.name.clone(),
            kind: req.kind,
            signals: [signal(0)?, signal(1)?],
            limits: [
                req.limits_ps[0].map(limit).transpose()?,
                req.limits_ps[1].map(limit).transpose()?,
            ],
            binding: !req.report_only,
            physical: History::default(),
            wire: History::default(),
            wire_sample: None,
            pending: vec![],
            extrema: vec![],
        })
    }
    fn wire_only(&self) -> bool {
        self.signals.iter().any(|s| s.pin.wire_only)
    }

    pub fn pair(&self, group: usize) -> Option<[Node; 2]> {
        let [data, clock] = &self.signals;
        (!self.wire_only() && data.pin.group == group && clock.pin.group == group)
            .then_some([data.pin.pad, clock.pin.pad])
    }

    fn require_seal(&self) -> Result<()> {
        if self.wire_sample.is_some() {
            return Err(format!("timing check {} has an unsealed DRIVE", self.name).into());
        }
        Ok(())
    }

    pub fn wire(&mut self, tick: SvTick, drives: &[Option<Logic>], senses: &[Logic]) -> Result<()> {
        self.require_seal()?;
        self.wire.end = PhysTime::at(tick);
        let bits = self.signals.each_ref().map(|s| {
            let slot = s.pin.slot;
            if s.pin.receiver {
                Some(senses[slot - drives.len()])
            } else {
                drives[slot]
            }
        });
        // Each DRIVE has one seal before the next exchange or checkpoint.
        // Wait for that pad sample to distinguish power-up from a real edge.
        if self.wire_only() {
            self.record_wire(bits);
        } else {
            self.wire_sample = Some(bits);
        }
        Ok(())
    }

    fn record_wire(&mut self, mut bits: [Option<Logic>; 2]) {
        // Restore both provisional phases before either can end on this DRIVE.
        for (i, (s, bit)) in self.signals.iter_mut().zip(&mut bits).enumerate() {
            if s.pin.receiver && s.suppress_seed(self.kind, *bit, &mut self.wire, i) {
                *bit = None;
            }
        }
        let at = self.wire.end;
        let mut data = DataState::Stable;
        let mut drive_changed = false;
        let immediate = self.physical.last[0] == Some(at) || self.signals[0].departure == Some(at);
        for (i, (s, bit)) in self.signals.iter_mut().zip(bits).enumerate() {
            let high = match bit {
                Some(Logic::Low) => false,
                Some(Logic::High) => true,
                // Ignore startup X/Z until this wire has a known level.
                // Thereafter only a known low rules out an active phase.
                Some(Logic::X | Logic::Z)
                    if self.kind == Kind::NonOverlap && s.delivered.is_some() =>
                {
                    true
                }
                Some(Logic::X | Logic::Z) if self.kind == Kind::SetupHold => {
                    // Keep the last known bit to distinguish a return to the
                    // same level from an edge when the wire becomes valid.
                    let start = *self.wire.since[i].get_or_insert(at);
                    if i == 0 {
                        data = s.data_state(at, s.delivered, Some(start));
                        if data == DataState::Departing {
                            self.wire.depart(at);
                        }
                    }
                    continue;
                }
                _ => continue,
            };
            let previous = s.delivered.replace(high);
            if previous.is_none() && high && self.kind == Kind::NonOverlap {
                self.wire.since[i] = Some(at);
            }
            let resolved = self.kind == Kind::SetupHold && self.wire.since[i].take().is_some();
            if previous == Some(high) {
                if resolved && i == 0 {
                    self.wire.arrive(at, true);
                }
                continue;
            }
            if previous.is_none() && !resolved {
                continue;
            }
            // Only a selected clock edge may arm a launch during replay.
            if !s.qualifies(high) {
                if resolved && i == 0 && previous.is_none() {
                    self.wire.pending.fill(None);
                }
                continue;
            }
            if i == 0 && self.kind == Kind::SetupHold && !resolved {
                self.wire.depart(at);
                drive_changed = !s.pin.receiver
                    && s.data_state(at, s.logical_level(), s.departure) != DataState::InTransition;
            }
            // OPEN delivered this clock and DRIVE changed the data. Landing
            // on DRIVE can move the analog root past the tick on replay.
            // Bound only this unfinished receiver excursion, never unrelated
            // pad edges that happen to be close together.
            if i == 1
                && drive_changed
                && s.pin.receiver
                && s.departure.is_some()
                && s.logical_level() == Some(!high)
            {
                self.physical.since = [immediate.then_some(at), Some(at)];
            }
            self.wire.edge(self.kind, i, high, at, at, data);
        }
    }

    pub fn segment(&mut self, group: usize, seg: &CommittedSegment<'_>) {
        if self.wire_only() {
            return;
        }
        for (i, s) in self
            .signals
            .iter_mut()
            .enumerate()
            .filter(|(_, s)| s.pin.group == group)
        {
            // The excursion can start and return entirely between public seals.
            // Include the quadratic vertex as well as both clipped endpoints.
            let step = seg.step;
            let v = |x: &[f64]| voltage(x, s.pin.pad) - voltage(x, s.pin.reference);
            let q = zams_solve::Quadratic::through(
                v(&step.first),
                v(&step.stage),
                v(&step.last),
                step.middle,
            );
            let (lo, hi) = (seg.fraction(seg.start), seg.fraction(seg.end));
            self.extrema.push((seg.start, i, q.at(lo)));
            let vertex = -q.b / (2. * q.a);
            if lo < vertex && vertex < hi {
                let span = seg.end.0 - seg.start.0;
                let offset = ((vertex - lo) / (hi - lo) * span as f64) as u128;
                self.extrema
                    .push((PhysTime(seg.start.0 + offset.min(span)), i, q.at(vertex)));
            }
            self.extrema.push((seg.end, i, q.at(hi)));
            let start = if s.seeded() {
                let Some(at) = s.pin.startup_on_segment(seg) else {
                    continue;
                };
                Some(at)
            } else {
                None
            };
            let mut next = seg.end;
            for high in [false, true] {
                let value = |x: &[f64]| s.pin.residual(s.pin.nodes().map(|n| voltage(x, n)), high);
                s.sides[usize::from(high)].segment(seg, value, &mut |at, rising| {
                    if start.is_none_or(|t| at > t && !super::jitter::coincident(at, t)) {
                        next = next.min(at);
                        let event = Transition::crossing(high, rising, q.at(seg.fraction(at)));
                        self.pending.push((at, i, event));
                    }
                });
            }
            if let Some(at) = start {
                // The pad can clear the leakage limit and VIH together.
                // Decide on the open interval before the next crossing,
                // but date the transition at the release itself.
                let u = (seg.fraction(at) + seg.fraction(next)) * 0.5;
                let values = s.pin.nodes().map(|n| match seg.right_limit {
                    Some(x) if at == seg.end => voltage(x, n),
                    _ => step.node_at(n, u),
                });
                self.pending.push((at, i, s.pin.startup(values)));
            }
        }
    }

    pub fn seal(&mut self, solver: &AnalogSolverBridge, at: PhysTime) -> Result<()> {
        if self.wire_only() {
            return Ok(());
        }
        self.physical.end = at;
        for (i, s) in self.signals.iter_mut().enumerate() {
            let [a, b, c] = s
                .pin
                .nodes()
                .map(|n| solver.group_voltage_at(s.pin.group, at, n));
            let values @ [pad, reference, rail] = [a?, b?, c?];
            let voltage = pad - reference;
            self.extrema.push((at, i, voltage));
            if s.seeded() {
                // A settled jump can release the seed without a crossing.
                if voltage <= STARTUP_VNTOL && s.pin.residual(values, false) >= -STARTUP_VNTOL {
                    continue;
                }
                self.pending.push((at, i, s.pin.startup(values)));
            } else if at == PhysTime(0)
                && s.level.is_none()
                && !self.pending.iter().any(|e| e.1 == i)
            {
                if s.pin.rail.is_some() && zams_solve::at_collapsed_low_rail(pad, rail, reference) {
                    // Neither threshold has a confirmed side at power-up.
                    s.level = Some(false);
                    continue;
                }
                s.level = s.pin.initial_level(values);
                if self.kind == Kind::NonOverlap {
                    match s.logical_level() {
                        Some(true) => self.physical.since[i] = Some(at),
                        // Already past the near threshold. Only a subsequent
                        // high arrival confirms the phase and uses this start.
                        None => s.departure = Some(at),
                        Some(false) => (),
                    }
                }
            }
            for high in [false, true] {
                s.sides[usize::from(high)].sample(
                    at,
                    s.pin.residual(values, high),
                    &mut |at, rising| {
                        self.pending
                            .push((at, i, Transition::crossing(high, rising, voltage)))
                    },
                );
            }
        }
        // Merge independently committed islands. At a discontinuity visit
        // thresholds in the direction of travel before sampling the clock.
        self.pending
            .sort_by_key(|(t, i, event)| (*t, *i, matches!(event, Transition::Arrival(_))));
        self.extrema.sort_by_key(|e| e.0);
        let mut samples = self.extrema.drain(..).peekable();
        for (at, i, event) in self.pending.drain(..) {
            while let Some((_, pin, v)) = samples.next_if(|e| e.0 <= at) {
                self.signals[pin].sample_peak(v);
            }

            let data = &self.signals[0];
            let state = data.data_state(at, data.logical_level(), data.departure);
            let s = &mut self.signals[i];
            let initialize = (self.kind == Kind::SetupHold && i == 1)
                || (self.kind == Kind::NonOverlap
                    && matches!(s.pin.transfer, super::map::Transfer::Invert));
            let in_band = s.startup == Startup::InBand;
            let event = match event {
                Transition::SupplyRise if initialize => Transition::Initial(Some(true)),
                Transition::Arrival(high) if in_band => Transition::Initial(Some(high)),
                _ => event,
            };
            let rising = match event {
                Transition::Initial(level) => {
                    s.level = level;
                    if self.kind == Kind::NonOverlap && s.pin.receiver && level.is_none() {
                        // Neither polarity counts a startup X. Discard any
                        // earlier overlap with an inverted low.
                        self.wire.resolve_high(i, false);
                        if !initialize {
                            s.startup = Startup::AwaitKnown;
                        }
                    }
                    if initialize {
                        s.startup = match level {
                            None => Startup::InBand,
                            Some(true) if s.pin.receiver => {
                                if self.kind == Kind::SetupHold {
                                    self.wire.since[i] = None;
                                }
                                Startup::AwaitReceiver
                            }
                            _ => Startup::Normal,
                        };
                    }
                    if self.kind == Kind::NonOverlap && in_band && level == Some(false) {
                        // The first fall to VIL ends the gap from the peer's
                        // last fall even if the inverted wire was already high.
                        self.physical.edge(self.kind, i, true, at, at, state);
                        if s.delivered == Some(true) {
                            self.wire.edge(self.kind, i, true, at, at, state);
                        }
                    } else if self.kind == Kind::NonOverlap && s.logical_level() == Some(true) {
                        self.physical.since[i] = Some(at);
                        if initialize && s.pin.receiver && s.delivered == Some(true) {
                            // The inverted low was already on the wire at power-up.
                            self.wire.resolve_high(i, true);
                            self.wire.since[i].get_or_insert(at);
                        }
                    }
                    continue;
                }
                Transition::SupplyRise => true,
                Transition::Arrival(false) if s.startup == Startup::AwaitReceiver => {
                    // The pad can also rise again before the next DRIVE.
                    if self.kind == Kind::NonOverlap && s.delivered == Some(true) {
                        // If it powered up in band, the first VIL is the
                        // earliest possible start of the inverted phase.
                        self.wire.seed_high(i, at);
                    }
                    s.startup = Startup::FellBeforeDelivery;
                    false
                }
                Transition::Departure { rising, .. } | Transition::Arrival(rising) => rising,
            };
            let logical = rising ^ matches!(s.pin.transfer, super::map::Transfer::Invert);
            let qualifies = s.qualifies(logical);
            let initial = s.level.is_none();
            let level = *s.level.get_or_insert(!rising);
            if let Transition::Departure { voltage, .. } = event {
                if level != rising && s.departure.is_none() {
                    s.departure = Some(at);
                    s.peak = voltage;
                    if self.kind == Kind::SetupHold && i == 0 && qualifies {
                        if self.physical.since[1].is_some() {
                            self.physical.since[0].get_or_insert(at);
                        }
                        self.physical.depart(at)
                    }
                }
                continue;
            }
            let near = s.departure.take();
            // Wait for a real far-threshold arrival. A runt consumes the
            // bound too, so it cannot backdate a later clock.
            let launch = if self.kind == Kind::SetupHold && i == 1 {
                std::mem::take(&mut self.physical.since)
            } else {
                [None; 2]
            };
            if level == rising {
                if let Some(near) = near {
                    s.runts += 1;
                    s.runt = Some((s.peak, PhysTime(at.0 - near.0)));
                    if self.kind == Kind::SetupHold && i == 0 {
                        self.physical.arrive(at, true)
                    }
                }
                continue;
            }
            s.level = Some(rising);
            if initial && !qualifies && self.kind == Kind::SetupHold && i == 0 {
                // Only now is the direction of the initial transition known.
                self.physical.pending.fill(None);
            }
            if qualifies {
                if let [departure, Some(clock)] = launch {
                    self.physical.capture_launch(clock, departure);
                    continue;
                }
                self.physical
                    .edge(self.kind, i, logical, near.unwrap_or(at), at, state);
            }
        }
        for (_, pin, v) in samples {
            self.signals[pin].sample_peak(v);
        }
        if let Some(sample) = self.wire_sample.take() {
            self.record_wire(sample);
        }
        Ok(())
    }

    pub fn finish(&mut self) {
        if self.kind == Kind::NonOverlap {
            // At stop the earlier phase has not fallen yet. The overlap
            // already observed is a lower bound on the violation.
            for h in [&mut self.physical, &mut self.wire] {
                if !h.provisional.contains(&true) {
                    h.overlap(usize::from(h.since[1] < h.since[0]), h.end);
                }
            }
        }
    }

    pub fn report(&self, tick: Tick) -> impl Iterator<Item = (String, Option<f64>)> + '_ {
        labels(&self.name, self.kind).zip([&self.physical, &self.wire].into_iter().flat_map(
            move |h| {
                (0..2).map(move |k| {
                    h.rows[k][0].map(|r| {
                        r.gap(self.kind == Kind::SetupHold && k == 0, tick) - self.minimum(k, tick)
                    })
                })
            },
        ))
    }
    fn minimum(&self, k: usize, tick: Tick) -> f64 {
        self.limits[k]
            .unwrap_or_default()
            .diff_sec(PhysTime(0), tick.seconds())
    }

    fn domains(&self) -> impl Iterator<Item = (&'static str, &History)> {
        [("physical", &self.physical), ("wire", &self.wire)]
            .into_iter()
            .skip(usize::from(self.wire_only()))
    }

    fn limits(&self) -> impl Iterator<Item = (usize, &'static str, PhysTime)> + '_ {
        self.kind
            .names()
            .into_iter()
            .enumerate()
            .filter_map(|(k, kind)| Some((k, kind, self.limits[k]?)))
    }

    pub fn uncertainty_labels(&self) -> impl Iterator<Item = String> + '_ {
        self.domains().flat_map(move |(domain, _)| {
            self.limits().map(move |(_, kind, _)| {
                format!("timing_{}_{domain}_{kind}_uncertainty_s", self.name)
            })
        })
    }

    pub fn verdicts(&self, tick: Tick) -> Vec<crate::outcome::Check> {
        use crate::{outcome::Check, Exit};
        let mut checks = vec![];
        for (domain, h) in self.domains() {
            for (k, kind, limit) in self.limits() {
                let gap = h.rows[k][0].map(|r| r.gap(self.kind == Kind::SetupHold && k == 0, tick));
                let min = self.minimum(k, tick);
                let (exit, reason) = if gap.is_some_and(|g| g < min) {
                    (Exit::Fail, None)
                } else if self.kind == Kind::SetupHold && h.cycles > 0 {
                    if k == 1 && h.last[1].is_some_and(|c| h.end.0 - c.0 < limit.0) {
                        (Exit::Inconclusive, Some("hold window extends past stop"))
                    } else if k == 0 && h.pending[0].is_some() {
                        (Exit::Inconclusive, Some("data in transition at stop"))
                    } else {
                        (Exit::Ok, gap.is_none().then_some("quiet"))
                    }
                } else if gap.is_none() {
                    (Exit::Inconclusive, Some("no qualifying capture"))
                } else {
                    (Exit::Ok, None)
                };
                let mut check =
                    Check::new(format!("{}_{}_{}", self.name, domain, kind), kind, exit);
                check.binding = self.binding;
                check.unit = Some("s");
                check.value = gap;
                check.min = Some(min);
                check.margin = gap.map(|g| g - min);
                check.reason = reason.map(String::from);
                checks.push(check)
            }
        }
        checks
    }

    pub fn details(&self, tick: Tick, worst: usize) -> String {
        let mut domains = Vec::new();
        for (domain, h) in [("physical", &self.physical), ("wire", &self.wire)] {
            let mut rows = Vec::new();
            for (k, kind) in self.kind.names().into_iter().enumerate() {
                if self.limits[k].is_none() {
                    continue;
                }
                for r in h.rows[k].iter().flatten() {
                    rows.push((
                        r.gap(self.kind == Kind::SetupHold && k == 0, tick) - self.minimum(k, tick),
                        r.clock,
                        kind,
                        r,
                    ));
                }
            }
            rows.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(b.2)));
            let data=rows.iter().take(worst).map(|(slack,_,kind,r)|format!(r#"{{"kind":"{kind}","slack_s":{slack},"t_data":{},"t_clk":{},"cycle":{}}}"#,tick.measure_seconds(r.data),tick.measure_seconds(r.clock),r.cycle)).collect::<Vec<_>>().join(",");
            domains.push(format!(
                r#""{domain}":{{"captures":{},"worst":[{data}]}}"#,
                h.cycles
            ));
        }
        let runts = self
            .signals
            .iter()
            .enumerate()
            .filter_map(|(i, s)| {
                s.runt.map(|(peak, d)| {
                    format!(
                        r#"{{"pin":{i},"count":{},"peak_v":{peak},"duration_s":{}}}"#,
                        s.runts,
                        tick.measure_seconds(d)
                    )
                })
            })
            .collect::<Vec<_>>()
            .join(",");
        format!(
            r#"{{"name":{},{},"runts":[{runts}]}}"#,
            crate::quoted(&self.name),
            domains.join(",")
        )
    }

    pub fn save(&self, out: &mut Vec<u8>) -> Result<()> {
        self.require_seal()?;
        out.extend(b"TIM2");
        // A changed limit can reuse gaps. Changing the terminals or edge
        // selectors would assign those gaps to a different measurement.
        out.extend(self.history_identity());
        fn put(out: &mut Vec<u8>, time: Option<PhysTime>) {
            out.extend(time.map_or(u128::MAX, |t| t.0).to_le_bytes())
        }
        for (i, s) in self.signals.iter().enumerate() {
            for side in [s.sides[0].0, s.sides[1].0] {
                out.push(side.map_or(2, u8::from));
            }
            // Keep the provisional wire bit independent of the pad's startup
            // history. Both still fit in the two TIM2 level bytes.
            out.push(if self.wire.provisional[i] {
                3
            } else {
                s.delivered.map_or(2, u8::from)
            });
            out.push(match s.startup {
                Startup::Normal => s.level.map_or(2, u8::from),
                Startup::InBand => 3,
                Startup::AwaitReceiver => 4,
                Startup::FellBeforeDelivery => 5 + u8::from(s.level == Some(true)),
                Startup::AwaitKnown => 7 + s.level.map_or(2, u8::from),
            });
            put(out, s.departure);
            out.extend(s.peak.to_le_bytes());
            out.extend(s.runts.to_le_bytes());
            if let Some((v, d)) = s.runt {
                out.extend(v.to_le_bytes());
                put(out, Some(d))
            }
        }
        for h in [&self.physical, &self.wire] {
            out.extend(h.cycles.to_le_bytes());
            for v in h.last.into_iter().chain(h.since).chain([h.prior]) {
                put(out, v)
            }
            for slot in h.rows.iter().flatten().chain(&h.pending) {
                put(out, slot.map(|r| r.clock));
                if let Some(r) = slot {
                    put(out, Some(r.data));
                    out.extend(r.cycle.to_le_bytes())
                }
            }
        }
        Ok(())
    }

    fn history_identity(&self) -> [u8; 19] {
        let mut bytes = [0; 19];
        bytes[0] = self.kind as u8;
        for (i, s) in self.signals.iter().enumerate() {
            bytes[1 + i] = s.edge.map_or(2, u8::from);
            bytes[3 + i * 8..11 + i * 8].copy_from_slice(&(s.pin.slot as u64).to_le_bytes());
        }
        bytes
    }
    pub fn restore(&mut self, input: &mut impl Read, sealed: SvTick) -> Result<()> {
        if checkpoint::read_bytes(input)? != *b"TIM2" {
            return Err("unknown timing checkpoint version".into());
        }
        if checkpoint::read_bytes(input)? != self.history_identity() {
            return Err("timing checkpoint pin or edge mismatch".into());
        }
        fn time(input: &mut impl Read, sealed: SvTick) -> Result<Option<PhysTime>> {
            let v = u128::from_le_bytes(checkpoint::read_bytes(input)?);
            if v == u128::MAX {
                return Ok(None);
            }
            if v > PhysTime::at(sealed).0 {
                return Err("timing history exceeds seal".into());
            }
            Ok(Some(PhysTime(v)))
        }
        fn peak(input: &mut impl Read) -> Result<f64> {
            let v = f64::from_le_bytes(checkpoint::read_bytes(input)?);
            if !v.is_finite() {
                return Err("invalid timing peak".into());
            }
            Ok(v)
        }
        for (i, s) in self.signals.iter_mut().enumerate() {
            let side = |tag| -> Result<_> {
                Ok(match tag {
                    0 => Some(false),
                    1 => Some(true),
                    2 => None,
                    _ => return Err("invalid checkpoint timing side".into()),
                })
            };
            let [low, high, wire, pad] = checkpoint::read_bytes(input)?;
            s.sides[0].0 = side(low)?;
            s.sides[1].0 = side(high)?;
            self.wire.provisional[i] = wire == 3 && self.kind == Kind::NonOverlap;
            s.delivered = if self.wire.provisional[i] {
                Some(true)
            } else {
                side(wire)?
            };
            (s.level, s.startup) = match pad {
                3 => (None, Startup::InBand),
                4 => (Some(true), Startup::AwaitReceiver),
                5 | 6 => (Some(pad == 6), Startup::FellBeforeDelivery),
                7..=9 => (side(pad - 7)?, Startup::AwaitKnown),
                _ => (side(pad)?, Startup::Normal),
            };
            s.departure = time(input, sealed)?;
            s.peak = peak(input)?;
            s.runts = u64::from_le_bytes(checkpoint::read_bytes(input)?);
            s.runt = if s.runts > 0 {
                Some((
                    peak(input)?,
                    time(input, sealed)?.ok_or("missing runt duration")?,
                ))
            } else {
                None
            };
        }
        for h in [&mut self.physical, &mut self.wire] {
            h.end = PhysTime::at(sealed);
            h.cycles = u64::from_le_bytes(checkpoint::read_bytes(input)?);
            for v in h.last.iter_mut().chain(&mut h.since).chain([&mut h.prior]) {
                *v = time(input, sealed)?
            }
            for slot in h.rows.iter_mut().flatten().chain(&mut h.pending) {
                *slot = if let Some(clock) = time(input, sealed)? {
                    let data = time(input, sealed)?.ok_or("missing data edge")?;
                    let cycle = u64::from_le_bytes(checkpoint::read_bytes(input)?);
                    if cycle > h.cycles {
                        return Err("invalid timing cycle".into());
                    }
                    Some(Row { clock, data, cycle })
                } else {
                    None
                };
            }
        }
        Ok(())
    }
}
impl Signal {
    // Wire and physical edges use the same polarity at the DUT, including
    // inverted receivers and checks configured for falling or both edges.
    fn qualifies(&self, logical: bool) -> bool {
        self.edge.is_none_or(|edge| edge == logical)
    }

    fn suppress_seed(
        &mut self,
        kind: Kind,
        bit: Option<Logic>,
        wire: &mut History,
        i: usize,
    ) -> bool {
        match self.startup {
            Startup::Normal
                if kind == Kind::NonOverlap
                    && self.seeded()
                    && self.logical_level() == Some(true) =>
            {
                // Peer pulses can end before this pad leaves the collapsed rail.
                if bit == Some(Logic::High) {
                    self.delivered = Some(true);
                    wire.seed_high(i, wire.end);
                }
                true
            }
            Startup::Normal => false,
            Startup::InBand => true,
            Startup::AwaitKnown => {
                if self.level.is_none() || !matches!(bit, Some(Logic::Low | Logic::High)) {
                    return true;
                }
                self.startup = Startup::Normal;
                false
            }
            Startup::AwaitReceiver | Startup::FellBeforeDelivery => {
                let returned =
                    self.startup == Startup::FellBeforeDelivery && self.level == Some(true);
                let delivered = bit == Some(self.pin.transfer.apply(Logic::High));
                // After lockout the first known low can reach the DUT on
                // the same tick as the pad's return above VIH.
                let low = bit == Some(self.pin.transfer.apply(Logic::Low));
                let establish_low = self.startup == Startup::FellBeforeDelivery
                    && low
                    && (!returned || self.delivered.is_none());
                // An unrelated DRIVE can sample the same provisional low
                // before the pad rises again. Keep its original wire time.
                let keep_seed = returned || establish_low;
                if kind == Kind::NonOverlap && (keep_seed || delivered) {
                    wire.resolve_high(i, keep_seed);
                }
                if !delivered && !establish_low {
                    return true;
                }
                if !keep_seed {
                    self.delivered = None;
                }
                self.startup = Startup::Normal;
                false
            }
        }
    }

    // A collapsed low is the only low with neither threshold sampled.
    // These sides are also preserved across checkpoint and restore.
    fn seeded(&self) -> bool {
        self.level == Some(false) && self.sides.iter().all(|side| side.0.is_none())
    }

    fn data_state(
        &self,
        at: PhysTime,
        level: Option<bool>,
        departure: Option<PhysTime>,
    ) -> DataState {
        // An initially unresolved signal has no valid level to depart from.
        let Some(level) = level else {
            return DataState::InTransition;
        };
        match departure {
            None => DataState::Stable,
            Some(_) if self.edge == Some(level) => DataState::Stable,
            Some(t) if super::jitter::coincident(t, at) => DataState::Departing,
            Some(_) => DataState::InTransition,
        }
    }

    fn sample_peak(&mut self, v: f64) {
        if self.departure.is_some() {
            self.peak = if self.level == Some(true) {
                self.peak.min(v)
            } else {
                self.peak.max(v)
            }
        }
    }

    fn logical_level(&self) -> Option<bool> {
        self.level
            .map(|v| v ^ matches!(self.pin.transfer, super::map::Transfer::Invert))
    }
}
