//! Minimum setup and hold margins for committed analog and delivered logic edges.
use super::{
    checkpoint, jitter::Crossings, AnalogSolverBridge, Logic, Node, PhysTime, Result, SvTick, Tick,
};
use std::io::Read;
use zams_solve::{voltage, CommittedSegment};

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
    pub transfer: super::map::Transfer,
    pub group: usize,
    pub slot: usize,
    pub pad: Node,
    pub reference: Node,
    pub rail: Option<Node>, // Live span for ratiometric receivers
    pub levels: [f64; 2],   // falling and rising
}

impl Pin {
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
    departure: Option<PhysTime>,
    peak: f64,
    runt: Option<(f64, PhysTime)>,
    runts: u64,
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
    prior: Option<PhysTime>,
    cycles: u64,
    rows: [[Option<Row>; 5]; 2],
    // Hold starts at the last capture preceding departure. Setup is
    // deferred while the data is between thresholds, until arrival or runt.
    pending: [Option<Row>; 5],
    // Start of a high phase for non-overlap, or an X/Z interval for wire setup/hold.
    since: [Option<PhysTime>; 2],
    end: PhysTime,
}

impl History {
    fn record(&mut self, k: usize, row: Row, kind: Kind) {
        let setup = kind == Kind::SetupHold && k == 0;
        let key = |r: Row| r.gap(setup, Tick::Ps);
        let mut next = Some(row);
        for slot in &mut self.rows[k] {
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
    fn overlap(&mut self, falling: usize, at: PhysTime) {
        let [Some(a), Some(b)] = self.since else {
            return;
        };
        // Only the interval where both phases are high is an overlap.
        self.record(
            falling,
            Row {
                data: a.max(b),
                clock: at,
                cycle: self.cycles,
            },
            Kind::NonOverlap,
        );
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
                    if self.since[other].is_some() {
                        self.overlap(i, at);
                    } else {
                        self.last[i] = Some(at)
                    }
                    self.since[i] = None;
                }
            }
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
    pending: Vec<(PhysTime, usize, bool, bool, f64)>,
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

    pub fn wire(&mut self, tick: SvTick, drives: &[Option<Logic>], senses: &[Logic]) {
        let at = PhysTime::at(tick);
        self.wire.end = at;
        let mut data = DataState::Stable;
        for (i, s) in self.signals.iter_mut().enumerate() {
            let slot = s.pin.slot;
            let bit = if slot < drives.len() {
                drives[slot]
            } else {
                Some(senses[slot - drives.len()])
            };
            let high = match bit {
                Some(Logic::Low) => false,
                Some(Logic::High) => true,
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
            if s.edge.is_some_and(|e| e != high) {
                if resolved && i == 0 && previous.is_none() {
                    self.wire.pending.fill(None);
                }
                continue;
            }
            if i == 0 && self.kind == Kind::SetupHold && !resolved {
                self.wire.depart(at)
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
            for high in [false, true] {
                let value = |x: &[f64]| s.pin.residual(s.pin.nodes().map(|n| voltage(x, n)), high);
                s.sides[usize::from(high)].segment(seg, value, &mut |at, rising| {
                    self.pending
                        .push((at, i, high, rising, q.at(seg.fraction(at))))
                });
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
            let values = [a?, b?, c?];
            for high in [false, true] {
                s.sides[usize::from(high)].sample(
                    at,
                    s.pin.residual(values, high),
                    &mut |at, rising| {
                        self.pending
                            .push((at, i, high, rising, values[0] - values[1]))
                    },
                );
            }
            // Only seed the initial sample. A later exact zero belongs to
            // Crossings, which waits for the outgoing side to confirm the edge.
            if at == PhysTime(0) && s.level.is_none() && !self.pending.iter().any(|e| e.1 == i) {
                s.level = if s.pin.residual(values, true) >= 0. {
                    Some(true)
                } else if s.pin.residual(values, false) <= 0. {
                    Some(false)
                } else {
                    None
                };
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
            self.extrema.push((at, i, values[0] - values[1]));
        }
        // Merge independently committed islands. At a discontinuity visit
        // thresholds in the direction of travel before sampling the clock.
        self.pending
            .sort_by_key(|&(t, i, high, rising, _)| (t, i, high == rising));
        self.extrema.sort_by_key(|e| e.0);
        let mut samples = self.extrema.drain(..).peekable();
        for (at, i, high, rising, voltage) in self.pending.drain(..) {
            while let Some((_, pin, v)) = samples.next_if(|e| e.0 <= at) {
                self.signals[pin].sample_peak(v);
            }

            let data = &self.signals[0];
            let state = data.data_state(at, data.logical_level(), data.departure);
            let s = &mut self.signals[i];
            let logical = rising ^ matches!(s.pin.transfer, super::map::Transfer::Invert);
            let qualifies = s.edge.is_none_or(|e| e == logical);
            let initial = s.level.is_none();
            let level = *s.level.get_or_insert(!rising);
            if high != rising {
                if level != rising && s.departure.is_none() {
                    s.departure = Some(at);
                    s.peak = voltage;
                    if self.kind == Kind::SetupHold && i == 0 && qualifies {
                        self.physical.depart(at)
                    }
                }
                continue;
            }
            let near = s.departure.take();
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
                self.physical
                    .edge(self.kind, i, logical, near.unwrap_or(at), at, state);
            }
        }
        for (_, pin, v) in samples {
            self.signals[pin].sample_peak(v);
        }
        Ok(())
    }

    pub fn finish(&mut self) {
        if self.kind == Kind::NonOverlap {
            // At stop the earlier phase has not fallen yet. The overlap
            // already observed is a lower bound on the violation.
            for h in [&mut self.physical, &mut self.wire] {
                h.overlap(usize::from(h.since[1] < h.since[0]), h.end);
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

    pub fn save(&self, out: &mut Vec<u8>) {
        out.extend(b"TIM2");
        // A changed limit can reuse gaps. Changing the terminals or edge
        // selectors would assign those gaps to a different measurement.
        out.extend(self.history_identity());
        fn put(out: &mut Vec<u8>, time: Option<PhysTime>) {
            out.extend(time.map_or(u128::MAX, |t| t.0).to_le_bytes())
        }
        for s in &self.signals {
            for side in [s.sides[0].0, s.sides[1].0, s.delivered, s.level] {
                out.push(side.map_or(2, u8::from));
            }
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
        for s in &mut self.signals {
            let mut side = || -> Result<_> {
                Ok(match checkpoint::read_bytes(input)? {
                    [0] => Some(false),
                    [1] => Some(true),
                    [2] => None,
                    _ => return Err("invalid checkpoint timing side".into()),
                })
            };
            s.sides[0].0 = side()?;
            s.sides[1].0 = side()?;
            s.delivered = side()?;
            s.level = side()?;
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
