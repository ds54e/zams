//! Merkle-Time replay of a finite mixed-signal experiment. A prefix consists of
//! ordered nonempty settle batches. Each edge owns its immediate publications
//! and the following free evolution up to the next input. The circuit, bindings,
//! timebase and stop time are fixed for the lifetime of the recording.
use std::{collections::BTreeMap, sync::Arc};
use zams_api::*;
use zams_solve::{
    CircuitBuilder, Config, Crossing, Logic, PhysKey, PhysicalPublication, PortableCheckpoint,
    Result, SimSnapshot, Simulator, SsE2l, SsL2e,
};

pub mod quotient;

fn error(s: &str) -> AmsError {
    AmsError::ProtocolViolation(s.into())
}

fn producer_ids(sim: &Simulator) -> Vec<u32> {
    let mut ids: Vec<_> = sim.guards.iter().map(|g| g.part).collect();
    ids.sort_unstable();
    ids.dedup();
    ids
}

struct MeshMark {
    state: PortableCheckpoint,
    publications: usize,
}

struct Segment {
    input: PhysKey,
    start: PhysTime,
    local: Vec<PhysicalPublication>,
    evolution: Evolution,
}

// Accepted trajectory with unchanged inputs after a boundary batch.
struct Evolution {
    state: PortableCheckpoint,
    marks: Vec<MeshMark>,
    flight: Vec<PhysicalPublication>,
}

impl Evolution {
    fn new(state: PortableCheckpoint) -> Self {
        Self {
            state,
            marks: Vec::new(),
            flight: Vec::new(),
        }
    }

    fn head(&self) -> &PortableCheckpoint {
        self.marks.last().map_or(&self.state, |m| &m.state)
    }

    fn mark_before(&self, time: f64) -> Option<&MeshMark> {
        let n = self.marks.partition_point(|m| m.state.time() <= time);
        n.checked_sub(1).map(|i| &self.marks[i])
    }

    fn mark(&mut self, sim: &Simulator, publications: usize) -> Result<()> {
        self.marks.push(MeshMark {
            state: sim.checkpoint(&[])?,
            publications,
        });
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Endpoint {
    pub trajectory_hash: u64,
    pub voltage_bits: Vec<u64>,
}

/// The first run records a baseline. After finish(), begin_rerun() starts a
/// new HDL execution against that same baseline, including after a divergent run.
pub struct ReplayBridge {
    sim: Simulator,
    tick: f64,
    stop: PhysTime,
    segments: Vec<Segment>,
    endpoint: Option<Endpoint>,
    index: usize,
    replaying: bool,
    finished: bool,
    recording: bool,
    // Only the active live segment is mutable. Speculative mesh points past
    // a changed drive are discarded before applying its charge-preserving jump.
    anchor: PortableCheckpoint,
    left: Option<(f64, Arc<SimSnapshot>)>,
    flight: Vec<PhysicalPublication>,
    consumed: Vec<bool>,
    phi: PhysTime,
    generation: u64,
    sequences: BTreeMap<u32, u64>,
    producers: Vec<u32>,
    steps: u64,
    divergence: Option<PhysTime>,
    // One scalar input slot per explicitly registered driver, in slot order.
    drivers: Vec<usize>,
}

impl ReplayBridge {
    /// Bind scalar D→A slots in order. Guard slot and driver identities are
    /// supplied by the elaborated digital design.
    pub fn new(
        mut circuit: CircuitBuilder,
        config: Config,
        inputs: Vec<SsL2e>,
        outputs: Vec<SsE2l>,
        tick: f64,
        stop: SvTick,
    ) -> Result<Self> {
        let drivers = inputs.into_iter().map(|d| circuit.l2e(d)).collect();
        Self::from_circuit(circuit.build()?, config, drivers, outputs, tick, stop)
    }

    /// Use a completed circuit with its registered input driver indices in slot order.
    pub fn from_circuit(
        circuit: zams_solve::Circuit,
        config: Config,
        drivers: Vec<usize>,
        mut outputs: Vec<SsE2l>,
        tick: f64,
        stop: SvTick,
    ) -> Result<Self> {
        // An output can immediately feed a digital reaction back at the same
        // physical instant. Land on these crossings so their guard memory is
        // committed before applying the responding input batch.
        for guard in &mut outputs {
            guard.invasive = true;
        }
        let sim = Simulator::new(circuit, config, outputs, true)?;
        if sim.time != 0.
            || !tick.is_finite()
            || tick <= 0.
            || stop.0 == 0
            || !(stop.0 as f64 * tick).is_finite()
        {
            return Err(error("invalid replay timebase or initial state"));
        }
        let root = sim.checkpoint(&[])?;
        let producers = producer_ids(&sim);
        let mut bridge = Self {
            sim,
            drivers,
            tick,
            stop: PhysTime::at(stop),
            segments: Vec::new(),
            endpoint: None,
            index: 0,
            replaying: false,
            finished: false,
            recording: true,
            anchor: root.clone(),
            left: None,
            flight: Vec::new(),
            consumed: Vec::new(),
            phi: PhysTime(0),
            generation: 0,
            sequences: BTreeMap::new(),
            producers,
            steps: 0,
            divergence: None,
        };
        bridge.flight = bridge
            .sim
            .initial_events()
            .map(|e| publication(e, tick))
            .collect::<Result<_>>()?;
        bridge.flight.sort_by_key(|e| (e.at, e.part, e.slot));
        bridge.segments.push(Segment {
            input: PhysKey::default(),
            start: PhysTime(0),
            evolution: Evolution::new(root),
            local: vec![],
        });
        Ok(bridge)
    }

    /// Run an independent cold control without retaining the recording.
    pub fn cold(mut self) -> Self {
        self.recording = false;
        self
    }

    pub fn analog_steps(&self) -> u64 {
        self.steps
    }
    pub fn divergence(&self) -> Option<PhysTime> {
        self.divergence
    }

    pub fn begin_rerun(&mut self) -> Result<()> {
        if !self.finished || self.endpoint.is_none() {
            return Err(error("replay requires a completed recording"));
        }
        self.index = 0;
        self.replaying = true;
        self.finished = false;
        self.recording = false;
        self.left = None;
        self.flight.clear();
        self.consumed.clear();
        self.sequences.clear();
        self.producers = producer_ids(&self.sim);
        self.generation = 0;
        self.phi = PhysTime(0);
        self.steps = 0;
        self.divergence = None;
        Ok(())
    }

    fn time(&self, t: PhysTime) -> f64 {
        t.diff_sec(PhysTime(0), self.tick)
    }

    fn advance(&mut self, at: PhysTime) -> Result<()> {
        let goal = self.time(at);
        while self.sim.time < goal {
            self.step()?;
        }
        Ok(())
    }

    fn step(&mut self) -> Result<()> {
        let limit = self.time(self.stop);
        // Save the left limit for a possible input inside the last step.
        self.left = Some((self.sim.time, self.sim.snapshot()?));
        let (_, crossings) = self.sim.step(limit)?;
        self.steps += 1;
        let start = self.flight.len();
        for e in crossings {
            self.flight.push(publication(e, self.tick)?);
        }
        self.flight[start..].sort_by_key(|e| (e.at, e.part, e.slot));
        if self.recording {
            // Keep a nearby accepted point even when RTL has held every input
            // constant for most of the experiment. Bound the gap in both
            // accepted work and physical time; neither cadence changes a step.
            let grid = self.time(self.stop) / 64.;
            let evolution = &mut self.segments.last_mut().unwrap().evolution;
            if self.steps.is_multiple_of(128) || self.sim.time - evolution.head().time() >= grid {
                evolution.mark(&self.sim, self.flight.len())?;
            }
        }
        Ok(())
    }

    fn frontier(&self) -> PhysTime {
        self.segments
            .get(self.index + 1)
            .map_or(self.stop, |s| s.start)
    }

    fn splice(&mut self, at: PhysTime) -> Result<()> {
        let t = self.time(at);
        let s = &self.segments[self.index].evolution;
        let mark = s.mark_before(t);
        let state = mark.map_or(&s.state, |m| &m.state);
        self.sim.resume(state)?;
        self.anchor = s.state.clone();
        self.left = None;
        self.flight.clear();
        if let Some(mark) = mark {
            self.flight
                .extend_from_slice(&s.flight[..mark.publications]);
        } else if self.index == 0 {
            self.flight = self
                .sim
                .initial_events()
                .map(|e| publication(e, self.tick))
                .collect::<Result<_>>()?;
            self.flight.sort_by_key(|e| (e.at, e.part, e.slot));
        }
        self.replaying = false;
        self.divergence = Some(at);
        // Consumed indices belong to this same, unchanged free evolution.
        Ok(())
    }

    fn reach(&mut self, at: PhysTime) -> Result<()> {
        if self.replaying && at > self.frontier() {
            self.splice(self.frontier())?;
        }
        if !self.replaying {
            self.advance(at)?;
        }
        Ok(())
    }

    fn input_state(&mut self, at: PhysTime) -> Result<()> {
        let t = self.time(at);
        if self.sim.time > t {
            if self.left.as_ref().is_none_or(|(time, _)| *time > t) {
                self.sim.resume(&self.anchor)?;
                self.left = None;
                self.flight.clear();
                // Recover the electrical left limit without adding a second
                // copy of this mesh to the segment being recorded.
                let recording = std::mem::replace(&mut self.recording, false);
                let advanced = self.advance(at);
                self.recording = recording;
                advanced?;
            }
            if self.sim.time > t {
                let (_, state) = self
                    .left
                    .as_ref()
                    .ok_or_else(|| error("missing left mesh point"))?;
                self.sim.restore(state)?;
                while self.sim.time < t {
                    self.sim.step(t)?;
                    self.steps += 1;
                }
            }
        }
        self.left = None;
        Ok(())
    }

    fn apply_input(
        &mut self,
        at: PhysTime,
        key: PhysKey,
        drives: Vec<(usize, Logic, u8, u8)>,
    ) -> Result<Vec<PhysicalPublication>> {
        let before = self.sim.snapshot()?;
        let left = self.left.clone();
        let mut flight = std::mem::take(&mut self.flight);
        let changed = (|| {
            self.input_state(at)?;
            let seed = self.sim.jump_seed()?;
            for (driver, value, s0, s1) in drives {
                self.sim
                    .circuit
                    .driver_mut(driver)
                    .drive(self.sim.time, value, s0, s1);
            }
            let mut local = Vec::new();
            for e in self.sim.jump_from(&seed)? {
                let mut p = publication(e, self.tick)?;
                p.at = at;
                local.push(p);
            }
            local.sort_by_key(|e| (e.part, e.slot));
            Ok((local, self.sim.checkpoint(&[])?))
        })();
        let (local, state) = match changed {
            Ok(pair) => pair,
            Err(err) => {
                self.sim.restore(&before)?;
                self.flight = flight;
                self.left = left;
                return Err(err);
            }
        };
        self.anchor = state;
        if self.recording {
            // Speculative events after the input belong to the superseded flight.
            flight.retain(|e| e.at <= at);
            let t = self.time(at);
            let evolution = &mut self.segments.last_mut().unwrap().evolution;
            evolution
                .marks
                .retain(|m| m.state.time() <= t && m.publications <= flight.len());
            evolution.flight = flight;
            self.segments.push(Segment {
                input: key,
                start: at,
                evolution: Evolution::new(self.anchor.clone()),
                local: local.clone(),
            });
        }
        Ok(local)
    }

    // Certification may have advanced past another producer's publication.
    // Drain the entire pending prefix before replacing the flight.
    fn pending_through(&self, at: PhysTime) -> Vec<PhysicalPublication> {
        self.pending()
            .filter(|(_, e)| e.at <= at)
            .map(|(_, e)| e.clone())
            .collect()
    }

    fn drives(&self, changes: &[BoundaryChange]) -> Result<Vec<(usize, Logic, u8, u8)>> {
        changes
            .iter()
            .map(|c| {
                let driver = *self
                    .drivers
                    .get(c.slot as usize)
                    .ok_or_else(|| error("unbound replay input"))?;
                let (lo, hi) = c.strength.first().copied().unwrap_or((6, 6));
                let s0 = if lo < 0 || hi < 0 {
                    lo.min(0).unsigned_abs().min(7)
                } else {
                    lo.min(7) as u8
                };
                Ok((
                    driver,
                    Logic::from_value(&c.value)?,
                    s0,
                    hi.clamp(0, 7) as u8,
                ))
            })
            .collect()
    }

    fn live_settle(
        &mut self,
        at: PhysTime,
        key: PhysKey,
        changes: &[BoundaryChange],
    ) -> Result<Vec<PhysicalPublication>> {
        let drives = self.drives(changes)?;
        let cached = self.replaying;
        if cached {
            self.splice(at.min(self.frontier()))?;
        }
        let result = self.advance(at).and_then(|()| {
            let mut events = self.pending_through(at);
            events.extend(self.apply_input(at, key, drives)?);
            self.flight.clear();
            Ok(events)
        });
        if cached && result.is_err() {
            self.replaying = true;
            self.divergence = None;
        }
        result
    }

    fn events(&self) -> &[PhysicalPublication] {
        if self.replaying {
            &self.segments[self.index].evolution.flight
        } else {
            &self.flight
        }
    }

    fn tag(
        &mut self,
        events: Vec<PhysicalPublication>,
        consume: bool,
    ) -> Result<Vec<AmsBoundaryEvent>> {
        let mut seq = self.sequences.clone();
        let mut out = Vec::with_capacity(events.len());
        for e in events {
            let n = seq.entry(e.part).or_default();
            *n = n
                .checked_add(1)
                .ok_or_else(|| error("replay sequence overflow"))?;
            out.push(AmsBoundaryEvent {
                at: e.at,
                part: e.part,
                slot: e.slot,
                driver: e.driver,
                drive: e.drive,
                generation: self.generation,
                seq: *n,
            });
        }
        if consume {
            self.sequences = seq;
        }
        Ok(out)
    }

    fn generation(&mut self, g: u64) -> Result<()> {
        if g < self.generation {
            return Err(error("stale replay generation"));
        }
        if g != self.generation {
            self.sequences.clear();
            self.generation = g;
        }
        Ok(())
    }

    fn validate_time(&self, at: PhysTime) -> Result<()> {
        if self.finished || at < self.phi || at > self.stop {
            return Err(error("replay time outside active interval"));
        }
        Ok(())
    }

    fn take(&mut self, indices: Vec<usize>, consume: bool) -> Result<Vec<AmsBoundaryEvent>> {
        let events = indices.iter().map(|&i| self.events()[i].clone()).collect();
        if consume {
            if self.consumed.len() < self.events().len() {
                self.consumed.resize(self.events().len(), false);
            }
            for i in indices {
                self.consumed[i] = true;
            }
        }
        self.tag(events, consume)
    }

    fn pending(&self) -> impl Iterator<Item = (usize, &PhysicalPublication)> {
        self.events()
            .iter()
            .enumerate()
            .filter(|(i, _)| !self.consumed.get(*i).copied().unwrap_or(false))
    }

    fn query(
        &mut self,
        lower: PhysTime,
        upper: PhysTime,
        producers: &[u32],
        peek: bool,
    ) -> Result<Certification> {
        let through = PhysTime(upper.0.saturating_sub(1)).min(self.stop);
        while lower < upper && !producers.is_empty() {
            {
                let mut eligible = self
                    .pending()
                    .filter(|(_, e)| e.at >= lower && e.at < upper && producers.contains(&e.part));
                if let Some((first, event)) = eligible.next() {
                    let at = event.at;
                    let indices = std::iter::once(first)
                        .chain(eligible.take_while(|(_, e)| e.at == at).map(|(i, _)| i))
                        .collect();
                    if !peek {
                        self.phi = at;
                    }
                    return Ok(Certification::Earliest(self.take(indices, !peek)?));
                }
            }
            if self.replaying && self.index + 1 < self.segments.len() && through > self.frontier() {
                self.splice(self.frontier())?;
                continue;
            }
            if !self.replaying && self.sim.time < self.time(through) {
                self.step()?;
                continue;
            }
            break;
        }
        Ok(Certification::Clear(
            producers
                .iter()
                .map(|&p| Proof {
                    producer: p,
                    generation: self.generation,
                    through: upper,
                    published_seq: *self.sequences.get(&p).unwrap_or(&0),
                })
                .collect(),
        ))
    }

    /// Seal the experiment endpoint, including the analog tail after the last SV drive.
    pub fn finish(&mut self) -> Result<Endpoint> {
        if self.finished {
            return Err(error("replay already finished"));
        }
        if self.replaying && self.index + 1 < self.segments.len() {
            self.splice(self.frontier())?;
        }
        let result = if self.replaying {
            self.endpoint.clone().unwrap()
        } else {
            self.advance(self.stop)?;
            let result = Endpoint {
                trajectory_hash: self.sim.trajectory_hash,
                voltage_bits: self.sim.x.iter().map(|v| v.to_bits()).collect(),
            };
            if self.recording {
                let flight = std::mem::take(&mut self.flight);
                self.segments.last_mut().unwrap().evolution.flight = flight;
                self.endpoint = Some(result.clone());
            }
            result
        };
        self.finished = true;
        Ok(result)
    }
}

fn publication(e: Crossing, tick: f64) -> Result<PhysicalPublication> {
    Ok(PhysicalPublication {
        at: PhysTime::from_sec(e.time, tick)?,
        part: e.part,
        slot: e.slot,
        driver: e.driver,
        drive: AmsDrive {
            value: e.value.value(),
            s0: 6,
            s1: 6,
        },
    })
}

impl AmsBridge for ReplayBridge {
    fn open(&mut self, k: SvTick) -> Result<Vec<AmsBoundaryEvent>> {
        let at = PhysTime::at(k);
        self.validate_time(at)?;
        self.reach(at)?;
        let lower = PhysTime::slot_lower_bound(k);
        let indices: Vec<_> = self
            .pending()
            .filter(|(_, e)| e.at <= at)
            .map(|(i, _)| i)
            .collect();
        if indices.iter().any(|&i| self.events()[i].at < lower) {
            return Err(error("open skipped a replay publication"));
        }
        self.phi = at;
        self.take(indices, true)
    }

    fn settle(
        &mut self,
        at: PhysTime,
        generation: u64,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>> {
        self.validate_time(at)?;
        if generation < self.generation {
            return Err(error("stale replay generation"));
        }
        if changes.is_empty() {
            self.reach(at)?;
            self.generation(generation)?;
            self.phi = at;
            let indices = self
                .pending()
                .filter(|(_, e)| e.at <= at)
                .map(|(i, _)| i)
                .collect();
            return self.take(indices, true);
        }
        let mut key = PhysKey::default();
        key.push_batch(at, changes);
        let matching = self.replaying
            && self
                .segments
                .get(self.index + 1)
                .is_some_and(|s| s.input == key);
        let mut events = if matching {
            let mut events = self.pending_through(at);
            self.index += 1;
            events.extend_from_slice(&self.segments[self.index].local);
            events
        } else {
            self.live_settle(at, key, changes)?
        };
        events.sort_by_key(|e| (e.at, e.part, e.slot));
        self.generation(generation)?;
        self.consumed.clear();
        self.phi = at;
        self.tag(events, true)
    }

    fn invalidate(&mut self, g: u64, _: &[u32]) -> Result<()> {
        self.generation(g)
    }
    fn certify(
        &mut self,
        phi: PhysTime,
        upper: PhysTime,
        g: u64,
        producers: &[u32],
    ) -> Result<Certification> {
        self.validate_time(phi)?;
        if upper < phi {
            return Err(error("reversed replay certification interval"));
        }
        self.generation(g)?;
        for &part in producers {
            if let Err(i) = self.producers.binary_search(&part) {
                self.producers.insert(i, part);
            }
        }
        self.query(phi, upper, producers, false)
    }
    fn seal(&mut self, _: SvTick, phi: PhysTime) -> Result<()> {
        self.validate_time(phi)?;
        self.phi = phi;
        Ok(())
    }
    fn negotiate(&mut self, digital: Option<SvTick>, g: u64) -> Result<Certification> {
        self.validate_time(self.phi)?;
        self.generation(g)?;
        let upper = digital
            .map(PhysTime::slot_lower_bound)
            .unwrap_or(PhysTime(u128::MAX));
        // Looking past a recorded drive assumes the current inputs hold.
        // That trial may find a crossing, but only the next committed input
        // (or advancing past it) can establish divergence from the recording.
        let cached = self.replaying;
        let result = self.query(self.phi, upper, &self.producers.clone(), true);
        if cached && !self.replaying {
            self.replaying = true;
            self.divergence = None;
            self.left = None;
            self.flight.clear();
        }
        result
    }
}
