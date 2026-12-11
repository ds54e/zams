use crate::{api::*, error, fnv1a, Crossing, Logic, Result, Simulator, FNV_OFFSET};
use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;

mod norton;
mod prefix;
use crate::NortonPortId;
use norton::Binding;
pub use prefix::*;

#[derive(Clone)]
struct Publication {
    time: f64,
    part: u32,
    slot: u32,
    driver: AmsDriverHandle,
    value: AmsValue,
}
impl From<Crossing> for Publication {
    fn from(e: Crossing) -> Self {
        Self {
            time: e.time,
            part: e.part,
            slot: e.slot,
            driver: e.driver,
            value: e.value.value(),
        }
    }
}

#[derive(Clone, Copy)]
struct NortonEdit {
    binding: Binding,
    g: f64,
    j: f64,
}
impl NortonEdit {
    fn apply(self, sim: &mut Simulator) {
        Arc::make_mut(&mut sim.circuit.norton_drives)[self.binding.port.0] = (self.g, self.j);
    }
}

/// Each checkpoint includes the integrator controller, device transitions,
/// Schmitt/dwell state, quadrature and trajectory digest. Electrically coupled
/// blocks share a timeline; reverting the group also reverts its entire PDN.
#[derive(Clone)]
struct Mark {
    at: PhysTime,
    state: Arc<crate::integrate::SimSnapshot>,
    dense: Option<Arc<crate::DenseStep>>,
}
#[derive(Clone)]
struct Queued {
    at: PhysTime,
    event: Publication,
    recorded: PhysTime,
}

#[derive(Clone, Copy)]
struct InputDrive {
    index: usize,
    logic: Logic,
    s0: u8,
    s1: u8,
}
impl InputDrive {
    fn decode(index: usize, logic: Logic, (lo, hi): (i8, i8)) -> Self {
        let s0 = if lo < 0 || hi < 0 {
            lo.min(0).unsigned_abs().min(7)
        } else {
            lo.min(7) as u8
        };
        Self {
            index,
            logic,
            s0,
            s1: hi.clamp(0, 7) as u8,
        }
    }
    fn apply(self, sim: &mut Simulator) {
        sim.circuit
            .driver_mut(self.index)
            .drive(sim.time, self.logic, self.s0, self.s1);
    }
}
struct InputRecord {
    // An outgoing VAMS edge may have already changed a delayed contribution
    // at precisely the external input time. Replay from that right limit.
    corner: Option<Arc<crate::SimSnapshot>>,
    at: PhysTime,
    drives: Vec<InputDrive>,
    guards: Vec<crate::guard::GuardMemory>,
    norton_edits: Vec<NortonEdit>,
    norton: crate::SnapshotData<Vec<crate::integrate::NortonObservation>>,
    jumped: bool,
}

struct Timeline {
    sim: Simulator,
    tick_sec: f64,
    origin: PhysTime,
    capacity: usize,
    anchor: Mark,
    history: VecDeque<Mark>,
    restart: Option<Mark>,
    input_log: Vec<InputRecord>,
    committed: PhysTime,
    committed_dense: Option<Arc<crate::DenseStep>>,
    through: PhysTime,
    queue: VecDeque<Queued>,
    delivered: BTreeMap<(u32, u32), (PhysTime, PhysTime, f64)>,
    inputs: BTreeMap<u32, Vec<(u32, usize)>>,
    drive_scratch: Vec<Option<InputDrive>>,
    bindings: BTreeMap<u32, Binding>,
    norton_edits: BTreeMap<u32, NortonEdit>,
    changed_drivers: Vec<usize>,
    stop: Option<PhysTime>,
    wasted: u64,
    rollbacks: u64,
}
impl Timeline {
    fn new(sim: Simulator, tick_sec: f64, capacity: usize, origin: PhysTime) -> Result<Self> {
        if !(tick_sec.is_finite() && tick_sec > 0.) || capacity < 2 || sim.time != 0. {
            return Err(error(
                "invalid bridge timebase, initial time or ring capacity",
            ));
        }
        let queue = sim
            .initial_events()
            .map(|event| Queued {
                at: origin,
                recorded: origin,
                event: event.into(),
            })
            .collect();
        let anchor = Mark {
            at: origin,
            state: sim.snapshot()?,
            dense: None,
        };
        Ok(Self {
            committed_dense: None,
            committed: origin,
            restart: None,
            input_log: vec![],
            drive_scratch: vec![None; sim.circuit.drivers.len()],
            changed_drivers: vec![],
            sim,
            tick_sec,
            origin,
            capacity,
            anchor,
            history: VecDeque::new(),
            through: origin,
            queue,
            delivered: BTreeMap::new(),
            inputs: BTreeMap::new(),
            bindings: BTreeMap::new(),
            norton_edits: BTreeMap::new(),
            stop: None,
            wasted: 0,
            rollbacks: 0,
        })
    }
    fn history_len(&self) -> usize {
        1 + usize::from(self.restart.is_some()) + self.history.len()
    }
    fn seconds(&self, t: PhysTime) -> f64 {
        t.diff_sec(self.origin, self.tick_sec)
    }
    fn physical(&self, t: f64) -> Result<PhysTime> {
        self.origin
            .0
            .checked_add(PhysTime::from_sec(t, self.tick_sec)?.0)
            .map(PhysTime)
            .ok_or_else(|| error("physical time overflow"))
    }
    fn floor(&self, t: PhysTime) -> &Mark {
        std::iter::once(&self.anchor)
            .chain(self.history.iter().rev().find(|m| m.at <= t))
            .chain(self.restart.iter().filter(|m| m.at <= t))
            .max_by_key(|m| m.at)
            .unwrap()
    }

    fn replay_drives(&self, sim: &mut Simulator, at: PhysTime) -> Result<()> {
        for record in self.input_log.iter().filter(|r| r.at == at) {
            if let Some(mark) = &record.corner {
                sim.restore(mark)?;
            }
            let seed = sim.jump_seed()?;
            for drive in &record.drives {
                drive.apply(sim);
            }
            for edit in &record.norton_edits {
                edit.apply(sim);
            }
            if record.jumped {
                sim.jump_from(&seed)?;
            }
            sim.norton.clone_from(&record.norton);
            for (guard, memory) in sim.guards.iter_mut().zip(&record.guards) {
                guard.restore(*memory);
            }
        }
        Ok(())
    }

    // Recover the two canonical mesh points bracketing t. Missing interior
    // checkpoints replay from a retained endpoint with its original PI state.
    fn bracket(&self, t: PhysTime) -> Result<(Mark, Option<Mark>)> {
        if t < self.committed || t > self.through {
            return Err(error("time outside committed checkpoint window"));
        }
        let mut left = self.floor(t).clone();
        if Arc::ptr_eq(&left.state, &self.anchor.state)
            && self.input_log.first().is_some_and(|r| r.at == left.at)
        {
            let mut sim = self.sim.replay(&left.state)?;
            self.replay_drives(&mut sim, left.at)?;
            left.state = sim.snapshot()?;
        }
        while left.at < t {
            let next =
                if let Some(mark) = self.history.iter().find(|m| {
                    m.at >= t && m.dense.as_ref().is_some_and(|d| d.start == left.state.time)
                }) {
                    mark.clone()
                } else {
                    let mut sim = self.sim.replay(&left.state)?;
                    let (dense, _) = Self::observed_step(&self.bindings, &mut sim, f64::MAX)?;
                    Mark {
                        at: self.physical(sim.time)?,
                        state: sim.snapshot()?,
                        dense: Some(Arc::new(dense)),
                    }
                };
            if let Some(input) = self
                .input_log
                .iter()
                .find(|i| i.at > left.at && i.at <= next.at)
            {
                let mut sim = self.sim.replay(&left.state)?;
                let end = sim.time + input.at.diff_sec(left.at, self.tick_sec);
                if end <= sim.time && t < input.at {
                    return Ok((left, Some(next)));
                }
                while end > sim.time {
                    let (dense, _) = Self::observed_step(&self.bindings, &mut sim, end)?;
                    let at = if end == sim.time {
                        input.at
                    } else {
                        self.physical(sim.time)?
                    };
                    let substep = Mark {
                        at,
                        state: sim.snapshot()?,
                        dense: Some(Arc::new(dense)),
                    };
                    if at > t {
                        return Ok((left, Some(substep)));
                    }
                    if at == t && at != input.at {
                        return Ok((substep, None));
                    }
                    left = substep;
                }
                self.replay_drives(&mut sim, input.at)?;
                left = Mark {
                    at: input.at,
                    state: sim.snapshot()?,
                    dense: None,
                };
                continue;
            }
            if next.at > t {
                return Ok((left, Some(next)));
            }
            left = next;
        }
        Ok((left, None))
    }

    fn fraction(&self, t: PhysTime, left: &Mark, dense: &crate::DenseStep) -> f64 {
        (t.diff_sec(left.at, self.tick_sec) / (dense.end - dense.start)).clamp(0., 1.)
    }

    fn commit(&mut self, t: PhysTime) -> Result<()> {
        if t == self.committed && self.restart.is_none() && self.input_log.is_empty() {
            return Ok(());
        }
        let (left, right) = self.bracket(t)?;
        self.committed_dense = right.and_then(|m| m.dense);
        self.history.retain(|m| m.at > left.at);
        self.restart = None;
        self.input_log.retain(|r| r.at > left.at);
        self.anchor = left;
        self.committed = t;
        Ok(())
    }

    fn committed_hash(&self) -> u64 {
        let left = &self.anchor;
        let hash = if let Some(dense) = &self.committed_dense {
            let u = self.fraction(self.committed, left, dense);
            let mut hash = fnv1a(
                left.state.trajectory_hash,
                &self.seconds(self.committed).to_bits().to_le_bytes(),
            );
            for i in 0..dense.last.len() {
                hash = fnv1a(
                    hash,
                    &dense.node_at(crate::Node(i), u).to_bits().to_le_bytes(),
                );
            }
            hash
        } else if left.at == self.origin {
            crate::hash_state(left.state.trajectory_hash, left.state.time, &left.state.x)
        } else {
            left.state.trajectory_hash
        };
        fnv1a(hash, &self.committed.0.to_le_bytes())
    }

    fn save(&mut self, dense: crate::DenseStep) -> Result<()> {
        // The committed anchor and post-input restart are pinned outside the
        // evictable mesh. At minimum capacity they may occupy the entire ring.
        let mesh_slots = self.capacity - 1 - usize::from(self.restart.is_some());
        if mesh_slots == 0 {
            return Ok(());
        }
        self.history.push_back(Mark {
            at: self.through,
            state: self.sim.snapshot()?,
            dense: Some(Arc::new(dense)),
        });
        if self.history.len() > mesh_slots {
            // Drop the checkpoint with the closest neighbours. Keep the most
            // recent step so a short rollback usually needs no replay.
            let index = (0..self.history.len().saturating_sub(1))
                .min_by_key(|&i| {
                    let prev = if i == 0 {
                        self.restart.as_ref().unwrap_or(&self.anchor).at
                    } else {
                        self.history[i - 1].at
                    };
                    self.history[i + 1].at.0 - prev.0
                })
                .unwrap_or(0);
            self.history.remove(index);
        }
        Ok(())
    }

    fn queue_events(
        &self,
        events: Vec<Publication>,
        start: PhysTime,
        end: PhysTime,
    ) -> Result<Vec<Queued>> {
        let mut queue = Vec::new();
        for event in events {
            let at = self.physical(event.time)?.clamp(start, end);
            if self.stop.is_some_and(|stop| at > stop)
                || self
                    .delivered
                    .get(&(event.part, event.slot))
                    .is_some_and(|&(last, _, _)| at <= last)
            {
                continue;
            }
            queue.push(Queued {
                at,
                recorded: end,
                event,
            });
        }
        if !queue.is_sorted_by_key(|q| q.at) {
            queue.sort_by_key(|q| q.at);
        }
        Ok(queue)
    }

    fn observed_step(
        bindings: &BTreeMap<u32, Binding>,
        sim: &mut Simulator,
        limit: f64,
    ) -> Result<(crate::DenseStep, Vec<Publication>)> {
        let (step, crossings) = sim.step(limit)?;
        let mut events: Vec<_> = crossings.into_iter().map(Publication::from).collect();
        for binding in bindings.values() {
            binding.observe(sim, &step, |_| Ok(true), &mut events)?;
            binding.endpoint(sim, false, &mut events)?;
        }
        Ok((step, events))
    }
    fn step(&mut self) -> Result<()> {
        // The newest retained mesh mark already holds the recovery state.
        let trial = Self::observed_step(&self.bindings, &mut self.sim, f64::MAX).and_then(
            |(dense, events)| {
                let at = self.physical(self.sim.time)?;
                if at <= self.through {
                    return Err(error("step smaller than fixed-point resolution"));
                }
                let events = self.queue_events(events, self.through, at)?;
                Ok((dense, events, at))
            },
        );
        let (dense, events, at) = match trial {
            Ok(step) => step,
            Err(err) => {
                let (mark, _) = self.bracket(self.through)?;
                self.sim.restore(&mark.state)?;
                return Err(err);
            }
        };
        self.queue.extend(events);
        self.through = at;
        self.save(dense)?;
        Ok(())
    }
    fn advance(&mut self, target: PhysTime) -> Result<()> {
        let limit = target.min(self.stop.unwrap_or(target));
        while self.through < limit {
            self.step()?;
        }
        Ok(())
    }

    fn input_checkpoint(&self, t: PhysTime) -> Result<(Simulator, Mark, Vec<Queued>)> {
        let (mut left, right) = self.bracket(t)?;
        let mut sim = self.sim.replay(&left.state)?;
        let end = sim.time + t.diff_sec(left.at, self.tick_sec);
        // Publications already consumed by the digital side fix the guard
        // history through their emission. Replay that canonical dense prefix,
        // including arming and dwell deadlines, before switching to the
        // electrical solution with the new physical breakpoint.
        let mut events = vec![];
        let mut norton_events = Vec::new();
        if right.is_none()
            && (self.queue.iter().any(|q| q.at == t && q.recorded > t)
                || self
                    .delivered
                    .values()
                    .any(|&(at, recorded, _)| at == t && recorded > t))
        {
            // A crossing at a PWL corner can be established by the open
            // interval on its right. Its incoming mesh mark predates that
            // observation even though both have the same physical timestamp.
            let (dense, _) = sim.step(f64::MAX)?;
            sim.restore(&left.state)?;
            for binding in self.bindings.values() {
                binding.observe(
                    &mut sim,
                    &dense,
                    |time| Ok(self.physical(time)? <= t),
                    &mut norton_events,
                )?;
            }
            sim.observe_corner(&dense, &mut events)?;
            if !sim.circuit.transitions.is_empty() {
                left.state = sim.snapshot()?;
            }
        }
        let mut protected = Vec::new();
        if let Some(right) = right {
            let dense = right.dense.unwrap();
            for binding in self.bindings.values() {
                // Use the original polynomial and physical-time rounding, including a
                // crossing already consumed at precisely this input's timestamp.
                binding.observe(
                    &mut sim,
                    &dense,
                    |time| Ok(self.physical(time)? <= t),
                    &mut norton_events,
                )?;
            }
            for (index, g) in sim.guards.iter().enumerate() {
                if let Some(&(last, recorded, time)) = self.delivered.get(&(g.part, g.slot)) {
                    if recorded > left.at && last >= left.at && last <= t {
                        let mut guard = g.clone();
                        guard.observe_range(&dense, dense.start, time, true)?;
                        protected.push((index, time, guard));
                    }
                }
            }
        }
        while sim.time < end {
            let (dense, mut fresh) = sim.step(end)?;
            for (index, time, guard) in &mut protected {
                fresh.retain(|e| (e.part, e.slot) != (guard.part, guard.slot));
                if dense.end > *time {
                    fresh.extend(guard.observe_range(
                        &dense,
                        (*time).max(dense.start),
                        dense.end,
                        !sim.circuit.is_corner(dense.end),
                    )?);
                    if !Arc::ptr_eq(&dense.last, &sim.x) {
                        guard.jump(dense.end, &sim.x, &mut fresh);
                    }
                }
                sim.guards[*index] = guard.clone();
            }
            events.extend(fresh);
        }
        for (index, _, guard) in protected {
            sim.guards[index] = guard;
        }
        norton_events.extend(events.into_iter().map(Publication::from));
        let queue = self.queue_events(norton_events, left.at, t)?;
        Ok((sim, left, queue))
    }

    fn rewind(&mut self, t: PhysTime) -> Result<()> {
        let (left, _) = self.bracket(t)?;
        self.discard_after(left.state.stats.accepted);
        self.history.retain(|m| m.at <= left.at);
        self.queue.retain(|q| q.recorded <= left.at);
        self.sim.restore(&left.state)?;
        self.through = left.at;
        self.advance(t)
    }
    fn discard_after(&mut self, accepted: u64) {
        let discarded = self.sim.stats.accepted - accepted;
        if discarded > 0 {
            self.wasted += discarded;
            self.rollbacks += 1;
        }
    }
    fn perpetually_clear(&self) -> bool {
        let sim = &self.sim;
        sim.config.white_noise_seed.is_none()
            && sim.circuit.traits().can_prove_clear()
            && sim.circuit.next_break(sim.time).is_none()
            && sim
                .guards
                .iter()
                .all(|g| !g.waiting() && !matches!(g.threshold, crate::Threshold::Periodic { .. }))
            && sim
                .circuit
                .clear_at_constant_input(sim.time, &sim.x, &sim.guards, |x| {
                    self.bindings
                        .values()
                        .all(|b| b.in_band(sim, x[sim.circuit.norton_ports()[b.port.0].node.0]))
                })
    }
}
/// Hash every field of a publication in a specified little-endian encoding.
pub fn hash_event(mut hash: u64, e: &AmsBoundaryEvent) -> u64 {
    hash = fnv1a(hash, &e.at.0.to_le_bytes());
    for i in [
        u64::from(e.part),
        u64::from(e.slot),
        e.seq,
        e.generation,
        e.driver.net.0 as u64,
        u64::from(e.driver.ordinal),
    ] {
        hash = fnv1a(hash, &i.to_le_bytes())
    }
    hash = fnv1a(hash, &[e.drive.s0, e.drive.s1]);
    match &e.drive.value {
        AmsValue::Norton { g, j } => {
            let hash = fnv1a(
                fnv1a(hash, &[2]),
                &AmsValue::canonical_f64_bits(*g).to_le_bytes(),
            );
            fnv1a(hash, &AmsValue::canonical_f64_bits(*j).to_le_bytes())
        }
        AmsValue::Real(v) => fnv1a(fnv1a(hash, &[1]), &v.to_bits().to_le_bytes()),
        AmsValue::Logic { width, val, xz } => {
            hash = fnv1a(fnv1a(hash, &[0]), &width.to_le_bytes());
            for word in val.iter().chain(xz) {
                hash = fnv1a(hash, &word.to_le_bytes())
            }
            hash
        }
    }
}

pub fn event_log_hash(events: &[AmsBoundaryEvent]) -> u64 {
    events.iter().fold(FNV_OFFSET, hash_event)
}

/// Cumulative accepted mesh work and delivered boundary traffic across all groups.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BridgeMetrics {
    /// Complete steps on the sealed mesh. An interpolated prefix counts once its step is sealed.
    pub committed_steps: u64,
    /// Accepted speculative steps subsequently discarded, including a replaced straddling step.
    pub wasted_steps: u64,
    /// Group restores that discarded at least one accepted step.
    pub rollback_count: u64,
    /// Sum of consumed A→D publications and successfully settled D→A changes.
    pub boundary_events: u64,
    pub a2d_events: u64,
    pub d2a_changes: u64,
}

enum SearchResult {
    Clear,
    Earliest(PhysTime),
    Pending,
}

struct Prepared {
    group: usize,
    sim: Simulator,
    left: Mark,
    replay: Vec<Queued>,
    events: Vec<Publication>,
    norton_edits: Vec<NortonEdit>,
    jumped: bool,
    drives: Vec<InputDrive>,
}

#[derive(Default)]
struct Sequence {
    published: u64,
    preview: u64,
}

/// Electrically coupled partitions belong to one Simulator (and one Schur
/// solve). Independent groups can speculate separately; directed dependencies
/// propagate invalidation from upstream to downstream checkpoints.
pub struct AnalogSolverBridge {
    groups: Vec<Timeline>,
    prefix_store: Option<BoundaryPrefixStore>,
    downstream: Vec<Vec<usize>>,
    producers: Vec<u32>,
    scope: Vec<bool>,
    selected: Vec<(usize, usize)>,
    proofs: Vec<Proof>,
    prepared: Vec<Prepared>,
    phi: PhysTime,
    generation: u64,
    seq: BTreeMap<u32, Sequence>,
    event_hash: u64,
    depth: usize,
    a2d: u64,
    d2a: u64,
}
impl AnalogSolverBridge {
    pub fn new(sim: Simulator, tick_sec: f64, capacity: usize) -> Result<Self> {
        Self::new_at(sim, tick_sec, capacity, PhysTime(0))
    }
    /// Use seconds relative to the supplied 64.64 epoch in the DAE engine.
    pub fn new_at(
        sim: Simulator,
        tick_sec: f64,
        capacity: usize,
        origin: PhysTime,
    ) -> Result<Self> {
        let mut producers: Vec<_> = sim.guards.iter().map(|g| g.part).collect();
        producers.sort_unstable();
        producers.dedup();
        let depth = if sim.circuit.stateful() {
            1
        } else {
            usize::MAX
        };
        Ok(Self {
            prefix_store: None,
            groups: vec![Timeline::new(sim, tick_sec, capacity, origin)?],
            downstream: vec![vec![]],
            scope: vec![false],
            selected: Vec::new(),
            proofs: Vec::new(),
            prepared: Vec::new(),
            producers,
            phi: origin,
            generation: 0,
            seq: BTreeMap::new(),
            event_hash: FNV_OFFSET,
            depth,
            a2d: 0,
            d2a: 0,
        })
    }
    /// Begin indexing at K0 after configuring groups, bindings and the stop time.
    /// Each group's initial state must support portable checkpoints.
    pub fn start_prefix_store(&mut self, k0_sha: [u8; 32]) -> Result<()> {
        if self.prefix_store.is_some()
            || self.a2d != 0
            || self.d2a != 0
            || self.groups.iter().any(|g| g.through != g.origin)
        {
            return Err(error("prefix recording must start at the initial state"));
        }
        let root = self
            .groups
            .iter()
            .map(|g| g.sim.checkpoint(&[]))
            .collect::<Result<_>>()?;
        self.prefix_store = Some(BoundaryPrefixStore::new(k0_sha, root));
        Ok(())
    }

    fn check_setup_edit(&self) -> Result<()> {
        if self.prefix_store.is_some() {
            return Err(error(
                "experiment setup is fixed while recording physical prefixes",
            ));
        }
        Ok(())
    }

    pub fn boundary_prefix_store(&self) -> Option<&BoundaryPrefixStore> {
        self.prefix_store.as_ref()
    }

    pub fn into_boundary_prefix_store(self) -> Option<BoundaryPrefixStore> {
        self.prefix_store
    }

    /// Limit work per certification poll and the optional lookahead on negotiation.
    /// Zero selects one step. The legacy unbounded search does no extra prefetch.
    pub fn set_speculation_depth(&mut self, depth: usize) {
        self.depth = if self.groups.iter().any(|g| g.sim.circuit.stateful()) {
            1
        } else {
            depth.max(1)
        };
    }
    pub fn speculation_depth(&self) -> usize {
        self.depth
    }
    pub fn metrics(&self) -> BridgeMetrics {
        BridgeMetrics {
            committed_steps: self
                .groups
                .iter()
                .map(|g| g.anchor.state.stats.accepted)
                .sum(),
            wasted_steps: self.groups.iter().map(|g| g.wasted).sum(),
            rollback_count: self.groups.iter().map(|g| g.rollbacks).sum(),
            a2d_events: self.a2d,
            d2a_changes: self.d2a,
            boundary_events: self.a2d + self.d2a,
        }
    }
    pub(crate) fn sealed_observations(&self) -> (&[f64], &[crate::CurrentProbe]) {
        let state = &self.groups[0].anchor.state;
        (&state.x, &state.probes)
    }
    pub(crate) fn tick_sec(&self) -> f64 {
        self.groups[0].tick_sec
    }

    /// Deliver every observation through a known external breakpoint in a single batch.
    pub(crate) fn drain_through(
        &mut self,
        at: PhysTime,
        producers: &[u32],
    ) -> Result<Vec<AmsBoundaryEvent>> {
        if at < self.phi {
            return Err(error("nonmonotone boundary advance"));
        }
        for g in &mut self.groups {
            g.advance(at)?;
            if g.through == at
                && g.sim.time > 0.
                && g.sim.circuit.is_corner(g.sim.time)
                && g.stop.is_none_or(|stop| at < stop)
            {
                g.step()?;
            }
        }
        self.phi = at;
        self.take(at, |q| producers.contains(&q.event.part), true)
    }
    pub(crate) fn peek_through(
        &mut self,
        at: PhysTime,
        producers: &[u32],
    ) -> Result<Option<PhysTime>> {
        if at < self.phi {
            return Err(error("nonmonotone event lookup"));
        }
        loop {
            match self.search_time(self.phi, PhysTime(at.0.saturating_add(1)), producers, true)? {
                SearchResult::Clear => return Ok(None),
                SearchResult::Earliest(at) => return Ok(Some(at)),
                SearchResult::Pending => {}
            }
        }
    }
    pub fn add_group(&mut self, sim: Simulator) -> Result<usize> {
        self.check_setup_edit()?;
        let root = &self.groups[0];
        if self.groups.iter().any(|g| g.through != g.origin)
            || self.seq.values().any(|s| s.published > 0)
        {
            return Err(error("group registration after start"));
        }
        let producers: Vec<_> = sim.guards.iter().map(|g| g.part).collect();
        let group = Timeline::new(sim, root.tick_sec, root.capacity, root.origin)?;
        if group.sim.circuit.stateful() {
            self.depth = 1;
        }
        let id = self.groups.len();
        self.groups.push(group);
        self.downstream.push(vec![]);
        self.scope.push(false);
        for p in producers {
            self.add_producer(p);
        }
        Ok(id)
    }
    pub fn add_dependency(&mut self, upstream: usize, downstream: usize) -> Result<()> {
        self.check_setup_edit()?;
        if upstream >= self.groups.len() || downstream >= self.groups.len() {
            return Err(error("unknown group dependency"));
        }
        if !self.downstream[upstream].contains(&downstream) {
            self.downstream[upstream].push(downstream)
        }
        Ok(())
    }
    pub fn simulator(&self) -> &Simulator {
        &self.groups[0].sim
    }
    pub fn group(&self, i: usize) -> Option<&Simulator> {
        self.groups.get(i).map(|g| &g.sim)
    }
    pub fn pinned_time(&self) -> PhysTime {
        self.groups[0].committed
    }
    pub fn committed_trajectory_hash(&self) -> u64 {
        let digest = Timeline::committed_hash;
        if self.groups.len() == 1 {
            return digest(&self.groups[0]);
        }
        self.groups
            .iter()
            .fold(FNV_OFFSET, |h, g| fnv1a(h, &digest(g).to_le_bytes()))
    }
    /// Interpolate a voltage at a fixed-point time in the retained window.
    pub fn voltage_at(&self, t: PhysTime, node: crate::Node) -> Result<f64> {
        let g = &self.groups[0];
        if t == g.committed {
            return Ok(if let Some(dense) = &g.committed_dense {
                dense.node_at(node, g.fraction(t, &g.anchor, dense))
            } else {
                crate::voltage(&g.anchor.state.x, node)
            });
        }
        let (left, right) = g.bracket(t)?;
        Ok(if let Some(right) = right {
            let dense = right.dense.unwrap();
            dense.node_at(node, g.fraction(t, &left, &dense))
        } else {
            crate::voltage(&left.state.x, node)
        })
    }
    pub fn history_len(&self) -> usize {
        self.groups[0].history_len()
    }
    pub fn event_hash(&self) -> u64 {
        self.event_hash
    }
    /// Register the bidirectional port before advancing the partition.
    pub fn bind_norton_port(
        &mut self,
        part: usize,
        slot: u32,
        port: NortonPortId,
        driver: AmsDriverHandle,
    ) -> Result<()> {
        self.check_setup_edit()?;
        let group = self
            .groups
            .get_mut(part)
            .ok_or_else(|| error("unknown Norton partition"))?;
        let part = u32::try_from(part).map_err(|_| error("invalid partition index"))?;
        if group.through != group.origin || group.restart.is_some() || !group.delivered.is_empty() {
            return Err(error("late Norton port binding"));
        }
        let config = group
            .sim
            .circuit
            .norton_ports()
            .get(port.0)
            .ok_or_else(|| error("unknown Norton port"))?;
        if group.inputs.contains_key(&slot)
            || group.bindings.contains_key(&slot)
            || group.bindings.values().any(|b| b.port == port)
            || group
                .sim
                .guards
                .iter()
                .any(|g| (g.part, g.slot) == (part, slot))
        {
            return Err(error("duplicate Norton port or slot binding"));
        }
        let v = group.sim.voltage(config.node);
        let binding = Binding {
            part,
            slot,
            port,
            driver,
        };
        let event = binding.publish(&mut group.sim, 0., v)?;
        group.queue.push_back(Queued {
            at: group.origin,
            recorded: group.origin,
            event,
        });
        group.bindings.insert(slot, binding);
        group.anchor.state = group.sim.snapshot()?;
        self.add_producer(part);
        Ok(())
    }
    /// Signed charge through the most recently sealed physical time. Inside a
    /// mesh step, interpolate the cumulative ledger through its accepted stages.
    pub fn norton_port_charge(&self, part: usize, port: NortonPortId) -> Result<f64> {
        let group = self
            .groups
            .get(part)
            .ok_or_else(|| error("unknown Norton partition"))?;
        let left = &group.anchor;
        let initial = left
            .state
            .norton
            .get(port.0)
            .ok_or_else(|| error("unknown Norton port"))?
            .charge;
        let Some(step) = &group.committed_dense else {
            return Ok(initial);
        };
        let node = group.sim.circuit.norton_ports()[port.0].node;
        let (g, j) = left.state.norton_drives[port.0];
        let current = |u| g * step.node_at(node, u) - j;
        let h = step.end - step.start;
        let total: f64 = step
            .weights()
            .iter()
            .map(|&(u, w)| h * w * current(u))
            .sum();
        let mid = match step.method {
            crate::Method::TrBdf2 | crate::Method::Trapezoidal => {
                h * step.middle * 0.5 * (current(0.) + current(step.middle))
            }
            _ => step.middle * total,
        };
        Ok(initial
            + crate::Quadratic::through(0., mid, total, step.middle).at(group.fraction(
                group.committed,
                left,
                step,
            )))
    }
    pub fn bind_input(&mut self, slot: u32, driver: usize) -> Result<()> {
        self.bind_group_bus_input(0, slot, 0, driver)
    }
    pub fn bind_group_input(&mut self, group: usize, slot: u32, driver: usize) -> Result<()> {
        self.bind_group_bus_input(group, slot, 0, driver)
    }
    /// Route one little-endian bit of a packed logic slot to an L2E driver.
    pub fn bind_bus_input(&mut self, slot: u32, bit: u32, driver: usize) -> Result<()> {
        self.bind_group_bus_input(0, slot, bit, driver)
    }
    pub fn bind_group_bus_input(
        &mut self,
        group: usize,
        slot: u32,
        bit: u32,
        driver: usize,
    ) -> Result<()> {
        self.check_setup_edit()?;
        let g = self
            .groups
            .get_mut(group)
            .ok_or_else(|| error("unknown group"))?;
        if g.bindings.contains_key(&slot) {
            return Err(error("slot already bound to Norton port"));
        }
        if driver >= g.sim.circuit.drivers.len() {
            return Err(error("unknown L2E index"));
        }
        g.inputs.entry(slot).or_default().push((bit, driver));
        Ok(())
    }
    /// A finite experiment has no future publications past its declared stop.
    pub fn stop_at(&mut self, t: PhysTime) -> Result<()> {
        self.check_setup_edit()?;
        if self.groups.iter().any(|g| t < g.through) {
            return Err(error("stop before simulated horizon"));
        }
        for g in &mut self.groups {
            g.stop = Some(t)
        }
        Ok(())
    }
    /// Return the owned buffer from a consumed Clear certificate. A host that
    /// recycles it can certify or negotiate quiet ticks without allocating.
    pub fn recycle_proofs(&mut self, mut proofs: Vec<Proof>) {
        if proofs.capacity() > self.proofs.capacity() {
            proofs.clear();
            self.proofs = proofs;
        }
    }
    pub fn add_producer(&mut self, p: u32) {
        if let Err(i) = self.producers.binary_search(&p) {
            self.producers.insert(i, p);
        }
    }
    fn generation(&mut self, g: u64) -> Result<()> {
        if g < self.generation {
            return Err(error("stale generation"));
        }
        if g > self.generation {
            self.generation = g;
            for s in self.seq.values_mut() {
                s.published = 0;
            }
        }
        Ok(())
    }
    fn affected(&mut self, slots: &[u32]) {
        let all = slots.iter().any(|s| {
            !self
                .groups
                .iter()
                .any(|g| g.inputs.contains_key(s) || g.bindings.contains_key(s))
        });
        for (active, group) in self.scope.iter_mut().zip(&self.groups) {
            *active = all
                || slots
                    .iter()
                    .any(|s| group.inputs.contains_key(s) || group.bindings.contains_key(s));
        }
        loop {
            let mut changed = false;
            for (i, deps) in self.downstream.iter().enumerate() {
                if self.scope[i] {
                    for &j in deps {
                        changed |= !self.scope[j];
                        self.scope[j] = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    fn take(
        &mut self,
        through: PhysTime,
        select: impl Fn(&Queued) -> bool,
        consume: bool,
    ) -> Result<Vec<AmsBoundaryEvent>> {
        let selected = &mut self.selected;
        selected.clear();
        for (i, group) in self.groups.iter().enumerate() {
            for (j, q) in group
                .queue
                .iter()
                .take_while(|q| q.at <= through)
                .enumerate()
            {
                if select(q) {
                    selected.push((i, j));
                    let seq = self.seq.entry(q.event.part).or_default();
                    seq.preview = seq.published;
                }
            }
        }
        if selected.is_empty() {
            return Ok(Vec::new());
        }
        selected.sort_unstable_by_key(|&(i, j)| {
            let q = &self.groups[i].queue[j];
            (q.at, q.event.part, q.event.slot, i, j)
        });
        let mut out = Vec::with_capacity(selected.len());
        for &(i, j) in selected.iter() {
            let q = &self.groups[i].queue[j];
            let e = &q.event;
            let seq = self.seq.get_mut(&e.part).unwrap();
            seq.preview = seq
                .preview
                .checked_add(1)
                .ok_or_else(|| error("publication sequence exhausted"))?;
            out.push(AmsBoundaryEvent {
                at: q.at,
                part: e.part,
                slot: e.slot,
                driver: e.driver,
                generation: self.generation,
                seq: seq.preview,
                drive: AmsDrive {
                    value: e.value.clone(),
                    s0: 6,
                    s1: 6,
                },
            })
        }
        if consume {
            self.a2d += out.len() as u64;
            for &(i, j) in selected.iter() {
                let group = &mut self.groups[i];
                let q = &group.queue[j];
                let seq = self.seq.get_mut(&q.event.part).unwrap();
                seq.published = seq.preview;
                group.delivered.insert(
                    (q.event.part, q.event.slot),
                    (q.at, q.recorded, q.event.time),
                );
            }
            for g in &mut self.groups {
                while g
                    .queue
                    .front()
                    .is_some_and(|q| q.at <= through && select(q))
                {
                    g.queue.pop_front();
                }
                if g.queue.front().is_some_and(|q| q.at <= through) {
                    g.queue.retain(|q| q.at > through || !select(q));
                }
            }
            if let Some(store) = &mut self.prefix_store {
                store.delivered(&out);
            }
            for e in &out {
                self.event_hash = hash_event(self.event_hash, e)
            }
        }
        Ok(out)
    }
    fn search_time(
        &mut self,
        lower: PhysTime,
        upper: PhysTime,
        producers: &[u32],
        peek: bool,
    ) -> Result<SearchResult> {
        let eligible =
            |q: &Queued| q.at >= lower && q.at < upper && producers.contains(&q.event.part);
        // Walk the least-advanced horizon first. This avoids stalling on
        // a quiet island while another has a nearby edge. Every island reaches
        // the winning time without introducing an artificial DAE breakpoint.
        let mut earliest = self
            .groups
            .iter()
            .filter_map(|g| {
                g.queue
                    .iter()
                    .take_while(|q| q.at < upper)
                    .find(|q| eligible(q))
            })
            .map(|q| q.at)
            .min();
        let scope = &mut self.scope;
        for (active, group) in scope.iter_mut().zip(&self.groups) {
            *active = group
                .sim
                .guards
                .iter()
                .any(|guard| producers.contains(&guard.part))
                || group.bindings.values().any(|b| producers.contains(&b.part));
        }
        if scope.len() == 1 {
            scope[0] = !producers.is_empty();
        } else {
            if producers.iter().any(|p| {
                !self.groups.iter().any(|g| {
                    g.sim.guards.iter().any(|guard| guard.part == *p)
                        || g.bindings.values().any(|b| b.part == *p)
                })
            }) {
                scope.fill(true)
            }
            loop {
                let mut changed = false;
                for (i, deps) in self.downstream.iter().enumerate() {
                    if !scope[i] && deps.iter().any(|&j| scope[j]) {
                        scope[i] = true;
                        changed = true
                    }
                }
                if !changed {
                    break;
                }
            }
        }
        if upper == PhysTime(u128::MAX) {
            for (active, g) in scope.iter_mut().zip(&self.groups) {
                if *active && g.perpetually_clear() {
                    *active = false
                }
            }
        }
        // An unlimited horizon can have neither a future crossing nor a
        // provable equilibrium (for example a capacitor drifting away from
        // a threshold). Yield progress instead of trapping the host in a poll.
        let mut budget = if upper == PhysTime(u128::MAX) && self.depth == usize::MAX {
            4096
        } else {
            self.depth
        };
        loop {
            let goal = earliest.unwrap_or(upper);
            let next = self
                .groups
                .iter()
                .enumerate()
                .filter(|(i, g)| {
                    scope[*i]
                        && (g.through < goal.min(g.stop.unwrap_or(goal))
                            || (earliest == Some(g.through)
                                && g.stop.is_none_or(|s| g.through < s)
                                && g.sim.circuit.is_corner(g.sim.time)))
                })
                .min_by_key(|(_, g)| g.through)
                .map(|(i, _)| i);
            let Some(i) = next else { break };
            if budget == 0 {
                return Ok(SearchResult::Pending);
            }
            budget -= 1;
            let group = &mut self.groups[i];
            let old = group.queue.len();
            group.step()?;
            if upper == PhysTime(u128::MAX) && group.perpetually_clear() {
                scope[i] = false;
            }
            for q in group.queue.range(old..) {
                if eligible(q) {
                    earliest = Some(earliest.map_or(q.at, |at| at.min(q.at)))
                }
            }
        }
        if let Some(at) = earliest {
            if peek && self.depth != usize::MAX {
                // A previously queued edge can satisfy many consecutive polls. Bound the
                // outstanding mesh against the sealed anchor, even on repeated peeks.
                for (g, active) in self.groups.iter_mut().zip(scope.iter()) {
                    while *active
                        && budget > 0
                        && g.queue.len() < self.depth
                        && g.through < upper.min(g.stop.unwrap_or(upper))
                        && g.sim.stats.accepted - g.anchor.state.stats.accepted < self.depth as u64
                    {
                        g.step()?;
                        budget -= 1;
                    }
                }
            }
            return Ok(SearchResult::Earliest(at));
        }
        Ok(SearchResult::Clear)
    }
    fn search(
        &mut self,
        lower: PhysTime,
        upper: PhysTime,
        producers: &[u32],
        peek: bool,
    ) -> Result<Certification> {
        match self.search_time(lower, upper, producers, peek)? {
            SearchResult::Pending => return Ok(Certification::Pending),
            SearchResult::Earliest(at) => {
                if !peek {
                    self.phi = at;
                }
                return Ok(Certification::Earliest(self.take(
                    at,
                    |q| q.at == at && producers.contains(&q.event.part),
                    !peek,
                )?));
            }
            SearchResult::Clear => {}
        }
        let mut proofs = std::mem::take(&mut self.proofs);
        proofs.extend(producers.iter().map(|&p| Proof {
            producer: p,
            generation: self.generation,
            through: upper,
            published_seq: self.seq.get(&p).map_or(0, |s| s.published),
        }));
        Ok(Certification::Clear(proofs))
    }
}
impl AmsBridge for AnalogSolverBridge {
    fn open(&mut self, k: SvTick) -> Result<Vec<AmsBoundaryEvent>> {
        let at = PhysTime::at(k);
        let lower = PhysTime::slot_lower_bound(k);
        if at < self.phi {
            return Err(error("nonmonotone open"));
        }
        for g in &mut self.groups {
            g.advance(at)?;
            if g.through == at
                && g.sim.time > 0.
                && g.sim.circuit.is_corner(g.sim.time)
                && g.stop.is_none_or(|s| at < s)
            {
                g.step()?;
            }
            if g.queue.front().is_some_and(|q| q.at < lower) {
                return Err(error("open skipped an undelivered analog event"));
            }
        }
        self.phi = at;
        self.take(at, |q| q.at >= lower, true)
    }
    fn settle(
        &mut self,
        phi: PhysTime,
        g: u64,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>> {
        if phi < self.phi || g < self.generation {
            return Err(error("stale settle"));
        }
        if changes.is_empty() {
            self.generation(g)?;
            self.phi = phi;
            return self.take(phi, |q| q.at == phi, true);
        }
        for group in &mut self.groups {
            group.norton_edits.clear();
            for index in group.changed_drivers.drain(..) {
                group.drive_scratch[index] = None;
            }
        }
        for change in changes {
            let mut bound = false;
            for group in &mut self.groups {
                if let Some(&binding) = group.bindings.get(&change.slot) {
                    bound = true;
                    let AmsValue::Norton { g, j } = change.value else {
                        return Err(error("expected Norton boundary value"));
                    };
                    crate::circuit::validate_norton_drive(g, j)?;
                    group
                        .norton_edits
                        .insert(change.slot, NortonEdit { binding, g, j });
                }
                if let Some(bindings) = group.inputs.get(&change.slot) {
                    bound = true;
                    for &(bit, index) in bindings {
                        let logic = Logic::from_bit(&change.value, bit)?;
                        let strength = change.strength.get(bit as usize).copied().unwrap_or((6, 6));
                        let drive = InputDrive::decode(index, logic, strength);
                        if group.drive_scratch[index].replace(drive).is_none() {
                            group.changed_drivers.push(index);
                        }
                    }
                }
            }
            if !bound {
                return Err(error("unbound digital input"));
            }
        }
        self.prepared.clear();
        for (i, group) in self.groups.iter_mut().enumerate() {
            group.changed_drivers.sort_unstable();
            let drives: Vec<_> = group
                .changed_drivers
                .drain(..)
                .filter_map(|index| group.drive_scratch[index].take())
                .filter(|d| {
                    group
                        .sim
                        .circuit
                        .driver(d.index)
                        .changes_target(d.logic, d.s0, d.s1)
                })
                .collect();
            if drives.is_empty() && group.norton_edits.is_empty() {
                continue;
            }
            group.advance(phi)?;
            let (mut sim, left, replay) = group.input_checkpoint(phi)?;
            let seed = sim.jump_seed()?;
            for d in &drives {
                d.apply(&mut sim);
            }
            let norton_edits: Vec<_> = group.norton_edits.values().copied().collect();
            let mut jumped = !drives.is_empty();
            for edit in &norton_edits {
                let id = edit.binding.port.0;
                let state = &mut sim.norton[id];
                let rounds = state
                    .rounds
                    .filter(|(at, _)| *at == phi)
                    .map_or(1, |(_, n)| n + 1);
                if rounds > 8 {
                    return Err(error(
                        "RNM-LOOP: Norton boundary exceeded 8 zero-delay iterations",
                    ));
                }
                state.rounds = Some((phi, rounds));
                if sim.circuit.norton_drives[id] != (edit.g, edit.j) {
                    jumped = true;
                    edit.apply(&mut sim);
                }
            }
            let mut events: Vec<Publication> = if jumped {
                sim.jump_from(&seed)?
                    .into_iter()
                    .map(Publication::from)
                    .collect()
            } else {
                vec![]
            };
            for binding in group.bindings.values() {
                binding.endpoint(
                    &mut sim,
                    group.norton_edits.contains_key(&binding.slot),
                    &mut events,
                )?;
            }
            self.prepared.push(Prepared {
                group: i,
                norton_edits,
                jumped,
                sim,
                left,
                replay,
                events,
                drives,
            });
        }
        // Capture the right limit before publishing the batch. A no-op input or
        // an unaffected island keeps its natural mesh, which can straddle phi.
        let mut checkpoints = Vec::new();
        if self.prefix_store.is_some() {
            let mut prepared = self.prepared.iter().peekable();
            for (i, group) in self.groups.iter_mut().enumerate() {
                let cp = if let Some(p) = prepared.next_if(|p| p.group == i) {
                    p.sim.checkpoint(&[])?
                } else {
                    group.advance(phi)?;
                    let (left, _) = group.bracket(phi)?;
                    group.sim.replay(&left.state)?.checkpoint(&[])?
                };
                checkpoints.push(cp);
            }
        }
        self.generation(g)?;
        self.phi = phi;
        for Prepared {
            group: i,
            norton_edits,
            jumped,
            sim,
            left,
            replay,
            events,
            drives,
        } in self.prepared.drain(..)
        {
            let group = &mut self.groups[i];
            group.discard_after(left.state.stats.accepted);
            group.queue.retain(|q| q.recorded <= left.at);
            group.queue.extend(replay);
            group.history.clear();
            group.input_log.push(InputRecord {
                corner: (left.at == phi && !sim.circuit.transitions.is_empty())
                    .then(|| left.state.clone()),
                at: phi,
                drives,
                norton_edits,
                jumped,
                norton: sim.norton.clone(),
                guards: sim.guards.iter().map(|g| g.memory()).collect(),
            });
            group.through = phi;
            group.restart = Some(Mark {
                at: phi,
                state: sim.snapshot()?,
                dense: None,
            });
            group.sim = sim;
            group.queue.extend(events.into_iter().map(|event| Queued {
                at: phi,
                recorded: phi,
                event,
            }));
        }
        self.d2a += changes.len() as u64;
        let out = self.take(phi, |q| q.at == phi, true)?;
        if let Some(store) = &mut self.prefix_store {
            store.append(phi, changes, checkpoints);
        }
        Ok(out)
    }
    fn invalidate(&mut self, g: u64, slots: &[u32]) -> Result<()> {
        if g < self.generation {
            return Err(error("stale invalidation"));
        }
        self.affected(slots);
        for (group, &active) in self.groups.iter_mut().zip(&self.scope) {
            if !active {
                continue;
            }
            group.advance(self.phi)?;
            if group.through > self.phi {
                group.rewind(self.phi)?;
            }
        }
        self.generation(g)?;
        Ok(())
    }
    fn certify(
        &mut self,
        phi: PhysTime,
        upper: PhysTime,
        g: u64,
        producers: &[u32],
    ) -> Result<Certification> {
        if phi < self.phi || upper < phi {
            return Err(error("invalid certification interval"));
        }
        self.generation(g)?;
        for &p in producers {
            self.add_producer(p);
        }
        self.search(phi, upper, producers, false)
    }
    fn seal(&mut self, _k: SvTick, phi: PhysTime) -> Result<()> {
        if phi < self.phi {
            return Err(error("nonmonotone seal"));
        }
        for g in &mut self.groups {
            g.advance(phi)?;
        }
        for group in &mut self.groups {
            group.commit(phi)?;
        }
        self.phi = phi;
        Ok(())
    }
    fn negotiate(&mut self, digital: Option<SvTick>, g: u64) -> Result<Certification> {
        self.generation(g)?;
        let horizon = digital
            .map(PhysTime::slot_lower_bound)
            .unwrap_or(PhysTime(u128::MAX));
        let producers = std::mem::take(&mut self.producers);
        let result = self.search(self.phi, horizon, &producers, true);
        self.producers = producers;
        result
    }
}

#[cfg(test)]
mod strength_tests {
    use super::*;
    #[test]
    fn signed_intervals_preserve_both_contention_endpoints() {
        for (raw, expected) in [
            ((-6, 6), (6, 6)),
            ((-7, -7), (7, 0)),
            ((-6, -6), (6, 0)),
            ((0, 0), (0, 0)),
            ((i8::MIN, i8::MAX), (7, 7)),
        ] {
            let drive = InputDrive::decode(0, Logic::X, raw);
            assert_eq!((drive.s0, drive.s1), expected);
        }
    }
}
