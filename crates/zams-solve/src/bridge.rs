use crate::{api::*, error, fnv1a, Crossing, Logic, Result, Simulator, FNV_OFFSET};
use std::collections::{BTreeMap, VecDeque};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

mod ahead;
#[cfg(test)]
mod ahead_tests;
mod checkpoint;
#[cfg(test)]
mod dense_tests;
#[cfg(test)]
mod eenet;
mod lanes;
#[cfg(test)]
mod slice_tests;
pub use checkpoint::{BranchPort, BridgeCheckpoint};
mod norton_net;
pub use norton_net::{norton_sum, NortonDriver, NortonNet};
mod norton;
mod prefix;
use crate::{
    integrate::{CrossingReport, DriveChange},
    NortonPortId,
};
use norton::Binding;
pub use norton::{DcDrive, NortonPublicationMode};
pub use prefix::*;

#[derive(Clone)]
struct Publication {
    time: f64,
    part: u32,
    slot: u32,
    driver: AmsDriverHandle,
    value: AmsValue,
    norton_sample: Option<(f64, f64)>,
}
impl From<Crossing> for Publication {
    fn from(e: Crossing) -> Self {
        Self {
            time: e.time,
            part: e.part,
            slot: e.slot,
            driver: e.driver,
            value: e.value.value(),
            norton_sample: None,
        }
    }
}

#[derive(Clone, Copy)]
struct NortonEdit {
    fixed_cap: Option<f64>,
    binding: Binding,
    g: f64,
    j: f64,
}
fn apply_inputs(
    sim: &mut Simulator,
    seed: &crate::JumpSeed,
    drives: &[InputDrive],
    norton_edits: &[NortonEdit],
) -> Result<Vec<Crossing>> {
    let mut change = DriveChange::None;
    for drive in drives {
        drive.apply(sim);
        change = DriveChange::Jump;
    }
    for edit in norton_edits {
        if edit.fixed_cap != sim.circuit.norton_ports()[edit.binding.port.0].fixed_cap {
            return Err(error("COSIM-EE-CAP: incompatible replay"));
        }
        change = change.max(sim.apply_norton_target(edit.binding.port, (edit.g, edit.j))?);
    }
    sim.settle_drive_change(seed, change, CrossingReport::Boundary)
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

impl Mark {
    fn observed_x(&self) -> &Arc<[f64]> {
        self.state.noise_right_limit.get().unwrap_or(&self.state.x)
    }
}

/// Part of an accepted DAE step covered by this seal. Both bounds are host
/// times. The underlying polynomial can extend beyond either bound.
pub struct CommittedSegment<'a> {
    pub start: PhysTime,
    pub end: PhysTime,
    pub step: &'a crate::DenseStep,
    /// Group-local device bindings for evaluating observables on this step.
    pub circuit: &'a crate::Circuit,
    /// Settled state at an accepted endpoint, including coincident jumps.
    /// An interior end has only the polynomial value.
    pub right_limit: Option<&'a [f64]>,
    mesh_start: PhysTime,
    mesh_end: PhysTime,
    tick_sec: f64,
}

impl CommittedSegment<'_> {
    /// Parameter for DenseStep::node_at, clipped to the committed interval.
    pub fn fraction(&self, time: PhysTime) -> f64 {
        let time = time.clamp(self.start, self.end);
        if time == self.mesh_end {
            1.
        } else {
            (time.diff_sec(self.mesh_start, self.tick_sec) / (self.step.end - self.step.start))
                .clamp(0., 1.)
        }
    }
}

// Keep the polynomial, settled voltages and any tracked terminal samples.
// Full simulator snapshots can leave the rollback ring during a long seal.
struct DenseSpan {
    mesh_start: PhysTime,
    mesh_end: PhysTime,
    step: Arc<crate::DenseStep>,
    right_limit: Option<Arc<[f64]>>,
    terminal_history: Option<Arc<crate::integrate::TerminalHistory>>,
}

impl DenseSpan {
    // Charge even shared endpoints in full. Allow for the staging Vec's spare
    // capacity and the reference counts on the four retained Arc allocations.
    fn retained_bytes(&self) -> Option<usize> {
        let samples = self
            .step
            .first
            .len()
            .checked_add(self.step.stage.capacity())?
            .checked_add(self.step.last.len())?
            .checked_add(self.right_limit.as_ref().map_or(0, |x| x.len()))?;
        let terminals = match &self.terminal_history {
            Some(history) => history.retained_bytes()?,
            None => 0,
        };
        samples
            .checked_mul(size_of::<f64>())?
            .checked_add(terminals)?
            .checked_add(
                size_of::<crate::DenseStep>()
                    + 4 * size_of::<[usize; 2]>()
                    + 4 * size_of::<(usize, DenseSpan)>(),
            )
    }

    fn visit(
        &self,
        group: &Timeline,
        from: PhysTime,
        phi: PhysTime,
        visit: impl FnOnce(CommittedSegment<'_>),
    ) {
        // The speculative simulator may be several steps ahead of this
        // span. Use the accepted step's own incoming and settled currents.
        let mut local;
        let mut circuit = &group.sim.circuit;
        if self.terminal_history.is_some() {
            local = circuit.clone();
            local.terminal_history.clone_from(&self.terminal_history);
            circuit = &local;
        }
        visit(CommittedSegment {
            start: self.mesh_start.max(from),
            end: self.mesh_end.min(phi),
            step: &self.step,
            circuit,
            right_limit: self.right_limit.as_deref(),
            mesh_start: self.mesh_start,
            mesh_end: self.mesh_end,
            tick_sec: group.tick_sec,
        });
    }
}

#[derive(Clone)]
struct Queued {
    at: PhysTime,
    event: Publication,
    recorded: PhysTime,
}

struct Delivery {
    at: PhysTime,
    recorded: PhysTime,
    time: f64,
    norton_sample: Option<(f64, f64)>,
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
    fn from_change(change: &BoundaryChange, bit: u32, index: usize) -> Result<Self> {
        let logic = Logic::from_bit(&change.value, bit)?;
        let strength = change.strength.get(bit as usize).copied().unwrap_or((6, 6));
        Ok(Self::decode(index, logic, strength))
    }
    fn apply(self, sim: &mut Simulator) {
        sim.circuit
            .runtime_driver_mut(self.index)
            .drive(sim.time, self.logic, self.s0, self.s1);
    }
}
struct InputRecord {
    // Only the mesh after this endpoint was re-integrated to land on the input.
    from: PhysTime,
    end: f64,
    at: PhysTime,
    drives: Vec<InputDrive>,
    guards: Vec<crate::guard::GuardMemory>,
    // Every leg of an electrical pad is replayed in this slot-ordered batch.
    norton_edits: Vec<NortonEdit>,
    norton: crate::SnapshotData<Vec<crate::integrate::NortonObservation>>,
}

struct Timeline {
    ahead: VecDeque<ahead::Ahead>,
    quota: usize,
    host_workers: Option<usize>,
    sim: Simulator,
    tick_sec: f64,
    origin: PhysTime,
    capacity: usize,
    anchor: Mark,
    history: VecDeque<Mark>,
    dense_stream: bool,
    dense_retry_through: Option<PhysTime>,
    mesh_evictions: u64,
    restart: Option<Mark>,
    input_log: Vec<InputRecord>,
    committed: PhysTime,
    // The polynomial containing the seal remains readable across invalidation.
    committed_dense: Option<Arc<crate::DenseStep>>,
    // One pinned successor outside the rollback ring, even if the ring evicts it.
    committed_next: Option<Mark>,
    through: PhysTime,
    queue: VecDeque<Queued>,
    projected: Vec<Queued>,
    mesh_row: Vec<f64>,
    delivered: BTreeMap<(u32, u32), Delivery>,
    inputs: BTreeMap<u32, Vec<(u32, usize)>>,
    drive_scratch: Vec<Option<InputDrive>>,
    bindings: BTreeMap<u32, Binding>,
    norton_edits: BTreeMap<u32, NortonEdit>,
    changed_drivers: Vec<usize>,
    stop: Option<PhysTime>,
    // Mesh ending at or before each frontier was taken under the paired stop.
    // Only needed when a host edits the stop with unsealed steps bounded by that stop.
    replay_stops: Vec<(PhysTime, PhysTime)>,
    wasted: u64,
    replayed_steps: AtomicU64,
    rollbacks: u64,
}
impl Timeline {
    fn new(mut sim: Simulator, tick_sec: f64, capacity: usize, origin: PhysTime) -> Result<Self> {
        // A zero-gain floor must see the same cell cuts and history restarts
        // as the noisy run, including during replay of evicted dense steps.
        if sim.config.noise_scale == 0.
            && sim.config.white_noise_seed.is_some()
            && sim.config.noise_fmax.is_some()
        {
            sim.config.keep_noise_clock = true;
        }
        sim.config.check_norton_slope(&sim.circuit)?;
        if !(tick_sec.is_finite() && tick_sec > 0.) || capacity < 2 || sim.time != 0. {
            return Err(error(
                "invalid bridge timebase, initial time or ring capacity",
            ));
        }
        // A NaN comparison can silently disarm a receiver before its first
        // crossing. Reject bad surfaces before queuing even epoch events.
        for g in sim.boundary_guards() {
            use crate::Threshold::*;
            let valid = match g.threshold {
                Periodic { period, offset } => {
                    period.is_finite() && period > 0. && offset.is_finite()
                }
                Absolute { low, high }
                | Differential { low, high, .. }
                | Ratio { low, high, .. }
                | Nonlinear { low, high, .. } => low.is_finite() && high.is_finite(),
            };
            if !valid
                || ![g.tx, g.tx_x, g.min_span, g.epsilon_g, g.epsilon_arm]
                    .into_iter()
                    .all(f64::is_finite)
            {
                return Err(error(
                    "invalid bridge receiver threshold, hysteresis or dwell",
                ));
            }
        }
        let queue = sim
            .boundary_guards()
            .filter_map(crate::SsE2l::initial_event)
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
        Ok(Self::from_mark(
            sim, tick_sec, capacity, origin, anchor, queue,
        ))
    }

    fn from_mark(
        sim: Simulator,
        tick_sec: f64,
        capacity: usize,
        origin: PhysTime,
        anchor: Mark,
        queue: VecDeque<Queued>,
    ) -> Self {
        Self {
            ahead: VecDeque::new(),
            quota: 8,
            host_workers: None,
            committed_next: None,
            committed_dense: None,
            committed: anchor.at,
            restart: None,
            input_log: vec![],
            drive_scratch: vec![None; sim.circuit.drivers.len()],
            changed_drivers: vec![],
            sim,
            tick_sec,
            origin,
            capacity,
            through: anchor.at,
            anchor,
            history: VecDeque::new(),
            dense_stream: false,
            dense_retry_through: None,
            mesh_evictions: 0,
            queue,
            projected: Vec::new(),
            mesh_row: Vec::new(),
            delivered: BTreeMap::new(),
            inputs: BTreeMap::new(),
            bindings: BTreeMap::new(),
            norton_edits: BTreeMap::new(),
            stop: None,
            replay_stops: Vec::new(),
            wasted: 0,
            replayed_steps: AtomicU64::new(0),
            rollbacks: 0,
        }
    }
    fn history_len(&self) -> usize {
        1 + usize::from(self.restart.is_some()) + self.history.len()
    }
    fn seconds(&self, t: PhysTime) -> f64 {
        t.diff_sec(self.origin, self.tick_sec)
    }

    // A host corner rounds left.time + (corner - left.at). A natural
    // left endpoint may also lose one quantum on the 64.64 clock.
    fn within_clock_rounding(&self, at: PhysTime, time: f64) -> bool {
        let seconds = self.seconds(at);
        let rounding = 4. * f64::EPSILON * seconds + self.tick_sec * 2_f64.powi(-64);
        (seconds - time).abs() <= rounding
    }

    // Polls and seals never clip a natural step. The experiment stop bounds
    // the noise budget and gives FINAL_STEP an accepted endpoint.
    fn natural_step_limit(&self, from: PhysTime) -> f64 {
        let index = self
            .replay_stops
            .partition_point(|&(through, _)| through <= from);
        self.replay_stops
            .get(index)
            .map(|&(_, stop)| stop)
            .or_else(|| self.step_stop())
            .map_or(f64::MAX, |stop| self.seconds(stop))
    }

    fn set_stop(&mut self, stop: PhysTime) {
        if self.stop == Some(stop) {
            return;
        }
        self.truncate_replay_stops(self.through);
        if let Some(old) = self.step_stop() {
            let last = self.replay_stops.last().map_or(self.anchor.at, |r| r.0);
            if last < self.through {
                self.replay_stops.push((self.through, old));
            }
        }
        self.stop = Some(stop);
    }

    fn truncate_replay_stops(&mut self, at: PhysTime) {
        if at <= self.anchor.at {
            self.replay_stops.clear();
            return;
        }
        let index = self
            .replay_stops
            .partition_point(|&(through, _)| through < at);
        if let Some(record) = self.replay_stops.get_mut(index) {
            record.0 = at;
            self.replay_stops.truncate(index + 1);
        }
    }

    fn step_stop(&self) -> Option<PhysTime> {
        self.stop.filter(|_| {
            self.sim.config.noise_clock_enabled() || self.sim.circuit.native_final_step()
        })
    }

    fn physical(&self, t: f64) -> Result<PhysTime> {
        self.project_time(t, false)
    }

    fn mesh_end(&self, from: PhysTime, step: &crate::DenseStep) -> Result<PhysTime> {
        let at = self.physical(step.end)?;
        if at > from {
            return Ok(at);
        }
        // A computed ramp end and a source knot can be adjacent binary64
        // seconds whose products with the tick rate round to the same value.
        // Scale the interval itself before adding it to the 64.64 clock.
        if at == from && self.physical(step.start)? == from {
            let span = PhysTime::from_sec(step.end - step.start, self.tick_sec)?;
            if span.0 > 0 {
                return from
                    .0
                    .checked_add(span.0)
                    .map(PhysTime)
                    .ok_or_else(|| error("physical time overflow"));
            }
        }
        Err(error("step smaller than fixed-point resolution"))
    }

    fn project_time(&self, t: f64, receiver: bool) -> Result<PhysTime> {
        // Preserve the exact host endpoint when the finite step limit rounds
        // to solver seconds and back to a neighbouring fixed-point stamp.
        let index = self
            .replay_stops
            .partition_point(|&(through, _)| self.seconds(through) < t);
        let stop = self
            .replay_stops
            .get(index)
            .map(|r| r.1)
            .or_else(|| self.step_stop());
        if let Some(stop) = stop.filter(|&s| t == self.seconds(s)) {
            return Ok(stop);
        }
        // Project clock edges by cell number. Converting the rounded
        // product in seconds back to ticks can miss even an exact half tick.
        let clock = self
            .sim
            .config
            .noise_fmax
            .filter(|_| !receiver && self.sim.config.noise_clock_enabled());
        let edge = clock.and_then(|fmax| {
            crate::noise::NoiseCell::edge_index(t, 0.5 / fmax).map(|i| (i, 2. * fmax))
        });
        let offset = if let Some((index, hz)) = edge {
            PhysTime::from_clock_edge(index, hz, self.tick_sec)?
        } else if receiver {
            PhysTime::receiver_offset(t, self.tick_sec)?
        } else {
            PhysTime::from_sec(t, self.tick_sec)?
        };
        let time = self
            .origin
            .0
            .checked_add(offset.0)
            .map(PhysTime)
            .ok_or_else(|| error("physical time overflow"))?;
        Ok(if receiver {
            time.receiver_deadline(self.origin)
        } else {
            time
        })
    }
    fn floor(&self, t: PhysTime) -> &Mark {
        std::iter::once(&self.anchor)
            .chain(self.valid_committed_next().filter(|m| m.at <= t))
            .chain(self.history.iter().rev().find(|m| m.at <= t))
            .chain(self.restart.iter().filter(|m| m.at <= t))
            .max_by_key(|m| m.at)
            .unwrap()
    }

    fn valid_committed_next(&self) -> Option<&Mark> {
        // An input can preempt the step after its dense prefix was sealed.
        self.committed_next
            .as_ref()
            .filter(|m| self.input_log.first().is_none_or(|r| r.at > m.at))
    }

    fn replay_drives(&self, sim: &mut Simulator, at: PhysTime) -> Result<()> {
        let first = self.input_log.partition_point(|r| r.at < at);
        for record in self.input_log[first..].iter().take_while(|r| r.at == at) {
            let seed = sim.jump_seed()?;
            apply_inputs(sim, &seed, &record.drives, &record.norton_edits)?;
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
        if let Some(next) = self.valid_committed_next() {
            if t < next.at {
                return Ok((self.anchor.clone(), Some(next.clone())));
            }
            if t == next.at {
                return Ok((next.clone(), None));
            }
        }
        self.walk(self.floor(t).clone(), t, |_| Ok(()))
    }

    // Visit every completed endpoint from the supplied mesh mark through t.
    // At an input, emit only the state after all coincident drives.
    fn walk(
        &self,
        mut left: Mark,
        t: PhysTime,
        mut visit: impl FnMut(&Mark) -> Result<()>,
    ) -> Result<(Mark, Option<Mark>)> {
        if Arc::ptr_eq(&left.state, &self.anchor.state)
            && self.input_log.first().is_some_and(|r| r.at == left.at)
        {
            left = self.settled_mark(left.at, &left)?;
            visit(&left)?;
        }
        while left.at < t {
            let input = self
                .input_log
                .get(self.input_log.partition_point(|r| r.at <= left.at));
            let clipped = input.filter(|r| r.from <= left.at);
            // Distinct fixed-point input times can map to the same solver time.
            if let Some(r) = clipped.filter(|r| r.end <= left.state.time && r.at <= t) {
                left = self.settled_mark(r.at, &left)?;
                visit(&left)?;
                continue;
            }

            let cached = self
                .cached_successor(&left)
                .filter(|m| input.is_none_or(|r| m.at <= r.at));
            let replay = cached.is_none();
            let next = if let Some(next) = cached {
                next
            } else if let Some(r) = clipped.filter(|r| r.end > left.state.time) {
                self.replay_mark(&left, r.end, Some(r.at))?
            } else {
                self.replay_mark(&left, self.natural_step_limit(left.at), None)?
            };
            if next.at > t {
                return Ok((left, Some(next)));
            }
            left = if replay && input.is_some_and(|r| r.at == next.at) {
                let mut settled = self.settled_mark(next.at, &next)?;
                settled.dense = next.dense;
                settled
            } else {
                next
            };
            visit(&left)?;
        }
        Ok((left, None))
    }

    fn fraction(&self, t: PhysTime, left: &Mark, dense: &crate::DenseStep) -> f64 {
        (t.diff_sec(left.at, self.tick_sec) / (dense.end - dense.start)).clamp(0., 1.)
    }

    fn settled_mark(&self, at: PhysTime, incoming: &Mark) -> Result<Mark> {
        if let Some(restart) = self.restart.as_ref().filter(|m| m.at == at) {
            return Ok(restart.clone());
        }
        let mut sim = self.sim.replay(&incoming.state)?;
        self.replay_drives(&mut sim, at)?;
        Ok(Mark {
            at,
            state: sim.snapshot()?,
            dense: None,
        })
    }

    fn cached_successor(&self, left: &Mark) -> Option<Mark> {
        if Arc::ptr_eq(&left.state, &self.anchor.state) {
            if let Some(next) = self.valid_committed_next() {
                return Some(next.clone());
            }
        }
        let index = self.history.partition_point(|m| m.at <= left.at);
        self.history
            .get(index)
            .into_iter()
            .chain(&self.restart)
            .find(|m| {
                m.at > left.at && m.dense.as_ref().is_some_and(|d| d.start == left.state.time)
            })
            .cloned()
    }

    fn replay_mark(&self, left: &Mark, limit: f64, input_at: Option<PhysTime>) -> Result<Mark> {
        let mut sim = self.sim.replay(&left.state)?;
        let (dense, _) = Self::observed_step(&self.bindings, &mut sim, limit)?;
        self.replayed_steps.fetch_add(1, Ordering::Relaxed);
        let at = match input_at {
            Some(at) if sim.time == limit => at,
            _ => self.mesh_end(left.at, &dense)?,
        };
        Ok(Mark {
            at,
            state: sim.snapshot()?,
            dense: Some(Arc::new(dense)),
        })
    }

    fn endpoint_x<'a>(&self, mark: &'a Mark) -> Result<&'a Arc<[f64]>> {
        if !mark.state.ends_noise_cell()
            || mark.at >= self.through
            || mark.state.noise_right_limit.get().is_some()
        {
            return Ok(mark.observed_x());
        }
        // An evicted outgoing step may have been clipped to a host drive.
        // Recover its original polynomial under the same replay limits.
        let (left, right) = self.walk(mark.clone(), PhysTime(mark.at.0 + 1), |_| Ok(()))?;
        let next = right.unwrap_or(left);
        Ok(match next.dense.filter(|d| d.start == mark.state.time) {
            Some(d) => mark.state.noise_right_limit.get_or_init(|| d.first.clone()),
            None => &mark.state.x,
        })
    }

    fn committed_voltage(&self, node: crate::Node) -> f64 {
        if let Some(dense) = &self.committed_dense {
            dense.node_at(node, self.fraction(self.committed, &self.anchor, dense))
        } else {
            crate::voltage(self.anchor.observed_x(), node)
        }
    }

    fn seal_bracket(&self, t: PhysTime) -> Result<(Mark, Option<Mark>)> {
        let (left, right) = self.bracket(t)?;
        if right.is_none() {
            self.endpoint_x(&left)?;
        }
        Ok((left, right))
    }

    fn commit(&mut self, t: PhysTime) -> Result<()> {
        if t == self.committed && self.restart.is_none() && self.input_log.is_empty() {
            return Ok(());
        }
        if t >= self.committed
            && t <= self.through
            && self.valid_committed_next().is_some_and(|m| t < m.at)
        {
            self.committed = t;
            return Ok(());
        }
        let (left, right) = self.seal_bracket(t)?;
        self.pin(t, left, right);
        Ok(())
    }

    fn pin(&mut self, t: PhysTime, left: Mark, right: Option<Mark>) {
        self.committed_dense = right.as_ref().and_then(|m| m.dense.clone());
        self.committed_next = right;
        while self.history.front().is_some_and(|m| m.at <= left.at) {
            self.history.pop_front();
        }
        self.restart = None;
        self.input_log.retain(|r| r.at > left.at);
        let obsolete = self
            .replay_stops
            .partition_point(|&(through, _)| through <= left.at);
        self.replay_stops.drain(..obsolete);
        self.anchor = left;
        self.committed = t;
    }

    fn check_dense_stream(&self) -> Result<()> {
        if self.dense_stream
            || (self.dense_retry_through == Some(self.through) && self.input_log.is_empty())
        {
            return Ok(());
        }
        // A restored or interpolated seal can pin one successor outside the ring.
        let next = self.valid_committed_next();
        let mut prev = next.unwrap_or(&self.anchor);
        let tail = self.history.partition_point(|m| m.at <= prev.at);
        let complete = self.history.range(tail..).all(|m| {
            let contiguous = m.dense.as_ref().is_some_and(|d| d.start == prev.state.time);
            prev = m;
            contiguous
        });
        if !complete || prev.at != self.through || !self.input_log.is_empty() {
            return Err(error(
                "enable dense streaming before lookahead or input settlement",
            ));
        }
        Ok(())
    }

    fn visit_dense(
        &self,
        from: PhysTime,
        phi: PhysTime,
        (left, right): &(Mark, Option<Mark>),
        mut visit: impl FnMut(DenseSpan) -> Result<()>,
    ) -> Result<()> {
        let mut mesh_start = self.anchor.at;
        let mut emit = |mark: &Mark| {
            let start = mesh_start.max(from);
            let end = mark.at.min(phi);
            if let Some(step) = mark.dense.as_ref().filter(|_| start < end) {
                visit(DenseSpan {
                    mesh_start,
                    mesh_end: mark.at,
                    step: step.clone(),
                    terminal_history: mark.state.terminal_history.clone(),
                    right_limit: (end == mark.at)
                        .then(|| self.endpoint_x(mark).cloned())
                        .transpose()?,
                })?;
            }
            mesh_start = mark.at;
            Ok(())
        };
        self.walk(self.anchor.clone(), left.at, &mut emit)?;
        if let Some(mark) = right {
            emit(mark)?;
        }
        Ok(())
    }

    fn commit_with_mesh(
        &mut self,
        t: PhysTime,
        nodes: &[crate::Node],
        mut visit: impl FnMut(PhysTime, &[f64]),
    ) -> Result<()> {
        let mut row = std::mem::take(&mut self.mesh_row);
        let endpoint = |mark: &Mark| {
            if self.committed <= mark.at && mark.at < t {
                row.clear();
                let x = self.endpoint_x(mark)?;
                row.extend(nodes.iter().map(|&n| crate::voltage(x, n)));
                visit(mark.at, &row);
            }
            Ok(())
        };
        let (left, right) = self.walk(self.anchor.clone(), t, endpoint)?;
        if right.is_none() {
            self.endpoint_x(&left)?;
        }
        self.pin(t, left, right);
        row.clear();
        if let Some(dense) = &self.committed_dense {
            let u = self.fraction(t, &self.anchor, dense);
            row.extend(nodes.iter().map(|&n| dense.node_at(n, u)));
        } else {
            let x = self.anchor.observed_x();
            row.extend(nodes.iter().map(|&n| crate::voltage(x, n)));
        }
        visit(t, &row);
        self.mesh_row = row;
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

    fn save(
        &mut self,
        dense: crate::DenseStep,
        state: Option<Arc<crate::integrate::SimSnapshot>>,
    ) -> Result<()> {
        // The committed anchor and post-input restart are pinned outside the
        // evictable mesh. At minimum capacity they may occupy the entire ring.
        let mesh_slots = self.capacity - 1 - usize::from(self.restart.is_some());
        if mesh_slots == 0 {
            self.mesh_evictions += 1;
            return Ok(());
        }
        self.history.push_back(Mark {
            at: self.through,
            state: match state {
                Some(s) => s,
                None => self.sim.snapshot()?,
            },
            dense: Some(Arc::new(dense)),
        });
        self.trim_history(mesh_slots);
        Ok(())
    }

    fn trim_history(&mut self, mesh_slots: usize) {
        while self.history.len() > mesh_slots {
            // Drop the checkpoint with the closest neighbours. Keep the most
            // recent step so a short rollback usually needs no replay.
            let index = (0..self.history.len().saturating_sub(1))
                .min_by_key(|&i| {
                    let prev = if i == 0 {
                        self.anchor.at
                    } else {
                        self.history[i - 1].at
                    };
                    self.history[i + 1].at.0 - prev.0
                })
                .unwrap_or(0);
            self.history.remove(index);
            self.mesh_evictions += 1;
        }
    }

    fn queue_events(
        &self,
        events: Vec<Publication>,
        start: PhysTime,
        end: PhysTime,
        mut queue: Vec<Queued>,
    ) -> Result<Vec<Queued>> {
        debug_assert!(queue.is_empty());
        queue.reserve(events.len());
        for event in events {
            // Adjacent receivers often cross together. Reuse only within
            // this interval and never mix mesh and receiver rounding.
            let receiver = event.norton_sample.is_none();
            let at = match queue.last() {
                Some(q)
                    if q.event.time.to_bits() == event.time.to_bits()
                        && q.event.norton_sample.is_none() == receiver =>
                {
                    q.at
                }
                _ => self.project_time(event.time, receiver)?.clamp(start, end),
            };
            if self.stop.is_some_and(|stop| at > stop)
                || self
                    .delivered
                    .get(&(event.part, event.slot))
                    .is_some_and(|last| at <= last.at)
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
        let before = (!bindings.is_empty()).then(|| sim.x.clone());
        let (step, crossings) = sim.step_reporting(limit, CrossingReport::Boundary)?;
        let mut events: Vec<_> = crossings.into_iter().map(Publication::from).collect();
        if let Some(before) = before {
            let limit = events.len().saturating_add(norton::MAX_DENSE_PUBLICATIONS);
            for binding in bindings.values() {
                binding.observe(sim, &step, &before, |_| Ok(true), &mut events, limit)?;
                binding.endpoint(sim, &step.last, false, &mut events, limit)?;
            }
        }
        Ok((step, events))
    }
    fn step(&mut self) -> Result<()> {
        self.try_step(None)
    }

    fn try_step(&mut self, preview_bound: Option<PhysTime>) -> Result<()> {
        let scratch = std::mem::take(&mut self.projected);
        let mut state = None;
        let freezing;
        let trial = if let Some(step) = self.ahead.pop_front() {
            debug_assert_eq!(step.from, self.through);
            freezing = step.facts.started && step.facts.freeze;
            state = Some(step.state);
            self.queue_events(step.events, step.from, step.at, scratch)
                .map(|events| (step.dense, events, step.at))
        } else {
            // The newest retained mesh mark already holds the recovery state.
            let limit = self.natural_step_limit(self.through);
            freezing = self.sim.time > 0. && self.sim.will_freeze_noise();
            Self::observed_step(&self.bindings, &mut self.sim, limit)
                .map_err(|cause| match preview_bound {
                    Some(before)
                        if matches!(cause, AmsError::ProtocolViolation(_))
                            && !crate::circuit::is_fatal_osdi_error(&cause) =>
                    {
                        AmsError::LookaheadFailed {
                            before: before.min(self.through),
                            cause: Box::new(cause),
                        }
                    }
                    _ => cause,
                })
                .and_then(|(dense, events)| {
                    let at = self.mesh_end(self.through, &dense)?;
                    let events = self.queue_events(events, self.through, at, scratch)?;
                    Ok((dense, events, at))
                })
        };
        let (dense, mut events, at) = match trial {
            Ok(step) => step,
            Err(err) => {
                let (mark, _) = self.bracket(self.through)?;
                self.sim.restore(&mark.state)?;
                self.clear_ahead();
                return Err(err);
            }
        };
        // Restore may retain already observed publications at this corner,
        // including ones established by the open interval we just regenerated.
        if self.queue.back().is_some_and(|q| q.recorded > self.through) {
            events.retain(|q| q.at > self.through);
        }
        // Publish the projected state of a successful outgoing cell without
        // replacing the incoming checkpoint needed for a drive at this edge.
        if freezing {
            let left = self.floor(self.through);
            if left.at == self.through && left.state.ends_noise_cell() {
                left.state
                    .noise_right_limit
                    .get_or_init(|| dense.first.clone());
            }
        }
        self.queue.extend(events.drain(..));
        self.projected = events;
        self.through = at;
        self.save(dense, state)?;
        Ok(())
    }
    fn needs_outgoing_step(&self, at: PhysTime, searching: bool) -> bool {
        // An initial open/drain serves the initialized circuit before host drives.
        // Search may also need to complete a queued batch at an epoch source corner.
        self.through == at && self.stop.is_none_or(|stop| at < stop) && {
            let facts = self.facts();
            facts.freeze || ((searching || facts.started) && facts.outgoing)
        }
    }

    fn advance_boundary(&mut self, at: PhysTime) -> Result<()> {
        self.advance(at)?;
        if self.needs_outgoing_step(at, false) {
            // The outgoing dynamics may require the host drive arriving at this corner.
            match self.try_step(Some(at)) {
                Ok(()) | Err(AmsError::LookaheadFailed { .. }) => {}
                Err(err) => return Err(err),
            }
        }
        Ok(())
    }

    fn advance(&mut self, target: PhysTime) -> Result<()> {
        let limit = target.min(self.stop.unwrap_or(target));
        while self.through < limit {
            self.step()?;
        }
        Ok(())
    }

    fn input_end(
        &self,
        sim: &Simulator,
        from: PhysTime,
        t: PhysTime,
        right: Option<&Mark>,
    ) -> Result<f64> {
        // A host corner need not coincide with its rounded solver clock.
        // Repeated sub-ulp increments from such marks would accumulate drift.
        let end = if t != from && self.physical(sim.time)? != from {
            self.seconds(t).max(sim.time)
        } else {
            sim.time + t.diff_sec(from, self.tick_sec)
        };
        // The natural step may have merged two PULSE corners straddling
        // the host edge. Clipping it by subtraction and addition can land
        // just before the first corner, leaving a step back to the same
        // host stamp. Replay through the merged endpoint in that case.
        let Some(next) = right.map(|m| m.state.time) else {
            return Ok(end);
        };
        // A whole-tick input can round to either side of a smooth clock
        // edge. Keep its exact host stamp and reuse the natural analog
        // endpoint, avoiding a charge difference over a rounding gap.
        if sim.config.adaptive && !sim.config.noise_clock_enabled() && t.0.is_multiple_of(ONE_TICK)
        {
            let slack = (crate::circuit::SOURCE_SNAP_REL * end).min(0.25 * self.tick_sec);
            for edge in [sim.time, next] {
                if (edge - end).abs() <= slack
                    && self.within_clock_rounding(t, edge)
                    && sim.circuit.isolated_clock_corner(edge)
                {
                    return Ok(edge);
                }
            }
        }
        let slack = (crate::circuit::SOURCE_SNAP_REL * next).min(0.25 * (end - sim.time));
        if next <= end || next - end > slack {
            return Ok(end);
        }
        let Some(first) = sim.circuit.next_break(sim.time) else {
            return Ok(end);
        };
        if first < next && self.physical(first)? == t {
            let merged = sim
                .circuit
                .coincident_pulse_end(first, next, sim.config.adaptive);
            if merged == next
                && self.within_clock_rounding(t, next)
                && !sim.circuit.line_jump_arrives(next)
            {
                return Ok(next);
            }
        }
        Ok(end)
    }

    // A long run of equal steps can land just short of an exchange.
    // Differencing charge over that tail loses half the significand or
    // more. Give Trap/Gear the preceding interval to split against the
    // actual deadline, without revising a seal, input or delivery.
    fn input_origin(&self, t: PhysTime, left: &Mark) -> Result<Option<Mark>> {
        let config = &self.sim.config;
        if left.at <= self.committed
            || left.at == t
            || !config.adaptive
            || !matches!(
                config.method,
                crate::Method::SpiceTrap | crate::Method::Gear2
            )
            || config.white_noise_seed.is_some()
        {
            return Ok(None);
        }
        let Some(step) = &left.dense else {
            return Ok(None);
        };
        let tail = t.diff_sec(left.at, self.tick_sec);
        if tail > f64::EPSILON.sqrt() * (step.end - step.start)
            || self.sim.circuit.is_corner(step.end)
        {
            return Ok(None);
        }
        let (prev, _) = self.bracket(PhysTime(left.at.0 - 1))?;
        Ok((prev.at >= self.committed
            && self.input_log.last().is_none_or(|r| r.at <= prev.at)
            && self.delivered.values().all(|d| d.recorded <= prev.at))
        .then_some(prev))
    }

    fn input_checkpoint(
        &self,
        t: PhysTime,
        keeps_history: bool,
        incoming: &mut Option<Arc<crate::DenseStep>>,
    ) -> Result<(Simulator, Mark, Vec<Queued>)> {
        let (original, right) = self.bracket(t)?;
        let earlier = if keeps_history {
            self.input_origin(t, &original)?
        } else {
            None
        };
        let left = earlier.as_ref().unwrap_or(&original);
        let mut sim = self.sim.replay(&left.state)?;
        let end = self.input_end(&sim, left.at, t, right.as_ref())?;
        // Publications already consumed by the digital side fix the guard
        // history through their emission. Replay that canonical dense prefix,
        // including arming and dwell deadlines, before switching to the
        // electrical solution with the new physical breakpoint.
        let mut norton_events = Vec::new();
        if right.is_none()
            && (self.queue.iter().any(|q| q.at == t && q.recorded > t)
                || self
                    .delivered
                    .values()
                    .any(|last| last.at == t && last.recorded > t))
        {
            // A crossing at a PWL corner can be established by the open
            // interval on its right. Its incoming mesh mark predates that
            // observation even though both have the same physical timestamp.
            let dense = if let Some(dense) = self.cached_successor(left).and_then(|m| m.dense) {
                dense
            } else {
                let (dense, _) = sim.step(self.natural_step_limit(left.at))?;
                self.replayed_steps.fetch_add(1, Ordering::Relaxed);
                sim.restore(&left.state)?;
                Arc::new(dense)
            };
            for binding in self.bindings.values() {
                binding.observe(
                    &mut sim,
                    &dense,
                    &left.state.x,
                    |time| Ok(self.physical(time)? <= t),
                    &mut norton_events,
                    norton::MAX_DENSE_PUBLICATIONS,
                )?;
            }
            // Only boundary observations survive this rollback. Internal guards
            // see the host jump and then the new outgoing interval.
            for guard in sim.guards.iter_mut().filter(|g| g.is_boundary_guard()) {
                let edges = guard.observe_range(&dense, dense.start, dense.start, false)?;
                norton_events.extend(edges.into_iter().map(Publication::from));
            }
        }
        let protected_time = |key| {
            self.delivered
                .get(&key)
                .filter(|last| last.recorded > left.at && last.at >= left.at && last.at <= t)
                .map(|last| last.time)
        };
        let mut protected = Vec::new();
        let mut protected_slopes = Vec::new();
        if let Some(right) = right {
            let dense = right.dense.unwrap();
            for binding in self.bindings.values() {
                let id = binding.port.0;
                let previous = sim.norton[id].slope_above;
                // Use the original polynomial and physical-time rounding, including a
                // crossing already consumed at precisely this input's timestamp.
                binding.observe(
                    &mut sim,
                    &dense,
                    &original.state.x,
                    |time| Ok(self.physical(time)? <= t),
                    &mut norton_events,
                    norton::MAX_DENSE_PUBLICATIONS,
                )?;
                if sim.norton[id].slope_above.is_some()
                    && previous != sim.norton[id].slope_above
                    && protected_time((binding.part, binding.slot))
                        .is_some_and(|time| time > dense.start)
                {
                    let port = &sim.circuit.norton_ports()[id];
                    if let Some(tolerance) = port.replay_tolerance(&dense, sim.config.rtol) {
                        protected_slopes.push((id, tolerance));
                    }
                }
            }
            for (index, g) in sim
                .guards
                .iter()
                .enumerate()
                .filter(|(_, g)| g.is_boundary_guard())
            {
                if let Some(time) = protected_time((g.part, g.slot)) {
                    let mut guard = g.clone();
                    // The host has already sampled this receiver through t.
                    // On a shortened mesh a root can move just past its old
                    // time, creating an artificial excursion out of X and back.
                    let time = if g.can_enter_x() { time.max(end) } else { time };
                    guard.observe_range(&dense, dense.start, time, true)?;
                    protected.push((index, time, guard.memory()));
                }
            }
        }
        if sim.time >= end {
            for &(index, _, memory) in &protected {
                sim.guards[index].restore(memory);
            }
        }
        while sim.time < end {
            let (dense, mut fresh) = sim.step_reporting(end, CrossingReport::Boundary)?;
            if dense.end == end {
                // Use the last *shortened* step, before applying the host
                // drive. The original polynomial supplied the delivered side.
                for &(id, tolerance) in &protected_slopes {
                    let port = &sim.circuit.norton_ports()[id];
                    sim.norton[id].replayed_slope = port.replay_slope(&dense, tolerance);
                }
            }
            // Filter a simultaneous batch once. Replay only the portion
            // after each consumed edge, in original guard order.
            if !protected.is_empty() {
                norton_events.extend(
                    fresh
                        .drain(..)
                        .filter(|e| protected_time((e.part, e.slot)).is_none())
                        .map(Publication::from),
                );
            }
            for (index, time, memory) in &mut protected {
                let guard = &mut sim.guards[*index];
                guard.restore(*memory);
                if dense.end > *time {
                    // Several guards may drive the same route. As before,
                    // only the last one's replacement events survive.
                    fresh.retain(|e| (e.part, e.slot) != (guard.part, guard.slot));
                    fresh.extend(guard.observe_range(
                        &dense,
                        (*time).max(dense.start),
                        dense.end,
                        !sim.circuit.is_corner(dense.end),
                    )?);
                    if !Arc::ptr_eq(&dense.last, &sim.x) {
                        fresh.extend(guard.jump(dense.end, &sim.x));
                    }
                    *memory = guard.memory();
                }
            }
            norton_events.extend(fresh.into_iter().map(Publication::from));
            if self.dense_stream && sim.time == end {
                *incoming = Some(Arc::new(dense));
            }
        }
        let queue = self.queue_events(norton_events, left.at, t, Vec::new())?;
        Ok((sim, earlier.unwrap_or(original), queue))
    }

    fn invalidate(&mut self, t: PhysTime) -> Result<()> {
        self.advance(t)?;
        // Locate the last retained endpoint on the old mesh before retiring
        // its cached successor. Only the left endpoint can seed the replay.
        let rewind_to = if self.through > t {
            Some(self.bracket(t)?.0)
        } else {
            None
        };
        self.committed_next = None;
        let Some(left) = rewind_to else {
            return Ok(());
        };
        self.discard_after(left.state.stats.accepted);
        self.history.retain(|m| m.at <= left.at);
        self.queue.retain(|q| q.recorded <= left.at);
        self.sim.restore(&left.state)?;
        self.through = left.at;
        let replay = self.advance(t);
        self.truncate_replay_stops(self.through);
        self.replayed_steps.fetch_add(
            self.sim.stats.accepted - left.state.stats.accepted,
            Ordering::Relaxed,
        );
        replay
    }
    fn discard_after(&mut self, accepted: u64) {
        let discarded = self.accepted() - accepted;
        self.clear_ahead();
        if discarded > 0 {
            self.wasted += discarded;
            self.rollbacks += 1;
        }
    }
    fn perpetually_clear(&self) -> bool {
        let sim = &self.sim;
        sim.config.noise_seed().is_none()
            && sim.circuit.traits().can_prove_clear()
            && sim.circuit.next_break(sim.time).is_none()
            && sim
                .guards
                .iter()
                .all(|g| !g.waiting() && !matches!(g.threshold, crate::Threshold::Periodic { .. }))
            && sim.circuit.clear_at_constant_input(
                sim.time,
                &sim.x,
                &sim.guards,
                |x, stationary| {
                    self.bindings.values().all(|b| {
                        let p = &sim.circuit.norton_ports()[b.port.0];
                        let state = sim.norton[b.port.0];
                        let v = p.sense(x);
                        b.in_band(sim, v)
                            && state.band.checked_sub(1).is_none_or(|i| v >= p.levels[i])
                            && p.levels.get(state.band).is_none_or(|&l| v <= l)
                            && p.slope.is_none_or(|s| {
                                stationary
                                    && (s == 0.
                                        || state.slope_above.is_none_or(|above| above == (0. > s)))
                            })
                    })
                },
            )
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
    /// Accepted DAE steps re-executed to recover mesh or corner observations.
    pub replayed_steps: u64,
    /// Group restores that discarded at least one accepted step.
    pub rollback_count: u64,
    /// Sum of consumed A→D publications and successfully settled D→A changes.
    pub boundary_events: u64,
    pub a2d_events: u64,
    pub d2a_changes: u64,
}

/// Live trajectory and rollback accounting for one electrical group.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupMetrics {
    /// Accepted steps on the current trajectory, including speculative steps.
    pub accepted_steps: u64,
    /// Complete accepted steps at or before the seal.
    pub committed_steps: u64,
    /// Accepted steps discarded on input settlement or invalidation.
    pub wasted_steps: u64,
    /// Steps re-executed to recover mesh or corner observations.
    pub replayed_steps: u64,
    /// Restores that discarded at least one accepted step.
    pub rollback_count: u64,
}

/// Result of a non-publishing search over a half-open physical-time interval.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PrefixSearch {
    /// No selected producer has a publication in the interval.
    Clear,
    /// The first queued publication time among the selected producers.
    Earliest(PhysTime),
    /// The interval strictly before this frontier is clear. Poll again to continue.
    Pending(PhysTime),
}

struct Prepared {
    group: usize,
    sim: Simulator,
    left: Mark,
    incoming: Option<Arc<crate::DenseStep>>,
    replay: Vec<Queued>,
    events: Vec<Publication>,
    // Every leg of an electrical pad is replayed in this slot-ordered batch.
    norton_edits: Vec<NortonEdit>,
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
    lanes: Option<lanes::IslandLanes>,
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
    post_crossing_prefetch: bool,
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
        let mut producers: Vec<_> = sim.boundary_guards().map(|g| g.part).collect();
        producers.sort_unstable();
        producers.dedup();
        let depth = if sim.circuit.stateful() {
            1
        } else {
            usize::MAX
        };
        Ok(Self {
            lanes: None,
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
            post_crossing_prefetch: true,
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
    /// By default a bounded preview may use spare steps after locating a crossing.
    /// Set to false to yield as soon as the earliest crossing is established.
    pub fn set_post_crossing_prefetch(&mut self, enabled: bool) {
        self.post_crossing_prefetch = enabled;
    }

    /// Inspect the mesh counters for a registered group.
    pub fn group_metrics(&self, group: usize) -> Option<GroupMetrics> {
        self.groups.get(group).map(|g| GroupMetrics {
            accepted_steps: g.accepted(),
            committed_steps: g.anchor.state.stats.accepted,
            wasted_steps: g.wasted,
            replayed_steps: g.replayed_steps.load(Ordering::Relaxed),
            rollback_count: g.rollbacks,
        })
    }

    pub fn metrics(&self) -> BridgeMetrics {
        BridgeMetrics {
            committed_steps: self
                .groups
                .iter()
                .map(|g| g.anchor.state.stats.accepted)
                .sum(),
            wasted_steps: self.groups.iter().map(|g| g.wasted).sum(),
            replayed_steps: self
                .groups
                .iter()
                .map(|g| g.replayed_steps.load(Ordering::Relaxed))
                .sum(),
            rollback_count: self.groups.iter().map(|g| g.rollbacks).sum(),
            a2d_events: self.a2d,
            d2a_changes: self.d2a,
            boundary_events: self.a2d + self.d2a,
        }
    }
    pub(crate) fn sealed_observations(&self) -> (&[f64], &[crate::CurrentProbe]) {
        let mark = &self.groups[0].anchor;
        (mark.observed_x(), &mark.state.probes)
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
        self.prefetch(at)?;
        for g in &mut self.groups {
            g.drain_boundary(at)?;
        }
        self.phi = at;
        self.take(at, |_, part| producers.contains(&part), true)
    }
    /// Search from the current host time up to (excluding) `upper` without
    /// delivering events, issuing sequences, or advancing the seal. Each call takes
    /// at most `max_steps` new mesh steps across the producers and their upstream groups,
    /// also respecting the configured poll depth. Zero inspects cached work only.
    /// A subsequent poll can reuse every queued crossing and accepted step.
    pub fn search_prefix_slice(
        &mut self,
        upper: PhysTime,
        producers: &[u32],
        max_steps: usize,
    ) -> Result<PrefixSearch> {
        if upper < self.phi {
            return Err(error("nonmonotone prefix search"));
        }
        if upper == self.phi {
            return Ok(PrefixSearch::Clear);
        }
        self.search_time(self.phi, upper, producers, true, max_steps)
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
            match self.search_prefix_slice(
                PhysTime(at.0.saturating_add(1)),
                producers,
                self.depth,
            )? {
                PrefixSearch::Clear => return Ok(None),
                PrefixSearch::Earliest(at) => return Ok(Some(at)),
                PrefixSearch::Pending(_) => {}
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
        if sim.boundary_guards().any(|guard| {
            self.groups
                .iter()
                .any(|g| g.bindings.contains_key(&guard.slot))
        }) {
            return Err(error("logic guard slot already bound to Norton port"));
        }
        let producers: Vec<_> = sim.boundary_guards().map(|g| g.part).collect();
        let mut group = Timeline::new(sim, root.tick_sec, root.capacity, root.origin)?;
        group.stop = root.stop;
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
    /// Append the exact solution at the seal in island and unknown order.
    /// Interior seals use the committed polynomial, never a speculative endpoint.
    pub fn append_sealed_bits(&self, out: &mut Vec<u64>) {
        for g in &self.groups {
            if let Some(dense) = &g.committed_dense {
                let u = g.fraction(g.committed, &g.anchor, dense);
                out.extend(
                    (0..dense.first.len()).map(|i| dense.node_at(crate::Node(i), u).to_bits()),
                );
            } else {
                out.extend(g.anchor.observed_x().iter().map(|x| x.to_bits()));
            }
        }
    }

    pub fn simulator(&self) -> &Simulator {
        &self.groups[0].sim
    }
    pub fn group(&self, i: usize) -> Option<&Simulator> {
        self.groups.get(i).map(|g| &g.sim)
    }

    /// Recompute the initial operating point of an open-loop logic group
    /// before its first settlement. Return only slots where a released bias
    /// may still determine stored charge or flux. Each incoming slot may
    /// control several physical legs, including the inactive return leg.
    pub fn initialize_logic_dc(
        &mut self,
        changes: &[BoundaryChange],
        open_loop: bool,
    ) -> Result<Vec<u32>> {
        self.check_setup_edit()?;
        if self.phi != PhysTime(0) || self.generation != 0 {
            return Err(error("logic DC initialization after start"));
        }
        let mut warnings = Vec::new();
        for group in &mut self.groups {
            let sim = &group.sim;
            let c = &sim.circuit;
            let can_bias = open_loop
                && group.through == group.origin
                && group.bindings.is_empty()
                && sim.guards.is_empty()
                && !sim.config.uic
                && !c.traits().osdi
                && !c.stateful();
            let mut bias = Vec::new();
            let mut rebias = false;
            for change in changes {
                let Some(inputs) = group.inputs.get(&change.slot) else {
                    continue;
                };
                let mut mismatch = false;
                let mut active = false;
                let mut instant = true;
                for &(bit, index) in inputs {
                    let drive = InputDrive::from_change(change, bit, index)?;
                    let d = c.driver(index);
                    let rail = match drive.logic {
                        Logic::High if drive.s1 != 0 => d.vdd,
                        Logic::Low if drive.s0 != 0 => d.vss,
                        _ => continue,
                    };
                    if !c.released_storage_pad(d.pad) {
                        continue;
                    }
                    active = true;
                    let [rtol, _, vntol] = c.newton_tolerances();
                    let (v, target) = (sim.voltage(d.pad), sim.voltage(rail));
                    mismatch |= (v - target).abs() > vntol + rtol * v.abs().max(target.abs());
                    instant &= d.trise.unwrap_or(d.transition) == 0.
                        && d.tfall.unwrap_or(d.transition) == 0.;
                }
                if active && can_bias && instant {
                    // Include matching drives in the same solve. Another
                    // driver on the pad can move it off its released level.
                    rebias |= mismatch;
                    for &(bit, index) in inputs {
                        bias.push(InputDrive::from_change(change, bit, index)?);
                    }
                } else if mismatch {
                    warnings.push(change.slot);
                }
            }
            if rebias {
                // A fresh start initializes charge, flux, switch state and
                // controller history together. Never patch a voltage sample.
                let mut circuit = c.clone();
                for drive in bias {
                    circuit
                        .driver_mut(drive.index)
                        .drive(0., drive.logic, drive.s0, drive.s1);
                }
                let start = Simulator::new(circuit, sim.config.clone(), Vec::new(), true)?;
                group.anchor.state = start.snapshot()?;
                group.sim = start;
            }
        }
        Ok(warnings)
    }

    /// Incoming measurement sample just before the first seal. An input
    /// projection at zero can also release IC clamps and cross source jumps.
    /// Start driven components at their settled values, but keep the initial
    /// bias of electrically independent components for the incoming limit.
    pub fn initial_measurement_state(
        &self,
        group: usize,
        probes: &[crate::Node],
    ) -> Result<Option<Vec<f64>>> {
        let g = self
            .groups
            .get(group)
            .ok_or_else(|| error("unknown measurement group"))?;
        let Some(right) = g.restart.as_ref().filter(|m| m.at == PhysTime(0)) else {
            return Ok(None);
        };
        let c = &g.sim.circuit;
        if g.sim.config.uic || (!c.initial_source_jump() && c.dc_clamps().is_empty()) {
            return Ok(None);
        }
        let mut driven = vec![false; right.state.x.len()];
        for input in &g.input_log {
            for drive in &input.drives {
                let d = c.driver(drive.index);
                for node in [d.pad, d.vdd, d.vss] {
                    if node != crate::GROUND {
                        driven[node.0] = true;
                    }
                }
            }
            for edit in &input.norton_edits {
                let port = &c.norton_ports()[edit.binding.port.0];
                driven[port.node.0] = true;
                if port.return_node != crate::GROUND {
                    driven[port.return_node.0] = true;
                }
            }
        }
        let mut incoming = right.state.x.to_vec();
        for rows in c.connected_components(probes)?.components {
            if !rows.iter().any(|n| driven[n.0]) {
                for node in rows {
                    incoming[node.0] = g.anchor.state.x[node.0];
                }
            }
        }
        Ok(Some(incoming))
    }

    /// Deliver FINAL_STEP to every island after sealing the declared stop.
    pub fn finish_transient(&mut self) -> Result<()> {
        if self
            .groups
            .iter()
            .any(|g| g.sim.circuit.native_final_step() && g.through != g.committed)
        {
            return Err(error("OSDI final_step requires a sealed endpoint"));
        }
        for group in &mut self.groups {
            group.flush_ahead()?;
            group.sim.finish_transient()?;
        }
        Ok(())
    }

    pub fn pinned_time(&self) -> PhysTime {
        self.groups[0].committed
    }

    /// Count accepted checkpoints dropped for lack of rollback ring space
    /// across all groups since construction or checkpoint restore.
    pub fn mesh_evictions(&self) -> u64 {
        self.groups.iter().map(|g| g.mesh_evictions).sum()
    }

    /// Enable dense observation before lookahead or input settlement. The bounded
    /// rollback ring caches accepted steps. Seals replay any evicted segments.
    pub fn enable_dense_stream(&mut self, group: usize) -> Result<()> {
        let g = self
            .groups
            .get_mut(group)
            .ok_or_else(|| error("unknown mesh group"))?;
        g.check_dense_stream()?;
        g.dense_stream = true;
        Ok(())
    }

    /// Visit the part of an interpolated seal replaced by a later input.
    /// Between settle and seal, a recorder can resample the affected group
    /// on the shortened mesh. Other groups and completed steps are unchanged.
    pub fn visit_replaced_prefix(
        &self,
        mut visit: impl FnMut(usize, CommittedSegment<'_>),
    ) -> Result<()> {
        for (i, g) in self.groups.iter().enumerate() {
            let Some(next) = &g.committed_next else {
                continue;
            };
            let Some(input) = g.input_log.first().filter(|r| r.at < next.at) else {
                continue;
            };
            g.check_dense_stream()?;
            let from = g.anchor.at;
            let bracket = g.bracket(input.at)?;
            g.visit_dense(from, g.committed, &bracket, |span| {
                span.visit(g, from, g.committed, |s| visit(i, s));
                Ok(())
            })?;
        }
        Ok(())
    }

    /// Seal all groups and visit the observed group's nonempty committed
    /// segments in increasing time. Enable the stream before speculating
    /// beyond the ring. A direct first seal enables it automatically.
    /// Repeated seals at the same time emit nothing. Use voltage_at for a
    /// primary-group point observation after a zero-time settlement.
    pub fn seal_with_dense(
        &mut self,
        phi: PhysTime,
        group: usize,
        mut visit: impl FnMut(CommittedSegment<'_>),
    ) -> Result<()> {
        self.check_seal_time(phi)?;
        self.enable_dense_stream(group)?;
        let brackets = self.seal_brackets(phi)?;
        let g = &self.groups[group];
        g.visit_dense(g.committed, phi, &brackets[group], |span| {
            span.visit(g, g.committed, phi, &mut visit);
            Ok(())
        })?;
        self.pin_groups(phi, brackets);
        Ok(())
    }

    /// Seal every group at `phi` and visit its nonempty segments in ascending
    /// `(segment.end, group_id)` order. Each polynomial uses its own group's
    /// natural mesh. A seal inside a step clips the observation to `phi`.
    ///
    /// A direct first seal enables every stream. For speculative hosts, call
    /// `enable_dense_stream` on each group before lookahead or input settlement.
    /// On error no callback runs and every group's previous seal remains valid.
    /// Staging is limited to 64 MiB. Retry a smaller interval if it exceeds
    /// the budget. Speculative advances and replay work can be reused.
    pub fn seal_with_dense_groups(
        &mut self,
        phi: PhysTime,
        visit: impl FnMut(usize, CommittedSegment<'_>),
    ) -> Result<()> {
        self.seal_dense_groups_budgeted(phi, 64 * 1024 * 1024, visit)
    }

    fn seal_dense_groups_budgeted(
        &mut self,
        phi: PhysTime,
        mut remaining: usize,
        mut visit: impl FnMut(usize, CommittedSegment<'_>),
    ) -> Result<()> {
        self.check_seal_time(phi)?;
        for g in &self.groups {
            g.check_dense_stream()?;
        }
        let brackets = self.seal_brackets(phi);
        // These advances started from replayable streams. If staging fails
        // after ring eviction, a smaller retry can still replay to this frontier.
        for g in &mut self.groups {
            g.dense_retry_through = Some(g.through);
        }
        let brackets = brackets?;
        let mut spans = Vec::new();
        for (i, g) in self.groups.iter().enumerate() {
            g.visit_dense(g.committed, phi, &brackets[i], |span| {
                let exhausted =
                    || error("dense seal exceeds staging byte budget. Retry a smaller interval");
                remaining = remaining
                    .checked_sub(span.retained_bytes().ok_or_else(exhausted)?)
                    .ok_or_else(exhausted)?;
                spans.try_reserve(1).map_err(|_| exhausted())?;
                spans.push((i, span));
                Ok(())
            })?;
        }
        for g in &mut self.groups {
            g.dense_stream = true;
            g.dense_retry_through = None;
        }
        spans.sort_unstable_by_key(|(i, span)| (span.mesh_end.min(phi), *i));
        for (i, span) in spans {
            let g = &self.groups[i];
            span.visit(g, g.committed, phi, |s| visit(i, s));
        }
        self.pin_groups(phi, brackets);
        Ok(())
    }

    fn seal_brackets(&mut self, phi: PhysTime) -> Result<Vec<(Mark, Option<Mark>)>> {
        self.advance_to_seal(phi)?;
        self.groups.iter().map(|g| g.seal_bracket(phi)).collect()
    }

    fn pin_groups(&mut self, phi: PhysTime, brackets: Vec<(Mark, Option<Mark>)>) {
        for (g, (left, right)) in self.groups.iter_mut().zip(brackets) {
            g.pin(phi, left, right);
        }
        self.phi = phi;
    }

    /// Seal all groups and stream the selected group's committed mesh ticks in
    /// increasing 64.64 time. Each row contains voltages in `nodes` order.
    /// Pass an empty slice to enumerate timestamps alone.
    ///
    /// Emits accepted endpoints since the preceding seal, settled input right
    /// limits, and the final value at `phi` (dense if inside a step). Coincident
    /// times yield one right-limit row within a call. Seal at the epoch to emit
    /// the initial bias. The callback shares one reusable row.
    pub fn seal_with_mesh(
        &mut self,
        phi: PhysTime,
        group: usize,
        nodes: &[crate::Node],
        visit: impl FnMut(PhysTime, &[f64]),
    ) -> Result<()> {
        let observed = self
            .groups
            .get(group)
            .ok_or_else(|| error("unknown mesh group"))?;
        if nodes
            .iter()
            .any(|&n| n != crate::GROUND && n.0 >= observed.sim.x.len())
        {
            return Err(error("unknown mesh node"));
        }
        self.advance_to_seal(phi)?;
        for (i, g) in self.groups.iter_mut().enumerate() {
            if i != group {
                g.commit(phi)?;
            }
        }
        self.groups[group].commit_with_mesh(phi, nodes, visit)?;
        self.phi = phi;
        Ok(())
    }

    fn check_seal_time(&self, phi: PhysTime) -> Result<()> {
        if phi < self.phi {
            return Err(error("nonmonotone seal"));
        }
        if self
            .groups
            .iter()
            .any(|g| g.stop.is_some_and(|stop| phi > stop))
        {
            return Err(error("seal exceeds configured stop"));
        }
        Ok(())
    }

    fn advance_to_seal(&mut self, phi: PhysTime) -> Result<()> {
        self.check_seal_time(phi)?;
        self.prefetch(phi)?;
        for g in &mut self.groups {
            g.advance(phi)?;
            if phi > g.origin
                && g.through == phi
                && g.facts().freeze
                && g.stop.is_none_or(|stop| phi < stop)
            {
                g.advance_boundary(phi)?;
            }
            if phi > g.through {
                return Err(error("time outside committed checkpoint window"));
            }
        }
        Ok(())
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
        self.group_voltage_at(0, t, node)
    }

    /// Sample a group-local node at the seal or in its speculative window.
    pub fn group_voltage_at(&self, group: usize, t: PhysTime, node: crate::Node) -> Result<f64> {
        let g = self
            .groups
            .get(group)
            .ok_or_else(|| error("unknown voltage group"))?;
        if node != crate::GROUND && node.0 >= g.sim.x.len() {
            return Err(error("unknown voltage node"));
        }
        if t == g.committed {
            return Ok(g.committed_voltage(node));
        }
        let (left, right) = g.bracket(t)?;
        Ok(if let Some(dense) = right.and_then(|m| m.dense) {
            dense.node_at(node, g.fraction(t, &left, &dense))
        } else {
            crate::voltage(g.endpoint_x(&left)?, node)
        })
    }
    pub fn history_len(&self) -> usize {
        self.groups[0].history_len()
    }
    /// Current rollback ring occupancy for a registered group.
    pub fn group_history_len(&self, group: usize) -> Option<usize> {
        self.groups.get(group).map(Timeline::history_len)
    }

    /// Largest current rollback ring occupancy across all groups.
    pub fn max_history_len(&self) -> usize {
        self.groups.iter().map(Timeline::history_len).max().unwrap()
    }

    /// In group ID order, return each speculative mesh horizon and the number
    /// of accepted steps beyond that group's sealed anchor. A step straddling
    /// the seal counts until its endpoint is committed. Queued events may lie
    /// before a mesh horizon; use prefix search to certify an event-free interval.
    pub fn lookahead_frontier(&self) -> impl ExactSizeIterator<Item = (PhysTime, u64)> + '_ {
        self.groups
            .iter()
            .map(|g| (g.through, g.accepted() - g.anchor.state.stats.accepted))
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
        self.bind_norton_port_with_mode(
            part,
            slot,
            port,
            driver,
            NortonPublicationMode::Bidirectional,
        )
    }

    /// Select how this port publishes before advancing the partition.
    pub fn bind_norton_port_with_mode(
        &mut self,
        part: usize,
        slot: u32,
        port: NortonPortId,
        driver: AmsDriverHandle,
        mode: NortonPublicationMode,
    ) -> Result<()> {
        self.check_setup_edit()?;
        if self.groups.iter().any(|g| {
            g.inputs.contains_key(&slot) || g.sim.boundary_guards().any(|guard| guard.slot == slot)
        }) {
            return Err(error("Norton slot already bound to logic"));
        }
        if self.groups.iter().any(|g| g.bindings.contains_key(&slot)) {
            return Err(error("duplicate Norton port or slot binding"));
        }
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
        if group.bindings.values().any(|b| b.port == port) {
            return Err(error("duplicate Norton port or slot binding"));
        }
        let terminal = config.terminal_voltage(&group.sim.x);
        let v = config.sense(&group.sim.x);
        let band = config.levels.partition_point(|&level| level < v);
        let binding = Binding {
            part,
            slot,
            port,
            driver,
            mode,
        };
        if mode == NortonPublicationMode::Bidirectional {
            let event = binding.publish(&mut group.sim, 0., v, terminal)?;
            group.queue.push_back(Queued {
                at: group.origin,
                recorded: group.origin,
                event,
            });
        } else {
            group.sim.norton[port.0].v_pub = AmsValue::canonical_f64(v);
        }
        group.sim.norton[port.0].band = band;
        group.sim.norton[port.0].slope_above = None;
        group.sim.norton[port.0].replayed_slope = None;
        group.bindings.insert(slot, binding);
        group.anchor.state = group.sim.snapshot()?;
        self.add_producer(part);
        Ok(())
    }
    /// Observed voltage (pad minus reference) and signed terminal current of the
    /// last delivery for this slot.
    /// Returns `None` until the first publication is consumed. Previewing has no effect.
    pub fn norton_port_readback(&self, part: u32, slot: u32) -> Result<Option<(f64, f64)>> {
        let group = self
            .groups
            .get(part as usize)
            .ok_or_else(|| error("unknown Norton partition"))?;
        if !group.bindings.contains_key(&slot) {
            return Err(error("unknown Norton slot"));
        }
        Ok(group
            .delivered
            .get(&(part, slot))
            .and_then(|d| d.norton_sample))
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
        let drive = left.state.norton_drives[port.0];
        let port = &group.sim.circuit.norton_ports()[port.0];
        let current = |u| drive.current(step, port, u);
        let h = step.end - step.start;
        let u = group.fraction(group.committed, left, step);
        let charge = match step.method {
            crate::Method::Trapezoidal | crate::Method::SpiceTrap | crate::Method::Gear2 => {
                // The ledger uses the chord between endpoint currents. Its
                // mean over [0, u] is the value of that chord at u / 2.
                h * u * ((1. - 0.5 * u) * current(0.) + 0.5 * u * current(1.))
            }
            crate::Method::BackwardEuler => h * u * current(1.),
            crate::Method::TrBdf2 => {
                let m = step.middle;
                let (i0, im) = (current(0.), current(m));
                if u <= m {
                    let w = 0.5 * u / m;
                    h * u * ((1. - w) * i0 + w * im)
                } else {
                    // The trapezoidal stage mean is centered at m/2. Integrate
                    // its chord to the endpoint current over [m, u]. At u=1
                    // the cumulative weights are exactly the TR-BDF2 rule.
                    let mean = 0.5 * i0 + 0.5 * im;
                    let w = u / (2. - m);
                    h * m * mean + h * (u - m) * ((1. - w) * mean + w * current(1.))
                }
            }
        };
        Ok(initial + charge)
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
        if self.groups.iter().any(|g| g.bindings.contains_key(&slot)) {
            return Err(error("slot already bound to Norton port"));
        }
        let g = self
            .groups
            .get_mut(group)
            .ok_or_else(|| error("unknown group"))?;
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
            if g.stop != Some(t) {
                g.flush_ahead()?;
            }
            g.set_stop(t);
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
    /// Sorted, unique producer IDs from every group's boundary guards, Norton bindings
    /// and explicit producer registrations.
    pub fn producers(&self) -> &[u32] {
        &self.producers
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
        select: impl Fn(PhysTime, u32) -> bool,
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
                if select(q.at, q.event.part) {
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
        // A level, slope or deadband can identify the same sample, even
        // from opposite sides of a mesh boundary. Keep the last recording
        // so replay knows when the outgoing side established the crossing.
        selected.dedup_by(|next, prev| {
            if next.0 != prev.0 {
                return false;
            }
            let group = &self.groups[next.0];
            let a = &group.queue[prev.1];
            let b = &group.queue[next.1];
            if a.at == b.at
                && a.event.time == b.event.time
                && a.event.slot == b.event.slot
                && a.event.norton_sample.is_some()
                && a.event.norton_sample == b.event.norton_sample
                && group
                    .bindings
                    .get(&a.event.slot)
                    .is_some_and(|b| group.sim.circuit.norton_ports()[b.port.0].has_triggers())
            {
                *prev = *next;
                true
            } else {
                false
            }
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
                    // Previews own a copy. Wait for every sequence check to
                    // succeed before moving any consumed logic planes.
                    value: if consume {
                        AmsValue::Real(0.)
                    } else {
                        e.value.clone()
                    },
                    s0: 6,
                    s1: 6,
                },
            })
        }
        if consume {
            self.a2d += out.len() as u64;
            for (&(i, j), event) in selected.iter().zip(&mut out) {
                let group = &mut self.groups[i];
                let q = &mut group.queue[j];
                std::mem::swap(&mut q.event.value, &mut event.drive.value);
                let seq = self.seq.get_mut(&q.event.part).unwrap();
                seq.published = seq.preview;
                group.delivered.insert(
                    (q.event.part, q.event.slot),
                    Delivery {
                        at: q.at,
                        recorded: q.recorded,
                        time: q.event.time,
                        norton_sample: q.event.norton_sample,
                    },
                );
            }
            for g in &mut self.groups {
                while g
                    .queue
                    .front()
                    .is_some_and(|q| q.at <= through && select(q.at, q.event.part))
                {
                    g.queue.pop_front();
                }
                if g.queue.front().is_some_and(|q| q.at <= through) {
                    g.queue
                        .retain(|q| q.at > through || !select(q.at, q.event.part));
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
        max_steps: usize,
    ) -> Result<PrefixSearch> {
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
        if scope.len() == 1 {
            scope[0] = !producers.is_empty();
        } else {
            for (active, group) in scope.iter_mut().zip(&self.groups) {
                *active = group
                    .sim
                    .boundary_guards()
                    .any(|guard| producers.contains(&guard.part))
                    || group.bindings.values().any(|b| producers.contains(&b.part));
            }
            // An unknown producer can only widen the scope to all groups.
            if !scope.iter().all(|&active| active)
                && producers.iter().any(|p| {
                    !self.groups.iter().any(|g| {
                        g.sim.boundary_guards().any(|guard| guard.part == *p)
                            || g.bindings.values().any(|b| b.part == *p)
                    })
                })
            {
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
            for (active, g) in scope.iter_mut().zip(&mut self.groups) {
                g.flush_ahead()?;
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
        budget = budget.min(max_steps);
        loop {
            let goal = earliest.unwrap_or(upper);
            let next = self
                .groups
                .iter()
                .enumerate()
                .filter(|(i, g)| {
                    scope[*i]
                        && (g.through < goal.min(g.stop.unwrap_or(goal))
                            || earliest.is_some_and(|at| g.needs_outgoing_step(at, true)))
                })
                .min_by_key(|(_, g)| g.through)
                .map(|(i, _)| i);
            let Some(i) = next else { break };
            if budget == 0 {
                return Ok(PrefixSearch::Pending(self.groups[i].through.max(lower)));
            }
            budget -= 1;
            if earliest.is_none() && upper != PhysTime(u128::MAX) && self.groups[i].ahead.is_empty()
            {
                if let Some(lanes) = &self.lanes {
                    lanes.prefetch(&mut self.groups, upper, Some(scope))?;
                }
            }
            let group = &mut self.groups[i];
            let old = group.queue.len();
            // The selected group has the least active, unfinished horizon.
            // A queued crossing also bounds the prefix we may return to SV.
            group.try_step(peek.then_some(goal))?;
            if upper == PhysTime(u128::MAX) && group.perpetually_clear() {
                scope[i] = false;
            }
            if let Some(q) = group.queue.range(old..).find(|q| eligible(q)) {
                earliest = Some(earliest.map_or(q.at, |at| at.min(q.at)))
            }
        }
        if let Some(at) = earliest {
            if peek && self.post_crossing_prefetch && self.depth != usize::MAX {
                // A previously queued edge can satisfy many consecutive polls. Bound the
                // outstanding mesh against the sealed anchor, even on repeated peeks.
                for (g, active) in self.groups.iter_mut().zip(scope.iter()) {
                    while *active
                        && budget > 0
                        && g.queue.len() < self.depth
                        && g.through < upper.min(g.stop.unwrap_or(upper))
                        && g.accepted() - g.anchor.state.stats.accepted < self.depth as u64
                    {
                        match g.try_step(Some(at)) {
                            Ok(()) => {}
                            // The crossing at `at` was already established.
                            Err(AmsError::LookaheadFailed { .. }) => break,
                            Err(err) => return Err(err),
                        }
                        budget -= 1;
                    }
                }
            }
            return Ok(PrefixSearch::Earliest(at));
        }
        Ok(PrefixSearch::Clear)
    }
    fn search(
        &mut self,
        lower: PhysTime,
        upper: PhysTime,
        producers: &[u32],
        peek: bool,
    ) -> Result<Certification> {
        match self.search_time(lower, upper, producers, peek, self.depth)? {
            PrefixSearch::Pending(_) => return Ok(Certification::Pending),
            PrefixSearch::Earliest(at) => {
                if !peek {
                    self.phi = at;
                }
                // Negotiation always previews the complete producer list.
                let all = peek || producers == self.producers;
                return Ok(Certification::Earliest(self.take(
                    at,
                    |time, part| time == at && (all || producers.contains(&part)),
                    !peek,
                )?));
            }
            PrefixSearch::Clear => {}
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
        self.prefetch(at)?;
        for g in &mut self.groups {
            g.advance_boundary(at)?;
            if g.queue.front().is_some_and(|q| q.at < lower) {
                return Err(error("open skipped an undelivered analog event"));
            }
        }
        self.phi = at;
        self.take(at, |time, _| time >= lower, true)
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
            return self.take(phi, |time, _| time == phi, true);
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
                    let (g, j) = crate::circuit::canonical_norton_drive(g, j)?;
                    if group
                        .norton_edits
                        .insert(
                            change.slot,
                            NortonEdit {
                                fixed_cap: group.sim.circuit.norton_ports()[binding.port.0]
                                    .fixed_cap,
                                binding,
                                g,
                                j,
                            },
                        )
                        .is_some()
                    {
                        return Err(error("duplicate Norton port slot in settle batch"));
                    }
                }
                if let Some(bindings) = group.inputs.get(&change.slot) {
                    bound = true;
                    for &(bit, index) in bindings {
                        let drive = InputDrive::from_change(change, bit, index)?;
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
            let mut incoming = None;
            // A real drive change cuts the integration history at the edge.
            // Keep its incoming mesh intact. Only a snapshot or other no-op
            // reuses the short tail in the next Trap/Gear difference.
            let keeps_history = drives.is_empty()
                && group.norton_edits.values().all(|edit| {
                    group.sim.circuit.norton_drives[edit.binding.port.0].target == (edit.g, edit.j)
                });
            let (mut sim, left, replay) =
                group.input_checkpoint(phi, keeps_history, &mut incoming)?;
            let seed = sim.jump_seed()?;
            let norton_edits: Vec<_> = group.norton_edits.values().copied().collect();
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
            }
            let before = sim.guards.clone();
            let rates: Vec<_> = group
                .bindings
                .values()
                .filter(|b| sim.norton[b.port.0].replayed_slope.is_some())
                .filter_map(|b| Some((*b, b.rc_slope(&sim)?)))
                .collect();
            let mut crossings = apply_inputs(&mut sim, &seed, &drives, &norton_edits)?;
            // A root can round just before phi, or move past it during
            // replay on a shortened mesh. Preserve the delivered side through
            // the original dense interval unless the pad or a rail jumps.
            for (index, guard) in before.iter().enumerate() {
                if guard.can_enter_x()
                    && (guard.replaying_delivery()
                        || group
                            .delivered
                            .get(&(guard.part, guard.slot))
                            .is_some_and(|d| {
                                (d.at <= phi && phi <= d.recorded)
                                    || (d.at >= left.at && d.recorded > phi)
                            }))
                    && guard.same_sample(&seed.x_minus, &sim.x)
                {
                    sim.guards[index].restore_delivery(guard.memory());
                    crossings.retain(|e| {
                        (e.part, e.slot, e.driver) != (guard.part, guard.slot, guard.driver)
                    });
                }
            }
            let mut events: Vec<_> = crossings.into_iter().map(Publication::from).collect();
            for binding in group.bindings.values() {
                binding.endpoint(
                    &mut sim,
                    &seed.x_minus,
                    binding.mode == NortonPublicationMode::Bidirectional
                        && group.norton_edits.contains_key(&binding.slot),
                    &mut events,
                    usize::MAX,
                )?;
            }
            // A real feedback step can be smaller than the interpolation
            // error. Check both one-sided RC rates at exactly the drive time.
            for (binding, (incoming_rate, incoming_scale)) in rates {
                if binding.rc_slope(&sim).is_some_and(|(rate, scale)| {
                    (rate - incoming_rate).abs() > 64. * f64::EPSILON * scale.max(incoming_scale)
                }) {
                    sim.norton[binding.port.0].replayed_slope = None;
                }
            }
            self.prepared.push(Prepared {
                group: i,
                norton_edits,
                sim,
                left,
                incoming,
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
        // If OPEN already drained through phi, only the shortened input
        // step can introduce earlier observations. Collect those corrections
        // before any instantaneous jump on the same route.
        let opened = self.phi == phi
            && self.groups.iter().all(|group| {
                group.through >= phi && group.queue.front().is_none_or(|q| q.at >= phi)
            });
        self.generation(g)?;
        self.phi = phi;
        for Prepared {
            group: i,
            norton_edits,
            sim,
            left,
            incoming,
            replay,
            events,
            drives,
        } in self.prepared.drain(..)
        {
            let group = &mut self.groups[i];
            group.discard_after(left.state.stats.accepted);
            group.queue.retain(|q| q.recorded <= left.at);
            group.queue.extend(replay);
            // This restart now owns the observations recovered at the corner.
            // A later delta cycle at phi must not replay the discarded step.
            for last in group.delivered.values_mut() {
                if last.at == phi && last.recorded > phi {
                    last.recorded = phi;
                }
            }
            let restart = Mark {
                at: phi,
                state: sim.snapshot()?,
                dense: incoming.or_else(|| (left.at == phi).then(|| left.dense.clone()).flatten()),
            };
            if group.dense_stream {
                group.history.retain(|m| m.at <= left.at && m.at < phi);
                group.trim_history(group.capacity - 2);
            } else {
                group.history.clear();
            }
            group.input_log.push(InputRecord {
                from: left.at,
                end: sim.time,
                at: phi,
                drives,
                norton_edits,
                norton: sim.norton.clone(),
                guards: sim.guards.iter().map(|g| g.memory()).collect(),
            });
            group.truncate_replay_stops(left.at);
            group.through = phi;
            group.restart = Some(restart);
            group.sim = sim;
            group.queue.extend(events.into_iter().map(|event| Queued {
                at: phi,
                recorded: phi,
                event,
            }));
        }
        self.d2a += changes.len() as u64;
        let out = self.take(phi, |time, _| opened || time == phi, true)?;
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
            group.invalidate(self.phi)?;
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
        if self.producers != producers {
            for &p in producers {
                self.add_producer(p);
            }
        }
        self.search(phi, upper, producers, false)
    }
    fn seal(&mut self, _k: SvTick, phi: PhysTime) -> Result<()> {
        self.advance_to_seal(phi)?;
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
mod invalidation_tests {
    use super::*;
    use crate::{parse_netlist, Config, Node};

    #[test]
    fn quiet_noise_cells_land_on_exact_half_ticks() -> Result<()> {
        let run = |osdi_workers| -> Result<_> {
            let circuit = parse_netlist("V1 in 0 1\nR1 in out 1\nC1 out 0 1p")?;
            let config = Config {
                adaptive: false,
                initial_step: 1e-11,
                max_step: 1e-11,
                white_noise_seed: Some(37),
                noise_scale: 0.,
                noise_fmax: Some(400e9),
                osdi_workers,
                ..Default::default()
            };
            let sim = Simulator::new(circuit, config, vec![], true)?;
            let mut bridge = AnalogSolverBridge::new(sim, 100e-15, 4)?;
            let stop = PhysTime::at(SvTick(100));
            bridge.stop_at(stop)?;
            let mut mesh = vec![];
            bridge.seal_with_dense(stop, 0, |s| mesh.push(s.end))?;
            assert_eq!(mesh.len(), 8);
            assert_eq!(mesh[0].tick_rn()?, SvTick(13));
            for (i, &at) in mesh.iter().enumerate() {
                assert_eq!(at, PhysTime((i + 1) as u128 * 25 * HALF_TICK));
            }
            Ok((mesh, bridge.committed_trajectory_hash()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn quiet_clock_and_fractional_corners_share_one_mesh_mark() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut builder = CircuitBuilder::new();
        let n = builder.node("n");
        let tick = 1e-12;
        let corner = 28e-12 + 0.5e-12;
        assert_ne!(corner, 57. * (0.5 / 1e12));
        builder.voltage(
            n,
            GROUND,
            Source::Pwl(vec![
                (0., 0.),
                ((11.5_f64 * tick).next_down(), 1.),
                (corner, 0.),
            ]),
        );
        let circuit = builder.build()?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                adaptive: false,
                initial_step: tick,
                max_step: tick,
                white_noise_seed: Some(37),
                noise_scale: 0.,
                noise_fmax: Some(1e12),
                osdi_workers,
                ..Default::default()
            };
            let sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            let mut bridge = AnalogSolverBridge::new(sim, tick, 4)?;
            let stop = PhysTime::at(SvTick(32));
            bridge.stop_at(stop)?;
            let mut mesh = vec![];
            bridge.seal_with_dense(stop, 0, |s| mesh.push((s.end, s.step.last[n.0].to_bits())))?;
            assert_eq!(mesh.len(), 64);
            for (i, &(at, _)) in mesh.iter().enumerate() {
                assert_eq!(at, PhysTime((i + 1) as u128 * HALF_TICK));
            }
            Ok((mesh, bridge.committed_trajectory_hash()))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn interior_seal_survives_successor_invalidation() -> Result<()> {
        fn bridge() -> Result<AnalogSolverBridge> {
            let circuit = parse_netlist("V1 in 0 PWL(0 0 4 1)\nR1 in out 1\nC1 out 0 1")?;
            let config = Config {
                adaptive: false,
                initial_step: 0.25,
                max_step: 0.25,
                ..Config::default()
            };
            AnalogSolverBridge::new(Simulator::new(circuit, config, vec![], false)?, 1., 2)
        }
        let tick = SvTick(0);
        let at = |t| PhysTime::from_sec(t, 1.).unwrap();
        let sealed = at(0.125);
        let observe = |b: &AnalogSolverBridge, t| -> Result<_> {
            Ok((
                b.voltage_at(t, Node(1))?.to_bits(),
                b.committed_trajectory_hash(),
            ))
        };
        for rewind in [true, false] {
            let mut cached = bridge()?;
            let mut reference = bridge()?;
            if rewind {
                // Evict the straddling step from the rollback ring.
                cached.certify(at(0.), at(1.), 0, &[0])?;
                assert!(cached.groups[0].through >= at(1.));
            }
            for b in [&mut cached, &mut reference] {
                b.seal(tick, sealed)?;
                assert_eq!(b.groups[0].committed_next.as_ref().unwrap().at, at(0.25));
            }
            // Remove the successor as soon as it is pinned on the reference run.
            reference.groups[0].committed_next = None;
            let before = observe(&reference, sealed)?;
            if !rewind {
                for b in [&mut cached, &mut reference] {
                    b.settle(at(0.25), 0, &[])?;
                }
            }
            // The reference stays on its uninterrupted mesh.
            let replays = cached.metrics().replayed_steps;
            cached.invalidate(1, &[99])?;
            assert!(cached.groups[0].committed_next.is_none());
            assert_eq!(cached.metrics().replayed_steps - replays, u64::from(rewind));
            assert_eq!(observe(&cached, sealed)?, before);
            if rewind {
                let mut restored = bridge()?;
                restored.restore_checkpoint(&cached.checkpoint()?)?;
                assert_eq!(observe(&restored, sealed)?, before);
            }
            for time in [0.1875, 0.25] {
                assert_eq!(observe(&cached, at(time))?, observe(&reference, at(time))?);
            }
            for time in [0.25, 1.125, 2.375] {
                let t = at(time);
                let mesh = |b: &mut AnalogSolverBridge| -> Result<_> {
                    let mut rows = Vec::new();
                    b.seal_with_mesh(t, 0, &[Node(1)], |at, v| rows.push((at, v[0].to_bits())))?;
                    Ok(rows)
                };
                assert_eq!(mesh(&mut cached)?, mesh(&mut reference)?);
                reference.groups[0].committed_next = None;
                assert_eq!(observe(&cached, t)?, observe(&reference, t)?);
            }
        }
        Ok(())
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
