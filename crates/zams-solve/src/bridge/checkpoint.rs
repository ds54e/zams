//! Sealed bridge continuation. Each nested ZAMSCKP describes a genuine
//! accepted endpoint, including the PI controller and boundary device memory.
//! An interior seal names the natural successor to regenerate on restore.
use super::*;
use crate::disk_io::{invalid, Decoder, Encoder};
use std::io::{ErrorKind, Read, Write};

const MAGIC: &[u8; 10] = b"ZAMSBRCKP1";
// Budgeted hosts observe the furthest mesh point after a fixed number of
// polls. Older images end after the group records and have no saved lookahead.
const LOOKAHEAD_MAGIC: &[u8; 8] = b"LOOKAHD1";
const LOOKAHEAD_STOPS: &[u8; 8] = b"LOOKAHD2";
// Optional fixed-size trailer in topology order. The target stamp already lives
// in the group image. Read the ramp origins before replaying any dense successor.
const NORTON_RAMPS: &[u8; 8] = b"NRTRAMP1";
const RAMP_RECORD_BYTES: usize = 3 * size_of::<f64>();
// Restore must not execute an unbounded number of DAE solves from a short image.
const MAX_REPLAY_STEPS: u64 = 65_536;
const MAX_IMAGE_BYTES: usize = 512 * 1024 * 1024;
// Two timestamps, solver time, four routing words, two flags and a logic tag.
const LOGIC_RECORD_BYTES: usize = 2 * 16 + 6 * 8 + 2;
const DELIVERY_BYTES: usize = 2 * 16 + 3 * 8 + 1;

/// A self-contained solver-bridge image for a compatibly configured bridge.
/// Hosts can frame these bytes alongside their own digital scheduler state.
#[derive(Clone, Debug)]
pub struct BridgeCheckpoint {
    bytes: Vec<u8>,
    // V1 hosts can compare the complete frame byte-for-byte. Keep the
    // observer at the sealed anchor for direct, in-memory continuations.
    charge: Vec<crate::SourceChargeLedger>,
}

impl BridgeCheckpoint {
    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes
    }

    pub fn write_to(&self, mut out: impl Write) -> Result<()> {
        out.write_all(&self.bytes)
            .map_err(|e| error(format!("writing bridge checkpoint: {e}")))
    }

    /// Read one EOF-framed image of at most 512 MiB, including its header and checksum.
    pub fn read_from(input: impl Read) -> Result<Self> {
        Self::read_limited(input, MAX_IMAGE_BYTES)
    }

    fn read_limited(mut input: impl Read, limit: usize) -> Result<Self> {
        let read_error = |e| error(format!("reading bridge checkpoint: {e}"));
        let mut header = [0; MAGIC.len()];
        if limit < header.len() + 8 {
            return Err(error("bridge checkpoint exceeds image-size limit"));
        }
        input.read_exact(&mut header).map_err(|e| match e.kind() {
            ErrorKind::UnexpectedEof => error("truncated bridge checkpoint header"),
            _ => read_error(e),
        })?;
        if &header != MAGIC {
            return Err(error("invalid bridge checkpoint header"));
        }
        let mut bytes = Vec::with_capacity(8192.min(limit));
        bytes.extend(header);
        input
            .by_ref()
            .take((limit - header.len()) as u64)
            .read_to_end(&mut bytes)
            .map_err(read_error)?;
        if bytes.len() == limit
            && std::io::copy(&mut input.take(1), &mut std::io::sink()).map_err(read_error)? != 0
        {
            return Err(error("bridge checkpoint exceeds image-size limit"));
        }
        let (body, tail) = bytes.split_last_chunk::<8>().ok_or_else(invalid)?;
        if body.len() < MAGIC.len() || *tail != fnv1a(FNV_OFFSET, body).to_le_bytes() {
            return Err(error("invalid bridge checkpoint checksum"));
        }
        Ok(Self {
            bytes,
            charge: Vec::new(),
        })
    }
}

/// Immutable, shareable cut. Each continuation owns its own compatible solver.
#[derive(Clone, Debug)]
pub struct BranchPort {
    pub image: std::sync::Arc<BridgeCheckpoint>,
    pub at: PhysTime,
    pub rollbacks: u64,
}

impl BranchPort {
    pub fn restore_into(&self, solver: &mut AnalogSolverBridge) -> Result<()> {
        solver.restore_checkpoint(&self.image)
    }
}

impl AnalogSolverBridge {
    pub fn branch_port(&self) -> Result<BranchPort> {
        Ok(BranchPort {
            image: self.capture_checkpoint(true, false)?.into(),
            at: self.pinned_time(),
            rollbacks: self.metrics().rollback_count,
        })
    }

    // Bind host routing independently of the per-group circuit fingerprints.
    fn routing_hash(&self) -> u64 {
        let mut h = crate::fingerprint::Digest::new();
        let root = &self.groups[0];
        h.word(root.tick_sec.to_bits());
        h.bytes(&root.origin.0.to_le_bytes());
        for (g, downstream) in self.groups.iter().zip(&self.downstream) {
            // Older bridges routed VAMS crossings to SV. Their pending records,
            // sequences and event hash can alias a real receiver on the same slot.
            if g.sim.guards.iter().any(|guard| !guard.is_boundary_guard()) {
                h.bytes(b"internal-vams");
            }
            h.word(downstream.len() as u64);
            for &i in downstream {
                h.word(i as u64);
            }
            h.word(g.inputs.len() as u64);
            for (&slot, drivers) in &g.inputs {
                h.word(slot.into());
                h.word(drivers.len() as u64);
                for &(bit, index) in drivers {
                    h.words(&[bit.into(), index as u64]);
                }
            }
            h.word(g.bindings.len() as u64);
            for b in g.bindings.values() {
                h.words(&[
                    b.slot.into(),
                    b.port.0 as u64,
                    b.driver.net.0 as u64,
                    b.driver.ordinal.into(),
                    b.mode as u64,
                ]);
            }
        }
        h.0
    }

    fn checkpoint_ramps(&self) -> impl Iterator<Item = &crate::NortonRamp> {
        self.groups.iter().flat_map(|g| {
            g.sim
                .circuit
                .norton_ports()
                .iter()
                .zip(g.anchor.state.norton_drives.iter())
                .filter_map(|(port, ramp)| (port.transition > 0.).then_some(ramp))
        })
    }

    fn common_stop(&self) -> Result<Option<PhysTime>> {
        let stop = self.groups[0].stop;
        if self.groups.iter().any(|group| group.stop != stop) {
            return Err(error("bridge groups have inconsistent stop times"));
        }
        Ok(stop)
    }

    /// Capture after seal or seal_with_mesh. No DAE step is taken by the writer.
    /// For a finite poll depth the image also records the speculative mesh
    /// horizons. Up to 65,536 steps beyond the sealed intervals can be replayed.
    /// Direct restore retains source charge. For persistence of the observer
    /// through as_bytes or write_to, use [Self::checkpoint_with_source_charge].
    pub fn checkpoint(&self) -> Result<BridgeCheckpoint> {
        self.capture_checkpoint(self.depth != usize::MAX, false)
    }

    /// Include each sealed group's charge history in the checksummed bytes.
    pub fn checkpoint_with_source_charge(&self) -> Result<BridgeCheckpoint> {
        self.capture_checkpoint(self.depth != usize::MAX, true)
    }

    // Branches must retain speculative work even under unbounded polling:
    // a later stimulus charges discarded steps against that horizon.
    fn capture_checkpoint(
        &self,
        preserve_lookahead: bool,
        encode_charge: bool,
    ) -> Result<BridgeCheckpoint> {
        if self
            .groups
            .iter()
            .any(|g| g.committed != self.phi || g.restart.is_some() || !g.input_log.is_empty())
        {
            return Err(error("bridge checkpoint requires a sealed boundary"));
        }
        let header = 128usize
            .saturating_add(8usize.saturating_mul(self.producers.len()))
            .saturating_add(16usize.saturating_mul(self.seq.len()));
        if header > MAX_IMAGE_BYTES {
            return Err(error("bridge checkpoint exceeds image-size limit"));
        }
        let mut w = Encoder(Vec::with_capacity(header));
        w.0.extend_from_slice(MAGIC);
        w.word(self.routing_hash());
        w.time(self.phi);
        for v in [self.generation, self.event_hash, self.a2d, self.d2a] {
            w.word(v);
        }
        w.word(self.producers.len() as u64);
        for &p in &self.producers {
            w.word(p.into());
        }
        w.word(self.seq.len() as u64);
        for (&p, s) in &self.seq {
            w.word(p.into());
            w.word(s.published);
        }
        let stop = self.common_stop()?;
        if stop.is_some_and(|s| s < self.phi) {
            return Err(error("sealed bridge time exceeds stop"));
        }
        w.flag(stop.is_some());
        if let Some(t) = stop {
            w.time(t);
        }
        w.word(self.groups.len() as u64);
        let mut tails = Vec::new();
        let mut charge = Vec::new();
        for (i, g) in self.groups.iter().enumerate() {
            let tail = g.encode_checkpoint(&mut w, (!encode_charge).then_some(&mut charge))?;
            if preserve_lookahead && !tail.is_empty() {
                tails.resize(i, &[][..]);
                tails.push(tail);
            }
            if w.0.len() > MAX_IMAGE_BYTES - 8 {
                return Err(error("bridge checkpoint exceeds image-size limit"));
            }
        }
        if preserve_lookahead {
            let with_stops = !tails.is_empty();
            w.0.extend(if with_stops {
                LOOKAHEAD_STOPS
            } else {
                LOOKAHEAD_MAGIC
            });
            let mut remaining = MAX_REPLAY_STEPS;
            for (i, g) in self.groups.iter().enumerate() {
                let steps = g
                    .accepted()
                    .checked_sub(g.anchor.state.stats.accepted)
                    .and_then(|n| n.checked_sub(u64::from(g.committed_dense.is_some())))
                    .ok_or_else(invalid)?;
                remaining = remaining
                    .checked_sub(steps)
                    .ok_or_else(|| error("bridge checkpoint lookahead exceeds replay limit"))?;
                w.word(steps);
                w.time(g.through);
                if with_stops {
                    let tail = tails.get(i).copied().unwrap_or_default();
                    w.word(tail.len() as u64);
                    for &(end, limit) in tail {
                        w.time(end);
                        w.time(limit);
                    }
                }
            }
            if w.0.len() > MAX_IMAGE_BYTES - 8 {
                return Err(error("bridge checkpoint exceeds image-size limit"));
            }
        }
        let mut ramps = self.checkpoint_ramps().peekable();
        if ramps.peek().is_some() {
            w.0.extend(NORTON_RAMPS);
            for r in ramps {
                w.float(r.start);
                w.float(r.from.0);
                w.float(r.from.1);
            }
            if w.0.len() > MAX_IMAGE_BYTES - 8 {
                return Err(error("bridge checkpoint exceeds image-size limit"));
            }
        }
        w.word(fnv1a(FNV_OFFSET, &w.0));
        Ok(BridgeCheckpoint { bytes: w.0, charge })
    }

    /// Restore all groups atomically. The caller supplies the same circuit,
    /// bindings, dependencies, stop and epoch. Register any additional host producer
    /// IDs before restore. Ring size and poll depth are local.
    pub fn restore_checkpoint(&mut self, checkpoint: &BridgeCheckpoint) -> Result<()> {
        self.check_setup_edit()?;
        let bytes = checkpoint.as_bytes();
        let mut r = Decoder(&bytes[MAGIC.len()..bytes.len() - 8]);
        if r.word()? != self.routing_hash() {
            return Err(error("bridge checkpoint routing or timebase mismatch"));
        }
        let phi = r.time()?;
        let generation = r.word()?;
        let event_hash = r.word()?;
        let a2d = r.word()?;
        let d2a = r.word()?;
        a2d.checked_add(d2a).ok_or_else(invalid)?;
        // Certification can name a group before it has an output. Additional
        // host-defined producer IDs must be registered on the destination.
        let count = r.count(8)?;
        if count > self.producers.len().saturating_add(self.groups.len()) {
            return Err(invalid());
        }
        let mut producers = Vec::with_capacity(count);
        for _ in 0..count {
            let p = r.id()?;
            if producers.last().is_some_and(|&last| last >= p)
                || (p as usize >= self.groups.len() && self.producers.binary_search(&p).is_err())
            {
                return Err(invalid());
            }
            producers.push(p);
        }
        let sequences = r.count(16)?;
        if sequences > count {
            return Err(invalid());
        }
        // Mark registered routes by producer position, independent of the
        // magnitude of the IDs or the number of guards sharing a producer.
        let mut bound = vec![false; count];
        for group in &self.groups {
            for part in group
                .sim
                .boundary_guards()
                .map(|g| g.part)
                .chain(group.bindings.values().map(|b| b.part))
            {
                let i = producers.binary_search(&part).map_err(|_| invalid())?;
                bound[i] = true;
            }
        }
        let mut seq = BTreeMap::new();
        for _ in 0..sequences {
            let p = r.id()?;
            if !bound[producers.binary_search(&p).map_err(|_| invalid())?] {
                return Err(invalid());
            }
            let published = r.word()?;
            if seq
                .insert(
                    p,
                    Sequence {
                        published,
                        preview: published,
                    },
                )
                .is_some()
            {
                return Err(invalid());
            }
        }
        let stop = r.flag()?.then(|| r.time()).transpose()?;
        if stop != self.common_stop()? {
            return Err(error("bridge checkpoint stop time mismatch"));
        }
        if stop.is_some_and(|s| s < phi) || r.size()? != self.groups.len() {
            return Err(invalid());
        }
        let count = self.checkpoint_ramps().count();
        let mut ramps = Decoder(&[]);
        if count > 0 {
            let len = count.checked_mul(RAMP_RECORD_BYTES).ok_or_else(invalid)?;
            let offset = r.0.len().checked_sub(len).ok_or_else(invalid)?;
            let (body, records) = r.0.split_at(offset);
            r.0 = body.strip_suffix(NORTON_RAMPS).ok_or_else(invalid)?;
            ramps = Decoder(records);
        }
        let mut groups = Vec::with_capacity(self.groups.len());
        let mut legacy_stops = Vec::new();
        for (i, g) in self.groups.iter().enumerate() {
            let (group, tail) =
                g.decode_checkpoint(&mut r, phi, stop, &mut ramps, checkpoint.charge.get(i))?;
            groups.push(group);
            if !tail.is_empty() {
                legacy_stops.push((i, tail));
            }
        }
        if !r.0.is_empty() {
            let with_stops = r.0.starts_with(LOOKAHEAD_STOPS);
            let magic = if with_stops {
                LOOKAHEAD_STOPS
            } else {
                LOOKAHEAD_MAGIC
            };
            r.0 = r.0.strip_prefix(magic).ok_or_else(invalid)?;
            if with_stops && !legacy_stops.is_empty() {
                return Err(invalid());
            }
            for (i, legacy) in legacy_stops {
                groups[i].replay_stops.extend(legacy);
            }
            let mut remaining = MAX_REPLAY_STEPS;
            for (g, old) in groups.iter_mut().zip(&self.groups) {
                let steps = r.word()?;
                let through = r.time()?;
                remaining = remaining.checked_sub(steps).ok_or_else(invalid)?;
                if with_stops {
                    let count = r.count(32)?;
                    // Each speculative stop ends a distinct accepted step.
                    if count as u64 > steps {
                        return Err(invalid());
                    }
                    g.read_replay_stops(&mut r, count, g.through)?;
                }
                if g.replay_stops.last().is_some_and(|r| r.0 > through) {
                    return Err(invalid());
                }
                if steps != 0 {
                    g.bindings.clone_from(&old.bindings);
                }
                g.restore_lookahead(steps, through)?;
            }
            if !r.0.is_empty() {
                return Err(invalid());
            }
        }
        // The public bridge metrics sum these counters across groups.
        let mut totals = [0_u64; 4];
        for g in &groups {
            let counts = [
                g.anchor.state.stats.accepted,
                g.wasted,
                g.replayed_steps.load(Ordering::Relaxed),
                g.rollbacks,
            ];
            for (total, n) in totals.iter_mut().zip(counts) {
                *total = total.checked_add(n).ok_or_else(invalid)?;
            }
        }
        // Transfer static routing only after all fallible work. Only groups
        // that actually replayed steps needed private copies of the bindings.
        for (g, old) in groups.iter_mut().zip(&mut self.groups) {
            g.inputs = std::mem::take(&mut old.inputs);
            g.bindings = std::mem::take(&mut old.bindings);
        }
        self.groups = groups;
        self.phi = phi;
        self.generation = generation;
        self.event_hash = event_hash;
        self.a2d = a2d;
        self.d2a = d2a;
        self.seq = seq;
        self.producers = producers;
        self.prepared.clear();
        self.proofs.clear();
        Ok(())
    }
}

type GuardRoute = ((u32, u32), usize, u32);

impl Timeline {
    fn restore_lookahead(&mut self, steps: u64, through: PhysTime) -> Result<()> {
        self.sim
            .stats
            .accepted
            .checked_add(steps)
            .ok_or_else(invalid)?;
        for _ in 0..steps {
            if self.through >= through || self.stop.is_some_and(|s| self.through >= s) {
                return Err(invalid());
            }
            self.step()?;
        }
        if self.through != through {
            return Err(error("bridge checkpoint replay missed lookahead horizon"));
        }
        let replayed = self.replayed_steps.get_mut();
        *replayed = replayed.saturating_add(steps);
        Ok(())
    }

    fn norton_binding(&self, (part, slot): (u32, u32)) -> Option<&Binding> {
        self.bindings.get(&slot).filter(|b| b.part == part)
    }

    // Avoid a full guard scan per record on wide buses. Keep all drivers
    // for a shared slot, since only queued records identify the driver.
    fn guard_routes(&self, records: usize) -> Vec<GuardRoute> {
        if records <= 16 || self.sim.guards.len() <= 16 {
            return Vec::new();
        }
        let mut routes = Vec::with_capacity(self.sim.guards.len());
        routes.extend(
            self.sim
                .boundary_guards()
                .map(|g| ((g.part, g.slot), g.driver.net.0, g.driver.ordinal)),
        );
        routes.sort_unstable();
        routes
    }

    fn has_guard(
        &self,
        routes: &[GuardRoute],
        key: (u32, u32),
        driver: Option<AmsDriverHandle>,
    ) -> bool {
        if !routes.is_empty() {
            return match driver {
                Some(d) => routes.binary_search(&(key, d.net.0, d.ordinal)).is_ok(),
                None => routes.binary_search_by_key(&key, |r| r.0).is_ok(),
            };
        }
        self.sim
            .boundary_guards()
            .any(|g| (g.part, g.slot) == key && driver.is_none_or(|d| d == g.driver))
    }

    fn valid_event_clock(
        &self,
        at: PhysTime,
        recorded: PhysTime,
        time: f64,
        receiver: bool,
    ) -> Result<bool> {
        if at < self.origin || at > recorded {
            return Ok(false);
        }
        let projected = self.project_time(time, receiver)?;
        // A past step limit may have since been extended and sealed away.
        if projected == at || (self.step_stop().is_some() && self.seconds(at) == time) {
            return Ok(true);
        }
        // queue_events clamps only to the ends of its interval. A projected
        // time later than delivery can only be clamped to the recording end.
        // At a host-specified corner, the exact fixed-point stamp may differ
        // from the DAE clock by rounding left.time + (corner - left.at).
        let seconds = self.seconds(at);
        // A natural left endpoint also loses up to one 64.64 quantum when
        // converted from solver seconds before computing the host interval.
        let rounding = 4. * f64::EPSILON * seconds + self.tick_sec * 2_f64.powi(-64);
        Ok((projected < at || at == recorded) && (seconds - time).abs() <= rounding)
    }

    fn valid_publication(&self, e: &Publication, routes: &[GuardRoute]) -> bool {
        let key = (e.part, e.slot);
        match (&e.value, e.norton_sample) {
            (AmsValue::Logic { .. }, None) => self.has_guard(routes, key, Some(e.driver)),
            (AmsValue::Norton { g, j }, Some((v, i))) => {
                self.norton_binding(key).is_some_and(|b| {
                    e.driver == b.driver
                        && *g == self.sim.circuit.norton_ports()[b.port.0].g_pub
                        && *j == *g * v + i
                })
            }
            _ => false,
        }
    }

    fn read_replay_stops(
        &mut self,
        r: &mut Decoder,
        count: usize,
        mut prev: PhysTime,
    ) -> Result<()> {
        if count != 0 && self.step_stop().is_none() {
            return Err(invalid());
        }
        for _ in 0..count {
            let through = r.time()?;
            let limit = r.time()?;
            if through <= prev || through > limit || self.stop.is_some_and(|s| through > s) {
                return Err(invalid());
            }
            self.replay_stops.push((through, limit));
            prev = through;
        }
        Ok(())
    }

    // Only the disposable disk template sees the pre-split worker count.
    // Both the nested image header and the Schur fingerprint bind this value.
    fn disk_template(&self) -> Result<Simulator> {
        let mut sim = self.sim.disk_replay(&self.anchor.state)?;
        if let Some(total) = self.host_workers {
            sim.config.osdi_workers = total;
            if let crate::linear::Backend::Schur { num_workers, .. } = &mut sim.config.backend {
                *num_workers = total;
            }
        }
        Ok(sim)
    }

    fn encode_checkpoint(
        &self,
        w: &mut Encoder,
        separate_charge: Option<&mut Vec<crate::SourceChargeLedger>>,
    ) -> Result<&[(PhysTime, PhysTime)]> {
        let left = &self.anchor;
        w.time(left.at);
        w.word(self.committed_hash());
        // Both LU promotion and affine probe anchors belong to the sealed
        // mark. Leave the live lookahead caches intact.
        let disk = self.disk_template()?.encode_bridge_group(separate_charge)?;
        let successor = self
            .committed_dense
            .as_ref()
            .map(|d| self.mesh_end(left.at, d))
            .transpose()?;
        let horizon = successor.unwrap_or(left.at);
        // The queue is time ordered. Include only the sealed prefix and
        // reserve its space before copying the nested image into the frame.
        let pending = self.queue.partition_point(|q| q.at <= horizon);
        let additional = disk
            .len()
            .saturating_add(pending.saturating_mul(LOGIC_RECORD_BYTES))
            .saturating_add(self.delivered.len().saturating_mul(DELIVERY_BYTES))
            .saturating_add(8 + 1 + 8 + 8 + 24 + 8);
        if w.0.len().saturating_add(additional) > MAX_IMAGE_BYTES {
            return Err(error("bridge checkpoint exceeds image-size limit"));
        }
        // Leave room for a successor, Norton sample and lookahead trailer.
        w.0.reserve(additional + 128);
        w.blob(&disk);
        drop(disk);
        // A tag distinct from either legacy successor flag introduces the
        // historical limits only in images that actually need them.
        let stop_count = if horizon == left.at {
            0
        } else {
            let before = self.replay_stops.partition_point(|r| r.0 < horizon);
            before + usize::from(before < self.replay_stops.len())
        };
        if successor.is_none() {
            if let Some(x) = left.state.noise_right_limit.get() {
                w.0.push(3);
                w.floats(x);
            }
        }
        if stop_count != 0 {
            w.0.push(2);
            w.word(stop_count as u64);
            for &(through, limit) in &self.replay_stops[..stop_count] {
                w.time(through.min(horizon));
                w.time(limit);
            }
        }
        w.flag(successor.is_some());
        if let Some(t) = successor {
            w.time(t);
        }
        // A crossing at a corner may already be queued by lookahead on the
        // interval to its right. Preserve its recording time for input rollback.
        w.word(pending as u64);
        for q in self.queue.range(..pending) {
            q.encode(w)?;
        }
        w.word(self.delivered.len() as u64);
        for (&(part, slot), d) in &self.delivered {
            w.word(part.into());
            w.word(slot.into());
            w.time(d.at);
            w.time(d.recorded);
            w.float(d.time);
            write_sample(w, d.norton_sample);
        }
        for v in [
            self.wasted,
            self.replayed_steps.load(Ordering::Relaxed),
            self.rollbacks,
        ] {
            w.word(v);
        }
        Ok(&self.replay_stops[self.replay_stops.partition_point(|r| r.0 <= horizon)..])
    }

    fn decode_checkpoint(
        &self,
        r: &mut Decoder,
        phi: PhysTime,
        stop: Option<PhysTime>,
        ramps: &mut Decoder,
        charge: Option<&crate::SourceChargeLedger>,
    ) -> Result<(Self, Vec<(PhysTime, PhysTime)>)> {
        let at = r.time()?;
        if at < self.origin || at > phi {
            return Err(invalid());
        }
        let sealed_hash = r.word()?;
        let disk = r.blob()?;
        let mut sim = self.disk_template()?;
        sim.restore_bridge_group(disk, ramps)?;
        if let Some(prefix) = charge {
            sim.install_source_prefix(prefix.clone());
        }
        sim.config.clone_from(&self.sim.config);
        sim.circuit.set_osdi_workers(sim.config.osdi_workers);
        let anchor = Mark {
            at,
            state: sim.snapshot()?,
            dense: None,
        };
        let mut g = Self::from_mark(
            sim,
            self.tick_sec,
            self.capacity,
            self.origin,
            anchor.clone(),
            VecDeque::new(),
        );
        g.host_workers = self.host_workers;
        g.stop = stop;
        g.dense_stream = self.dense_stream;
        if let Some(rest) = r.0.strip_prefix(&[3]) {
            if at != phi || !anchor.state.ends_noise_cell() {
                return Err(invalid());
            }
            r.0 = rest;
            let x = r.finite_floats(anchor.state.x.len())?;
            anchor.state.noise_right_limit.get_or_init(|| x);
        }
        if let Some(rest) = r.0.strip_prefix(&[2]) {
            r.0 = rest;
            let count = r.count(32)?;
            if count == 0 {
                return Err(invalid());
            }
            g.read_replay_stops(r, count, at)?;
        }
        let successor = r.flag()?.then(|| r.time()).transpose()?;
        if successor.is_some() != (at < phi) || successor.is_some_and(|t| t <= phi) {
            return Err(invalid());
        }
        let horizon = successor.unwrap_or(at);
        // Older group records included the whole speculative history. Only
        // the optional lookahead trailer authorizes replaying that suffix.
        let legacy = if successor.is_none() {
            std::mem::take(&mut g.replay_stops)
        } else {
            let split = g.replay_stops.partition_point(|r| r.0 <= horizon);
            let tail = g.replay_stops[split..].to_vec();
            g.truncate_replay_stops(horizon);
            tail
        };
        let pending = r.count(LOGIC_RECORD_BYTES)?;
        let ports = self.sim.guards.len() + self.bindings.len();
        // Multiple publications per port are legal. Bound speculative
        // allocation by the destination topology, not an untrusted count.
        g.queue.reserve(pending.min(ports));
        let mut routes = self.guard_routes(pending);
        for _ in 0..pending {
            let q = Queued::decode(r)?;
            if !g.valid_event_clock(
                q.at,
                q.recorded,
                q.event.time,
                q.event.norton_sample.is_none(),
            )? || q.at > horizon
                || stop.is_some_and(|s| q.at > s)
                || (q.recorded > horizon && q.at != horizon)
                || g.queue.back().is_some_and(|prev| prev.at > q.at)
                || !self.valid_publication(&q.event, &routes)
            {
                return Err(invalid());
            }
            g.queue.push_back(q);
        }
        let right = if let Some(end) = successor {
            g.sim.stats.accepted.checked_add(1).ok_or_else(invalid)?;
            let limit = g.natural_step_limit(at);
            let (dense, _) = Self::observed_step(&self.bindings, &mut g.sim, limit)?;
            if g.mesh_end(at, &dense)? != end {
                return Err(error(
                    "bridge checkpoint replay missed accepted mesh endpoint",
                ));
            }
            Some(Mark {
                at: end,
                state: g.sim.snapshot()?,
                dense: Some(Arc::new(dense)),
            })
        } else {
            None
        };
        g.through = horizon;
        g.pin(phi, anchor, right);
        if g.committed_hash() != sealed_hash {
            return Err(error("bridge checkpoint sealed trajectory mismatch"));
        }
        let delivered = r.count(DELIVERY_BYTES)?;
        if delivered > ports {
            return Err(invalid());
        }
        if routes.is_empty() {
            routes = self.guard_routes(delivered);
        }
        for _ in 0..delivered {
            let key = (r.id()?, r.id()?);
            let d = Delivery {
                at: r.time()?,
                recorded: r.time()?,
                time: r.nonnegative()?,
                norton_sample: read_sample(r)?,
            };
            let bound = if d.norton_sample.is_some() {
                self.norton_binding(key).is_some()
            } else {
                self.has_guard(&routes, key, None)
            };
            if !bound
                || d.at > phi
                || !g.valid_event_clock(d.at, d.recorded, d.time, d.norton_sample.is_none())?
                || g.delivered.insert(key, d).is_some()
            {
                return Err(invalid());
            }
        }
        g.wasted = r.word()?;
        g.replayed_steps = AtomicU64::new(r.word()?.saturating_add(u64::from(successor.is_some())));
        g.rollbacks = r.word()?;
        // Older exact-edge images saved the incoming state and the publication
        // from the outgoing step, but omitted the voltage that triggered it.
        if successor.is_none()
            && g.anchor.state.ends_noise_cell()
            && g.anchor.state.noise_right_limit.get().is_none()
            && (g.queue.iter().any(|q| q.at == at && q.recorded > at)
                || g.delivered.values().any(|d| d.at == at && d.recorded > at))
        {
            g.sim.stats.accepted.checked_add(1).ok_or_else(invalid)?;
            g.bindings.clone_from(&self.bindings);
            let limit = legacy
                .first()
                .map_or_else(|| g.natural_step_limit(at), |r| g.seconds(r.1));
            let next = g.replay_mark(&g.anchor, limit, None)?;
            g.anchor
                .state
                .noise_right_limit
                .get_or_init(|| next.dense.unwrap().first.clone());
        }
        Ok((g, legacy))
    }
}

fn write_sample(w: &mut Encoder, sample: Option<(f64, f64)>) {
    w.flag(sample.is_some());
    if let Some((v, i)) = sample {
        w.float(v);
        w.float(i);
    }
}
fn read_sample(r: &mut Decoder) -> Result<Option<(f64, f64)>> {
    r.flag()?
        .then(|| Ok((r.finite()?, r.finite()?)))
        .transpose()
}

// Bridge publications come from scalar logic guards and Norton ports.
impl Queued {
    fn encode(&self, w: &mut Encoder) -> Result<()> {
        let e = &self.event;
        w.time(self.at);
        w.time(self.recorded);
        let fields = [
            e.time.to_bits(),
            e.part.into(),
            e.slot.into(),
            e.driver.net.0 as u64,
            e.driver.ordinal.into(),
        ]
        .map(u64::to_le_bytes);
        w.0.extend_from_slice(fields.as_flattened());
        match e.value {
            AmsValue::Norton { g, j } => {
                w.flag(true);
                w.float(g);
                w.float(j);
            }
            _ => {
                w.flag(false);
                w.word(Logic::from_value(&e.value)? as u64);
            }
        }
        write_sample(w, e.norton_sample);
        Ok(())
    }
    fn decode(r: &mut Decoder) -> Result<Self> {
        let at = r.time()?;
        let recorded = r.time()?;
        let time = r.nonnegative()?;
        let part = r.id()?;
        let slot = r.id()?;
        let driver = AmsDriverHandle {
            net: AmsSignalId(r.size()?),
            ordinal: r.id()?,
        };
        let value = if r.flag()? {
            AmsValue::norton(r.finite()?, r.finite()?)
        } else {
            Logic::from_tag(r.word()?)?.value()
        };
        let norton_sample = read_sample(r)?;
        Ok(Self {
            at,
            recorded,
            event: Publication {
                time,
                part,
                slot,
                driver,
                value,
                norton_sample,
            },
        })
    }
}

#[cfg(test)]
mod tests;

#[test]
fn affine_probe_rollback_and_checkpoint_lookahead_are_bit_exact() -> Result<()> {
    use crate::{linear::Backend, Circuit, Config, Method};

    let bank = Circuit::driven_probe_bank()?;
    let run = |osdi_workers| -> Result<_> {
        let start = || {
            let sim = Simulator::new(
                bank.worker_clone()?,
                Config {
                    backend: Backend::Sparse,
                    method: Method::Gear2,
                    chord_depth: 2,
                    adaptive: false,
                    initial_step: 1.,
                    max_step: 1.,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            AnalogSolverBridge::new(sim, 1., 8)
        };
        let bits = |sim: &Simulator| {
            let mut bits = vec![sim.time.to_bits(), sim.trajectory_hash];
            bits.extend(sim.x.iter().map(|v| v.to_bits()));
            for group in sim.circuit.probe_biases() {
                bits.push(group.len() as u64);
                for (id, bias) in group {
                    bits.push(id as u64);
                    bits.extend(bias.iter().map(|v| v.to_bits()));
                }
            }
            bits
        };
        let mut live = start()?;
        live.seal(SvTick(2), PhysTime::at(SvTick(2)))?;
        let g = &mut live.groups[0];
        let mark = g.anchor.state.clone();
        let saved = bits(&g.sim);
        let biases = g.sim.circuit.probe_biases();
        assert!(!biases[1].is_empty());
        let mut warm = Vec::new();
        for _ in 0..4 {
            g.step()?;
            warm.push(bits(&g.sim));
        }
        assert_ne!(g.sim.circuit.probe_biases()[1], biases[1]);
        assert_eq!(bits(&g.sim.replay(&mark)?), saved);
        assert_eq!(bits(&g.sim.disk_replay(&mark)?), saved);
        assert_eq!(&bits(&g.sim), warm.last().unwrap());

        let image = live.checkpoint()?;
        let mut resumed = start()?;
        resumed.restore_checkpoint(&image)?;
        assert!(live.lookahead_frontier().eq(resumed.lookahead_frontier()));
        let restored = &resumed.groups[0];
        assert_eq!(bits(&restored.sim.replay(&restored.anchor.state)?), saved);
        assert_eq!(&bits(&restored.sim), warm.last().unwrap());

        let sim = &mut live.groups[0].sim;
        sim.restore(&mark)?;
        assert_eq!(bits(sim), saved);
        for expected in &warm {
            sim.step(8.)?;
            assert_eq!(&bits(sim), expected);
        }
        Ok(warm)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
