//! Event effects follow the same copy-on-write lifetime as held voltages.
//! Evaluators get a private trial. Only an accepted circuit publishes it.
use super::VamsRng;
use crate::{
    disk_io::{invalid, Decoder, Encoder},
    error, fnv1a, Result, FNV_OFFSET,
};
use std::sync::Arc;

/// VM adapter for instances that draw random numbers or emit `$strobe`.
/// Keep mutable state in the supplied slots and event, including on retries.
pub trait StatefulEventEvaluator: std::fmt::Debug + Send + Sync {
    fn fire(
        &self,
        event: usize,
        time: f64,
        x: &[f64],
        slots: &mut [f64],
        effects: &mut VamsEvent,
    ) -> Result<Vec<f64>>;
}

#[derive(Clone, Debug, PartialEq)]
struct Instance {
    path: Arc<str>,
    base_seed: u64,
    rng: VamsRng,
    emitted: usize,
}

/// Speculative effects for one invocation. Dropping the trial rolls back
/// both the stream (including its spare) and every pending message.
pub struct VamsEvent {
    instance: usize,
    time: f64,
    rng: VamsRng,
    first_sequence: usize,
    pending: Vec<Strobe>,
}

impl VamsEvent {
    pub fn rng(&mut self) -> &mut VamsRng {
        &mut self.rng
    }

    /// Queue the already formatted message. Sequence numbers come from
    /// program order within the instance, before any parallel merge.
    pub fn strobe(&mut self, stmt_idx: usize, message: impl Into<Arc<str>>) {
        self.pending.push(Strobe {
            time: self.time,
            instance: self.instance,
            stmt_idx,
            sequence: self.first_sequence + self.pending.len(),
            message: message.into(),
        });
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Strobe {
    time: f64,
    instance: usize,
    stmt_idx: usize,
    sequence: usize,
    message: Arc<str>,
}

impl Strobe {
    fn cmp(&self, other: &Self, instances: &[Instance]) -> std::cmp::Ordering {
        self.time
            .total_cmp(&other.time)
            .then_with(|| {
                instances[self.instance]
                    .path
                    .cmp(&instances[other.instance].path)
            })
            .then_with(|| self.stmt_idx.cmp(&other.stmt_idx))
            .then_with(|| self.sequence.cmp(&other.sequence))
    }
}

// Keep a sorted log in copy-on-write chunks. A trial normally touches
// just the last chunk, even when a snapshot pins the whole history.
#[derive(Clone, Debug, Default)]
struct StrobeBuffer {
    chunks: Vec<Arc<Vec<Strobe>>>,
}

impl StrobeBuffer {
    const CHUNK: usize = 256;

    fn iter(&self) -> impl Iterator<Item = &Strobe> {
        self.chunks.iter().flat_map(|chunk| chunk.iter())
    }

    fn last(&self) -> Option<&Strobe> {
        self.chunks.last()?.last()
    }

    fn append(&mut self, entry: Strobe) {
        if self.chunks.last().is_none_or(|c| c.len() >= Self::CHUNK) {
            self.chunks.push(Arc::default());
        }
        Arc::make_mut(self.chunks.last_mut().unwrap()).push(entry);
    }

    fn insert(&mut self, entry: Strobe, instances: &[Instance]) {
        let before = |s: &Strobe| s.cmp(&entry, instances).is_lt();
        if self.last().is_none_or(before) {
            self.append(entry);
            return;
        }
        let i = self.chunks.partition_point(|c| before(c.last().unwrap()));
        let chunk = Arc::make_mut(&mut self.chunks[i]);
        chunk.insert(chunk.partition_point(before), entry);
        if chunk.len() == 2 * Self::CHUNK {
            let rest = chunk.split_off(Self::CHUNK);
            self.chunks.insert(i + 1, Arc::new(rest));
        }
    }
}

impl PartialEq for StrobeBuffer {
    fn eq(&self, other: &Self) -> bool {
        self.iter().eq(other.iter())
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub(super) struct VamsRuntime {
    instances: Vec<Instance>,
    strobes: StrobeBuffer,
}

impl VamsRuntime {
    pub(super) fn register(&mut self, path: Arc<str>, base_seed: u64) -> Result<usize> {
        if self.instances.iter().any(|i| i.path == path) {
            return Err(error("duplicate VAMS instance path"));
        }
        let index = self.instances.len();
        self.instances.push(Instance {
            rng: VamsRng::new(base_seed, fnv1a(FNV_OFFSET, path.as_bytes())),
            path,
            base_seed,
            emitted: 0,
        });
        Ok(index)
    }

    pub(super) fn begin(&self, instance: usize, time: f64) -> Result<VamsEvent> {
        if !time.is_finite() || time < 0. {
            return Err(error("VAMS event time must be finite and nonnegative"));
        }
        // total_cmp distinguishes signed zeros. Give the epoch a single
        // representation so simultaneous messages compare by path.
        let time = if time == 0. { 0. } else { time };
        let state = &self.instances[instance];
        Ok(VamsEvent {
            instance,
            time,
            rng: state.rng,
            first_sequence: state.emitted,
            pending: Vec::new(),
        })
    }

    // Merge into the trial circuit, with no external I/O. The integrator
    // publishes this bank only after all projections at the step succeed.
    pub(super) fn commit(&mut self, event: VamsEvent) -> bool {
        let state = &mut self.instances[event.instance];
        let advanced = state.rng != event.rng;
        state.rng = event.rng;
        if event.pending.is_empty() {
            return advanced;
        }
        state.emitted += event.pending.len();
        for entry in event.pending {
            self.strobes.insert(entry, &self.instances);
        }
        true
    }

    pub(super) fn hash_params(&self, h: &mut crate::fingerprint::Digest) {
        h.bytes(b"VAMS runtime 1");
        h.word(self.instances.len() as u64);
        for i in &self.instances {
            h.bytes(i.path.as_bytes());
            h.word(i.base_seed);
        }
    }

    pub(super) fn point_bytes(&self) -> usize {
        const HEADER: usize = 2 * size_of::<usize>();
        HEADER
            + size_of::<Self>()
            + self.instances.capacity() * size_of::<Instance>()
            + self
                .instances
                .iter()
                .map(|i| HEADER + i.path.len())
                .sum::<usize>()
            + self.strobes.chunks.capacity() * size_of::<Arc<Vec<Strobe>>>()
            + self
                .strobes
                .chunks
                .iter()
                .map(|c| HEADER + size_of::<Vec<Strobe>>() + c.capacity() * size_of::<Strobe>())
                .sum::<usize>()
            + self
                .strobes
                .iter()
                .map(|s| HEADER + s.message.len())
                .sum::<usize>()
    }

    pub(super) fn encode(&self, w: &mut Encoder) {
        for i in &self.instances {
            i.rng.encode(w);
        }
        w.word(self.instances.iter().map(|i| i.emitted as u64).sum());
        for s in self.strobes.iter() {
            w.float(s.time);
            w.word(s.instance as u64);
            w.word(s.stmt_idx as u64);
            w.word(s.sequence as u64);
            w.blob(s.message.as_bytes());
        }
    }

    pub(super) fn decode(&mut self, r: &mut Decoder) -> Result<()> {
        for i in &mut self.instances {
            i.rng = VamsRng::decode(r)?;
            i.emitted = 0;
        }
        self.strobes = StrobeBuffer::default();
        let count = r.count(40)?;
        for _ in 0..count {
            let entry = Strobe {
                time: r.nonnegative()?.abs(),
                instance: r.size()?,
                stmt_idx: r.size()?,
                sequence: r.size()?,
                message: std::str::from_utf8(r.blob()?)
                    .map_err(|_| invalid())?
                    .into(),
            };
            self.instances
                .get_mut(entry.instance)
                .ok_or_else(invalid)?
                .emitted += 1;
            if self
                .strobes
                .last()
                .is_some_and(|prev| !prev.cmp(&entry, &self.instances).is_lt())
            {
                return Err(invalid());
            }
            self.strobes.append(entry);
        }
        if self
            .strobes
            .iter()
            .any(|s| s.sequence >= self.instances[s.instance].emitted)
        {
            return Err(invalid());
        }
        Ok(())
    }
}

impl crate::Simulator {
    /// Committed `$strobe` messages in time, instance path and statement
    /// order. Repeated executions of one statement retain program order.
    /// Restoring a checkpoint restores exactly that prefix of the output.
    pub fn vams_strobes(&self) -> impl Iterator<Item = &str> {
        self.circuit
            .transitions
            .first()
            .and_then(|t| t.runtime.as_deref())
            .into_iter()
            .flat_map(|runtime| runtime.strobes.iter())
            .map(|s| s.message.as_ref())
    }
}

#[cfg(test)]
#[path = "runtime_tests.rs"]
mod tests;
