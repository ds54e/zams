//! In-process index of the physical boundaries along one run from a given K0.
use super::*;

/// Concatenated, length-delimited, little-endian L2E settle batches.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PhysKey {
    bytes: Vec<u8>,
    batches: usize,
}

impl PhysKey {
    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes
    }

    /// An empty settle is a synchronization poll and contributes no bytes.
    pub fn push_batch(&mut self, at: PhysTime, changes: &[BoundaryChange]) {
        if changes.is_empty() {
            return;
        }
        self.batches += 1;
        let bytes = &mut self.bytes;
        bytes.extend(at.0.to_le_bytes());
        bytes.extend((changes.len() as u64).to_le_bytes());
        for c in changes {
            bytes.extend(c.slot.to_le_bytes());
            match &c.value {
                AmsValue::Logic { width, val, xz } => {
                    bytes.push(0);
                    bytes.extend(width.to_le_bytes());
                    words(bytes, val);
                    words(bytes, xz);
                }
                AmsValue::Real(v) => {
                    bytes.push(1);
                    bytes.extend(v.to_bits().to_le_bytes());
                }
                AmsValue::Norton { g, j } => {
                    bytes.push(2);
                    for v in [g, j] {
                        bytes.extend(AmsValue::canonical_f64_bits(*v).to_le_bytes());
                    }
                }
            }
            bytes.extend((c.strength.len() as u64).to_le_bytes());
            for &(lo, hi) in &c.strength {
                bytes.extend([lo as u8, hi as u8]);
            }
            words(bytes, &c.forced_bits);
        }
    }
}

fn words(bytes: &mut Vec<u8>, words: &[u64]) {
    bytes.extend((words.len() as u64).to_le_bytes());
    for word in words {
        bytes.extend(word.to_le_bytes());
    }
}

/// Physical payload of a consumed E2L publication, in delivery order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PhysicalPublication {
    pub at: PhysTime,
    pub part: u32,
    pub slot: u32,
    pub driver: AmsDriverHandle,
    pub drive: AmsDrive,
}

impl From<&AmsBoundaryEvent> for PhysicalPublication {
    fn from(event: &AmsBoundaryEvent) -> Self {
        Self {
            at: event.at,
            part: event.part,
            slot: event.slot,
            driver: event.driver,
            drive: event.drive.clone(),
        }
    }
}

pub struct BoundaryPrefix {
    /// Last accepted mesh state at or before this boundary, in group order.
    pub checkpoints: Vec<crate::PortableCheckpoint>,
    /// Deliveries since the preceding batch, including this settle's response.
    pub e2l: Vec<PhysicalPublication>,
    end: usize,
}

/// All prefixes of one ordered input stream. Each input byte and E2L delivery
/// is retained once. K0 is the caller's digest of the full experiment setup.
pub struct BoundaryPrefixStore {
    k0_sha: [u8; 32],
    key: PhysKey,
    entries: Vec<BoundaryPrefix>,
    pending: Vec<PhysicalPublication>,
}

impl BoundaryPrefixStore {
    pub(super) fn new(k0_sha: [u8; 32], checkpoints: Vec<crate::PortableCheckpoint>) -> Self {
        Self {
            k0_sha,
            key: PhysKey::default(),
            entries: vec![BoundaryPrefix {
                checkpoints,
                e2l: Vec::new(),
                end: 0,
            }],
            pending: Vec::new(),
        }
    }

    pub fn key(&self) -> &PhysKey {
        &self.key
    }

    pub fn get(&self, k0_sha: &[u8; 32], key: &PhysKey) -> Option<&BoundaryPrefix> {
        let entry = self.entries.get(key.batches)?;
        (*k0_sha == self.k0_sha && self.key.bytes[..entry.end] == key.bytes).then_some(entry)
    }

    /// Output delivered after the most recently recorded L2E batch.
    pub fn trailing_e2l(&self) -> &[PhysicalPublication] {
        &self.pending
    }

    pub(super) fn delivered(&mut self, events: &[AmsBoundaryEvent]) {
        self.pending
            .extend(events.iter().map(PhysicalPublication::from));
    }

    pub(super) fn append(
        &mut self,
        at: PhysTime,
        changes: &[BoundaryChange],
        checkpoints: Vec<crate::PortableCheckpoint>,
    ) {
        self.key.push_batch(at, changes);
        self.entries.push(BoundaryPrefix {
            end: self.key.bytes.len(),
            checkpoints,
            e2l: std::mem::take(&mut self.pending),
        });
    }
}
