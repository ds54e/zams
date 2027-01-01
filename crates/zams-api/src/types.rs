use crate::{PhysTime, SvTick};
use std::{cmp::Ordering, fmt};

#[derive(Debug, Clone, Eq, PartialEq)]
pub enum AmsError {
    /// A growing or marginal internal loop remains with the probe grounded.
    UnstableProbeRemainder,
    /// Leading right and left multipliers could not be certified.
    FloquetUnresolved(String),
    NoiseUnresolved(String),
    /// A valid transient measurement has no usable threshold crossing.
    CrossingUnresolved(&'static str),
    /// The forward jump needed a local charge group with no transpose yet.
    FloatingChargeGroupAdjoint,
    InvalidTime(&'static str),
    Manifest {
        line: usize,
        message: String,
    },
    /// Event landing exhausted its iteration budget. The suffix carries
    /// any storage diagnostics and step rejection histogram.
    TransientLandingLimit(String),
    /// A behavioral source alternates between two levels at one Newton
    /// stage. Store the time in seconds as binary64 bits for exact replay.
    ComparatorChatter {
        time_bits: u64,
        source: String,
        details: String,
    },
    ProtocolViolation(String),
    /// A speculative analog step failed with the current drives. The host
    /// may yield to the digital peer before `before` and retry after input.
    /// The half-open prefix ends no later than the earliest queued event.
    LookaheadFailed {
        before: PhysTime,
        cause: Box<AmsError>,
    },
}

impl fmt::Display for AmsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnstableProbeRemainder => write!(
                f,
                "PSTB unstable probe remainder with both terminals grounded"
            ),
            Self::NoiseUnresolved(msg) => write!(f, "noise unresolved: {msg}"),
            Self::CrossingUnresolved(msg) => f.write_str(msg),
            Self::FloquetUnresolved(msg) => write!(f, "Floquet stability undecidable: {msg}"),
            Self::FloatingChargeGroupAdjoint => write!(
                f,
                "adjoint through a floating charge-group jump is not supported"
            ),
            Self::InvalidTime(msg) => write!(f, "invalid AMS time: {msg}"),
            Self::Manifest { line, message } => write!(f, "ams.toml line {line}: {message}"),
            Self::LookaheadFailed { before, cause } => write!(
                f,
                "analog lookahead failed after the prefix ending at {before:?}: {cause}"
            ),
            Self::TransientLandingLimit(details) => {
                write!(f, "transient landing iteration limit{details}")
            }
            Self::ComparatorChatter { time_bits, source, details } => write!(
                f, "comparator chatter at {source} at t={:e} s, use hysteresis or a continuous transition{details}",
                f64::from_bits(*time_bits)
            ),
            Self::ProtocolViolation(msg) => write!(f, "{msg}"),
        }
    }
}
impl std::error::Error for AmsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::LookaheadFailed { cause, .. } => Some(cause.as_ref()),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct AmsSignalId(pub usize);

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct AmsDriverHandle {
    pub net: AmsSignalId,
    pub ordinal: u32,
}

/// Little-endian word planes. With xz set, a val bit of 0 means X and 1 means Z.
#[derive(Clone, Debug)]
pub enum AmsValue {
    Logic {
        width: u32,
        val: Vec<u64>,
        xz: Vec<u64>,
    },
    Real(f64),
    Norton {
        g: f64,
        j: f64,
    },
}

impl AmsValue {
    /// Normalize signed zero at a Norton boundary, preserving all other values.
    pub fn canonical_f64(v: f64) -> f64 {
        if v == 0.0 {
            0.0
        } else {
            v
        }
    }

    /// Canonical little-endian bit representation for Norton scalar values,
    /// normalizing `-0.0` to `+0.0` so comparison and hashing agree.
    pub fn canonical_f64_bits(v: f64) -> u64 {
        Self::canonical_f64(v).to_bits()
    }

    pub fn norton(g: f64, j: f64) -> Self {
        Self::Norton {
            g: Self::canonical_f64(g),
            j: Self::canonical_f64(j),
        }
    }
    fn scalar(val: u64, xz: u64) -> Self {
        Self::Logic {
            width: 1,
            val: vec![val],
            xz: vec![xz],
        }
    }
    pub fn scalar_0() -> Self {
        Self::scalar(0, 0)
    }
    pub fn scalar_1() -> Self {
        Self::scalar(1, 0)
    }
    pub fn scalar_x() -> Self {
        Self::scalar(0, 1)
    }
    pub fn scalar_z() -> Self {
        Self::scalar(1, 1)
    }

    pub fn from_u64(width: u32, v: u64) -> Self {
        let words = width.div_ceil(64) as usize;
        let mut val = vec![0; words];
        if let Some(low) = val.first_mut() {
            *low = v & (u64::MAX >> 64u32.saturating_sub(width));
        }
        Self::Logic {
            width,
            val,
            xz: vec![0; words],
        }
    }
}

impl PartialEq for AmsValue {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Real(a), Self::Real(b)) => a.to_bits() == b.to_bits(),
            (Self::Norton { g: ga, j: ja }, Self::Norton { g: gb, j: jb }) => {
                Self::canonical_f64_bits(*ga) == Self::canonical_f64_bits(*gb)
                    && Self::canonical_f64_bits(*ja) == Self::canonical_f64_bits(*jb)
            }
            (
                Self::Logic { width, val, xz },
                Self::Logic {
                    width: w,
                    val: v,
                    xz: x,
                },
            ) => (width, val, xz) == (w, v, x),
            _ => false,
        }
    }
}
impl Eq for AmsValue {}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct AmsDrive {
    pub value: AmsValue,
    pub s0: u8,
    pub s1: u8,
}

#[derive(Clone, Debug)]
pub struct AmsBoundaryEvent {
    pub at: PhysTime,
    pub part: u32,
    pub slot: u32,
    pub seq: u64,
    pub generation: u64,
    pub driver: AmsDriverHandle,
    pub drive: AmsDrive,
}

impl AmsBoundaryEvent {
    /// Event identity and ordering. Producers assign distinct sequence numbers
    /// to separate deliveries with the same time, partition and slot.
    pub fn canonical_key(&self) -> (PhysTime, u32, u32, u64) {
        (self.at, self.part, self.slot, self.seq)
    }
}

impl PartialEq for AmsBoundaryEvent {
    fn eq(&self, other: &Self) -> bool {
        self.canonical_key() == other.canonical_key()
    }
}
impl Eq for AmsBoundaryEvent {}
impl Ord for AmsBoundaryEvent {
    fn cmp(&self, other: &Self) -> Ordering {
        self.canonical_key().cmp(&other.canonical_key())
    }
}
impl PartialOrd for AmsBoundaryEvent {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct BoundaryChange {
    pub slot: u32,
    pub value: AmsValue,
    pub strength: Vec<(i8, i8)>,
    pub forced_bits: Vec<u64>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Proof {
    pub producer: u32,
    pub generation: u64,
    pub through: PhysTime,
    pub published_seq: u64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Certification {
    Pending,
    Earliest(Vec<AmsBoundaryEvent>),
    Clear(Vec<Proof>),
}

pub trait AmsBridge: Send {
    fn open(&mut self, k: SvTick) -> Result<Vec<AmsBoundaryEvent>, AmsError>;
    fn settle(
        &mut self,
        phi: PhysTime,
        generation: u64,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>, AmsError>;
    fn invalidate(&mut self, generation: u64, changed_slots: &[u32]) -> Result<(), AmsError>;
    fn certify(
        &mut self,
        phi: PhysTime,
        upper: PhysTime,
        generation: u64,
        producers: &[u32],
    ) -> Result<Certification, AmsError>;
    fn seal(&mut self, k: SvTick, phi: PhysTime) -> Result<(), AmsError>;
    /// Preview the next analog event without consuming it. A restored trial
    /// can return [AmsError::LookaheadFailed] so the host can shorten its
    /// reservation and accept earlier digital input.
    fn negotiate(
        &mut self,
        digital: Option<SvTick>,
        generation: u64,
    ) -> Result<Certification, AmsError>;
}
