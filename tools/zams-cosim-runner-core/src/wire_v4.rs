//! V4 data framing after layout verification. Each line is `ZAMS_COSIM_RUNNER_V4 <lowercase hex>\n`.
//! The hex contains one binary frame. The line limit is 64 MiB excluding LF.
//! Integers and IEEE-754 words are big-endian.
//!
//! * `S` (sense) and `D` (drive) carry a u64 tick and one port list.
//! * `K` carries a version byte, u64 tick, sense list and drive list.
//!
//! Lists start with a u32 count, in agreed binding order. Each value is
//! `L` + u32 width + aval then bval (each ceil(width/64) u64 words, low word
//! first), `R` + one f64, or `N` + five f64s (Gup, Gdn, G, J, C).
use super::Result;
use crate::wire;
use std::fmt::Write as _;
use std::io::{BufRead, Write};

pub const PROTOCOL_V4: &str = "ZAMS_COSIM_RUNNER_V4";
pub const CHECKPOINT_VERSION: u8 = 3;
const MAX_LINE: usize = 64 * 1024 * 1024;
const MAX_BINARY: usize = (MAX_LINE - PROTOCOL_V4.len() - 1) / 2;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ProtocolCapabilities {
    pub four_state: bool,
    pub real_ports: bool,
    pub norton_net: bool,
    pub checkpoint: bool,
    pub multi_island: bool,
    pub observe: bool,
    pub snapshot: bool,
}

impl ProtocolCapabilities {
    pub const TWO_STATE_ONLY: Self = Self {
        four_state: false,
        real_ports: false,
        norton_net: false,
        checkpoint: false,
        multi_island: false,
        observe: false,
        snapshot: false,
    };
    pub const FULL: Self = Self {
        four_state: true,
        real_ports: true,
        norton_net: true,
        checkpoint: true,
        multi_island: true,
        observe: true,
        snapshot: true,
    };

    /// Enable exactly the requested features. Never downgrade an unsupported request.
    pub fn negotiate(self, required: Self) -> Result<Self> {
        let missing = required.flags() & !self.flags();
        for (flag, name) in [
            (1, "four_state"),
            (2, "real_ports"),
            (4, "norton_net"),
            (32, "observe"),
            (64, "snapshot"),
            (crate::layout::MULTI_ISLAND, "multi_island"),
        ] {
            if missing & flag != 0 {
                return Err(format!("runner does not support {name}").into());
            }
        }
        Ok(required)
    }

    pub fn flags(self) -> u8 {
        self.four_state as u8
            | (self.real_ports as u8) << 1
            | (self.norton_net as u8) << 2
            | (self.observe as u8) << 5
            | (self.snapshot as u8) << 6
            | (self.multi_island as u8) << 4
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LogicBit {
    Zero,
    One,
    X,
    Z,
}

/// Packed IEEE (aval, bval) planes. Word zero contains bits 0..63.
/// Unused bits in the last word of either plane must be zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LogicVector {
    width: u32,
    aval: Vec<u64>,
    bval: Vec<u64>,
}

impl LogicVector {
    /// Celox payload and mask already have this polarity.
    pub fn new(width: u32, aval: Vec<u64>, bval: Vec<u64>) -> Result<Self> {
        let words = width.div_ceil(64) as usize;
        if width == 0 || aval.len() != words || bval.len() != words {
            return Err("invalid V4 logic width or plane length".into());
        }
        let used = width % 64;
        if used != 0 && (aval[words - 1] | bval[words - 1]) >> used != 0 {
            return Err("nonzero V4 logic padding".into());
        }
        Ok(Self { width, aval, bval })
    }

    /// Veryl stores X as masked zero and Z as masked one. Invert only masked bits.
    pub fn from_veryl(width: u32, payload: Vec<u64>, mask: Vec<u64>) -> Result<Self> {
        let mut value = Self::new(width, payload, mask)?;
        for (a, b) in value.aval.iter_mut().zip(&value.bval) {
            *a ^= b;
        }
        Ok(value)
    }

    pub fn width(&self) -> u32 {
        self.width
    }

    pub fn planes(&self) -> (&[u64], &[u64]) {
        (&self.aval, &self.bval)
    }

    pub fn bit(&self, index: u32) -> Option<LogicBit> {
        if index >= self.width {
            return None;
        }
        let word = (index / 64) as usize;
        let mask = 1 << (index % 64);
        Some(
            match (self.aval[word] & mask != 0, self.bval[word] & mask != 0) {
                (false, false) => LogicBit::Zero,
                (true, false) => LogicBit::One,
                (false, true) => LogicBit::Z,
                (true, true) => LogicBit::X,
            },
        )
    }
}

/// Conductance in siemens and injected current in amperes. Wire equality
/// preserves signed zeros, even when both contributions represent an open net.
#[derive(Clone, Copy, Debug)]
pub struct NortonNet {
    pub up: f64,
    pub down: f64,
    pub cap: f64,
    pub g_eq: f64,
    pub i_eq: f64,
}

impl Eq for NortonNet {}

impl PartialEq for NortonNet {
    fn eq(&self, other: &Self) -> bool {
        self.up.to_bits() == other.up.to_bits()
            && self.down.to_bits() == other.down.to_bits()
            && self.cap.to_bits() == other.cap.to_bits()
            && self.g_eq.to_bits() == other.g_eq.to_bits()
            && self.i_eq.to_bits() == other.i_eq.to_bits()
    }
}

impl NortonNet {
    pub const OPEN: Self = Self {
        up: 0.,
        down: 0.,
        cap: 0.,
        g_eq: 0.0,
        i_eq: 0.0,
    };

    pub fn is_open(self) -> bool {
        self.up == 0. && self.down == 0. && self.g_eq == 0.0 && self.i_eq == 0.0
    }
}

/// Values compare bit for bit so replay comparisons detect changes in zero signs.
#[derive(Clone, Debug)]
pub enum PortValue {
    Logic(LogicVector),
    Real(f64),
    Norton(NortonNet),
}

impl Eq for PortValue {}

impl PartialEq for PortValue {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Logic(a), Self::Logic(b)) => a == b,
            (Self::Real(a), Self::Real(b)) => a.to_bits() == b.to_bits(),
            (Self::Norton(a), Self::Norton(b)) => a == b,
            _ => false,
        }
    }
}

/// A simultaneous boundary snapshot. The version is supplied and checked by
/// the codec. Backend-internal simulation state is outside this envelope.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CheckpointV4 {
    pub tick: u64,
    pub sense: Vec<PortValue>,
    pub drive: Vec<PortValue>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Resolution {
    pub status: u8,
    pub kind: u8,
    pub width: u32,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Observation {
    pub fs: u64,
    pub idx: u32,
    pub value: PortValue,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Snapshot {
    pub tick: u64,
    pub kind: u8,
    pub engine_id: [u8; 32],
    pub part: u32,
    pub parts: u32,
    pub bytes: Vec<u8>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FrameV4 {
    Resolve(Vec<Resolution>),
    ObservedDrive {
        tick: u64,
        values: Vec<PortValue>,
        overflow: bool,
        records: Vec<Observation>,
    },
    Save(u64),
    Saved(Snapshot),
    Restore(Snapshot),
    Restored {
        tick: u64,
        status: u8,
    },
    Sense {
        tick: u64,
        values: Vec<PortValue>,
    },
    Drive {
        tick: u64,
        values: Vec<PortValue>,
    },
    Checkpoint(CheckpointV4),
}

impl FrameV4 {
    /// Validate both directions, including values nested in checkpoints.
    pub(crate) fn validate(&self, caps: ProtocolCapabilities) -> Result<()> {
        let (sense, drive): (&[PortValue], &[PortValue]) = match self {
            Self::Resolve(items) if caps.observe => {
                for r in items {
                    if r.status > 4
                        || !matches!(r.kind, b'L' | b'R')
                        || (r.status == 0 && (r.width == 0 || (r.kind == b'R' && r.width != 64)))
                    {
                        return Err("invalid V4 resolution".into());
                    }
                }
                return Ok(());
            }
            Self::ObservedDrive {
                values, records, ..
            } if caps.observe => {
                if records.len() > 65536 || !records.iter().map(|r| (r.fs, r.idx)).is_sorted() {
                    return Err("invalid V4 observation order or count".into());
                }
                for r in records {
                    match r.value {
                        PortValue::Logic(_) => (),
                        PortValue::Real(x) if x.is_finite() => (),
                        _ => return Err("invalid observation".into()),
                    }
                }
                (values, &[])
            }
            Self::Save(_) | Self::Restored { .. } if caps.snapshot => return Ok(()),
            Self::Saved(s) | Self::Restore(s) if caps.snapshot => {
                if !matches!(s.kind, 1 | 2) || s.part >= s.parts || s.bytes.len() > MAX_BINARY - 86
                {
                    return Err("invalid V4 snapshot".into());
                }
                return Ok(());
            }
            Self::Sense { values, .. } | Self::Drive { values, .. } => (values, &[]),

            Self::Save(_)
            | Self::Saved(_)
            | Self::Restore(_)
            | Self::Restored { .. }
            | Self::Resolve(_)
            | Self::ObservedDrive { .. } => return Err("V4 extension not negotiated".into()),
            Self::Checkpoint(state) => {
                if !caps.checkpoint {
                    return Err("checkpoint was not negotiated".into());
                }
                (&state.sense, &state.drive)
            }
        };
        for value in sense.iter().chain(drive) {
            match value {
                PortValue::Logic(bits) => {
                    if !caps.four_state && bits.bval.iter().any(|&word| word != 0) {
                        return Err("X/Z requires four_state".into());
                    }
                }
                PortValue::Real(real) => {
                    if !caps.real_ports {
                        return Err("real_ports was not negotiated".into());
                    }
                    if !real.is_finite() {
                        return Err("expected finite real".into());
                    }
                }
                PortValue::Norton(net) => {
                    if !caps.norton_net {
                        return Err("norton_net was not negotiated".into());
                    }
                    if [net.up, net.down, net.cap]
                        .iter()
                        .any(|x| !x.is_finite() || *x < 0.)
                        || !net.g_eq.is_finite()
                        || net.g_eq < 0.0
                        || !net.i_eq.is_finite()
                    {
                        return Err("expected finite Norton pair with g_eq >= 0".into());
                    }
                }
            }
        }
        Ok(())
    }

    pub fn encode(&self) -> Result<Vec<u8>> {
        self.validate(ProtocolCapabilities::FULL)?;
        let mut bytes = Vec::new();
        match self {
            Self::Resolve(items) => {
                bytes.push(b'P');
                bytes.extend(u32::try_from(items.len())?.to_be_bytes());
                for (idx, r) in items.iter().enumerate() {
                    bytes.extend((idx as u32).to_be_bytes());
                    bytes.extend([r.status, r.kind]);
                    bytes.extend(r.width.to_be_bytes())
                }
            }
            Self::ObservedDrive {
                tick,
                values,
                overflow,
                records,
            } => {
                bytes.push(b'D');
                bytes.extend(tick.to_be_bytes());
                encode_values(values, &mut bytes)?;
                bytes.extend([b'O', u8::from(*overflow)]);
                bytes.extend((records.len() as u32).to_be_bytes());
                for r in records {
                    bytes.extend(r.fs.to_be_bytes());
                    bytes.extend(r.idx.to_be_bytes());
                    encode_value(&r.value, &mut bytes)?;
                }
            }
            Self::Save(tick) => {
                bytes.push(b'W');
                bytes.extend(tick.to_be_bytes());
            }
            Self::Restored { tick, status } => {
                bytes.push(b'x');
                bytes.extend(tick.to_be_bytes());
                bytes.push(*status);
            }
            Self::Saved(s) | Self::Restore(s) => {
                bytes.push(if matches!(self, Self::Saved(_)) {
                    b'w'
                } else {
                    b'X'
                });
                bytes.extend(s.tick.to_be_bytes());
                bytes.push(s.kind);
                bytes.extend(s.engine_id);
                bytes.extend(s.part.to_be_bytes());
                bytes.extend(s.parts.to_be_bytes());
                bytes.extend((s.bytes.len() as u32).to_be_bytes());
                bytes.extend(&s.bytes);
                bytes.extend(crate::portable_sha::sha256_bytes(&s.bytes));
            }
            Self::Sense { tick, values } | Self::Drive { tick, values } => {
                bytes.push(if matches!(self, Self::Sense { .. }) {
                    b'S'
                } else {
                    b'D'
                });
                bytes.extend(tick.to_be_bytes());
                encode_values(values, &mut bytes)?;
            }
            Self::Checkpoint(state) => {
                bytes.extend([b'K', CHECKPOINT_VERSION]);
                bytes.extend(state.tick.to_be_bytes());
                encode_values(&state.sense, &mut bytes)?;
                encode_values(&state.drive, &mut bytes)?;
            }
        }
        if bytes.len() > MAX_BINARY {
            return Err("V4 frame too large".into());
        }
        Ok(bytes)
    }

    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() > MAX_BINARY {
            return Err("V4 frame too large".into());
        }
        let mut input = Decoder(bytes);
        let frame = match input.byte()? {
            b'S' => Self::Sense {
                tick: u64::from_be_bytes(input.take()?),
                values: input.values()?,
            },
            b'P' => {
                let mut items = Vec::new();
                for idx in 0..u32::from_be_bytes(input.take()?) {
                    if u32::from_be_bytes(input.take()?) != idx {
                        return Err("invalid V4 resolve index".into());
                    }
                    items.push(Resolution {
                        status: input.byte()?,
                        kind: input.byte()?,
                        width: u32::from_be_bytes(input.take()?),
                    });
                }
                Self::Resolve(items)
            }
            b'D' => {
                let tick = u64::from_be_bytes(input.take()?);
                let values = input.values()?;
                if input.0.is_empty() {
                    Self::Drive { tick, values }
                } else {
                    if input.byte()? != b'O' {
                        return Err("trailing V4 Drive bytes".into());
                    }
                    let overflow = match input.byte()? {
                        0 => false,
                        1 => true,
                        _ => return Err("invalid observation flags".into()),
                    };
                    let count = u32::from_be_bytes(input.take()?);
                    if count > 65536 {
                        return Err("observation count exceeds frame limit".into());
                    }
                    let mut records = Vec::new();
                    for _ in 0..count {
                        records.push(Observation {
                            fs: u64::from_be_bytes(input.take()?),
                            idx: u32::from_be_bytes(input.take()?),
                            value: input.value()?,
                        });
                    }
                    Self::ObservedDrive {
                        tick,
                        values,
                        overflow,
                        records,
                    }
                }
            }
            b'W' => Self::Save(u64::from_be_bytes(input.take()?)),
            b'x' => Self::Restored {
                tick: u64::from_be_bytes(input.take()?),
                status: input.byte()?,
            },
            tag @ (b'w' | b'X') => {
                let tick = u64::from_be_bytes(input.take()?);
                let kind = input.byte()?;
                let engine_id = input.take()?;
                let part = u32::from_be_bytes(input.take()?);
                let parts = u32::from_be_bytes(input.take()?);
                let len = u32::from_be_bytes(input.take()?) as usize;
                let bytes = input
                    .0
                    .split_off(..len)
                    .ok_or("short V4 snapshot")?
                    .to_vec();
                if crate::portable_sha::sha256_bytes(&bytes) != input.take::<32>()? {
                    return Err("V4 snapshot digest mismatch".into());
                }
                let state = Snapshot {
                    tick,
                    kind,
                    engine_id,
                    part,
                    parts,
                    bytes,
                };
                if tag == b'w' {
                    Self::Saved(state)
                } else {
                    Self::Restore(state)
                }
            }
            b'K' => {
                if input.byte()? != CHECKPOINT_VERSION {
                    return Err("unsupported V4 checkpoint version".into());
                }
                Self::Checkpoint(CheckpointV4 {
                    tick: u64::from_be_bytes(input.take()?),
                    sense: input.values()?,
                    drive: input.values()?,
                })
            }
            _ => return Err("unknown V4 frame tag".into()),
        };
        if !input.0.is_empty() {
            return Err("trailing V4 frame bytes".into());
        }
        frame.validate(ProtocolCapabilities::FULL)?;
        Ok(frame)
    }

    /// Validate the entire frame before writing any bytes to the peer.
    pub fn write_line(&self, out: &mut impl Write) -> Result<()> {
        let bytes = self.encode()?;
        let mut line = String::with_capacity(PROTOCOL_V4.len() + 2 + 2 * bytes.len());
        write!(line, "{PROTOCOL_V4} ")?;
        for byte in bytes {
            write!(line, "{byte:02x}")?;
        }
        line.push('\n');
        out.write_all(line.as_bytes())?;
        out.flush()?;
        Ok(())
    }

    /// EOF is clean only between frames.
    pub fn read_line(input: &mut impl BufRead) -> Result<Option<Self>> {
        let mut buf = Vec::new();
        let Some(line) = wire::line(input, MAX_LINE, &mut buf)? else {
            return Ok(None);
        };
        let hex = line
            .strip_prefix(PROTOCOL_V4)
            .and_then(|s| s.strip_prefix(' '))
            .ok_or("expected ZAMS_COSIM_RUNNER_V4 frame")?;
        Self::decode(&wire::decode_hex(hex)?).map(Some)
    }
}

fn encode_values(values: &[PortValue], bytes: &mut Vec<u8>) -> Result<()> {
    if bytes.len() + 4 > MAX_BINARY {
        return Err("V4 frame too large".into());
    }
    bytes.extend(u32::try_from(values.len())?.to_be_bytes());
    for value in values {
        encode_value(value, bytes)?;
    }
    Ok(())
}
fn encode_value(value: &PortValue, bytes: &mut Vec<u8>) -> Result<()> {
    match value {
        PortValue::Logic(bits) => {
            if bytes.len() + 5 + 16 * bits.aval.len() > MAX_BINARY {
                return Err("V4 frame too large".into());
            }
            bytes.push(b'L');
            bytes.extend(bits.width.to_be_bytes());
            for word in bits.aval.iter().chain(&bits.bval) {
                bytes.extend(word.to_be_bytes());
            }
        }
        PortValue::Real(real) => {
            bytes.push(b'R');
            bytes.extend(real.to_be_bytes());
        }
        PortValue::Norton(net) => {
            bytes.push(b'N');
            bytes.extend(net.up.to_be_bytes());
            bytes.extend(net.down.to_be_bytes());
            bytes.extend(net.g_eq.to_be_bytes());
            bytes.extend(net.i_eq.to_be_bytes());
            bytes.extend(net.cap.to_be_bytes());
        }
    }
    if bytes.len() > MAX_BINARY {
        return Err("V4 frame too large".into());
    }
    Ok(())
}

struct Decoder<'a>(&'a [u8]);

impl Decoder<'_> {
    fn byte(&mut self) -> Result<u8> {
        let [byte] = self.take()?;
        Ok(byte)
    }

    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut buf = [0; N];
        std::io::Read::read_exact(&mut self.0, &mut buf)?;
        Ok(buf)
    }

    fn values(&mut self) -> Result<Vec<PortValue>> {
        let count = u32::from_be_bytes(self.take()?);
        // Never reserve memory based on an unchecked wire count or width.
        let mut values = Vec::new();
        for _ in 0..count {
            values.push(self.value()?);
        }
        Ok(values)
    }
    fn value(&mut self) -> Result<PortValue> {
        Ok(match self.byte()? {
            b'L' => {
                let width = u32::from_be_bytes(self.take()?);
                let words = width.div_ceil(64) as usize;
                if words > self.0.len() / 16 {
                    return Err("truncated V4 logic planes".into());
                }
                let mut plane = || -> Result<Vec<u64>> {
                    (0..words)
                        .map(|_| Ok(u64::from_be_bytes(self.take()?)))
                        .collect()
                };
                PortValue::Logic(LogicVector::new(width, plane()?, plane()?)?)
            }
            b'R' => PortValue::Real(f64::from_be_bytes(self.take()?)),
            b'N' => PortValue::Norton(NortonNet {
                up: f64::from_be_bytes(self.take()?),
                down: f64::from_be_bytes(self.take()?),
                g_eq: f64::from_be_bytes(self.take()?),
                i_eq: f64::from_be_bytes(self.take()?),
                cap: f64::from_be_bytes(self.take()?),
            }),
            _ => return Err("unknown V4 value tag".into()),
        })
    }
}
