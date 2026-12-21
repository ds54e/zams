//! Opt-in V2 wire format. Each line is `ZAMS_COSIM_RUNNER_V2 <lowercase hex>\n`.
//! The hex contains one binary frame. The line limit is 64 MiB excluding LF.
//! Integers and IEEE-754 words are big-endian.
//!
//! * `C` (offer) and `R` (require) carry one flags byte. Bits 0..3 denote
//!   four-state, real, Norton and checkpoint support, respectively.
//! * `S` (sense) and `D` (drive) carry a u64 tick and one port list.
//! * `K` carries a version byte, u64 tick, sense list and drive list.
//!
//! Lists start with a u32 count, in agreed binding order. Each value is
//! `L` + u32 width + aval then bval (each ceil(width/64) u64 words, low word
//! first), `R` + one f64, or `N` + two f64s (conductance then current).
use crate::{wire, Result};
use std::fmt::Write as _;
use std::io::{BufRead, Write};

pub const PROTOCOL_V2: &str = "ZAMS_COSIM_RUNNER_V2";
pub const CHECKPOINT_VERSION: u8 = 2;
const MAX_LINE: usize = 64 * 1024 * 1024;
const MAX_BINARY: usize = (MAX_LINE - PROTOCOL_V2.len() - 1) / 2;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ProtocolCapabilities {
    pub four_state: bool,
    pub real_ports: bool,
    pub norton_net: bool,
    pub checkpoint: bool,
}

impl ProtocolCapabilities {
    pub const TWO_STATE_ONLY: Self = Self {
        four_state: false,
        real_ports: false,
        norton_net: false,
        checkpoint: false,
    };
    pub const FULL: Self = Self {
        four_state: true,
        real_ports: true,
        norton_net: true,
        checkpoint: true,
    };

    /// Enable exactly the requested features. Never downgrade an unsupported request.
    pub fn negotiate(self, required: Self) -> Result<Self> {
        let missing = required.flags() & !self.flags();
        for (flag, name) in [
            (1, "four_state"),
            (2, "real_ports"),
            (4, "norton_net"),
            (8, "checkpoint"),
        ] {
            if missing & flag != 0 {
                return Err(format!("runner does not support {name}").into());
            }
        }
        Ok(required)
    }

    fn flags(self) -> u8 {
        self.four_state as u8
            | (self.real_ports as u8) << 1
            | (self.norton_net as u8) << 2
            | (self.checkpoint as u8) << 3
    }

    fn from_flags(flags: u8) -> Result<Self> {
        if flags & !Self::FULL.flags() != 0 {
            return Err("unknown V2 capability".into());
        }
        Ok(Self {
            four_state: flags & 1 != 0,
            real_ports: flags & 2 != 0,
            norton_net: flags & 4 != 0,
            checkpoint: flags & 8 != 0,
        })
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
            return Err("invalid V2 logic width or plane length".into());
        }
        let used = width % 64;
        if used != 0 && (aval[words - 1] | bval[words - 1]) >> used != 0 {
            return Err("nonzero V2 logic padding".into());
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
    pub g_eq: f64,
    pub i_eq: f64,
}

impl Eq for NortonNet {}

impl PartialEq for NortonNet {
    fn eq(&self, other: &Self) -> bool {
        self.g_eq.to_bits() == other.g_eq.to_bits() && self.i_eq.to_bits() == other.i_eq.to_bits()
    }
}

impl NortonNet {
    pub const OPEN: Self = Self {
        g_eq: 0.0,
        i_eq: 0.0,
    };

    pub fn is_open(self) -> bool {
        self.g_eq == 0.0 && self.i_eq == 0.0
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
pub struct CheckpointV2 {
    pub tick: u64,
    pub sense: Vec<PortValue>,
    pub drive: Vec<PortValue>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FrameV2 {
    Capabilities(ProtocolCapabilities),
    Require(ProtocolCapabilities),
    Sense { tick: u64, values: Vec<PortValue> },
    Drive { tick: u64, values: Vec<PortValue> },
    Checkpoint(CheckpointV2),
}

impl FrameV2 {
    /// Validate both directions, including values nested in checkpoints.
    pub(crate) fn validate(&self, caps: ProtocolCapabilities) -> Result<()> {
        let (sense, drive): (&[PortValue], &[PortValue]) = match self {
            Self::Capabilities(_) | Self::Require(_) => return Ok(()),
            Self::Sense { values, .. } | Self::Drive { values, .. } => (values, &[]),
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
                    if !net.g_eq.is_finite() || net.g_eq < 0.0 || !net.i_eq.is_finite() {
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
            Self::Capabilities(caps) => bytes.extend([b'C', caps.flags()]),
            Self::Require(caps) => bytes.extend([b'R', caps.flags()]),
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
        Ok(bytes)
    }

    pub fn decode(bytes: &[u8]) -> Result<Self> {
        if bytes.len() > MAX_BINARY {
            return Err("V2 frame too large".into());
        }
        let mut input = Decoder(bytes);
        let frame = match input.byte()? {
            b'C' => Self::Capabilities(ProtocolCapabilities::from_flags(input.byte()?)?),
            b'R' => Self::Require(ProtocolCapabilities::from_flags(input.byte()?)?),
            b'S' => Self::Sense {
                tick: u64::from_be_bytes(input.take()?),
                values: input.values()?,
            },
            b'D' => Self::Drive {
                tick: u64::from_be_bytes(input.take()?),
                values: input.values()?,
            },
            b'K' => {
                if input.byte()? != CHECKPOINT_VERSION {
                    return Err("unsupported V2 checkpoint version".into());
                }
                Self::Checkpoint(CheckpointV2 {
                    tick: u64::from_be_bytes(input.take()?),
                    sense: input.values()?,
                    drive: input.values()?,
                })
            }
            _ => return Err("unknown V2 frame tag".into()),
        };
        if !input.0.is_empty() {
            return Err("trailing V2 frame bytes".into());
        }
        frame.validate(ProtocolCapabilities::FULL)?;
        Ok(frame)
    }

    /// Validate the entire frame before writing any bytes to the peer.
    pub fn write_line(&self, out: &mut impl Write) -> Result<()> {
        let bytes = self.encode()?;
        let mut line = String::with_capacity(PROTOCOL_V2.len() + 2 + 2 * bytes.len());
        write!(line, "{PROTOCOL_V2} ")?;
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
            .strip_prefix(PROTOCOL_V2)
            .and_then(|s| s.strip_prefix(' '))
            .ok_or("expected ZAMS_COSIM_RUNNER_V2 frame")?;
        Self::decode(&wire::decode_hex(hex)?).map(Some)
    }
}

fn encode_values(values: &[PortValue], bytes: &mut Vec<u8>) -> Result<()> {
    if bytes.len() + 4 > MAX_BINARY {
        return Err("V2 frame too large".into());
    }
    bytes.extend(u32::try_from(values.len())?.to_be_bytes());
    for value in values {
        match value {
            PortValue::Logic(bits) => {
                if bytes.len() + 5 + 16 * bits.aval.len() > MAX_BINARY {
                    return Err("V2 frame too large".into());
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
                bytes.extend(net.g_eq.to_be_bytes());
                bytes.extend(net.i_eq.to_be_bytes());
            }
        }
        if bytes.len() > MAX_BINARY {
            return Err("V2 frame too large".into());
        }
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
            values.push(match self.byte()? {
                b'L' => {
                    let width = u32::from_be_bytes(self.take()?);
                    let words = width.div_ceil(64) as usize;
                    if words > self.0.len() / 16 {
                        return Err("truncated V2 logic planes".into());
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
                    g_eq: f64::from_be_bytes(self.take()?),
                    i_eq: f64::from_be_bytes(self.take()?),
                }),
                _ => return Err("unknown V2 value tag".into()),
            });
        }
        Ok(values)
    }
}
