#![forbid(unsafe_code)]

//! Shared stdio harness for zero-delay digital controllers.
//!
//! HDL executables implement TypedBackend for host-scheduled delivery.
mod bridge;
#[path = "../../../crates/zams-api/src/canonical.rs"]
mod canonical;
pub use canonical::clean_canonicalize;
mod cli;
#[cfg(test)]
#[path = "tests/event_fixture.rs"]
mod event_fixture;
#[path = "../../../crates/zams-cli/src/cosim/layout.rs"]
pub mod layout;
#[path = "../../../crates/zams-cli/src/portable_sha.rs"]
mod portable_sha;
// The shared filelist parser reads through this module.
#[allow(dead_code)]
#[path = "../../../crates/zams-cli/src/source_text.rs"]
mod source_text;
#[path = "../../../crates/zams-api/src/spectre_comments.rs"]
mod spectre_comments;
use spectre_comments::spectre_line;
mod standalone;
mod typed;
mod wire;
pub mod wire_v4;
pub mod wire_v4_batch;

use std::collections::BTreeMap;
use std::sync::OnceLock;

pub use bridge::{digest, BridgeV4, WireFormat};
pub use cli::{run_stdio, Design, Engine, Language, PROTOCOL};
#[cfg(test)]
use event_fixture::run;
pub use typed::TypedBackend;
pub use wire_v4::{
    CheckpointV4, FrameV4, LogicBit, LogicVector, NortonNet, Observation, PortValue,
    ProtocolCapabilities, Resolution, Snapshot, PROTOCOL_V4,
};

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    Input,
    Output,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Port {
    pub name: String,
    pub direction: Direction,
    pub width: u32,
}

enum Sample {
    Init,
    #[cfg(test)]
    Sense {
        tick: u64,
        bit: usize,
    },
    Drive(u64),
}

impl Port {
    pub fn input(name: impl Into<String>, width: u32) -> Self {
        Self {
            name: name.into(),
            direction: Direction::Input,
            width,
        }
    }

    pub fn output(name: impl Into<String>, width: u32) -> Self {
        Self {
            name: name.into(),
            direction: Direction::Output,
            width,
        }
    }

    fn check(&self, value: u64) -> Result<u64> {
        if self.width < 64 && value >> self.width != 0 {
            return Err(
                format!("value {value} exceeds {} bits on {}", self.width, self.name).into(),
            );
        }
        Ok(value)
    }

    fn unknown_logic(&self, sample: Sample, value: &str) -> Box<dyn std::error::Error> {
        let (phase, tick, bit): (_, _, Option<usize>) = match sample {
            Sample::Init => ("INIT", 0, None),
            #[cfg(test)]
            Sample::Sense { tick, bit } => ("SENSE", tick, Some(bit)),
            Sample::Drive(tick) => ("DRIVE", tick, None),
        };
        let location = match bit {
            Some(index) => format!("bit={index}"),
            None if self.width == 1 => "bit=0".to_owned(),
            // Logic::X and Logic::Z retain no per-bit mask.
            None => format!("word=[{}:0]", self.width - 1),
        };
        let direction = match self.direction {
            Direction::Input => "input",
            Direction::Output => "output",
        };
        format!(
            "COSIM-UNKNOWN-LOGIC: {value} on two-state {direction} {name} \
             (port={name} {location} tick={tick} phase={phase} value={value}). \
             Initialize the register or apply a reset before sampling.",
            name = self.name,
        )
        .into()
    }
}

/// Report any unknown or high-impedance bit in a word as X or Z.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Logic {
    Value(u64),
    X,
    Z,
}

/// IEEE 1800-2017 §9.4.2, Table 9-2. X and Z are distinct levels,
/// but moving between them does not cause a positive or negative edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SignalEdge {
    Rising,
    Falling,
}

impl SignalEdge {
    fn between(old: LogicBit, new: LogicBit) -> Option<Self> {
        use LogicBit::{One, Zero, X, Z};
        match (old, new) {
            (Zero, One | X | Z) | (X | Z, One) => Some(Self::Rising),
            (One, Zero | X | Z) | (X | Z, Zero) => Some(Self::Falling),
            _ => None,
        }
    }
}

enum Levels<'a> {
    Unknown,
    Binary(&'a [u64]),
    Typed(&'a [LogicVector]),
}

impl Levels<'_> {
    fn scalar(&self, pin: usize) -> LogicBit {
        match self {
            Self::Unknown => LogicBit::X,
            Self::Binary(words) => match words[pin] {
                0 => LogicBit::Zero,
                _ => LogicBit::One,
            },
            Self::Typed(bits) => bits[pin].bit(0).expect("validated scalar port"),
        }
    }
}

/// Simultaneous input delivery. All digital inputs have X history until
/// first driven. The public word slices expose payloads only. Use the edge
/// queries for triggers, including the first clock or reset assertion.
/// Querying a trigger on anything except a scalar input fails the delivery.
pub struct Edges<'a> {
    pub previous: &'a [u64],
    pub current: &'a [u64],
    pub first: bool,
    ports: &'a [Port],
    before: Levels<'a>,
    after: Levels<'a>,
    trigger_error: OnceLock<String>,
}

impl<'a> Edges<'a> {
    fn new(ports: &'a [Port], previous: &'a [u64], current: &'a [u64], first: bool) -> Self {
        Self {
            previous,
            current,
            first,
            ports,
            before: if first {
                Levels::Unknown
            } else {
                Levels::Binary(previous)
            },
            after: Levels::Binary(current),
            trigger_error: OnceLock::new(),
        }
    }

    // The backend identifies triggers through these boolean queries. Record
    // errors for Machine::step even if the backend ignores the return value.
    fn scalar_trigger(&self, pin: usize) -> bool {
        let error = match self.ports.get(pin) {
            Some(port) if port.direction == Direction::Input && port.width == 1 => return true,
            Some(port) => format!(
                "expected scalar trigger input on {}, got {}-bit {:?}",
                port.name, port.width, port.direction
            ),
            None => format!("invalid trigger index {pin}"),
        };
        let _ = self.trigger_error.set(error);
        false
    }

    /// The trigger can fire on an unknown level even though an HDL
    /// conditional testing that level does not take its true branch.
    pub fn unknown(&self, pin: usize) -> bool {
        self.scalar_trigger(pin) && matches!(self.after.scalar(pin), LogicBit::X | LogicBit::Z)
    }

    pub fn edge(&self, pin: usize) -> Option<SignalEdge> {
        if !self.scalar_trigger(pin) {
            return None;
        }
        SignalEdge::between(self.before.scalar(pin), self.after.scalar(pin))
    }

    pub fn rising(&self, pin: usize) -> bool {
        self.edge(pin) == Some(SignalEdge::Rising)
    }

    pub fn falling(&self, pin: usize) -> bool {
        self.edge(pin) == Some(SignalEdge::Falling)
    }

    /// A held reset does not retrigger except on a separate clock edge.
    pub fn async_reset(&self, pin: usize, active_high: bool) -> bool {
        if active_high {
            self.rising(pin)
        } else {
            self.falling(pin)
        }
    }
}

/// One fresh, deterministic instance of a compiled top. The runner owns
/// input levels and edge history. Backend errors terminate the session.
pub trait DigitalBackend {
    /// Stable across processes, specific to source, top and backend semantics.
    fn design_id(&self) -> &str;
    /// Fixed throughout the lifetime of this instance. Widths are 1..=64.
    fn ports(&self) -> &[Port];
    /// Settle combinational logic only. Output slots in inputs are unused.
    fn settle(&mut self, inputs: &[u64]) -> Result<()>;
    /// Called once per delivery, including clockless deliveries. Evaluate all
    /// triggered blocks against the same settled state and commit together.
    fn commit(&mut self, edges: &Edges<'_>) -> Result<()>;
    fn output(&self, port: usize) -> Result<Logic>;
}

// A loader can select among different simulator types at run time.
impl<B: DigitalBackend + ?Sized> DigitalBackend for Box<B> {
    fn design_id(&self) -> &str {
        (**self).design_id()
    }
    fn ports(&self) -> &[Port] {
        (**self).ports()
    }
    fn settle(&mut self, inputs: &[u64]) -> Result<()> {
        (**self).settle(inputs)
    }
    fn commit(&mut self, edges: &Edges<'_>) -> Result<()> {
        (**self).commit(edges)
    }
    fn output(&self, port: usize) -> Result<Logic> {
        (**self).output(port)
    }
}

fn identifier(name: &str) -> Result<()> {
    let mut bytes = name.bytes();
    if !bytes
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
        || !bytes.all(|b| b.is_ascii_alphanumeric() || b"_$".contains(&b))
    {
        return Err(format!("invalid identifier {name:?}").into());
    }
    Ok(())
}

struct Layout {
    ports: Vec<Port>,
    ids: BTreeMap<String, usize>,
    inputs: Vec<usize>,
    outputs: Vec<usize>,
}

impl Layout {
    fn new(ports: &[Port]) -> Result<Self> {
        let mut ids = BTreeMap::new();
        let mut inputs = Vec::new();
        let mut outputs = Vec::new();
        for (id, port) in ports.iter().enumerate() {
            identifier(&port.name)?;
            if !(1..=64).contains(&port.width) {
                return Err(format!(
                    "invalid width {} on {}: expected 1..=64 bits",
                    port.width, port.name
                )
                .into());
            }
            if ids.insert(port.name.clone(), id).is_some() {
                return Err(format!("duplicate port {}", port.name).into());
            }
            match port.direction {
                Direction::Input => inputs.push(id),
                Direction::Output => outputs.push(id),
            }
        }
        Ok(Self {
            ports: ports.to_vec(),
            ids,
            inputs,
            outputs,
        })
    }

    fn lookup(&self, name: &str, direction: Direction) -> Result<usize> {
        self.ids
            .get(name)
            .copied()
            .filter(|&id| self.ports[id].direction == direction)
            .ok_or_else(|| format!("unknown {direction:?} port {name}").into())
    }
}

struct Machine<B> {
    backend: B,
    layout: Layout,
    inputs: Vec<u64>,
    // No delivery yet, or the current public tick (standalone step number).
    tick: Option<u64>,
}

struct Event<'a> {
    tick: u64,
    split: Option<(&'a [usize], &'a mut String)>,
}

impl<B: DigitalBackend> Machine<B> {
    fn new(mut backend: B) -> Result<Self> {
        let layout = Layout::new(backend.ports())?;
        let inputs = vec![0; layout.ports.len()];
        backend.settle(&inputs)?;
        Ok(Self {
            backend,
            layout,
            inputs,
            tick: None,
        })
    }

    fn output(&self, id: usize) -> Result<u64> {
        let port = &self.layout.ports[id];
        let sample = self.tick.map_or(Sample::Init, Sample::Drive);
        match self.backend.output(id)? {
            Logic::Value(value) => port.check(value),
            Logic::X => Err(port.unknown_logic(sample, "X")),
            Logic::Z => Err(port.unknown_logic(sample, "Z")),
        }
    }

    // All split samples belong to the same public DRIVE, including the
    // capture before delivery. Standalone and replay count steps from one.
    fn step(&mut self, inputs: &[u64], event: Option<Event<'_>>) -> Result<()> {
        let Event { tick, mut split } = event.unwrap_or_else(|| Event {
            tick: self.tick.unwrap_or(0) + 1,
            split: None,
        });
        let first = self.tick.replace(tick).is_none();
        if let Some((ids, samples)) = &mut split {
            samples.clear();
            samples.push(' ');
            self.drives(ids, samples)?;
            samples.push(' ');
        }
        self.backend.settle(inputs)?;
        if let Some((ids, immediate)) = split {
            self.drives(ids, immediate)?;
        }
        let edges = Edges::new(&self.layout.ports, &self.inputs, inputs, first);
        self.backend.commit(&edges)?;
        if let Some(error) = edges.trigger_error.into_inner() {
            return Err(error.into());
        }
        self.backend.settle(inputs)?;
        self.inputs.copy_from_slice(inputs);
        Ok(())
    }
}

#[cfg(test)]
mod tests;
