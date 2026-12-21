//! Shared stdio harness for zero-delay digital controllers.
//!
//! Implement [`DigitalBackend`] and pass a fresh-instance factory to [`run`]
//! or [`run_stdio`]. All indices refer to the complete declaration-order
//! port list, including when inputs and outputs are interleaved.
mod bridge;
mod cli;
mod standalone;
mod wire;

use std::collections::BTreeMap;
use std::sync::OnceLock;

pub use cli::{run, run_stdio, Design, Engine, Language, PROTOCOL};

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
}

/// Report any unknown or high-impedance bit in a word as X or Z.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Logic {
    Value(u64),
    X,
    Z,
}

/// Simultaneous input delivery. Clocks start low. On the first delivery
/// an already asserted asynchronous reset also fires, even without a clock.
/// Querying a trigger on anything except a scalar input fails the delivery.
pub struct Edges<'a> {
    pub previous: &'a [u64],
    pub current: &'a [u64],
    pub first: bool,
    ports: &'a [Port],
    trigger_error: OnceLock<String>,
}

impl<'a> Edges<'a> {
    fn new(ports: &'a [Port], previous: &'a [u64], current: &'a [u64], first: bool) -> Self {
        Self {
            previous,
            current,
            first,
            ports,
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

    pub fn rising(&self, pin: usize) -> bool {
        self.scalar_trigger(pin) && self.previous[pin] == 0 && self.current[pin] == 1
    }

    pub fn falling(&self, pin: usize) -> bool {
        self.scalar_trigger(pin) && self.previous[pin] == 1 && self.current[pin] == 0
    }

    /// A held reset does not retrigger except on a separate clock edge.
    pub fn async_reset(&self, pin: usize, active_high: bool) -> bool {
        self.scalar_trigger(pin)
            && self.current[pin] == u64::from(active_high)
            && (self.first || self.previous[pin] != self.current[pin])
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
    first: bool,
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
            first: true,
        })
    }

    fn output(&self, id: usize) -> Result<u64> {
        let port = &self.layout.ports[id];
        match self.backend.output(id)? {
            Logic::Value(value) => port.check(value),
            other => Err(format!("{other:?} on two-state output {}", port.name).into()),
        }
    }

    // Settle the full new input vector, sample immediate feedback, commit
    // sequential updates, then settle again for the postponed DRIVE.
    fn step(&mut self, inputs: &[u64], split: Option<(&[usize], &mut String)>) -> Result<()> {
        self.backend.settle(inputs)?;
        if let Some((ids, immediate)) = split {
            self.drives(ids, immediate)?;
        }
        let edges = Edges::new(&self.layout.ports, &self.inputs, inputs, self.first);
        self.backend.commit(&edges)?;
        if let Some(error) = edges.trigger_error.into_inner() {
            return Err(error.into());
        }
        self.backend.settle(inputs)?;
        self.inputs.copy_from_slice(inputs);
        self.first = false;
        Ok(())
    }
}

#[cfg(test)]
mod tests;
