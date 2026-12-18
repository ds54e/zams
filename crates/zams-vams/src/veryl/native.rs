//! Native zero-delay controller execution. One transaction delivers all input
//! changes, settles combinational logic, commits simultaneous edge-triggered
//! writes, then settles again. No wall clock, external tools or floating point.
mod expr;
mod parser;
mod schedule;

use super::{io_error, VerylPort, VerylProject, VerylRunnerContract};
use crate::PortDir;
use expr::Expr;
use std::{collections::BTreeMap, fs, path::Path};

type Result<T> = std::result::Result<T, String>;

fn mask(width: u32) -> u64 {
    u64::MAX >> (64 - width)
}

struct Signal {
    name: String,
    width: u32,
    line: usize,
}

struct Target {
    id: usize,
    width: u32,
    offset: Option<Expr>,
}

type Block = Vec<Statement>;

enum Statement {
    Write(Target, Expr),
    Branch(Choice<Block>),
}

// Statements and value expressions share first-match semantics. A case
// compares to a selector while switch and if test truth values directly.
struct Choice<T> {
    selector: Option<Expr>,
    arms: Vec<(Vec<Expr>, T)>,
    otherwise: T,
}

impl<T> Choice<T> {
    fn select(&self, values: &[u64]) -> Result<&T> {
        for (tests, body) in &self.arms {
            for test in tests {
                let hit = match &self.selector {
                    Some(key) => key.eval(values, test.width)? == test.eval(values, key.width)?,
                    None => test.eval(values, 0)? != 0,
                };
                if hit {
                    return Ok(body);
                }
            }
        }
        Ok(&self.otherwise)
    }
}

struct FlipFlops {
    clock: usize,
    falling: bool,
    reset: Option<usize>,
    on_reset: Block,
    normal: Block,
}

/// A compiled, single-module two-state machine. Port values are unsigned and
/// represented in the low bits of a u64. Input slots retain the last delivered
/// levels, including the complete clock and asynchronous reset edge history.
pub struct VerylRunner {
    path: String,
    design: u64,
    ports: Vec<VerylPort>,
    ids: BTreeMap<String, usize>,
    signals: Vec<Signal>,
    comb: Vec<Block>,
    ff: Vec<FlipFlops>,
    values: Vec<u64>,
    started: bool,
}

impl VerylRunnerContract {
    /// Compile the selected top, checking the boundary against elaboration.
    pub fn instantiate(&self) -> Result<VerylRunner> {
        let top = self.top.as_ref().ok_or("Veryl project has no native top")?;
        let runner = VerylRunner::load(&top.source, &top.name)?;
        if runner.ports != top.ports {
            return Err(format!(
                "{}:{}: Veryl ports changed since elaboration",
                top.source.display(),
                top.line
            ));
        }
        Ok(runner)
    }
}

impl VerylRunner {
    /// Read a .veryl file, Veryl.toml or project directory.
    pub fn load(path: impl AsRef<Path>, top: &str) -> Result<Self> {
        let path = path.as_ref();
        if path.is_dir() || path.ends_with("Veryl.toml") {
            let plan = VerylProject::open(path)?.compilation_plan()?;
            let module = plan
                .modules
                .get(&top.to_ascii_lowercase())
                .ok_or_else(|| format!("{}:1: missing Veryl module {top}", path.display()))?;
            return Self::load(&module.source, top);
        }
        let source = fs::read_to_string(path).map_err(io_error(path))?;
        Self::parse(path, &source, top)
    }

    /// Compile source in memory. The path is used only for diagnostics.
    pub fn parse(path: impl AsRef<Path>, source: &str, top: &str) -> Result<Self> {
        let path = path.as_ref().display().to_string();
        let mut runner = parser::compile(source, top).map_err(|e| format!("{path}:{e}"))?;
        runner.path = path;
        runner.design = checksum(
            source
                .bytes()
                .chain([0])
                .chain(top.to_ascii_lowercase().bytes()),
        );
        let mut initial = vec![0; runner.signals.len()];
        runner
            .settle(&mut initial)
            .map_err(|e| format!("{}:{e}", runner.path))?;
        runner.values = initial;
        Ok(runner)
    }

    pub fn ports(&self) -> &[VerylPort] {
        &self.ports
    }

    pub fn output(&self, name: &str) -> Option<u64> {
        let id = *self.ids.get(name)?;
        (self.ports.get(id)?.direction == PortDir::Output).then_some(self.values[id])
    }

    /// All outputs in declaration order.
    pub fn outputs(&self) -> impl Iterator<Item = (&str, u64)> {
        self.ports
            .iter()
            .zip(&self.values)
            .filter(|(p, _)| p.direction == PortDir::Output)
            .map(|(p, v)| (p.name.as_str(), *v))
    }

    fn settle(&self, values: &mut [u64]) -> Result<()> {
        for block in &self.comb {
            self.execute(block, None, values)?;
        }
        Ok(())
    }

    // In combinational blocks each statement sees earlier blocking writes.
    // All sequential blocks instead read one immutable pre-edge snapshot.
    fn execute(&self, block: &Block, snapshot: Option<&[u64]>, values: &mut [u64]) -> Result<()> {
        for statement in block {
            let read = snapshot.unwrap_or(values);
            match statement {
                Statement::Write(target, expr) => {
                    let offset = match &target.offset {
                        Some(index) => index.index(read, self.signals[target.id].width)?,
                        None => 0,
                    };
                    let bits = mask(target.width);
                    let value = expr.eval(read, target.width)? & bits;
                    let slot = &mut values[target.id];
                    *slot = (*slot & !(bits << offset)) | (value << offset);
                }
                Statement::Branch(choice) => {
                    self.execute(choice.select(read)?, snapshot, values)?;
                }
            }
        }
        Ok(())
    }

    /// Deliver a simultaneous set of changed inputs. Omitted inputs hold their
    /// levels. A rejected transaction leaves the entire machine unchanged.
    pub fn step(&mut self, inputs: &[(&str, u64)]) -> Result<()> {
        self.step_with_sample(inputs, |_| ())
    }

    /// Also sample the combinational response before nonblocking writes.
    /// The split-pad event bridge uses this to distinguish immediate feedback.
    pub fn step_with_sample<T>(
        &mut self,
        inputs: &[(&str, u64)],
        sample: impl FnOnce(&[u64]) -> T,
    ) -> Result<T> {
        let mut next = self.values.clone();
        let mut seen = vec![false; self.ports.len()];
        for &(name, value) in inputs {
            let id = *self
                .ids
                .get(name)
                .filter(|&&i| {
                    self.ports
                        .get(i)
                        .is_some_and(|p| p.direction == PortDir::Input)
                })
                .ok_or_else(|| format!("unknown input {name}"))?;
            if seen[id] || value > mask(self.ports[id].width) {
                return Err(format!("duplicate or out-of-range input {name}"));
            }
            seen[id] = true;
            next[id] = value;
        }
        let located = |e| format!("{}:{e}", self.path);
        self.settle(&mut next).map_err(located)?;
        let response = sample(&next[..self.ports.len()]);
        let mut committed = next.clone();
        for ff in &self.ff {
            let edge =
                next[ff.clock] != self.values[ff.clock] && (next[ff.clock] == 0) == ff.falling;
            let mut block = &ff.normal;
            let mut trigger = edge;
            if let Some(id) = ff.reset {
                let ty = &self.ports[id].ty;
                let low = ty == "reset" || ty.ends_with("_low");
                if (next[id] == 0) == low {
                    block = &ff.on_reset;
                    trigger |= !ty.starts_with("reset_sync")
                        && (!self.started || self.values[id] != next[id]);
                }
            }
            if trigger {
                self.execute(block, Some(&next), &mut committed)
                    .map_err(located)?;
            }
        }
        self.settle(&mut committed).map_err(located)?;
        self.values = committed;
        self.started = true;
        Ok(response)
    }

    /// Versioned little-endian image, bound to the exact source and top.
    pub fn save_state(&self) -> Vec<u8> {
        let mut bytes = b"ZVR\x01".to_vec();
        bytes.extend(self.design.to_le_bytes());
        bytes.push(u8::from(self.started));
        for word in &self.values {
            bytes.extend(word.to_le_bytes());
        }
        bytes.extend(checksum(bytes.iter().copied()).to_le_bytes());
        bytes
    }

    /// Validate before replacing state. Restoring never generates an edge.
    pub fn restore_state(&mut self, bytes: &[u8]) -> Result<()> {
        if bytes.len() != 21 + 8 * self.values.len()
            || !bytes.starts_with(b"ZVR\x01")
            || bytes[4..12] != self.design.to_le_bytes()
            || bytes[12] > 1
        {
            return Err("invalid or incompatible Veryl checkpoint".into());
        }
        let (data, sum) = bytes.split_at(bytes.len() - 8);
        if checksum(data.iter().copied()).to_le_bytes() != sum {
            return Err("Veryl checkpoint checksum mismatch".into());
        }
        let mut restored = Vec::with_capacity(self.values.len());
        for (word, signal) in data[13..].as_chunks::<8>().0.iter().zip(&self.signals) {
            let value = u64::from_le_bytes(*word);
            if value > mask(signal.width) {
                return Err(format!("invalid checkpoint value for {}", signal.name));
            }
            restored.push(value);
        }
        self.values = restored;
        self.started = data[12] != 0;
        Ok(())
    }
}

// Stable FNV-1a for accidental corruption and design mismatch detection.
fn checksum(bytes: impl Iterator<Item = u8>) -> u64 {
    bytes.fold(0xcbf29ce484222325, |hash, byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x100000001b3)
    })
}
