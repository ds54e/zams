//! Zero-delay Celox peer. The shared harness owns the wire protocol, input
//! history and the validated DRIVE journal, including fresh loads on restore.
mod sources;

use celox::{
    AddrLookupError, DomainKind, Edge, EventHandle, PortTypeKind, RuntimeEvent, Severity,
    SignalRef, SimBackend, Simulator, VariableKind,
};
use std::process::ExitCode;
use zams_cosim_runner_core::{run_stdio, DigitalBackend, Direction, Edges, Logic, Port, Result};

struct Trigger<Event> {
    pin: usize,
    event: Event,
    async_low: bool,
}

struct InternalClock {
    name: String,
    signal: SignalRef,
    before: (u8, u8),
}

impl InternalClock {
    fn level(&self, backend: &impl SimBackend) -> Result<(u8, u8)> {
        let (value, mask) = backend.get_four_state(self.signal);
        Ok((u8::try_from(value)?, u8::try_from(mask)?))
    }
}

struct Celox<B: SimBackend> {
    id: String,
    sim: Simulator<B>,
    ports: Vec<Port>,
    signals: Vec<SignalRef>,
    triggers: Vec<Trigger<B::Event>>,
    moves: Vec<(B::Event, Edge)>,
    internal: Vec<InternalClock>,
    data_pins: Vec<(usize, u64)>,
}

impl<B: SimBackend> Celox<B> {
    fn new(sim: Simulator<B>, id: String) -> Result<Self> {
        let mut ports = Vec::new();
        let mut signals = Vec::new();
        let mut triggers = Vec::new();
        let mut data_pins = Vec::new();
        let events = sim.event_edges();
        let mut top_triggers = vec![false; events.len()];
        // Source IDs preserve declaration order independently of storage layout.
        let mut named = sim.named_signals();
        named.sort_by_key(|s| s.info.id);
        for s in named {
            let direction = match s.info.var_kind {
                VariableKind::Input => Direction::Input,
                VariableKind::Output => Direction::Output,
                VariableKind::Inout | VariableKind::Ref => {
                    return Err(format!("unsupported port direction on {}", s.name).into())
                }
                _ => continue,
            };
            if !s.info.array_dims.is_empty()
                || !(1..=64).contains(&s.info.width)
                || matches!(
                    s.info.type_kind,
                    PortTypeKind::Real | PortTypeKind::ShortReal | PortTypeKind::String
                )
            {
                return Err(format!("expected 1..64 packed logic bits on {}", s.name).into());
            }
            if direction == Direction::Input {
                match sim.try_event(&s.name) {
                    Ok(event) => {
                        if s.info.width != 1 {
                            return Err(format!("expected scalar event input {}", s.name).into());
                        }
                        top_triggers[event.id()] = true;
                        triggers.push(Trigger {
                            pin: ports.len(),
                            event,
                            async_low: s.info.type_kind == PortTypeKind::ResetAsyncLow
                                || events[event.id()].kind == Some(DomainKind::ResetAsyncLow),
                        });
                    }
                    Err(AddrLookupError::NotAnEvent { .. }) => data_pins.push((ports.len(), 0)),
                    Err(e) => return Err(e.into()),
                }
            }
            signals.push(s.signal);
            ports.push(Port {
                width: s.info.width as u32,
                name: s.name,
                direction,
            });
        }
        let internal = Self::internal_clocks(&sim, &top_triggers)?;
        Ok(Self {
            id,
            sim,
            ports,
            signals,
            triggers,
            moves: Vec::new(),
            internal,
            data_pins,
        })
    }

    fn internal_clocks(sim: &Simulator<B>, top: &[bool]) -> Result<Vec<InternalClock>> {
        if top.iter().all(|&driven| driven) {
            return Ok(Vec::new());
        }
        // Match the plans used by sim.edges(). Celox closes state-derived
        // dependencies transitively. Only count domains in a top input's plan.
        let topology = &sim.program().design.events;
        let backend = sim.backend_ref();
        let plans = sim.derived_tick_plans();
        let mut reachable = vec![false; top.len()];
        for (id, plan) in plans.iter().enumerate() {
            if !top[id] || plan.is_none() {
                continue;
            }
            let addr = topology.canonical(backend.id_to_addr_slice()[id]);
            let derived = topology.derived_events.get(&addr).into_iter().flatten();
            let gated = topology
                .combinational_derived
                .get(&addr)
                .into_iter()
                .flatten();
            for target in derived.chain(gated.map(|gate| &gate.clock)) {
                if let Some(event) = backend.resolve_event_opt(target) {
                    reachable[event.id()] = true;
                }
            }
        }

        let names = sim.named_events();
        let mut internal = Vec::new();
        for (id, event) in sim.event_edges().iter().enumerate() {
            if top[id] {
                continue;
            }
            let name = names
                .iter()
                .find(|e| e.id == id)
                .map_or_else(|| format!("event #{id}"), |e| e.name.clone());
            if !reachable[id]
                || !matches!(
                    event.kind,
                    Some(DomainKind::ClockPosedge | DomainKind::ClockNegedge)
                )
            {
                return Err(format!(
                    "unsupported internal clock/reset domain {name} (expected a top-level input or Celox-derived clock)"
                ).into());
            }
            internal.push(InternalClock {
                name,
                signal: event.signal,
                before: (0, 0),
            });
        }
        Ok(internal)
    }
}

fn check_runtime_events(events: Vec<RuntimeEvent>) -> Result<()> {
    for event in events {
        match event {
            RuntimeEvent::Finish => return Err("design executed $finish".into()),
            RuntimeEvent::Stop => return Err("design executed $stop".into()),
            RuntimeEvent::Missed { count } => {
                return Err(format!("missed {count} Celox runtime events").into())
            }
            RuntimeEvent::Report(report) if report.severity == Severity::Fatal => {
                return Err(String::from_utf8_lossy(&report.render())
                    .into_owned()
                    .into())
            }
            // HDL messages must never enter the stdio protocol.
            RuntimeEvent::Display { .. } | RuntimeEvent::Write { .. } | RuntimeEvent::Report(_) => {
            }
        }
    }
    Ok(())
}

impl<B: SimBackend> DigitalBackend for Celox<B> {
    fn design_id(&self) -> &str {
        &self.id
    }

    fn ports(&self) -> &[Port] {
        &self.ports
    }

    fn settle(&mut self, inputs: &[u64]) -> Result<()> {
        // A gated clock may also depend on ordinary data. Check data changes
        // with the triggers held at their previous levels, even if a clock
        // moves in this same delivery. Only edges() can run derived domains.
        let guard = !self.internal.is_empty()
            && self.data_pins.iter().any(|&(pin, old)| old != inputs[pin]);
        if guard {
            for clock in &mut self.internal {
                clock.before = clock.level(self.sim.backend_ref())?;
            }
        }
        for (pin, old) in &mut self.data_pins {
            *old = inputs[*pin];
            self.sim.set(self.signals[*pin], *old);
        }
        if guard {
            self.sim.eval_comb()?;
            check_runtime_events(self.sim.drain_runtime_events())?;
            for clock in &self.internal {
                if clock.before != clock.level(self.sim.backend_ref())? {
                    return Err(format!(
                        "unsupported data-driven internal clock {} changed during set/eval_comb",
                        clock.name
                    )
                    .into());
                }
            }
        }
        for trigger in &self.triggers {
            self.sim.set(self.signals[trigger.pin], inputs[trigger.pin]);
        }
        self.sim.eval_comb()?;
        check_runtime_events(self.sim.drain_runtime_events())
    }

    fn commit(&mut self, edges: &Edges<'_>) -> Result<()> {
        self.moves.clear();
        for trigger in &self.triggers {
            let pin = trigger.pin;
            let edge = if edges.rising(pin) {
                Edge::Rising
            } else if edges.falling(pin) || (trigger.async_low && edges.async_reset(pin, false)) {
                Edge::Falling
            } else {
                continue;
            };
            // settle() already exposed the new levels for --split. Celox
            // detects transitions from stored levels, so re-arm just these
            // pins without evaluating anything between writes. The first
            // asserted low reset needs a synthetic 1 -> 0 transition.
            self.sim.set(self.signals[pin], edge.opposite().level());
            self.moves.push((trigger.event, edge));
        }
        if !self.moves.is_empty() {
            self.sim.edges(&self.moves)?;
            check_runtime_events(self.sim.drain_runtime_events())?;
        }
        Ok(())
    }

    fn output(&self, port: usize) -> Result<Logic> {
        // The harness only samples after settle. Celox encodes masked bits
        // with payload 1 for X and 0 for Z.
        let (value, mask) = self.sim.backend_ref().get_four_state(self.signals[port]);
        let value = u64::try_from(value)?;
        let mask = u64::try_from(mask)?;
        Ok(if mask == 0 {
            Logic::Value(value)
        } else if value & mask != 0 {
            Logic::X
        } else {
            Logic::Z
        })
    }
}

// Celox's SystemVerilog parser and elaborator exceed Windows' 1 MiB default main stack.
const CELOX_WALK_STACK_BYTES: usize = 16 * 1024 * 1024;

fn main() -> ExitCode {
    let runner = std::thread::Builder::new()
        .stack_size(CELOX_WALK_STACK_BYTES)
        .spawn(|| run_stdio(sources::compile).map_err(|e| e.to_string()));
    let result = runner.map_err(|e| e.to_string()).and_then(|thread| {
        thread
            .join()
            .map_err(|_| "Celox runner panicked".to_string())?
    });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("celox-cosim: {e}");
            ExitCode::FAILURE
        }
    }
}

#[test]
fn stop_event_aborts_the_session() {
    let error = check_runtime_events(vec![RuntimeEvent::Stop]).unwrap_err();
    assert!(error.to_string().contains("$stop"));
}
