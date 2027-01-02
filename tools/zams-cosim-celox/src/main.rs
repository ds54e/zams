//! Zero-delay Celox peer. Both transports share the same elaboration,
//! combinational settling and simultaneous edge dispatch.
mod sources;
mod v4;
mod veryl;

use celox::{
    AddrLookupError, DomainKind, Edge, EventHandle, PortTypeKind, RuntimeEvent, Severity,
    SignalRef, SimBackend, Simulator, VariableKind,
};
use std::{collections::HashSet, io::Write, process::ExitCode, sync::OnceLock};
use zams_cosim_runner_core::{
    run_stdio, DigitalBackend, Direction, Edges, Logic, Port, Result, SignalEdge,
};

struct Trigger<Event> {
    pin: usize,
    event: Event,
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
    instance_arrays: OnceLock<HashSet<String>>,
    time_slots: Vec<SignalRef>,
    precision_fs: u128,
    ports: Vec<Port>,
    signals: Vec<SignalRef>,
    real: Vec<bool>,
    triggers: Vec<Trigger<B::Event>>,
    moves: Vec<(B::Event, Edge)>,
    internal: Vec<InternalClock>,
    data_pins: Vec<usize>,
    previous_data: Vec<u64>,
}

impl<B: SimBackend> Celox<B> {
    fn new(sim: Simulator<B>, mut id: String, declared: Option<&HashSet<&str>>) -> Result<Self> {
        let program = sim.program();
        let precision_fs = 10u128.pow((program.design.time_precision.exponent() + 15) as u32);
        let time_slots: Vec<_> = program
            .runtime_schema
            .time_slots
            .iter()
            .map(|addr| sim.backend_ref().resolve_signal(addr))
            .collect();
        if !time_slots.is_empty() {
            // A snapshot from the old constant-zero clock has stale HDL state.
            id.push_str("-host-time-v1");
        }
        let mut ports = Vec::new();
        let mut signals = Vec::new();
        let mut real = Vec::new();
        let mut triggers = Vec::new();
        let mut data_pins = Vec::new();
        let events = sim.event_edges();
        let mut top_triggers = vec![false; events.len()];
        // Source IDs preserve declaration order independently of storage layout.
        let mut named = sim.named_signals();
        named.sort_by_key(|s| s.info.id);
        for s in named {
            // The interpreter also labels Veryl function formals as ports.
            // A scoped boundary member cannot be emitted as a flat SV pin.
            if let [root, _, ..] = s.info.path.as_slice() {
                if !s.info.var_kind.is_port()
                    || declared.is_some_and(|ports| !ports.contains(root.as_str()))
                {
                    continue;
                }
                return Err(format!("unsupported interface port {}", s.name).into());
            }
            let direction = match s.info.var_kind {
                VariableKind::Input => Direction::Input,
                VariableKind::Output => Direction::Output,
                VariableKind::Inout | VariableKind::Ref => {
                    return Err(format!("unsupported port direction on {}", s.name).into())
                }
                _ => continue,
            };
            let is_real = s.info.type_kind == PortTypeKind::Real;
            if !s.info.array_dims.is_empty()
                || s.info.width == 0
                || (is_real && s.info.width != 64)
                || matches!(
                    s.info.type_kind,
                    PortTypeKind::ShortReal | PortTypeKind::String
                )
            {
                return Err(format!("unsupported port type on {}", s.name).into());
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
                        });
                    }
                    Err(AddrLookupError::NotAnEvent { .. }) => data_pins.push(ports.len()),
                    Err(e) => return Err(e.into()),
                }
            }
            signals.push(s.signal);
            real.push(is_real);
            ports.push(Port {
                width: u32::try_from(s.info.width)?,
                name: s.name,
                direction,
            });
        }
        let internal = Self::internal_clocks(&sim, &top_triggers)?;
        Ok(Self {
            id,
            sim,
            instance_arrays: OnceLock::new(),
            time_slots,
            precision_fs,
            previous_data: vec![0; ports.len()],
            ports,
            signals,
            real,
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
        // Match the domains dispatched by sim.edges() for each top input.
        let topology = &sim.program().design.events;
        let backend = sim.backend_ref();
        let plans = sim.derived_tick_plans();
        let mut reachable = vec![false; top.len()];
        let mut mark_reachable = |addr| {
            if let Some(event) = backend.resolve_event_opt(&addr) {
                reachable[event.id()] = true;
            }
        };
        for (id, &driven) in top.iter().enumerate() {
            if !driven {
                continue;
            }
            let addr = topology.canonical(backend.id_to_addr_slice()[id]);
            // Both edges of a pin are reachable through the pin itself,
            // regardless of whether it has a derived-clock plan.
            for sibling in topology.same_signal_siblings(addr) {
                mark_reachable(sibling);
            }
            let Some(Some(_)) = plans.get(id) else {
                continue;
            };
            // Celox closes state-derived dependencies transitively.
            let derived = topology.derived_events.get(&addr).into_iter().flatten();
            let gated = topology
                .combinational_derived
                .get(&addr)
                .into_iter()
                .flatten();
            for target in derived.copied().chain(gated.map(|gate| gate.clock)) {
                mark_reachable(target);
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
        // Reserve stdout for the transport, including when a DUT writes
        // only part of a line or prints text that resembles a frame.
        let message = match event {
            RuntimeEvent::Finish => return Err("design executed $finish".into()),
            RuntimeEvent::Stop => return Err("design executed $stop".into()),
            RuntimeEvent::Missed { count } => {
                return Err(format!("missed {count} Celox runtime events").into())
            }
            RuntimeEvent::Report(report) => {
                let message = report.render();
                if matches!(report.severity, Severity::Error | Severity::Fatal) {
                    return Err(String::from_utf8_lossy(&message).into_owned().into());
                }
                message
            }
            RuntimeEvent::Display { message } => message,
            RuntimeEvent::Write { message } => {
                std::io::stderr().write_all(&message)?;
                continue;
            }
        };
        let mut stderr = std::io::stderr().lock();
        stderr.write_all(&message)?;
        stderr.write_all(b"\n")?;
    }
    Ok(())
}

impl<B: SimBackend> Celox<B> {
    fn settle_with(
        &mut self,
        guard: bool,
        set: impl Fn(&mut Simulator<B>, SignalRef, usize),
    ) -> Result<()> {
        // A gated clock may also depend on ordinary data. Check data changes
        // with the triggers held at their previous levels, even if a clock
        // moves in this same delivery. Only edges() can run derived domains.
        if guard {
            for clock in &mut self.internal {
                clock.before = clock.level(self.sim.backend_ref())?;
            }
        }
        for &pin in &self.data_pins {
            set(&mut self.sim, self.signals[pin], pin);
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
            set(&mut self.sim, self.signals[trigger.pin], trigger.pin);
        }
        self.sim.eval_comb()?;
        check_runtime_events(self.sim.drain_runtime_events())
    }

    fn commit_edges(&mut self, edges: &Edges<'_>) -> Result<()> {
        self.moves.clear();
        let events = self.sim.event_edges();
        let mut masked_resets = Vec::new();
        for trigger in &self.triggers {
            let pin = trigger.pin;
            let edge = match edges.edge(pin) {
                Some(SignalEdge::Rising) => Edge::Rising,
                Some(SignalEdge::Falling) => Edge::Falling,
                None => continue,
            };
            let info = events[trigger.event.id()];
            if matches!(
                info.kind,
                Some(DomainKind::ResetAsyncLow | DomainKind::ResetAsyncHigh)
            ) && edges.unknown(pin)
            {
                if edge != info.active_edge() {
                    continue;
                }
                masked_resets.push(info.signal);
            } else {
                // Re-arm binary edges. An X/Z level already differs from
                // either binary target, so it needs no re-arming.
                self.sim.set(info.signal, edge.opposite().level());
            }
            self.moves.push((trigger.event, edge));
        }
        if !self.moves.is_empty() {
            if masked_resets.is_empty() {
                self.sim.edges(&self.moves)?;
            } else {
                // The reset event contains exactly the sensitive blocks across
                // all clocks. Use the same scheduler as edges(), but keep
                // the settled X/Z so the reset test sees the actual input.
                let plans = self.sim.derived_tick_plans();
                let result = celox::run_edges(
                    &mut self.sim,
                    &plans,
                    &events,
                    &mut Default::default(),
                    &self.moves,
                    true,
                    |backend: &mut B, signal, level: u8| {
                        if !masked_resets.contains(&signal) {
                            backend.set(signal, level);
                        }
                    },
                );
                match result {
                    Ok(_) => {}
                    Err(celox::Halt::Error(error)) => return Err(error.into()),
                    Err(celox::Halt::Finish) => return Err("design executed $finish".into()),
                    Err(celox::Halt::Stop) => return Err("design executed $stop".into()),
                }
            }
            check_runtime_events(self.sim.drain_runtime_events())?;
        }
        Ok(())
    }
}

impl<B: SimBackend> DigitalBackend for Celox<B> {
    fn design_id(&self) -> &str {
        &self.id
    }

    fn ports(&self) -> &[Port] {
        &self.ports
    }

    fn settle(&mut self, inputs: &[u64]) -> Result<()> {
        let guard = !self.internal.is_empty()
            && self
                .data_pins
                .iter()
                .any(|&pin| self.previous_data[pin] != inputs[pin]);
        if guard {
            self.previous_data.copy_from_slice(inputs);
        }
        self.settle_with(guard, |sim, signal, pin| sim.set(signal, inputs[pin]))
    }

    fn commit(&mut self, edges: &Edges<'_>) -> Result<()> {
        self.commit_edges(edges)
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
