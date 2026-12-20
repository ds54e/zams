//! Zero-delay Celox peer. The shared harness owns the wire protocol, input
//! history and the validated DRIVE journal, including fresh loads on restore.
mod sources;

use celox::{
    AddrLookupError, DomainKind, Edge, EventHandle, InterpBackend, PortTypeKind, RuntimeEvent,
    Severity, SignalRef, SimBackend, Simulator, VariableKind,
};
use std::process::ExitCode;
use zams_cosim_runner_core::{
    run_stdio, Design, DigitalBackend, Direction, Edges, Logic, Port, Result,
};

type Event = <InterpBackend as SimBackend>::Event;

struct Trigger {
    pin: usize,
    event: Event,
    async_low: bool,
}

struct Celox {
    id: String,
    sim: Simulator<InterpBackend>,
    ports: Vec<Port>,
    signals: Vec<SignalRef>,
    triggers: Vec<Trigger>,
    moves: Vec<(Event, Edge)>,
}

impl Celox {
    fn load(design: &Design) -> Result<Self> {
        let (sim, id) = sources::compile(design)?;
        let mut ports = Vec::new();
        let mut signals = Vec::new();
        let mut triggers = Vec::new();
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
                    Err(AddrLookupError::NotAnEvent { .. }) => (),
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
        // The bridge only delivers edges on top-level inputs. Include hidden
        // events in this check, even when Celox has no name for the domain.
        if let Some(id) = top_triggers.iter().position(|&driven| !driven) {
            let name = sim
                .named_events()
                .into_iter()
                .find(|event| event.id == id)
                .map_or_else(|| format!("event #{id}"), |event| event.name);
            return Err(format!(
                "unsupported internal clock/reset domain {name} (expected a top-level input)"
            )
            .into());
        }
        Ok(Self {
            id,
            sim,
            ports,
            signals,
            triggers,
            moves: Vec::new(),
        })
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

impl DigitalBackend for Celox {
    fn design_id(&self) -> &str {
        &self.id
    }

    fn ports(&self) -> &[Port] {
        &self.ports
    }

    fn settle(&mut self, inputs: &[u64]) -> Result<()> {
        for (pin, port) in self.ports.iter().enumerate() {
            if port.direction == Direction::Input {
                self.sim.set(self.signals[pin], inputs[pin]);
            }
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

fn main() -> ExitCode {
    match run_stdio(Celox::load) {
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
