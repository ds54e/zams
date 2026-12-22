mod design;

use std::process::ExitCode;
use veryl_simulator::ir::{Event, Value, VarId};
use veryl_simulator::{output_buffer, Simulator, IR_WALK_STACK_BYTES};
use zams_cosim_runner_core::{
    run_dual_stdio, DigitalBackend, Direction, Edges, Logic, LogicVector, Port, Result,
    TypedBackend,
};

enum Trigger {
    Rising,
    Falling,
    AsyncReset {
        active_high: bool,
        clocks: std::result::Result<Vec<Event>, String>,
    },
}

struct Input {
    index: usize,
    id: VarId,
    trigger: Option<Trigger>,
    four_state: bool,
}

impl Input {
    fn event(&self) -> Option<Event> {
        match self.trigger {
            Some(Trigger::Rising | Trigger::Falling) => Some(Event::clock(self.id)),
            Some(Trigger::AsyncReset { .. }) => Some(Event::reset(self.id)),
            None => None,
        }
    }

    fn triggered(&self, edges: &Edges<'_>) -> bool {
        match self.trigger {
            Some(Trigger::Rising) => edges.rising(self.index),
            Some(Trigger::Falling) => edges.falling(self.index),
            Some(Trigger::AsyncReset { active_high, .. }) => {
                edges.async_reset(self.index, active_high)
            }
            None => false,
        }
    }
}

struct VerylBackend {
    identity: String,
    ports: Vec<Port>,
    inputs: Vec<Input>,
    simulator: Simulator,
    outputs: Vec<(u64, u64)>,
    events: Vec<Event>,
}

impl VerylBackend {
    fn snapshot(&mut self) -> Result<()> {
        self.simulator.ensure_comb_updated();
        self.check_status()?;

        // Simulator::get requires mutable access. Snapshot each settled word,
        // leaving the core to reject unknowns only when it samples that word.
        for (index, port) in self.ports.iter().enumerate() {
            if port.direction == Direction::Output {
                let value = self
                    .simulator
                    .get(&port.name)
                    .ok_or_else(|| format!("missing Veryl output {}", port.name))?;
                self.outputs[index] = match value {
                    Value::U64(v) => (v.payload, v.mask_xz),
                    _ => return Err(format!("oversize Veryl output {}", port.name).into()),
                };
            }
        }
        Ok(())
    }

    fn check_status(&mut self) -> Result<()> {
        // Keep HDL display statements off the protocol stream.
        output_buffer::truncate_to(0);
        let status = &mut self.simulator.status;
        if let Some(message) = status.take_failure() {
            return Err(format!("Veryl simulation failed: {message}").into());
        }
        status.latch();
        if status.stop_requested() {
            return Err("Veryl simulation stopped".into());
        }
        Ok(())
    }
}

impl DigitalBackend for VerylBackend {
    fn design_id(&self) -> &str {
        &self.identity
    }

    fn ports(&self) -> &[Port] {
        &self.ports
    }

    fn settle(&mut self, inputs: &[u64]) -> Result<()> {
        for input in &self.inputs {
            let width = self.ports[input.index].width as usize;
            let value = Value::new(inputs[input.index], width, false);
            self.simulator.set_var_by_id(&input.id, value);
        }
        self.snapshot()
    }

    fn commit(&mut self, edges: &Edges<'_>) -> Result<()> {
        self.events.clear();
        for input in &self.inputs {
            if let Some(Trigger::AsyncReset {
                active_high,
                ref clocks,
            }) = input.trigger
            {
                if edges.unknown(input.index) {
                    // A masked assertion wakes the FF, but if_reset is
                    // false. The simulator's reset event contains only the
                    // asserted arm. Use the clock body with reset inactive.
                    self.simulator
                        .set_var_by_id(&input.id, Value::new(u64::from(!active_high), 1, false));
                    if input.triggered(edges) {
                        let clocks = clocks.as_ref().map_err(|reason| {
                            format!(
                                "unsupported X/Z edge on asynchronous reset {}: {reason}",
                                self.ports[input.index].name
                            )
                        })?;
                        for clock in clocks {
                            if !self.events.contains(clock) {
                                self.events.push(clock.clone());
                            }
                        }
                    }
                    continue;
                }
            }
            if input.triggered(edges) {
                let event = input.event().unwrap();
                if !self.events.contains(&event) {
                    self.events.push(event);
                }
            }
        }
        // Clock handlers sample the settled reset level. Assertion events
        // also reach domains with no clock edge. All share one NBA commit.
        if !self.events.is_empty() {
            self.simulator.step_events(&self.events, &[]);
            self.check_status()?;
        }
        Ok(())
    }

    fn output(&self, port: usize) -> Result<Logic> {
        let (payload, mask) = self.outputs[port];
        Ok(if mask == 0 {
            Logic::Value(payload)
        } else if mask & !payload != 0 {
            Logic::X
        } else {
            Logic::Z
        })
    }
}

impl TypedBackend for VerylBackend {
    fn settle_typed(
        &mut self,
        levels: &[LogicVector],
        previous: Option<&[LogicVector]>,
    ) -> Result<()> {
        for input in &self.inputs {
            let pin = input.index;
            let (a, b) = levels[pin].planes();
            if b[0] != 0 && !input.four_state {
                // X history precedes the first delivery. A two-state pin
                // has no physical X representation. Every delivered value
                // is checked at the pre-commit settle.
                if previous.is_none() {
                    continue;
                }
                return Err(format!("X/Z on two-state input {}", self.ports[pin].name).into());
            }
            // Veryl represents masked X with payload 0 and masked Z with 1.
            let value = Value::from_u128(
                (a[0] ^ b[0]).into(),
                b[0].into(),
                levels[pin].width() as usize,
                false,
            );
            self.simulator.set_var_by_id(&input.id, value);
        }
        self.snapshot()
    }

    fn output_typed(&self, pin: usize) -> Result<LogicVector> {
        let (payload, mask) = self.outputs[pin];
        LogicVector::from_veryl(self.ports[pin].width, vec![payload], vec![mask])
    }
}

fn main() -> ExitCode {
    // Veryl's recursive IR walkers need more stack for nested designs.
    let runner = std::thread::Builder::new()
        .stack_size(IR_WALK_STACK_BYTES)
        .spawn(|| {
            output_buffer::enable();
            run_dual_stdio(|design, _| design::load(design)).map_err(|e| e.to_string())
        });
    let result = runner.map_err(|e| e.to_string()).and_then(|thread| {
        thread
            .join()
            .map_err(|_| "Veryl runner panicked".to_string())?
    });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("veryl-cosim: {error}");
            ExitCode::FAILURE
        }
    }
}
