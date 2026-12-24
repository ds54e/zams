mod design;

use std::process::ExitCode;
use veryl_simulator::ir::{Event, Value, VarId};
use veryl_simulator::{output_buffer, Simulator, IR_WALK_STACK_BYTES};
use zams_cosim_runner_core::{
    run_stdio, DigitalBackend, Direction, Edges, Logic, LogicVector, Port, PortValue, Resolution,
    Result, TypedBackend,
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
    instance_arrays: std::collections::HashSet<String>,
    identity: String,
    ports: Vec<Port>,
    inputs: Vec<Input>,
    simulator: Simulator,
    outputs: Vec<LogicVector>,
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
                let n = port.width.div_ceil(64) as usize * 8;
                let mut a = vec![0; n];
                let mut b = vec![0; n];
                value.write_payload_to_bytes(&mut a);
                value.write_mask_xz_to_bytes(&mut b);
                let plane = |bytes: &[u8]| {
                    bytes
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|word| u64::from_le_bytes(*word))
                        .collect()
                };
                self.outputs[index] = LogicVector::from_veryl(port.width, plane(&a), plane(&b))?;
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
        let (a, b) = self.outputs[port].planes();
        let (payload, mask) = (a[0] ^ b[0], b[0]);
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
    fn resolve(&self, path: &str) -> Resolution {
        // get_var unwraps VarPath and silently picks the first array element or match.
        fn collect(
            module: &veryl_simulator::ir::ModuleVariables,
            path: &str,
            found: &mut Vec<Resolution>,
        ) {
            if let Some((head, tail)) = path.split_once('.') {
                for child in module.children() {
                    if child.name.to_string() == head {
                        collect(&child, tail, found);
                    }
                }
            }
            for var in module
                .variables
                .values()
                .filter(|v| v.path.to_string() == path)
            {
                found.push(Resolution {
                    status: if var.r#type.is_array() || var.current_values.len() != 1 {
                        3
                    } else if var.width == 0 || var.r#type.is_string() {
                        4
                    } else {
                        0
                    },
                    kind: b'L',
                    width: var.width as u32,
                });
            }
        }
        if path
            .match_indices('.')
            .any(|(i, _)| self.instance_arrays.contains(&path[..=i]))
        {
            return Resolution {
                status: 2,
                kind: b'L',
                width: 0,
            };
        }
        let mut found = Vec::new();
        if path
            .split('.')
            .all(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'))
        {
            collect(&self.simulator.ir.module_variables, path, &mut found);
        }
        if found.len() == 1 {
            return found.pop().unwrap();
        }
        Resolution {
            status: if found.is_empty() { 1 } else { 2 },
            kind: b'L',
            width: 0,
        }
    }
    fn observe(&mut self, path: &str) -> Result<PortValue> {
        let r = self.resolve(path);
        if r.status != 0 {
            return Err("invalid Veryl observation".into());
        }
        let v = self.simulator.get_var(path).ok_or("missing Veryl signal")?;
        let mut a = vec![0; r.width.div_ceil(64) as usize * 8];
        let mut b = a.clone();
        v.write_payload_to_bytes(&mut a);
        v.write_mask_xz_to_bytes(&mut b);
        let plane = |x: &[u8]| {
            x.as_chunks::<8>()
                .0
                .iter()
                .map(|w| u64::from_le_bytes(*w))
                .collect()
        };
        Ok(PortValue::Logic(LogicVector::from_veryl(
            r.width,
            plane(&a),
            plane(&b),
        )?))
    }
    fn settle_typed(
        &mut self,
        levels: &[LogicVector],
        previous: Option<&[LogicVector]>,
    ) -> Result<()> {
        for input in &self.inputs {
            let pin = input.index;
            let (a, b) = levels[pin].planes();
            if b.iter().any(|w| *w != 0) && !input.four_state {
                // X history precedes the first delivery. A two-state pin
                // has no physical X representation. Every delivered value
                // is checked at the pre-commit settle.
                if previous.is_none() {
                    continue;
                }
                return Err(format!("X/Z on two-state input {}", self.ports[pin].name).into());
            }
            // Veryl represents masked X with payload 0 and masked Z with 1.
            let value = Value::from_le_bytes(
                &a.iter()
                    .zip(b)
                    .flat_map(|(x, y)| (x ^ y).to_le_bytes())
                    .collect::<Vec<_>>(),
                &b.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>(),
                levels[pin].width() as usize,
                false,
            );
            self.simulator.set_var_by_id(&input.id, value);
        }
        self.snapshot()
    }

    fn output_typed(&self, pin: usize) -> Result<LogicVector> {
        Ok(self.outputs[pin].clone())
    }
}

fn main() -> ExitCode {
    // Veryl's recursive IR walkers need more stack for nested designs.
    let runner = std::thread::Builder::new()
        .stack_size(IR_WALK_STACK_BYTES)
        .spawn(|| {
            output_buffer::enable();
            run_stdio(design::load).map_err(|e| e.to_string())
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
