//! Wire an elaborated logic crossing in the in-process solver. Resolve the
//! manifest domain to its VDD and VSS nodes and take the model from
//! `InsertedConnectModule::logic_model`. Install a [`LogicPin`] per driven bit
//! before building the circuit, and a [`receiver`] for each sensed scalar slot. A
//! bidirectional pin uses both on the same pad. After creating the simulator,
//! register the input pins on [`ConnectModuleBridge::bind_pin`] and pass the
//! bridge to the host. Slots and self-excluded HDL observations retain their
//! original numbering. Dedicated Norton-value ports can share this bridge.
//!
use std::collections::BTreeSet;
use zams_api::*;
use zams_solve::{
    benchmarks::VpiSolverAdapter, AnalogSolverBridge, BridgeCheckpoint, Circuit, CircuitBuilder,
    Logic, Node, SsE2l, SsL2e, Threshold,
};
use zams_vams::connect::{LogicConnectModule, RailDrive};

/// One physical pad, with independently stamped pull-up and pull-down branches.
/// Each branch therefore follows its own supply node at every solver iterate.
#[derive(Clone, Copy, Debug)]
pub struct LogicPin {
    up: usize,
    down: usize,
}

impl LogicPin {
    /// The template supplies the pad, rail nodes, coupling, slew and PDN group.
    pub fn insert(
        builder: &mut CircuitBuilder,
        model: LogicConnectModule,
        mut template: SsL2e,
        initial: RailDrive,
    ) -> Self {
        let mut up = template.clone();
        up.resistance = model.rhi;
        // Start the upper leg fully off. Only the lower leg owns Z leakage.
        let (pull_up, pull_down, state) = leg_controls(initial);
        let initial_time = -template
            .transition
            .max(template.trise.unwrap_or(0.))
            .max(template.tfall.unwrap_or(0.));
        up.drive(initial_time, Logic::High, 0, pull_up);
        template.resistance = model.rlo;
        template.rz = model.rz;
        template.drive(initial_time, state, pull_down, 0);
        Self {
            up: builder.l2e(up),
            down: builder.l2e(template),
        }
    }

    pub fn drive(self, circuit: &mut Circuit, time: f64, drive: RailDrive) {
        let (up, down, state) = leg_controls(drive);
        circuit.driver_mut(self.up).drive(time, Logic::High, 0, up);
        circuit.driver_mut(self.down).drive(time, state, down, 0);
    }
}

fn leg_controls(drive: RailDrive) -> (u8, u8, Logic) {
    match drive {
        RailDrive::Released => (0, 0, Logic::Z),
        RailDrive::Driven { up, down } => (up, down, Logic::Low),
    }
}

/// Instantiate the solver's crossing detector with thresholds on the live rails.
pub fn receiver(
    model: LogicConnectModule,
    nodes: [Node; 3],
    part: u32,
    slot: u32,
    driver: AmsDriverHandle,
) -> SsE2l {
    let [vdd, pad, vss] = nodes;
    SsE2l::new(
        pad,
        Threshold::Ratio {
            vdd,
            vss,
            low: model.low_ratio,
            high: model.high_ratio,
        },
        part,
        slot,
        driver,
    )
}

/// Keep the host ABI and its publication identity intact. On registered input
/// slots each HDL bit i becomes two internal driver controls at 2*i and 2*i+1.
/// Both edits reach the solver in the same settle and rollback record.
pub struct ConnectModuleBridge {
    timeline: VpiSolverAdapter,
    slots: BTreeSet<u32>,
}

impl ConnectModuleBridge {
    pub fn new(solver: AnalogSolverBridge) -> Self {
        let mut producers = solver.producers().to_vec();
        if !producers.contains(&0) {
            producers.push(0);
        }
        Self {
            timeline: VpiSolverAdapter::new(solver, producers),
            slots: BTreeSet::new(),
        }
    }

    pub fn solver(&self) -> &AnalogSolverBridge {
        self.timeline.bridge()
    }

    pub fn solver_mut(&mut self) -> &mut AnalogSolverBridge {
        self.timeline.bridge_mut()
    }

    /// Collect observations from all configured producers regenerated while landing on a drive.
    pub fn drain_settled(&mut self, at: PhysTime) -> Result<Vec<AmsBoundaryEvent>, AmsError> {
        self.timeline.step_to(at)
    }

    /// Capture the solver state at a sealed boundary.
    pub fn checkpoint(&self) -> Result<BridgeCheckpoint, AmsError> {
        self.solver().checkpoint()
    }

    /// Restore into a bridge configured with the same circuit and pin bindings.
    pub fn restore_checkpoint(&mut self, checkpoint: &BridgeCheckpoint) -> Result<(), AmsError> {
        self.solver_mut().restore_checkpoint(checkpoint)
    }

    /// Stream the primary analog partition's committed endpoints in time order.
    pub fn seal_with_mesh(
        &mut self,
        at: PhysTime,
        nodes: &[Node],
        visit: impl FnMut(PhysTime, &[f64]),
    ) -> Result<(), AmsError> {
        self.solver_mut().seal_with_mesh(at, 0, nodes, visit)
    }

    /// Register all pins on a slot here, including each bit of a packed bus.
    pub fn bind_pin(&mut self, slot: u32, bit: u32, pin: LogicPin) -> Result<(), AmsError> {
        self.bind_group_pin(0, slot, bit, pin)
    }

    pub fn bind_group_pin(
        &mut self,
        group: usize,
        slot: u32,
        bit: u32,
        pin: LogicPin,
    ) -> Result<(), AmsError> {
        let up = bit
            .checked_mul(2)
            .filter(|i| *i < u32::MAX - 1)
            .ok_or_else(|| AmsError::ProtocolViolation("dual-rail bit index overflow".into()))?;
        // The two indices are consecutive. Validate the higher one first so a
        // pin from an incompatible circuit cannot register just its upper leg.
        self.solver_mut()
            .bind_group_bus_input(group, slot, up + 1, pin.down)?;
        self.solver_mut()
            .bind_group_bus_input(group, slot, up, pin.up)?;
        self.slots.insert(slot);
        Ok(())
    }

    /// Only known scalar outputs can supply an open-loop operating point.
    pub fn initialize_logic_dc(
        &mut self,
        changes: &[BoundaryChange],
        mut open_loop: bool,
    ) -> Result<Vec<u32>, AmsError> {
        let mut controls = Vec::new();
        for change in changes {
            if self.slots.contains(&change.slot) {
                open_loop &= Logic::from_value(&change.value)? != Logic::X;
                controls.push(Self::controls(change)?);
            }
        }
        self.solver_mut().initialize_logic_dc(&controls, open_loop)
    }

    fn controls(change: &BoundaryChange) -> Result<BoundaryChange, AmsError> {
        let invalid = || {
            AmsError::ProtocolViolation(format!(
                "invalid packed logic on dual-rail slot {}",
                change.slot
            ))
        };
        let AmsValue::Logic { width, val, xz } = &change.value else {
            return Err(invalid());
        };
        let bits = width
            .checked_mul(2)
            .filter(|w| *w > 0)
            .ok_or_else(invalid)?;
        let words = width.div_ceil(64) as usize;
        if val.len() < words || xz.len() < words {
            return Err(invalid());
        }
        let mut levels = vec![0; bits.div_ceil(64) as usize];
        let mut unknown = vec![0; levels.len()];
        let mut strength = Vec::with_capacity(bits as usize);
        let mut forced_bits = if change.forced_bits.is_empty() {
            vec![]
        } else {
            vec![0; levels.len()]
        };
        for bit in 0..*width as usize {
            let mask = 1 << (bit % 64);
            let drive = RailDrive::from_bit(
                val[bit / 64] & mask != 0,
                xz[bit / 64] & mask != 0,
                change.strength.get(bit).copied().unwrap_or((6, 6)),
            );
            let word = bit / 32;
            let high = 1 << (2 * (bit % 32));
            levels[word] |= high;
            if change
                .forced_bits
                .get(bit / 64)
                .is_some_and(|v| v & mask != 0)
            {
                forced_bits[word] |= high | (high << 1);
            }
            let (up, down, state) = leg_controls(drive);
            if state == Logic::Z {
                levels[word] |= high << 1;
                unknown[word] |= high << 1;
            }
            strength.extend([(0, up as i8), (down as i8, 0)]);
        }
        // The host has already applied force/self-exclusion to value and strength.
        Ok(BoundaryChange {
            slot: change.slot,
            value: AmsValue::Logic {
                width: bits,
                val: levels,
                xz: unknown,
            },
            strength,
            forced_bits,
        })
    }
}

impl AmsBridge for ConnectModuleBridge {
    fn open(&mut self, k: SvTick) -> Result<Vec<AmsBoundaryEvent>, AmsError> {
        self.solver_mut().open(k)
    }
    fn settle(
        &mut self,
        phi: PhysTime,
        generation: u64,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>, AmsError> {
        if !changes.iter().any(|c| self.slots.contains(&c.slot)) {
            return self.solver_mut().settle(phi, generation, changes);
        }
        let controls = changes
            .iter()
            .map(|c| {
                if self.slots.contains(&c.slot) {
                    Self::controls(c)
                } else {
                    Ok(c.clone())
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        self.solver_mut().settle(phi, generation, &controls)
    }
    fn invalidate(&mut self, g: u64, slots: &[u32]) -> Result<(), AmsError> {
        self.solver_mut().invalidate(g, slots)
    }
    fn certify(
        &mut self,
        phi: PhysTime,
        upper: PhysTime,
        g: u64,
        parts: &[u32],
    ) -> Result<Certification, AmsError> {
        self.solver_mut().certify(phi, upper, g, parts)
    }
    fn seal(&mut self, k: SvTick, phi: PhysTime) -> Result<(), AmsError> {
        self.solver_mut().seal(k, phi)
    }
    fn negotiate(&mut self, digital: Option<SvTick>, g: u64) -> Result<Certification, AmsError> {
        self.solver_mut().negotiate(digital, g)
    }
}
