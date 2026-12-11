//! A trie of concrete physical drive histories for one fixed experiment.
//! Digital executions start at the root. Each node caches the free evolution
//! with its inputs held, including guard crossings and accepted mesh points.
use super::*;
use std::collections::BTreeSet;

struct Node {
    evolution: Evolution,
    left_limits: BTreeMap<PhysTime, PortableCheckpoint>,
    initial: Vec<Logic>,
    children: BTreeMap<Vec<u8>, usize>,
}

pub struct WorldTree {
    analog: ReplayBridge,
    nodes: Vec<Node>,
    complete: BTreeSet<usize>,
}

/// A fresh digital execution with private pin state and one E2L tick policy.
pub struct World<'a> {
    tree: &'a mut WorldTree,
    node: usize,
    tick: SvTick,
    pins: Vec<Option<bool>>,
    policy: A2dTick,
}

impl WorldTree {
    pub fn new(mut analog: ReplayBridge) -> Result<Self> {
        if analog.finished || analog.segments.len() != 1 || analog.steps != 0 || analog.replaying {
            return Err(error("world tree requires a fresh replay bridge"));
        }
        let root = analog.segments.pop().unwrap();
        analog.sim.resume(&root.evolution.state)?;
        let initial = analog.sim.guards.iter().map(SsE2l::state).collect();
        let mut slots = BTreeSet::new();
        if !analog.sim.guards.iter().all(|g| slots.insert(g.slot)) {
            return Err(error("symbolic samples require distinct guard slots"));
        }
        Ok(Self {
            analog: analog.cold(),
            nodes: vec![Node {
                evolution: root.evolution,
                left_limits: BTreeMap::new(),
                initial,
                children: BTreeMap::new(),
            }],
            complete: BTreeSet::new(),
        })
    }

    pub fn begin(&mut self, policy: A2dTick) -> World<'_> {
        World {
            pins: vec![None; self.analog.drivers.len()],
            tree: self,
            node: 0,
            tick: SvTick(0),
            policy,
        }
    }

    pub fn analog_worlds(&self) -> usize {
        self.complete.len()
    }
    /// Numerical endpoint of a completed drive history. The trajectory digest
    /// includes accepted solver steps, and each solution word retains its bits.
    pub fn endpoint(&self, id: usize) -> Option<Endpoint> {
        if !self.complete.contains(&id) {
            return None;
        }
        let state = self.nodes[id].evolution.head();
        Some(Endpoint {
            trajectory_hash: state.trajectory_hash(),
            voltage_bits: state.x().iter().map(|v| v.to_bits()).collect(),
        })
    }

    pub fn analog_steps(&self) -> u64 {
        self.analog.analog_steps()
    }

    // Return true when the worker was advanced, so a drive can immediately
    // reuse its left mesh point if the last accepted step overshot the anchor.
    fn extend(&mut self, node: usize, through: PhysTime) -> Result<bool> {
        let a = &mut self.analog;
        let s = &mut self.nodes[node].evolution;
        let goal = a.time(through);
        if s.head().time() >= goal {
            return Ok(false);
        }
        a.sim.resume(s.head())?;
        // A failed step may have left publications beyond the last checkpoint.
        s.flight
            .truncate(s.marks.last().map_or(0, |mark| mark.publications));
        a.flight.clear();
        let grid = a.time(a.stop) / 64.;
        while a.sim.time < goal {
            a.step()?;
            s.flight.append(&mut a.flight);
            if a.sim.time >= goal
                || a.steps.is_multiple_of(128)
                || a.sim.time - s.head().time() >= grid
            {
                s.mark(&a.sim, s.flight.len())?;
            }
        }
        Ok(true)
    }

    fn restore_left(&mut self, parent: usize, at: PhysTime) -> Result<()> {
        if let Some(state) = self.nodes[parent].left_limits.get(&at) {
            self.analog.sim.resume(state)?;
        } else {
            let advanced = self.extend(parent, at)?;
            let s = &self.nodes[parent].evolution;
            let a = &mut self.analog;
            if !advanced {
                let state = s.mark_before(a.time(at)).map_or(&s.state, |m| &m.state);
                a.sim.resume(state)?;
                a.left = None;
                a.advance(at)?;
            }
            a.input_state(at)?;
            self.nodes[parent]
                .left_limits
                .insert(at, a.sim.checkpoint(&[])?);
        }
        Ok(())
    }

    fn drive(&mut self, parent: usize, at: PhysTime, changes: &[BoundaryChange]) -> Result<usize> {
        let mut key = PhysKey::default();
        key.push_batch(at, changes);
        if let Some(&id) = self.nodes[parent].children.get(key.as_bytes()) {
            return Ok(id);
        }
        self.restore_left(parent, at)?;
        let a = &mut self.analog;
        let drives = a.drives(changes)?;
        let bytes = key.as_bytes().to_vec();
        a.apply_input(at, key, drives)?;
        let id = self.nodes.len();
        self.nodes[parent].children.insert(bytes, id);
        self.nodes.push(Node {
            initial: a.sim.guards.iter().map(SsE2l::state).collect(),
            children: BTreeMap::new(),
            evolution: Evolution::new(a.anchor.clone()),
            left_limits: BTreeMap::new(),
        });
        Ok(id)
    }
}

impl World<'_> {
    /// Apply a concrete drive at the tick anchor, then sample the selected guard.
    /// For that sample, inputs are held to the exclusive upper edge of the slot.
    /// A subsequent same-tick feedback drive forks from the physical anchor.
    pub fn exchange(&mut self, tick: SvTick, pins: &[bool], guard: usize) -> Result<Logic> {
        let at = PhysTime::at(tick);
        if tick < self.tick || at > self.tree.analog.stop || pins.len() != self.pins.len() {
            return Err(error("invalid symbolic exchange time or pin width"));
        }
        let g = self
            .tree
            .analog
            .sim
            .guards
            .get(guard)
            .ok_or_else(|| error("unknown sample guard"))?;
        let slot = g.slot;
        let changes: Vec<_> = self
            .pins
            .iter()
            .zip(pins)
            .enumerate()
            .filter(|(_, (old, bit))| **old != Some(**bit))
            .map(|(i, (_, &bit))| BoundaryChange {
                slot: i as u32,
                value: if bit { Logic::High } else { Logic::Low }.value(),
                strength: vec![(-6, 6)],
                forced_bits: vec![],
            })
            .collect();
        if !changes.is_empty() {
            self.node = self.tree.drive(self.node, at, &changes)?;
            for (old, &bit) in self.pins.iter_mut().zip(pins) {
                *old = Some(bit);
            }
        }
        self.tick = tick;
        // Fixed-point exclusive edge. Saturation also covers the final u64 tick.
        let width = match self.policy {
            A2dTick::Nearest => HALF_TICK,
            A2dTick::Floor => ONE_TICK,
        };
        let last = PhysTime(at.0.saturating_add(width - 1)).min(self.tree.analog.stop);
        // Both projections read a single held-input flight. Cache the wider
        // slot even on a nearest-first visit, including same-tick feedback.
        let horizon = PhysTime(at.0 | (ONE_TICK - 1)).min(self.tree.analog.stop);
        self.tree.extend(self.node, horizon)?;
        let node = &self.tree.nodes[self.node];
        let n = node.evolution.flight.partition_point(|e| e.at <= last);
        match node.evolution.flight[..n]
            .iter()
            .rev()
            .find(|e| e.slot == slot)
        {
            Some(e) => Logic::from_value(&e.drive.value),
            None => Ok(node.initial[guard]),
        }
    }

    /// The ID identifies the entire timed L2E history within this tree.
    pub fn finish(self) -> Result<usize> {
        self.tree.extend(self.node, self.tree.analog.stop)?;
        self.tree.complete.insert(self.node);
        Ok(self.node)
    }
}
