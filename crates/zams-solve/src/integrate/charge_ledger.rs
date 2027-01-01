//! Independent-source charge, in coulombs. Only the commit path advances
//! these integrals. In particular no charge is stamped into the DAE.
use super::{gear_coefficients, Circuit, DenseStep, Method, Node, Simulator, GAMMA};
use crate::disk_io::{invalid, Decoder, Encoder};
use crate::{circuit::compensated_sum, GROUND};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// One independent source in circuit insertion order. Current is positive
/// into the non-ground terminal. For a floating pair it is positive into
/// the voltage source's positive pin or the current source's receiving pin.
#[derive(Clone, Debug, PartialEq)]
pub struct SourceCharge {
    pub name: Option<Arc<str>>,
    /// Current unknown of a voltage source. A prescribed current has none.
    pub branch: Option<Node>,
    /// Injection and return nodes in the positive direction of this reading.
    pub terminals: [Node; 2],
    /// Cumulative delivered charge and most recent accepted increment, in C.
    pub charge: f64,
    pub increment: f64,
    index: usize,
    sign: f64,
    compensation: f64,
}

/// Accepted charge balance. Clones share their source table until the next step.
#[derive(Clone, Debug, PartialEq)]
pub struct SourceChargeLedger {
    pub steps: u64,
    pub sources: Arc<[SourceCharge]>,
    /// Net electrical nodal charge at the origin and current right limit, in C.
    pub initial_charge: f64,
    pub stored_charge: f64,
    /// An ideal voltage loop made impulse currents indeterminate. The
    /// reported integrals omit those impulses for the rest of this ledger.
    pub unresolved_impulse: bool,
}

#[derive(Debug, Default)]
pub(super) struct SourceScratch {
    pub currents: Vec<[f64; 3]>,
    window: Option<Box<SourceChargeWindow>>,
}

/// A fine window has a speculative prefix. Replay its accepted increments
/// from the live predecessor. Only an initial run of Gear steps depends on
/// the preceding increment, so retain the forcing for those steps instead.
#[derive(Debug, Default)]
pub(crate) struct SourceChargeWindow {
    steps: usize,
    gear: Vec<GearStep>,
    increments: Vec<f64>,
    initial_charge: Option<f64>,
    unresolved_impulse: bool,
}

#[derive(Debug)]
struct GearStep {
    coefficients: (f64, f64),
    // Endpoint current and any impulse from the zero-time projection.
    samples: Vec<[f64; 2]>,
}

impl SourceChargeWindow {
    pub(crate) fn append(&self, ledger: &mut SourceChargeLedger) {
        let sources = Arc::make_mut(&mut ledger.sources);
        for step in &self.gear {
            let (k, back) = step.coefficients;
            for (src, &[end, impulse]) in sources.iter_mut().zip(&step.samples) {
                src.increment = (end + back * src.increment) / k + impulse;
                src.accumulate();
            }
        }
        for step in self.increments.chunks_exact(sources.len().max(1)) {
            for (src, &increment) in sources.iter_mut().zip(step) {
                src.increment = increment;
                src.accumulate();
            }
        }
        // A window starting at DC can activate a modal layout.
        if let Some(dc) = self.initial_charge {
            ledger.initial_charge = dc;
        }
        ledger.steps += self.steps as u64;
        ledger.unresolved_impulse |= self.unresolved_impulse;
    }
}

impl Simulator {
    pub(crate) fn record_source_window<T>(
        &mut self,
        run: impl FnOnce(&mut Self) -> crate::Result<T>,
    ) -> crate::Result<(T, SourceChargeWindow)> {
        self.scratch.source.window = Some(Box::default());
        let result = run(self);
        let window = self
            .scratch
            .source
            .window
            .take()
            .ok_or_else(|| crate::error("lost source charge window"))?;
        Ok((result?, *window))
    }

    pub(crate) fn install_source_prefix(&mut self, mut prefix: SourceChargeLedger) {
        prefix.stored_charge = self.source_charge.stored_charge;
        self.source_charge = prefix;
    }

    /// Observe the accepted trajectory without changing the solver or LTE policy.
    pub fn source_charge_ledger(&self) -> &SourceChargeLedger {
        &self.source_charge
    }
}

impl SourceChargeLedger {
    pub fn get(&self, name: &str) -> Option<&SourceCharge> {
        self.sources.iter().find(|s| {
            s.name
                .as_deref()
                .is_some_and(|n| n.eq_ignore_ascii_case(name))
        })
    }

    /// Floating sources redistribute charge but inject zero net charge.
    pub fn delivered(&self) -> f64 {
        compensated_sum(
            self.sources
                .iter()
                .filter(|s| s.terminals[0] != GROUND && s.terminals[1] == GROUND)
                .map(|s| s.charge),
        )
    }

    pub fn stored_change(&self) -> f64 {
        self.stored_charge - self.initial_charge
    }

    /// Net source delivery less the change in stored charge, in C. This
    /// includes charge leaving through other paths to ground (e.g. a load
    /// resistor). It measures conservation directly for a closed return
    /// when [Self::unresolved_impulse] is false.
    pub fn residual(&self) -> f64 {
        self.delivered() - self.stored_change()
    }

    pub(super) fn new(c: &Circuit, q: &[f64]) -> Self {
        let initial_charge = c.net_electrical_charge(q);
        let sources = c.charge_sources().collect();
        Self {
            steps: 0,
            sources,
            initial_charge,
            stored_charge: initial_charge,
            unresolved_impulse: false,
        }
    }

    // Circuit sizes fit below the top bit. Leave the original encoding
    // intact for every ledger with fully determined branch currents.
    const UNRESOLVED: u64 = 1 << 63;

    // Metadata is reconstructed from the destination circuit. Only the
    // compensated integral, Gear history and reference charge cross the wire.
    pub(super) fn encode(&self, w: &mut Encoder) {
        w.word(self.steps);
        w.float(self.initial_charge);
        let flag = if self.unresolved_impulse {
            Self::UNRESOLVED
        } else {
            0
        };
        w.word(self.sources.len() as u64 | flag);
        for src in self.sources.iter() {
            w.float(src.charge);
            w.float(src.compensation);
            w.float(src.increment);
        }
    }

    pub(super) fn decode(&mut self, r: &mut Decoder) -> crate::Result<()> {
        self.steps = r.word()?;
        self.initial_charge = r.finite()?;
        let count = r.word()?;
        self.unresolved_impulse = count & Self::UNRESOLVED != 0;
        if self.steps == 0
            || self.steps == u64::MAX
            || count & !Self::UNRESOLVED != self.sources.len() as u64
        {
            return Err(invalid());
        }
        for src in Arc::make_mut(&mut self.sources) {
            src.charge = r.finite()?;
            src.compensation = r.finite()?;
            src.increment = r.finite()?;
        }
        Ok(())
    }

    // A left landing restarts integration. Replay the impulse in order,
    // without advancing the step count or reusing the last finite increment.
    pub(super) fn commit_impulse(
        &mut self,
        c: &Circuit,
        scratch: &mut SourceScratch,
        left: &[f64],
        right: &[f64],
    ) {
        let sources = Arc::make_mut(&mut self.sources);
        for src in sources.iter_mut() {
            src.increment = 0.;
        }
        let unresolved = !Self::add_impulses(c, sources, left, right, None);
        self.unresolved_impulse |= unresolved;
        if let Some(window) = &mut scratch.window {
            window.unresolved_impulse |= unresolved;
            window
                .increments
                .extend(sources.iter().map(|src| src.increment));
        }
        for src in sources {
            src.accumulate();
        }
        self.stored_charge = c.net_electrical_charge(right);
    }

    pub(super) fn commit(
        &mut self,
        step: &DenseStep,
        previous_h: f64,
        c: &Circuit,
        scratch: &mut SourceScratch,
        stored: f64,
        jump: Option<(&[f64], &[f64])>,
    ) {
        let h = step.end - step.start;
        let sources = Arc::make_mut(&mut self.sources);
        let mut gear = scratch
            .window
            .as_ref()
            .filter(|w| step.method == Method::Gear2 && w.increments.is_empty())
            .map(|_| GearStep {
                coefficients: gear_coefficients(h, previous_h),
                samples: Vec::with_capacity(sources.len()),
            });
        let mut captured = scratch.currents.drain(..);
        for src in sources.iter_mut() {
            let [start, stage, end] = captured.next().unwrap_or_else(|| {
                src.currents(
                    [c, c],
                    step.start..step.end,
                    step.method,
                    [&step.first, &step.stage, &step.last],
                )
            });
            if let Some(record) = &mut gear {
                record.samples.push([end, 0.]);
            }
            src.increment = match step.method {
                Method::BackwardEuler => h * end,
                Method::SpiceTrap | Method::Trapezoidal => (h / 2.) * (start + end),
                Method::TrBdf2 => {
                    // Fold the TR subinterval into the actual BDF stage.
                    let k = 2. / (GAMMA * h);
                    let w = 1. / (GAMMA * (2. - GAMMA));
                    (w * (start + stage) + end) / k
                }
                Method::Gear2 => {
                    // k ΔQ_n - back ΔQ_{n-1} = i_n, including a BE seed.
                    let (k, back) = gear_coefficients(h, previous_h);
                    (end + back * src.increment) / k
                }
            };
        }
        let unresolved = jump.is_some_and(|(left, right)| {
            !Self::add_impulses(c, sources, left, right, gear.as_mut())
        });
        self.unresolved_impulse |= unresolved;
        if let Some(window) = &mut scratch.window {
            if step.start == 0. {
                window.initial_charge = Some(self.initial_charge);
            }
            window.unresolved_impulse |= unresolved;
            if let Some(record) = gear {
                window.gear.push(record);
            } else {
                window
                    .increments
                    .extend(sources.iter().map(|src| src.increment));
            }
            window.steps += 1;
        }
        for src in sources {
            src.accumulate();
        }
        self.steps += 1;
        self.stored_charge = stored;
    }

    // At an ideal voltage discontinuity neither finite endpoint current
    // contains the impulse. Apply integrated KCL only across the zero-time
    // projection. Peel leaf terminals so series sources share the transfer
    // without counting a floating transfer twice at the ground boundary.
    fn add_impulses(
        c: &Circuit,
        sources: &mut [SourceCharge],
        left: &[f64],
        right: &[f64],
        mut gear: Option<&mut GearStep>,
    ) -> bool {
        let reported: BTreeMap<_, _> = sources
            .iter()
            .enumerate()
            .filter_map(|(i, src)| Some((src.branch?, i)))
            .collect();
        let branches: Vec<_> = c.impulse_branches().collect();
        let mut nodes = BTreeMap::new();
        let mut unresolved = branches.len();
        for (edge, &(_, pins)) in branches.iter().enumerate() {
            if pins[0] == pins[1] {
                continue;
            }
            for pin in pins {
                if pin != GROUND {
                    let (_, incident) = nodes
                        .entry(pin)
                        .or_insert_with(|| (right[pin.0] - left[pin.0], BTreeSet::new()));
                    incident.insert(edge);
                }
            }
        }
        let mut leaves: Vec<_> = nodes
            .iter()
            .filter(|(_, (_, edges))| edges.len() == 1)
            .map(|(&pin, _)| pin)
            .collect();
        while let Some(pin) = leaves.pop() {
            let Some((delta, edges)) = nodes.remove(&pin) else {
                continue;
            };
            let Some(&edge) = edges.first() else { continue };
            unresolved -= 1;
            let (row, [p, n]) = branches[edge];
            if let Some(&i) = reported.get(&row) {
                let src = &mut sources[i];
                let impulse = if pin == src.terminals[0] {
                    delta
                } else {
                    -delta
                };
                src.increment += impulse;
                if let Some(record) = &mut gear {
                    record.samples[i][1] = impulse;
                }
            }
            let other = if pin == p { n } else { p };
            if let Some((charge, remaining)) = nodes.get_mut(&other) {
                *charge += delta;
                remaining.remove(&edge);
                if remaining.len() == 1 {
                    leaves.push(other);
                }
            }
        }
        unresolved == 0
    }
}

impl SourceCharge {
    fn accumulate(&mut self) {
        let y = self.increment - self.compensation;
        let next = self.charge + y;
        self.compensation = (next - self.charge) - y;
        self.charge = next;
    }

    pub(crate) fn new(
        index: usize,
        name: Option<&str>,
        branch: Option<Node>,
        mut terminals: [Node; 2],
    ) -> Self {
        // MNA branch currents enter the source. Current-source RHS
        // entries already have injection polarity.
        let mut sign = if branch.is_some() { -1. } else { 1. };
        if terminals[0] == GROUND {
            terminals.swap(0, 1);
            sign = -sign;
        }
        SourceCharge {
            index,
            name: name.map(Arc::from),
            branch,
            terminals,
            sign,
            charge: 0.,
            increment: 0.,
            compensation: 0.,
        }
    }

    pub(super) fn currents(
        &self,
        [launch, c]: [&Circuit; 2],
        times: std::ops::Range<f64>,
        method: Method,
        [first, stage, last]: [&[f64]; 3],
    ) -> [f64; 3] {
        let sample = |view: &Circuit, time, x: &[f64]| {
            self.sign
                * match self.branch {
                    Some(row) => x[row.0],
                    None => view.transient_current(self.index, time),
                }
        };
        let start = match method {
            Method::BackwardEuler | Method::Gear2 => 0.,
            _ => sample(launch, times.start, first),
        };
        let mid = if method == Method::TrBdf2 {
            sample(c, times.start + GAMMA * (times.end - times.start), stage)
        } else {
            0.
        };
        [start, mid, sample(c, times.end, last)]
    }

    pub(super) fn ramp_correction(&self, c: &Circuit, t: f64, end: f64) -> f64 {
        if self.branch.is_none() {
            self.sign * c.euler_current_correction(self.index, t, end)
        } else {
            0.
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{fnv1a, parse_netlist, Config, Result, FNV_OFFSET};
    use Method::{BackwardEuler, Gear2, SpiceTrap, TrBdf2, Trapezoidal};

    #[test]
    fn voltage_impulse_crosses_a_dependent_branch() -> Result<()> {
        let c = parse_netlist("V1 a 0 PWL(0 0 1 0 1 1 2 1)\nE1 b a c 0 1\nRc c 0 1k\nC1 b 0 1u")?;
        let b = c.node("b").unwrap();
        let config = Config {
            method: BackwardEuler,
            initial_step: 0.25,
            max_step: 0.25,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.advance(1.)?;
        assert_eq!(sim.voltage(b), 1.);
        let book = sim.source_charge_ledger();
        assert_eq!(book.sources.len(), 1);
        assert!(!book.unresolved_impulse);
        assert_eq!(book.get("V1").unwrap().charge, 1e-6);
        assert_eq!(book.residual(), 0.);
        Ok(())
    }

    #[test]
    fn only_independent_voltage_laws_are_reported() -> Result<()> {
        let mut builder = crate::CircuitBuilder::new();
        let a = builder.node("a");
        let b = builder.node("b");
        builder.voltage(a, GROUND, crate::Source::Dc(1.));
        builder.dependent_voltage_with_offset("B1", b, a, 0.1)?;
        let c = builder.build()?;
        assert_eq!(c.impulse_branches().count(), 2);
        let sources: Vec<_> = c.charge_sources().collect();
        assert_eq!(sources.len(), 1);
        assert_eq!(sources[0].terminals, [a, GROUND]);
        Ok(())
    }

    #[test]
    fn voltage_loop_flags_indeterminate_impulses_across_replay() -> Result<()> {
        // Two parallel ideal laws have no unique current split. Exercise
        // the observer directly without requiring a singular MNA solve.
        let c = parse_netlist("V1 a 0 0\nE1 a 0 c 0 1\nRc c 0 1k\nC1 a 0 1u")?;
        let left = c.initial();
        let mut right = left.clone();
        right[c.node("a").unwrap().0] = 1e-6;
        let s = DenseStep {
            start: 0.,
            middle: 0.5,
            end: 1.,
            method: BackwardEuler,
            first: left.clone().into(),
            stage: left.clone(),
            last: left.clone().into(),
        };
        let mut book = SourceChargeLedger::new(&c, &left);
        let mut prefix = book.clone();
        let mut scratch = SourceScratch {
            window: Some(Box::default()),
            ..Default::default()
        };
        book.commit(&s, 0., &c, &mut scratch, 1e-6, Some((&left, &right)));
        assert!(book.unresolved_impulse);
        scratch.window.unwrap().append(&mut prefix);
        assert!(prefix.unresolved_impulse);
        let mut bytes = Encoder(Vec::new());
        book.encode(&mut bytes);
        let mut restored = SourceChargeLedger::new(&c, &right);
        restored.decode(&mut Decoder(&bytes.0))?;
        assert_eq!(restored, book);
        Ok(())
    }

    fn biased_current() -> Result<Simulator> {
        let c = parse_netlist("I1 0 a PWL(0 0 1 1u)\nR1 a 0 10k\nC1 a 0 1u\n.ic V(a)=2")?;
        let config = Config {
            method: BackwardEuler,
            adaptive: false,
            initial_step: 0.0625,
            max_step: 0.0625,
            ..Config::default()
        };
        Simulator::new(c, config, vec![], true)
    }

    fn assert_fresh(sim: &Simulator) {
        let book = sim.source_charge_ledger();
        let a = sim.circuit.node("a").unwrap();
        assert_ne!(sim.accepted_charge()[a.0], 0.);
        assert_eq!(book.initial_charge, sim.accepted_charge()[a.0]);
        assert_eq!(book.steps, 0);
        assert_eq!(book.delivered(), 0.);
        assert_eq!(book.residual(), 0.);
    }

    #[test]
    fn legacy_checkpoint_does_not_invent_zero_bias_history() -> Result<()> {
        let mut sim = biased_current()?;
        assert_eq!(sim.source_charge_ledger().initial_charge, 2e-6);
        sim.advance(0.5)?;
        let mut image = Vec::new();
        sim.save_analog(&mut image)?;
        assert!(!image.windows(8).any(|w| w == b"SRCCHG01"));
        sim.advance(1.)?;
        sim.restart_analog(&image[..])?;
        assert_fresh(&sim);
        Ok(())
    }

    #[test]
    fn untagged_bridge_bytes_start_at_restored_bias() -> Result<()> {
        use crate::{
            api::{PhysTime, SvTick},
            AnalogSolverBridge, BridgeCheckpoint,
        };
        let build = || AnalogSolverBridge::new(biased_current()?, 0.0625, 4);
        let mut live = build()?;
        let at = PhysTime::at(SvTick(8));
        live.drain_through(at, &[])?;
        live.seal_with_mesh(at, 0, &[], |_, _| {})?;
        let image = BridgeCheckpoint::read_from(live.checkpoint()?.as_bytes())?;
        let mut other = build()?;
        other.restore_checkpoint(&image)?;
        assert_fresh(other.simulator());
        Ok(())
    }

    #[test]
    fn biased_rc_ladder_retains_charge_in_active_modal_coordinates() -> Result<()> {
        use std::fmt::Write;
        let mut deck = String::from("V1 n0 0 PWL(0 1 8p 1 32p 2)\n");
        for i in 1..=128 {
            writeln!(deck, "R{i} n{} n{i} 1\nC{i} n{i} 0 1f", i - 1).unwrap();
        }
        let mut c = parse_netlist(&deck)?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 4e-12,
        }));
        let config = Config {
            method: BackwardEuler,
            reduced_newton: true,
            initial_step: 1e-12,
            max_step: 1e-12,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let mut prefix = sim.source_charge_ledger().clone();
        assert!((prefix.initial_charge - 128e-15).abs() < 1e-25);
        let (_, window) = sim.record_source_window(|sim| {
            while sim.time < 40e-12 {
                sim.step(40e-12)?;
                assert!(sim.circuit.evolution.is_some());
                let book = sim.source_charge_ledger();
                assert!(book.residual().abs() < 2e-27, "{book:?}");
            }
            Ok(())
        })?;
        let book = sim.source_charge_ledger();
        assert!(book.stored_change() > 1e-13);
        window.append(&mut prefix);
        assert_eq!(prefix.initial_charge, book.initial_charge);
        assert_eq!(prefix.sources, book.sources);
        let mut disk = Vec::new();
        sim.save_analog_with_source_charge(&mut disk)?;
        let (cold, _) = Simulator::from_analog_checkpoint(
            sim.circuit.worker_clone()?,
            sim.config.clone(),
            true,
            disk.as_slice(),
        )?;
        assert!(cold.circuit.evolution.is_some());
        assert_eq!(cold.source_charge_ledger(), sim.source_charge_ledger());
        Ok(())
    }

    #[test]
    fn trap_integrates_the_raw_current_of_a_directly_driven_plate() -> Result<()> {
        for method in [Trapezoidal, SpiceTrap] {
            let c = parse_netlist("V1 v 0 SIN(0 1 1)\nC1 v 0 1u")?;
            let v = c.node("v").unwrap();
            let config = Config {
                method,
                initial_step: 0.01,
                max_step: 0.01,
                adaptive: true,
                ..Config::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            let row = sim
                .source_charge_ledger()
                .get("V1")
                .unwrap()
                .branch
                .unwrap()
                .0;
            let mut checked = 0;
            let mut recovered = false;
            while sim.time < 0.4 {
                let q = sim.accepted_charge()[v.0];
                let rate = sim.accepted_qdot()[v.0];
                let (s, _) = sim.step(0.4)?;
                if s.method != method || s.start == 0. {
                    continue;
                }
                checked += 1;
                let h = s.end - s.start;
                let delta = sim.accepted_charge()[v.0] - q;
                // KCL on this single plate gives the exact integral of the
                // raw branch current, even if dense output recovers its slope.
                let src = sim.source_charge_ledger().get("V1").unwrap();
                assert!(
                    (-s.first[row] - rate).abs() < 1e-18,
                    "{method:?} {} {rate}",
                    s.first[row]
                );
                assert!(
                    (src.increment - delta).abs() < 1e-21,
                    "{method:?} {src:?} {delta:e}"
                );
                recovered |= (0.5 * h * (rate - s.last[row]) - delta).abs() > 1e-18;
            }
            assert!(checked > 2);
            if method == SpiceTrap {
                assert!(recovered);
            }
        }
        Ok(())
    }

    #[test]
    fn commit_consumes_captured_currents() -> Result<()> {
        let c = parse_netlist("V1 v 0 PWL(0 0 1 1)\nC1 v 0 1u")?;
        let config = Config {
            method: SpiceTrap,
            initial_step: 0.125,
            max_step: 0.125,
            adaptive: true,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.step(0.5)?;
        assert!(sim.scratch.source.currents.capacity() > 0);
        assert!(sim.scratch.source.currents.is_empty());
        Ok(())
    }

    #[test]
    fn euler_retry_replaces_rejected_spice_trap_currents() -> Result<()> {
        let c = parse_netlist("V1 v 0 PWL(0 1 1 2)\nR1 v 0 1")?;
        let config = Config {
            method: SpiceTrap,
            initial_step: 0.125,
            max_step: 0.125,
            adaptive: true,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.step(0.125)?;
        let before = sim.source_charge_ledger().clone();
        let trap = sim
            .trial(0.25, SpiceTrap, false, false, &[])
            .map_err(|e| e.cause)?;
        assert_eq!(trap.method, SpiceTrap);
        assert_eq!(sim.scratch.source.currents[0][2], 1.25);
        sim.trial(0.1875, BackwardEuler, false, false, &[])
            .map_err(|e| e.cause)?;
        assert_eq!(sim.scratch.source.currents, [[0., 0., 1.1875]]);
        assert_eq!(sim.source_charge_ledger(), &before);
        Ok(())
    }

    #[test]
    fn default_voltage_checkpoint_omits_observer_bytes() -> Result<()> {
        let mut sim = pump(Gear2, 1)?;
        sim.advance(2e-9)?;
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        assert!(!bytes.windows(8).any(|w| w == b"SRCCHG01"));
        let mut context = Vec::new();
        sim.save_analog_with_context(&mut context, b"measurement")?;
        assert!(!context.windows(8).any(|w| w == b"SRCCHG01"));
        Ok(())
    }

    #[test]
    fn rc_delivery_matches_both_charge_and_discharge_on_a_variable_mesh() -> Result<()> {
        for method in [BackwardEuler, Trapezoidal, SpiceTrap, TrBdf2, Gear2] {
            let c = parse_netlist("V1 v 0 PWL(0 0 1m 1 2m 0)\nR1 v n 1k\nC1 n 0 1u")?;
            let n = c.node("n").unwrap();
            let config = Config {
                method,
                initial_step: 2e-4,
                max_step: 2e-4,
                adaptive: false,
                ..Config::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            assert_eq!(sim.x.len(), 3);
            let mut peak = 0_f64;
            let mut worst = 0_f64;
            let mut released = 0_f64;
            let mut used = false;
            for stop in [0.11e-3, 0.27e-3, 1e-3, 1.34e-3, 2e-3, 5e-3] {
                while sim.time < stop {
                    let (step, _) = sim.step(stop)?;
                    used |= step.method == method;
                    let book = sim.source_charge_ledger();
                    let source = book.get("V1").unwrap();
                    let expected = 1e-6 * sim.voltage(n);
                    peak = peak.max(expected);
                    released = released.min(source.increment);
                    assert_eq!(book.steps, sim.stats.accepted);
                    assert!(
                        source.charge.is_finite()
                            && expected.is_finite()
                            && book.residual().is_finite()
                    );
                    worst = worst
                        .max((source.charge - expected).abs())
                        .max(book.residual().abs());
                }
            }
            let ulp = peak.next_up() - peak;
            assert!(
                worst <= 8. * ulp,
                "{method:?} {worst:e} C, peak ULP {ulp:e} C"
            );
            assert!(used && peak > 4e-7 && released < -1e-9);
        }
        Ok(())
    }

    #[test]
    fn prescribed_current_polarity_floating_return_and_euler_ramp() -> Result<()> {
        let c =
            parse_netlist("I1 0 a PWL(0 0 1 1)\nI2 b 0 0.125\nI3 a b 0.25\nC1 a 0 1\nC2 b 0 1")?;
        let cfg = Config {
            method: BackwardEuler,
            initial_step: 0.125,
            max_step: 0.125,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.advance(1.)?;
        let book = sim.source_charge_ledger();
        assert!((book.get("i1").unwrap().charge - 0.5).abs() <= 1e-12);
        assert_eq!(book.get("i2").unwrap().charge, -0.125);
        assert_eq!(book.get("i3").unwrap().charge, 0.25);
        assert!((book.delivered() - 0.375).abs() <= 1e-12);
        assert!(book.residual().abs() <= 1e-12, "{book:?}");
        Ok(())
    }

    #[test]
    fn uniform_current_checkpoint_preserves_compensation_without_extra_bytes() -> Result<()> {
        let c = parse_netlist("I1 0 a PWL(0 0 1 1u)\nR1 a 0 10k\nC1 a 0 1u")?;
        let config = Config {
            method: BackwardEuler,
            adaptive: false,
            initial_step: 0.0625,
            max_step: 0.0625,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        for stop in [0.5, 0.53] {
            sim.advance(stop)?;
            let saved = sim.source_charge_ledger().clone();
            let portable = sim.checkpoint(&[])?;
            let mut image = Vec::new();
            sim.save_analog(&mut image)?;
            assert!(!image.windows(8).any(|w| w == b"SRCCHG01"));
            sim.restart_analog(&image[..])?;
            assert_fresh(&sim);
            sim.resume(&portable)?;
            assert_eq!(sim.source_charge_ledger(), &saved);
            image.clear();
            sim.save_analog_with_source_charge(&mut image)?;
            assert!(image.windows(8).any(|w| w == b"SRCCHG01"));
            sim.advance(1.)?;
            let expected = sim.source_charge_ledger().clone();
            sim.restart_analog(&image[..])?;
            assert_eq!(sim.source_charge_ledger(), &saved);
            sim.advance(1.)?;
            assert_eq!(sim.source_charge_ledger(), &expected);
            sim.restart_analog(&image[..])?;
        }
        Ok(())
    }

    #[test]
    fn bridge_restores_the_sealed_prefix_before_replaying_lookahead() -> Result<()> {
        use crate::{
            api::{PhysTime, SvTick},
            AnalogSolverBridge, BridgeCheckpoint,
        };
        let build = || {
            let c = parse_netlist("V1 v 0 PWL(0 0 1 1)\nR1 v n 1k\nC1 n 0 1m")?;
            let config = Config {
                method: Gear2,
                adaptive: false,
                initial_step: 0.125,
                max_step: 0.125,
                ..Config::default()
            };
            AnalogSolverBridge::new(Simulator::new(c, config, vec![], true)?, 0.0625, 4)
        };
        let mut live = build()?;
        let seal = |bridge: &mut AnalogSolverBridge, tick| {
            let at = PhysTime::at(SvTick(tick));
            bridge.drain_through(at, &[])?;
            bridge.seal_with_mesh(at, 0, &[], |_, _| {})
        };
        seal(&mut live, 7)?;
        let direct = live.checkpoint()?;
        let bytes = live.checkpoint_with_source_charge()?;
        let restored = BridgeCheckpoint::read_from(bytes.as_bytes())?;
        assert!(bytes.as_bytes().len() > direct.as_bytes().len());
        seal(&mut live, 16)?;
        let expected = live.simulator().source_charge_ledger();
        assert!(expected.delivered() > 0.);
        for image in [direct, restored] {
            let mut other = build()?;
            other.restore_checkpoint(&image)?;
            seal(&mut other, 16)?;
            assert_eq!(other.simulator().source_charge_ledger(), expected);
        }
        Ok(())
    }

    #[test]
    fn voltage_impulse_and_incoming_current_limit_are_counted_once() -> Result<()> {
        for method in [Gear2, TrBdf2] {
            let c = parse_netlist(
                "V1 a 0 PWL(0 0 1 0 1 1 2 1)\nC1 a 0 1u\nI1 0 b PWL(0 0 1 0 1 1 2 1)\nC2 b 0 1",
            )?;
            let config = Config {
                method,
                initial_step: 0.25,
                max_step: 0.25,
                adaptive: false,
                ..Config::default()
            };
            let mut sim = Simulator::new(c, config, vec![], false)?;
            for stop in [1., 1.5] {
                sim.advance(stop)?;
                let book = sim.source_charge_ledger();
                assert!((book.get("V1").unwrap().charge - 1e-6).abs() < 1e-18);
                assert!((book.get("I1").unwrap().charge - (stop - 1.)).abs() < 1e-12);
                assert!(book.residual().abs() < 1e-12);
            }
        }
        Ok(())
    }

    fn pump(method: Method, osdi_workers: usize) -> Result<Simulator> {
        let c = parse_netlist(
            ".model nn nmos level=1 vto=0.28 kp=250u cgso=0.1n cgdo=0.1n
.model sw sw(ron=25 roff=1g vt=0.6 vh=0.05)
VD vdd 0 1.2
VP clk 0 PULSE(0 1.2 1n 1n 1n 3n 10n)
M1 vdd vdd fly 0 nn w=40u l=0.5u
Cfly fly clk 2p
S1 fly out clk 0 sw
Cstore out 0 8p
Rload out 0 100k",
        )?;
        let config = Config {
            method,
            osdi_workers,
            initial_step: 1e-9,
            max_step: 1e-9,
            rtol: 1e-4,
            ..Config::default()
        };
        Simulator::new(c, config, vec![], true)
    }

    #[test]
    fn pump_retries_switch_cuts_and_restarts_keep_only_accepted_increments() -> Result<()> {
        for method in [TrBdf2, Gear2] {
            let mut sim = pump(method, 1)?;
            let out = sim.circuit.node("out").unwrap();
            let stop = 20e-9;
            let mut previous_h = 0.;
            while sim.time < 1.65e-9 {
                let (s, _) = sim.step(stop)?;
                previous_h = s.end - s.start;
            }
            let saved = sim.source_charge_ledger().clone();
            let mark = sim.snapshot()?;
            let portable = sim.checkpoint(&[])?;
            let mut image = Vec::new();
            sim.save_analog_with_source_charge(&mut image)?;
            // Exercise a discarded full trial with real stage currents.
            sim.trial(sim.time + 1e-12, method, false, false, &[])
                .map_err(|e| e.cause)?;
            assert_eq!(sim.source_charge_ledger(), &saved);
            // Reintegrate only returned steps independently of trial scratch.
            let mut totals = saved.sources.to_vec();
            let mut switched = false;
            let mut peak = 0_f64;
            while sim.time < stop {
                let (s, _) = sim.step(stop)?;
                let h = s.end - s.start;
                for src in &mut totals {
                    let row = src.branch.unwrap().0;
                    src.increment = if s.method == Gear2 {
                        let r = h / previous_h;
                        (r * r * src.increment - h * (1. + r) * s.last[row]) / (1. + 2. * r)
                    } else {
                        -h * s
                            .weights()
                            .iter()
                            .map(|&(u, w)| w * s.sample_at(u).unwrap()[row])
                            .sum::<f64>()
                    };
                    src.charge += src.increment;
                    let actual = sim
                        .source_charge_ledger()
                        .get(src.name.as_deref().unwrap())
                        .unwrap();
                    assert!(
                        (actual.charge - src.charge).abs() < 1e-22,
                        "{actual:?} {src:?}"
                    );
                }
                previous_h = h;
                switched |= s
                    .last
                    .iter()
                    .zip(sim.x.iter())
                    .any(|(a, b)| a.to_bits() != b.to_bits());
                peak = peak.max(sim.voltage(out));
                assert_eq!(sim.source_charge_ledger().steps, sim.stats.accepted);
            }
            assert!(switched && peak > 0.8 && sim.stats.lte_rejected > 0);
            let expected = sim.source_charge_ledger().clone();
            let digest = sim.trajectory_hash;
            for restart in 0..3 {
                match restart {
                    0 => sim.restore(&mark)?,
                    1 => sim.resume(&portable)?,
                    _ => sim.restart_analog(&image[..])?,
                }
                assert_eq!(sim.source_charge_ledger(), &saved);
                sim.advance(stop)?;
                assert_eq!(sim.source_charge_ledger(), &expected);
                assert_eq!(sim.trajectory_hash, digest);
            }
        }
        Ok(())
    }

    #[test]
    fn active_observer_keeps_release_candidate_waveform_bits_across_workers() -> Result<()> {
        // Canonical row order and deterministic step control on the
        // rc/v0.73.0 case. Include every dense stage, time, method,
        // solution and charge across jumps.
        let waveform = |sim: &mut Simulator| -> Result<u64> {
            assert_eq!(sim.x.len(), 6);
            let mut hash = FNV_OFFSET;
            while sim.time < 20e-9 {
                let (s, _) = sim.step(20e-9)?;
                for v in [s.start, s.middle, s.end, s.method as usize as f64]
                    .iter()
                    .chain(s.first.iter())
                    .chain(s.stage.iter())
                    .chain(s.last.iter())
                    .chain(sim.x.iter())
                    .chain(sim.accepted_charge())
                {
                    hash = fnv1a(hash, &v.to_le_bytes());
                }
            }
            Ok(hash)
        };
        // The shared cube root removes the Windows CRT rounding difference
        // in Gear2 step growth. Require one fingerprint per method on every host.
        for (method, baseline) in [
            (BackwardEuler, 0x6c52c5afe96b9502),
            (Trapezoidal, 0xa4d552a406af917a),
            (SpiceTrap, 0x27e029791bf3209d),
            (TrBdf2, 0x6c79c3e052ca7a64),
            (Gear2, 0xc2a0129ffece5d1e),
        ] {
            let mut plain = pump(method, 1)?;
            plain.source_charge.sources = Arc::from([]);
            let expected = waveform(&mut plain)?;
            assert_eq!(expected, baseline, "{method:?} without source observers");
            let mut reference = None;
            for workers in [1, 4, 8] {
                let mut sim = pump(method, workers)?;
                assert_eq!(waveform(&mut sim)?, expected, "{method:?} {workers}T");
                let book = sim.source_charge_ledger();
                assert_eq!(book.steps, sim.stats.accepted);
                assert_eq!(book.sources.len(), 2);
                assert_eq!(reference.get_or_insert_with(|| book.clone()), book);
            }
        }
        Ok(())
    }
}
