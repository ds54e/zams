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
        ledger.steps += self.steps as u64;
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
    /// resistor). It measures conservation directly for a closed return.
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
        }
    }

    // The original disk format already carries the time, accepted count
    // and minimum step. For a uniform BE mesh with prescribed currents and
    // zero initial charge those fields suffice to replay the sum, including
    // compensation. The writer verifies the entire reconstruction before
    // omitting the extension. Bound the work even for untrusted counters.
    pub(super) fn uniform_be(
        &self,
        c: &Circuit,
        config: &super::Config,
        stats: &super::Stats,
        time: f64,
    ) -> Option<Self> {
        let steps = stats.accepted;
        let h = stats.min_accepted;
        if config.method != Method::BackwardEuler
            || config.adaptive
            || config.uic
            || steps == 0
            || h <= 0.
            || h * steps as f64 != time
            || self.sources.is_empty()
            || steps.saturating_mul(self.sources.len() as u64) > 65_536
            || self
                .sources
                .iter()
                .any(|src| src.branch.is_some() || c.transient_current(src.index, 0.) != 0.)
        {
            return None;
        }
        let mut sources = self.sources.to_vec();
        for src in &mut sources {
            src.charge = 0.;
            src.compensation = 0.;
            for i in 1..=steps {
                src.increment = h * (src.sign * c.transient_current(src.index, h * i as f64));
                src.accumulate();
            }
        }
        Some(Self {
            steps,
            sources: sources.into(),
            initial_charge: 0.,
            stored_charge: self.stored_charge,
        })
    }

    // Metadata is reconstructed from the destination circuit. Only the
    // compensated integral, Gear history and reference charge cross the wire.
    pub(super) fn encode(&self, w: &mut Encoder) {
        w.word(self.steps);
        w.float(self.initial_charge);
        w.word(self.sources.len() as u64);
        for src in self.sources.iter() {
            w.float(src.charge);
            w.float(src.compensation);
            w.float(src.increment);
        }
    }

    pub(super) fn decode(&mut self, r: &mut Decoder) -> crate::Result<()> {
        self.steps = r.word()?;
        self.initial_charge = r.finite()?;
        if self.steps == 0 || self.steps == u64::MAX || r.size()? != self.sources.len() {
            return Err(invalid());
        }
        for src in Arc::make_mut(&mut self.sources) {
            src.charge = r.finite()?;
            src.compensation = r.finite()?;
            src.increment = r.finite()?;
        }
        Ok(())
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
            .filter(|w| step.method == Method::Gear2 && w.steps == w.gear.len())
            .map(|_| GearStep {
                coefficients: gear_coefficients(h, previous_h),
                samples: Vec::with_capacity(sources.len()),
            });
        for (i, src) in sources.iter_mut().enumerate() {
            let [start, stage, end] = scratch.currents.get(i).copied().unwrap_or_else(|| {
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
        if let Some((left, right)) = jump {
            Self::add_impulses(sources, left, right, gear.as_mut());
        }
        if let Some(window) = &mut scratch.window {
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
        sources: &mut [SourceCharge],
        left: &[f64],
        right: &[f64],
        mut gear: Option<&mut GearStep>,
    ) {
        let mut nodes = BTreeMap::new();
        for (edge, src) in sources
            .iter()
            .enumerate()
            .filter(|(_, s)| s.branch.is_some())
        {
            for pin in src.terminals {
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
            let src = &mut sources[edge];
            let [p, n] = src.terminals;
            let impulse = if pin == p { delta } else { -delta };
            src.increment += impulse;
            if let Some(record) = &mut gear {
                record.samples[edge][1] = impulse;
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
                        (source.charge - expected).abs() <= 1e-12,
                        "{method:?} {book:?} {expected:e}"
                    );
                    assert!(book.residual().abs() <= 1e-12);
                }
            }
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
        for (stop, tagged) in [(0.5, false), (0.53, true)] {
            sim.advance(stop)?;
            let saved = sim.source_charge_ledger().clone();
            let mut image = Vec::new();
            sim.save_analog(&mut image)?;
            assert_eq!(image.windows(8).any(|w| w == b"SRCCHG01"), tagged);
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
            sim.save_analog(&mut image)?;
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
        // rc/v0.70.0, c91780dc. Include every dense stage, time, method,
        // accepted solution and charge, including the two sides of a jump.
        for (method, baseline) in [
            (BackwardEuler, 0xef3bae81a00ba022),
            (Trapezoidal, 0x0281d3b0fbf00978),
            (SpiceTrap, 0xfb92901afce9d394),
            (TrBdf2, 0xb612cdc4ae97636e),
            (Gear2, 0x15331a6f8744a3e1),
        ] {
            let mut reference = None;
            for workers in [1, 4, 8] {
                let mut sim = pump(method, workers)?;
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
                assert_eq!(hash, baseline, "{method:?} {workers}T");
                let book = sim.source_charge_ledger();
                assert_eq!(book.steps, sim.stats.accepted);
                assert_eq!(book.sources.len(), 2);
                assert_eq!(reference.get_or_insert_with(|| book.clone()), book);
            }
        }
        Ok(())
    }
}
