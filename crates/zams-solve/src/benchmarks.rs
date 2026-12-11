//! KT-3 charge-pump PLL and continuous SAR conversion fixtures.
//! Physical timestamps use the configured kernel tick and retain all 64 fractional bits.
use crate::{
    api::{
        AmsBoundaryEvent, AmsBridge, AmsDriverHandle, AmsSignalId, BoundaryChange, Certification,
        Coupling, PhysTime, SvTick,
    },
    cross, error, AnalogSolverBridge, BridgeMetrics, CircuitBuilder, Config, CurrentProbe, Logic,
    Node, Result, Simulator, Source, SsL2e, Threshold, GROUND,
};
use std::time::{Duration, Instant};

/// One settled D→A batch. Preserve both the order and same-time delta batches.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordedChange {
    pub at: PhysTime,
    pub changes: Vec<BoundaryChange>,
}
/// Ordered input batches and the inclusive endpoint of the recording.
#[derive(Clone, Debug, Default)]
pub struct RecordedTrace {
    pub tick_sec: f64,
    pub end: PhysTime,
    pub changes: Vec<RecordedChange>,
}
/// Observations after the final seal. The wall clock covers replay and probing.
#[derive(Clone, Debug)]
pub struct ReplayReport {
    pub committed_trajectory_hash: u64,
    pub event_hash: u64,
    pub a2d_events: Vec<AmsBoundaryEvent>,
    pub metrics: BridgeMetrics,
    pub wall_time: Duration,
    pub final_voltages: Vec<(Node, f64)>,
}

// The host starts at generation zero. Its first epoch settle initializes the
// drivers. Each subsequent nonempty D→A delta advances the generation once.
#[derive(Default)]
struct Generations {
    value: u64,
    settled: bool,
}
impl Generations {
    fn settle(
        &mut self,
        bridge: &mut AnalogSolverBridge,
        at: PhysTime,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>> {
        let value =
            self.value + u64::from(!changes.is_empty() && (self.settled || at != PhysTime(0)));
        let events = bridge.settle(at, value, changes)?;
        self.value = value;
        self.settled = true;
        Ok(events)
    }
}

/// Synchronous adapter for a host callback. Lookups peek. Both advancement and
/// puts deliver and consume observations, including the endpoint of the call.
pub struct VpiSolverAdapter {
    bridge: AnalogSolverBridge,
    producers: Vec<u32>,
    generations: Generations,
}
impl VpiSolverAdapter {
    pub fn new(bridge: AnalogSolverBridge, producers: impl AsRef<[u32]>) -> Self {
        Self {
            bridge,
            producers: producers.as_ref().to_vec(),
            generations: Generations::default(),
        }
    }
    pub fn step_to(&mut self, at: PhysTime) -> Result<Vec<AmsBoundaryEvent>> {
        self.bridge.drain_through(at, &self.producers)
    }
    pub fn put_digital(
        &mut self,
        at: PhysTime,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>> {
        let mut events = self.step_to(at)?;
        events.extend(self.generations.settle(&mut self.bridge, at, changes)?);
        Ok(events)
    }
    pub fn next_event_time(&mut self, limit: PhysTime) -> Result<Option<PhysTime>> {
        self.bridge.peek_through(limit, &self.producers)
    }
    pub fn seal_at(&mut self, k: SvTick, phi: PhysTime) -> Result<()> {
        self.bridge.seal(k, phi)
    }
    pub fn bridge(&self) -> &AnalogSolverBridge {
        &self.bridge
    }
    pub fn bridge_mut(&mut self) -> &mut AnalogSolverBridge {
        &mut self.bridge
    }
}

/// Run a fresh instance through the recorded input batches with no digital scheduler.
/// Probe order matches the caller's node list. Hashes include physical time and
/// publication metadata, so the driver handles and timebase must match the recording.
/// Record each nonempty host settle separately. The initial batch at time zero
/// uses generation zero and subsequent batches advance the generation once.
pub fn replay_recorded_da(
    bridge: &mut AnalogSolverBridge,
    trace: &RecordedTrace,
    producers: &[u32],
    probe_nodes: &[Node],
) -> Result<ReplayReport> {
    let start = Instant::now();
    if trace.tick_sec != bridge.tick_sec()
        || trace.changes.windows(2).any(|w| w[0].at > w[1].at)
        || trace.changes.last().is_some_and(|c| c.at > trace.end)
    {
        return Err(error("invalid replay timebase or timestamp order"));
    }
    if probe_nodes
        .iter()
        .any(|&n| n != GROUND && n.0 >= bridge.simulator().x.len())
    {
        return Err(error("unknown replay probe"));
    }
    bridge.stop_at(trace.end)?;
    let mut gen = Generations::default();
    let mut a2d_events = Vec::new();
    for record in &trace.changes {
        a2d_events.extend(bridge.drain_through(record.at, producers)?);
        a2d_events.extend(gen.settle(bridge, record.at, &record.changes)?);
        bridge.seal(record.at.tick_rn()?, record.at)?;
    }
    a2d_events.extend(bridge.drain_through(trace.end, producers)?);
    bridge.seal(trace.end.tick_rn()?, trace.end)?;
    let final_voltages = probe_nodes
        .iter()
        .map(|&n| Ok((n, bridge.voltage_at(trace.end, n)?)))
        .collect::<Result<_>>()?;
    Ok(ReplayReport {
        committed_trajectory_hash: bridge.committed_trajectory_hash(),
        event_hash: bridge.event_hash(),
        metrics: bridge.metrics(),
        a2d_events,
        final_voltages,
        wall_time: start.elapsed(),
    })
}

fn driver(slot: usize) -> AmsDriverHandle {
    AmsDriverHandle {
        net: AmsSignalId(slot),
        ordinal: 0,
    }
}
fn bit(slot: u32, high: bool) -> BoundaryChange {
    BoundaryChange {
        slot,
        value: if high { Logic::High } else { Logic::Low }.value(),
        strength: vec![(6, 6)],
        forced_bits: vec![],
    }
}
fn low_driver(b: &mut CircuitBuilder, rail: Node, pad: Node) -> usize {
    let mut d = SsL2e::new(rail, pad, GROUND, 50., Coupling::Pin4);
    d.drive(0., Logic::Low, 6, 6);
    b.l2e(d)
}

/// SI-valued PLL parameters. `tick_sec` is the kernel precision, including
/// when a module declares a coarser SV time unit. The default small-signal
/// natural frequency is 2.58 Mrad/s and the damping ratio is 0.90.
#[derive(Clone, Debug)]
pub struct PllConfig {
    pub tick_sec: f64,
    pub f_ref_hz: f64,
    pub n_div: u32,
    pub f0_hz: f64,
    pub k_vco_hz_per_v: f64,
    pub v_nom: f64,
    pub v_ctrl_init: f64,
    pub i_cp: f64,
    pub r_z: f64,
    pub c_z: f64,
    pub c_p: f64,
    pub duration_sec: f64,
    pub speculation_depth: usize,
    pub history_capacity: usize,
    pub up_slot: u32,
    pub dn_slot: u32,
    pub vco_slot: u32,
    pub vco_part: u32,
    pub vco_driver: AmsDriverHandle,
}
impl Default for PllConfig {
    fn default() -> Self {
        Self {
            tick_sec: 1e-12,
            f_ref_hz: 40e6,
            n_div: 60,
            f0_hz: 2.4e9,
            k_vco_hz_per_v: 400e6,
            v_nom: 0.6,
            v_ctrl_init: 0.45,
            i_cp: 100e-6,
            r_z: 6970.,
            c_z: 100e-12,
            c_p: 10e-12,
            duration_sec: 10e-6,
            speculation_depth: 8,
            history_capacity: 128,
            up_slot: 0,
            dn_slot: 1,
            vco_slot: 2,
            vco_part: 0,
            vco_driver: driver(2),
        }
    }
}
/// Electrical probes on the charge pump, filter, and phase integrator.
#[derive(Clone, Copy, Debug)]
pub struct PllNodes {
    pub v_up: Node,
    pub v_dn: Node,
    pub v_ctrl: Node,
    pub v_zero: Node,
    pub phase: Node,
}
/// Passive lead-lag filter and a continuous, unwrapped VCO phase in cycles.
pub fn build_cp_pll(cfg: &PllConfig) -> Result<(AnalogSolverBridge, PllNodes)> {
    if cfg.n_div == 0
        || cfg.up_slot == cfg.dn_slot
        || cfg.tick_sec > cfg.f_ref_hz.recip()
        || ![cfg.k_vco_hz_per_v, cfg.v_nom, cfg.v_ctrl_init]
            .iter()
            .all(|v| v.is_finite())
        || ![
            cfg.f_ref_hz,
            cfg.f0_hz,
            cfg.i_cp,
            cfg.c_z,
            cfg.c_p,
            cfg.r_z,
            cfg.duration_sec,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.)
    {
        return Err(error("invalid PLL configuration"));
    }
    let mut b = CircuitBuilder::new();
    let n = PllNodes {
        v_up: b.node("up"),
        v_dn: b.node("dn"),
        v_ctrl: b.node("v_ctrl"),
        v_zero: b.node("v_zero"),
        phase: b.node("phase"),
    };
    let rail = b.node("vdd");
    b.voltage(rail, GROUND, Source::Dc(1.));
    let up = low_driver(&mut b, rail, n.v_up);
    let dn = low_driver(&mut b, rail, n.v_dn);
    b.vccs(GROUND, n.v_ctrl, n.v_up, n.v_dn, cfg.i_cp);
    b.capacitor(n.v_ctrl, GROUND, cfg.c_p);
    b.resistor(n.v_ctrl, n.v_zero, cfg.r_z);
    b.capacitor(n.v_zero, GROUND, cfg.c_z);
    b.ic(n.v_ctrl, cfg.v_ctrl_init);
    b.ic(n.v_zero, cfg.v_ctrl_init);
    const C_PHI: f64 = 1e-12;
    b.capacitor(n.phase, GROUND, C_PHI);
    b.current(
        GROUND,
        n.phase,
        Source::Dc(C_PHI * (cfg.f0_hz - cfg.k_vco_hz_per_v * cfg.v_nom)),
    );
    b.vccs(
        GROUND,
        n.phase,
        n.v_ctrl,
        GROUND,
        C_PHI * cfg.k_vco_hz_per_v,
    );
    let guard = cross(
        n.phase,
        Threshold::Periodic {
            period: 1.,
            offset: 0.,
        },
        cfg.vco_part,
        cfg.vco_slot,
        cfg.vco_driver,
    );
    let h = (0.2 / cfg.f_ref_hz).min(cfg.r_z * cfg.c_p * 0.1);
    let sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        },
        vec![guard],
        false,
    )?;
    let mut bridge = AnalogSolverBridge::new(sim, cfg.tick_sec, cfg.history_capacity)?;
    bridge.set_speculation_depth(cfg.speculation_depth);
    bridge.bind_input(cfg.up_slot, up)?;
    bridge.bind_input(cfg.dn_slot, dn)?;
    Ok((bridge, n))
}

/// Lock frequency uses elapsed physical time between the first and last
/// rising edges in the final two microseconds.
#[derive(Clone, Debug)]
pub struct PllStandaloneReport {
    pub committed_trajectory_hash: u64,
    pub event_hash: u64,
    pub vco_rising_edges: u64,
    pub final_v_ctrl: f64,
    pub locked_freq_hz: f64,
    pub freq_error_ppm: f64,
    pub metrics: BridgeMetrics,
    pub wall_time: Duration,
    pub trace: RecordedTrace,
}

#[derive(Default)]
struct Pfd {
    up: bool,
    dn: bool,
    divider: u32,
    rising: u64,
    window_edges: u64,
    first: PhysTime,
    last: PhysTime,
}
impl Pfd {
    fn update(
        &mut self,
        cfg: &PllConfig,
        reference: bool,
        events: &[AmsBoundaryEvent],
        window: PhysTime,
    ) -> Vec<BoundaryChange> {
        let (old_up, old_dn) = (self.up, self.dn);
        self.up |= reference;
        for e in events {
            if e.slot == cfg.vco_slot && Logic::from_value(&e.drive.value) == Ok(Logic::High) {
                self.rising += 1;
                if e.at >= window {
                    if self.window_edges == 0 {
                        self.first = e.at;
                    }
                    self.last = e.at;
                    self.window_edges += 1;
                }
                self.divider += 1;
                if self.divider == cfg.n_div {
                    self.dn = true;
                    self.divider = 0;
                }
            }
        }
        // A tri-state PFD asynchronously resets both flops once both clocks arrive.
        if self.up && self.dn {
            self.up = false;
            self.dn = false;
        }
        [
            (cfg.up_slot, old_up, self.up),
            (cfg.dn_slot, old_dn, self.dn),
        ]
        .into_iter()
        .filter(|(_, old, new)| old != new)
        .map(|(slot, _, value)| bit(slot, value))
        .collect()
    }
}
/// Run an edge-triggered /N divider and two-flop PFD through SV opening,
/// in-slot certification, sealing and next-slot negotiation.
pub fn run_cp_pll_standalone(cfg: &PllConfig) -> Result<PllStandaloneReport> {
    let start = Instant::now();
    let (mut bridge, n) = build_cp_pll(cfg)?;
    let end = PhysTime::from_sec(cfg.duration_sec, cfg.tick_sec)?;
    let window = PhysTime::from_sec((cfg.duration_sec - 2e-6).max(0.), cfg.tick_sec)?;
    bridge.stop_at(end)?;
    let mut trace = RecordedTrace {
        tick_sec: cfg.tick_sec,
        end,
        changes: vec![],
    };
    let mut pfd = Pfd::default();
    let mut generations = Generations::default();
    let ref_tick = |i: u64| PhysTime::from_sec(i as f64 / cfg.f_ref_hz, cfg.tick_sec)?.tick_rn();
    let mut ref_index = 1;
    let mut reference = ref_tick(ref_index)?;
    if reference.0 == 0 {
        return Err(error("reference period below one tick"));
    }
    let mut k = SvTick(0);
    let last_slot = end.tick_rn()?;
    loop {
        // If the experiment ends in the opening half of the last slot,
        // certify the remaining fractional interval without opening past end.
        let at = PhysTime::at(k);
        let (mut phi, mut events) = if at <= end {
            (at, bridge.open(k)?)
        } else {
            (bridge.pinned_time(), Vec::new())
        };
        let mut is_ref = at <= end && k == reference;
        if is_ref {
            ref_index += 1;
            reference = ref_tick(ref_index)?;
        }
        let upper = PhysTime::slot_upper_bound(k)?.min(PhysTime(end.0.saturating_add(1)));
        loop {
            let changes = pfd.update(cfg, is_ref, &events, window);
            is_ref = false;
            if !changes.is_empty() {
                events = generations.settle(&mut bridge, phi, &changes)?;
                trace.changes.push(RecordedChange { at: phi, changes });
                if !events.is_empty() {
                    continue;
                }
            }
            match bridge.certify(phi, upper, generations.value, &[cfg.vco_part])? {
                Certification::Pending => {
                    events.clear();
                }
                Certification::Earliest(batch) => {
                    phi = batch[0].at;
                    events = batch;
                }
                Certification::Clear(proofs) => {
                    bridge.recycle_proofs(proofs);
                    break;
                }
            }
        }
        bridge.seal(k, phi)?;
        if k == last_slot {
            break;
        }
        let candidate = reference.min(last_slot);
        k = loop {
            match bridge.negotiate(Some(candidate), generations.value)? {
                Certification::Earliest(events) => break events[0].at.tick_rn()?,
                Certification::Clear(proofs) => {
                    bridge.recycle_proofs(proofs);
                    break candidate;
                }
                Certification::Pending => {}
            }
        };
    }
    bridge.seal(last_slot, end)?;
    let freq = if pfd.window_edges >= 2 {
        (pfd.window_edges - 1) as f64 / pfd.last.diff_sec(pfd.first, cfg.tick_sec)
    } else {
        0.
    };
    let nominal = cfg.f_ref_hz * f64::from(cfg.n_div);
    Ok(PllStandaloneReport {
        committed_trajectory_hash: bridge.committed_trajectory_hash(),
        event_hash: bridge.event_hash(),
        metrics: bridge.metrics(),
        final_v_ctrl: bridge.voltage_at(end, n.v_ctrl)?,
        locked_freq_hz: freq,
        freq_error_ppm: (freq / nominal - 1.).abs() * 1e6,
        vco_rising_edges: pfd.rising,
        trace,
        wall_time: start.elapsed(),
    })
}

/// SAR timing in kernel ticks, capacitances in farads and resistances in ohms.
#[derive(Clone, Debug)]
pub struct SarBenchConfig {
    pub num_samples: usize,
    pub tick_sec: f64,
    pub bit_period_ticks: u64,
    pub unit_cap: f64,
    pub c_ldo: f64,
    pub r_ldo: f64,
    pub r_feed: f64,
    pub speculation_depth: usize,
    pub history_capacity: usize,
    pub cmp_part: u32,
    pub cmp_slot: u32,
    pub cmp_driver: AmsDriverHandle,
}
impl Default for SarBenchConfig {
    fn default() -> Self {
        Self {
            num_samples: 1024,
            tick_sec: 1e-9,
            bit_period_ticks: 20,
            unit_cap: 2e-15,
            c_ldo: 100e-12,
            r_ldo: 10.,
            r_feed: 1.,
            speculation_depth: 8,
            history_capacity: 256,
            cmp_part: 0,
            cmp_slot: 10,
            cmp_driver: driver(10),
        }
    }
}
/// The ideal reference, LDO output, loaded feed, DAC top plate and input.
#[derive(Clone, Copy, Debug)]
pub struct SarNodes {
    pub vref: Node,
    pub rail: Node,
    pub feed: Node,
    pub top: Node,
    pub vin: Node,
}
/// Coherent bin-17 tone, sampled midway between the zero-phase grid points.
pub fn sar_sine_inputs_lsb(num_samples: usize) -> Vec<f64> {
    (0..num_samples)
        .map(|i| {
            512. + 511.25
                * (std::f64::consts::TAU * 17. * (i as f64 + 0.5) / num_samples as f64).sin()
        })
        .collect()
}
fn sar_end(cfg: &SarBenchConfig) -> Result<SvTick> {
    (cfg.num_samples as u64)
        .checked_mul(11)
        .and_then(|n| n.checked_mul(cfg.bit_period_ticks))
        .map(SvTick)
        .ok_or_else(|| error("SAR schedule overflow"))
}
/// Binary bottom-plate slots 0..9 select ground or the loaded feed through a
/// 50-ohm contact. The grounded unit capacitor completes the 1024-unit array.
/// Each sample occupies eleven bit periods. The input slews to the next sample
/// during the first quarter of its MSB period and holds through the LSB decision.
pub fn build_sar_sweep(
    cfg: &SarBenchConfig,
    inputs_lsb: &[f64],
) -> Result<(AnalogSolverBridge, SarNodes)> {
    if inputs_lsb.len() != cfg.num_samples
        || inputs_lsb.is_empty()
        || cfg.bit_period_ticks == 0
        || !inputs_lsb.iter().all(|v| v.is_finite())
        || !(cfg.tick_sec > 0. && cfg.tick_sec.is_finite())
    {
        return Err(error("invalid SAR sweep inputs or schedule"));
    }
    sar_end(cfg)?;
    let t_bit = cfg.tick_sec * cfg.bit_period_ticks as f64;
    let mut b = CircuitBuilder::new();
    let n = SarNodes {
        vref: b.node("vref"),
        rail: b.node("rail"),
        feed: b.node("feed"),
        top: b.node("top"),
        vin: b.node("vin"),
    };
    b.voltage(n.vref, GROUND, Source::Dc(1.));
    let mut pwl = vec![(0., inputs_lsb[0] / 1024.)];
    for (i, w) in inputs_lsb.windows(2).enumerate() {
        let t = ((i + 1) as u64 * 11 * cfg.bit_period_ticks) as f64 * cfg.tick_sec;
        pwl.extend([(t, w[0] / 1024.), (t + t_bit * 0.25, w[1] / 1024.)]);
    }
    b.voltage(n.vin, GROUND, Source::Pwl(pwl));
    // Zero-volt supply ammeter gives the LDO its own KCL row. Combining the
    // 0.1 S and 1 S reference conductances on one diagonal leaks their
    // rounding error into the integrated residual over 225 microseconds.
    let sense = b.node("ldo_sense");
    b.resistor(n.vref, sense, cfg.r_ldo);
    b.voltage(sense, n.rail, Source::Dc(0.));
    b.capacitor(n.rail, GROUND, cfg.c_ldo);
    b.ic(n.rail, 1.);
    b.resistor(n.rail, n.feed, cfg.r_feed);
    b.capacitor(n.top, GROUND, cfg.unit_cap);
    let mut drivers = vec![];
    for j in 0..10 {
        let pad = b.node(&format!("bottom{j}"));
        b.capacitor(n.top, pad, cfg.unit_cap * f64::from(1 << j));
        drivers.push(low_driver(&mut b, n.feed, pad));
    }
    let guard = cross(
        n.top,
        Threshold::Differential {
            reference: n.vin,
            low: 0.,
            high: 0.,
        },
        cfg.cmp_part,
        cfg.cmp_slot,
        cfg.cmp_driver,
    );
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            initial_step: 2e-12,
            max_step: t_bit * 0.25,
            rtol: 3e-3,
            atol: 2e-5,
            ..Default::default()
        },
        vec![guard],
        false,
    )?;
    sim.current_probes
        .push(CurrentProbe::new(n.vref, n.rail, 1. / cfg.r_ldo));
    sim.current_probes
        .push(CurrentProbe::new(n.rail, n.feed, 1. / cfg.r_feed));
    let mut bridge = AnalogSolverBridge::new(sim, cfg.tick_sec, cfg.history_capacity)?;
    bridge.set_speculation_depth(cfg.speculation_depth);
    for (slot, id) in drivers.into_iter().enumerate() {
        bridge.bind_input(slot as u32, id)?;
    }
    Ok((bridge, n))
}
/// End-of-conversion DAC error and coherent bin-17 ENOB. Charge residual is
/// the largest observed supply/load charge imbalance at the bit boundaries.
#[derive(Clone, Debug)]
pub struct SarSweepReport {
    pub num_samples: usize,
    pub codes: Vec<u16>,
    pub max_code_diff: u16,
    pub max_dac_err_lsb: f64,
    pub enob_bits: f64,
    pub peak_droop_mv: f64,
    pub max_charge_residual_c: f64,
    pub committed_trajectory_hash: u64,
    pub event_hash: u64,
    pub metrics: BridgeMetrics,
    pub wall_time: Duration,
    pub trace: RecordedTrace,
}
/// Fundamental power from the coherent DFT bin. Parseval's identity supplies
/// the exact sum over all other AC bins (harmonics included).
fn enob(codes: &[u16]) -> f64 {
    let n = codes.len() as f64;
    let mean = codes.iter().map(|&c| f64::from(c)).sum::<f64>() / n;
    let (mut re, mut im, mut power) = (0., 0., 0.);
    for (i, &c) in codes.iter().enumerate() {
        let x = f64::from(c) - mean;
        let (s, c) = (std::f64::consts::TAU * 17. * i as f64 / n).sin_cos();
        re += x * c;
        im += x * s;
        power += x * x;
    }
    let fundamental = 2. * (re * re + im * im) / n;
    (10. * (fundamental / (power - fundamental)).log10() - 1.7609) / 6.0206
}

fn comparator(events: Vec<AmsBoundaryEvent>, high: &mut bool) {
    for e in events {
        *high = Logic::from_value(&e.drive.value) == Ok(Logic::High);
    }
}
/// Ten comparator decisions and one final DAC settle per sample. Codes use
/// only delivered comparator levels. Analog probes independently check the DAC
/// and the LDO capacitor's charge balance.
pub fn run_sar_sweep_standalone(
    cfg: &SarBenchConfig,
    inputs_lsb: &[f64],
) -> Result<SarSweepReport> {
    let start = Instant::now();
    let (mut b, n) = build_sar_sweep(cfg, inputs_lsb)?;
    let end = PhysTime::at(sar_end(cfg)?);
    b.stop_at(end)?;
    let mut trace = RecordedTrace {
        tick_sec: cfg.tick_sec,
        end,
        changes: vec![],
    };
    let mut codes = Vec::with_capacity(inputs_lsb.len());
    let mut high = b.simulator().guards[0].state() == Logic::High;
    let mut driven = 0u16;
    let mut gen = Generations::default();
    let mut tick = 0;
    let (mut dac, mut residual, mut droop) = (0f64, 0f64, 0f64);
    let measure = |bridge: &AnalogSolverBridge, residual: &mut f64, droop: &mut f64| {
        let (x, probes) = bridge.sealed_observations();
        *droop = droop.max(1. - probes[0].min_n);
        *residual = residual
            .max((cfg.c_ldo * (x[n.rail.0] - 1.) + probes[1].charge - probes[0].charge).abs());
    };
    let mut max_code_diff = 0;
    comparator(b.open(SvTick(0))?, &mut high);
    for &input in inputs_lsb {
        let mut code = 0;
        for round in 0..11 {
            let trial = if round < 10 {
                code | (1 << (9 - round))
            } else {
                code
            };
            let changes: Vec<_> = (0..10)
                .filter(|j| (driven ^ trial) & (1 << j) != 0)
                .map(|j| bit(j, trial & (1 << j) != 0))
                .collect();
            let mut phi = PhysTime::at(SvTick(tick));
            if !changes.is_empty() {
                comparator(gen.settle(&mut b, phi, &changes)?, &mut high);
                trace.changes.push(RecordedChange { at: phi, changes });
            }
            driven = trial;
            b.seal(SvTick(tick), phi)?;
            measure(&b, &mut residual, &mut droop);
            tick += cfg.bit_period_ticks;
            let next = SvTick(tick);
            let at = PhysTime::at(next);
            loop {
                match b.negotiate(Some(next), gen.value)? {
                    Certification::Clear(proofs) => {
                        b.recycle_proofs(proofs);
                        break;
                    }
                    Certification::Earliest(_) => break,
                    Certification::Pending => {}
                }
            }
            loop {
                match b.certify(phi, at, gen.value, &[cfg.cmp_part])? {
                    Certification::Clear(proofs) => {
                        b.recycle_proofs(proofs);
                        break;
                    }
                    Certification::Earliest(events) => {
                        phi = events[0].at;
                        comparator(events, &mut high);
                    }
                    Certification::Pending => {}
                }
            }
            comparator(b.open(next)?, &mut high);
            if round < 10 && !high {
                code = trial;
            }
            if round == 10 {
                dac = dac.max((b.voltage_at(at, n.top)? * 1024. - f64::from(code)).abs());
            }
        }
        max_code_diff = max_code_diff.max(code.abs_diff(input.floor().clamp(0., 1023.) as u16));
        codes.push(code);
    }
    b.seal(end.tick_rn()?, end)?;
    measure(&b, &mut residual, &mut droop);
    Ok(SarSweepReport {
        num_samples: codes.len(),
        enob_bits: enob(&codes),
        codes,
        max_code_diff,
        max_dac_err_lsb: dac,
        peak_droop_mv: 1e3 * droop,
        max_charge_residual_c: residual,
        committed_trajectory_hash: b.committed_trajectory_hash(),
        event_hash: b.event_hash(),
        metrics: b.metrics(),
        wall_time: start.elapsed(),
        trace,
    })
}
