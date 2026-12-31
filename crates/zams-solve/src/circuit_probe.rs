//! Stationary replay for large limiter banks. Residual probes and direct Newton
//! Jacobians share exact anchors. Unlimited samples use independent pin storage.
#![forbid(unsafe_code)]

use super::condense::{gather_slots, DirtySlots};
use super::*;
use crate::linear::{parallel_jobs, workers_for, CHUNK_CSC, CHUNK_ROWS};
use zams_osdi::{abi, InstanceEvalOutput, MappedStamp, OsdiArena, OsdiStateSnapshot};

/// Columns are assigned at registration, independently of evaluation order.
pub struct WaveformProbes<'a> {
    circuit: &'a Circuit,
    width: usize,
    differences: Vec<(usize, Node, Node)>,
    products: Vec<(usize, Node, Node, Node)>,
    resistors: Vec<(usize, Node, Node, f64, bool)>,
    mos: BTreeMap<usize, Vec<(usize, Option<usize>)>>,
    stamp: LocalStamp,
    native: BTreeMap<usize, Vec<(String, Vec<usize>)>>,
    local: Vec<f64>,
}

impl Circuit {
    /// Bind once per elaboration, then sample full transient or DC states.
    /// Use into_transient before stepping to include displacement current.
    /// A stand-alone state has only frozen-bias flows and operating variables.
    /// Register before modal reduction.
    pub fn waveform_probes(&self) -> WaveformProbes<'_> {
        WaveformProbes {
            circuit: self,
            width: 0,
            differences: Vec::new(),
            products: Vec::new(),
            resistors: Vec::new(),
            mos: BTreeMap::new(),
            stamp: LocalStamp::default(),
            native: BTreeMap::new(),
            local: Vec::new(),
        }
    }
}

/// A waveform plan with physical currents bound to accepted simulator history.
pub struct TransientWaveformProbes<'a> {
    bias: WaveformProbes<'a>,
    currents: Vec<(usize, Terminal)>,
}

impl TransientWaveformProbes<'_> {
    pub fn sample(&mut self, sim: &crate::Simulator, out: &mut [f64]) -> Result<()> {
        if out.len() != self.bias.width {
            return Err(error("waveform sample dimension mismatch"));
        }
        for &(col, terminal) in &self.currents {
            out[col] = sim.terminal_current(terminal)?;
        }
        self.bias.sample(&sim.x, out)
    }
}

impl<'a> WaveformProbes<'a> {
    /// Bind MOS1 currents and native terminal aliases to a simulator built
    /// from this elaboration. Other columns retain their bias definitions.
    pub fn into_transient(
        mut self,
        sim: &mut crate::Simulator,
    ) -> Result<TransientWaveformProbes<'a>> {
        let c = self.circuit;
        let mut currents = Vec::new();
        for (&index, fields) in &mut self.mos {
            let channel = c.core.mos1_group[index].0;
            let device = c.core.sens_devices.non_passives().iter()
                .position(|(_, d)| matches!(d, sens::Device::Mos1(_, _, parts) if parts.channel == channel))
                .map(TerminalDevice::Mos1)
                .ok_or_else(|| error("unknown MOS1 instance"))?;
            fields.retain(|&(col, pin)| {
                if let Some(pin) = pin {
                    currents.push((col, Terminal { device, pin }));
                }
                pin.is_none()
            });
        }
        self.mos.retain(|_, fields| !fields.is_empty());
        self.native.retain(|&index, fields| {
            fields.retain(|(name, columns)| {
                let Some(pin) = c.osdi_current_pin(index, name) else {
                    return true;
                };
                let device = TerminalDevice::Osdi(index);
                currents.extend(columns.iter().map(|&col| (col, Terminal { device, pin })));
                false
            });
            !fields.is_empty()
        });
        sim.track_terminal_currents(&currents.iter().map(|&(_, pin)| pin).collect::<Vec<_>>())?;
        Ok(TransientWaveformProbes {
            bias: self,
            currents,
        })
    }

    /// Required number of output values, including repeated columns.
    pub fn width(&self) -> usize {
        self.width
    }

    fn observe(&self, nodes: impl IntoIterator<Item = Node>) -> Result<()> {
        let c = self.circuit;
        for n in nodes {
            if n != GROUND && (n.0 >= c.core.init.len() || c.observe_node(Some(n)).is_none()) {
                return Err(error("unavailable waveform terminal"));
            }
        }
        Ok(())
    }

    /// Use GROUND as the reference for a single-ended voltage.
    pub fn voltage(&mut self, p: Node, n: Node) -> Result<()> {
        self.observe([p, n])?;
        self.differences.push((self.width, p, n));
        self.width += 1;
        Ok(())
    }

    fn branch(&self, name: &str) -> Result<Node> {
        self.circuit
            .branch(name)
            .ok_or_else(|| error(format!("unknown branch {name}")))
    }

    pub fn branch_current(&mut self, name: &str) -> Result<()> {
        self.voltage(self.branch(name)?, GROUND)
    }

    /// Signed power into a named voltage branch or winding.
    pub fn branch_power(&mut self, name: &str) -> Result<()> {
        let core = &self.circuit.core;
        let row = self.branch(name)?;
        // A parallel chord keeps its current but shares the tree's KVL.
        let (tree, sign) = core
            .flux_loops
            .get(&row)
            .map_or((row, 1.), |g| (g.tree, g.sign));
        let i = core
            .kvl
            .binary_search_by_key(&tree, |k| k.row)
            .map_err(|_| error("missing branch terminals"))?;
        let (_, _, p, n, _) = core.linear_branches[core.kvl[i].voltage_term];
        let (p, n) = if sign > 0. { (p, n) } else { (n, p) };
        self.observe([p, n, row])?;
        self.products.push((self.width, p, n, row));
        self.width += 1;
        Ok(())
    }

    /// Resistor indices follow builder registration order.
    pub fn resistor_current(&mut self, index: usize) -> Result<()> {
        self.resistor(index, false)
    }

    pub fn resistor_power(&mut self, index: usize) -> Result<()> {
        self.resistor(index, true)
    }

    fn resistor(&mut self, index: usize, power: bool) -> Result<()> {
        let core = &self.circuit.core;
        let Some(&(p, n, r)) = core.resistors.get(index) else {
            return Err(error("unknown resistor"));
        };
        // Match RAW's V²/R or I²/(1/R) rounding. A jumper's current
        // survives even when both endpoint voltages are identical.
        let (p, n, r) = if let Some(&row) = core.resistor_branches.get(&index) {
            if !power {
                return self.voltage(row, GROUND);
            }
            (row, GROUND, r.recip())
        } else {
            (p, n, r)
        };
        self.observe([p, n])?;
        self.resistors.push((self.width, p, n, r, power));
        self.width += 1;
        Ok(())
    }

    /// Intrinsic currents in mos_terminal_flows order. D/G/S/B are 0..4.
    pub fn mos1_current(&mut self, index: usize, terminal: usize) -> Result<()> {
        if terminal >= 4 {
            return Err(error("unknown MOS1 terminal"));
        }
        self.mos1(index, Some(terminal))
    }

    pub fn mos1_power(&mut self, index: usize) -> Result<()> {
        self.mos1(index, None)
    }

    fn mos1(&mut self, index: usize, pin: Option<usize>) -> Result<()> {
        let Some((_, model)) = self.circuit.core.mos1_group.get(index) else {
            return Err(error("unknown MOS1 instance"));
        };
        if !self.mos.contains_key(&index) {
            self.observe(model.terminals)?;
            self.stamp.f.reserve(4);
            self.stamp.q.reserve(4);
        }
        self.mos.entry(index).or_default().push((self.width, pin));
        self.width += 1;
        Ok(())
    }

    /// Use the same names and assembly indices as Circuit::dc_opvars.
    /// In particular, keep id/ig/is/ib distinct even on tied or grounded pins.
    pub fn osdi_opvar(&mut self, index: usize, name: &str) -> Result<()> {
        let Some(layout) = self.circuit.core.layouts.get(index) else {
            return Err(error("unknown OSDI instance"));
        };
        self.observe(layout.rows().iter().copied().map(Node))?;
        let fields = self.native.entry(index).or_default();
        if let Some((_, columns)) = fields.iter_mut().find(|(key, _)| key == name) {
            columns.push(self.width);
        } else {
            fields.push((name.to_owned(), vec![self.width]));
        }
        self.local
            .resize(self.local.len().max(layout.rows().len()), 0.);
        self.width += 1;
        Ok(())
    }

    /// Write every column in registration order. Discard output on error.
    pub fn sample(&mut self, x: &[f64], out: &mut [f64]) -> Result<()> {
        let c = self.circuit;
        if x.len() != c.core.init.len() || out.len() != self.width {
            return Err(error("waveform sample dimension mismatch"));
        }
        let read = |p| voltage(x, p);
        for &(col, p, n) in &self.differences {
            out[col] = read(p) - read(n);
        }
        for &(col, p, n, b) in &self.products {
            out[col] = (read(p) - read(n)) * read(b);
        }
        for &(col, p, n, r, power) in &self.resistors {
            let v = read(p) - read(n);
            out[col] = if power { v * v / r } else { v / r };
        }
        for (&i, columns) in &self.mos {
            let model = &c.core.mos1_group[i].1;
            let v = model.terminals.map(read);
            model.flow(&v, &mut self.stamp);
            let f = &self.stamp.f;
            for &(col, pin) in columns {
                out[col] = match pin {
                    Some(j) => f[j],
                    None => v.iter().zip(f).fold(0., |p, (v, i)| p + v * i),
                };
            }
        }
        if !self.native.is_empty() {
            let w = c.workspace.lock().unwrap();
            let Some(native) = &w.native else {
                return Err(error("no OSDI instances"));
            };
            let mut pool = native.pool.lock().unwrap();
            for (&i, fields) in &self.native {
                let rows = c.core.layouts[i].rows();
                let local = &mut self.local[..rows.len()];
                for (v, &row) in local.iter_mut().zip(rows) {
                    *v = x[row];
                }
                for group in fields.chunks(4) {
                    let names: [&str; 4] =
                        std::array::from_fn(|j| group.get(j).map_or("", |(s, _)| s));
                    let values = pool.devices[i]
                        .dc_opvars(local, names)
                        .map_err(native_error)?;
                    for ((name, columns), value) in group.iter().zip(values) {
                        let value =
                            value.ok_or_else(|| error(format!("missing OSDI output {name}")))?;
                        for &col in columns {
                            out[col] = value;
                        }
                    }
                }
            }
        }
        if !crate::linear::all_finite(out) {
            return Err(error("non-finite waveform sample"));
        }
        Ok(())
    }
}

pub(super) fn replayable_limiters(arenas: &[OsdiArena]) -> bool {
    !arenas.is_empty()
        && arenas.iter().all(|a| {
            let report = a.purity_report();
            a.num_states() > 0
                && a.stateless_instance()
                && !a.stamp_may_depend_on_time()
                && report.periodic_memoryless()
                && report.time_independent
                && report.repeatable
                && report.limiter_replays
        })
}

// Match the large-device batch boundaries in OSDI scatter, including at 1T.
const BATCH: usize = 64;
// A whole batch can be idle while its neighbor misses every lookup.
// Split callback work independently of the fixed summation order.
const JOB: usize = 16;
const DEFAULT_RADIUS: f64 = 0.0;
// An interior tangent can be approximate because the candidate still has
// to pass an unlimited SAMPLE and the voltage defect test. This does not
// change the opt-in policy for cross-stage affine probes.
const INTERIOR_RADIUS: f64 = 1e-6;
const DEFAULT_THETA: f64 = 0.1;

fn probe_theta(value: Option<&str>) -> f64 {
    value
        .and_then(|v| v.parse().ok())
        .filter(|r| (0.0..=1.0).contains(r))
        .unwrap_or(DEFAULT_THETA)
}

fn probe_radius(value: Option<&str>) -> f64 {
    value
        .and_then(|v| v.parse().ok())
        .filter(|r| (0.0..=1e-4).contains(r))
        .unwrap_or(DEFAULT_RADIUS)
}

/// Report each explicit override independently, using the solver's validated values.
pub fn probe_overrides() -> impl Iterator<Item = (&'static str, f64)> {
    use crate::solve_env::{INPUTS, PROBE_RADIUS, PROBE_THETA};

    let radius = INPUTS.probe_radius.as_deref();
    let theta = INPUTS.probe_theta.as_deref();
    [
        radius.map(|v| (PROBE_RADIUS, probe_radius(Some(v)))),
        theta.map(|v| (PROBE_THETA, probe_theta(Some(v)))),
    ]
    .into_iter()
    .flatten()
}

const CONDENSE_LIMITS: (f64, f64) = (50e-6, 0.05);
const SAMPLE_LIMITS: (f64, f64) = (10e-6, 0.01);

// Latch overrides before the first stage. In particular, an explicit zero
// must remain distinguishable from an unset radius when condense is enabled.
pub(super) fn affine_probe_limits(inputs: &crate::solve_env::SolveInputs) -> Option<(f64, f64)> {
    let radius = probe_radius(Some(inputs.probe_radius.as_deref()?));
    let theta = probe_theta(inputs.probe_theta.as_deref());
    Some((radius, theta))
}

impl Core {
    fn interior_probe_radius(&self, radius: f64, condense: bool) -> f64 {
        if condense || radius > 0. || self.affine_probe_limits.is_some_and(|(r, _)| r == 0.) {
            radius
        } else {
            INTERIOR_RADIUS
        }
    }

    pub(super) fn probe_limits(&self, fast: bool, condense: bool) -> Option<(f64, f64)> {
        // Only expose affine anchors that can be rebuilt on another worker.
        if !self.large_limiter_bank() {
            return None;
        }
        if condense {
            let (radius, theta) = self
                .affine_probe_limits
                .or(fast.then_some(CONDENSE_LIMITS))?;
            return (radius > 0.)
                .then_some((radius.min(CONDENSE_LIMITS.0), theta.min(CONDENSE_LIMITS.1)));
        }
        self.affine_probe_limits.filter(|&(radius, _)| radius > 0.)
    }
}

impl Circuit {
    pub(crate) fn affine_probe_limits(&self, condense: bool) -> Option<(f64, f64)> {
        self.core.probe_limits(self.fast_solve(), condense)
    }

    pub(crate) fn interior_probe_radius(&self, condense: bool) -> Option<f64> {
        self.core.large_limiter_bank().then(|| {
            let radius = self
                .affine_probe_limits(condense)
                .map_or(DEFAULT_RADIUS, |p| p.0);
            self.core.interior_probe_radius(radius, condense)
        })
    }

    pub(crate) fn sample_probe_limits(&self) -> (f64, f64) {
        SAMPLE_LIMITS
    }
}

#[derive(Debug)]
struct Job {
    // Keep the bias and limiter keys contiguous in callback order.
    inputs: Box<[u64]>,
    // Job-local offsets let the compact native lane list skip cache hits.
    offsets: Vec<[usize; 3]>,
    slopes: Vec<[f64; 2]>,
    anchors: Vec<[f64; 2]>,
    pin_count: usize,
    refreshed: u64,
    refresh_calls: u64,
    displaced: bool,
    sample_displaced: u64,
    // Only devices with a nonzero reactive slope need a new descriptor
    // fold on a coefficient change. A handoff always rebuilds this mask.
    reactive: u64,
    folded: u64,
    dirty: u64,
    limited: bool,
    bound: f64,
}

#[derive(Debug)]
pub(super) struct ProbeCache {
    devices: Vec<Device>,
    radius: f64,
    theta: f64,
    jacobian: Option<Jacobian>,
    jobs: Vec<Job>,
    rows: Vec<Row>,
    row_chunks: Vec<RowChunk>,
    row_pins: Vec<usize>,
    // One bit per device, including for a short final batch.
    dirty_batches: Vec<u64>,
    sums_valid: bool,
    rebuild_rows: bool,
    // Compact pin order. The row gather reads a single contiguous buffer.
    values: Vec<[f64; 4]>,
    pub(super) elapsed: std::time::Duration,
    pub(super) passes: u64,
    pub(super) samples: u64,
    sample_pins: Vec<[f64; 4]>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Reuse {
    Invalid,
    // A changed history only authorizes replay of this exact input at t.
    Transition(u64),
    Stationary,
}

#[derive(Debug)]
struct Device {
    image: OsdiStateSnapshot,
    voltage_rows: Box<[u32]>,
    displaced: bool,
    // Positive only for qualified Berkeley devices in opt-in caches.
    basin_limit: f64,
    // Only a pure anchor can stand in for an unlimited SAMPLE.
    unlimited: bool,
    key_len: usize,
    calls: u64,
    sample_calls: u64,
    reuse: Reuse,
    limited: bool,
    bound: f64,
}

impl Device {
    fn new(arena: &OsdiArena, basin_limit: f64) -> Self {
        Self {
            image: arena.snapshot_states(),
            voltage_rows: arena.scatter().local_to_external.clone().into_boxed_slice(),
            displaced: false,
            basin_limit,
            unlimited: false,
            key_len: arena.active_nodes() + 1 + arena.num_states(),
            calls: 0,
            sample_calls: 0,
            reuse: Reuse::Invalid,
            limited: false,
            bound: f64::INFINITY,
        }
    }

    fn prepare(
        &mut self,
        arena: &mut OsdiArena,
        input: &mut [u64],
        point: ProbePoint<'_>,
        accept_displacement: impl FnOnce(&OsdiArena, &[u32], &[u64]) -> bool,
    ) -> Result<bool> {
        let ProbePoint { x, t, gmin, .. } = point;
        let rows = self.voltage_rows.as_ref();
        let (bias, state) = input.split_at_mut(rows.len() + 1);
        let retry = point.same_stage && self.reuse == Reuse::Transition(t.to_bits());
        let stationary = self.reuse == Reuse::Stationary && (point.same_stage || point.persist);
        let candidate = (stationary || retry)
            .then(|| point.displacement(rows, bias))
            .flatten();
        if self.basin_limit > 0. {
            // Reject voltage and slope misses before reading history. A pure
            // callback needs only its output image to seed the next anchor.
            if let Some(displaced) = candidate {
                if !displaced || accept_displacement(arena, rows, bias) {
                    let history = arena.state_slice();
                    let anchor = self.image.state_values();
                    let exact = matches_bits(state, history);
                    if (!displaced && exact)
                        || (point.radius > 0. && in_bsim4_basin(history, anchor, self.basin_limit))
                    {
                        if !exact {
                            arena.restore(&self.image).map_err(native_error)?;
                        }
                        self.displaced = displaced;
                        return Ok(false);
                    }
                }
            }
        } else {
            // Borrow the input bits and keep the saved output intact for a retry.
            let history = arena.state_slice();
            if let Some(displaced) = candidate {
                if matches_bits(state, history)
                    && (!displaced || (stationary && accept_displacement(arena, rows, bias)))
                {
                    if retry {
                        arena.restore(&self.image).map_err(native_error)?;
                    }
                    self.displaced = displaced;
                    return Ok(false);
                }
            }
            for (dst, v) in state.iter_mut().zip(history) {
                *dst = v.to_bits();
            }
        }
        self.unlimited = false;
        self.displaced = false;
        self.calls += 1;
        self.reuse = Reuse::Invalid;
        for (dst, &i) in bias.iter_mut().zip(rows) {
            *dst = x[i as usize].to_bits();
        }
        bias[rows.len()] = gmin.to_bits();
        Ok(true)
    }
}

fn bsim4_basin_eligible(recipe: &osdi::ArenaRecipe) -> Option<f64> {
    let dtemp = recipe
        .instance
        .iter()
        .rev()
        .find(|(name, _)| name.eq_ignore_ascii_case("dtemp"))
        .map_or(0., |(_, v)| *v);
    let temp_k = recipe.temp_c + 273.15 + dtemp;
    (recipe.model.eq_ignore_ascii_case("bsim4_ecl")
        && temp_k.is_finite()
        && temp_k >= 50.
        && recipe.inputs.numeric.iter().all(|(name, bits)| {
            !name.eq_ignore_ascii_case("rdsmod") || matches!(f64::from_bits(*bits), 0. | 1.)
        }))
    .then(|| (temp_k * 1.380649e-23 / 1.602176634e-19).min(5e-3))
}

fn in_bsim4_basin(history: &[f64], anchor: &[f64], limit: f64) -> bool {
    if history.len() != 12 || anchor.len() != 12 {
        return false;
    }
    // b4ld selects the branch from incoming VDS (including -0 as forward).
    // With rdsMod=1 it negates VSES in forward mode and VDES in reverse.
    let negated = if history[3] >= 0. { 9 } else { 10 };
    [anchor[3], anchor[9], anchor[10], -anchor[negated]]
        .into_iter()
        .all(|v| (-0.45..=3.45).contains(&v))
        && history
            .iter()
            .zip(anchor)
            .all(|(h, s)| (h - s).abs() <= limit && (h != s || h.to_bits() == s.to_bits()))
}

fn can_publish_unlimited(anchor: &[f64], basin_limit: f64) -> bool {
    // An exact hit bypasses the limiter. The outgoing VDS must therefore
    // select a safe branch when this image becomes the next history.
    basin_limit == 0. || in_bsim4_basin(anchor, anchor, basin_limit)
}

#[derive(Clone, Copy)]
struct ProbePoint<'a> {
    x: &'a [f64],
    t: f64,
    gmin: f64,
    k: Option<f64>,
    same_stage: bool,
    persist: bool,
    refold: bool,
    k_changed: bool,
    split: bool,
    radius: f64,
    theta: f64,
}

impl ProbePoint<'_> {
    fn displacement(self, rows: &[u32], bias: &[u64]) -> Option<bool> {
        if bias[rows.len()] != self.gmin.to_bits() {
            return None;
        }
        let mut displaced = false;
        for (&i, &bits) in rows.iter().zip(bias) {
            let i = i as usize;
            if self.x[i].to_bits() != bits {
                let dv = self.x[i] - f64::from_bits(bits);
                // Opposite signed zeros and moves onto zero need a callback.
                if self.x[i] == 0. || dv == 0. || !dv.is_finite() || dv.abs() > self.radius {
                    return None;
                }
                displaced = true;
            }
        }
        Some(displaced)
    }

    fn predict(
        self,
        a: &OsdiArena,
        rows: &[u32],
        bias: &[u64],
        pins: &mut [[f64; 4]],
        slopes: &[[f64; 2]],
        anchors: &[[f64; 2]],
    ) -> bool {
        // Use the pin buffer as scratch. A rejected prediction is
        // overwritten by the callback before any row can read it.
        pins.fill([0.; 4]);
        for (&(r, c), &[jr, jq]) in a.scatter().jacobian.iter().zip(slopes) {
            if r == abi::GROUND || c == abi::GROUND {
                continue;
            }
            let dv = self.x[rows[c as usize] as usize] - f64::from_bits(bias[c as usize]);
            if dv != 0. {
                let dst = &mut pins[r as usize];
                dst[0] += jr * dv;
                dst[1] += jq * dv;
            }
        }
        pins.iter()
            .zip(anchors)
            .all(|(delta, &anchor)| self.within_slope(anchor, delta[0], delta[1]))
    }

    fn stamp(self) -> MappedStamp {
        if self.k.is_none() && self.radius == 0. {
            MappedStamp::Residual
        } else {
            MappedStamp::Newton
        }
    }

    fn within_slope(self, [f, q]: [f64; 2], df: f64, dq: f64) -> bool {
        let within = |anchor: f64, change: f64| {
            anchor.is_finite() && change.abs() <= self.theta * (1e-12 + 1e-4 * anchor.abs())
        };
        within(f, df)
            && match self.k {
                Some(k) => within(k * q, k * dq),
                // Residual-only callers don't supply k. Drop the absolute
                // allowance so this bound holds for every stage coefficient.
                None => q.is_finite() && dq.abs() <= self.theta * (1e-4 * q.abs()),
            }
    }
}

impl Job {
    fn store(
        &mut self,
        i: usize,
        values: &mut [[f64; 4]],
        out: InstanceEvalOutput<'_>,
    ) -> (bool, f64, bool) {
        let [_, pin, first] = self.offsets[i];
        let mut corrected = false;
        for (j, dst) in values[pin..pin + out.f.len()].iter_mut().enumerate() {
            let lr = out.lim_rhs_resist[j];
            let lq = out.lim_rhs_react[j];
            corrected |= lr != 0. || lq != 0.;
            *dst = [out.f[j], out.q[j], lr, lq];
            if !self.anchors.is_empty() {
                self.anchors[pin + j] = [out.f[j], out.q[j]];
            }
        }
        for (j, &jr) in out.jr.iter().enumerate() {
            self.slopes[first + j] = [jr, out.jq[j]];
        }
        (
            out.limited,
            out.bound_step.unwrap_or(f64::INFINITY),
            corrected,
        )
    }

    fn sample(
        &mut self,
        devices: &mut [Device],
        arenas: &mut [OsdiArena],
        values: &mut [[f64; 4]],
        local: &mut [f64],
        point: ProbePoint<'_>,
        confirm: bool,
    ) -> Result<()> {
        let mut lanes = [const { None }; JOB];
        let mut verify = 0u64;
        let mut count = 0;
        self.refreshed = 0;
        // Confirmation immediately follows the read-only balance check.
        // The first pass already wrote every unshifted pin and local charge.
        if confirm && self.sample_displaced == 0 {
            return Ok(());
        }
        if !confirm {
            self.limited = false;
            self.bound = f64::INFINITY;
            self.sample_displaced = 0;
        }
        for (i, (d, arena)) in devices.iter_mut().zip(&mut *arenas).enumerate() {
            if confirm {
                if self.sample_displaced & (1 << i) == 0 {
                    continue;
                }
            } else if d.reuse == Reuse::Stationary {
                let [key, pin, first] = self.offsets[i];
                let rows = &d.voltage_rows;
                let bias = &self.inputs[key..key + rows.len() + 1];
                let pins = &mut values[pin..pin + rows.len()];
                let anchors = &self.anchors[pin..];
                if let Some(moved) = point.displacement(rows, bias) {
                    // ENABLE_LIM can change the result even without a
                    // correction (e.g. reverse-bias voltage reconstruction).
                    // Check the unlimited law at the identical input first.
                    let state = &self.inputs[key + bias.len()..key + d.key_len];
                    let exact_history = if d.basin_limit > 0. {
                        if !moved {
                            arena.restore(&d.image).map_err(native_error)?;
                        }
                        true
                    } else {
                        matches_bits(state, arena.state_slice())
                    };
                    if !moved && exact_history && !d.unlimited {
                        verify |= 1 << i;
                    }
                    if d.unlimited
                        && exact_history
                        && (!moved
                            || point.predict(
                                arena,
                                rows,
                                bias,
                                pins,
                                &self.slopes[first..],
                                anchors,
                            ))
                    {
                        if moved {
                            // Confirmation supplies the actual step bound.
                            self.sample_displaced |= 1 << i;
                        } else {
                            self.bound = self.bound.min(d.bound);
                        }
                        for ((dst, anchor), q) in
                            pins.iter_mut().zip(anchors).zip(&mut local[pin..])
                        {
                            for j in 0..2 {
                                dst[j] = if moved && dst[j] != 0. {
                                    anchor[j] + dst[j]
                                } else {
                                    anchor[j]
                                };
                            }
                            dst[2] = dst[0].abs();
                            *q = dst[1];
                        }
                        continue;
                    }
                }
            }
            self.refreshed |= 1 << i;
            d.sample_calls += 1;
            lanes[count] = Some((i, arena));
            count += 1;
        }
        if count > 0 {
            OsdiArena::eval_mapped_batch_indexed(
                lanes.into_iter().take(count).flatten(),
                point.x,
                |i| &devices[i].voltage_rows,
                point.t,
                abi::ANALYSIS_TRAN,
                point.gmin,
                MappedStamp::Residual,
                |i, out| {
                    let pin = self.offsets[i][1];
                    let bound = out.bound_step.unwrap_or(f64::INFINITY);
                    if out.limited || bound.to_bits() != devices[i].bound.to_bits() {
                        verify &= !(1 << i);
                    }
                    for (j, (dst, (&f, &q))) in values[pin..]
                        .iter_mut()
                        .zip(out.f.iter().zip(out.q))
                        .enumerate()
                    {
                        *dst = [f, q, f.abs(), 0.];
                        local[pin + j] = q;
                        if verify & (1 << i) != 0
                            && self.anchors[pin + j].map(f64::to_bits) != [f.to_bits(), q.to_bits()]
                        {
                            verify &= !(1 << i);
                        }
                    }
                    self.limited |= out.limited;
                    self.bound = self.bound.min(bound);
                },
            )
            .map_err(native_error)?;
            while verify != 0 {
                let i = verify.trailing_zeros() as usize;
                verify &= verify - 1;
                let d = &mut devices[i];
                let history = arenas[i].state_slice();
                let key = self.offsets[i][0];
                let state = &self.inputs[key + d.voltage_rows.len() + 1..key + d.key_len];
                d.unlimited = matches_bits(state, history);
            }
        }
        Ok(())
    }

    fn run<const N: usize>(
        &mut self,
        devices: &mut [Device],
        arenas: &mut [OsdiArena],
        layouts: &[osdi::BoundLayout],
        values: &mut [[f64; 4]],
        folded: &mut [[f64; N]],
        point: ProbePoint<'_>,
    ) -> Result<()> {
        self.refresh_calls = 0;
        self.displaced = false;
        let mut misses = 0u64;
        let mut dirty = 0u64;
        let mut lanes = [const { None }; JOB];
        let mut count = 0;
        for (i, (d, arena)) in devices.iter_mut().zip(&mut *arenas).enumerate() {
            let [key, pin, first] = self.offsets[i];
            let input = &mut self.inputs[key..key + d.key_len];
            let displaced = d.displaced;
            let pins = &mut values[pin..pin + d.voltage_rows.len()];
            let miss = d.prepare(arena, input, point, |a, rows, bias| {
                point.predict(
                    a,
                    rows,
                    bias,
                    pins,
                    &self.slopes[first..],
                    &self.anchors[pin..],
                )
            })?;
            if miss {
                misses |= 1 << i;
                lanes[count] = Some((i, arena));
                count += 1;
            } else if displaced || d.displaced {
                self.displaced |= d.displaced;
                // Always start from the exact anchor, including on a return
                // to the original bias. Preserve either sign of zero.
                dirty |= 1 << i;
                for (dst, anchor) in pins.iter_mut().zip(&self.anchors[pin..]) {
                    for j in 0..2 {
                        dst[j] = if d.displaced && dst[j] != 0. {
                            anchor[j] + dst[j]
                        } else {
                            anchor[j]
                        };
                    }
                }
            }
        }
        if count != 0 {
            let mut status = [(false, f64::INFINITY, false); JOB];
            OsdiArena::eval_mapped_batch_indexed(
                lanes.into_iter().take(count).flatten(),
                point.x,
                |i| &devices[i].voltage_rows,
                point.t,
                abi::ANALYSIS_TRAN | abi::ENABLE_LIM,
                point.gmin,
                // A chord may decline after a successful callback. Keep
                // the derivatives needed to rebuild at this very iterate.
                if self.slopes.is_empty() {
                    point.stamp()
                } else {
                    MappedStamp::Newton
                },
                |i, out| {
                    status[i] = self.store(i, values, out);
                },
            )
            .map_err(native_error)?;
            for (i, (d, a)) in devices.iter_mut().zip(arenas).enumerate() {
                if misses & (1 << i) == 0 {
                    continue;
                }
                let (limited, bound, corrected) = status[i];
                d.limited = limited;
                d.bound = bound;
                if !limited && !corrected {
                    if d.basin_limit > 0. {
                        // Incoming VDS can select reverse reconstruction even
                        // when all outgoing voltages are positive. Publish only
                        // the full unlimited stamp used by checkpoint replay.
                        let out = a
                            .eval_mapped_stamp(
                                point.x,
                                &d.voltage_rows,
                                point.t,
                                abi::ANALYSIS_TRAN,
                                point.gmin,
                                MappedStamp::Newton,
                            )
                            .map_err(native_error)?;
                        let (limited, bound, corrected) = self.store(i, values, out);
                        d.calls += 1;
                        self.refresh_calls += 1;
                        d.limited = limited;
                        d.bound = bound;
                        if limited || corrected {
                            continue;
                        }
                    }
                    a.snapshot_states_into(&mut d.image);
                    let start = self.offsets[i][0];
                    let state =
                        &mut self.inputs[start + layouts[i].rows().len() + 1..start + d.key_len];
                    d.reuse = if d.basin_limit > 0. {
                        if !can_publish_unlimited(d.image.state_values(), d.basin_limit) {
                            continue;
                        }
                        d.unlimited = true;
                        for (dst, v) in state.iter_mut().zip(d.image.state_values()) {
                            *dst = v.to_bits();
                        }
                        Reuse::Stationary
                    } else if matches_bits(state, d.image.state_values()) {
                        Reuse::Stationary
                    } else {
                        Reuse::Transition(point.t.to_bits())
                    };
                }
            }
        }
        if let Some(k) = point.k {
            self.folded = if point.refold {
                (1 << layouts.len()) - 1
            } else if point.k_changed && !point.split {
                misses | self.reactive
            } else {
                misses
            };
            let mut pending = self.folded;
            self.reactive &= !pending;
            while pending != 0 {
                let i = pending.trailing_zeros() as usize;
                pending &= pending - 1;
                let first = self.offsets[i][2];
                // Strict replay follows native per-descriptor rounding. With
                // certified reuse the two reductions are independent of k.
                for (j, (_, _, reactive)) in layouts[i].entries().enumerate() {
                    let [jr, jq] = self.slopes[first + j];
                    if reactive && jq != 0. {
                        self.reactive |= 1 << i;
                    }
                    let dst = &mut folded[first + j];
                    dst[0] = if N == 1 && reactive { jr + k * jq } else { jr };
                    if N == 2 {
                        dst[1] = if reactive { jq } else { 0. };
                    }
                }
            }
        }
        self.refreshed = misses;
        self.dirty = misses | dirty;
        // A limited stamp never publishes a reusable key.
        self.limited = misses != 0 && devices.iter().any(|d| d.limited);
        self.bound = devices
            .iter()
            .map(|d| d.bound)
            .fold(f64::INFINITY, f64::min);
        Ok(())
    }
}

fn matches_bits(bits: &[u64], values: &[f64]) -> bool {
    bits.iter().copied().eq(values.iter().map(|v| v.to_bits()))
}

#[derive(Debug, Default)]
struct RowChunk {
    corrected: bool,
    corrections: Vec<(usize, [f64; 2])>,
}

// Private rows have a rounding boundary at each batch. For other rows
// cache the running sum at batch boundaries in scatter color order.
#[derive(Debug)]
struct BatchSum<const N: usize> {
    batch: usize,
    contributors: u64,
    end: usize,
    sum: [f64; N],
}

#[derive(Debug)]
struct Row<const N: usize = 4> {
    pins: std::ops::Range<usize>,
    batches: Box<[BatchSum<N>]>,
    private: bool,
}

impl Row {
    fn sample(&self, pins: &[usize], values: &[[f64; 4]]) -> [f64; 3] {
        let pins = &pins[self.pins.clone()];
        let reduce = |terms: &[usize]| {
            let mut sum = [0.; 3];
            for &pin in terms {
                for (a, v) in sum.iter_mut().zip(values[pin]) {
                    *a += v;
                }
            }
            sum
        };
        if !self.private {
            return reduce(pins);
        }
        let mut total = [0.; 3];
        let mut start = 0;
        for batch in &self.batches {
            for (a, v) in total.iter_mut().zip(reduce(&pins[start..batch.end])) {
                *a += v;
            }
            start = batch.end;
        }
        total
    }
}

impl<const N: usize> Row<N> {
    fn prepare(
        mut terms: Vec<(usize, usize)>,
        private: bool,
        colors: &[usize],
        pins: &mut Vec<usize>,
    ) -> Self {
        // Terms arrive in device order. For short derivative rows, the
        // reverse incidence already skips every clean coordinate.
        let single = terms.len() >= JOB && terms[0].0 / BATCH == terms.last().unwrap().0 / BATCH;
        if !private && !single {
            terms.sort_by_key(|&(i, _)| colors[i / BATCH]);
        }
        let batches = if N == 4 || private || single {
            let mut end = 0;
            terms
                .chunk_by(|a, b| a.0 / BATCH == b.0 / BATCH)
                .map(|group| {
                    end += group.len();
                    BatchSum {
                        batch: group[0].0 / BATCH,
                        contributors: group
                            .iter()
                            .fold(0, |mask, &(i, _)| mask | (1 << (i % BATCH))),
                        end,
                        sum: [0.; N],
                    }
                })
                .collect()
        } else {
            Box::default()
        };
        // Keep the pin stream compact and contiguous across rows.
        let start = pins.len();
        pins.extend(terms.into_iter().map(|(_, pin)| pin));
        Self {
            pins: start..pins.len(),
            batches,
            private,
        }
    }

    fn sum(&mut self, pins: &[usize], values: &[[f64; N]], dirty: &[u64]) -> [f64; N] {
        let pins = &pins[self.pins.clone()];
        let reduce = |mut sum: [f64; N], terms: &[usize]| {
            for &pin in terms {
                for (a, v) in sum.iter_mut().zip(values[pin]) {
                    *a += v;
                }
            }
            sum
        };
        if self.batches.is_empty() {
            return reduce([0.; N], pins);
        }
        if let [only] = &mut *self.batches {
            if dirty[only.batch] & only.contributors != 0 {
                only.sum = reduce([0.; N], pins);
            }
            return only.sum;
        }
        let mut sum = [0.; N];
        let mut start = 0;
        let mut refresh_suffix = false;
        for group in &mut self.batches {
            let changed = dirty[group.batch] & group.contributors != 0;
            if self.private {
                if changed {
                    group.sum = reduce([0.; N], &pins[start..group.end]);
                }
                for (a, v) in sum.iter_mut().zip(group.sum) {
                    *a += v;
                }
            } else {
                // No intermediate rounding boundary on a shared color row.
                refresh_suffix |= changed;
                if refresh_suffix {
                    group.sum = reduce(sum, &pins[start..group.end]);
                }
                sum = group.sum;
            }
            start = group.end;
        }
        sum
    }
}

// The direct CSC path has one accumulator per coordinate. Keep the
// descriptor streams separate from the four per-pin residual fields.
#[derive(Debug)]
struct Jacobian {
    last_t: Option<u64>,
    last_k: Option<f64>,
    valid_jr: bool,
    handoff: bool,
    dirty_batches: Vec<u64>,
    columns: Columns,
}

#[derive(Debug)]
enum Columns {
    Strict(Descriptors<1>),
    Split(Descriptors<2>),
}

#[derive(Debug)]
struct Descriptors<const N: usize> {
    slots: Vec<Vec<DeviceSlot<N>>>,
    // Batch -> (device mask, chunk-local slot index plus chunk base).
    targets: Vec<Vec<(u64, usize)>>,
    dirty_slots: DirtySlots,
    passive_caps: Vec<Vec<(usize, usize, f64)>>,
    indices: Vec<usize>,
    values: Vec<[f64; N]>,
}

#[derive(Debug)]
struct DeviceSlot<const N: usize> {
    offset: usize,
    csr: usize,
    // Keep the device reduction separate from frozen G, which another
    // writer can invalidate independently of the device slopes.
    device: [f64; N],
    capacitance: Option<f64>,
    row: Row<N>,
}

struct Overlay<'a> {
    native: &'a mut Native,
    linear: &'a [(usize, f64)],
    dirty_batches: &'a [u64],
    workers: usize,
    refold: bool,
    rebuild: bool,
    full: bool,
    k: f64,
}

impl<const N: usize> Descriptors<N> {
    fn new(core: &Core, a: &Matrix, rc: &RcStamp, colors: &[usize]) -> Self {
        let csc = crate::sparse_lu::CscPattern::from_matrix(a)
            .unwrap()
            .csr_to_csc;
        let mut terms = vec![Vec::new(); a.nnz()];
        let mut count = 0;
        for (id, layout) in core.layouts.iter().enumerate() {
            for (r, c, _) in layout.entries() {
                if r != GROUND && c != GROUND {
                    terms[csc[a.slot(r.0, c.0)]].push((id, count));
                }
                count += 1;
            }
        }
        let mut indices = Vec::with_capacity(count);
        let mut targets = vec![Vec::new(); colors.len()];
        // Only device coordinates require an ordered overlay after the
        // parallel PEX stamp. Bind their G and C once, in CSC order.
        let mut slots: Vec<Vec<DeviceSlot<N>>> = (0..a.nnz().div_ceil(CHUNK_CSC))
            .map(|_| Vec::new())
            .collect();
        let mut csr = vec![0; csc.len()];
        for (i, &dst) in csc.iter().enumerate() {
            csr[dst] = i;
        }
        let mut passive_caps = vec![Vec::new(); slots.len()];
        for (slot, c) in rc.capacitance() {
            let dst = csc[slot];
            if terms[dst].is_empty() {
                passive_caps[dst / CHUNK_CSC].push((dst % CHUNK_CSC, slot, c));
            }
        }
        for (dst, terms) in terms.into_iter().enumerate() {
            if terms.is_empty() {
                continue;
            }
            let chunk = dst / CHUNK_CSC;
            // Bit positions address the packed slot list within each
            // CSC chunk. Multiple batches can dirty the same bit.
            let index = chunk * CHUNK_CSC + slots[chunk].len();
            let mut owners = 0;
            for group in terms.chunk_by(|a, b| a.0 / BATCH == b.0 / BATCH) {
                let mask = group
                    .iter()
                    .fold(0, |mask, &(i, _)| mask | (1 << (i % BATCH)));
                targets[group[0].0 / BATCH].push((mask, index));
                owners += 1;
            }
            let private = owners > 4;
            let csr = csr[dst];
            slots[chunk].push(DeviceSlot {
                offset: dst % CHUNK_CSC,
                csr,
                device: [0.; N],
                capacitance: rc.slots.binary_search(&csr).ok().map(|i| rc.gc[i].1),
                row: Row::prepare(terms, private, colors, &mut indices),
            });
        }
        Self {
            slots,
            targets,
            dirty_slots: DirtySlots::new(a.nnz()),
            passive_caps,
            indices,
            values: vec![[0.; N]; count],
        }
    }

    fn stamp(&mut self, overlay: Overlay<'_>) -> Result<()> {
        let Overlay {
            native,
            linear,
            dirty_batches,
            workers,
            refold,
            rebuild,
            full,
            k,
        } = overlay;
        let lanes = workers_for(workers, native.jr.len(), CHUNK_CSC);
        let dirty = if refold {
            None
        } else {
            self.dirty_slots.clear();
            for (&bits, targets) in dirty_batches.iter().zip(&self.targets) {
                if bits != 0 {
                    for &(mask, index) in targets {
                        if bits & mask != 0 {
                            self.dirty_slots.mark(index);
                        }
                    }
                }
            }
            Some(&self.dirty_slots)
        };
        let lanes = if rebuild {
            lanes
        } else {
            self.dirty_slots.cap_lanes(lanes, CHUNK_CSC)
        };
        let chunks = self
            .slots
            .iter_mut()
            .zip(native.jr.chunks_mut(CHUNK_CSC))
            .enumerate();
        parallel_jobs(chunks, lanes, |(chunk, (slots, output))| {
            if rebuild && !full {
                // Frozen G is still valid. Recreate each passive G+kC
                // from zero, never by subtracting a rounded old k*C.
                for &(offset, csr, c) in &self.passive_caps[chunk] {
                    output[offset] = (0. + linear[csr].1) + k * c;
                }
            }
            // A new k needs every output, but only the dirty slots need
            // to read device descriptors. Both streams are in CSC order.
            let start = chunk * CHUNK_CSC;
            let mut changed = dirty.map(|set| set.indices(start, slots.len()).peekable());
            gather_slots(
                if rebuild { None } else { dirty },
                start,
                slots.len(),
                |i| {
                    let slot = &mut slots[i];
                    if !rebuild
                        || changed
                            .as_mut()
                            .is_none_or(|it| it.next_if_eq(&i).is_some())
                    {
                        slot.device = slot.row.sum(&self.indices, &self.values, dirty_batches);
                    }
                    let g = slot.device[0] + linear[slot.csr].1;
                    output[slot.offset] = if N == 2 {
                        g + k * (slot.device[1] + slot.capacitance.unwrap_or(0.))
                    } else if let Some(c) = slot.capacitance {
                        g + k * c
                    } else {
                        g
                    };
                    Ok(())
                },
            )
        })?;
        Ok(())
    }
}

impl ProbeCache {
    pub(super) fn new(
        core: &Core,
        arenas: &osdi::Arenas,
        matrix: Option<(&Matrix, &RcStamp)>,
        fast: bool,
        condense: bool,
    ) -> Self {
        let (radius, theta) = core
            .probe_limits(fast, condense)
            .unwrap_or((DEFAULT_RADIUS, DEFAULT_THETA));
        let anchors = core.interior_probe_radius(radius, condense) > 0.;
        Self::build(core, arenas, matrix, radius, theta, anchors)
    }

    #[cfg(test)]
    fn with_limits(
        core: &Core,
        arenas: &osdi::Arenas,
        matrix: Option<(&Matrix, &RcStamp)>,
        radius: f64,
        theta: f64,
    ) -> Self {
        Self::build(core, arenas, matrix, radius, theta, true)
    }

    fn build(
        core: &Core,
        arenas: &osdi::Arenas,
        matrix: Option<(&Matrix, &RcStamp)>,
        radius: f64,
        theta: f64,
        anchors: bool,
    ) -> Self {
        let devices: Vec<_> = arenas
            .devices
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let basin_limit = if radius > 0. && core.replayable_limiters && a.num_states() == 12
                {
                    core.recipes
                        .get(i)
                        .and_then(|(r, _)| bsim4_basin_eligible(r))
                        .unwrap_or(0.)
                } else {
                    0.
                };
                Device::new(a, basin_limit)
            })
            .collect();
        let mut pins = 0;
        let mut terms = vec![Vec::new(); core.init.len()];
        // The direct path has no charge projection. Reconstruct the greedy
        // coloring once, including derivative conflicts even on a residual
        // visit. A slot shared by >4 batches is reduced in batch order.
        let mut batches = Vec::new();
        let mut owners = BTreeMap::new();
        for (batch, group) in core.layouts.chunks(BATCH).enumerate() {
            let mut slots = Vec::new();
            for (j, layout) in group.iter().enumerate() {
                let id = batch * BATCH + j;
                for &i in layout.rows() {
                    terms[i].push((id, pins));
                    pins += 1;
                    slots.push((i, usize::MAX, false));
                }
                for (r, c, q) in layout.entries() {
                    if r != GROUND && c != GROUND {
                        slots.push((r.0, c.0, false));
                        if q {
                            slots.push((r.0, c.0, true));
                        }
                    }
                }
            }
            slots.sort_unstable();
            slots.dedup();
            for &s in &slots {
                owners.entry(s).or_insert_with(Vec::new).push(batch);
            }
            batches.push(slots);
        }
        let mut colors = vec![usize::MAX; batches.len()];
        let mut used = vec![false; colors.len()];
        for (id, slots) in batches.iter().enumerate() {
            used.fill(false);
            for s in slots {
                let group = &owners[s];
                if group.len() <= 4 {
                    for &prev in group.iter().take_while(|&&b| b < id) {
                        used[colors[prev]] = true;
                    }
                }
            }
            colors[id] = used.iter().position(|&v| !v).unwrap();
        }
        let mut row_pins = Vec::with_capacity(pins);
        let rows = terms
            .into_iter()
            .enumerate()
            .map(|(i, row)| {
                let private = owners
                    .get(&(i, usize::MAX, false))
                    .is_some_and(|v| v.len() > 4);
                Row::prepare(row, private, &colors, &mut row_pins)
            })
            .collect();
        let jacobian = matrix.map(|(a, rc)| Jacobian {
            last_t: None,
            last_k: None,
            valid_jr: false,
            handoff: false,
            dirty_batches: vec![0; batches.len()],
            columns: if radius > 0. {
                Columns::Split(Descriptors::new(core, a, rc, &colors))
            } else {
                Columns::Strict(Descriptors::new(core, a, rc, &colors))
            },
        });
        Self {
            jacobian,
            radius,
            theta,
            jobs: devices
                .chunks(JOB)
                .zip(core.layouts.chunks(JOB))
                .map(|(group, layouts)| {
                    let (mut size, mut pins, mut entries) = (0, 0, 0);
                    let offsets = group
                        .iter()
                        .zip(layouts)
                        .map(|(d, l)| {
                            let offset = [size, pins, entries];
                            size += d.key_len;
                            pins += l.rows().len();
                            entries += l.entries().len();
                            offset
                        })
                        .collect();
                    let tangent = matrix.is_some() || core.large_limiter_bank() || radius > 0.;

                    Job {
                        inputs: vec![0; size].into_boxed_slice(),
                        offsets,
                        slopes: vec![[0.; 2]; if tangent { entries } else { 0 }],
                        anchors: vec![[0.; 2]; if anchors { pins } else { 0 }],
                        pin_count: pins,
                        refreshed: 0,
                        refresh_calls: 0,
                        displaced: false,
                        sample_displaced: 0,
                        reactive: 0,
                        folded: 0,
                        dirty: 0,
                        limited: false,
                        bound: f64::INFINITY,
                    }
                })
                .collect(),
            devices,
            rows,
            row_chunks: core
                .init
                .chunks(CHUNK_ROWS)
                .map(|_| RowChunk::default())
                .collect(),
            row_pins,
            dirty_batches: vec![u64::MAX; batches.len()],
            sums_valid: false,
            rebuild_rows: false,
            values: vec![[0.; 4]; pins],
            elapsed: Default::default(),
            passes: 0,
            samples: 0,
            sample_pins: Vec::new(),
        }
    }

    pub(super) fn had_displaced_hits(&self) -> bool {
        self.sums_valid && self.jobs.iter().any(|j| j.displaced)
    }

    pub(super) fn record_calls(&self, stats: &mut [TralArenaStats]) {
        for (s, d) in stats.iter_mut().zip(&self.devices) {
            s.active_evals += d.calls + d.sample_calls;
        }
    }

    pub(super) fn evaluate(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        n: &mut Native,
        workers: usize,
        t: f64,
        x: &[f64],
    ) -> Result<bool> {
        // An entry probe may replace an unlimited endpoint sample. Retire
        // its generation before either replay or a callback writes limiter
        // state. A rejected trial must restore the saved image even when
        // the caller passes the very same Arc back to Native::restore.
        if n.generation.is_some() {
            n.begin_cached_jacobian(t, x, core.gmin, arenas)?;
        }
        let corrected = self.gather(
            core,
            arenas,
            n,
            workers,
            ProbePoint {
                x,
                t,
                gmin: core.gmin,
                k: None,
                same_stage: true,
                persist: true,
                refold: false,
                k_changed: false,
                split: false,
                theta: self.theta,
                radius: self.radius,
            },
        )?;
        Ok(n.limited || corrected)
    }

    // Keep the endpoint separate from both Newton's incremental row sums
    // and the original tangent. Residual misses have no derivatives.
    pub(super) fn sample_unlimited(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        n: &mut Native,
        t: f64,
        x: &[f64],
        confirm: bool,
    ) -> Result<bool> {
        let _eval = crate::profiling::Stage::Eval.enter();
        let start = Instant::now();
        n.begin_cached_jacobian(t, x, core.gmin, arenas)?;
        let point = ProbePoint {
            x,
            t,
            gmin: core.gmin,
            k: None,
            same_stage: false,
            persist: true,
            refold: false,
            k_changed: false,
            split: false,
            radius: self.radius.min(SAMPLE_LIMITS.0),
            theta: self.theta.min(SAMPLE_LIMITS.1),
        };
        self.sample_pins.resize(self.values.len(), [0.; 4]);
        let mut rest = self.sample_pins.as_mut_slice();
        let mut charges = n.local_charge.as_mut_slice();
        let buffers = self.jobs.iter_mut().map(|job| {
            let (pins, tail) = std::mem::take(&mut rest).split_at_mut(job.pin_count);
            rest = tail;
            let (local, tail) = std::mem::take(&mut charges).split_at_mut(job.pin_count);
            charges = tail;
            (job, pins, local)
        });
        let lanes = workers_for(n.workers, self.devices.len(), JOB);
        let jobs = self
            .devices
            .chunks_mut(JOB)
            .zip(arenas.devices.chunks_mut(JOB))
            .zip(buffers);
        parallel_jobs(jobs, lanes, |((devices, arenas), (job, pins, local))| {
            job.sample(devices, arenas, pins, local, point, confirm)
        })?;
        n.limited = false;
        n.bound_step = f64::INFINITY;
        let mut displaced = false;
        for job in &self.jobs {
            let calls = u64::from(job.refreshed.count_ones());
            n.tral_stats.active_evals += calls;
            n.tral_stats.total_device_evals += calls;
            n.limited |= job.limited;
            n.bound_step = n.bound_step.min(job.bound);
            displaced |= job.sample_displaced != 0;
        }
        let lanes = workers_for(n.workers, self.rows.len(), CHUNK_ROWS);
        let chunks = self
            .rows
            .chunks(CHUNK_ROWS)
            .zip(n.f.chunks_mut(CHUNK_ROWS))
            .zip(n.q.chunks_mut(CHUNK_ROWS))
            .zip(n.current_scale.chunks_mut(CHUNK_ROWS));
        parallel_jobs(chunks, lanes, |(((rows, f), q), scale)| {
            for (((row, f), q), scale) in rows.iter().zip(f).zip(q).zip(scale) {
                [*f, *q, *scale] = row.sample(&self.row_pins, &self.sample_pins);
            }
            Ok(())
        })?;
        self.elapsed += start.elapsed();
        self.samples += 1;
        Ok(displaced && !confirm)
    }

    pub(super) fn ready(&self) -> bool {
        self.radius > 0. && self.sums_valid
    }

    fn gather(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        n: &mut Native,
        workers: usize,
        point: ProbePoint<'_>,
    ) -> Result<bool> {
        let _eval = crate::profiling::Stage::Eval.enter();
        let start = Instant::now();
        let callback_workers = workers_for(workers, self.devices.len(), JOB);
        // A mapped callback or replay can advance limiters without changing
        // the pool generation, even if a later job fails.
        n.clear_endpoint();
        // A failed callback may leave some pin buffers refreshed. In
        // that case the next successful pass must rebuild every sum.
        let reuse = std::mem::take(&mut self.sums_valid);
        if !reuse {
            for device in &mut self.devices {
                device.reuse = Reuse::Invalid;
            }
        }
        fn run_jobs<const N: usize>(
            jobs: &mut [Job],
            devices: &mut [Device],
            mut rest: &mut [[f64; 4]],
            mut derivatives: &mut [[f64; N]],
            args: (&Core, &mut osdi::Arenas, usize, ProbePoint<'_>),
        ) -> Result<()> {
            let (core, arenas, callback_workers, point) = args;
            let buffers = jobs.iter_mut().map(|job| {
                let (values, tail) = std::mem::take(&mut rest).split_at_mut(job.pin_count);
                rest = tail;
                let (jac, tail) =
                    std::mem::take(&mut derivatives).split_at_mut(if point.k.is_some() {
                        job.slopes.len()
                    } else {
                        0
                    });
                derivatives = tail;
                (job, values, jac)
            });
            let jobs = devices
                .chunks_mut(JOB)
                .zip(arenas.devices.chunks_mut(JOB))
                .zip(core.layouts.chunks(JOB))
                .zip(buffers);
            parallel_jobs(
                jobs,
                callback_workers,
                |(((devices, arenas), layouts), (job, values, jac))| {
                    job.run(devices, arenas, layouts, values, jac, point)
                },
            )
        }
        let args = (core, arenas, callback_workers, point);
        match self.jacobian.as_mut().map(|j| &mut j.columns) {
            Some(Columns::Strict(c)) => run_jobs(
                &mut self.jobs,
                &mut self.devices,
                &mut self.values,
                &mut c.values,
                args,
            ),
            Some(Columns::Split(c)) => run_jobs(
                &mut self.jobs,
                &mut self.devices,
                &mut self.values,
                &mut c.values,
                args,
            ),
            None => run_jobs::<1>(
                &mut self.jobs,
                &mut self.devices,
                &mut self.values,
                &mut [],
                args,
            ),
        }?;
        n.bound_step = f64::INFINITY;
        n.limited = false;
        let reuse = !std::mem::take(&mut self.rebuild_rows) && reuse;
        let mut calls = 0;
        const { assert!(BATCH == u64::BITS as usize && BATCH.is_multiple_of(JOB)) };
        for (index, (dirty, batch)) in self
            .dirty_batches
            .iter_mut()
            .zip(self.jobs.chunks(BATCH / JOB))
            .enumerate()
        {
            let mut rhs = 0u64;
            let mut folded = 0u64;
            for (i, job) in batch.iter().enumerate() {
                rhs |= job.dirty << (i * JOB);
                folded |= job.folded << (i * JOB);
                calls += u64::from(job.refreshed.count_ones()) + job.refresh_calls;
                n.limited |= job.limited;
                n.bound_step = n.bound_step.min(job.bound);
            }
            *dirty = if reuse { rhs } else { u64::MAX };
            if let Some(j) = &mut self.jacobian {
                j.dirty_batches[index] = folded;
            }
        }
        n.tral_stats.active_evals += calls;
        n.tral_stats.total_device_evals += calls;
        let lanes = workers_for(workers, self.rows.len(), CHUNK_ROWS);
        let chunks = self
            .rows
            .chunks_mut(CHUNK_ROWS)
            .zip(n.f.chunks_mut(CHUNK_ROWS))
            .zip(n.q.chunks_mut(CHUNK_ROWS))
            .zip(&mut self.row_chunks)
            .enumerate();
        parallel_jobs(chunks, lanes, |(chunk, (((rows, f), q), status))| {
            status.corrected = false;
            status.corrections.clear();
            for (i, ((row, f), q)) in rows.iter_mut().zip(f).zip(q).enumerate() {
                let [current, charge, lr, lq] =
                    row.sum(&self.row_pins, &self.values, &self.dirty_batches);
                *f = current;
                *q = charge;
                if lr != 0. || lq != 0. {
                    status.corrected = true;
                    if point.k.is_some() {
                        // Match 0 - (F - LR) and 0 - (Q - LQ), then restore
                        // the raw outputs after assembly.
                        status
                            .corrections
                            .push((chunk * CHUNK_ROWS + i, [current, charge]));
                        *f -= lr;
                        *q -= lq;
                    }
                }
            }
            Ok(())
        })?;
        self.sums_valid = true;
        self.elapsed += start.elapsed();
        self.passes += 1;
        Ok(self.row_chunks.iter().any(|chunk| chunk.corrected))
    }
}

// Local voltages in descriptor order are sufficient for a pure, time
// independent anchor. Never move arena-owned images between workers.
pub(crate) type ProbeBiases = [Vec<(usize, Arc<[f64]>)>; 2];

#[derive(Default)]
pub(crate) struct ProbeReplay {
    residual: Option<Box<ProbeCache>>,
    jacobian: Option<Box<ProbeCache>>,
}

impl Circuit {
    pub(crate) fn probe_biases(&self) -> ProbeBiases {
        if !self.core.large_limiter_bank() {
            return Default::default();
        }
        let w = self.workspace.lock().unwrap();
        if self
            .core
            .probe_limits(w.fast_solve, w.condensed_probes)
            .is_none()
        {
            return Default::default();
        }
        [&w.probe_cache, &w.jacobian_cache].map(|cache| {
            let Some(cache) = cache.as_ref().filter(|c| c.ready()) else {
                return Vec::new();
            };
            cache
                .devices
                .iter()
                .enumerate()
                .filter_map(|(i, d)| {
                    if d.reuse != Reuse::Stationary {
                        return None;
                    }
                    let job = &cache.jobs[i / JOB];
                    let start = job.offsets[i % JOB][0];
                    let len = d.voltage_rows.len();
                    let bias = job.inputs[start..start + len]
                        .iter()
                        .map(|&v| f64::from_bits(v))
                        .collect();
                    Some((i, bias))
                })
                .collect()
        })
    }

    pub(crate) fn decode_probe_biases(
        &self,
        r: &mut crate::disk_io::Decoder<'_>,
    ) -> Result<ProbeBiases> {
        use crate::disk_io::invalid;
        let mut biases = [Vec::new(), Vec::new()];
        for group in &mut biases {
            let count = r.count(16)?;
            if count > self.core.layouts.len() {
                return Err(invalid());
            }
            let mut next = 0;
            for _ in 0..count {
                let i = r.size()?;
                let layout = self.core.layouts.get(i).ok_or_else(invalid)?;
                let bias = r.floats(layout.rows().len())?;
                if i < next || bias.iter().any(|v| !v.is_finite()) {
                    return Err(invalid());
                }
                next = i + 1;
                group.push((i, bias));
            }
        }
        Ok(biases)
    }

    pub(crate) fn replay_probe_biases(
        &self,
        time: f64,
        condense: bool,
        biases: &ProbeBiases,
    ) -> Result<ProbeReplay> {
        let mut replay = ProbeReplay::default();
        if biases.iter().all(Vec::is_empty) {
            return Ok(replay);
        }
        let _guard = self.transaction.lock().unwrap();
        let w = self.workspace.lock().unwrap();
        let core = &self.core;
        if core.probe_limits(w.fast_solve, condense).is_none() {
            return Err(crate::disk_io::invalid());
        }
        let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
        let before = arenas.native_snapshot();
        let result = (|| {
            for (index, group) in biases.iter().enumerate() {
                if group.is_empty() {
                    continue;
                }
                let matrix = (index == 1).then_some((&w.matrix, &w.rc));
                let mut cache = Box::new(ProbeCache::new(
                    core,
                    &arenas,
                    matrix,
                    w.fast_solve,
                    condense,
                ));
                let mut offset = 0;
                let mut job_index = 0;
                for &(id, ref bias) in group {
                    while job_index < id / JOB {
                        offset += cache.jobs[job_index].pin_count;
                        job_index += 1;
                    }
                    let job = &mut cache.jobs[job_index];
                    let i = id % JOB;
                    let d = &mut cache.devices[id];
                    let a = &mut arenas.devices[id];
                    let out = a
                        .eval_dae_with_gmin(bias, time, abi::ANALYSIS_TRAN, core.gmin, true)
                        .map_err(native_error)?;
                    let (limited, bound, corrected) =
                        job.store(i, &mut cache.values[offset..], out);
                    if limited || corrected {
                        return Err(crate::disk_io::invalid());
                    }
                    a.snapshot_states_into(&mut d.image);
                    if !can_publish_unlimited(d.image.state_values(), d.basin_limit) {
                        // Leave the lane invalid so the first probe runs the limiter.
                        continue;
                    }
                    let start = job.offsets[i][0];
                    let inputs = &mut job.inputs[start..start + d.key_len];
                    for (dst, v) in inputs.iter_mut().zip(
                        bias.iter()
                            .chain([&core.gmin])
                            .chain(d.image.state_values()),
                    ) {
                        *dst = v.to_bits();
                    }
                    d.bound = bound;
                    d.reuse = Reuse::Stationary;
                    d.unlimited = true;
                }
                // The first gather must reduce even the lanes which hit.
                cache.rebuild_rows = true;
                cache.sums_valid = true;
                if index == 0 {
                    replay.residual = Some(cache);
                } else {
                    replay.jacobian = Some(cache);
                }
            }
            Ok(replay)
        })();
        arenas.restore(&before)?;
        result
    }

    pub(crate) fn install_probe_replay(&self, condense: bool, replay: ProbeReplay) {
        let mut w = self.workspace.lock().unwrap();
        w.condensed_probes = condense;
        w.restored_probes = replay.residual.is_some() || replay.jacobian.is_some();
        w.probe_cache = replay.residual;
        w.jacobian_cache = replay.jacobian;
    }
}

impl Workspace {
    // Another Jacobian writer or a change of frozen G invalidates the CSC
    // overlay, even if the next stage has the same integration coefficient.
    pub(super) fn invalidate_probe_jr(&mut self) {
        if let Some(cache) = &mut self.jacobian_cache {
            cache.jacobian.as_mut().unwrap().valid_jr = false;
        }
    }

    pub(super) fn invalidate_displaced_probes(&mut self) {
        for cache in [&mut self.probe_cache, &mut self.jacobian_cache]
            .into_iter()
            .flatten()
            .filter(|cache| cache.had_displaced_hits())
        {
            for d in &mut cache.devices {
                if d.displaced {
                    d.reuse = Reuse::Invalid;
                }
            }
        }
    }

    pub(super) fn invalidate_residual_probe_only(&mut self) {
        if let Some(cache) = &mut self.probe_cache {
            cache.sums_valid = false;
        }
    }

    pub(super) fn invalidate_probes(&mut self) {
        self.restored_probes = false;
        self.invalidate_residual_probe_only();
        if let Some(cache) = &mut self.jacobian_cache {
            cache.sums_valid = false;
        }
    }

    // Called only between a clean declined probe and the full stamp at
    // the same borrowed (t, x). The rollback still restores the original
    // limiter inputs. Device::prepare rechecks every bit and replays any
    // transition from its saved output. No eligibility survives a retry.
    pub(super) fn handoff_probe(&mut self, t: f64, k: f64) {
        let (Some(probe), Some(cache)) = (&mut self.probe_cache, &mut self.jacobian_cache) else {
            return;
        };
        // stamp_direct already checked every device for displacement and
        // recorded any limiter correction. Do not scan the bank a second time.
        if self.used_probe_residual || !probe.sums_valid || probe.radius != cache.radius {
            return;
        }
        // Move the matching keys, state images, slopes, pin data and row
        // sums together. Keep the CSC plan and pass accounting in place.
        std::mem::swap(probe, cache);
        std::mem::swap(&mut probe.jacobian, &mut cache.jacobian);
        std::mem::swap(&mut probe.elapsed, &mut cache.elapsed);
        std::mem::swap(&mut probe.passes, &mut cache.passes);
        std::mem::swap(&mut probe.samples, &mut cache.samples);
        let j = cache.jacobian.as_mut().unwrap();
        j.last_t = Some(t.to_bits());
        j.last_k = Some(k);
        j.handoff = true;
    }

    pub(super) fn stamp_cached_jacobian(
        &mut self,
        core: &Core,
        arenas: &mut osdi::Arenas,
        t: f64,
        x: &[f64],
        k: f64,
        history: &[f64],
    ) -> Result<bool> {
        let cache = self.jacobian_cache.get_or_insert_with(|| {
            Box::new(ProbeCache::new(
                core,
                arenas,
                Some((&self.matrix, &self.rc)),
                self.fast_solve,
                self.condensed_probes,
            ))
        });
        let native = self.native.as_mut().unwrap();
        let j = cache.jacobian.as_mut().unwrap();
        native.begin_cached_jacobian(t, x, core.gmin, arenas)?;
        // On failure a partially refreshed cache cannot certify any device.
        let last_k = j.last_k.take();
        let same_k = last_k.map(f64::to_bits) == Some(k.to_bits());
        let same_stage = j.last_t == Some(t.to_bits()) && same_k;
        // Replacing the CSC alone leaves folded device sums intact.
        // A handoff replaces the slopes, so fold all of them even at fixed k.
        let refold = std::mem::take(&mut j.handoff) || last_k.is_none();
        let point = ProbePoint {
            x,
            t,
            gmin: core.gmin,
            k: Some(k),
            same_stage,
            persist: self.persist_probes,
            refold,
            k_changed: !same_k,
            split: cache.radius > 0.,
            theta: cache.theta,
            radius: if !self.mode.limit {
                0.
            } else if self.interior_newton && same_stage {
                core.interior_probe_radius(cache.radius, self.condensed_probes)
            } else {
                cache.radius
            },
        };
        self.jacobian_corrected = cache.gather(core, arenas, native, self.workers, point)?;
        let j = cache.jacobian.as_mut().unwrap();
        if self.delta_plan.is_none() {
            self.delta_plan = Some(osdi::LinearDeltaPlan::new(
                native,
                &self.linear_terms,
                &self.rc,
            )?);
        }
        let plan = self.delta_plan.as_mut().unwrap();
        let full = !std::mem::take(&mut j.valid_jr);
        let rebuild = refold || full || !same_k;
        let workers = self.workers;
        let result = if full {
            native.jr.fill(0.);
            native.delta_system::<true>(
                &mut self.rhs,
                plan,
                &self.frozen_linear,
                &core.q,
                x,
                (k, history),
            )
        } else {
            // The residual-only specialization runs the same CHUNK_ROWS jobs
            // without scheduling any CSC work or changing the folded matrix.
            native.delta_system::<false>(
                &mut self.rhs,
                plan,
                &self.frozen_linear,
                &core.q,
                x,
                (k, history),
            )
        };
        for &(i, [f, q]) in cache.row_chunks.iter().flat_map(|chunk| &chunk.corrections) {
            native.f[i] = f;
            native.q[i] = q;
        }
        result?;
        // Replace every touched CSC coordinate in full. Clean split slots
        // need only their two cached scalars when the coefficient changes.
        if rebuild || j.dirty_batches.iter().any(|&mask| mask != 0) {
            let stamp = Overlay {
                native,
                linear: &self.frozen_linear,
                dirty_batches: &j.dirty_batches,
                workers,
                refold,
                rebuild,
                full,
                k,
            };
            match &mut j.columns {
                Columns::Strict(c) => c.stamp(stamp),
                Columns::Split(c) => c.stamp(stamp),
            }?;
        }
        j.valid_jr = true;
        j.last_t = Some(t.to_bits());
        j.last_k = Some(k);
        Ok(native.limited)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Keep the default probe fixtures independent of the host's bypass setting.
    fn probe_builder() -> Result<CircuitBuilder> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(false);
        Ok(b)
    }

    #[test]
    fn waveform_probe_native_currents() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("et")?;
        let [v, t] = ["v", "dt"].map(|s| b.node(s));
        for pins in [[v, GROUND, t], [v, v, t], [GROUND, v, t]] {
            b.add_osdi_instance("et", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let mut probes = c.waveform_probes();
        let ids = [2, 0, 1, 0];
        for i in ids {
            probes.osdi_opvar(i, "current")?;
        }
        for x in [[0.5, 10.], [-0., 0.], [-1., 0.75]] {
            let mut out = [f64::NAN; 4];
            probes.sample(&x, &mut out)?;
            for (i, got) in ids.into_iter().zip(out) {
                let [want] = c.dc_opvars(i, &x, ["current"])?;
                assert_eq!(got.to_bits(), want.unwrap().to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn osdi_reduced_stamps_keep_descriptor_order_across_ground_and_ties() -> Result<()> {
        use osdi::{OsdiBoundaryOwnership::ClassA, ReducedDevicePlan, ReducedStamp};

        let mut b = probe_builder()?;
        let a = b.node("a");
        let mesh = b.node("mesh");
        let z = b.node("z");
        b.resistor(mesh, GROUND, 1000.);
        for pins in [[z, a], [GROUND, z], [a, a]] {
            b.add_osdi_instance("limiter", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let plan = ReducedDevicePlan::build(
            &c.core,
            &[true, false, true],
            &[Some(0), None, Some(1)],
            &[],
        );
        assert!(plan.eligible_for_reduced_newton);
        let stamp = |entry, red_row, red_col| ReducedStamp {
            entry,
            red_row,
            red_col,
        };
        assert_eq!(
            plan.devices,
            [
                ClassA {
                    red_rows: vec![1, 0],
                    stamps: vec![
                        stamp(0, 1, 1),
                        stamp(1, 1, 0),
                        stamp(2, 0, 1),
                        stamp(3, 0, 0)
                    ],
                },
                ClassA {
                    red_rows: vec![1],
                    stamps: vec![stamp(3, 1, 1)]
                },
                ClassA {
                    red_rows: vec![0],
                    stamps: (0..4).map(|k| stamp(k, 0, 0)).collect()
                },
            ]
        );
        Ok(())
    }

    #[test]
    fn osdi_reduced_plan_rejects_shared_interiors_and_invalid_maps() -> Result<()> {
        use osdi::{OsdiBoundaryOwnership::ClassC, PrivateDeviceBlock, ReducedDevicePlan};

        let mut b = probe_builder()?;
        let a = b.node("a");
        let z = b.node("z");
        for _ in 0..2 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[a, z], 27.)?;
        }
        let c = b.build()?;
        let blocks = [Some(PrivateDeviceBlock {
            interior: &[1],
            boundary: &[0],
        })];
        for (kept, red) in [
            ([true, false], [Some(0), None]),
            ([true, true], [Some(0), None]),
            ([true, true], [Some(0), Some(0)]),
            ([true, true], [Some(0), Some(2)]),
        ] {
            let plan = ReducedDevicePlan::build(&c.core, &kept, &red, &blocks);
            assert!(!plan.eligible_for_reduced_newton);
            assert_eq!(plan.devices, [ClassC, ClassC]);
        }
        Ok(())
    }

    fn pure_limiter_bank() -> Result<Circuit> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.build()
    }

    impl Circuit {
        pub(crate) fn driven_probe_bank() -> Result<Self> {
            let mut b = probe_builder()?;
            let pin = b.node("out");
            for _ in 0..512 {
                b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
            }
            // Two plateaus give the lookahead a different stationary bias.
            b.current(
                GROUND,
                pin,
                Source::Pwl(vec![(0., 0.5), (2., 0.5), (4., 1.), (8., 1.)]),
            );
            let mut bank = b.build()?;
            bank.workspace.lock().unwrap().fast_solve = true;
            Arc::make_mut(&mut bank.core).affine_probe_limits = Some((1e-5, DEFAULT_THETA));
            Ok(bank)
        }

        // Exercise independent policies without mutating the process environment.
        pub(crate) fn test_probe_bank(limits: Option<(f64, f64)>) -> Result<Self> {
            let mut bank = pure_limiter_bank()?;
            bank.workspace.lock().unwrap().fast_solve = true;
            Arc::make_mut(&mut bank.core).affine_probe_limits = limits;
            Ok(bank)
        }
    }

    fn limiter_bank() -> Result<Circuit> {
        let mut c = pure_limiter_bank()?;
        assert!(c.core.replayable_limiters);
        // Model an older library with explicit state but no declaration
        // allowing stamps to be shared across times.
        Arc::make_mut(&mut c.core).pure_osdi_transient = false;
        Ok(c)
    }

    #[test]
    fn declined_followup_retries_with_the_preceding_limiter_image() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let h = 2_f64.powi(-18);
        for depth in 2..=4 {
            for workers in [1, 20] {
                let mut c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.chord_depth = depth;
                // A probe at 1024 h advances every limiter. The follow-up at
                // 1020 h declines and fails its full stamp. The fixture raises
                // a fatal error if the retry at 1024 h sees anything but -0.
                let history = [1280. * 1024. * h];
                let (x, _) = c.stage(1., &[-0.], 1., &history, &Backend::Sparse)?;
                assert_eq!(x[0].to_bits(), (1023.5 * h).to_bits());
                let work = c.workspace.lock().unwrap().chords;
                assert_eq!(work.rollbacks, 1);
                assert_eq!(work.solves, 1);
            }
        }
        Ok(())
    }

    #[test]
    fn tral_limiter_wakes_only_on_the_fresh_stamp() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let radius = 2_f64.powi(-23);
        for workers in [1, 20] {
            for guess in [-0., 2. * radius] {
                let mut c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.chord_depth = 4;
                c.configure_tral(Some(TralConfig {
                    rho_v: radius,
                    ..Default::default()
                }));
                c.begin_tral(None, 0., false);
                c.charges_at(0., &[-0.])?;
                let anchor = c.finish_tral().unwrap();
                c.begin_tral(Some(&anchor), 1., false);
                c.stage(0.5, &[-0.], 1., &[0.], &Backend::Sparse)?;
                c.arm_stage_tangent();
                let history = [1280. * 2. * radius];
                let (end, _) = c.stage(1., &[guess], 1., &history, &Backend::Sparse)?;
                assert_eq!(end[0].to_bits(), (2. * radius).to_bits());
                let work = c.workspace.lock().unwrap().chords;
                assert_eq!(work.entry_probes, 1);
                assert_eq!(work.entries, usize::from(guess == 0.));
                assert_eq!(work.accepted, 0);
                assert_eq!(c.tral_stats().wake_events, 1280);
                let image = c.native_snapshot().unwrap();
                assert!(image
                    .iter()
                    .all(|(_, state)| state.state_values() == [end[0]]));
                c.finish_tral();
            }
        }
        Ok(())
    }

    #[test]
    fn certified_tral_entry_keeps_negative_zero_in_each_limiter() -> Result<()> {
        let bank = pure_limiter_bank()?;
        for workers in [1, 20] {
            let mut c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            c.chord_depth = 4;
            c.configure_tral(Some(TralConfig {
                certify: true,
                ..Default::default()
            }));
            c.begin_tral(None, 0., false);
            c.charges_at(0., &[-0.])?;
            let anchor = c.finish_tral().unwrap();
            c.begin_tral(Some(&anchor), 1., false);
            c.stage(0.5, &[-0.], 1., &[0.], &Backend::Sparse)?;
            c.arm_stage_tangent();
            let (end, _) = c.stage(1., &[-0.], 1., &[0.], &Backend::Sparse)?;
            assert_eq!(c.workspace.lock().unwrap().chords.accepted, 1);
            assert_eq!(end[0].to_bits(), (-0_f64).to_bits());
            let image = c.native_snapshot().unwrap();
            assert_eq!(image.len(), 1280);
            for (_, state) in image.iter() {
                assert_eq!(state.state_values()[0].to_bits(), (-0_f64).to_bits());
            }
            c.finish_tral();
        }
        Ok(())
    }

    #[test]
    fn probe_sums_refresh_only_contributing_devices_across_job_boundaries() {
        let mut pins = Vec::new();
        let mut terms: Vec<_> = (JOB..BATCH).map(|i| (i, i)).collect();
        let mut local = Row::prepare(terms.clone(), false, &[0], &mut pins);
        terms.extend((1..=4).map(|i| (i * BATCH, i * BATCH)));
        let mut rail = Row::prepare(terms, true, &[0; 5], &mut pins);
        let mut values = vec![[1.; 4]; 4 * BATCH + 1];
        let mut dirty = [u64::MAX; 5];
        assert_eq!(local.sum(&pins, &values, &dirty), [48.; 4]);
        assert_eq!(rail.sum(&pins, &values, &dirty), [52.; 4]);

        // Poison the cached group's source pins. Device zero is in the
        // same batch but drives neither row. Only the tail must be read.
        values[BATCH - 1] = [f64::NAN; 4];
        values[4 * BATCH] = [2.; 4];
        dirty = [1, 0, 0, 0, 1];
        assert_eq!(local.sum(&pins, &values, &dirty), [48.; 4]);
        assert_eq!(rail.sum(&pins, &values, &dirty), [53.; 4]);
        values[BATCH - 1] = [3.; 4];
        dirty = [1 << 63, 0, 0, 0, 0];
        assert_eq!(local.sum(&pins, &values, &dirty), [50.; 4]);
        assert_eq!(rail.sum(&pins, &values, &dirty), [55.; 4]);
    }

    #[test]
    fn rejected_probe_after_endpoint_restores_limiter_bits() -> Result<()> {
        let bank = pure_limiter_bank()?;
        for workers in [1, 20] {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let (_, image) = n.sample_endpoint(1., &[-0.], c.core.gmin, None, true)?;
            let image = image.unwrap();
            assert_eq!(image.len(), 1280);
            assert!(image
                .iter()
                .all(|(_, s)| s.state_values()[0].to_bits() == (-0_f64).to_bits()));
            {
                let pool = n.pool.clone();
                let mut arenas = pool.lock().unwrap();
                let mut cache = ProbeCache::new(&c.core, &arenas, None, false, false);
                assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 2., &[0.])?);
                assert!(arenas
                    .snapshots()
                    .iter()
                    .all(|(_, s)| s.state_values()[0].to_bits() == 0));
            }
            // Reject the trial using the very same image as sample_endpoint.
            n.restore(&image)?;
            assert!(n
                .snapshots()
                .iter()
                .all(|(_, s)| s.state_values()[0].to_bits() == (-0_f64).to_bits()));
        }
        Ok(())
    }

    #[test]
    fn retry_replays_changed_limiter_bits_without_another_callback() -> Result<()> {
        let circuit = pure_limiter_bank()?;
        let run = |workers| -> Result<_> {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut cache = ProbeCache::new(&c.core, &arenas, None, false, false);
            let mut trace = Vec::new();
            // Seed +0, then replay a transition to -0 from that checkpoint.
            // The first callback from -0 must prove a fixed point before
            // the post-eval history can hit across stage times.
            let inputs = [
                (0., 0.),
                (0., -0.),
                (0., -0.),
                (-0., -0.),
                (-0., -0.),
                (1., -0.),
            ];
            for (step, (t, v)) in inputs.into_iter().enumerate() {
                if step == 1 {
                    n.save_chord_history(&mut arenas)?;
                } else if matches!(step, 2 | 3) {
                    n.restore_chord_history(&mut arenas)?;
                }
                let before = n.tral_stats.active_evals;
                assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, t, &[v])?);
                let hit = matches!(step, 2 | 5);
                let expected = if matches!(step, 1..=3) {
                    Reuse::Transition(t.to_bits())
                } else {
                    Reuse::Stationary
                };
                assert!(cache.devices.iter().all(|d| d.reuse == expected));
                assert_eq!(
                    n.tral_stats.active_evals - before,
                    if hit { 0 } else { 1280 }
                );
                assert!(cache
                    .dirty_batches
                    .iter()
                    .all(|&dirty| dirty == if hit { 0 } else { u64::MAX }));
                for (_, state) in arenas.snapshots() {
                    assert_eq!(state.state_values()[0].to_bits(), v.to_bits());
                }
                trace.extend([n.f[0].to_bits(), n.q[0].to_bits(), n.bound_step.to_bits()]);
            }
            Ok(trace)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn small_limiter_endpoint_reuses_only_the_verified_sample() -> Result<()> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        let circuit = b.build()?;
        let run = |workers, reuse| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            // The device lacks permission for reuse across different times.
            let core = Arc::make_mut(&mut c.core);
            assert!(core.replayable_limiters && !core.large_limiter_bank());
            core.pure_osdi_transient = false;
            core.replayable_limiters = reuse;
            let mut bits = Vec::new();
            for (time, bias, restore) in [
                (0., 0., false),
                (-0., 0., false),
                (0., -0., false),
                (0., 0., true),
            ] {
                let (x, report) = c
                    .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert_eq!(x[0].to_bits(), 0);
                if restore {
                    c.native_restore(&c.native_snapshot())?;
                }
                let before = c.newton_timing().osdi_residual_evals;
                let sample = c.sample_endpoint(time, &[bias], report, true)?;
                let hit = reuse && time.to_bits() == 0 && bias.to_bits() == 0 && !restore;
                assert_eq!(
                    c.newton_timing().osdi_residual_evals - before,
                    u64::from(!hit)
                );
                let image = sample.native.unwrap();
                bits.extend(
                    sample
                        .flow
                        .iter()
                        .chain(&sample.charge)
                        .chain(image[0].1.state_values())
                        .map(|v| v.to_bits()),
                );
            }
            Ok(bits)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }

    #[test]
    fn same_stage_limiter_check_saves_a_jacobian_and_endpoint_replay() -> Result<()> {
        let circuit = limiter_bank()?;
        let run = |workers, check: bool| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            assert!(!c.pure_osdi_transient());
            if !check {
                Arc::make_mut(&mut c.core).replayable_limiters = false;
            }
            let v = 1. / 32768.;
            let (x, report) = c
                .factored_stage(1., &[-0.], 1., &[1280. * v], &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            let sample = c.sample_endpoint(1., &x, report, true)?;
            let timing = c.newton_timing();
            assert_eq!(timing.osdi_newton_evals, if check { 1 } else { 2 });
            assert_eq!(timing.osdi_residual_evals, if check { 1 } else { 2 });
            assert_eq!(timing.chord_solves, u64::from(check));
            let mut bits = vec![x[0].to_bits(), sample.flow[0].to_bits()];
            for (_, image) in sample.native.unwrap().iter() {
                bits.push(image.state_values()[0].to_bits());
            }
            Ok(bits)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn contracting_limiter_chord_checks_the_remaining_correction() -> Result<()> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.set_newton_tolerances(1e-4, 1e-12, 1e-8)?;
        b.resistor(pin, GROUND, 1. / (15. * 1280.));
        let circuit = b.build()?;
        // In units of h the first solve reaches the kink at 1023. The
        // chord's 3/16 update exceeds tolerance, but the remaining 21/256
        // correction passes. The endpoint must keep the verified bias.
        let h = 1. / 262144.;
        let history = [1280. * 16. * 1023. * h];
        for workers in [1, 20] {
            let c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let (x, report) = c
                .factored_stage(1., &[0.], 1., &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert_eq!(report.iterations, 2);
            assert_eq!(x[0].to_bits(), (1023.1875 * h).to_bits());
            let sample = c.sample_endpoint(1., &x, report, true)?;
            assert!((sample.flow[0] - history[0]).abs() < 1e-4 * history[0]);
            let timing = c.newton_timing();
            assert_eq!(timing.osdi_newton_evals, 1);
            assert_eq!(timing.chord_solves, 1);
        }
        Ok(())
    }

    #[test]
    fn fresh_limiter_tangent_finishes_without_another_newton_pass() -> Result<()> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        let rail = b.node("rail");
        b.resistor(rail, GROUND, 1.);
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let circuit = b.build()?;
        // The rail jump precludes a chord on the first tangent. At 1024 h
        // the mock requires -0 history and changes slope from one to eight.
        // The half-h update exceeds tolerance but lands exactly on the root.
        let h = 1. / 262144.;
        let history = [1280. * 1024. * h, 0.125];
        let run = |workers, full| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            c.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
            c.workspace.lock().unwrap().full_newton = full;
            let (x, report) = c
                .factored_stage(1., &[-0., 0.], 1., &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert_eq!(report.iterations, if full { 3 } else { 2 });
            assert_eq!(x[pin.0].to_bits(), (1023.5 * h).to_bits());
            let sample = c.sample_endpoint(1., &x, report, true)?;
            let timing = c.newton_timing();
            assert_eq!(timing.osdi_newton_evals, if full { 3 } else { 2 });
            assert_eq!(timing.osdi_residual_evals, 1);
            assert_eq!(timing.chord_solves, u64::from(!full));
            assert_eq!(c.sparse_calls(), (1, if full { 2 } else { 1 }));
            let mut bits: Vec<_> = x.iter().chain(&sample.flow).map(|v| v.to_bits()).collect();
            for (_, state) in sample.native.unwrap().iter() {
                bits.push(state.state_values()[0].to_bits());
            }
            Ok(bits)
        };
        let reference = run(1, true)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, false)?, reference);
        }
        Ok(())
    }

    #[test]
    fn defect_must_certify_the_pending_newton_correction_first() -> Result<()> {
        let c = limiter_bank()?;
        let history = [1280. / 32768.];
        let (x, report) = c
            .factored_stage(1., &[-0.], 1., &history, &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let mut w = c.workspace.lock().unwrap();
        let eq = Equation::Transient(1., &history);
        let balance = report.balance.unwrap();
        for fast in [false, true] {
            // A strict defect would discard the candidate, a fast one
            // would replace it. Neither may run after a rejected correction.
            w.fast_solve = fast;
            w.interior_full_newton = true;
            w.rhs.fill(1.);
            w.direct_solve(1., &mut Vec::new(), RankPolicy::InteriorNewton)
                .unwrap()?;
            w.certificates.inject = 1;
            let rejected = w.certificates.rejected;
            assert_eq!(w.check_defect(eq, &balance, &x, |_, _, _| true), None);
            assert_eq!(w.certificates.rejected, rejected + 1);
            assert_eq!(w.rhs, [1.]);
        }
        Ok(())
    }

    #[test]
    fn rejected_certificate_disables_fast_chords_and_defects_for_stage() -> Result<()> {
        let c = limiter_bank()?;
        let history = [1280. / 32768.];
        let (x, report) = c
            .factored_stage(1., &[-0.], 1., &history, &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let mut w = c.workspace.lock().unwrap();
        let eq = Equation::Transient(1., &history);
        w.fast_solve = true;
        w.interior_full_newton = true;
        assert_eq!(w.chord_rank_policy(), RankPolicy::InteriorNewton);
        w.direct_solve(1., &mut Vec::new(), RankPolicy::InteriorNewton)
            .unwrap()?;
        w.certificates.inject = 1;
        assert!(!w.certify_full_newton(eq));
        assert_eq!(w.chord_rank_policy(), RankPolicy::Strict);
        assert_eq!(
            eq.rank_policy(true, w.interior_full_newton, Some(1)),
            RankPolicy::NonlinearNewton
        );
        let balance = report.balance.unwrap();
        assert_eq!(w.check_defect(eq, &balance, &x, |_, _, _| true), Some(true));
        // A checked defect leaves no certificate or timing work behind.
        let elapsed = w.timing.lu_solve_time;
        assert!(w.certify_full_newton(eq));
        assert_eq!(w.timing.lu_solve_time, elapsed);
        assert_eq!(w.chord_rank_policy(), RankPolicy::Strict);
        Ok(())
    }

    #[test]
    fn certified_sparse_chord_uses_the_checked_defect_once() -> Result<()> {
        let c = limiter_bank()?;
        let history = [1280. / 32768.];
        let (x, report) = c
            .factored_stage(1., &[-0.], 1., &history, &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let mut w = c.workspace.lock().unwrap();
        let eq = Equation::Transient(1., &history);
        let balance = report.balance.unwrap();
        let visits = std::cell::Cell::new(0);
        let small = |_: usize, change: f64, _: f64| {
            visits.set(visits.get() + 1);
            change == 0.
        };
        let checked = w.check_defect(eq, &balance, &x, small).unwrap();
        assert!(checked);
        assert!(w.chord_converged(eq, &balance, &x, small, checked));
        assert_eq!(visits.get(), 1);
        // Without certification a different coefficient must miss the LU.
        let solves = w.timing.chord_solves;
        assert!(!w.chord_converged(
            Equation::Transient(1_f64.next_up(), &history),
            &balance,
            &x,
            small,
            false
        ));
        assert_eq!(visits.get(), 1);
        assert_eq!(w.timing.chord_solves, solves);
        Ok(())
    }

    #[test]
    fn same_stage_limiter_sample_requires_exact_time_bias_and_generation() -> Result<()> {
        let c = limiter_bank()?;
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            for (t, v, restore) in [(0., -0., false), (-0., 0., false), (0., 0., true)] {
                let (x, report) = c
                    .factored_stage(0., &[0.], 1., &[0.], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert_eq!(x[0].to_bits(), 0);
                assert!(report.balance.as_ref().unwrap().generation.is_some());
                if restore {
                    c.native_restore(&c.native_snapshot())?;
                }
                let before = c.newton_timing().osdi_residual_evals;
                let sample = c.sample_endpoint(t, &[v], report, true)?;
                assert_eq!(c.newton_timing().osdi_residual_evals, before + 1);
                for (_, image) in sample.native.unwrap().iter() {
                    assert_eq!(image.state_values()[0].to_bits(), v.to_bits());
                }
            }
            // The mock rejects the retry unless the pre-chord -0 is restored.
            let h = 1. / 262144.;
            let (x, _) = c.stage(1., &[-0.], 1., &[1280. * 1024. * h], &Backend::Sparse)?;
            assert_eq!(x[0].to_bits(), (1023.5 * h).to_bits());
            let w = c.workspace.lock().unwrap();
            assert!(w.probe_cache.is_none());
            assert!(w.chords.rollbacks > 0);
        }
        Ok(())
    }

    #[test]
    fn eight_row_transient_matches_fresh_jacobians_and_factors_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
        for _ in 0..8 {
            let pin = b.private_node();
            for _ in 0..160 {
                b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
            }
        }
        let circuit = b.build()?;
        let run = |workers, cached: bool| -> Result<_> {
            let mut template = circuit.clone();
            if !cached {
                Arc::make_mut(&mut template.core).replayable_limiters = false;
            }
            let mut c = template.worker_clone()?;
            c.set_osdi_workers(workers);
            c.workspace.lock().unwrap().full_newton = true;
            if !cached {
                c.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
            }
            let mut x = vec![0.; 8];
            x[0] = -0.;
            let mut bits = Vec::new();
            // Only row zero crosses the slope change. Repeat a bias, then
            // change k, keeping the seven idle rows available for reuse.
            for (step, (drive, k)) in [(1024., 1.), (1025., 1.), (1025., 1.), (512., 2.)]
                .into_iter()
                .enumerate()
            {
                let mut history = [0.; 8];
                history[0] = 160. * drive / 262144.;
                let t = step as f64 + 1.;
                let (y, report) = c
                    .factored_stage(t, &x, k, &history, &Backend::Auto, &mut None)
                    .map_err(|e| e.cause)?;
                bits.push(report.iterations as u64);
                let sample = c.sample_endpoint(t, &y, report, true)?;
                bits.extend(
                    y.iter()
                        .chain(&sample.flow)
                        .chain(&sample.charge)
                        .map(|v| v.to_bits()),
                );
                for (_, state) in sample.native.unwrap().iter() {
                    bits.extend(state.state_values().iter().map(|v| v.to_bits()));
                }
                x = y;
            }
            assert!(c.sparse_calls().0 > 0);
            Ok((bits, c.tral_stats().active_evals))
        };
        let (reference, calls) = run(1, false)?;
        for workers in [1, 20] {
            let (bits, actual) = run(workers, true)?;
            assert_eq!(bits, reference);
            assert!(actual < calls);
        }
        Ok(())
    }

    #[test]
    fn stationary_probe_crosses_stages_and_invalidates_on_retry() -> Result<()> {
        let mut b = probe_builder()?;
        let rail = b.node("rail");
        let gate = b.node("gate");
        for i in 0..1281 {
            let pin = if i == 2 || i == 13 { gate } else { rail };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        // Cross the row and CSC grains, including shared G/C coordinates.
        for i in 0..8193 {
            let pin = b.private_node();
            b.resistor(pin, rail, 137. + i as f64);
            b.capacitor(pin, rail, 1.3e-4);
        }
        let bank = b.build()?;
        let run = |workers, enabled| -> Result<_> {
            let mut c = bank.worker_clone()?;
            c.condense = enabled;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            x[2..].fill(1. / 1024.);
            let mut trace = Vec::new();
            for (step, expected) in [1281, 0, 0, 2, 2, 0, 1281, 0, 1281].into_iter().enumerate() {
                match step {
                    3 => x[gate.0] = -0.,
                    6 => Arc::make_mut(&mut c.core).gmin = -0.,
                    8 => c.restore_rejected_trial(&c.native_snapshot())?,
                    _ => {}
                }
                let mut w = c.workspace.lock().unwrap();
                w.fast_solve = false;
                w.direct_csc = true;
                w.mode = EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                };
                let pool = w.native.as_ref().unwrap().pool.clone();
                let mut arenas = pool.lock().unwrap();
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                let k = if step < 2 { 2. } else { 3.25 };
                w.stamp_newton(
                    &c,
                    step as f64,
                    &x,
                    Equation::Transient(k, &x),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                let n = w.native.as_ref().unwrap();
                assert_eq!(
                    n.tral_stats.active_evals - before,
                    if enabled { expected } else { 1281 },
                    "step {step}"
                );
                trace.extend(n.jr.iter().chain(&w.rhs).map(|v| v.to_bits()));
                trace.push(arenas.devices[2].snapshot_states().state_values()[0].to_bits());
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }

    #[test]
    fn inline_bypass_owns_the_tangent_when_condensation_is_enabled() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        b.set_osdi_bypass(true);
        let pin = b.node("pin");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = bank.worker_clone()?;
            c.condense = true;
            c.set_osdi_workers(workers);
            let mut bits = Vec::new();
            for (t, bias) in [(1., 1. / 1024.), (2., 1. / 2048.), (3., 1. / 1024.)] {
                let (x, report) = c
                    .factored_stage(t, &[0.], 1., &[1280. * bias], &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                assert_eq!(x[pin.0].to_bits(), bias.to_bits());
                let sample = c.sample_endpoint(t, &x, report, true)?;
                // Only TRAL partitions columns. Inline bypass leaves the
                // pure limiter bank's Jacobian with ProbeCache.
                let w = c.workspace.lock().unwrap();
                assert!(w.native.as_ref().unwrap().changed_columns().is_none());
                assert!(w.jacobian_cache.is_some());
                bits.extend(
                    x.iter()
                        .chain(&sample.flow)
                        .chain(&sample.charge)
                        .map(|v| v.to_bits()),
                );
            }
            Ok(bits)
        };
        let reference = run(1)?;
        for workers in [4, 20] {
            assert_eq!(reference, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn fast_probe_checkpoint_replays_accepted_limiter_bits() -> Result<()> {
        use crate::{Config, Simulator};

        let mut b = probe_builder()?;
        let idle = b.node("idle");
        let active = b.node("active");
        for i in 0..1281 {
            let pin = if i % 64 == 0 { active } else { idle };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let h = 2_f64.powi(-36);
        b.current(
            GROUND,
            active,
            Source::Pwl(vec![(0., 0.), (8. * h, 21. * 4e-6)]),
        );
        let bank = b.build()?;
        bank.workspace.lock().unwrap().fast_solve = true;
        let start = |osdi_workers| {
            Simulator::new(
                bank.worker_clone()?,
                Config {
                    backend: Backend::Sparse,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            for step in 4..=7 {
                sim.advance(step as f64 * h)?;
                bits.extend(sim.x.iter().map(|x| x.to_bits()));
                for i in [0, 1, 1280] {
                    bits.push(sim.accepted_osdi_states(i).unwrap()[0].to_bits());
                }
            }
            Ok((sim.trajectory_hash, bits))
        };
        // Disk images bind the worker count. Compare each same-budget
        // replay to its live solve, then compare the traces across budgets.
        let mut reference = None;
        for workers in [1, 4, 20] {
            let mut live = start(workers)?;
            live.advance(3. * h)?;
            assert!(live
                .circuit
                .workspace
                .lock()
                .unwrap()
                .jacobian_cache
                .is_some());
            let mut disk = Vec::new();
            live.save_analog(&mut disk)?;
            let saved = live.snapshot()?;
            let bits = trace(&mut live)?;
            live.restore(&saved)?;
            assert_eq!(trace(&mut live)?, bits);
            let mut replay = start(workers)?;
            replay.restart_analog(&disk[..])?;
            assert_eq!(trace(&mut replay)?, bits);
            assert_eq!(&bits, reference.get_or_insert_with(|| bits.clone()));
        }
        Ok(())
    }

    #[test]
    fn affine_probe_uses_fixed_anchor_and_exact_sample_bits() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let run = |workers| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            w.fast_solve = true;
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            // Stay inside the current tolerance at a zero anchor. The
            // radius boundary and the next representable value straddle it.
            let r = 2_f64.powi(-44);
            w.jacobian_cache = Some(Box::new(ProbeCache::with_limits(
                &c.core,
                &arenas,
                Some((&w.matrix, &w.rc)),
                r,
                DEFAULT_THETA,
            )));
            let mut trace = Vec::new();
            for (i, (v, calls)) in [
                (0., 1280),
                (r, 0),
                (0.5 * r, 0),
                (0., 0),
                (r.next_up(), 1280),
                (r.next_up(), 1280), // Prove the new anchor is stationary.
                (r, 0),
                (-0., 1280),
            ]
            .into_iter()
            .enumerate()
            {
                w.mode = EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                };
                w.direct_csc = true;
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                w.stamp_newton(
                    &c,
                    i as f64,
                    &[v],
                    Equation::Transient(1., &[]),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                assert_eq!(
                    w.jacobian_cache.as_ref().unwrap().had_displaced_hits(),
                    matches!(i, 1 | 2 | 6)
                );
                let n = w.native.as_ref().unwrap();
                assert_eq!(n.tral_stats.active_evals - before, calls, "step {i}");
                let batch: f64 = (0..64).fold(0., |sum, _| sum + v);
                let expected: f64 = (0..20).fold(0., |sum, _| sum + batch);
                assert_eq!(n.f[0].to_bits(), expected.to_bits());
                trace.push(w.rhs[0].to_bits());
            }
            // A SAMPLE at sub-radius displacement must execute the native
            // law and publish the true limiter state for checkpoint replay.
            let n = w.native.as_mut().unwrap();
            assert_eq!(
                arenas.devices[0].snapshot_states().state_values()[0].to_bits(),
                (-0_f64).to_bits()
            );
            let v = 0.5 * r;
            n.eval_locked(8., &[v], EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
            assert_eq!(
                arenas.devices[0].snapshot_states().state_values()[0].to_bits(),
                v.to_bits()
            );
            Ok(trace)
        };
        let reference = run(1)?;
        for workers in [4, 20] {
            assert_eq!(reference, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn stationary_basin_checks_all_twelve_states_and_vds_bounds() {
        let mut anchor = [0.; 12];
        for i in 0..12 {
            let mut history = anchor;
            history[i] = -0.;
            assert!(!in_bsim4_basin(&history, &anchor, 5e-3));
            history[i] = 5e-3;
            assert!(in_bsim4_basin(&history, &anchor, 5e-3));
            history[i] = history[i].next_up();
            assert!(!in_bsim4_basin(&history, &anchor, 5e-3));
            history[i] = f64::NAN;
            assert!(!in_bsim4_basin(&history, &anchor, 5e-3));
        }
        for i in [3, 9, 10] {
            // Put each series voltage on its non-negated branch.
            anchor[3] = if i == 9 { -0.1 } else { 0. };
            for edge in [-0.45, 3.45] {
                anchor[i] = edge;
                assert!(in_bsim4_basin(&anchor, &anchor, 5e-3));
                anchor[i] += edge.signum() * 1e-6;
                assert!(!in_bsim4_basin(&anchor, &anchor, 5e-3));
                anchor[i] = 0.;
            }
        }
        assert!(!in_bsim4_basin(&[0.; 11], &[0.; 11], 5e-3));
    }

    #[test]
    fn clean_basin_miss_refreshes_the_full_stamp_before_unlimited_reuse() -> Result<()> {
        let c = Circuit::test_probe_bank(Some(CONDENSE_LIMITS))?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let v = 1. / 1024.;
        n.eval_locked(0., &[-v], EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
        let mut cache = ProbeCache::new(&c.core, &arenas, None, true, false);
        // Force the full refresh on one mock lane. Its single state cannot
        // certify a BSIM4 anchor, even on a repeat at the identical bias.
        cache.devices[0].basin_limit = 5e-3;
        assert!(!cache.evaluate(&c.core, &mut arenas, n, 1, 1., &[v])?);
        assert_eq!(cache.jobs[0].refresh_calls, 1);
        assert_eq!(cache.devices[0].calls, 2);
        assert!(!cache.devices[0].unlimited);
        assert_eq!(cache.devices[0].reuse, Reuse::Invalid);
        assert_eq!(cache.devices[0].image.state_values(), &[v]);
        assert!(!cache.devices[1].unlimited);
        assert!(!cache.evaluate(&c.core, &mut arenas, n, 1, 1., &[v])?);
        assert_eq!(cache.devices[0].calls, 4);
        Ok(())
    }

    #[test]
    fn reverse_to_forward_rdsmod1_requires_a_safe_stationary_image() {
        let mut reverse = [0.; 12];
        reverse[3] = -1e-6;
        reverse[9] = 0.5; // VSES is negated only on the forward branch.
        let mut forward = reverse;
        forward[3] = 1e-6;
        assert!(in_bsim4_basin(&reverse, &forward, 5e-3));
        assert!(can_publish_unlimited(&reverse, 5e-3));
        assert!(!can_publish_unlimited(&forward, 5e-3));
        forward[9] = 0.45;
        assert!(can_publish_unlimited(&forward, 5e-3));
    }

    #[test]
    fn series_limiter_basin_uses_incoming_vds_through_zero() {
        for (vds, negated) in [(0.001, 9), (-0., 9), (-0.001, 10)] {
            let mut anchor = [0.; 12];
            anchor[3] = if negated == 9 { -0.001 } else { 0.001 };
            for (series, safe) in [(0.45_f64, true), (0.45_f64.next_up(), false), (0.5, false)] {
                anchor[negated] = series;
                let mut history = anchor;
                history[3] = vds;
                assert_eq!(in_bsim4_basin(&history, &anchor, 5e-3), safe);
            }
        }
    }

    #[test]
    fn interior_probe_restart_distinguishes_unset_radius_from_zero() -> Result<()> {
        use crate::{Config, Simulator};
        // Use the latched ZAMS_PROBE_RADIUS values without mutating the
        // environment of other tests. Both disable cross-stage prediction.
        let start = |limits| {
            let c = Circuit::test_probe_bank(limits)?;
            assert_eq!(c.affine_probe_limits(false), None);
            Simulator::new(c, Config::default(), vec![], true)
        };
        let zero = Some((probe_radius(Some("0")), DEFAULT_THETA));
        for (policy, other) in [(None, zero), (zero, None)] {
            let mut disk = Vec::new();
            start(policy)?.save_analog(&mut disk)?;
            start(policy)?.restart_analog(&disk[..])?;
            assert!(start(other)?.restart_analog(&disk[..]).is_err());
        }
        Ok(())
    }

    #[test]
    fn bsim4_basin_excludes_auxiliary_limiters_and_cold_devices() -> Result<()> {
        let mut recipe = pure_limiter_bank()?.core.recipes[0].0.clone();
        recipe.model = "bsim4_ecl".into();
        recipe.temp_c = 50. - 273.15;
        let vt = bsim4_basin_eligible(&recipe).unwrap();
        assert!((0.0043..0.0044).contains(&vt));
        assert!(in_bsim4_basin(&[vt; 12], &[0.; 12], vt));
        assert!(!in_bsim4_basin(&[vt.next_up(); 12], &[0.; 12], vt));
        let sibling = recipe.clone();
        recipe.instance.make_mut().push(("dtemp".into(), -1.));
        assert!(bsim4_basin_eligible(&recipe).is_none());
        assert!(sibling.instance.is_empty());
        assert_eq!(bsim4_basin_eligible(&sibling), Some(vt));
        recipe.temp_c = 27.;
        assert!(bsim4_basin_eligible(&recipe).is_some());
        Arc::make_mut(&mut recipe.inputs)
            .numeric
            .push(("rdsMod".into(), 1_f64.to_bits()));
        assert!(bsim4_basin_eligible(&recipe).is_some());
        Arc::make_mut(&mut recipe.inputs)
            .numeric
            .push(("rdsMod".into(), 2_f64.to_bits()));
        assert!(bsim4_basin_eligible(&recipe).is_none());
        Ok(())
    }

    #[test]
    fn condensed_probe_policy_binds_checkpoint_before_first_stamp() -> Result<()> {
        use crate::{Config, Simulator};
        let start = |limits| {
            let c = Circuit::test_probe_bank(limits)?;
            c.workspace.lock().unwrap().fast_solve = false;
            Simulator::new(
                c,
                Config {
                    backend: Backend::Sparse,
                    condense: true,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let mut auto = start(None)?;
        assert_eq!(auto.circuit.affine_probe_limits(true), None);
        assert_eq!(auto.circuit.affine_probe_limits(false), None);
        let mut disk = Vec::new();
        auto.save_analog(&mut disk)?;
        start(None)?.restart_analog(&disk[..])?;
        assert!(start(Some(CONDENSE_LIMITS))?
            .restart_analog(&disk[..])
            .is_err());
        let mut disabled = start(Some((0., DEFAULT_THETA)))?;
        assert_eq!(disabled.circuit.affine_probe_limits(true), None);
        disabled.restart_analog(&disk[..])?;
        assert_eq!(disabled.circuit.interior_probe_radius(true), Some(0.));
        for end in [1e-12, 2e-12, 3e-12] {
            auto.advance(end)?;
            disabled.advance(end)?;
            assert_eq!(auto.trajectory_hash, disabled.trajectory_hash);
        }
        let w = auto.circuit.workspace.lock().unwrap();
        let cache = w.jacobian_cache.as_ref().unwrap();
        assert!(matches!(
            cache.jacobian.as_ref().unwrap().columns,
            Columns::Strict(_)
        ));
        assert_eq!(cache.samples, 0);
        assert!(cache.jobs.iter().all(|job| job.anchors.is_empty()));
        let fast = Circuit::test_probe_bank(None)?;
        assert_eq!(fast.affine_probe_limits(true), Some(CONDENSE_LIMITS));
        let zero = Circuit::test_probe_bank(Some((0., DEFAULT_THETA)))?;
        assert_eq!(zero.affine_probe_limits(true), None);
        Ok(())
    }

    #[test]
    fn fast_affine_probes_require_a_replayable_limiter_bank() -> Result<()> {
        let mut bank = Circuit::test_probe_bank(Some(CONDENSE_LIMITS))?;
        Arc::make_mut(&mut bank.core).replayable_limiters = false;
        for condense in [false, true] {
            assert_eq!(bank.affine_probe_limits(condense), None);
            let w = bank.workspace.lock().unwrap();
            let arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
            let cache = ProbeCache::new(&bank.core, &arenas, None, true, condense);
            assert_eq!(cache.radius, 0.);
        }
        assert!(bank.probe_biases().iter().all(Vec::is_empty));
        let biases = [vec![(0, Arc::from([-0.]))], vec![]];
        assert!(bank.replay_probe_biases(0., false, &biases).is_err());
        Ok(())
    }

    #[test]
    fn worker_rebinds_partial_stationary_biases_and_signed_zero() -> Result<()> {
        let bank = Circuit::test_probe_bank(Some(CONDENSE_LIMITS))?;
        let biases = [
            vec![(15, Arc::from([-0.])), (16, Arc::from([0.]))],
            vec![(1279, Arc::from([1. / 1024.]))],
        ];
        let replay = bank.replay_probe_biases(1., false, &biases)?;
        bank.install_probe_replay(false, replay);
        let worker = bank.worker_clone()?;
        let [residual, jacobian] = worker.probe_biases();
        assert_eq!(residual.len(), 2);
        assert_eq!(residual[0].1[0].to_bits(), (-0_f64).to_bits());
        assert_eq!(residual[1].1[0].to_bits(), 0);
        assert_eq!(jacobian.len(), 1);
        assert_eq!(jacobian[0].0, 1279);
        let w = worker.workspace.lock().unwrap();
        let mut pool = w.native.as_ref().unwrap().pool.lock().unwrap();
        for (cache, i) in [(&w.probe_cache, 15), (&w.jacobian_cache, 1279)] {
            let device = &cache.as_ref().unwrap().devices[i];
            assert!(device.unlimited);
            pool.devices[i]
                .restore(&device.image)
                .map_err(native_error)?;
        }
        Ok(())
    }

    #[test]
    #[ignore = "release profile of the native probe cache"]
    fn profile_native_probe_cache() -> Result<()> {
        let c = pure_limiter_bank()?;
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let pool = n.pool.clone();
        let mut arenas = pool.lock().unwrap();
        let mut cache = ProbeCache::with_limits(&c.core, &arenas, None, 1e-5, 0.05);
        let x = [-0.0009765625];
        n.eval_locked(0., &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
        cache.evaluate(&c.core, &mut arenas, n, 1, 0., &x)?;
        cache.sample_unlimited(&c.core, &mut arenas, n, 0., &x, false)?;
        let before = n.tral_stats.active_evals;
        for sample in [false, true] {
            let start = Instant::now();
            for t in (1..=4096).map(f64::from) {
                if sample {
                    cache.sample_unlimited(&c.core, &mut arenas, n, t, &x, false)?;
                } else {
                    cache.evaluate(&c.core, &mut arenas, n, 1, t, &x)?;
                }
                std::hint::black_box(&n.f);
            }
            eprintln!("sample={sample} {:?}", start.elapsed());
            assert_eq!(n.f, [1280. * x[0]]);
        }
        assert_eq!(n.tral_stats.active_evals, before);
        Ok(())
    }

    #[test]
    fn unlimited_sample_batches_only_misses_and_preserves_negative_zero() -> Result<()> {
        let mut b = probe_builder()?;
        let idle = b.node("idle");
        let drift = b.node("drift");
        let moving = b.node("moving");
        for i in 0..1281 {
            let pin = match i {
                15 => drift,
                1280 => moving,
                _ => idle,
            };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers, radius| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut cache = ProbeCache::with_limits(&c.core, &arenas, None, radius, 0.05);
            let v = 2_f64.powi(-10);
            let x = [-v, v, 0.];
            let y = [-v, v + 2_f64.powi(-31), -0.];
            // Neither a transition nor a fixed Newton history proves
            // equivalence with SAMPLE. First prime the limiter, then verify.
            n.eval_locked(0., &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
            assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 1., &x)?);
            assert!(cache
                .devices
                .iter()
                .all(|d| d.reuse == Reuse::Stationary && !d.unlimited));
            let first = n.tral_stats.active_evals;
            assert!(!cache.sample_unlimited(&c.core, &mut arenas, n, 1., &x, false)?);
            assert_eq!(n.tral_stats.active_evals - first, 1281);
            assert!(cache.devices.iter().all(|d| d.unlimited));
            let before = n.tral_stats.active_evals;
            let shifted = cache.sample_unlimited(&c.core, &mut arenas, n, 2., &y, false)?;
            assert_eq!(shifted, radius > 0.);
            assert_eq!(
                n.tral_stats.active_evals - before,
                if shifted { 1 } else { 2 }
            );
            assert_eq!(
                arenas.devices[1280].snapshot_states().state_values()[0].to_bits(),
                (-0_f64).to_bits()
            );
            let bits = |n: &Native| {
                n.f.iter()
                    .chain(&n.q)
                    .chain(&n.current_scale)
                    .chain(&n.local_charge)
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>()
            };
            let sampled = bits(n);
            if shifted {
                assert!(!cache.sample_unlimited(&c.core, &mut arenas, n, 2., &y, true)?);
                assert_eq!(bits(n), sampled);
                assert_eq!(n.tral_stats.active_evals - before, 2);
                assert_eq!(cache.devices[1280].sample_calls, 2);
            }
            n.eval_locked(2., &y, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
            assert_eq!(sampled, bits(n));
            Ok(sampled)
        };
        let strict = run(1, 0.)?;
        for workers in [1, 4, 8, 20] {
            assert_eq!(run(workers, CONDENSE_LIMITS.0)?, strict);
        }
        Ok(())
    }

    #[test]
    fn probe_radius_accepts_only_finite_in_range_overrides() {
        assert_eq!(probe_radius(None), 0.);
        assert_eq!(probe_theta(None), 0.1);
        for invalid in ["NaN", "inf", "-1e-6", "1.00001", "invalid"] {
            assert_eq!(probe_theta(Some(invalid)), DEFAULT_THETA);
        }
        for theta in [0., 0.125, 1.] {
            assert_eq!(probe_theta(Some(&theta.to_string())), theta);
        }
        for invalid in ["NaN", "inf", "-1e-6", "1.1e-4", "invalid"] {
            assert_eq!(probe_radius(Some(invalid)), DEFAULT_RADIUS);
        }
        for radius in [0., 1e-9, 5e-6, 1e-4] {
            assert_eq!(probe_radius(Some(&radius.to_string())), radius);
        }
    }

    #[test]
    fn zero_radius_residual_skips_derivatives_and_charge_guard_scales_with_k() {
        let mut point = ProbePoint {
            x: &[],
            t: 0.,
            gmin: 0.,
            k: None,
            same_stage: true,
            persist: true,
            refold: false,
            k_changed: false,
            split: false,
            radius: DEFAULT_RADIUS,
            theta: DEFAULT_THETA,
        };
        assert!(matches!(point.stamp(), MappedStamp::Residual));
        point.k = Some(1.);
        assert!(matches!(point.stamp(), MappedStamp::Newton));
        point.radius = 1e-5;
        assert!(point.within_slope([0., 0.], 0., 1e-14));
        point.k = Some(100.);
        assert!(!point.within_slope([0., 0.], 0., 1e-14));
        assert!(point.within_slope([0., 1e-8], 0., 1e-14));
        point.k = None;
        assert!(matches!(point.stamp(), MappedStamp::Newton));
        assert!(!point.within_slope([0., 0.], 0., 1e-14));
        point.theta = 0.;
        assert!(!point.within_slope([1., 1.], 1e-20, 0.));
    }

    #[test]
    fn slope_guard_rejects_high_gm_and_hits_quiescent_pins_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
        let quiet = b.node("quiet");
        let switching = b.node("switching");
        for pin in [quiet, switching] {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers, radius| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let n = w.native.as_mut().unwrap();
            let pool = n.pool.clone();
            let mut arenas = pool.lock().unwrap();
            let h = 2_f64.powi(-18);
            let mut x = [512. * h, 1023. * h + 2_f64.powi(-28)];
            n.eval_locked(0., &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
            let mut cache = ProbeCache::with_limits(&c.core, &arenas, None, radius, DEFAULT_THETA);
            assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 1., &x)?);
            // Same step, slopes one and eight. Only the switching pin
            // crosses the kink, where its old tangent would be wrong.
            for v in &mut x {
                *v -= 2_f64.powi(-27);
            }
            assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 2., &x)?);
            assert_eq!(cache.had_displaced_hits(), radius > 0.);
            assert_eq!(cache.devices[0].calls, if radius > 0. { 1 } else { 2 });
            assert_eq!(cache.devices[1].calls, 2);
            Ok(n.f
                .iter()
                .chain(&n.q)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        let exact = run(1, 0.)?;
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, 10e-6)?, exact);
        }
        Ok(())
    }

    #[test]
    fn tight_entry_declines_cool_down_then_rearm_at_zero_ulp() -> Result<()> {
        let bank = Circuit::test_probe_bank(None)?;
        let run = |workers, arm| -> Result<_> {
            let mut c = bank.worker_clone()?;
            c.chord_depth = 2;
            c.set_osdi_workers(workers);
            let target = 1. / 1024.;
            let history = [1280. * target];
            c.stage(0., &[target], 1., &history, &Backend::Sparse)?;
            let initial_calls = c.tral_stats().active_evals;
            let mut bits = Vec::new();
            // Two oversized entry corrections, four skipped entries,
            // then a good predictor and another oversized correction.
            for (i, expected) in [1, 2, 2, 2, 2, 2, 3, 4].into_iter().enumerate() {
                if arm {
                    c.arm_stage_tangent();
                }
                let guess = if i == 6 { target } else { -0. };
                let t = i as f64 + 1.;
                let (x, report) = c
                    .factored_stage(t, &[guess], 1., &history, &Backend::Sparse, &mut None)
                    .map_err(|e| e.cause)?;
                let endpoint = c.sample_endpoint(t, &x, report, true)?;
                bits.push(x[0].to_bits());
                for (_, state) in endpoint.native.unwrap().iter() {
                    bits.push(state.state_values()[0].to_bits());
                }
                let w = c.workspace.lock().unwrap();
                if i == 0 {
                    // Both paths probe once inside Newton. The extra entry
                    // pass must hand off its exact work, adding no callbacks.
                    let passes = w.probe_cache.as_ref().unwrap().passes;
                    assert_eq!(passes, 1 + u64::from(arm));
                    bits.push(w.native.as_ref().unwrap().tral_stats.active_evals - initial_calls);
                }
                assert_eq!(w.chords.entry_probes, if arm { expected } else { 0 });
                assert_eq!(w.chords.entries, usize::from(arm && i >= 6));
            }
            Ok(bits)
        };
        let reference = run(1, false)?;
        for workers in [1, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn checkpoint_after_two_entry_declines_replays_at_zero_ulp() -> Result<()> {
        use crate::{Config, Method, Simulator};

        let bank = Circuit::test_probe_bank(None)?;
        let start = |osdi_workers| {
            Simulator::new(
                bank.worker_clone()?,
                Config {
                    method: Method::TrBdf2,
                    backend: Backend::Sparse,
                    chord_depth: 2,
                    initial_step: 1.,
                    max_step: 1.,
                    adaptive: false,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )
        };
        let trace = |sim: &mut Simulator| -> Result<_> {
            let before = sim.circuit.workspace.lock().unwrap().chords.entry_probes;
            let mut bits = Vec::new();
            for _ in 0..5 {
                let step = sim.step(6.)?.0;
                bits.extend([step.end.to_bits(), sim.trajectory_hash]);
                bits.extend(
                    step.stage
                        .iter()
                        .chain(step.last.iter())
                        .map(|v| v.to_bits()),
                );
                bits.push(sim.accepted_osdi_states(0).unwrap()[0].to_bits());
            }
            let w = sim.circuit.workspace.lock().unwrap();
            assert_eq!(w.chords.entry_probes - before, 5);
            Ok(bits)
        };
        let run = |workers| -> Result<_> {
            let mut live = start(workers)?;
            live.advance(1.)?;
            // Exercise two genuine declines at the accepted zero bias without
            // advancing the integrator or changing the checkpointed state.
            let c = &live.circuit;
            c.stage(1., &[0.], 1., &[0.], &Backend::Sparse)?;
            for _ in 0..2 {
                c.arm_stage_tangent();
                c.stage(1., &[1. / 1024.], 1., &[0.], &Backend::Sparse)?;
            }
            {
                let w = c.workspace.lock().unwrap();
                assert_eq!(w.stage_tangent.as_ref().unwrap().gate.cooldown, 4);
            }
            let mut disk = Vec::new();
            live.save_analog(&mut disk)?;
            let expected = trace(&mut live)?;
            let mut replay = start(workers)?;
            replay.restart_analog(&disk[..])?;
            assert_eq!(trace(&mut replay)?, expected);
            Ok(expected)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn declined_probe_hands_off_exact_derivatives_and_transition_bits() -> Result<()> {
        let bank = pure_limiter_bank()?;
        for workers in [1, 20] {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            w.direct_csc = true;
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let eq = Equation::Transient(1., &[0.]);
            w.stamp_newton(&c, 1., &[0.], eq, Some(&mut arenas), true);
            assert!(w.native_error.is_none());
            w.native.as_mut().unwrap().save_chord_history(&mut arenas)?;
            // A zero contraction threshold forces a clean decline.
            assert!(w
                .try_chord(&c, 1., &[-0.], eq, Some(&mut arenas), 0.)?
                .is_none());
            let calls = w.native.as_ref().unwrap().tral_stats.active_evals;
            w.handoff_probe(1., 1.);
            w.restore_chord(&mut arenas, None)?;
            assert!(!w.stamp_direct::<true>(&c.core, 1., &[-0.], eq, Some(&mut arenas))?);
            let n = w.native.as_ref().unwrap();
            assert_eq!(calls, n.tral_stats.active_evals);
            assert_eq!(n.jr[0], 1280.);
            assert!(arenas
                .snapshots()
                .iter()
                .all(|(_, image)| { image.state_values()[0].to_bits() == (-0_f64).to_bits() }));
        }
        Ok(())
    }

    #[test]
    fn default_interior_skip_still_samples_every_limiter_at_endpoint() -> Result<()> {
        let bank = pure_limiter_bank()?;
        let run = |workers| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut w = c.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            let x = [2_f64.powi(-10)];
            let y = [x[0] + 2_f64.powi(-29)];
            let gmin = c.core.gmin;
            w.native.as_mut().unwrap().eval_locked(
                0.,
                &x,
                EvalMode::SAMPLE,
                gmin,
                false,
                &mut arenas,
            )?;
            w.direct_csc = true;
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let eq = Equation::Transient(1., &[]);
            w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
            assert!(w.native_error.is_none());
            let calls = w.native.as_ref().unwrap().tral_stats.active_evals;
            w.interior_newton = true;
            w.stamp_newton(&c, 1., &y, eq, Some(&mut arenas), true);
            assert!(w.native_error.is_none());
            assert!(w.jacobian_cache.as_ref().unwrap().had_displaced_hits());
            let n = w.native.as_mut().unwrap();
            assert_eq!(calls, n.tral_stats.active_evals);
            n.eval_locked(1., &y, EvalMode::SAMPLE, gmin, false, &mut arenas)?;
            assert_eq!(calls + 1280, n.tral_stats.active_evals);
            assert!(arenas
                .snapshots()
                .iter()
                .all(|(_, image)| { image.state_values()[0].to_bits() == y[0].to_bits() }));
            Ok(n.f
                .iter()
                .chain(&n.q)
                .chain(&n.local_charge)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn invalidate_residual_probe_only_leaves_the_folded_jacobian_reusable() -> Result<()> {
        let c = pure_limiter_bank()?;
        let mut w = c.workspace.lock().unwrap();
        let pool = w.native.as_ref().unwrap().pool.clone();
        let mut arenas = pool.lock().unwrap();
        w.mode = EvalMode {
            limit: true,
            ..EvalMode::SAMPLE
        };
        let x = [0.];
        let eq = Equation::Transient(1., &x);
        w.direct_csc = true;
        w.stamp_newton(&c, 1., &x, eq, Some(&mut arenas), true);
        if let Some(e) = w.native_error.take() {
            return Err(e);
        }
        w.native.as_mut().unwrap().save_chord_history(&mut arenas)?;
        let before = w.native.as_ref().unwrap().tral_stats.active_evals;
        assert!(!w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert!(!w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert_eq!(
            w.native.as_ref().unwrap().tral_stats.active_evals - before,
            1280
        );
        w.restore_chord(&mut arenas, None)?;
        assert!(!w.probe_cache.as_ref().unwrap().sums_valid);
        let jac = w.jacobian_cache.as_ref().unwrap();
        assert!(jac.sums_valid && jac.jacobian.as_ref().unwrap().valid_jr);
        assert!(!w.stamp_direct::<true>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert_eq!(
            w.native.as_ref().unwrap().tral_stats.active_evals - before,
            1280
        );
        assert!(!w.stamp_direct::<false>(&c.core, 1., &x, eq, Some(&mut arenas))?);
        assert_eq!(
            w.native.as_ref().unwrap().tral_stats.active_evals - before,
            2560
        );
        Ok(())
    }

    #[test]
    fn short_and_multicolor_rows_skip_clean_pins_without_regrouping() {
        let mut pins = Vec::new();
        let mut row = Row::prepare(vec![(0, 0), (1, 1), (BATCH, 2)], false, &[1, 0], &mut pins);
        let mut short = Row::prepare(vec![(1, 1)], false, &[0], &mut pins);
        // Color order gives (1e16 - 1e16) + 1. Reducing the two pins
        // in batch zero separately would lose the final unit.
        let mut values = [[-1e16; 4], [1.; 4], [1e16; 4]];
        assert_eq!(row.sum(&pins, &values, &[3, 1]), [1.; 4]);
        assert_eq!(short.sum(&pins, &values, &[2]), [1.; 4]);
        values[2].fill(f64::NAN);
        values[1].fill(2.);
        assert_eq!(row.sum(&pins, &values, &[2, 0]), [2.; 4]);
        assert_eq!(short.sum(&pins, &values, &[1]), [1.; 4]);
        // Changing the first color invalidates its entire suffix.
        values[2].fill(1e16 + 2.);
        assert_eq!(row.sum(&pins, &values, &[0, 1]), [4.; 4]);
    }

    #[test]
    fn affine_limiter_bank_tracks_moving_history_and_dirty_slots_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
        let slow = b.node("slow");
        // Put the two device rows in different RHS and CSC chunks.
        for i in 0..4096 {
            let pin = b.private_node();
            b.resistor(pin, slow, 37. + i as f64);
            b.capacitor(pin, slow, 1.7e-5);
        }
        let fast = b.node("fast");
        for i in 0..1280 {
            let pin = if i % 4 == 0 { fast } else { slow };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        b.resistor(slow, fast, 137.);
        b.capacitor(slow, fast, 1.3e-4);
        let bank = b.build()?;
        let run = |workers, affine| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            x[1..fast.0].fill(1. / 1024.);
            let mut trace = Vec::new();
            let h = 2_f64.powi(-18);
            let v = 512. * h;
            let dv = 2_f64.powi(-27);
            for (step, (bias, drive, k)) in [
                (v, 512., 1.),
                (v + dv, 1025., 1.),
                (v + 2. * dv, 512., 1.),
                (v + dv, 1025., 3.25),
                (v + dv, 1025., 3.25),
                (v + dv, 1025., 3.25),
                (v + 2. * dv, 1025., 3.25),
            ]
            .into_iter()
            .enumerate()
            {
                let t = step as f64;
                if step == 6 {
                    // A split, unlimited Jacobian replaces the folded CSC.
                    // The next same-k stamp must restore it even on all hits.
                    c.capacitance(t - 1., &x)?;
                }
                let mut w = c.workspace.lock().unwrap();
                w.fast_solve = affine;
                w.mode = EvalMode {
                    limit: true,
                    ..EvalMode::SAMPLE
                };
                let pool = w.native.as_ref().unwrap().pool.clone();
                let mut arenas = pool.lock().unwrap();
                if !affine {
                    w.invalidate_probe_jr();
                }
                x[slow.0] = bias;
                x[fast.0] = drive * h;
                if step == 0 {
                    w.native.as_mut().unwrap().eval_locked(
                        t,
                        &x,
                        EvalMode::SAMPLE,
                        c.core.gmin,
                        false,
                        &mut arenas,
                    )?;
                    if affine {
                        w.jacobian_cache = Some(Box::new(ProbeCache::with_limits(
                            &c.core,
                            &arenas,
                            Some((&w.matrix, &w.rc)),
                            10e-6,
                            DEFAULT_THETA,
                        )));
                    }
                }
                w.direct_csc = true;
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                w.stamp_newton(
                    &c,
                    t,
                    &x,
                    Equation::Transient(k, &x),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                let n = w.native.as_ref().unwrap();
                let cache = w.jacobian_cache.as_ref().unwrap();
                if affine {
                    let calls = n.tral_stats.active_evals - before;
                    // The first displacement hits, but the next SAMPLE
                    // changes history by less than the radius and must miss.
                    // Both rows change through step 3. Step 4 proves
                    // stationarity before the next two hits.
                    assert_eq!(
                        calls,
                        [1280, 320, 1280, 1280, 1280, 0, 0][step],
                        "step {step}"
                    );
                    assert_eq!(cache.had_displaced_hits(), matches!(step, 1 | 6));
                    assert_eq!(cache.devices[1].calls, [1, 1, 2, 3, 4, 4, 4][step]);
                    let j = cache.jacobian.as_ref().unwrap();
                    let mask = match step {
                        1 => 0x1111_1111_1111_1111,
                        5 | 6 => 0,
                        _ => u64::MAX,
                    };
                    assert!(j.dirty_batches.iter().all(|&bits| bits == mask));
                    let rhs = match step {
                        5 => 0,
                        6 => 0xeeee_eeee_eeee_eeee,
                        _ => u64::MAX,
                    };
                    assert!(cache.dirty_batches.iter().all(|&bits| bits == rhs));
                }
                trace.extend(n.jr.iter().chain(&w.rhs).map(|v| v.to_bits()));
                let n = w.native.as_mut().unwrap();
                n.eval_locked(t, &x, EvalMode::SAMPLE, c.core.gmin, false, &mut arenas)?;
                let state = arenas.devices[1].snapshot_states();
                assert_eq!(state.state_values()[0].to_bits(), bias.to_bits());
                trace.push(state.state_values()[0].to_bits());
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn displaced_jacobian_checks_voltage_defect_and_skips_entry_shortcut() -> Result<()> {
        let mut bank = Circuit::test_probe_bank(Some((1e-5, DEFAULT_THETA)))?;
        // Across the kink the missed current is below this KCL floor,
        // while its voltage correction exceeds the Newton tolerance.
        Arc::make_mut(&mut bank.core).tolerances[1] = 0.02;
        let h = 2_f64.powi(-18);
        for workers in [1, 20] {
            for (anchor, guess, target, root) in [
                (
                    1023. - 1. / 256.,
                    1023. + 1. / 256.,
                    1023. + 1. / 256.,
                    1023.375 + 1. / 2048.,
                ),
                // Linear region. A 30 µV update would otherwise finish on
                // the first tangent through the wider entry chord radius.
                (512., 512. + 1. / 512., 520., 520.),
            ] {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                c.workspace.lock().unwrap().full_newton = true;
                c.charges_at(0., &[anchor * h])?;
                c.stage(
                    1.,
                    &[anchor * h],
                    1.,
                    &[1280. * anchor * h],
                    &Backend::Sparse,
                )?;
                let (x, report) = c
                    .factored_stage(
                        2.,
                        &[guess * h],
                        1.,
                        &[1280. * target * h],
                        &Backend::Sparse,
                        &mut None,
                    )
                    .map_err(|e| e.cause)?;
                assert_eq!(x[0].to_bits(), (root * h).to_bits());
                assert!(report.iterations > 1);
                assert_eq!(c.newton_timing().chord_solves, 0);
                let w = c.workspace.lock().unwrap();
                let cache = w.jacobian_cache.as_ref().unwrap();
                // Only the displaced first iterate skipped its callbacks.
                assert_eq!(cache.devices[0].calls, cache.passes - 1);
            }
        }
        Ok(())
    }

    #[test]
    fn small_chord_checks_displaced_residual_and_retained_jacobian() -> Result<()> {
        let mut b = probe_builder()?;
        let pin = b.node("out");
        let drive = b.node("drive");
        for _ in 0..1280 {
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        // The drive forces a full first update and a contracting follow-up.
        // At the kink, the KCL floor masks a voltage defect on the other row.
        b.resistor(drive, GROUND, 1. / 128.);
        b.set_newton_tolerances(1e-4, 0.02, 1e-8)?;
        let mut bank = b.build()?;
        bank.workspace.lock().unwrap().fast_solve = true;
        Arc::make_mut(&mut bank.core).affine_probe_limits = Some((1e-5, DEFAULT_THETA));
        let h = 2_f64.powi(-18);
        let anchor = (1023. - 1. / 256.) * h;
        for workers in [1, 20] {
            for residual in [true, false] {
                let c = bank.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = [anchor, 0.];
                c.charges_at(0., &x)?;
                c.stage(1., &x, 1., &[1280. * anchor, 0.], &Backend::Sparse)?;
                let (guess, target) = if residual {
                    // A displaced slope-one residual predicts zero correction.
                    let mut w = c.workspace.lock().unwrap();
                    let n = w.native.as_mut().unwrap();
                    let pool = n.pool.clone();
                    let mut arenas = pool.lock().unwrap();
                    let mut cache = ProbeCache::new(&c.core, &arenas, None, true, false);
                    assert!(!cache.evaluate(&c.core, &mut arenas, n, workers, 1., &x)?);
                    w.probe_cache = Some(Box::new(cache));
                    (anchor, 1023. + 1. / 256.)
                } else {
                    // Only the Jacobian hits off-anchor. The exact residual
                    // gives a small 1/16 h update but leaves a 7/16 h defect.
                    (anchor - h / 256., 1023.4375)
                };
                let (y, _) = c.stage(
                    2.,
                    &[guess, 0.],
                    1.,
                    &[1280. * target * h, 0.5],
                    &Backend::Sparse,
                )?;
                let root = (1023. + (target - 1020.) / 8.) * h;
                assert_eq!(y[pin.0].to_bits(), root.to_bits());
                assert_eq!(c.workspace.lock().unwrap().chords.solves, 1);
            }
        }
        Ok(())
    }

    #[test]
    fn declined_affine_endpoint_refreshes_only_displaced_limiters() -> Result<()> {
        let mut b = probe_builder()?;
        let moving = b.node("moving");
        let idle = b.node("idle");
        for i in 0..1280 {
            let pin = if i % 4 == 0 { moving } else { idle };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        }
        let bank = b.build()?;
        let run = |workers| -> Result<_> {
            let c = bank.worker_clone()?;
            c.set_osdi_workers(workers);
            {
                let mut w = c.workspace.lock().unwrap();
                w.fast_solve = true;
                w.full_newton = true;
                let pool = w.native.as_ref().unwrap().pool.clone();
                let arenas = pool.lock().unwrap();
                w.jacobian_cache = Some(Box::new(ProbeCache::with_limits(
                    &c.core,
                    &arenas,
                    Some((&w.matrix, &w.rc)),
                    10e-6,
                    DEFAULT_THETA,
                )));
            }
            let h = 2_f64.powi(-18);
            let anchor = (1023. - 1. / 256.) * h;
            c.charges_at(0., &[anchor, 0.])?;
            c.stage(
                1.,
                &[anchor, 0.],
                1.,
                &[320. * anchor, 0.],
                &Backend::Sparse,
            )?;
            // A tiny step across the kink passes the slope-one guard.
            // The unlimited endpoint rejects it, so only the moving
            // devices must restamp at slope eight.
            let trial = (1023. + 1. / 256.) * h;
            let (y, _) = c.stage(2., &[trial, 0.], 1., &[320. * trial, 0.], &Backend::Sparse)?;
            assert_eq!(
                y[moving.0].to_bits(),
                ((1023.375 + 1. / 2048.) * h).to_bits()
            );
            let w = c.workspace.lock().unwrap();
            let cache = w.jacobian_cache.as_ref().unwrap();
            // Anchor, prediction, fresh tangent, and root verification.
            assert_eq!(cache.passes, 4);
            for (i, d) in cache.devices.iter().enumerate() {
                let expected = if i % 4 == 0 {
                    (3, Reuse::Transition(2_f64.to_bits()))
                } else {
                    (1, Reuse::Stationary)
                };
                assert_eq!((d.calls, d.reuse), expected);
            }
            let n = w.native.as_ref().unwrap();
            Ok(y.iter()
                .chain(&n.jr)
                .chain(&w.rhs)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>())
        };
        let reference = run(1)?;
        for workers in [4, 20] {
            assert_eq!(run(workers)?, reference);
        }
        Ok(())
    }

    #[test]
    fn jacobian_replay_matches_fresh_scatter_and_limiter_bits_at_zero_ulp() -> Result<()> {
        let mut b = probe_builder()?;
        let rail = b.node("rail");
        let gate = b.node("gate");
        b.resistor(gate, rail, 137.);
        b.capacitor(gate, rail, 1.3e-4);
        for i in 0..1281 {
            let pin = if i == 0 { gate } else { rail };
            // Tied terminals contribute multiple derivatives to one CSC slot.
            let other = if i % 5 == 1 { rail } else { GROUND };
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, other], 27.)?;
        }
        let circuit = b.build()?;
        assert!(circuit.core.replayable_limiters && circuit.core.pure_osdi_transient);
        let run = |workers, cached: bool| -> Result<_> {
            let mut template = circuit.clone();
            if !cached {
                Arc::make_mut(&mut template.core).replayable_limiters = false;
            }
            let mut c = template.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            let mut w = c.workspace.lock().unwrap();
            let Workspace { sparse, matrix, .. } = &mut *w;
            CachedNewtonLu::prepare(
                &mut sparse[0],
                matrix,
                &Backend::Sparse,
                workers,
                &c.core.plans.newton_plan,
            )?;
            if w.use_fused() {
                w.prepare_fused(&c.core)?;
            }
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let mut trace = Vec::new();
            let mut k = 1_f64;
            let mut t = 1_f64;
            for step in 0..15 {
                match step {
                    2 => {
                        w.native.as_mut().unwrap().save_chord_history(&mut arenas)?;
                        x[gate.0] = -0.;
                    }
                    3 => w
                        .native
                        .as_ref()
                        .unwrap()
                        .restore_chord_history(&mut arenas)?,
                    6 => {
                        k = k.next_up();
                        if cached {
                            // The coefficient alone changes. Poison both the
                            // short tied row's inputs and the rail batch sums
                            // until the gmin change refreshes them next pass.
                            w.fast_solve = true;
                            let j = w
                                .jacobian_cache
                                .as_mut()
                                .unwrap()
                                .jacobian
                                .as_mut()
                                .unwrap();
                            let Columns::Strict(j) = &mut j.columns else {
                                panic!()
                            };
                            j.values.fill([f64::NAN]);
                            for slot in j.slots.iter_mut().flatten() {
                                for batch in &mut slot.row.batches {
                                    batch.sum = [f64::NAN];
                                }
                            }
                        }
                    }
                    7 => Arc::make_mut(&mut c.core).gmin = -0.,
                    8 => t = t.next_up(),
                    10 => x[gate.0] = 1020. / 262144.,
                    12 => x[gate.0] = 1025. / 262144.,
                    _ => (),
                }
                let before = w.native.as_ref().unwrap().tral_stats.active_evals;
                w.direct_csc = true;
                w.stamp_newton(
                    &c,
                    t,
                    &x,
                    Equation::Transient(k, &x),
                    Some(&mut arenas),
                    true,
                );
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                assert!(w.direct_csc);
                if step == 6 && cached {
                    let j = w
                        .jacobian_cache
                        .as_ref()
                        .unwrap()
                        .jacobian
                        .as_ref()
                        .unwrap();
                    assert!(j.dirty_batches.iter().all(|&bits| bits == 0));
                    let Columns::Strict(j) = &j.columns else {
                        panic!()
                    };
                    assert!(j.values.iter().all(|v| v[0].is_nan()));
                }
                let n = w.native.as_ref().unwrap();
                let calls = n.tral_stats.active_evals - before;
                let expected = match step {
                    6 | 8 if w.persist_probes => 0,
                    1 | 3 | 5 | 9 | 14 => 0,
                    2 | 4 | 10..=13 => 1,
                    _ => 1281,
                };
                assert_eq!(calls, if cached { expected } else { 1281 }, "step {step}");
                assert_eq!(n.limited, matches!(step, 10 | 11));
                trace.extend([n.bound_step.to_bits(), u64::from(n.limited)]);
                for field in [&n.f, &n.q, &n.jr, &w.rhs] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
                let image = arenas.devices[0].snapshot_states();
                trace.extend(image.state_values().iter().map(|v| v.to_bits()));
            }
            drop(arenas);
            drop(w);
            let calls: u64 = c.tral_arena_stats().iter().map(|a| a.active_evals).sum();
            assert_eq!(calls, c.tral_stats().active_evals);
            Ok(trace)
        };
        let reference = run(1, false)?;
        assert_eq!(run(20, false)?, reference);
        for workers in [1, 4, 20] {
            assert_eq!(run(workers, true)?, reference);
        }
        Ok(())
    }

    #[test]
    fn cached_probes_match_fresh_scatter_and_replay_limiter_history() -> Result<()> {
        let mut builder = probe_builder()?;
        let rail = builder.node("rail");
        let gate = builder.node("gate");
        let pins: Vec<_> = (0..12).map(|i| builder.node(&format!("p{i}"))).collect();
        // The first pin changes independently. Exercise a shared rail,
        // conflicts across batches and a one-device tail at 20 workers.
        for i in 0..1281 {
            let pair = if i == 0 {
                [gate, GROUND]
            } else {
                let batch = i / BATCH;
                [pins[(batch + i % 3) % pins.len()], rail]
            };
            builder.add_osdi_instance("limiter", &[], &[], &[], &pair, 27.)?;
        }
        let circuit = builder.build()?;
        let run = |workers, cached: bool| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.set_osdi_workers(workers);
            let mut x = c.initial();
            for (j, pin) in pins.iter().enumerate() {
                x[pin.0] = (j as f64 - 6.) * 1e-6;
            }
            let mut w = c.workspace.lock().unwrap();
            let pool = w.native.as_ref().unwrap().pool.clone();
            let mut arenas = pool.lock().unwrap();
            let mut positive = vec![];
            let mut trace = Vec::new();
            w.mode = EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            };
            let mut k = 1_f64;
            for step in 0..12 {
                match step {
                    2 => x[gate.0] = -0.,
                    5 => k = k.next_up(),
                    6 => Arc::make_mut(&mut c.core).gmin = -0.,
                    8 => arenas.restore(&positive)?,
                    10 => x[gate.0] = 1020. / 262144.,
                    _ => (),
                }
                let before = arenas.devices[0].snapshot_states().epoch();
                let t = step as f64;
                w.rhs.fill(-0.);
                let declined = if cached {
                    w.stamp_direct::<false>(
                        &c.core,
                        t,
                        &x,
                        Equation::Transient(k, &x),
                        Some(&mut arenas),
                    )?
                } else {
                    let Workspace {
                        native,
                        rhs,
                        linear_terms,
                        rc,
                        frozen_linear,
                        mode,
                        ..
                    } = &mut *w;
                    let n = native.as_mut().unwrap();
                    n.eval_stamp(
                        t,
                        &x,
                        *mode,
                        c.core.gmin,
                        false,
                        &mut arenas,
                        osdi::StampForm::TransientDelta(k),
                    )?;
                    if !n.limited {
                        let plan = osdi::LinearDeltaPlan::new(n, linear_terms, rc)?;
                        n.delta_system::<false>(rhs, &plan, frozen_linear, &c.core.q, &x, (k, &x))?;
                    }
                    n.limited
                };
                if cached && step == 2 {
                    let cache = w.probe_cache.as_ref().unwrap();
                    assert!(!cache.rows[rail.0].batches.is_empty());
                    assert_eq!(cache.dirty_batches[0], 1);
                    assert!(cache.dirty_batches[1..].iter().all(|&dirty| dirty == 0));
                }
                let image = arenas.devices[0].snapshot_states();
                if step == 0 {
                    positive.push((0, image.clone()));
                }
                let hit = cached && matches!(step, 1 | 4 | 5 | 7);
                assert_eq!(before == image.epoch(), hit, "step {step}, {workers}T");
                assert_eq!(image.state_values()[0].to_bits(), x[gate.0].to_bits());
                assert_eq!(declined, step >= 10);
                let n = w.native.as_ref().unwrap();
                for field in [&n.f, &n.q, &w.rhs] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
            }
            Ok(trace)
        };
        let reference = run(1, false)?;
        for workers in [1, 4, 20] {
            assert_eq!(reference, run(workers, true)?);
        }
        Ok(())
    }
}
