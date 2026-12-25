//! Opt-in transient execution for static CMOS. All rows retain their assembled
//! indices, including voltage-source currents. The ordinary simulator owns
//! startup, unsupported circuits and protected decisions.
//!
//! The fast path is deliberately restricted to memoryless MOS1 channels with
//! conservative terminal charges and linear MNA stamps. A topology proof is
//! necessary but insufficient to replace a device with private state.
use super::multirate::MultiRate;
use super::vx_islands::{Islands, Topology};
use super::{Circuit, Node, PartitionId, GROUND};
use crate::linear::{self, Matrix};
use crate::{
    error, voltage, Config, DenseStep, DeviceEval, EvalPoint, LocalStamp, Method, MosType,
    ReducedPreset, Result, Simulator, Source,
};
use std::cell::RefCell;
use std::sync::Arc;

/// Counts are for the assembled circuit. A qualified island may still spend
/// every step awake. Only committed work contributes to the charge totals.
#[derive(Clone, Debug, Default)]
pub struct VxStats {
    pub devices: usize,
    pub partitions: usize,
    pub digital_devices: usize,
    pub digital_partitions: usize,
    /// Subset of proven partitions eligible for RC scheduling.
    pub slow_partitions: usize,
    pub slow_devices: usize,
    /// Lanes used by the parallel MOS calibration, zero on fallback.
    pub calibration_workers: usize,
    pub steps: usize,
    pub macro_steps: usize,
    /// Omitted channel steps less the once-per-window recalibration.
    pub skipped_device_steps: usize,
    pub wakes: usize,
    /// Committed multi-rate receiver solves and their charge ledger.
    pub reflux_steps: usize,
    pub transferred: f64,
    pub imbalance: f64,
    /// Absolute net terminal charge movement on clamped outputs, C.
    pub clamp_charge: f64,
    pub fallback: Option<&'static str>,
}

/// Create with [Circuit::vx_transient]. All observations and strobe times
/// must be registered before running. Times are seconds, charge is coulombs.
pub struct VxTransientDriver {
    sim: Simulator,
    islands: Option<Islands>,
    cells: Vec<Cell>,
    ports: Option<Ports>,
    vdd: Node,
    rail: f64,
    stats: VxStats,
    strobes: Vec<(f64, f64)>,
}

struct Cell {
    input: Node,
    output: Node,
    pair: [usize; 2],
}

impl Circuit {
    /// Start a VX run with a nominal DC rail and all resolved observation
    /// rows. Use the same Config and preset as for the monolithic reference.
    pub fn vx_transient(
        self,
        config: Config,
        vdd: Node,
        observed: &[Node],
    ) -> Result<VxTransientDriver> {
        let n = self.core.init.len();
        if vdd.0 >= n || observed.iter().any(|r| *r != GROUND && r.0 >= n) {
            return Err(error("unknown VX row"));
        }
        let supply = self
            .dc_boundaries(&[], |_| {})?
            .into_iter()
            .find(|b| b.rail == vdd && b.voltage.is_finite() && b.voltage > 0.);
        let rail = supply.map_or(0., |b| b.voltage);
        let mut stats = VxStats::default();
        let mut cells = vec![];
        let mut ports = None;
        let mut islands = None;
        if supply.is_none() || matches!(self.reduced_preset, Some(ReducedPreset::Ax)) {
            let t = Topology::new(&self)?;
            stats.devices = t.plan.order().len();
            stats.partitions = t.plan.partitions().len();
            stats.fallback = Some(if supply.is_none() {
                "unfixed supply"
            } else {
                "ax preset"
            });
        } else {
            let proof = self.vx_islands("vx", vdd, observed)?;
            let plan = proof.plan();
            stats.devices = plan.order().len();
            stats.partitions = plan.partitions().len();
            stats.digital_partitions = proof.digital().len();
            stats.digital_devices = proof
                .digital()
                .iter()
                .map(|&id| plan.devices(id).len())
                .sum();
            if proof.digital().is_empty() {
                stats.fallback = Some("no proven islands");
            } else if !supported(&self, &config) {
                stats.fallback = Some("unsupported transient laws");
            } else {
                let t = Topology::new(&self)?;
                if !t.floating_passive {
                    for &id in proof.digital() {
                        if let Some(cell) = cell(&self, &proof, id, vdd, rail) {
                            if t.can_cut[cell.output.0] && !reference(&self, cell.output) {
                                cells.push(cell);
                            }
                        }
                    }
                    if !cells.is_empty() {
                        ports = Ports::find(&self, &t, observed, &config)?;
                    }
                }
                stats.slow_partitions = cells.len();
                stats.slow_devices = cells.len() * 2;
                if cells.is_empty() {
                    stats.fallback = Some("no supported cut");
                }
            }
            islands = Some(proof);
        }
        let sim = Simulator::new(self, config, vec![], true)?;
        Ok(VxTransientDriver {
            sim,
            islands,
            cells,
            ports,
            vdd,
            rail,
            stats,
            strobes: vec![],
        })
    }
}

fn reference(c: &Circuit, node: Node) -> bool {
    c.core.names.iter().any(|(name, &row)| {
        let leaf = name.rsplit('.').next().unwrap_or(name);
        row == node
            && (leaf.starts_with("vref")
                || leaf.starts_with("ref_")
                || matches!(leaf, "ref" | "refp" | "refn" | "reference"))
    })
}

fn supported(c: &Circuit, config: &Config) -> bool {
    let core = &c.core;
    !matches!(config.backend, linear::Backend::Schur { .. })
        && !config.uic
        && config.white_noise_seed.is_none()
        && !config.keep_noise_clock
        && config.tral.is_none()
        && c.modal_rc.is_none()
        && c.norton_drives.is_empty()
        && config.flight_record_path.is_none()
        && core.mos1_group.len() == core.devices.len()
        && core.recipes.is_empty()
        && core.diodes.is_empty()
        && core.smooth.is_empty()
        && core.inductors.is_empty()
        && core.norton_ports.is_empty()
        && core.tlines.is_empty()
        && core.lumped_channels.is_empty()
        && core.ports.is_empty()
        && core.rf_ports.is_empty()
        && !core.has_behavioral_sources
        && core.temperature_rows.is_empty()
        && core.rate_guards.is_empty()
        && core.shorts.is_empty()
        && c.channels.is_empty()
        && core.delay_taps.is_empty()
        && c.transitions.is_empty()
        && c.event_bindings.is_empty()
        && c.switches.is_empty()
        && c.drivers.is_empty()
        && core.ic_nodes.is_empty()
        && core.capacitor_ic.is_empty()
        && core.nodeset.is_empty()
        && core.source_jumps.is_empty()
        && core.pulse_resets.is_empty()
        && !core.has_negative_capacitance
        && core.source_bias.iter().all(Option::is_none)
        && core
            .sources
            .iter()
            .all(|(_, _, s)| matches!(s, Source::Dc(_) | Source::Pulse(_) | Source::Pwl(_)))
        && matches!(
            config.method,
            Method::SpiceTrap | Method::Trapezoidal | Method::BackwardEuler | Method::TrBdf2
        )
}

fn cell(c: &Circuit, proof: &Islands, id: PartitionId, vdd: Node, rail: f64) -> Option<Cell> {
    let &[a, b] = proof.plan().devices(id) else {
        return None;
    };
    let pair = [a as usize, b as usize];
    let [first, second] = pair.map(|i| &c.core.mos1_group[i].1);
    let [output, input, _, _] = first.terminals;
    for m in [first, second] {
        let r = if m.kind == MosType::Pmos { vdd } else { GROUND };
        // Even at the edge of the quiet-input band one network must
        // be off, with the complementary network above threshold.
        if m.terminals != [output, input, r, r]
            || !(m.vth > 1e-3 * rail && m.vth < 0.999 * rail)
            || m.lambda < 0.
        {
            return None;
        }
    }
    Some(Cell {
        input,
        output,
        pair,
    })
}

impl VxTransientDriver {
    pub fn stats(&self) -> &VxStats {
        &self.stats
    }

    pub fn initial(&self) -> &[f64] {
        &self.sim.x
    }

    /// The inclusive guard also protects all preceding state on which the
    /// decision depends. A protected run uses the original adaptive mesh.
    pub fn add_strobe(&mut self, decision: Node, time: f64, guard: f64, hold: f64) -> Result<()> {
        if let Some(proof) = &self.islands {
            proof
                .monitor([0.3 * self.rail, 0.7 * self.rail], 0., 0., 1)?
                .add_strobe(decision, time, guard, hold)?;
        } else if decision.0 >= self.sim.x.len()
            || !(time - guard).is_finite()
            || !(time + hold).is_finite()
            || guard < 0.
            || hold < 0.
        {
            return Err(error("invalid VX decision window"));
        }
        self.strobes.push((time - guard, time + hold));
        Ok(())
    }

    /// Deliver only accepted steps. The initial DC sample is available via
    /// `initial`. The callback can sample any row of the dense output.
    pub fn run(mut self, end: f64, mut observe: impl FnMut(&DenseStep)) -> Result<VxStats> {
        if !end.is_finite() || end < 0. {
            return Err(error("invalid VX horizon"));
        }
        if self.strobes.iter().any(|&(a, b)| a <= end && b >= 0.) {
            self.stats.fallback = Some("strobe");
            self.stats.wakes += 1;
        }
        if self.stats.fallback.is_none() {
            let mut engine = Engine::new(&self.sim, &self.cells, self.vdd, self.rail)?;
            engine.run(end, &mut self.stats, &mut self.ports, &mut observe)?;
        } else {
            self.sim.with_mx_defect_governor(|sim| {
                while sim.time < end {
                    let (step, _) = sim.step(end)?;
                    observe(&step);
                    self.stats.steps += 1;
                    sim.recycle_step(step);
                }
                sim.finish_transient()
            })?;
        }
        Ok(self.stats)
    }
}

// MOS1 has no limiter or private history. Keep one stamp per channel for
// calibration and scatter in the original order, independent of lane count.
// Only independent per-channel evaluations run in parallel. Keep enough
// tiles for small decoder arrays to exercise the full worker budget.
const STAMP_GRAIN: usize = 4;

struct Engine<'a> {
    c: &'a Circuit,
    cfg: &'a Config,
    cells: &'a [Cell],
    vdd: Node,
    rail: f64,
    drives: Vec<Drive>,
    fixed: Vec<bool>,
    fanout: Vec<Vec<usize>>,
    input: Vec<Node>,
    cooldown: Vec<u8>,
    factor: RefCell<Option<linear::Factorization>>,
    stamps: Vec<LocalStamp>,
    rows: Vec<usize>,
    index: Vec<usize>,
    awake: Vec<usize>,
    held: Vec<bool>,
    base: Laws,
    state: Point,
    step: f64,
}

// The grounded KVL equation eliminates the voltage and its branch. The
// branch KCL is back-substituted with the complete terminal charge history.
struct Drive {
    row: usize,
    branch: usize,
    sign: f64,
    source: usize,
}

#[derive(Clone)]
struct Laws {
    f: Vec<f64>,
    q: Vec<f64>,
    g: Vec<f64>,
    cap: Vec<f64>,
}

impl Laws {
    fn new(n: usize) -> Self {
        Self {
            f: vec![0.; n],
            q: vec![0.; n],
            g: vec![0.; n],
            cap: vec![0.; n],
        }
    }

    fn add(&mut self, pins: [Node; 4], s: &LocalStamp) {
        for (i, r) in pins.into_iter().enumerate() {
            if r == GROUND {
                continue;
            }
            self.f[r.0] += s.f[i];
            self.q[r.0] += s.q[i];
            for (j, p) in pins.into_iter().enumerate() {
                if r == p {
                    self.g[r.0] += s.jf[4 * i + j];
                    self.cap[r.0] += s.jq[4 * i + j];
                }
            }
        }
    }
}

#[derive(Clone)]
struct Point {
    t: f64,
    x: Arc<[f64]>,
    laws: Laws,
}

struct Trial {
    last: Point,
    steps: Vec<DenseStep>,
    next_step: f64,
}

impl<'a> Engine<'a> {
    fn new(sim: &'a Simulator, cells: &'a [Cell], vdd: Node, rail: f64) -> Result<Self> {
        let c = &sim.circuit;
        let cfg = &sim.config;
        let n = sim.x.len();
        let mut drives = vec![];
        let mut fixed = vec![false; n];
        let mut ideal = vec![false; n];
        let boundaries = c.dc_boundaries(&[], |veto| {
            if veto.reasons == [super::super::BoundaryVetoReason::TimeDependentSource] {
                ideal[veto.branch.0] = true;
            }
        })?;
        for b in boundaries {
            ideal[b.branch.0] = true;
        }
        for k in &c.core.kvl {
            if !ideal[k.row.0] {
                continue;
            }
            let [p, q] = c
                .voltage_source_pins(k.row.0)
                .ok_or_else(|| error("VX voltage source missing pins"))?;
            let (row, sign) = super::super::grounded_rail(p, q)
                .ok_or_else(|| error("invalid VX ground reference"))?;
            fixed[row.0] = true;
            fixed[k.row.0] = true;
            drives.push(Drive {
                row: row.0,
                branch: k.row.0,
                sign,
                source: k.source.unwrap(),
            });
        }
        let mut fanout = vec![vec![]; n];
        let mut input = vec![GROUND; n];
        for cell in cells {
            input[cell.output.0] = cell.input;
            if cell.input != GROUND {
                fanout[cell.input.0].push(cell.output.0);
            }
        }
        let mut engine = Self {
            drives,
            fixed,
            fanout,
            input,
            cooldown: vec![0; n],
            factor: RefCell::new(None),
            c,
            cfg,
            cells,
            vdd,
            rail,
            stamps: vec![LocalStamp::default(); c.core.mos1_group.len()],
            rows: vec![],
            index: vec![usize::MAX; n],
            awake: vec![],
            held: vec![false; n],
            base: Laws::new(n),
            state: Point {
                t: 0.,
                x: sim.x.clone(),
                laws: Laws::new(n),
            },
            step: cfg.initial_step.clamp(cfg.min_step, cfg.max_step),
        };
        engine.calibrate()?;
        Ok(engine)
    }

    fn calibrate(&mut self) -> Result<()> {
        let mos = &self.c.core.mos1_group;
        let x = &self.state.x;
        let time = self.state.t;
        linear::parallel(
            &mut self.stamps,
            self.cfg.osdi_workers,
            STAMP_GRAIN,
            |i, s| {
                let m = &mos[i].1;
                let bias = m.terminals.map(|r| voltage(x, r));
                s.clear(4);
                m.evaluate(
                    &EvalPoint {
                        x: &bias,
                        time,
                        tran: true,
                        init_lim: false,
                        enable_lim: false,
                    },
                    s,
                );
                Ok(())
            },
        )?;
        let mut laws = Laws::new(x.len());
        self.linear(time, x, &mut laws);
        for ((_, m), s) in mos.iter().zip(&self.stamps) {
            laws.add(m.terminals, s);
        }
        if !linear::all_finite(&laws.f)
            || !linear::all_finite(&laws.q)
            || !linear::all_finite(&laws.g)
            || !linear::all_finite(&laws.cap)
        {
            return Err(error("nonfinite VX calibration"));
        }
        self.state.laws = laws;
        Ok(())
    }

    fn linear(&self, t: f64, x: &[f64], laws: &mut Laws) {
        let core = &self.c.core;
        for i in 0..x.len() {
            for &(j, v) in core.g.row(i) {
                laws.f[i] += v * x[j];
                if i == j {
                    laws.g[i] += v;
                }
            }
            for &(j, v) in core.q.lin.row(i) {
                laws.q[i] += v * x[j];
                if i == j {
                    laws.cap[i] += v;
                }
            }
        }
        for (p, n, source) in &core.sources {
            let v = source.value(t);
            if *p != GROUND {
                laws.f[p.0] -= v;
            }
            if *n != GROUND {
                laws.f[n.0] += v;
            }
        }
    }

    // At a stable input use the actual small-signal pull conductance and
    // total differential load (including fanout) to predict exponential
    // settling. Only hold when even the asymptote is below the voltage
    // budget. The transition itself always gets the full channel law.
    fn quiet(&self, cell: &Cell, h: f64) -> bool {
        let i = cell.output.0;
        let x = &self.state.x;
        let vin = voltage(x, cell.input);
        let y = x[i];
        let supply = self.rail;
        let target = if vin.abs() <= 1e-3 * supply {
            supply
        } else if (vin - supply).abs() <= 1e-3 * supply {
            0.
        } else {
            return false;
        };
        let l = &self.state.laws;
        let g = l.g[i];
        let cap = l.cap[i];
        if !(g > 0. && cap >= 0.) || (y - target).abs() > 1e-4 * supply {
            return false;
        }
        let equilibrium = (y - l.f[i] / g).clamp(0., supply);
        let decay = if cap == 0. { 0. } else { (-h * g / cap).exp() };
        let predicted = equilibrium + (y - equilibrium) * decay;
        let limit = self.limit(y);
        (predicted - y).abs() <= limit && (l.f[i] / g).abs() <= limit
    }

    fn limit(&self, y: f64) -> f64 {
        let [rel, _, abs] = self.c.newton_tolerances();
        0.1 * (abs.min(self.cfg.atol) + rel.min(self.cfg.rtol) * y.abs()).min(1e-4)
    }

    fn schedule(&mut self, h: f64, force: bool, ports: Option<&Ports>) {
        let prior = self.held.clone();
        self.held.fill(false);
        let mut idle = vec![false; self.stamps.len()];
        if !force {
            // Propagate an event through the entire downstream logic cone
            // before starting Newton. An unknown input gets a live MOS
            // stamp and a voltage + charge check at every implicit stage.
            let mut queue = vec![];
            for d in &self.drives {
                let v = d.sign * self.c.core.sources[d.source].2.value(self.state.t + h);
                if v != self.state.x[d.row] {
                    queue.push(d.row);
                }
            }
            for cell in self.cells {
                let i = cell.output.0;
                self.held[i] = self.cooldown[i] == 0 && self.quiet(cell, h);
                if !self.held[i] {
                    queue.push(i);
                }
            }
            while let Some(i) = queue.pop() {
                for &j in &self.fanout[i] {
                    if std::mem::take(&mut self.held[j]) {
                        queue.push(j);
                    }
                }
            }
            // Never omit a stamp touching a changing terminal. A single
            // awake neighbour restores its entire four-terminal charge law.
            for cell in self.cells {
                if self.held[cell.output.0]
                    && (cell.input == GROUND || self.fixed[cell.input.0] || self.held[cell.input.0])
                {
                    for i in cell.pair {
                        idle[i] = true;
                    }
                }
            }
        }
        if prior != self.held || ports.is_some() || force {
            self.factor.get_mut().take();
        }
        self.rows.clear();
        self.index.fill(usize::MAX);
        for (i, &held) in self.held.iter().enumerate() {
            if !held && !self.fixed[i] && ports.is_none_or(|p| p.output.0 != i) {
                self.index[i] = self.rows.len();
                self.rows.push(i);
            }
        }
        self.awake.clear();
        self.base = Laws::new(self.index.len());
        for (i, skip) in idle.into_iter().enumerate() {
            if skip {
                self.base
                    .add(self.c.core.mos1_group[i].1.terminals, &self.stamps[i]);
            } else {
                self.awake.push(i);
            }
        }
    }

    // Build the exact principal Newton system for the remaining rows.
    // Residuals are still accumulated on the held side of every crossing.
    fn stage(&self, t: f64, seed: &[f64], k: f64, history: &[f64]) -> Result<Point> {
        let mut x = seed.to_vec();
        let core = &self.c.core;
        for d in &self.drives {
            x[d.row] = d.sign * core.sources[d.source].2.value(t);
            x[d.branch] = 0.;
        }
        let mut local = LocalStamp::default();
        let mut lin = Matrix::new(self.rows.len());
        for (j, &i) in self.rows.iter().enumerate() {
            for (matrix, scale) in [(&core.g, 1.), (&core.q.lin, k)] {
                for &(col, v) in matrix.row(i) {
                    let p = self.index[col];
                    if p != usize::MAX {
                        lin.add(j, p, v * scale);
                    }
                }
            }
        }
        lin.freeze();
        for _ in 0..24 {
            let mut l = self.base.clone();
            self.linear(t, &x, &mut l);
            let mut a = lin.clone();
            for &id in &self.awake {
                let m = &core.mos1_group[id].1;
                let bias = m.terminals.map(|r| voltage(&x, r));
                local.clear(4);
                m.evaluate(
                    &EvalPoint {
                        x: &bias,
                        time: t,
                        tran: true,
                        init_lim: false,
                        enable_lim: false,
                    },
                    &mut local,
                );
                l.add(m.terminals, &local);
                let idx = m
                    .terminals
                    .map(|r| self.index.get(r.0).copied().unwrap_or(usize::MAX));
                for (i, r) in idx.into_iter().enumerate() {
                    if r == usize::MAX {
                        continue;
                    }
                    for (j, col) in idx.into_iter().enumerate() {
                        if col != usize::MAX {
                            let s = 4 * i + j;
                            a.add(r, col, local.jf[s] + k * local.jq[s]);
                        }
                    }
                }
            }
            let rhs: Vec<_> = self
                .rows
                .iter()
                .map(|&i| (history[i] - k * l.q[i]) - l.f[i])
                .collect();
            let dx = if rhs.is_empty() {
                vec![]
            } else {
                let mut cache = self.factor.borrow_mut();
                if let Some(f) = cache.as_mut() {
                    if !f.update_block(&a)? {
                        cache.take();
                    }
                }
                if cache.is_none() {
                    *cache = Some(linear::Factorization::new(&a, &self.cfg.backend)?);
                }
                cache.as_mut().unwrap().solve(&a, &rhs)?.0
            };
            let mut largest = 0.0_f64;
            let mut converged = true;
            for (&i, &d) in self.rows.iter().zip(&dx) {
                if !d.is_finite() {
                    return Err(error("nonfinite VX update"));
                }
                let current = core.current_rows[i];
                let absolute = if current {
                    core.tolerances[1]
                } else {
                    core.tolerances[2].min(self.cfg.atol)
                };
                converged &= d.abs()
                    <= 0.01 * (absolute + core.tolerances[0].min(self.cfg.rtol) * x[i].abs());
                if !current {
                    largest = largest.max(d.abs());
                }
            }
            if converged && linear::all_finite(&l.f) && linear::all_finite(&l.q) {
                // A quiet output is a voltage clamp to its conducting rail.
                // Return the entire stage residual (including fanout Q) as
                // one two-terminal current stamp before solving rail KCL.
                // The low-side return is implicit ground. This also carries
                // the correct derivative history through the second TR stage.
                for cell in self.cells {
                    let i = cell.output.0;
                    if self.held[i] {
                        let current = history[i] - k * l.q[i];
                        let through = current - l.f[i];
                        l.f[i] = current;
                        if x[i] > 0.5 * self.rail {
                            l.f[self.vdd.0] -= through;
                        }
                    }
                }
                for d in &self.drives {
                    let i = d.row;
                    x[d.branch] = d.sign * ((history[i] - k * l.q[i]) - l.f[i]);
                    l.f[i] += d.sign * x[d.branch];
                }
                if !linear::all_finite(&x) {
                    return Err(error("VX source current overflow"));
                }
                return Ok(Point {
                    t,
                    x: x.into(),
                    laws: l,
                });
            }
            let damping = (0.25 / largest).min(1.);
            for (&i, &d) in self.rows.iter().zip(&dx) {
                x[i] += damping * d;
            }
        }
        Err(error(format!(
            "VX Newton convergence failure at {t:e}, k={k:e}"
        )))
    }

    fn micro(&self, first: &Point, end: f64, veto: &mut [bool]) -> Result<(Point, DenseStep, f64)> {
        let start = first.t;
        let h = end - start;
        let method = match self.cfg.method {
            Method::SpiceTrap if start == 0. || self.c.is_corner(start) => Method::BackwardEuler,
            m => m,
        };
        let tr = method == Method::TrBdf2;
        let be = method == Method::BackwardEuler;
        let middle = if tr { crate::GAMMA } else { 0.5 };
        let k = if tr {
            2. / (middle * h)
        } else if be {
            1. / h
        } else {
            2. / h
        };
        let old = &first.laws;
        let mut history: Vec<_> = old
            .q
            .iter()
            .enumerate()
            .map(|(i, &q)| {
                k * q
                    - if !be && self.c.trap_storage(i) {
                        old.f[i]
                    } else {
                        0.
                    }
            })
            .collect();
        let mid = if tr {
            let m = self.stage(start + middle * h, &first.x, k, &history)?;
            self.certify(&m, veto)?;
            let w = 1. / (middle * (2. - middle));
            for (i, d) in history.iter_mut().enumerate() {
                *d = k * (old.q[i] + w * (m.laws.q[i] - old.q[i]));
            }
            Some(m)
        } else {
            None
        };
        let last = self.stage(end, mid.as_ref().map_or(&first.x, |m| &m.x), k, &history)?;
        self.certify(&last, veto)?;
        let mut lte = 0.0_f64;
        if self.cfg.adaptive {
            // Difference between the integrated current and the endpoint
            // trapezoid for TR-BDF2. Use the change of current for BE.
            for &i in &self.rows {
                if !self.c.trap_storage(i) {
                    continue;
                }
                let new = &last.laws;
                let defect = if tr {
                    (new.q[i] - old.q[i]) + 0.5 * h * (old.f[i] + new.f[i])
                } else {
                    0.5 * h * (new.f[i] - old.f[i])
                };
                let scale = old.q[i]
                    .abs()
                    .max(new.q[i].abs())
                    .max(new.cap[i] * self.rail);
                let tol = self.cfg.trtol.unwrap_or(1.)
                    * (self.cfg.rtol * scale
                        + self.cfg.atol * new.cap[i].abs()
                        + self.cfg.chgtol.unwrap_or(1e-18));
                if !defect.is_finite() || !tol.is_finite() || tol <= 0. {
                    return Err(error("invalid VX charge error estimate"));
                }
                lte = lte.max(defect.abs() / tol);
            }
        }
        let stage = mid.map_or_else(
            || {
                first
                    .x
                    .iter()
                    .zip(last.x.iter())
                    .map(|(a, b)| 0.5 * (a + b))
                    .collect()
            },
            |m| m.x.to_vec(),
        );
        let step = DenseStep {
            start,
            end,
            middle,
            first: first.x.clone(),
            stage,
            last: last.x.clone(),
            method,
        };
        Ok((last, step, lte))
    }

    fn trial(&self, limit: f64, count: usize, veto: &mut [bool]) -> Result<Trial> {
        let mut start = self.state.clone();
        let mut steps = Vec::with_capacity(count);
        let dt = self.step;
        let mut grow = self.cfg.adaptive;
        for _ in 0..count {
            let t = start.t;
            if t == limit {
                break;
            }
            let mut end = (t + dt).min(limit);
            if limit - end < 128. * f64::EPSILON * limit {
                end = limit;
            }
            if end <= t {
                return Err(error("VX time resolution exhausted"));
            }
            let (last, step, lte) = self.micro(&start, end, veto)?;
            if self.cfg.adaptive {
                if !lte.is_finite() || lte > 1. {
                    return Err(error("VX charge truncation error"));
                }
                grow &= lte < 0.125;
            }
            steps.push(step);
            start = last;
            if veto.iter().any(|&v| v) {
                break;
            }
        }
        Ok(Trial {
            last: start,
            steps,
            next_step: if grow {
                (2. * dt).min(self.cfg.max_step)
            } else {
                dt
            },
        })
    }

    fn run(
        &mut self,
        end: f64,
        stats: &mut VxStats,
        ports: &mut Option<Ports>,
        observe: &mut impl FnMut(&DenseStep),
    ) -> Result<()> {
        stats.calibration_workers =
            linear::workers_for(self.cfg.osdi_workers, self.stamps.len(), STAMP_GRAIN);
        while self.state.t < end {
            let start = self.state.t;
            let limit = self
                .c
                .next_step_break(start, end)
                .map_or(end, |v| v.min(end));
            let count = if self.step * 4. <= limit - start {
                4
            } else {
                2
            };
            let h = (self.step * count as f64).min(limit - start);
            let mut veto = vec![false; self.held.len()];
            for n in &mut self.cooldown {
                *n = n.saturating_sub(1);
            }
            self.schedule(h, false, ports.as_ref());
            let mut tried_full = false;
            loop {
                let mut trial = match self.trial(limit, count, &mut veto) {
                    Ok(trial) => trial,
                    Err(e) if tried_full => {
                        if self.step <= self.cfg.min_step || !self.cfg.adaptive {
                            return Err(e);
                        }
                        self.step = (0.5 * self.step).max(self.cfg.min_step);
                        continue;
                    }
                    Err(_) => {
                        self.schedule(h, true, None);
                        stats.wakes += 1;
                        tried_full = true;
                        continue;
                    }
                };
                if !tried_full && veto.iter().any(|&v| v) {
                    // Miller coupling can run upstream. Grow the active
                    // region in chunks on each retry and retain it across
                    // windows to avoid repeated failed speculation.
                    for (i, flag) in veto.iter_mut().enumerate() {
                        if std::mem::take(flag) {
                            let mut node = Node(i);
                            for _ in 0..4 {
                                if node == GROUND {
                                    break;
                                }
                                self.cooldown[node.0] = 8;
                                node = self.input[node.0];
                            }
                        }
                    }
                    self.schedule(h, false, ports.as_ref());
                    stats.wakes += 1;
                    continue;
                }
                if !tried_full {
                    if let Some(p) = ports.as_mut() {
                        if p.solve(self, &mut trial, stats).is_err() {
                            self.schedule(h, true, None);
                            stats.wakes += 1;
                            tried_full = true;
                            continue;
                        }
                    }
                }
                let Trial {
                    last: next,
                    steps,
                    next_step,
                } = trial;
                let skipped = self.stamps.len() - self.awake.len();
                // Each omitted channel is recalibrated once per window.
                stats.skipped_device_steps += skipped * (steps.len() - 1);
                stats.macro_steps += usize::from(skipped != 0 && steps.len() > 1);
                stats.steps += steps.len();
                for (i, &held) in self.held.iter().enumerate() {
                    if held {
                        stats.clamp_charge += (next.laws.q[i] - self.state.laws.q[i]).abs();
                    }
                }
                self.state = next;
                self.step = next_step;
                self.calibrate()?;
                for step in &steps {
                    observe(step);
                }
                break;
            }
        }
        Ok(())
    }

    // Check *each* implicit stage before releasing any history. A pulse
    // inside one macro-step cannot cancel its own boundary veto. Bound
    // both instantaneous Miller injection (Q/C) and resistive displacement
    // (I/G) using the most recent full calibration. An input event or a
    // failed bound replays the affected cone on the fast mesh.
    fn certify(&self, point: &Point, veto: &mut [bool]) -> Result<()> {
        if (point.x[self.vdd.0] - self.rail).abs() > self.limit(self.rail) {
            return Err(error("VX supply left its fixed rail"));
        }
        let start = &self.state;
        for cell in self.cells {
            let i = cell.output.0;
            if self.held[i] {
                let dq = (point.laws.q[i] - start.laws.q[i]).abs();
                let current = (point.laws.f[i] - start.laws.f[i]).abs();
                let limit = self.limit(start.x[i]);
                veto[i] |= voltage(&point.x, cell.input) != voltage(&start.x, cell.input)
                    || !current.is_finite()
                    || dq > limit * start.laws.cap[i].min(point.laws.cap[i])
                    || current > limit * start.laws.g[i];
            }
        }
        Ok(())
    }
}

// A passive receiver with no return path gives a triangular Schur system.
// The driving CCC remains on the fast mesh. The integrated fast current is
// the only forcing on the slow plate. Unknown or bidirectional loads stay
// in Newton, including every crossing capacitor.
struct Ports {
    control: MultiRate,
    input: Node,
    output: Node,
    gain: f64,
    g: f64,
    cap: f64,
}

impl Ports {
    fn find(c: &Circuit, t: &Topology, protected: &[Node], cfg: &Config) -> Result<Option<Self>> {
        let core = &c.core;
        for &(a, b, input, neg, gain) in &core.linear_branches {
            if neg != GROUND || input == GROUND || t.owner[input.0].is_none() || !t.can_cut[input.0]
            {
                continue;
            }
            let (output, gain) = match (a, b) {
                (GROUND, n) => (n, gain),
                (n, GROUND) => (n, -gain),
                _ => continue,
            };
            let j = output.0;
            if output == GROUND
                || !t.can_cut[j]
                || t.owner[j].is_some()
                || protected.contains(&output)
                || protected.contains(&input)
                || reference(c, output)
                || reference(c, input)
                || core
                    .sources
                    .iter()
                    .any(|(p, n, _)| *p == output || *n == output)
                || core
                    .mos1_group
                    .iter()
                    .any(|(_, m)| m.terminals.contains(&output))
                || core.g.row(j).len() != 2
                || core.g.get(j, input.0) != -gain
                || core.q.lin.row(j).len() != 1
                || (0..core.init.len())
                    .any(|i| i != j && (core.g.get(i, j) != 0. || core.q.lin.get(i, j) != 0.))
            {
                continue;
            }
            let g = core.g.get(j, j);
            let cap = core.q.lin.get(j, j);
            if g > 0. && cap > 0. {
                let mut control = c.ccc_multirate("vx", &[input], &[output], 1, protected)?;
                control.configure(1, cfg.osdi_workers.max(1), cfg.rtol, cfg.atol)?;
                return Ok(Some(Self {
                    control,
                    input,
                    output,
                    gain,
                    g,
                    cap,
                }));
            }
        }
        Ok(None)
    }

    fn solve(
        &mut self,
        engine: &mut Engine<'_>,
        trial: &mut Trial,
        stats: &mut VxStats,
    ) -> Result<()> {
        let start = engine.state.clone();
        let steps = &mut trial.steps;
        let h = trial.last.t - start.t;
        let mut fallback = None;
        let mut replay = |retry: f64| {
            // The RC port has no reverse coupling. Even so, a veto
            // discards *all* trial samples, restores every omitted row,
            // and advances the full Newton system to the controller's stop.
            engine.schedule(h, true, None);
            let stop = (start.t + retry).min(trial.last.t);
            if stop <= start.t {
                return Err(error("VX retry underflow"));
            }
            let mut veto = vec![false; engine.held.len()];
            let exact = engine.trial(stop, steps.len(), &mut veto)?;
            if exact.last.t != stop {
                return Err(error("incomplete VX retry"));
            }
            let value = exact.last.x[self.output.0];
            fallback = Some(exact);
            Ok(value)
        };
        if steps.len() < 2 {
            replay(h)?;
            *trial = fallback.unwrap();
            return Ok(());
        }
        let y = start.x[self.output.0];
        let (g, c, gain) = (self.g, self.cap, self.gain);
        let mut a = Matrix::new(2);
        // After the fast solve the port potential is prescribed (unit row).
        a.add(0, 0, 1.);
        a.add(1, 0, -h * gain);
        a.add(1, 1, c + h * g);
        let mut end = y;
        let report = self.control.step(
            &mut end,
            h,
            &a,
            |_, fast| {
                fast.delta_q[0] = 0.;
                fast.slow_mean[0] = gain * start.x[self.input.0];
                for step in steps.iter() {
                    let current = step
                        .weights()
                        .iter()
                        .map(|&(u, w)| w * gain * step.node_at(self.input, u))
                        .sum();
                    fast.push(step.end - step.start, 1., &[current], &[y])?;
                }
                Ok(())
            },
            |v, rhs, slow| {
                slow.c.add(0, 0, c);
                slow.g.add(0, 0, g);
                // Solve in increments. Extract KCL separately before a
                // tiny capacitor swing can disappear in the DC offset.
                let dv = (rhs[0] - h * g * y) / (c + h * g);
                *v = y + dv;
                slow.received[0] = c * dv + h * g * *v;
                let mut fine = y;
                for (step, point) in steps.iter().zip(&mut slow.boundary) {
                    let dt = step.end - step.start;
                    fine += (dt * (gain * step.last[self.input.0] - g * fine)) / (c + dt * g);
                    point[0] = y + (*v - y) * ((step.end - start.t) / h);
                }
                slow.lte = (fine - *v).abs() / (1e-12 + 1e-6 * v.abs());
                Ok(())
            },
            |v, retry| {
                *v = replay(retry)?;
                Ok(())
            },
        )?;
        // Require an exactly balanced ledger even if the controller's
        // relative tolerance would permit a last-bit residual.
        if report.compound && report.imbalance != 0. {
            replay(h)?;
        }
        if let Some(full) = fallback {
            stats.wakes += usize::from(report.rejected.is_some() || report.compound);
            *trial = full;
            return Ok(());
        }
        let mut previous = start.x;
        for step in steps.iter_mut() {
            step.first = previous;
            let dense = |t| y + (end - y) * ((t - start.t) / h);
            step.stage[self.output.0] = dense(step.time_at(step.middle));
            Arc::make_mut(&mut step.last)[self.output.0] = dense(step.end);
            previous = step.last.clone();
        }
        trial.last.x = previous;
        stats.transferred += report.transferred;
        stats.imbalance += report.imbalance;
        stats.reflux_steps += 1;
        Ok(())
    }
}
