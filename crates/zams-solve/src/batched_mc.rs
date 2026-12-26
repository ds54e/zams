//! Reference-grid Monte Carlo for fixed-topology RC/MOS1 circuits.
//!
//! Record both implicit stages of an ordinary TR-BDF2 run once. Each draw
//! starts at its own operating point. Only the time mesh, predictor increments
//! and chord factors come from the nominal corner. The scalar simulator stays
//! at time zero until needed, so a failed lane never inherits approximate history.
//! The packed model supports linear G/C stamps, MOS1 terminal currents and
//! charges, and continuous DC, PWL and pulse sources with fixed knot times.

use super::{Circuit, Core, Source};
use crate::{
    adjoint::StageCsc, error, linear::Matrix, sparse_lu::HelixLu, BranchPool, Config, LocalStamp,
    Method, Mos1, Node, Result, Simulator, GAMMA, GROUND,
};
use std::array::from_fn;
use std::sync::Arc;

pub const LANE: usize = 8;
type Row = [f64; LANE];
type Mask = [bool; LANE];

/// Philox-4x32-10. The low counter half selects the block within a sample.
/// Neither the sample nor the block index is truncated to a machine word.
pub fn philox(seed: u64, sample_id: u64, block: u64) -> [u32; 4] {
    let mut key = [seed as u32, (seed >> 32) as u32];
    let mut c = [
        block as u32,
        (block >> 32) as u32,
        sample_id as u32,
        (sample_id >> 32) as u32,
    ];
    for _ in 0..10 {
        let a = 0xd251_1f53 * u64::from(c[0]);
        let b = 0xcd9e_8d57 * u64::from(c[2]);
        c = [
            (b >> 32) as u32 ^ c[1] ^ key[0],
            b as u32,
            (a >> 32) as u32 ^ c[3] ^ key[1],
            a as u32,
        ];
        key[0] = key[0].wrapping_add(0x9e37_79b9);
        key[1] = key[1].wrapping_add(0xbb67_ae85);
    }
    c
}

/// Independent zero-mean Gaussian perturbations in parameter order.
/// Open-interval uniforms keep the Box-Muller radius finite.
pub fn perturbations(seed: u64, sample_id: u64, sigma: &[f64]) -> Result<Vec<f64>> {
    let mut theta = sigma.to_vec();
    for (block, chunk) in theta.chunks_mut(4).enumerate() {
        let u = philox(seed, sample_id, block as u64).map(|v| (f64::from(v) + 0.5) / 4294967296.);
        for (pair, p) in chunk.chunks_mut(2).zip(u.as_chunks::<2>().0) {
            let r = (-2. * p[0].ln()).sqrt();
            let (s, c) = (std::f64::consts::TAU * p[1]).sin_cos();
            for (v, z) in pair.iter_mut().zip([c, s]) {
                let draw = *v * (r * z);
                if *v < 0. || !draw.is_finite() {
                    return Err(error("invalid Monte Carlo perturbation"));
                }
                *v = draw;
            }
        }
    }
    Ok(theta)
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub seed: u64,
    pub workers: usize,
    /// Maximum number of chord solves per implicit stage.
    pub max_chord_iters: usize,
    /// Absolute correction threshold in volts (branch currents in amperes).
    pub chord_tol: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            seed: 0,
            workers: 1,
            max_chord_iters: 8,
            chord_tol: 1e-8,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bailout {
    IterationLimit,
    NonFinite,
    LocalError,
    Projection,
}

#[derive(Debug)]
pub struct Sample {
    pub sample_id: u64,
    /// All MNA rows at each reference time, including the initial point.
    pub waveform: Vec<Vec<f64>>,
    pub bailout: Option<Bailout>,
    pub chord_solves: usize,
}

struct Stage {
    time: f64,
    k: f64,
    ratio: f64,
    increment: Vec<f64>,
    lu: HelixLu,
}

/// Immutable, reusable across seeds, permutations and thread counts.
pub struct ReferenceGrid {
    nominal: Arc<Core>,
    config: Config,
    times: Vec<f64>,
    stages: Vec<[Stage; 2]>,
}

// The packed residual contains exactly Gx, Cx, independent sources and MOS1
// terminal flows and charges. Reject any other stamp or state transition.
fn initialize(c: Circuit, config: &Config) -> Result<Simulator> {
    let a = &c.core;
    if a.g.dim() == 0
        || a.traits.osdi
        || a.traits.smooth_src
        || a.devices.len() != a.mos1_group.len()
        || !a.diodes.is_empty()
        || !a.norton_ports.is_empty()
        || !c.drivers.is_empty()
        || !c.switches.is_empty()
        || !a.shorts.is_empty()
        || !a.inductors.is_empty()
        || !a.ports.is_empty()
        || !c.event_bindings.is_empty()
        || !c.transitions.is_empty()
        || c.projects_floating_kcl()
        || a.has_negative_capacitance
        || !a.source_jumps.is_empty()
        || !a.pulse_resets.is_empty()
        || a.sources
            .iter()
            .any(|(_, _, v)| !matches!(v, Source::Dc(_) | Source::Pwl(_) | Source::Pulse(_)))
    {
        return Err(error(
            "batched MC requires continuous RC/MOS1 circuits with DC, PWL or pulse sources",
        ));
    }
    let sim = Simulator::new(c, config.clone(), vec![], true)?;
    if sim.circuit.evolution.is_some() {
        return Err(error("batched MC requires unreduced circuit rows"));
    }
    Ok(sim)
}

fn same_grid(a: &Core, b: &Core) -> bool {
    a.names == b.names
        && a.branches == b.branches
        && a.current_rows == b.current_rows
        && a.ic_nodes == b.ic_nodes
        && a.g.same_pattern(&b.g)
        && a.q.lin.same_pattern(&b.q.lin)
        && a.mos1_group
            .iter()
            .map(|(_, m)| (m.terminals, m.kind))
            .eq(b.mos1_group.iter().map(|(_, m)| (m.terminals, m.kind)))
        && a.sources.len() == b.sources.len()
        && a.sources
            .iter()
            .zip(&b.sources)
            .all(|((p, n, x), (q, m, y))| {
                p == q
                    && n == m
                    && match (x, y) {
                        (Source::Dc(_), Source::Dc(_)) => true,
                        (Source::Pwl(x), Source::Pwl(y)) => {
                            x.iter().map(|p| p.0).eq(y.iter().map(|p| p.0))
                        }
                        (Source::Pulse(x), Source::Pulse(y)) => {
                            (x.delay, x.rise, x.width, x.fall, x.period)
                                == (y.delay, y.rise, y.width, y.fall, y.period)
                        }
                        _ => false,
                    }
            })
}

impl ReferenceGrid {
    /// Capture the median corner using the scalar solver's accepted steps.
    /// The scalar and packed paths share the transient configuration. The
    /// packed path always checks embedded LTE, even on a prescribed mesh.
    pub fn capture(nominal: Circuit, config: Config, stop: f64) -> Result<Self> {
        if config.method != Method::TrBdf2
            || config.uic
            || config.white_noise_seed.is_some()
            || config.tral.is_some()
            || config.flight_record_path.is_some()
            || [
                stop,
                config.initial_step,
                config.min_step,
                config.max_step,
                config.atol,
                config.rtol,
            ]
            .iter()
            .any(|&v| !v.is_finite() || v <= 0.)
        {
            return Err(error("invalid deterministic TR-BDF2 reference settings"));
        }
        let mut sim = initialize(nominal, &config)?;
        let mut times = vec![0.];
        let mut stages = Vec::new();
        let mut matrix = StageCsc::new();
        let mut symbolic = None;
        let mut previous_dt = f64::INFINITY;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            if step.method != Method::TrBdf2 || step.end <= step.start {
                return Err(error("incompatible reference step"));
            }
            let h = step.end - step.start;
            let k = 2. / (GAMMA * h);
            let mut factor = |time, dt: f64, x: &[f64], base: &[f64]| -> Result<Stage> {
                let (g, c) = sim.circuit.transient_jacobians(time, x)?;
                let (pattern, values) = matrix.pencil(&g, &c, k)?;
                let mut lu = HelixLu::analyze_with(pattern, Some(values), 1, Some(&mut symbolic))?;
                lu.factor(values)?;
                let increment = x.iter().zip(base).map(|(a, b)| a - b).collect();
                // Bound extrapolation after a short step at a breakpoint.
                let ratio = (dt / previous_dt).min(2.);
                previous_dt = dt;
                Ok(Stage {
                    time,
                    k,
                    ratio,
                    increment,
                    lu,
                })
            };
            stages.push([
                factor(step.time_at(GAMMA), GAMMA * h, &step.stage, &step.first)?,
                factor(step.end, (1. - GAMMA) * h, &step.last, &step.stage)?,
            ]);
            times.push(step.end);
            sim.recycle_step(step);
        }
        sim.finish_transient()?;
        Ok(Self {
            nominal: sim.circuit.core,
            config,
            times,
            stages,
        })
    }

    pub fn times(&self) -> &[f64] {
        &self.times
    }

    /// Build a fresh circuit as a pure function of each perturbation vector.
    /// Keep terminal order and source knot times fixed. Results follow `ids`,
    /// including repeated IDs. A scalar failure fails the entire call.
    pub fn run(
        &self,
        ids: &[u64],
        sigma: &[f64],
        options: Options,
        build: impl Fn(&[f64]) -> Result<Circuit> + Sync,
    ) -> Result<Vec<Sample>> {
        if options.max_chord_iters == 0
            || !options.chord_tol.is_finite()
            || options.chord_tol <= 0.
            || sigma.iter().any(|&v| !v.is_finite() || v < 0.)
        {
            return Err(error("invalid batched MC controls or deviations"));
        }
        let batches = BranchPool::map_sweep(
            ids.len().div_ceil(LANE),
            options.workers,
            || Ok(()),
            |_, b| {
                let ids = &ids[b * LANE..ids.len().min((b + 1) * LANE)];
                let mut sims = Vec::with_capacity(ids.len());
                for &id in ids {
                    let c = build(&perturbations(options.seed, id, sigma)?)?;
                    if !same_grid(&self.nominal, &c.core) {
                        return Err(error("sample does not match the nominal circuit layout"));
                    }
                    sims.push(initialize(c, &self.config)?);
                }
                self.batch(ids, options, &mut sims)
            },
        )?;
        Ok(batches.into_iter().flatten().collect())
    }

    fn batch(&self, ids: &[u64], options: Options, sims: &mut [Simulator]) -> Result<Vec<Sample>> {
        let n = self.nominal.g.dim();
        let mut state = State::new(n);
        let mut mid = State::new(n);
        let mut end = State::new(n);
        let mut samples = Vec::with_capacity(ids.len());
        for (l, (&id, sim)) in ids.iter().zip(sims.iter()).enumerate() {
            for i in 0..n {
                state.x[i][l] = sim.x[i];
                state.q[i][l] = sim.accepted_charge()[i];
                state.f[i][l] = -sim.accepted_qdot()[i];
            }
            let mut waveform = Vec::with_capacity(self.times.len());
            waveform.push(sim.x.to_vec());
            samples.push(Sample {
                sample_id: id,
                waveform,
                bailout: None,
                chord_solves: 0,
            });
        }
        let mut batch = Batch::new(&self.nominal, sims, options);
        for (step, [tr, bdf]) in self.stages.iter().enumerate() {
            batch.project(self.times[step], sims, &mut state);
            batch.stage(tr, &state, None, &mut mid);
            batch.stage(bdf, &state, Some(&mid), &mut end);
            let h = bdf.time - self.times[step];
            batch.check_lte(bdf, h, [&state, &mid, &end], &self.config);
            for (l, sample) in samples.iter_mut().enumerate() {
                if batch.live[l] {
                    sample
                        .waveform
                        .push(end.x.iter().map(|row| row[l]).collect());
                }
            }
            if !batch.live.contains(&true) {
                break;
            }
            std::mem::swap(&mut state, &mut end);
        }
        // Finish the survivors before doing any scalar work. Replace the
        // entire tentative prefix, not just the suffix after the failed step.
        for (l, sample) in samples.iter_mut().enumerate() {
            sample.bailout = batch.reason[l];
            sample.chord_solves = batch.solves[l];
        }
        for (sample, sim) in samples.iter_mut().zip(sims) {
            if sample.bailout.is_some() {
                sample.waveform.truncate(1);
                scalar(sim, &self.times, &mut sample.waveform)?;
            }
        }
        Ok(samples)
    }
}

fn scalar(sim: &mut Simulator, times: &[f64], out: &mut Vec<Vec<f64>>) -> Result<()> {
    let stop = times[times.len() - 1];
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        if step.end <= step.start {
            return Err(error("scalar MC step did not advance"));
        }
        while let Some(&time) = times.get(out.len()).filter(|&&t| t <= step.end) {
            let u = (time - step.start) / (step.end - step.start);
            let x: Vec<_> = (0..sim.x.len()).map(|i| step.node_at(Node(i), u)).collect();
            if !x.iter().all(|v| v.is_finite()) {
                return Err(error("non-finite scalar MC waveform"));
            }
            out.push(x);
        }
        sim.recycle_step(step);
    }
    sim.finish_transient()
}

struct State {
    x: Vec<Row>,
    f: Vec<Row>,
    q: Vec<Row>,
}

impl State {
    fn new(n: usize) -> Self {
        Self {
            x: vec![[0.; LANE]; n],
            f: vec![[0.; LANE]; n],
            q: vec![[0.; LANE]; n],
        }
    }
}

type Stamp = (usize, usize, Row);

// Keep the full-width arithmetic separate from active-column compaction.
// Inlining it into the chord loop inhibits LLVM's vectorization of the rows.
#[inline(never)]
fn product(entries: &[Stamp], x: &[Row], y: &mut [Row]) {
    y.fill([0.; LANE]);
    for (i, j, values) in entries {
        let (src, dst) = (&x[*j], &mut y[*i]);
        for l in 0..LANE {
            dst[l] += values[l] * src[l];
        }
    }
}

#[inline(never)]
fn residual(history: &[Row], f: &[Row], q: &[Row], k: f64, out: &mut [Row]) {
    for (i, row) in out.iter_mut().enumerate() {
        for (l, r) in row.iter_mut().enumerate() {
            *r = history[i][l] - (f[i][l] + k * q[i][l]);
        }
    }
}

struct Batch<'a> {
    options: Options,
    models: Vec<&'a Core>,
    mos: Vec<[&'a Mos1; LANE]>,
    g: Vec<Stamp>,
    c: Vec<Stamp>,
    stamps: [LocalStamp; LANE],
    drift: Vec<Row>,
    history: Vec<Row>,
    f: Vec<Row>,
    q: Vec<Row>,
    rhs: [Vec<f64>; LANE],
    work: Vec<Row>,
    live: Mask,
    reason: [Option<Bailout>; LANE],
    solves: [usize; LANE],
}

impl<'a> Batch<'a> {
    fn new(nominal: &'a Core, sims: &'a [Simulator], options: Options) -> Self {
        let models: Vec<_> = sims.iter().map(|s| s.circuit.core.as_ref()).collect();
        let n = nominal.g.dim();
        let pack = |matrix: fn(&Core) -> &Matrix| {
            let first = matrix(nominal);
            let mut entries = Vec::with_capacity(first.nnz());
            for i in 0..n {
                for (idx, &(j, _)) in first.row(i).iter().enumerate() {
                    let mut values = [0.; LANE];
                    for (dst, m) in values.iter_mut().zip(&models) {
                        *dst = matrix(m).row(i)[idx].1;
                    }
                    entries.push((i, j, values));
                }
            }
            entries
        };
        let mos = nominal
            .mos1_group
            .iter()
            .enumerate()
            .map(|(i, (_, m))| {
                let mut lanes = [m.as_ref(); LANE];
                for (dst, model) in lanes.iter_mut().zip(&models) {
                    *dst = &model.mos1_group[i].1;
                }
                lanes
            })
            .collect();
        Self {
            options,
            g: pack(|a| &a.g),
            c: pack(|a| &a.q.lin),
            models,
            mos,
            stamps: from_fn(|_| LocalStamp::with_capacity(4)),
            drift: vec![[0.; LANE]; n],
            history: vec![[0.; LANE]; n],
            f: vec![[0.; LANE]; n],
            q: vec![[0.; LANE]; n],
            rhs: from_fn(|_| vec![0.; n]),
            work: vec![[0.; LANE]; n],
            live: from_fn(|l| l < sims.len()),
            reason: [None; LANE],
            solves: [0; LANE],
        }
    }

    fn fail(&mut self, l: usize, reason: Bailout) {
        self.live[l] = false;
        self.reason[l] = Some(reason);
    }

    // At a slope change an ideal drive can instantaneously change a branch
    // current. As in the scalar integrator, conserve the left-limit charge and
    // seed TR with the right-limit flow. Keep the replay workspace pristine.
    fn project(&mut self, time: f64, sims: &[Simulator], state: &mut State) {
        for (l, sim) in sims.iter().enumerate() {
            if !self.live[l] {
                continue;
            }
            let c = &sim.circuit;
            let release = time == 0.
                && c.dc_clamps().iter().any(|n| !c.source_branch(n.0))
                && c.has_algebraic_constraints();
            if release || (sim.config.adaptive && c.capacitive_source_corner(time)) {
                let gather = |v: &[Row]| v.iter().map(|r| r[l]).collect::<Vec<_>>();
                let project = || -> Result<_> {
                    let worker = c.worker_clone()?;
                    let x = worker.jump_with_charge(
                        time,
                        &gather(&state.x),
                        &gather(&state.q),
                        &sim.config.backend,
                    )?;
                    let f = worker.flow(time, &x)?;
                    Ok((x, f))
                };
                let Ok((x, f)) = project() else {
                    self.fail(l, Bailout::Projection);
                    continue;
                };
                for i in 0..x.len() {
                    state.x[i][l] = x[i];
                    state.f[i][l] = f[i];
                    self.drift[i][l] = 0.;
                }
            }
        }
    }

    fn evaluate(&mut self, time: f64, x: &[Row], active: Mask, predictor: bool) {
        product(&self.g, x, &mut self.f);
        product(&self.c, x, &mut self.q);
        let mut lanes = [0; LANE];
        let mut count = 0;
        for (l, model) in self.models.iter().enumerate() {
            if active[l] {
                lanes[count] = l;
                count += 1;
                for (p, n, source) in &model.sources {
                    let v = source.value(time);
                    if *p != GROUND {
                        self.f[p.0][l] -= v;
                    }
                    if *n != GROUND {
                        self.f[n.0][l] += v;
                    }
                }
            }
        }
        // Evaluate the packed predictor with the solver's vectorized MOS1
        // polynomial. Corrections need only F and Q for the surviving lanes.
        for devices in &self.mos {
            let pins = |l: usize| {
                devices[l]
                    .terminals
                    .map(|p| if p == GROUND { 0. } else { x[p.0][l] })
            };
            if predictor {
                let mut out = self.stamps.iter_mut();
                let mut group: [_; LANE] = from_fn(|j| {
                    let l = lanes[j];
                    (devices[l], pins(l), out.next().unwrap())
                });
                Mos1::evaluate_batch(&mut group[..count], true);
            }
            for (&l, stamp) in lanes[..count].iter().zip(&mut self.stamps) {
                let m = devices[l];
                if !predictor {
                    m.flow(&pins(l), stamp);
                }
                for (pin, node) in m.terminals.iter().enumerate() {
                    if *node != GROUND {
                        self.f[node.0][l] += stamp.f[pin];
                        self.q[node.0][l] += stamp.q[pin];
                    }
                }
            }
        }
    }

    // Repack references, never the states. HELIX gathers into one [f64; N]
    // per pivot and performs both substitutions across the active columns.
    fn solve(&mut self, lu: &HelixLu, active: &mut Mask) {
        let mut columns = self.rhs.each_mut().map(Vec::as_mut_slice);
        let mut count = 0;
        for (l, run) in active.iter_mut().enumerate() {
            if *run && !columns[l].iter().all(|v| v.is_finite()) {
                self.live[l] = false;
                self.reason[l] = Some(Bailout::NonFinite);
                *run = false;
            }
            if *run {
                columns.swap(l, count);
                count += 1;
            }
        }
        let n = self.work.len();
        let work = self.work.as_flattened_mut();
        macro_rules! apply {
            ($width:literal) => {
                lu.solve_many::<$width>(
                    (&mut columns[..$width]).try_into().unwrap(),
                    &mut work.as_chunks_mut::<$width>().0[..n],
                )
            };
        }
        match count {
            0 => (),
            // Keep the multi-RHS arithmetic order even for singleton calls.
            1 => {
                columns[1].fill(0.);
                apply!(2)
            }
            2 => apply!(2),
            3 => apply!(3),
            4 => apply!(4),
            5 => apply!(5),
            6 => apply!(6),
            7 => apply!(7),
            _ => apply!(8),
        }
    }

    fn stage(&mut self, s: &Stage, old: &State, mid: Option<&State>, next: &mut State) {
        const W: f64 = 1. / (GAMMA * (2. - GAMMA));
        let base = mid.unwrap_or(old);
        // Extrapolate only this lane's deviation from nominal.
        for (i, history) in self.history.iter_mut().enumerate() {
            for (l, v) in history.iter_mut().enumerate() {
                next.x[i][l] = base.x[i][l] + s.increment[i] + s.ratio * self.drift[i][l];
                let q = old.q[i][l];
                *v = match mid {
                    None => s.k * q - old.f[i][l],
                    Some(m) => s.k * (q + W * (m.q[i][l] - q)),
                };
            }
        }
        let mut active = self.live;
        for iter in 0..self.options.max_chord_iters {
            if !active.contains(&true) {
                return;
            }
            self.evaluate(s.time, &next.x, active, iter == 0);
            residual(&self.history, &self.f, &self.q, s.k, &mut self.work);
            for (l, rhs) in self.rhs.iter_mut().enumerate() {
                if active[l] {
                    for (r, row) in rhs.iter_mut().zip(&self.work) {
                        *r = row[l];
                    }
                }
            }
            self.solve(&s.lu, &mut active);
            for (l, run) in active.iter_mut().enumerate() {
                if !*run {
                    continue;
                }
                self.solves[l] += 1;
                let dx = &self.rhs[l];
                if !dx.iter().all(|v| v.is_finite()) || !next.x.iter().all(|r| r[l].is_finite()) {
                    self.fail(l, Bailout::NonFinite);
                    *run = false;
                } else if dx.iter().all(|v| v.abs() <= self.options.chord_tol) {
                    // Accept the evaluated state, preserving consistent F,Q.
                    for i in 0..dx.len() {
                        self.drift[i][l] = (next.x[i][l] - base.x[i][l]) - s.increment[i];
                        next.f[i][l] = self.f[i][l];
                        next.q[i][l] = self.q[i][l];
                    }
                    *run = false;
                } else {
                    for (row, delta) in next.x.iter_mut().zip(dx) {
                        row[l] += delta;
                    }
                }
            }
        }
        for (l, run) in active.into_iter().enumerate() {
            if run {
                self.fail(l, Bailout::IterationLimit);
            }
        }
    }

    fn check_lte(&mut self, s: &Stage, h: f64, [a, m, b]: [&State; 3], config: &Config) {
        // Integrate F with the quadratic through all three samples. Map the
        // embedded charge defect back to state units with the endpoint LU.
        const WM: f64 = 1. / (6. * GAMMA * (1. - GAMMA));
        const WE: f64 = (2. - 3. * GAMMA) / (6. * (1. - GAMMA));
        const W0: f64 = 1. - WM - WE;
        let mut active = self.live;
        for (l, rhs) in self.rhs.iter_mut().enumerate() {
            if active[l] {
                for (i, v) in rhs.iter_mut().enumerate() {
                    let flow = W0 * a.f[i][l] + WM * m.f[i][l] + WE * b.f[i][l];
                    *v = s.k * (b.q[i][l] - a.q[i][l] + h * flow);
                }
            }
        }
        self.solve(&s.lu, &mut active);
        for (l, run) in active.into_iter().enumerate() {
            if run {
                for (i, &v) in self.rhs[l].iter().enumerate() {
                    let scale = a.x[i][l].abs().max(m.x[i][l].abs()).max(b.x[i][l].abs());
                    if !v.is_finite() {
                        self.fail(l, Bailout::NonFinite);
                        break;
                    }
                    if !self.models[l].current_rows[i]
                        && v.abs() > config.atol + config.rtol * scale
                    {
                        self.fail(l, Bailout::LocalError);
                        break;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn philox_known_answers_and_draw_prefix() -> Result<()> {
        assert_eq!(
            philox(0, 0, 0),
            [0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8]
        );
        assert_eq!(
            philox(u64::MAX, u64::MAX, u64::MAX),
            [0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd]
        );
        let x = perturbations(5, 7, &[1.; 9])?;
        assert_eq!(x[..5], perturbations(5, 7, &[1.; 5])?);
        assert_ne!(x, perturbations(5, 7 + (1 << 32), &[1.; 9])?);
        assert_ne!(x, perturbations(5 + (1 << 32), 7, &[1.; 9])?);
        Ok(())
    }

    #[test]
    fn nonfinite_residual_retires_only_its_column() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let node = b.node("out");
        b.resistor(node, GROUND, 1000.);
        b.capacitor(node, GROUND, 1e-12);
        let c = b.build()?;
        let config = Config::default();
        let grid = ReferenceGrid::capture(c.clone(), config.clone(), config.initial_step)?;
        let sims = (0..LANE)
            .map(|_| initialize(c.clone(), &config))
            .collect::<Result<Vec<_>>>()?;
        let mut batch = Batch::new(&grid.nominal, &sims, Options::default());
        let mut old = State::new(1);
        old.f[0][3] = f64::NAN;
        old.f[0][6] = 1e-6;
        let mut mid = State::new(1);
        let stage = &grid.stages[0][0];
        batch.stage(stage, &old, None, &mut mid);
        for l in 0..LANE {
            assert_eq!(batch.live[l], l != 3);
            assert_eq!(batch.reason[l], (l == 3).then_some(Bailout::NonFinite));
        }
        assert_eq!(batch.solves, [1, 1, 1, 0, 1, 1, 2, 1]);
        let expected = -1e-6 / (1e-3 + stage.k * 1e-12);
        assert!((mid.x[0][6] - expected).abs() <= expected.abs() * 1e-14);
        Ok(())
    }
}
