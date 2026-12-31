//! Speculative clock periods with ordered, fail-closed restart verification.
//!
//! In strict mode window zero runs live. A reset predictor G seeds later windows at
//! absolute source times. Fine solves F and independently dithered overlaps
//! run on private workers. In Parareal's F(old) + G(new) - G(old), the two
//! reset predictions are identical. Forward the complete fine checkpoint
//! instead of subtracting floating-point states or interpolating event memory.
//! Only the contiguous, verified prefix can become live.
//!
//! A numerical tangent or reduced factor cannot travel in a checkpoint.
//! Those paths retain a full fine overlap, and the entire active interval
//! must also agree bit for bit with a cold restart.
//!
//! A finite directional probe cannot prove contraction of an arbitrary
//! nonlinear map (a slow mode can be orthogonal to the probe). Therefore the
//! probe has both local and cumulative error budgets, and the nominal active
//! restart must equal the accepted predecessor bit for bit. Even a small
//! nominal mismatch could otherwise be amplified by a subsequent latch.
//! The certificate applies only to this particular continuation.
//!
//! [run_coarse_parareal_windows] is a separate, opt-in mode. It predicts
//! non-periodic boundaries with a serial transient, checks local interface
//! defects and commits only after the entire trajectory passes. Its tolerance
//! certificate does not bound the error of a later comparator decision.

use crate::{
    error, hash_state, sparse_lu::same_stamp, Crossing, JumpSeed, Node, PortableCheckpoint, Result,
    SimSnapshot, Simulator, Stats, GROUND,
};
use std::{
    sync::{mpsc, Arc, Mutex},
    thread,
    time::{Duration, Instant},
};

/// One active period per window, starting at the simulator's accepted time.
#[derive(Clone, Copy, Debug)]
pub struct WindowConfig {
    /// Clock period in seconds.
    pub period: f64,
    pub periods: usize,
    /// Total thread budget for speculative work, including inner solvers.
    /// The live solver keeps its own configured budget.
    pub workers: usize,
    /// Peak perturbation in volts. A perturbation lost to rounding or
    /// algebraic projection cannot certify a window.
    pub dither_v: f64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Seam {
    /// The initial period has no speculative predecessor.
    Initial,
    Certified,
    Sequential(Rejection),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Rejection {
    /// The worker cannot represent all continuation state.
    Unsupported,
    /// A speculative solve, checkpoint or restore failed.
    Speculation,
    /// A storage perturbation was unresolved before or after projection.
    Excitation,
    /// Discrete memory, history or controller differs.
    History,
    /// The probe failed to contract or exceeded a local tolerance on this row.
    Mismatch(usize),
    /// The sum of absolute probe discrepancies would exceed a row budget.
    Drift(usize),
    /// The nominal continuation differs, even though the probe was small.
    Nominal,
}

/// Right limits on the active accepted mesh. An edge belongs to the period
/// ending there. A repeated warm-up never contributes samples or crossings.
#[derive(Debug)]
pub struct ClockWindow {
    pub seam: Seam,
    pub start: f64,
    pub end: f64,
    pub samples: Vec<(f64, Arc<[f64]>)>,
    pub crossings: Vec<Crossing>,
}

impl ClockWindow {
    fn extend_hash(&self, mut hash: u64) -> u64 {
        for (t, x) in &self.samples {
            if hash == 0 {
                break;
            }
            hash = hash_state(hash, *t, x);
        }
        hash
    }
}

/// Ordered output and the zero-based indices scheduled on each fine sweep.
/// The first sweep includes the initial window. Overlaps, restart
/// checks and sequential fallbacks are excluded from the work lists.
#[derive(Debug)]
pub struct PararealRun {
    pub windows: Vec<ClockWindow>,
    pub fine_sweeps: Vec<Vec<usize>>,
}

fn same_crossing(a: &Crossing, b: &Crossing) -> bool {
    a.time.to_bits() == b.time.to_bits()
        && a.part == b.part
        && a.slot == b.slot
        && a.driver == b.driver
        && a.value == b.value
}

fn active(sim: &mut Simulator, end: f64, seam: Seam) -> Result<ClockWindow> {
    let mut window = ClockWindow {
        seam,
        start: sim.time,
        end,
        samples: Vec::new(),
        crossings: Vec::new(),
    };
    while sim.time < end {
        let (step, events) = sim.step(end)?;
        sim.recycle_step(step);
        window.samples.push((sim.time, sim.x.clone()));
        if window.crossings.is_empty() {
            window.crossings = events;
        } else {
            window.crossings.extend(events);
        }
    }
    if sim.time != end || window.samples.is_empty() {
        return Err(error("clock window missed its endpoint"));
    }
    Ok(window)
}

// Predictors need all guard updates, but no history of emitted crossings.
fn advance_private(sim: &mut Simulator, end: f64) -> Result<()> {
    if !end.is_finite() || end < sim.time {
        return Err(error("invalid transient horizon"));
    }
    while sim.time < end {
        let (step, _) = sim.step(end)?;
        sim.recycle_step(step);
    }
    Ok(())
}

struct Tolerances {
    relative: f64,
    // Voltage/current, charge/flux and rate have different physical units.
    absolute: Vec<[f64; 3]>,
    storage: Vec<usize>,
}

impl Tolerances {
    fn new(sim: &Simulator) -> Option<Self> {
        let c = &sim.circuit;
        let [reltol, abstol, vntol] = c.newton_tolerances();
        let prescribed = c.prescribed_stresses();
        let mut storage = Vec::new();
        let mut absolute = Vec::with_capacity(sim.x.len());
        for i in 0..sim.x.len() {
            let current = c.source_branch(i) || c.is_osdi_flow_unknown(i);
            let floor = if current {
                abstol
            } else {
                vntol.min(sim.config.atol)
            };
            absolute.push([floor, c.absolute_charge_tolerance(i), c.flow_atol(i)]);
            if !c.differential(i) {
                continue;
            }
            // A voltage kick cannot certify a stored branch current or temperature.
            if current || c.thermal_charge_atol(i) != 0. {
                return None;
            }
            if !prescribed(Node(i), GROUND) && !c.is_prescribed_voltage(Node(i), GROUND) {
                storage.push(i);
            }
        }
        Some(Self {
            relative: reltol.min(sim.config.rtol),
            absolute,
            storage,
        })
    }

    fn scale(&self, row: usize, field: usize, reference: f64) -> f64 {
        self.relative * reference.abs() + self.absolute[row][field]
    }
}

// One independent budget per row and physical quantity. Never cancel signs,
// average across rows or grow the budget when the reference gets larger.
#[derive(Clone, Copy, Debug)]
struct Budget {
    spent: f64,
    limit: f64,
}

impl Budget {
    const EMPTY: Self = Self {
        spent: 0.,
        limit: f64::INFINITY,
    };

    fn charge(
        &mut self,
        row: usize,
        difference: f64,
        scale: f64,
    ) -> std::result::Result<(), Rejection> {
        let delta = difference.abs();
        if !delta.is_finite() || !scale.is_finite() || scale < 0. || delta > 0.1 * scale {
            return Err(Rejection::Mismatch(row));
        }
        self.limit = self.limit.min(scale);
        if delta != 0. {
            // Round outward so repeated sub-ulp additions cannot disappear.
            self.spent = (self.spent + delta).next_up();
        }
        if self.spent > self.limit {
            return Err(Rejection::Drift(row));
        }
        Ok(())
    }
}

type Ledger = Vec<[Budget; 3]>;

// Exact branch currents, potentials, Q and dQ/dt at the same time and
// device state preserve the accepted KCL residual without restamping a
// live native model. A probe passing its tolerances never relaxes this.
fn same_boundary(a: &PortableCheckpoint, b: &PortableCheckpoint) -> bool {
    a.same_window_history(b)
        && a.window_state()
            .into_iter()
            .zip(b.window_state())
            .all(|(x, y)| same_stamp(x, y))
}

fn verify(
    accepted: &PortableCheckpoint,
    nominal: &PortableCheckpoint,
    probe: &PortableCheckpoint,
    tolerances: &Tolerances,
    spent: &[[Budget; 3]],
    next: &mut Ledger,
) -> Trial<()> {
    if !accepted.same_window_history(probe) {
        return Err(Rejection::History);
    }
    // Stage the whole debit. Neither a later row failure nor a failed
    // limiter replay may spend any of the successor's budget.
    next.resize(spent.len(), [Budget::EMPTY; 3]);
    let reference = accepted.window_state();
    let trial = probe.window_state();
    for field in 0..3 {
        if reference[field].len() != next.len() || trial[field].len() != next.len() {
            return Err(Rejection::History);
        }
        for (i, row) in next.iter_mut().enumerate() {
            let x = reference[field][i];
            let mut budget = spent[i][field];
            budget.charge(i, trial[field][i] - x, tolerances.scale(i, field, x))?;
            row[field] = budget;
        }
    }
    if !same_boundary(accepted, nominal) {
        return Err(Rejection::Nominal);
    }
    Ok(())
}

struct Candidate {
    charge: crate::SourceChargeWindow,
    nominal: PortableCheckpoint,
    end: PortableCheckpoint,
    window: ClockWindow,
    predicted_steps: u64,
}

// Reversibility comes from immutable, independent replays of the root.
// Subtracting a floating-point dither would not restore all the original bits.
fn perturbed_seed(
    sim: &Simulator,
    rows: &[usize],
    index: usize,
    dither_v: f64,
) -> Result<JumpSeed> {
    let mut x = sim.x.to_vec();
    let pair = crate::noise::mix(((index - 1) / 2) as u64);
    for &i in rows {
        // Alternating polarities in pairs. Vary the direction between pairs
        // to excite differential modes on like-signed nodes as well.
        let key = pair ^ i as u64;
        let fraction = (crate::noise::mix(key) >> 11) as f64 / (1_u64 << 53) as f64;
        let delta = (0.75 + 0.25 * fraction) * dither_v;
        x[i] += if (index ^ i) & 1 == 0 { delta } else { -delta };
    }
    Ok(JumpSeed {
        q_minus: sim.circuit.charges_at(sim.time, &x)?.into(),
        x_minus: x.into(),
    })
}

type Trial<T> = std::result::Result<T, Rejection>;

impl Tolerances {
    // A kick already inside the seam allowance is not evidence of decay.
    // Require twice the local allowance in both units before projection:
    // cancellation between coupled plates can hide a large voltage kick.
    fn seed(&self, sim: &Simulator, i: usize, dither: f64) -> Trial<JumpSeed> {
        let seed =
            perturbed_seed(sim, &self.storage, i, dither).map_err(|_| Rejection::Speculation)?;
        for &row in &self.storage {
            let x = sim.x[row];
            let q = sim.accepted_charge()[row];
            if (seed.x_minus[row] - x).abs() <= 0.2 * self.scale(row, 0, x)
                || (seed.q_minus[row] - q).abs() <= 0.2 * self.scale(row, 1, q)
            {
                return Err(Rejection::Excitation);
            }
        }
        Ok(seed)
    }
}

struct Probe {
    end: PortableCheckpoint,
    kicks: Vec<f64>,
}

impl Probe {
    fn check(&self, prefix: &PortableCheckpoint, tolerances: &Tolerances) -> Trial<()> {
        // Check actual contraction against the accepted predecessor. A large
        // change of common mode can inflate the relative tolerance at the seam.
        for (&row, &dx) in tolerances.storage.iter().zip(&self.kicks) {
            if (self.end.x()[row] - prefix.x()[row]).abs() > 0.1 * dx {
                return Err(Rejection::Mismatch(row));
            }
        }
        Ok(())
    }
}

struct Plan<'a> {
    config: WindowConfig,
    edges: &'a [f64],
    first_steps: Mutex<u64>,
    first_seed: JumpSeed,
    promoted: [bool; 2],
    tolerances: &'a Tolerances,
}

impl Plan<'_> {
    // Both paths start with the same reset guess. Keep the perturbation on
    // the fine mesh even when the nominal guess can take larger steps.
    fn probe(&self, sim: &mut Simulator, i: usize) -> Trial<Probe> {
        let failed = |_| Rejection::Speculation;
        let JumpSeed {
            x_minus: x,
            q_minus: q,
        } = sim.jump_seed().map_err(failed)?;
        let rows = &self.tolerances.storage;
        let seed = if i == 1 {
            self.first_seed.clone()
        } else {
            self.tolerances.seed(sim, i, self.config.dither_v)?
        };
        sim.jump_from(&seed).map_err(failed)?;
        let mut kicks = Vec::with_capacity(rows.len());
        for &row in rows {
            let dx = (x[row] - sim.x[row]).abs();
            let scale = self.tolerances.scale(row, 0, x[row]);
            if !dx.is_finite()
                || dx < 0.5 * self.config.dither_v
                || dx <= 0.2 * scale
                || (q[row] - sim.accepted_charge()[row]).abs()
                    <= 0.2 * self.tolerances.scale(row, 1, q[row])
            {
                return Err(Rejection::Excitation);
            }
            kicks.push(dx);
        }
        advance_private(sim, self.edges[i]).map_err(failed)?;
        Ok(Probe {
            end: sim.window_checkpoint().map_err(failed)?,
            kicks,
        })
    }

    fn predict(&self, sim: &mut Simulator, i: usize) -> Result<()> {
        let start = self.edges[i];
        let h = sim.config.max_step;
        // A short fine tail lets fast reset modes settle and rebuilds the
        // companion history. Keep warm factors on their original mesh.
        // Adaptive steps still respect LTE and source breakpoints.
        if !sim.needs_window_replay()
            && (sim.config.adaptive || sim.config.initial_step == h)
            && start - sim.time >= 64. * h
        {
            let tail = start - self.config.period / 4.;
            let promoted = sim.circuit.dense_promoted();
            if sim.config.adaptive {
                sim.config.max_step = 16. * h;
            } else {
                sim.set_replay_step(16. * h);
            }
            let coarse = advance_private(sim, tail);
            if sim.config.adaptive {
                sim.config.max_step = h;
            } else {
                sim.set_replay_step(h);
            }
            coarse?;
            // A stiff coarse solve can promote a sparse matrix to dense.
            // That numerical decision belongs only to the predictor.
            sim.circuit.reset_replay_caches();
            sim.circuit.set_dense_promoted(promoted);
        }
        advance_private(sim, start)
    }

    fn fine(&self, sim: &mut Simulator, i: usize, predicted_steps: u64) -> Trial<Candidate> {
        let failed = |_| Rejection::Speculation;
        // Fixed-grid snapping uses the global accepted count. Check it at
        // commit, and exclude all predictive work from statistics and hash.
        sim.stats = Stats {
            accepted: predicted_steps,
            min_accepted: f64::INFINITY,
            ..Stats::default()
        };
        sim.trajectory_hash = 0;
        let nominal = sim.window_checkpoint().map_err(failed)?;
        let (window, charge) = sim
            .record_source_window(|sim| active(sim, self.edges[i + 1], Seam::Certified))
            .map_err(failed)?;
        let candidate = Candidate {
            charge,
            nominal,
            end: sim.window_checkpoint().map_err(failed)?,
            window,
            predicted_steps,
        };
        if sim.needs_window_replay() {
            candidate.verify_restart(sim)?;
        }
        Ok(candidate)
    }
}

// One independent native arena and numeric workspace per lane, across both
// probes and fine sweeps. disk_replay forks the existing Arc<Core>, including
// the configured model templates and OnceLock symbolic plans. A local mark
// can restore even arena-bound limiters without another fork or DC solve.
struct Worker {
    sim: Simulator,
    root: Arc<SimSnapshot>,
}

impl Worker {
    fn new(template: &Simulator, root: &SimSnapshot, inner: usize) -> Result<Self> {
        let mut sim = template.disk_replay(root)?;
        sim.config.osdi_workers = inner;
        sim.circuit.set_osdi_workers(inner);
        let root = sim.window_root()?;
        Ok(Self { sim, root })
    }

    fn reset(&mut self, warm: f64, promoted: [bool; 2]) -> Result<&mut Simulator> {
        self.sim.restore(&self.root)?;
        self.sim.circuit.set_dense_promoted(promoted);
        self.sim.trajectory_hash = 0;
        if warm != self.sim.time {
            self.sim.time = warm;
            self.sim.jump()?;
        }
        Ok(&mut self.sim)
    }
}

#[derive(Default)]
struct Slot {
    candidate: Option<Trial<Box<Candidate>>>,
    probe: Option<Trial<Box<Probe>>>,
}

enum Job {
    Predict(usize),
    Probe(usize),
    Correct(usize, Box<PortableCheckpoint>, u64),
}

enum Reply {
    Fine(usize, Trial<Box<Candidate>>),
    Probe(usize, Trial<Box<Probe>>),
}

impl Job {
    fn run(self, worker: &mut Worker, plan: &Plan<'_>) -> Reply {
        let failed = |_| Rejection::Speculation;
        match self {
            Self::Probe(i) => {
                let trial = worker
                    .reset(plan.edges[i - 1], plan.promoted)
                    .map_err(failed)
                    .and_then(|sim| plan.probe(sim, i));
                Reply::Probe(i, trial.map(Box::new))
            }
            Self::Predict(i) => {
                let trial = worker
                    .reset(plan.edges[i - 1], plan.promoted)
                    .map_err(failed)
                    .and_then(|sim| {
                        let initial = sim.stats.accepted;
                        plan.predict(sim, i).map_err(failed)?;
                        let steps = plan
                            .first_steps
                            .lock()
                            .unwrap()
                            .checked_mul(i as u64)
                            .and_then(|n| n.checked_add(initial))
                            .ok_or(Rejection::Speculation)?;
                        plan.fine(sim, i, steps)
                    });
                Reply::Fine(i, trial.map(Box::new))
            }
            Self::Correct(i, seed, steps) => {
                let sim = &mut worker.sim;
                sim.circuit.reset_replay_caches();
                let trial = sim
                    .install_window(&seed)
                    .map_err(failed)
                    .and_then(|()| plan.fine(sim, i, steps));
                Reply::Fine(i, trial.map(Box::new))
            }
        }
    }
}

fn merge_stats(stats: &mut Stats, prior: &Stats, samples: usize) {
    stats.accepted = prior.accepted + samples as u64;
    stats.rejected += prior.rejected;
    stats.lte_rejected += prior.lte_rejected;
    stats.damping_steps += prior.damping_steps;
    stats.min_accepted = stats.min_accepted.min(prior.min_accepted);
    stats.max_c_igid_squared = stats.max_c_igid_squared.max(prior.max_c_igid_squared);
    let counts = &mut stats.rejection_reasons;
    counts.newton += prior.rejection_reasons.newton;
    counts.lte += prior.rejection_reasons.lte;
    counts.bound_step += prior.rejection_reasons.bound_step;
    counts.ringing += prior.rejection_reasons.ringing;
    counts.other += prior.rejection_reasons.other;
}

impl Candidate {
    // Even identical seam values can hide a different LU or chord depth.
    // Rewind only the private worker and stream the cold solve against its
    // uninterrupted trajectory. A difference may first appear many steps in.
    fn verify_restart(&self, worker: &mut Simulator) -> std::result::Result<(), Rejection> {
        let failed = |_| Rejection::Speculation;
        worker.install_window(&self.nominal).map_err(failed)?;
        let mut crossings = self.window.crossings.iter();
        for (time, x) in &self.window.samples {
            let (step, events) = worker.step(self.window.end).map_err(failed)?;
            worker.recycle_step(step);
            if worker.time.to_bits() != time.to_bits()
                || !same_stamp(&worker.x, x)
                || events
                    .iter()
                    .any(|e| !crossings.next().is_some_and(|c| same_crossing(c, e)))
            {
                return Err(Rejection::Nominal);
            }
        }
        let end = worker.window_checkpoint().map_err(failed)?;
        if crossings.next().is_some()
            || !self.end.same_window_history(&end)
            || !same_stamp(worker.accepted_charge(), self.end.window_state()[1])
            || !same_stamp(worker.accepted_qdot(), self.end.window_state()[2])
        {
            return Err(Rejection::Nominal);
        }
        Ok(())
    }

    fn commit(
        self,
        sim: &mut Simulator,
        prefix: PortableCheckpoint,
        restart: &mut Option<PortableCheckpoint>,
    ) -> Trial<(ClockWindow, PortableCheckpoint)> {
        let prior = sim.stats.clone();
        let hash = sim.trajectory_hash;
        let mut charge = sim.source_charge_ledger().clone();
        sim.install_window(&self.end)
            .map_err(|_| Rejection::Speculation)?;
        self.charge.append(&mut charge);
        sim.install_source_prefix(charge);
        *restart = sim.needs_window_replay().then_some(prefix);
        merge_stats(&mut sim.stats, &prior, self.window.samples.len());
        if sim.config.observe_trajectory_hash {
            sim.trajectory_hash = self.window.extend_hash(hash);
        }
        Ok((self.window, self.end))
    }
}

// While installing consecutive certificates, only the accepted values are
// needed. Before a live step (including after returning to the caller), the
// last installed endpoint also needs its own numerical factors. Rebuild them
// from the already verified cold start of that one interval. Restoring its
// prefix first keeps the counts and trajectory digest single-counted.
fn resume_live(sim: &mut Simulator, restart: &mut Option<PortableCheckpoint>) -> Result<()> {
    if let Some(start) = restart.take() {
        let end = sim.time;
        sim.install_window(&start)?;
        sim.advance(end)?;
    }
    Ok(())
}

// The caller alone owns the live continuation. A worker may finish in
// any order, but a debit and its samples always become visible together.
struct Prefix<'a> {
    sim: &'a mut Simulator,
    windows: Vec<ClockWindow>,
    spent: Ledger,
    debit: Ledger,
    installed: Option<PortableCheckpoint>,
    restart: Option<PortableCheckpoint>,
}

impl Prefix<'_> {
    fn commit_ready(&mut self, slots: &mut [Slot], tolerances: &Tolerances) -> Trial<()> {
        while let Some(slot) = slots.get_mut(self.windows.len() - 1) {
            let (Some(probe), Some(candidate)) = (&slot.probe, &slot.candidate) else {
                break;
            };
            let prefix = match self.installed.take() {
                Some(cp) => cp,
                None => self
                    .sim
                    .window_checkpoint()
                    .map_err(|_| Rejection::Unsupported)?,
            };
            let probe = probe.as_ref().map_err(|&e| e)?;
            probe.check(&prefix, tolerances)?;
            let candidate = candidate.as_ref().map_err(|&e| e)?;
            verify(
                &prefix,
                &candidate.nominal,
                &probe.end,
                tolerances,
                &self.spent,
                &mut self.debit,
            )?;
            if !self.sim.config.adaptive && self.sim.stats.accepted != candidate.predicted_steps {
                return Err(Rejection::Nominal);
            }
            let candidate = slot.candidate.take().unwrap()?;
            let (window, end) = candidate.commit(self.sim, prefix, &mut self.restart)?;
            // Installation already checked this endpoint. Only stats and the
            // digest changed, neither enters seam comparison. A live replay
            // needs those merged fields, and native limiters need recapture.
            if self.restart.is_none() && !self.sim.circuit.stateful() {
                self.installed = Some(end);
            }
            slot.probe = None;
            std::mem::swap(&mut self.spent, &mut self.debit);
            self.windows.push(window);
        }
        Ok(())
    }
}

// A scoped outer team leaves each lane's non-reentrant linear solver pool
// available for inner work. Never change the live solver's worker count:
// doing so invalidates its reduced factors. Schur width is fingerprinted.
struct Team {
    workers: Vec<Worker>,
    overlap_live: bool,
    helpers: usize,
}

impl Team {
    fn new(sim: &Simulator, config: WindowConfig) -> Trial<(Self, Tolerances, JumpSeed)> {
        if config.periods == 1 || sim.config.backend != sim.config.backend.limited_workers(1) {
            return Err(Rejection::Unsupported);
        }
        let root = sim.window_root().map_err(|_| Rejection::Unsupported)?;
        let tolerances = Tolerances::new(sim).ok_or(Rejection::Unsupported)?;
        if tolerances.storage.is_empty() {
            return Err(Rejection::Excitation);
        }
        let budget = config
            .workers
            .min(thread::available_parallelism().map_or(1, usize::from));
        let live = sim.config.osdi_workers.max(1);
        let overlap_live = !sim.needs_window_replay() && live <= budget / 2;
        let available = if overlap_live { budget - live } else { budget };
        // After the initial live solve the caller can also pull queued work.
        let jobs = 2 * (config.periods - 1);
        let lanes = available.min(jobs);
        let inner = (available / lanes).min(live);
        let helpers = if overlap_live { lanes } else { lanes - 1 };
        let lanes = lanes + usize::from(overlap_live && jobs > lanes);
        let fork = || Worker::new(sim, &root, inner).map_err(|_| Rejection::Unsupported);
        // Sampling native charge can touch limiter scratch. Preflight on
        // the first private worker before allocating any more large arenas.
        let first = fork()?;
        let seed = tolerances.seed(&first.sim, 1, config.dither_v)?;
        let mut workers = vec![first];
        thread::scope(|scope| -> Trial<()> {
            let mut handles = Vec::new();
            for _ in 1..lanes {
                handles.push(
                    thread::Builder::new()
                        .spawn_scoped(scope, fork)
                        .map_err(|_| Rejection::Speculation)?,
                );
            }
            for handle in handles {
                workers.push(handle.join().map_err(|_| Rejection::Speculation)??);
            }
            Ok(())
        })?;
        Ok((
            Self {
                workers,
                overlap_live,
                helpers,
            },
            tolerances,
            seed,
        ))
    }

    fn dispatch(
        &mut self,
        plan: &Plan<'_>,
        jobs: Vec<Job>,
        prefix: &mut Prefix<'_>,
        slots: &mut [Slot],
    ) -> Result<Option<Rejection>> {
        let concurrent = prefix.windows.is_empty();
        let lanes = jobs.len().min(self.workers.len());
        let helpers = if concurrent { self.helpers } else { lanes - 1 };
        let queue = Mutex::new(jobs.into_iter());
        let next = || queue.lock().unwrap().next();
        let (tx, rx) = mpsc::channel();
        thread::scope(|scope| {
            // Probes and predictions can overlap the live solve. Only fixed
            // fine starts need its actual count, including shortened steps
            // at breakpoints. Drop the lock even on a failed live step.
            let count = (concurrent && !prefix.sim.config.adaptive)
                .then(|| plan.first_steps.lock().unwrap());
            let (helpers, caller) = self.workers[..lanes].split_at_mut(helpers);
            for worker in helpers {
                let tx = tx.clone();
                // A failed spawn leaves its work on the queue for the other
                // lanes. Missing replies always force live continuation.
                let _ = thread::Builder::new().spawn_scoped(scope, move || {
                    while let Some(job) = next() {
                        if tx.send(job.run(worker, plan)).is_err() {
                            break;
                        }
                    }
                });
            }
            drop(tx);
            if concurrent {
                let window = active(prefix.sim, plan.edges[1], Seam::Initial)?;
                if let Some(mut count) = count {
                    *count = window.samples.len() as u64;
                }
                prefix.windows.push(window);
            }
            let mut blocked = None;
            let mut receive = |reply| {
                match reply {
                    Reply::Fine(i, result) => slots[i - 1].candidate = Some(result),
                    Reply::Probe(i, result) => slots[i - 1].probe = Some(result),
                }
                if blocked.is_none() {
                    blocked = prefix.commit_ready(slots, plan.tolerances).err();
                    if matches!(
                        blocked,
                        Some(
                            Rejection::Mismatch(_)
                                | Rejection::Drift(_)
                                | Rejection::Excitation
                                | Rejection::Speculation
                                | Rejection::Unsupported
                        )
                    ) {
                        // In-flight solves stay private. No queued window can
                        // be used after a terminal rejection of this prefix.
                        *queue.lock().unwrap() = Vec::new().into_iter();
                    }
                }
            };
            if let Some(worker) = caller.first_mut() {
                while let Some(job) = next() {
                    receive(job.run(worker, plan));
                    rx.try_iter().for_each(&mut receive);
                }
            }
            rx.into_iter().for_each(receive);
            if prefix.windows.len() < plan.config.periods && blocked.is_none() {
                blocked = Some(Rejection::Speculation);
            }
            Ok(blocked)
        })
    }
}

// Read the entire old frontier before starting any F(new). Its endpoints
// are predictions only. Never certify a seam against a speculative neighbor.
fn corrections(
    sim: &Simulator,
    mut seed: PortableCheckpoint,
    slots: &mut [Slot],
    first: usize,
    indices: &mut Vec<usize>,
) -> Vec<Job> {
    let mut steps = sim.stats.accepted;
    let mut jobs = Vec::new();
    for (offset, slot) in slots.iter_mut().enumerate() {
        let Some(Ok(old)) = &slot.candidate else {
            break;
        };
        let count = old.window.samples.len() as u64;
        if (!sim.config.adaptive && old.predicted_steps != steps)
            || !same_boundary(&seed, &old.nominal)
        {
            indices.push(first + offset);
            jobs.push(Job::Correct(first + offset, Box::new(seed), steps));
            seed = slot.candidate.take().unwrap().unwrap().end;
        } else {
            seed = old.end.clone();
        }
        let Some(next) = steps.checked_add(count) else {
            break;
        };
        steps = next;
    }
    jobs
}

fn clock_edges(sim: &Simulator, period: f64, periods: usize, workers: usize) -> Result<Vec<f64>> {
    if periods == 0
        || workers == 0
        || ![period, sim.config.rtol, sim.config.atol]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        || !sim.time.is_finite()
        || sim.time < 0.
        || sim.x.len() != sim.accepted_charge().len()
        || !sim.x.iter().all(|v| v.is_finite())
    {
        return Err(error("invalid clock window configuration"));
    }
    // Beyond 2^53 two consecutive indices project to the same f64. Check
    // the outer bounds before reserving space or advancing the live prefix.
    if periods as u128 > 1 << 53
        || !period.recip().is_finite()
        || sim.time + period <= sim.time
        || !(periods as f64).mul_add(period, sim.time).is_finite()
    {
        return Err(error("unrepresentable clock window endpoint"));
    }
    let mut edges = vec![sim.time];
    edges
        .try_reserve_exact(periods)
        .map_err(|_| error("too many clock windows"))?;
    for i in 1..=periods {
        let end = (i as f64).mul_add(period, sim.time);
        if !end.is_finite() || end <= edges[i - 1] {
            return Err(error("unrepresentable clock window endpoint"));
        }
        edges.push(end);
    }
    Ok(edges)
}

/// Advance an accepted simulator through consecutive clock stops. The reference
/// is sequential stepping to the same absolute stops. Built-in source schedules
/// and events run on each worker. Each active step retains its accepted MNA vector.
///
/// A certified restart begins with cold numerical tangents and reduced
/// factors. Rejected trials leave the live solver warm. History that cannot
/// be replayed and compared in full (including delay, noise, TRAL and
/// accumulated probes) stays on the live simulator.
/// Invalid input or a failure on the live trajectory returns an error.
pub fn run_clock_windows(sim: &mut Simulator, config: WindowConfig) -> Result<Vec<ClockWindow>> {
    Ok(run_parareal_windows(sim, config)?.windows)
}

/// Like [run_clock_windows], with the fine work list for each iteration.
/// After the initial sweep at most two corrections are attempted. A failed
/// probe cannot be repaired by changing the nominal guess.
pub fn run_parareal_windows(sim: &mut Simulator, config: WindowConfig) -> Result<PararealRun> {
    if !config.dither_v.is_finite() || config.dither_v <= 0. {
        return Err(error("invalid clock window configuration"));
    }
    let edges = clock_edges(sim, config.period, config.periods, config.workers)?;
    let mut windows = Vec::new();
    windows
        .try_reserve_exact(config.periods)
        .map_err(|_| error("too many clock windows"))?;

    let (mut team, tolerances, first_seed) = match Team::new(sim, config) {
        Ok(prepared) => prepared,
        Err(reason) => {
            windows.push(active(sim, edges[1], Seam::Initial)?);
            for &end in &edges[2..] {
                windows.push(active(sim, end, Seam::Sequential(reason))?);
            }
            return Ok(PararealRun {
                windows,
                fine_sweeps: vec![],
            });
        }
    };

    if !team.overlap_live {
        windows.push(active(sim, edges[1], Seam::Initial)?);
    }
    let mut plan = Plan {
        promoted: sim.circuit.dense_promoted(),
        config,
        edges: &edges,
        first_seed,
        // After startup only the fixed-grid snap depends on this count.
        first_steps: Mutex::new(windows.first().map_or(1, |w| w.samples.len() as u64)),
        tolerances: &tolerances,
    };
    let mut slots: Vec<_> = (1..config.periods).map(|_| Slot::default()).collect();
    let mut prefix = Prefix {
        spent: vec![[Budget::EMPTY; 3]; sim.x.len()],
        debit: Vec::new(),
        installed: None,
        sim,
        windows,
        restart: None,
    };
    let jobs = (1..config.periods)
        .flat_map(|i| [Job::Predict(i), Job::Probe(i)])
        .collect();
    let mut fine_sweeps: Vec<Vec<usize>> = vec![(0..config.periods).collect()];
    let mut blocked = team.dispatch(&plan, jobs, &mut prefix, &mut slots)?;
    while let Some(reason) = blocked {
        let i = prefix.windows.len();
        // A dense retry in the live prefix can promote later solves to
        // sparse LU. Rerun both the dither and the prediction on that
        // backend before comparing histories. Never edit an old endpoint.
        let promoted = prefix.sim.circuit.dense_promoted();
        if matches!(reason, Rejection::History | Rejection::Nominal)
            && promoted != plan.promoted
            && !prefix.sim.needs_window_replay()
            && fine_sweeps.len() < 3
        {
            plan.promoted = promoted;
            slots[i - 1..].fill_with(Slot::default);
            let mut jobs = vec![
                Job::Correct(
                    i,
                    Box::new(prefix.sim.window_checkpoint()?),
                    prefix.sim.stats.accepted,
                ),
                Job::Probe(i),
            ];
            jobs.extend((i + 1..config.periods).flat_map(|k| [Job::Predict(k), Job::Probe(k)]));
            fine_sweeps.push((i..config.periods).collect());
            blocked = team.dispatch(&plan, jobs, &mut prefix, &mut slots)?;
            continue;
        }
        if reason == Rejection::Nominal
            && !prefix.sim.needs_window_replay()
            && fine_sweeps.len() < 3
            && fine_sweeps.last().unwrap()[0] < i
        {
            let mut indices = Vec::new();
            let jobs = corrections(
                prefix.sim,
                prefix.sim.window_checkpoint()?,
                &mut slots[i - 1..],
                i,
                &mut indices,
            );
            if !jobs.is_empty() {
                fine_sweeps.push(indices);
                blocked = team.dispatch(&plan, jobs, &mut prefix, &mut slots)?;
                continue;
            }
        }
        prefix.installed = None;
        resume_live(prefix.sim, &mut prefix.restart)?;
        // Discrete memory and a cold chord can disagree at just one seam.
        // On failed contraction, exhausted budget or stalled correction,
        // discard all remaining guesses before continuing live.
        let local = reason == Rejection::History
            || (reason == Rejection::Nominal && prefix.sim.needs_window_replay());
        if !local {
            slots.clear();
        }
        let stop = if local { i + 1 } else { config.periods };
        for &end in &edges[i + 1..=stop] {
            prefix
                .windows
                .push(active(prefix.sim, end, Seam::Sequential(reason))?);
        }
        blocked = prefix.commit_ready(&mut slots, &tolerances).err();
        if blocked.is_none() && prefix.windows.len() < config.periods {
            blocked = Some(Rejection::Speculation);
        }
    }
    resume_live(prefix.sim, &mut prefix.restart)?;
    Ok(PararealRun {
        windows: prefix.windows,
        fine_sweeps,
    })
}

/// Opt in to local voltage and charge tolerances. The strict entry points
/// [run_clock_windows] and [run_parareal_windows] never use these settings.
#[derive(Clone, Copy, Debug)]
pub struct PararealConfig {
    /// Duration in seconds and number of consecutive active windows.
    pub period: f64,
    pub periods: usize,
    /// Total outer and inner thread budget.
    pub workers: usize,
    /// Includes the initial fine sweep.
    pub max_sweeps: usize,
    /// Multiply the step ceiling on the serial predictor only (at least one).
    pub coarse_step_factor: f64,
    /// Relative LTE tolerance on the predictor. Never tightens the fine LTE.
    pub coarse_rtol: f64,
    /// Absolute interface allowance for node voltages in volts.
    pub voltage_abstol: f64,
    /// Absolute charge allowance in coulombs. Branch currents and dQ/dt
    /// use this allowance divided by the fine maximum step.
    pub charge_abstol: f64,
    /// Shared relative allowance, scaled by the fine predecessor's magnitude.
    pub reltol: f64,
}

/// Timing and local defects of the speculative work. Times exclude any
/// subsequent serial fallback. Check the returned seams for acceptance.
#[derive(Debug)]
pub struct CoarsePararealRun {
    pub run: PararealRun,
    pub coarse_time: Duration,
    pub fine_time: Duration,
    /// Largest absolute voltage and charge defects on the last comparison.
    pub max_voltage_error: f64,
    pub max_charge_error: f64,
}

// The usual window checkpoint shares the accepted arrays. Native bypass
// also needs the adapter's arena-bound limiter bank. Only that case needs
// the in-memory bridge codec, with an empty Norton ramp stream.
enum Restart {
    Window(Box<PortableCheckpoint>),
    Adapter {
        image: Vec<u8>,
        x: Arc<[f64]>,
        q: Vec<f64>,
        qdot: Vec<f64>,
    },
}

struct Boundary {
    restart: Restart,
    discrete: Vec<u8>,
    time: f64,
    accepted: u64,
}

impl Boundary {
    fn capture(sim: &Simulator) -> Result<Self> {
        let restart = if sim.circuit.has_adapter_bypass() {
            let q = sim.accepted_charge();
            let qdot = sim.accepted_qdot();
            if q.len() != sim.x.len()
                || qdot.len() != q.len()
                || !sim.x.iter().chain(q).chain(qdot).all(|x| x.is_finite())
            {
                return Err(error("invalid predictor boundary"));
            }
            Restart::Adapter {
                image: sim.save_bridge_group()?,
                x: sim.x.clone(),
                q: q.to_vec(),
                qdot: qdot.to_vec(),
            }
        } else {
            Restart::Window(Box::new(sim.window_checkpoint()?))
        };
        let mut memory = crate::disk_io::Encoder(Vec::new());
        for s in sim.circuit.switches.iter() {
            memory.flag(s.on);
        }
        for g in &sim.guards {
            g.memory().encode(&mut memory);
        }
        for d in sim.circuit.drivers.iter() {
            d.encode_ramp(&mut memory);
        }
        for t in sim.circuit.transitions.iter() {
            t.encode(&mut memory)?;
        }
        Ok(Self {
            restart,
            time: sim.time,
            accepted: sim.stats.accepted,
            discrete: memory.0,
        })
    }

    fn install(&self, sim: &mut Simulator) -> Result<()> {
        match &self.restart {
            Restart::Window(cp) => sim.install_window(cp),
            Restart::Adapter { image, .. } => {
                let warnings = std::mem::take(&mut sim.uic_warnings);
                let install = sim.restore_bridge_group(image, &mut crate::disk_io::Decoder(&[]));
                sim.uic_warnings = warnings;
                install
            }
        }
    }

    fn state(&self) -> [&[f64]; 3] {
        match &self.restart {
            Restart::Window(cp) => cp.window_state(),
            Restart::Adapter { x, q, qdot, .. } => [x, q, qdot],
        }
    }

    fn check(
        &self,
        seed: &Self,
        plan: &CoarsePlan<'_>,
        report: &mut CoarsePararealRun,
    ) -> Trial<()> {
        let [x, q, qdot] = self.state();
        let [x0, q0, qdot0] = seed.state();
        if self.discrete != seed.discrete
            || self.time.to_bits() != seed.time.to_bits()
            || x.len() != x0.len()
        {
            return Err(Rejection::History);
        }
        let cfg = plan.config;
        let rate_atol = cfg.charge_abstol / plan.template.config.max_step;
        let mut failure = None;
        for (i, &current) in plan.current.iter().enumerate() {
            let dx = (x[i] - x0[i]).abs();
            let dq = (q[i] - q0[i]).abs();
            let rate = (qdot[i] - qdot0[i]).abs();
            let abs = if current {
                // Branch currents and the companion rate are in amperes.
                // Express their absolute defects as charge over one fine step.
                rate_atol
            } else {
                report.max_voltage_error = report.max_voltage_error.max(dx);
                cfg.voltage_abstol
            };
            report.max_charge_error = report.max_charge_error.max(dq);
            for (diff, floor, reference) in [
                (dx, abs, x[i]),
                (dq, cfg.charge_abstol, q[i]),
                (rate, rate_atol, qdot[i]),
            ] {
                let tolerance = floor + cfg.reltol * reference.abs();
                if !(tolerance.is_finite() && diff <= tolerance) {
                    failure.get_or_insert(Rejection::Mismatch(i));
                }
            }
        }
        failure.map_or(Ok(()), Err)
    }
}

struct CoarsePlan<'a> {
    template: &'a Simulator,
    root: Arc<SimSnapshot>,
    config: PararealConfig,
    edges: &'a [f64],
    current: Vec<bool>,
    budget: usize,
}

struct FineWindow {
    charge: crate::SourceChargeWindow,
    window: ClockWindow,
    end: Arc<Boundary>,
    stats: Stats,
}

impl<'a> CoarsePlan<'a> {
    fn new(sim: &'a Simulator, config: PararealConfig, edges: &'a [f64]) -> Trial<Self> {
        let c = &sim.circuit;
        if config.periods == 1
            || sim.config.backend != sim.config.backend.limited_workers(1)
            || sim.event_shooting
            || sim.flight_record.enabled()
            || sim.charge_ledger().is_some()
            || c.has_delay_history()
            || c.affine_probe_limits(sim.config.condense).is_some()
            || c.tral.is_some()
            || sim.config.noise_seed().is_some()
            || !c.norton_ports().is_empty()
            || !sim.norton.is_empty()
            || !sim.reports.is_empty()
            || !sim.current_probes.is_empty()
        {
            return Err(Rejection::Unsupported);
        }
        let mut current = Vec::with_capacity(sim.x.len());
        for i in 0..sim.x.len() {
            let flow = c.source_branch(i) || c.is_osdi_flow_unknown(i);
            if (flow && c.differential(i))
                || c.thermal_charge_atol(i) != 0.
                || c.integrator_storage(i)
            {
                return Err(Rejection::Unsupported);
            }
            current.push(flow);
        }
        // Public snapshots synchronize warm tangents. Use the read-only
        // window root everywhere except a fresh adapter start before step 1.
        let root = if c.has_adapter_bypass() && sim.time == 0. && sim.stats.accepted == 0 {
            sim.snapshot()
        } else {
            sim.window_root()
        }
        .map_err(|_| Rejection::Unsupported)?;
        Ok(Self {
            template: sim,
            root,
            config,
            edges,
            current,
            budget: config
                .workers
                .min(thread::available_parallelism().map_or(1, usize::from)),
        })
    }

    fn set_workers(sim: &mut Simulator, workers: usize) {
        // Resizing a workspace clears its reduced retry streak. The
        // fallback latch is numerical state and must follow the seed.
        let failures = sim.circuit.reduced_failures();
        sim.circuit.set_osdi_workers(workers);
        sim.circuit.set_reduced_failures(failures);
        sim.config.osdi_workers = workers;
        sim.trajectory_hash = 0;
    }

    fn predict(&self) -> Result<Vec<Arc<Boundary>>> {
        let fine = &self.template.config;
        let mut seeds = Vec::with_capacity(self.config.periods);
        // The ordinary window capture is read-only. Adapter images are
        // supported only at a fresh start, before a warm tangent exists.
        let start = Arc::new(Boundary::capture(self.template)?);
        let mut sim = self.template.disk_replay(&self.root)?;
        if self.template.circuit.has_adapter_bypass() {
            start.install(&mut sim)?;
        }
        seeds.push(start);
        Self::set_workers(&mut sim, self.budget);
        let h = fine.max_step;
        let coarse = (h * self.config.coarse_step_factor).min(sim.circuit.max_source_step());
        // The last active window has no successor to seed.
        for &end in &self.edges[1..self.config.periods] {
            let tail = end - (12. * h).min(0.125 * self.config.period);
            if tail > sim.time && tail < end {
                sim.config.osdi_workers = self.budget;
                if fine.adaptive {
                    sim.config.max_step = coarse;
                    sim.config.rtol = fine.rtol.max(self.config.coarse_rtol);
                    sim.config.errpreset = crate::ErrPreset::Liberal;
                    if fine.reduced_step_control && fine.method == crate::Method::TrBdf2 {
                        sim.config.method = crate::Method::SpiceTrap;
                    }
                } else {
                    sim.set_replay_step(coarse);
                }
                advance_private(&mut sim, tail)?;
                if !fine.adaptive {
                    sim.set_replay_step(fine.initial_step.min(h));
                }
                sim.config = fine.clone();
            }
            // Rebuild the outgoing companion stencil with the actual fine
            // method. No predicted step or hash is published as fine work.
            sim.config.osdi_workers = self.budget;
            advance_private(&mut sim, end)?;
            sim.config.osdi_workers = fine.osdi_workers;
            seeds.push(Arc::new(Boundary::capture(&sim)?));
        }
        Ok(seeds)
    }

    fn fine(&self, seed: &Boundary, i: usize, inner: usize, steps: u64) -> Result<FineWindow> {
        let mut sim = self.template.disk_replay(&self.root)?;
        seed.install(&mut sim)?;
        Self::set_workers(&mut sim, inner);
        sim.stats = Stats {
            accepted: steps,
            min_accepted: f64::INFINITY,
            ..Stats::default()
        };
        let seam = if i == 0 {
            Seam::Initial
        } else {
            Seam::Certified
        };
        let (window, charge) =
            sim.record_source_window(|sim| active(sim, self.edges[i + 1], seam))?;
        sim.config.osdi_workers = self.template.config.osdi_workers;
        let end = Arc::new(Boundary::capture(&sim)?);
        Ok(FineWindow {
            charge,
            window,
            end,
            stats: sim.stats,
        })
    }

    // Scoped outer threads keep the solver's own worker pool available for
    // device evaluation. An immutable seed and a fresh workspace per job
    // make numeric decisions independent of the width and assignment.
    fn sweep(
        &self,
        seeds: &[Arc<Boundary>],
        steps: &[u64],
        first: usize,
    ) -> Trial<Vec<FineWindow>> {
        let lanes = self.budget.min(seeds.len() - first);
        thread::scope(|scope| {
            let mut handles = Vec::new();
            for lane in 0..lanes {
                let inner = self.budget / lanes + usize::from(lane < self.budget % lanes);
                let handle = thread::Builder::new()
                    .spawn_scoped(scope, move || {
                        (first + lane..seeds.len())
                            .step_by(lanes)
                            .map(|i| self.fine(&seeds[i], i, inner, steps[i]))
                            .collect::<Result<Vec<_>>>()
                    })
                    .map_err(|_| Rejection::Speculation)?;
                handles.push(handle);
            }
            let mut batches = Vec::with_capacity(lanes);
            for handle in handles {
                batches.push(
                    handle
                        .join()
                        .map_err(|_| Rejection::Speculation)?
                        .map_err(|_| Rejection::Speculation)?
                        .into_iter(),
                );
            }
            // Invert the round-robin assignment without sorting full windows.
            Ok((0..seeds.len() - first)
                .map(|i| batches[i % lanes].next().unwrap())
                .collect())
        })
    }

    fn solve(&self, report: &mut CoarsePararealRun) -> Trial<Vec<FineWindow>> {
        let timer = Instant::now();
        let seeds = self.predict();
        report.coarse_time = timer.elapsed();
        let mut seeds = seeds.map_err(|_| Rejection::Speculation)?;
        // Adaptive stepping needs only the startup distinction. Fixed
        // grids also check their snap budget against measured fine counts.
        let mut steps: Vec<_> = seeds.iter().map(|seed| seed.accepted).collect();
        let mut windows = Vec::with_capacity(seeds.len());
        let mut prefix_max = (0., 0.);
        loop {
            let first = windows.len();
            report.run.fine_sweeps.push((first..seeds.len()).collect());
            let timer = Instant::now();
            let sweep = self.sweep(&seeds, &steps, first);
            report.fine_time += timer.elapsed();
            windows.extend(sweep?);
            // The frozen interfaces have identical operands across sweeps.
            // Carry their maxima, then recheck the first changed seed.
            (report.max_voltage_error, report.max_charge_error) = prefix_max;
            let start = first.max(1);
            let mut count = steps[start - 1];
            let mut blocked = None;
            for i in start..seeds.len() {
                let prev = &windows[i - 1];
                count = count
                    .checked_add(prev.window.samples.len() as u64)
                    .ok_or(Rejection::Speculation)?;
                let checked = prev.end.check(&seeds[i], self, report);
                if let Err(reason) = checked {
                    blocked.get_or_insert((i, reason));
                }
                if !self.template.config.adaptive && count != steps[i] {
                    blocked.get_or_insert((i, Rejection::Nominal));
                }
                if blocked.is_none() {
                    prefix_max = (report.max_voltage_error, report.max_charge_error);
                }
                steps[i] = count;
            }
            let Some((i, reason)) = blocked else {
                return Ok(windows);
            };
            if report.run.fine_sweeps.len() >= self.config.max_sweeps || i <= first {
                return Err(reason);
            }
            // Freeze the passing prefix. The next frontier uses complete
            // old fine endpoints, including device, guard and controller
            // memory. Never subtract discrete state or mix two iterations.
            for j in i..seeds.len() {
                seeds[j] = windows[j - 1].end.clone();
            }
            windows.truncate(i);
        }
    }
}

/// Integrate non-periodic conversions with a serial predictor and concurrent
/// fine solves. Only the predictor changes integration settings. The fine
/// trajectory uses the caller's solver, including AX when selected.
///
/// A certified seam bounds the per-row interface defects, not the global
/// waveform error. The output owns the predecessor's sample at a seam.
/// The caller receives a cold restart at the final fine endpoint. On any
/// unsupported history, failed solve or unresolved seam the complete output
/// comes from serial stepping to the same clock stops.
pub fn run_coarse_parareal_windows(
    sim: &mut Simulator,
    config: PararealConfig,
) -> Result<CoarsePararealRun> {
    if config.max_sweeps == 0
        || ![
            config.voltage_abstol,
            config.charge_abstol,
            config.coarse_rtol,
            config.coarse_step_factor * sim.config.max_step,
            sim.config.initial_step,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.)
        || config.coarse_step_factor < 1.
        || !config.reltol.is_finite()
        || config.reltol < 0.
    {
        return Err(error("invalid Parareal tolerance configuration"));
    }
    let edges = clock_edges(sim, config.period, config.periods, config.workers)?;
    let mut report = CoarsePararealRun {
        run: PararealRun {
            windows: Vec::new(),
            fine_sweeps: Vec::new(),
        },
        coarse_time: Duration::ZERO,
        fine_time: Duration::ZERO,
        max_voltage_error: 0.,
        max_charge_error: 0.,
    };
    report
        .run
        .windows
        .try_reserve_exact(config.periods)
        .map_err(|_| error("too many clock windows"))?;
    let result = CoarsePlan::new(sim, config, &edges)
        .and_then(|plan| plan.solve(&mut report))
        .and_then(|windows| {
            let mut stats = sim.stats.clone();
            let mut hash = sim.trajectory_hash;
            let mut charge = sim.source_charge_ledger().clone();
            for fine in &windows {
                fine.charge.append(&mut charge);
                let mut next = fine.stats.clone();
                merge_stats(&mut next, &stats, fine.window.samples.len());
                stats = next;
                if sim.config.observe_trajectory_hash {
                    hash = fine.window.extend_hash(hash);
                } else {
                    hash = 0;
                }
            }
            // One transactional install. No partial prefix becomes live,
            // even if native limiter import fails on the last boundary.
            windows
                .last()
                .unwrap()
                .end
                .install(sim)
                .map_err(|_| Rejection::Speculation)?;
            sim.stats = stats;
            sim.install_source_prefix(charge);
            sim.trajectory_hash = hash;
            report
                .run
                .windows
                .extend(windows.into_iter().map(|w| w.window));
            Ok(())
        });
    if let Err(reason) = result {
        report
            .run
            .windows
            .push(active(sim, edges[1], Seam::Initial)?);
        for &end in &edges[2..] {
            report
                .run
                .windows
                .push(active(sim, end, Seam::Sequential(reason))?);
        }
    }
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        api::{AmsDriverHandle, AmsSignalId},
        linear::Backend,
        Circuit, CircuitBuilder, Config, ErrPreset, Method, Mos1, MosType, PulseWaveform,
        ReducedPreset, Source, SsE2l, Switch, Threshold,
    };
    use std::time::Instant;

    // Binary clock and step sizes let a single unconstrained reference run
    // land on every clock without a strobe or interpolation tolerance.
    const PERIOD: f64 = 1. / (1 << 24) as f64;

    fn plan(periods: usize, workers: usize) -> WindowConfig {
        WindowConfig {
            period: PERIOD,
            periods,
            workers,
            dither_v: 0.002,
        }
    }

    fn fixed(steps: usize) -> Config {
        let h = PERIOD / steps as f64;
        Config {
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Config::default()
        }
    }

    fn inverter_circuit(split_gate: bool) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let [vdd, clk, gate, out] = ["dd", "clk", "gate", "out"].map(|s| b.node(s));
        let wire = split_gate.then(|| b.node("wire"));
        b.voltage(vdd, GROUND, Source::Dc(1.2));
        b.voltage(
            clk,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.1,
                hi: 1.1,
                delay: PERIOD / 16.,
                rise: PERIOD / 16.,
                width: 3. * PERIOD / 8.,
                fall: PERIOD / 16.,
                period: PERIOD,
            }),
        );
        if let Some(wire) = wire {
            // Give reduced Newton an actual passive interior to eliminate.
            b.resistor(clk, wire, 512.);
            b.resistor(wire, gate, 512.);
        } else {
            b.resistor(clk, gate, 1024.);
        }
        b.capacitor(gate, GROUND, PERIOD / (128. * 1024.));
        b.resistor(vdd, out, 1024.);
        b.capacitor(out, GROUND, PERIOD / (128. * 1024.));
        let mut mos = Mos1::level1(MosType::Nmos, [out, gate, GROUND, GROUND]);
        mos.vth = 0.4;
        mos.kp = 0.008;
        b.mos1(mos);
        b.build()
    }

    fn inverter(steps: usize) -> Result<Simulator> {
        Simulator::new(inverter_circuit(false)?, fixed(steps), vec![], true)
    }

    fn clocked_inverter(mut config: Config) -> Result<Simulator> {
        let mut c = inverter_circuit(true)?;
        config.step_ladder = true;
        if config.reduced_newton {
            config.reduced_step_control = true;
            c.set_reduced_preset(Some(if config.method == Method::SpiceTrap {
                if config.adaptive {
                    config.errpreset = ErrPreset::Liberal;
                    config.rtol = 2.5e-4;
                }
                ReducedPreset::Mx {
                    reference_max_step: 4. * config.max_step,
                }
            } else {
                ReducedPreset::Ax
            }));
        }
        let guard = SsE2l::new(
            c.node("out").unwrap(),
            Threshold::Absolute {
                low: 0.4,
                high: 0.8,
            },
            3,
            5,
            AmsDriverHandle {
                net: AmsSignalId(1),
                ordinal: 2,
            },
        );
        Simulator::new(c, config, vec![guard], true)
    }

    fn rc_bias(resistance: f64, tau: f64) -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        let [bias, reference] = ["bias", "ref"].map(|s| b.node(s));
        b.voltage(reference, GROUND, Source::Dc(0.5));
        b.resistor(reference, bias, resistance);
        b.capacitor(bias, GROUND, tau / resistance);
        b
    }

    fn bias() -> Result<Simulator> {
        Simulator::new(
            rc_bias(1024., 5. * PERIOD).build()?,
            fixed(32),
            vec![],
            true,
        )
    }

    fn integrator() -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        let v = b.node("floating");
        b.capacitor(v, GROUND, 8. * PERIOD / 1024.);
        b.current(GROUND, v, Source::Dc(1. / 1024.));
        Simulator::new(b.build()?, fixed(32), vec![], false)
    }

    fn check_reference(
        windows: &[ClockWindow],
        sim: &Simulator,
        mut reference: Simulator,
    ) -> Result<()> {
        let stop = windows.last().unwrap().end;
        let mut peak = 0_f64;
        for w in windows {
            assert_eq!(w.start.to_bits(), reference.time.to_bits());
            let mut crossings = w.crossings.iter();
            let limit = if reference.config.adaptive {
                w.end
            } else {
                stop
            };
            for (time, x) in &w.samples {
                let (step, events) = reference.step(limit)?;
                for event in events {
                    let crossing = crossings.next().expect("missing crossing");
                    assert!(same_crossing(&event, crossing), "{event:?} vs {crossing:?}");
                }
                assert_eq!(time.to_bits(), step.end.to_bits());
                for (a, b) in x.iter().zip(reference.x.iter()) {
                    peak = peak.max((a - b).abs());
                }
                assert!(
                    same_stamp(x, &reference.x),
                    "at t={time}, peak error {peak}"
                );
                reference.recycle_step(step);
            }
            assert!(crossings.next().is_none());
            assert_eq!(w.end.to_bits(), reference.time.to_bits());
        }
        assert!(peak < 1e-5);
        assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
        assert_eq!(sim.stats.accepted, reference.stats.accepted);
        assert_eq!(sim.stats.rejected, reference.stats.rejected);
        assert!(same_stamp(
            sim.accepted_charge(),
            reference.accepted_charge()
        ));
        assert!(same_stamp(sim.accepted_qdot(), reference.accepted_qdot()));
        Ok(())
    }

    #[test]
    fn charge_windows_exclude_warmup_and_replay_gear_from_the_live_prefix() -> Result<()> {
        for method in [Method::TrBdf2, Method::Gear2] {
            let mut sim = inverter(256)?;
            sim.config.method = method;
            let windows = run_clock_windows(&mut sim, plan(5, 4))?;
            assert!(windows[1..].iter().all(|w| w.seam == Seam::Certified));
            let mut reference = inverter(256)?;
            reference.config.method = method;
            reference.advance(5. * PERIOD)?;
            assert_eq!(sim.source_charge_ledger(), reference.source_charge_ledger());
        }
        Ok(())
    }

    #[test]
    fn fast_rc_inverter_certifies_every_seam_and_matches_monolithic() -> Result<()> {
        let mut sim = inverter(256)?;
        let out = sim.circuit.node("out").unwrap().0;
        let windows = run_clock_windows(&mut sim, plan(16, 8))?;
        assert_eq!(windows.len(), 16);
        assert_eq!(windows[0].seam, Seam::Initial);
        for w in &windows {
            if w.start > 0. {
                assert_eq!(w.seam, Seam::Certified, "start = {}", w.start);
            }
            assert!(w.samples.iter().any(|(_, x)| x[out] < 0.3));
            assert!(w.samples.iter().any(|(_, x)| x[out] > 1.1));
        }
        check_reference(&windows, &sim, inverter(256)?)?;
        let mut reference = inverter(256)?;
        reference.advance(17. * PERIOD)?;
        sim.advance(17. * PERIOD)?;
        assert_eq!(sim.trajectory_hash, reference.trajectory_hash);
        Ok(())
    }

    #[test]
    fn clocked_newton_samples_and_crossings_match_at_every_worker_count() -> Result<()> {
        let schur = Backend::Schur {
            border: vec![inverter_circuit(true)?.node("gate").unwrap().0],
            num_workers: 1,
        };
        for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
            for (backend, reduced_newton, chord_depth, adaptive) in [
                (Backend::Sparse, true, 3, true),
                (Backend::Sparse, false, 3, false),
                (schur.clone(), true, 3, false),
                (Backend::Auto, true, 1, false),
            ] {
                let make = || {
                    clocked_inverter(Config {
                        method,
                        backend: backend.clone(),
                        chord_depth,
                        reduced_newton,
                        adaptive,
                        ..fixed(256)
                    })
                };
                for workers in [1, 2, 4, 8] {
                    let mut sim = make()?;
                    let windows = run_clock_windows(&mut sim, plan(9, workers))?;
                    assert_eq!(windows.len(), 9);
                    for (i, w) in windows.iter().enumerate() {
                        assert_eq!(
                            w.seam,
                            if i == 0 { Seam::Initial } else { Seam::Certified },
                            "{method:?} {backend:?} depth={chord_depth} workers={workers} period={i}"
                        );
                        assert_eq!(w.crossings.len(), 2);
                    }
                    if reduced_newton && !matches!(backend, Backend::Schur { .. }) {
                        let timing = sim.circuit.newton_timing();
                        assert_eq!(timing.condensed_rows, 1);
                        assert!(timing.chord_solves > 0);
                    }
                    check_reference(&windows, &sim, make()?)?;
                }
            }
        }
        Ok(())
    }

    #[test]
    fn moving_clock_seams_reject_cold_chords_without_cooling_the_prefix() -> Result<()> {
        // Cut the clock during recovery from the rising edge. At these
        // offsets the cold and warm starts have identical accepted state
        // but the active solutions separate, sometimes several steps later.
        for (method, reduced_newton, offset) in [
            (Method::SpiceTrap, true, 44),
            (Method::Gear2, true, 43),
            (Method::TrBdf2, true, 42),
            (Method::SpiceTrap, false, 35),
            (Method::Gear2, false, 37),
            (Method::TrBdf2, false, 34),
        ] {
            let make = || -> Result<_> {
                let mut sim = clocked_inverter(Config {
                    method,
                    backend: Backend::Sparse,
                    chord_depth: 3,
                    reduced_newton,
                    ..fixed(256)
                })?;
                sim.advance(f64::from(offset) * PERIOD / 256.)?;
                Ok(sim)
            };
            for (dither_v, reason) in [
                (0.002, Rejection::Nominal),
                (f64::MIN_POSITIVE, Rejection::Excitation),
            ] {
                let mut sim = make()?;
                // Exercise both the commit-time read and preparation of
                // the root with a nonempty cross-step tangent.
                sim.window_checkpoint()?;
                let windows = run_clock_windows(
                    &mut sim,
                    WindowConfig {
                        dither_v,
                        ..plan(4, 4)
                    },
                )?;
                for w in &windows[1..] {
                    assert_eq!(w.seam, Seam::Sequential(reason), "{method:?} at {offset}");
                }
                check_reference(&windows, &sim, make()?)?;
            }
        }
        Ok(())
    }

    #[test]
    fn certified_end_keeps_its_chord_for_a_rejected_successor_or_live_step() -> Result<()> {
        // The second stop is 44 ticks into a source period. The start of
        // this window is restartable, but its end is chord-sensitive.
        let period = 278. * PERIOD / 256.;
        let make = || {
            clocked_inverter(Config {
                method: Method::SpiceTrap,
                backend: Backend::Sparse,
                chord_depth: 3,
                reduced_newton: true,
                ..fixed(256)
            })
        };
        for periods in [2, 3] {
            let mut sim = make()?;
            let windows = run_clock_windows(
                &mut sim,
                WindowConfig {
                    period,
                    ..plan(periods, 2)
                },
            )?;
            assert_eq!(windows[1].seam, Seam::Certified);
            if periods == 3 {
                assert_eq!(windows[2].seam, Seam::Sequential(Rejection::Nominal));
            }
            check_reference(&windows, &sim, make()?)?;
            let mut reference = make()?;
            reference.advance(4. * period)?;
            sim.advance(4. * period)?;
            assert_eq!(sim.trajectory_digest(), reference.trajectory_digest());
        }
        Ok(())
    }

    #[test]
    fn equal_nominal_bias_hides_a_five_period_decap() -> Result<()> {
        let mut sim = bias()?;
        let row = sim.circuit.node("bias").unwrap().0;
        let mut nominal = bias()?;
        let initial = nominal.voltage(Node(row));
        nominal.advance(PERIOD)?;
        assert!((nominal.x[row] - initial).abs() < 1e-12);
        let mut probe = bias()?;
        probe.jump_from(&perturbed_seed(&probe, &[row], 1, 0.002)?)?;
        let d = probe.x[row] - initial;
        probe.advance(PERIOD)?;
        let gain = (probe.x[row] - nominal.x[row]) / d;
        assert!((gain - (-0.2_f64).exp()).abs() < 1e-5, "gain = {gain}");
        let windows = run_clock_windows(&mut sim, plan(12, 4))?;
        for w in &windows[1..] {
            assert_eq!(w.seam, Seam::Sequential(Rejection::Mismatch(row)));
        }
        check_reference(&windows, &sim, bias()?)
    }

    #[test]
    fn floating_integrator_replays_from_the_last_real_endpoint() -> Result<()> {
        let mut sim = integrator()?;
        let windows = run_clock_windows(&mut sim, plan(12, 8))?;
        for (i, w) in windows.iter().enumerate().skip(1) {
            assert_eq!(w.seam, Seam::Sequential(Rejection::Mismatch(0)));
            let v = w.samples.last().unwrap().1[0];
            assert!((v - (i + 1) as f64 / 8.).abs() < 1e-10);
        }
        check_reference(&windows, &sim, integrator()?)
    }

    #[test]
    fn indexed_workers_preserve_every_sample_bit_and_replay_decision() -> Result<()> {
        for make in [|| inverter(128), integrator] {
            let mut reference = make()?;
            let one = run_clock_windows(&mut reference, plan(21, 1))?;
            for count in [4, 8, 20] {
                let mut sim = make()?;
                sim.config.osdi_workers = count;
                sim.circuit.set_osdi_workers(count);
                let many = run_clock_windows(&mut sim, plan(21, count))?;
                assert_eq!(sim.config.osdi_workers, count);
                assert_eq!(reference.trajectory_hash, sim.trajectory_hash);
                assert_eq!(one.len(), many.len());
                for (a, b) in one.iter().zip(&many) {
                    assert_eq!(a.seam, b.seam);
                    assert_eq!(a.samples.len(), b.samples.len());
                    for ((ta, xa), (tb, xb)) in a.samples.iter().zip(&b.samples) {
                        assert_eq!(ta.to_bits(), tb.to_bits());
                        assert!(same_stamp(xa, xb));
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn restart_checks_hidden_switch_and_controller_state() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let x = b.node("store");
        b.resistor(x, GROUND, 1024.);
        b.capacitor(x, GROUND, PERIOD / 1024.);
        b.switch(Switch {
            p: x,
            n: GROUND,
            control: None,
            ron: 1.,
            roff: 1e9,
            threshold: 0.5,
            hysteresis: 0.1,
            on: false,
        });
        let circuit = b.build()?;
        let mut a = Simulator::new(circuit.worker_clone()?, fixed(64), vec![], true)?;
        a.advance(PERIOD)?;
        let saved = a.window_checkpoint()?;
        a.circuit.switch_mut(0).on = true;
        let flipped = a.checkpoint(&[])?;
        assert!(same_stamp(saved.x(), flipped.x()));
        assert!(!saved.same_window_history(&flipped));
        let gear = |short_tail| -> Result<_> {
            let mut sim = Simulator::new(
                circuit.worker_clone()?,
                Config {
                    method: Method::Gear2,
                    ..fixed(32)
                },
                vec![],
                true,
            )?;
            if short_tail {
                sim.advance(PERIOD - PERIOD / 64.)?;
            }
            sim.advance(PERIOD)?;
            sim.window_checkpoint()
        };
        let (a, b) = (gear(false)?, gear(true)?);
        assert_eq!(a.static_params_hash(), b.static_params_hash());
        assert!(same_stamp(a.x(), b.x()));
        assert!(!a.same_window_history(&b));
        Ok(())
    }

    #[test]
    fn pinned_storage_guard_memory_and_one_ulp_nominal_difference() -> Result<()> {
        let mut b = rc_bias(1024., PERIOD / 128.);
        let [x, pin] = ["bias", "ref"].map(|s| b.node(s));
        b.capacitor(pin, GROUND, 1e-12);
        let guard = SsE2l::new(
            x,
            Threshold::Absolute {
                low: 0.4,
                high: 0.6,
            },
            0,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        );
        let mut sim = Simulator::new(b.build()?, fixed(64), vec![guard], true)?;
        let tol = Tolerances::new(&sim).unwrap();
        assert_eq!(tol.storage, [x.0]);
        sim.advance(PERIOD)?;
        let saved = sim.window_checkpoint()?;
        let spent = vec![[Budget::EMPTY; 3]; sim.x.len()];
        let mut perturbed = sim.disk_replay(sim.snapshot()?.as_ref())?;
        Arc::make_mut(&mut perturbed.x)[x.0] = sim.x[x.0].next_up();
        let adjacent = perturbed.checkpoint(&[])?;
        assert_eq!(
            verify(&saved, &adjacent, &saved, &tol, &spent, &mut vec![]).unwrap_err(),
            Rejection::Nominal
        );
        sim.guards[0].initialize(&vec![1.; sim.x.len()]);
        let changed = sim.window_checkpoint()?;
        assert!(same_stamp(saved.x(), changed.x()));
        assert_eq!(
            verify(&saved, &saved, &changed, &tol, &spent, &mut vec![]).unwrap_err(),
            Rejection::History
        );
        Ok(())
    }

    #[test]
    fn dither_can_flip_a_latch_even_when_all_voltages_recover() -> Result<()> {
        let make = || {
            let mut b = rc_bias(1024., PERIOD / 128.);
            let control = b.node("bias");
            let contact = b.node("contact");
            b.resistor(contact, GROUND, 1024.);
            b.switch(Switch {
                p: contact,
                n: GROUND,
                control: Some((control, GROUND)),
                ron: 1.,
                roff: 1e9,
                threshold: 0.5,
                hysteresis: 0.0005,
                on: false,
            });
            Simulator::new(b.build()?, fixed(64), vec![], true)
        };
        let mut sim = make()?;
        let windows = run_clock_windows(&mut sim, plan(9, 4))?;
        for (i, w) in windows.iter().enumerate().skip(1) {
            let expected = if i % 2 == 0 {
                Seam::Sequential(Rejection::History)
            } else {
                Seam::Certified
            };
            assert_eq!(w.seam, expected, "window {i}");
        }
        assert!(!sim.circuit.switches[0].on);
        check_reference(&windows, &sim, make()?)
    }

    #[test]
    fn native_limiter_replays_on_the_destination_arena() -> Result<()> {
        let make = |config| {
            let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
            let [bias, pin] = ["bias", "pin"].map(|s| b.node(s));
            b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
            b.voltage(pin, GROUND, Source::Dc(0.001));
            b.resistor(pin, bias, 1024.);
            b.capacitor(bias, GROUND, PERIOD / (128. * 1024.));
            Simulator::new(b.build()?, config, vec![], true)
        };
        let reduced = Config {
            reduced_newton: true,
            chord_depth: 3,
            method: Method::Gear2,
            backend: Backend::Sparse,
            ..fixed(64)
        };
        let schur = Config {
            backend: Backend::Schur {
                border: vec![1],
                num_workers: 1,
            },
            ..reduced.clone()
        };
        for config in [fixed(64), reduced, schur] {
            let mut sim = make(config.clone())?;
            assert!(sim.checkpoint(&[]).is_err());
            let windows = run_clock_windows(&mut sim, plan(5, 4))?;
            for window in &windows[1..] {
                assert_eq!(window.seam, Seam::Certified);
            }
            assert_eq!(sim.accepted_osdi_states(0), Some([0.001].as_slice()));
            check_reference(&windows, &sim, make(config)?)?;
        }
        Ok(())
    }

    #[test]
    fn subthreshold_limiter_difference_still_rejects() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let pin = b.node("pin");
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
        // The mock has unit conductance at this bias and saves V(pin).
        b.current(GROUND, pin, Source::Dc(0.001));
        b.capacitor(pin, GROUND, PERIOD / 26.);
        let mut sim = Simulator::new(b.build()?, fixed(64), vec![], true)?;
        let mut probe = sim.disk_replay(sim.snapshot()?.as_ref())?;
        probe.jump_from(&perturbed_seed(&probe, &[pin.0], 1, 0.002)?)?;
        probe.advance(PERIOD)?;
        let windows = run_clock_windows(&mut sim, plan(2, 1))?;
        let delta = (windows[0].samples.last().unwrap().1[pin.0] - probe.voltage(pin)).abs();
        assert!(delta > 0. && delta < 1e-10, "delta = {delta}");
        assert_eq!(windows[1].seam, Seam::Sequential(Rejection::History));
        Ok(())
    }

    #[test]
    fn accumulated_probes_stay_live_across_nonzero_clock_origins() -> Result<()> {
        let make = || -> Result<_> {
            let mut sim = inverter(128)?;
            let out = sim.circuit.node("out").unwrap();
            sim.current_probes
                .push(crate::CurrentProbe::new(out, GROUND, 0.001));
            sim.advance(2. * PERIOD)?;
            Ok(sim)
        };
        let mut sim = make()?;
        let mut reference = make()?;
        let windows = run_clock_windows(&mut sim, plan(4, 4))?;
        assert!(windows[1..]
            .iter()
            .all(|w| w.seam == Seam::Sequential(Rejection::Unsupported)));
        reference.advance(6. * PERIOD)?;
        assert_eq!(
            sim.current_probes[0].charge.to_bits(),
            reference.current_probes[0].charge.to_bits()
        );
        assert_eq!(sim.trajectory_hash, reference.trajectory_hash);
        Ok(())
    }

    #[test]
    fn long_run_rejects_small_residuals_once_the_sum_is_spent() -> Result<()> {
        // A 6.5-time-constant warm-up leaves about 0.05 tolerance per
        // seam. High R keeps the associated current below its own floor.
        let make = || {
            Simulator::new(
                rc_bias(1_073_741_824., PERIOD / 6.5).build()?,
                fixed(32),
                vec![],
                true,
            )
        };
        let mut sim = make()?;
        let windows = run_clock_windows(&mut sim, plan(257, 8))?;
        assert_eq!(windows[1].seam, Seam::Certified);
        let first = windows
            .iter()
            .position(|w| matches!(w.seam, Seam::Sequential(Rejection::Drift(0))));
        assert!(
            first.is_some_and(|i| (10..40).contains(&i)),
            "first exhausted seam {first:?}"
        );
        assert!(matches!(
            windows[256].seam,
            Seam::Sequential(Rejection::Drift(0))
        ));
        check_reference(&windows, &sim, make()?)
    }

    #[test]
    fn coherent_and_alternating_subthreshold_drift_exhaust_the_same_budget() {
        for flip in [false, true] {
            let mut budget = Budget::EMPTY;
            for i in 0..200 {
                let change = if flip && i % 2 == 0 {
                    -0.00499
                } else {
                    0.00499
                };
                budget.charge(0, change, 1.).unwrap();
            }
            assert_eq!(budget.charge(0, 0.00499, 1.), Err(Rejection::Drift(0)));
        }
        for (delta, scale) in [(0.101, 1.), (f64::NAN, 1.), (0., f64::INFINITY)] {
            let mut budget = Budget::EMPTY;
            assert_eq!(budget.charge(2, delta, scale), Err(Rejection::Mismatch(2)));
        }
    }

    #[test]
    fn unresolvable_charge_skips_the_whole_speculative_sweep() -> Result<()> {
        let make = || {
            let mut b = rc_bias(1024., PERIOD / 128.);
            let row = b.node("bias");
            b.charge_atol(row, 1e-12);
            Simulator::new(b.build()?, fixed(64), vec![], true)
        };
        let mut sim = make()?;
        let run = run_parareal_windows(&mut sim, plan(8, 20))?;
        assert!(run.fine_sweeps.is_empty());
        assert!(run.windows[1..]
            .iter()
            .all(|w| w.seam == Seam::Sequential(Rejection::Excitation)));
        check_reference(&run.windows, &sim, make()?)
    }

    #[test]
    fn invalid_grid_and_unresolved_dither_never_publish_speculation() -> Result<()> {
        let mut sim = bias()?;
        for cfg in [
            plan(0, 1),
            plan(1, 0),
            WindowConfig {
                period: f64::MAX,
                ..plan(2, 1)
            },
            WindowConfig {
                dither_v: f64::NAN,
                ..plan(2, 1)
            },
        ] {
            assert!(run_clock_windows(&mut sim, cfg).is_err());
            assert_eq!(sim.time, 0.);
        }
        let windows = run_clock_windows(
            &mut sim,
            WindowConfig {
                dither_v: f64::MIN_POSITIVE,
                ..plan(3, 2)
            },
        )?;
        assert_eq!(windows[1].seam, Seam::Sequential(Rejection::Excitation));
        check_reference(&windows, &sim, bias()?)
    }

    #[test]
    #[ignore = "release timing on an idle host"]
    fn reduced_inverter_window_timings() -> Result<()> {
        // Include setup, both overlaps, cold verification and ordered commit.
        // Correctness is required regardless of machine load.
        for workers in [0, 1, 4, 8] {
            let mut sim = clocked_inverter(Config {
                method: Method::TrBdf2,
                backend: Backend::Sparse,
                reduced_newton: true,
                chord_depth: 3,
                ..fixed(512)
            })?;
            let timer = Instant::now();
            let windows = if workers == 0 {
                (1..=16)
                    .map(|i| active(&mut sim, f64::from(i) * PERIOD, Seam::Initial))
                    .collect::<Result<Vec<_>>>()?
            } else {
                run_clock_windows(&mut sim, plan(16, workers))?
            };
            let elapsed = timer.elapsed();
            let certified = windows.iter().filter(|w| w.seam == Seam::Certified).count();
            assert_eq!(certified, if workers == 0 { 0 } else { 15 });
            assert_eq!(sim.stats.accepted, 8192);
            assert!(windows.iter().all(|w| w.crossings.len() == 2));
            eprintln!("workers={workers} certified={certified} elapsed={elapsed:?}");
        }
        Ok(())
    }

    #[test]
    fn inverter_window_timings() -> Result<()> {
        // Report elapsed time without making correctness depend on host load.
        for workers in [0, 1, 4, 8, 20] {
            let mut sim = inverter(512)?;
            let timer = Instant::now();
            let samples = if workers == 0 {
                active(&mut sim, 16. * PERIOD, Seam::Initial)?.samples.len()
            } else {
                let windows = run_clock_windows(&mut sim, plan(16, workers))?;
                assert!(windows[1..].iter().all(|w| w.seam == Seam::Certified));
                windows.iter().map(|w| w.samples.len()).sum()
            };
            eprintln!(
                "workers={workers} ({samples} active steps) elapsed={:?}",
                timer.elapsed()
            );
        }
        Ok(())
    }
}
