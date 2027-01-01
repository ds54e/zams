//! Accepted-grid scalar adjoints for smooth cx/ax transients.
//!
//! Adaptive runs contract all requested columns in one reverse sweep.
//! The tape retains scalar grid metadata, periodic checkpoints and a window
//! of at most B steps. After B windows, binomial replay refills free slots.
//! For fixed grids [CheckpointSchedule::new] preserves the original
//! accumulation order for bitwise compatibility with AdjointTape. A binomial
//! reverse sweep saves adjoint boundaries, then a chronological sweep
//! contracts stamps in exactly the full tape's addition order. Larger
//! intervals regenerate groups of boundaries with the same snapshot slots.
//! Only one stage factorization is live.

use super::sens::{diode_partials, Device};
use super::{Source, GROUND};
use crate::adjoint::{
    AdjointLu, AdjointPool, Measurement, Midpoint, ScopedParam, TransientParameter,
};
pub use crate::adjoint::{CrossingDirection, TransientObjective};
use crate::{
    error, voltage, Circuit, DcMismatchDerivative, DenseStep, DeviceEval, EvalPoint, LocalStamp,
    Method, Mos1, MosType, Node, ReducedPreset, Result, SimSnapshot, Simulator, GAMMA,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::{mem::size_of, ops::Range, sync::Arc};
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};
use zams_osdi::{OsdiError, ParamScope};

/// Griewank's binomial schedule over replay windows. The entry snapshot
/// counts towards the budget. For N accepted steps, aim for B >= ceil(sqrt(N))
/// so B checkpoints can cover all B-step windows without nested replay.
/// One slot works, but requires quadratic work
/// even for a single reverse sweep. For a known grid of W > B windows
/// and B slots, the reverse sweep replays t W - C(B+t,t-1) full windows,
/// with t the smallest integer satisfying C(B+t,B) >= W. Chronological
/// contraction adds a forward pass and, for W > 2B, boundary regeneration.
#[derive(Clone, Copy, Debug)]
pub struct CheckpointSchedule {
    max_checkpoints: usize,
    single_pass: bool,
}

// beta(s,t) = C(s+t,s). Stop as soon as any representable horizon fits.
fn beta(s: usize, t: usize) -> usize {
    let mut value = 1u128;
    for i in 1..=s.min(t) {
        value = value.saturating_mul(s.max(t) as u128 + i as u128) / i as u128;
        if value >= usize::MAX as u128 {
            return usize::MAX;
        }
    }
    value as usize
}

// Left subtree reuses the slot, right subtree consumes one. For an
// incomplete binomial tree fill the left to beta(s,t-1), leaving at least
// beta(s-1,t-1) for the right. This minimizes k + P(k,s) + P(n-k,s-1).
fn split(n: usize, s: usize) -> usize {
    debug_assert!(n > 1 && s > 1);
    if n <= s.saturating_add(1) {
        return 1;
    }
    // Most trees need only the second level. Avoid a horizon-wide
    // search (and repeated saturated binomial products) in that case.
    if n <= beta(s, 2) {
        return (s + 1).min(n - s);
    }
    let (mut lo, mut hi) = (2, n - 1);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if beta(s, mid) < n {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    beta(s, lo).min(n - beta(s - 1, lo))
}

// Rightmost path in the tree. A restored prefix generates a new path in
// the freed slots. No per-step action list or recursive call stack.
fn next_mark(start: usize, end: usize, width: usize, slots: usize) -> usize {
    let windows = (end - start).div_ceil(width);
    if windows <= 1 || slots <= 1 {
        end
    } else {
        start + split(windows, slots) * width
    }
}

impl CheckpointSchedule {
    pub fn new(max_checkpoints: usize) -> Result<Self> {
        if max_checkpoints == 0 {
            return Err(error("at least one checkpoint is required"));
        }
        Ok(Self {
            max_checkpoints,
            single_pass: false,
        })
    }

    /// Contract in reverse order even for fixed-step simulations. Adaptive
    /// runs always use this algorithm, including every-step recordings.
    pub fn single_sweep(max_checkpoints: usize) -> Result<Self> {
        Ok(Self {
            single_pass: true,
            ..Self::new(max_checkpoints)?
        })
    }

    pub fn max_checkpoints(self) -> usize {
        self.max_checkpoints
    }

    fn forward(
        self,
        sim: &mut Simulator,
        stop: f64,
        objective: &mut Measurement,
        trace: &mut TralTrace,
    ) -> Result<Forward> {
        let circuit = sim.circuit.clone();
        let budget = self.max_checkpoints;
        // A breakpoint, shortened step or retry can invalidate this hint.
        // Always schedule replay against the actual accepted count.
        let h = sim.config.initial_step.min(sim.config.max_step);
        let hint = (((stop - sim.time) / h).ceil() as usize).max(1);
        let width = if self.single_pass {
            budget
        } else {
            hint.div_ceil(budget).clamp(1, budget)
        };
        let mut marks: Vec<Mark> = Vec::new();
        let mut peak = 0;
        let mut frames = Vec::new();
        let mut grid = Vec::new();
        let mut prior = [None; 2];
        let mut next = 0;
        while sim.time < stop {
            let index = grid.len();
            if self.single_pass && index == budget {
                marks.truncate(1);
            } else if index == budget {
                // The full tape no longer fits. Keep only the planned path.
                let mut slots = budget;
                marks.retain(|m| {
                    if m.index != next || m.index >= hint {
                        return false;
                    }
                    next = next_mark(m.index, hint, width, slots);
                    slots -= 1;
                    true
                });
            }
            let periodic = if self.single_pass {
                index.is_multiple_of(budget)
            } else {
                index == next && index < hint
            };
            if (!trace.from_entry || index == 0)
                && (index < budget || (periodic && marks.len() < budget))
            {
                marks.push(Mark {
                    index,
                    origins: trace.origins.clone(),
                    state: sim.snapshot()?,
                    prior,
                });
                peak = peak.max(marks.len());
                if index >= budget && !self.single_pass {
                    next = next_mark(index, hint, width, budget - marks.len() + 1);
                }
            }
            // Retire the previous window before constructing any new frame.
            if index.is_multiple_of(budget) {
                frames.clear();
            }
            let (frame, record) = Frame::advance(sim, stop, &mut prior, trace)?;
            grid.push(record);
            objective.observe_step(sim, &frame.step, frame.previous.as_ref().map(|p| p.0))?;
            // Keep the final window for a binomial sweep, even if a
            // source breakpoint changes the predicted last step.
            frames.push(frame);
            if !circuit.same_devices(&sim.circuit) {
                return Err(error("switch jump inside checkpointed adjoint interval"));
            }
        }
        let index = grid.len();
        if self.single_pass && index.div_ceil(budget) > budget {
            // Periodic marks cover only a prefix. Reclaim their slots for
            // binomial splits over the actual horizon.
            marks.truncate(1);
        } else if index > budget && !self.single_pass {
            let actual_width = index.div_ceil(budget).min(budget);
            // A partial last window has the same tree as a full one.
            if width != actual_width || index.div_ceil(width) != hint.div_ceil(width) {
                marks.truncate(1);
            }
            if index.div_ceil(budget) <= budget {
                // All window starts fit. Replay each exactly once in
                // each direction, as in the original two-pass schedule.
                frames.clear();
            }
        }
        Ok(Forward {
            grid,
            peak,
            marks,
            frames,
            prior,
        })
    }
}

struct Forward {
    grid: Vec<AcceptedStep>,
    peak: usize,
    marks: Vec<Mark>,
    frames: Vec<Frame>,
    prior: [Option<f64>; 2],
}

struct Mark {
    origins: Origins,
    index: usize,
    state: Arc<SimSnapshot>,
    // The two previous accepted times seed even Gear's older parent
    // before the first history term is added, including across restores.
    prior: [Option<f64>; 2],
}

/// Scalar replay metadata. No state vectors or numeric factors are stored here.
#[derive(Debug)]
pub struct AcceptedStep {
    pub start: f64,
    pub end: f64,
    pub dt: f64,
    pub method: Method,
    pub order: u8,
    pub breakpoint: bool,
    pub events: Vec<crate::Crossing>,
    digest: u64,
    tral_path: u64,
}

impl AcceptedStep {
    fn verify(&self, other: &Self) -> Result<()> {
        if self.start != other.start
            || self.end != other.end
            || self.method != other.method
            || self.breakpoint != other.breakpoint
            || self.digest != other.digest
            || self.tral_path != other.tral_path
            || self.events.len() != other.events.len()
            || self.events.iter().zip(&other.events).any(|(a, b)| {
                (a.time.to_bits(), a.part, a.slot, a.driver, a.value)
                    != (b.time.to_bits(), b.part, b.slot, b.driver, b.value)
            })
        {
            return Err(error(format!(
                "checkpoint replay diverged at t={}",
                self.end
            )));
        }
        Ok(())
    }
}

/// Scalar result and high-water marks for this invocation.
#[derive(Debug)]
pub struct CheckpointSensitivity {
    /// Objective value in volts, volt-seconds (integral) or seconds (crossing).
    pub voltage: f64,
    /// Nominal values and signed objective derivatives in request order.
    pub gradients: Vec<DcMismatchDerivative>,
    pub forward_steps: usize,
    configured_method: Method,
    tral: Option<crate::TralConfig>,
    adaptive: bool,
    /// Chronological schedule, including any method changes on retries.
    pub grid: Vec<AcceptedStep>,
    /// Implicit transient stages visited by the backward sweep.
    pub reverse_stages: usize,
    pub replayed_steps: usize,
    pub peak_checkpoints: usize,
    /// Maximum steps retained in a single forward or replay window.
    pub peak_buffered_steps: usize,
    /// Maximum steps buffered during replay alone. Zero for a full tape.
    pub peak_replay_window: usize,
    /// Upper bound on the logical payload of the buffered steps and stage
    /// weights. Shared state vectors are counted separately for each use.
    pub window_bytes: usize,
    /// Peak logical bytes for snapshot headers and their x, q, qdot vectors.
    /// Counts shared vectors in full. Excludes device-private data, controller
    /// history, allocator overhead and temporary linear solver workspaces.
    pub checkpoint_bytes: usize,
    /// Maximum number of stored adjoint boundaries, including nested splits.
    /// Each stores two right-hand sides and two pairs of F/Q weights per row.
    pub peak_boundaries: usize,
    /// Upper bound on the logical payload of saved boundary vectors and
    /// outstanding TRAL anchor contributions, excluding allocator overhead.
    pub boundary_bytes: usize,
}

impl CheckpointSensitivity {
    pub(super) fn storage(sim: &Simulator, buffered: usize, peak: usize) -> (Self, usize) {
        let state_bytes = size_of_val(sim.x.as_ref());
        // At most two implicit samples per step and one outstanding anchor
        // per device per saved boundary. A certified sample also retains the
        // stage's two solve weights separately from native history.
        let mut stage_bytes = 0;
        let mut anchor_bytes = 0;
        if let Some(config) = sim.circuit.tral {
            for layout in sim.circuit.core.layouts.iter() {
                let rows = layout.rows().len();
                stage_bytes += size_of::<Latent>()
                    + 2 * rows * size_of::<f64>()
                    + layout.entries().count() * size_of::<AffineTerm>();
                anchor_bytes += size_of::<usize>() + rows * size_of::<(usize, f64)>();
            }
            if config.certify {
                stage_bytes += 2 * state_bytes;
            }
        }
        let result = Self {
            voltage: 0.,
            gradients: Vec::new(),
            forward_steps: 0,
            configured_method: sim.config.method,
            tral: sim.circuit.tral,
            adaptive: sim.config.adaptive,
            grid: Vec::new(),
            reverse_stages: 0,
            replayed_steps: 0,
            peak_checkpoints: peak,
            // Later windows never exceed the first window. A frame holds up
            // to four states (older, left, stage, end). Each of two samples can
            // hold its state plus two weights per unknown.
            peak_buffered_steps: buffered,
            peak_replay_window: 0,
            window_bytes: buffered
                * (size_of::<Frame>() + 2 * (size_of::<Sample>() + stage_bytes) + 10 * state_bytes),
            checkpoint_bytes: peak
                * (size_of::<SimSnapshot>()
                    + state_bytes
                    + size_of_val(sim.accepted_charge())
                    + size_of_val(sim.accepted_qdot())),
            peak_boundaries: 0,
            boundary_bytes: 0,
        };
        (result, anchor_bytes)
    }

    /// Evaluate a perturbed circuit on the recorded mesh. TRAL replay
    /// requests the recorded steps through the ordinary controller and
    /// rejects changes to the mesh, stencil or affine device path.
    pub fn replay_objective(
        &self,
        mut sim: Simulator,
        objective: TransientObjective,
    ) -> Result<f64> {
        let stop = self
            .grid
            .last()
            .ok_or_else(|| error("empty frozen grid"))?
            .end;
        let mut measurement = Measurement::new(objective, sim.time, stop, sim.x.len())?;
        if sim.config.method != self.configured_method
            || sim.config.adaptive != self.adaptive
            || sim.circuit.tral != self.tral
            || sim.config.white_noise_seed.is_some()
        {
            return Err(error("incompatible frozen-grid integration configuration"));
        }
        sim.circuit.check_checkpointed_adjoint()?;
        let mut trace = TralTrace::new(&sim)?;
        if self.tral.is_none() && sim.config.tral.is_none() {
            sim.prepare_adjoint_replay()?;
        }
        for record in &self.grid {
            if sim.time != record.start
                || record.end <= record.start
                || record.dt != record.end - record.start
                || record.breakpoint != sim.circuit.is_corner(record.end)
            {
                return Err(error("incompatible frozen grid or source breakpoint"));
            }
            let prior = sim.previous_charge_sample().map(|s| s.time);
            let step = if self.tral.is_some() || sim.config.tral.is_some() {
                // A step limit at each individual endpoint synchronizes
                // TRAL every time. Keep the original stop for all steps.
                sim.set_replay_step(record.dt);
                let (step, events, tral) = trace.advance(&mut sim, stop)?;
                if step.end != record.end
                    || step.method != record.method
                    || record.tral_path != tral.path
                    || !events.is_empty()
                {
                    return Err(error(format!(
                        "TRAL replay changed the accepted path at t={}",
                        record.end
                    )));
                }
                step
            } else {
                sim.frozen_adjoint_step(record.end, record.method)?
            };
            measurement.observe_step(&sim, &step, prior)?;
        }
        measurement.value()
    }

    /// Measured scalar in the units of [TransientObjective].
    pub fn value(&self) -> f64 {
        self.voltage
    }
}

#[derive(Clone, Default)]
struct Pullback {
    rhs: Vec<f64>,
    weights: Vec<(f64, f64)>,
}

type Jacobians = (crate::linear::Matrix, crate::linear::Matrix);
// A dormant device uses L(x,a) = g(a) + J(a)(x-a), for g = (F,Q).
// Its current-state Jacobian is J(a). The two J(a) da terms cancel,
// leaving D J(a)[x-a] da by symmetry of each residual's Hessian.
// This last edge can cross arbitrarily many replay windows.
struct AffineTerm {
    row: usize,
    col: usize,
    delta: [f64; 2],
    anchor: [f64; 2],
}

struct Latent {
    instance: usize,
    age: usize,
    bias: Vec<f64>,
    displacement: Vec<f64>,
    gmin: f64,
    terms: Vec<AffineTerm>,
}

#[derive(Default)]
pub(crate) struct TralStage {
    lanes: Vec<Latent>,
    native_history: bool,
}

// Certified residual checks store native F and Q even when the candidate
// was solved with the affine law. Only that solve uses the anchor in this
// case. Separate its weights from the subsequent native history terms.
pub(crate) type NativeSample<'a> = (&'a TralStage, Option<&'a [(f64, f64)]>);

// Only outstanding anchor adjoints cross a checkpoint boundary. Each
// instance has at most one live anchor, even on a long dormant run.
#[derive(Clone, Default)]
pub(crate) struct AnchorAdjoints(BTreeMap<usize, BTreeMap<usize, f64>>);

impl AnchorAdjoints {
    pub(crate) fn apply(&mut self, step: usize, rhs: &mut [f64]) {
        if let Some(updates) = self.0.remove(&step) {
            for (col, value) in updates {
                rhs[col] += value;
            }
        }
    }
}

impl TralStage {
    pub(crate) fn is_empty(&self) -> bool {
        self.lanes.is_empty()
    }

    pub(crate) fn solve_weights(&self, lambda: &[f64], alpha: f64) -> Option<Vec<(f64, f64)>> {
        (self.native_history && !self.is_empty())
            .then(|| lambda.iter().map(|&l| (-l, -alpha * l)).collect())
    }

    pub(crate) fn patch(&self, (f, q): &mut Jacobians) {
        for lane in &self.lanes {
            for term in &lane.terms {
                f.add(term.row, term.col, term.delta[0]);
                q.add(term.row, term.col, term.delta[1]);
            }
        }
    }

    // Ordinary history has already multiplied the unlimited F/Q matrices.
    // Correct it once, after all children (including Gear's grandchild)
    // have contributed, before adding the stage's own residual weights.
    pub(crate) fn history(&self, weights: &[(f64, f64)], rhs: &mut [f64]) {
        if self.native_history {
            return;
        }
        for lane in &self.lanes {
            for term in &lane.terms {
                let (wf, wq) = weights[term.row];
                rhs[term.col] += wf * term.delta[0] + wq * term.delta[1];
            }
        }
    }

    pub(crate) fn propagate(
        &self,
        step: usize,
        weights: &[(f64, f64)],
        pending: &mut AnchorAdjoints,
    ) {
        for lane in &self.lanes {
            // An anchor from before the recording interval is fixed.
            if lane.age >= step {
                continue;
            }
            let target = pending.0.entry(step - lane.age).or_default();
            for term in &lane.terms {
                let (wf, wq) = weights[term.row];
                *target.entry(term.col).or_default() += wf * term.anchor[0] + wq * term.anchor[1];
            }
        }
    }
}

// Probe only the small device Jacobian, never a perturbed circuit solve.
// The Jacobian at the anchor alone can miss entries that are zero there
// but have nonzero slope, so visit the entire descriptor sparsity pattern.
fn local_jacobian(
    arena: &mut zams_osdi::OsdiArena,
    x: &[f64],
    t: f64,
    gmin: f64,
) -> Result<Vec<[f64; 2]>> {
    let stamp = arena
        .eval_dae_with_gmin(x, t, ANALYSIS_TRAN, gmin, true)
        .map_err(crate::native_error)?;
    if stamp.limited || stamp.jr.iter().chain(stamp.jq).any(|v| !v.is_finite()) {
        return Err(error("invalid unlimited TRAL adjoint stamp"));
    }
    Ok(stamp
        .jr
        .iter()
        .zip(stamp.jq)
        .map(|(&f, &q)| [f, q])
        .collect())
}

impl Latent {
    fn linearize(
        c: &Circuit,
        instance: usize,
        age: usize,
        a: &crate::tral::Anchor,
        t: f64,
        x: &[f64],
        arena: &mut zams_osdi::OsdiArena,
    ) -> Result<Self> {
        let layout = &c.core.layouts[instance];
        let rows = layout.rows();
        let gmin = a.gmin;
        let bias: Vec<_> = a.rows.iter().map(|r| r[0]).collect();
        let local: Vec<_> = rows.iter().map(|&i| x[i]).collect();
        let mut displacement = vec![0.; rows.len()];
        // Use the same common-mode projection as Anchor::affine.
        if !a.in_region(
            x,
            rows,
            &arena.scatter().local_is_flow,
            &mut displacement,
            true,
            f64::INFINITY,
        ) {
            return Err(error("non-finite TRAL displacement"));
        }
        let norm = |v: &[f64]| v.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut terms = Vec::new();
        let distance = norm(&displacement);
        if distance != 0. {
            let at = local_jacobian(arena, &bias, t, gmin)?;
            let native = local_jacobian(arena, &local, t, gmin)?;
            let h = f64::EPSILON.cbrt() * norm(&bias).max(0.01);
            let mut probe = |sign: f64| {
                let point: Vec<_> = bias
                    .iter()
                    .zip(&displacement)
                    .map(|(v, d)| v + sign * h * (d / distance))
                    .collect();
                local_jacobian(arena, &point, t, gmin)
            };
            let plus = probe(1.)?;
            let minus = probe(-1.)?;
            for (k, (row, col, reactive)) in layout.entries().enumerate() {
                let row = c.residual_row(row);
                if row == GROUND || col == GROUND {
                    continue;
                }
                let mut delta = [0.; 2];
                let mut anchor = [0.; 2];
                for j in 0..=usize::from(reactive) {
                    delta[j] = at[k][j] - native[k][j];
                    let (p, m) = (plus[k][j] - at[k][j], at[k][j] - minus[k][j]);
                    if (p - m).abs()
                        > 0.05 * (p.abs() + m.abs()) + 256. * f64::EPSILON * at[k][j].abs()
                    {
                        return Err(error(format!(
                            "non-smooth TRAL anchor for osdi[{instance}] at t={t}"
                        )));
                    }
                    anchor[j] = (p + m) * (0.5 * distance / h);
                }
                if delta != [0.; 2] || anchor != [0.; 2] {
                    terms.push(AffineTerm {
                        row: row.0,
                        col: col.0,
                        delta,
                        anchor,
                    });
                }
            }
        }
        Ok(Self {
            instance,
            age,
            bias,
            displacement,
            gmin,
            terms,
        })
    }
}

#[derive(Default)]
pub(crate) struct TralStep {
    pub(crate) middle: TralStage,
    pub(crate) end: TralStage,
    path: u64,
}

// Save only the local anchor coordinates, never a full state per device.
// A mark restores these alongside the simulator's immutable TRAL image.
#[derive(Clone, Default)]
struct Origins(Vec<Option<(usize, Arc<[f64]>)>>);

pub(crate) struct TralTrace {
    origins: Origins,
    arenas: Vec<zams_osdi::OsdiArena>,
    exclusive_row: Vec<bool>,
    // Replay the complete evolution of native anchors and Newton history.
    // For these configurations preserve the live controller and reconstruct
    // each reverse window from the entry checkpoint.
    from_entry: bool,
}

impl TralTrace {
    pub(crate) fn new(sim: &Simulator) -> Result<Self> {
        let c = &sim.circuit;
        // The entry sample assumes native F/Q history. Even a synchronized
        // first step can consume affine history without another latent hit.
        if sim.time > 0. && c.tral.is_some_and(|cfg| !cfg.certify) && sim.has_latent_tral_anchor() {
            return Err(error(
                "adjoint cannot start with a latent TRAL anchor from before the interval",
            ));
        }
        let mut arenas = Vec::new();
        let mut exclusive_row = Vec::new();
        if c.tral_enabled() {
            for (recipe, _) in c.core.recipes.iter() {
                arenas.push(recipe.build()?);
            }
            // An unshared representative identifies a wake even on a
            // shared supply. Count after wire elimination, as active_tral_rows
            // does, and ignore ground and repeated pins of the same device.
            let mut owners = vec![None; sim.x.len()];
            for (i, layout) in c.core.layouts.iter().enumerate() {
                for &pin in layout.rows() {
                    let row = c.residual_row(Node(pin));
                    if row != GROUND {
                        let owner = owners[row.0].get_or_insert(i);
                        if *owner != i {
                            *owner = usize::MAX;
                        }
                    }
                }
            }
            exclusive_row.resize(arenas.len(), false);
            for i in owners.into_iter().flatten().filter(|&i| i != usize::MAX) {
                exclusive_row[i] = true;
            }
        }
        Ok(Self {
            origins: Origins(vec![None; arenas.len()]),
            arenas,
            exclusive_row,
            from_entry: (c.tral_enabled() || sim.config.tral.is_some())
                && sim.needs_window_replay(),
        })
    }

    pub(crate) fn advance(
        &mut self,
        sim: &mut Simulator,
        stop: f64,
    ) -> Result<(DenseStep, Vec<crate::Crossing>, TralStep)> {
        let before = sim.circuit.tral_enabled().then(|| sim.tral_arena_stats());
        let rejected = sim.stats.rejected;
        let (step, events) = sim.step(stop)?;
        let mut tral = TralStep::default();
        let c = &sim.circuit;
        let Some((before, config)) = before.zip(c.tral) else {
            return Ok((step, events, tral));
        };
        tral.middle.native_history = config.certify;
        tral.end.native_history = config.certify;
        let active = sim.active_tral_rows();
        let radius = if c.reduced_newton {
            config.rho_v
        } else {
            config.full_radius(sim.config.rtol.min(c.newton_tolerances()[0]))
        };
        let mid = step.method == Method::TrBdf2
            || step.method == Method::Trapezoidal
            || (step.method == Method::BackwardEuler && !sim.linear_midpoint(&step));
        let tm = step.start + step.middle * (step.end - step.start);
        let mut path = crate::FNV_OFFSET;
        for (i, (old, new)) in before.iter().zip(sim.tral_arena_stats()).enumerate() {
            let layout = &c.core.layouts[i];
            let rows = layout.rows();
            let origin = &mut self.origins.0[i];
            let hit = new.latent_hits > old.latent_hits;
            let native = new.active_evals > old.active_evals;
            let mut age = 0;
            // Landing on the requested stop forces a native trial even
            // when earlier, rejected attempts used affine stamps.
            if hit && step.end != stop {
                let (prior, bias) = origin.as_ref().ok_or_else(|| {
                    error(format!("missing pre-interval TRAL anchor for osdi[{i}]"))
                })?;
                let arena = &mut self.arenas[i];
                let gauge = crate::tral::Gauge::new(
                    &arena.purity_report().gauge_slots,
                    layout.local_names(),
                );
                let slots: Vec<_> = arena
                    .scatter()
                    .active_jacobian_indices()
                    .map(|k| (k, k))
                    .collect();
                let stamp = arena
                    .eval_dae_with_gmin(bias, step.start, ANALYSIS_TRAN, c.core.gmin, true)
                    .map_err(crate::native_error)?;
                let anchor = crate::tral::Anchor::capture(
                    bias,
                    gauge.as_ref(),
                    &slots,
                    &[],
                    &stamp,
                    0,
                    c.core.gmin,
                );
                let inside = |x: &[f64], r| {
                    anchor.in_region(x, rows, &arena.scatter().local_is_flow, &mut [], false, r)
                };
                let check = |x: &[f64]| -> Result<bool> {
                    let slack = 64. * f64::EPSILON * radius.max(1.);
                    let near = inside(x, radius + slack);
                    if near && (radius <= slack || !inside(x, radius - slack)) {
                        return Err(error(format!(
                            "grazing TRAL trust radius at t={} for osdi[{i}]",
                            step.end
                        )));
                    }
                    Ok(near)
                };
                let middle_inside = mid && check(&step.stage)?;
                let end_inside = check(&step.last)?;
                // Native work also counts time probes, retries, and certified
                // residuals. Every non-ground row of an active instance must
                // appear in the accepted active set. A shared rail alone
                // cannot identify which of its incident devices woke.
                let possibly_active = rows
                    .iter()
                    .map(|&r| c.residual_row(Node(r)))
                    .filter(|&r| r != GROUND)
                    .all(|r| active.binary_search(&r).is_ok());
                if native
                    && ((sim.stats.rejected != rejected && active.is_empty())
                        || (c.reduced_newton && !config.certify && end_inside))
                {
                    return Err(error(format!(
                        "ambiguous TRAL residual after retry or reduced refresh at t={} for osdi[{i}]",
                        step.end
                    )));
                }
                if !native || !possibly_active {
                    if !end_inside
                        || (mid && !middle_inside)
                        || *prior >= config.max_latent_steps as usize
                    {
                        return Err(error(format!(
                            "inconsistent TRAL path at t={} for osdi[{i}]",
                            step.end
                        )));
                    }
                    age = prior + 1;
                    if mid {
                        tral.middle.lanes.push(Latent::linearize(
                            c,
                            i,
                            age,
                            &anchor,
                            tm,
                            &step.stage,
                            arena,
                        )?);
                    }
                    tral.end.lanes.push(Latent::linearize(
                        c, i, age, &anchor, step.end, &step.last, arena,
                    )?);
                } else if middle_inside || (end_inside && !self.exclusive_row[i]) {
                    return Err(error(format!(
                        "ambiguous TRAL wake within a step at t={} for osdi[{i}]",
                        step.end
                    )));
                }
            }
            if age == 0 {
                *origin = Some((0, rows.iter().map(|&r| step.last[r]).collect()));
            } else if let Some((prior, _)) = origin {
                *prior = age;
            }
            path = crate::fnv1a(path, &(age as u64).to_le_bytes());
        }
        tral.path = path;
        Ok((step, events, tral))
    }
}

// Reuse symbolic analysis for every topology. Numeric reuse is valid only
// when both Jacobians are constant and the integration coefficient matches
// exactly (in particular, the two stages of one passive TR-BDF2 step).
struct StageSolver {
    pool: AdjointPool,
    constant: Option<Arc<Jacobians>>,
    last: Option<(u64, Arc<AdjointLu>)>,
    // Adjacent frames in a window share the very same accepted endpoint.
    left: Option<(f64, Arc<[f64]>, Arc<Jacobians>)>,
    work: Vec<f64>,
}
impl StageSolver {
    fn new(sim: &Simulator) -> Result<Self> {
        let c = &sim.circuit;
        Ok(Self {
            pool: AdjointPool::new(sim.config.osdi_workers),
            constant: c
                .core
                .passive_rlc
                .then(|| c.transient_jacobians(sim.time, &sim.x))
                .transpose()?
                .map(Arc::new),
            last: None,
            left: None,
            work: vec![0.; sim.x.len()],
        })
    }

    fn solve(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        alpha: f64,
        rhs: &mut [f64],
        assembled: Option<&Jacobians>,
    ) -> Result<()> {
        if !alpha.is_finite() || rhs.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite checkpointed adjoint RHS or coefficient"));
        }
        // A checkpoint window must use the same pivot and transpose order
        // as AdjointTape, even when recycling the previous numeric workspace.
        let key = alpha.to_bits();
        if self.constant.is_some() {
            if let Some((_, lu)) = self.last.as_ref().filter(|(k, _)| *k == key) {
                return lu.solve_transpose(rhs, &mut self.work);
            }
        }
        let fresh;
        let (f, q) = match self.constant.as_deref().or(assembled) {
            Some(matrices) => matrices,
            None => {
                fresh = circuit.transient_jacobians(t, x)?;
                &fresh
            }
        };
        let previous = self.last.take().map(|(_, lu)| lu);
        let lu = self.pool.reuse(f, q, alpha, previous)?;
        lu.solve_transpose(rhs, &mut self.work)?;
        self.last = Some((key, lu));
        Ok(())
    }
}

impl Pullback {
    fn zero(n: usize) -> Self {
        Self {
            rhs: vec![0.; n],
            weights: vec![(0., 0.); n],
        }
    }

    // Keep the operation order of AdjointTape::reverse and ::derivatives.
    fn solve(
        &mut self,
        solver: &mut StageSolver,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        alpha: f64,
        assembled: Option<&Jacobians>,
    ) -> Result<()> {
        debug_assert_eq!(self.rhs.len(), self.weights.len());
        solver.solve(circuit, t, x, alpha, &mut self.rhs, assembled)?;
        for (&l, w) in self.rhs.iter().zip(&mut self.weights) {
            w.0 -= l;
            w.1 -= alpha * l;
            if !l.is_finite() || !w.0.is_finite() || !w.1.is_finite() {
                return Err(error("non-finite checkpointed adjoint"));
            }
        }
        Ok(())
    }

    fn history(&mut self, (f, q): &Jacobians, lambda: &[f64], charge: f64, flow: f64) {
        // A fresh history overwrites every row. Keep the explicit zero
        // operands for the same signed-zero behavior as the accumulated case.
        if self.weights.is_empty() {
            self.weights
                .extend(lambda.iter().map(|&l| (0. - flow * l, 0. + charge * l)));
        } else {
            for (w, &l) in self.weights.iter_mut().zip(lambda) {
                w.0 -= flow * l;
                w.1 += charge * l;
            }
        }
        for (i, &l) in lambda.iter().enumerate() {
            for &(j, v) in q.row(i) {
                self.rhs[j] += charge * v * l;
            }
            if flow != 0. {
                for &(j, v) in f.row(i) {
                    self.rhs[j] -= flow * v * l;
                }
            }
        }
    }
}

// Gear can send a contribution past the left endpoint of a replay window.
#[derive(Clone, Default)]
struct Boundary {
    pending: AnchorAdjoints,
    current: Pullback,
    older: Pullback,
}

// Keep only the two live RHS workspaces and the weight vectors needed
// by one contraction. No frame or state survives retirement of the window.
#[derive(Default)]
struct Tape {
    samples: Vec<Sample>,
    weights: Vec<Vec<(f64, f64)>>,
    end_rhs: Vec<f64>,
    mid_rhs: Vec<f64>,
}

impl Tape {
    fn blank(&mut self, n: usize, middle: bool) -> Pullback {
        let mut rhs = std::mem::take(if middle {
            &mut self.mid_rhs
        } else {
            &mut self.end_rhs
        });
        rhs.clear();
        rhs.resize(n, 0.);
        Pullback {
            rhs,
            weights: self.weights.pop().unwrap_or_default(),
        }
    }

    fn clear(&mut self) {
        self.weights.extend(self.samples.drain(..).map(|mut s| {
            s.weights.clear();
            s.weights
        }));
    }
}

// Move the dense stage directly out of its frame. Converting its Vec
// to an Arc would allocate and copy the state at every TR-BDF2 midpoint.
pub(super) enum SampleState {
    Dc(Arc<[f64]>),
    Endpoint(Arc<[f64]>),
    Stage(Vec<f64>),
}

impl std::ops::Deref for SampleState {
    type Target = [f64];

    fn deref(&self) -> &[f64] {
        match self {
            Self::Dc(x) | Self::Endpoint(x) => x,
            Self::Stage(x) => x,
        }
    }
}

pub(super) struct Sample {
    pub(super) tral: TralStage,
    pub(super) affine: Option<Vec<(f64, f64)>>,
    pub(super) t: f64,
    pub(super) x: SampleState,
    pub(super) ramp_start: Option<f64>,
    pub(super) weights: Vec<(f64, f64)>,
}

impl Sample {
    fn flags(&self) -> u32 {
        match self.x {
            SampleState::Dc(_) => ANALYSIS_DC | ANALYSIS_STATIC,
            _ => ANALYSIS_TRAN,
        }
    }

    fn weight(&self, row: Node) -> (f64, f64) {
        if row == GROUND {
            (0., 0.)
        } else {
            self.weights[row.0]
        }
    }

    fn pair(&self, (p, n): (Node, Node), df: f64, dq: f64) -> f64 {
        let (fp, qp) = self.weight(p);
        let (fn_, qn) = self.weight(n);
        (fp - fn_) * df + (qp - qn) * dq
    }
}

// Resolve names and prepare local stamps once, before advancing the simulator.
// Each worker owns a whole parameter, including its running sum and scratch.
// In particular, neither the rows of a stamp nor the samples in a window are
// reduced to a subtotal before being added to the preceding window.
type Contraction = dyn FnMut(&Sample, &mut f64) -> Result<()> + Send;
struct Column {
    single_stamp: bool,
    value: DcMismatchDerivative,
    add: Box<Contraction>,
}

// Group routed linear stamps once. Coupled windings can own several
// stamps, and repeated requests for a parameter share the same slice.
type LinearColumn = (f64, Arc<[super::sens::Stamp]>);
struct Catalog<'a> {
    linear: HashMap<String, Option<LinearColumn>>,
    nonlinear: HashMap<String, Option<(&'a str, &'a Device)>>,
    transistors: HashMap<String, Arc<dyn crate::device::TransistorSensitivity>>,
}
impl<'a> Catalog<'a> {
    fn new(c: &'a Circuit, params: &[TransientParameter]) -> Result<Self> {
        let requested: HashSet<_> = params
            .iter()
            .filter_map(|p| match p {
                TransientParameter::Primitive(name) => Some(name.to_ascii_lowercase()),
                TransientParameter::Osdi(_) => None,
            })
            .collect();
        let mut nonlinear = HashMap::new();
        let devices = c.core.sens_devices.iter().filter(|(name, d)| {
            if matches!(
                d,
                Device::Mos1(..) | Device::Diode { .. } | Device::FoundryDiode(_)
            ) {
                nonlinear
                    .entry(name.to_ascii_lowercase())
                    .and_modify(|v| *v = None)
                    .or_insert(Some((name.as_str(), d)));
            }
            match d {
                Device::Inductor(_) | Device::Mutual { .. } => true,
                Device::Resistor(..)
                | Device::DiodeSeries(..)
                | Device::Capacitor(_)
                | Device::Gain { .. } => requested.contains(&name.to_ascii_lowercase()),
                _ => false,
            }
        });
        let parts = c.hb_linear_partials(devices)?;
        let mut groups: Vec<Vec<_>> = parts.labels.iter().map(|_| Vec::new()).collect();
        for stamp in parts.stamps {
            groups[stamp.param].push(stamp);
        }
        let mut linear = HashMap::new();
        for ((key, value), stamps) in parts.labels.into_iter().zip(groups) {
            linear
                .entry(key.to_ascii_lowercase())
                .and_modify(|v| *v = None)
                .or_insert(Some((value, stamps.into())));
        }
        let transistors = c
            .transistors()
            .map(|(name, d)| (name.to_ascii_lowercase(), d))
            .collect();
        Ok(Self {
            linear,
            nonlinear,
            transistors,
        })
    }
}

// Both reverse passes must differentiate the *same* local residual. For an
// OSDI card parameter the affine stamp also has a (dJ/dp) (x-a) term.
pub(crate) struct NativeColumn {
    instance: usize,
    stencil: super::sens::ParameterStencil<false>,
    dest: Vec<Node>,
    local: Vec<f64>,
}

impl NativeColumn {
    pub(crate) fn new(c: &Circuit, spec: &ScopedParam) -> Result<Self> {
        let stencil = c.transient_stencil(spec)?;
        let rows = stencil.rows();
        if rows.iter().any(|&i| i as usize >= c.core.init.len()) {
            return Err(error(format!(
                "invalid transient scatter mapping for osdi[{}].{}",
                spec.instance, spec.name
            )));
        }
        let dest = rows
            .iter()
            .map(|&i| c.residual_row(Node(i as usize)))
            .collect();
        let local = vec![0.; rows.len()];
        Ok(Self {
            instance: spec.instance,
            stencil,
            dest,
            local,
        })
    }

    pub(crate) fn nominal(&self) -> f64 {
        self.stencil.value
    }

    pub(crate) fn add(
        &mut self,
        x: &[f64],
        t: f64,
        flags: u32,
        weights: &[(f64, f64)],
        stage: Option<NativeSample<'_>>,
        sum: &mut f64,
    ) -> Result<()> {
        let lane = stage.and_then(|(s, own)| {
            let i = s
                .lanes
                .binary_search_by_key(&self.instance, |l| l.instance)
                .ok()?;
            Some((&s.lanes[i], own))
        });
        let stencil = &mut self.stencil;
        if let Some((lane, own)) = lane {
            stencil.check_center(&lane.bias, t, flags)?;
            let pair = &mut stencil.fine;
            let eval = |arena: &mut zams_osdi::OsdiArena| -> Result<_> {
                let stamp = arena
                    .eval_dae_with_gmin(&lane.bias, t, flags, lane.gmin, true)
                    .map_err(crate::native_error)?;
                if stamp.limited {
                    return Err(error("limited TRAL parameter stamp"));
                }
                let mut values: Vec<_> = stamp
                    .f
                    .iter()
                    .copied()
                    .zip(stamp.q.iter().copied())
                    .collect();
                for (k, &(r, col)) in stamp.scatter.jacobian.iter().enumerate() {
                    if r != zams_osdi::abi::GROUND && col != zams_osdi::abi::GROUND {
                        let d = lane.displacement[col as usize];
                        values[r as usize].0 += stamp.jr[k] * d;
                        values[r as usize].1 += stamp.jq[k] * d;
                    }
                }
                Ok(values)
            };
            let plus = eval(&mut pair.plus)?;
            let minus = eval(&mut pair.minus)?;
            for ((&row, p), m) in self.dest.iter().zip(plus).zip(minus) {
                if row != GROUND {
                    let (wf, wq) = own.unwrap_or(weights)[row.0];
                    *sum += wf * ((p.0 - m.0) / pair.span) + wq * ((p.1 - m.1) / pair.span);
                }
            }
        }
        if !matches!(lane, Some((_, None))) {
            for (v, &i) in self.local.iter_mut().zip(stencil.rows()) {
                *v = x[i as usize];
            }
            for (&row, (df, dq)) in
                self.dest
                    .iter()
                    .zip(stencil.checked_partial(&self.local, t, flags)?)
            {
                if row != GROUND {
                    let (mut wf, mut wq) = weights[row.0];
                    if let Some((_, Some(own))) = lane {
                        wf -= own[row.0].0;
                        wq -= own[row.0].1;
                    }
                    *sum += wf * df + wq * dq;
                }
            }
        }
        if !sum.is_finite() {
            return Err(error("non-finite transient parameter gradient"));
        }
        Ok(())
    }
}

impl Column {
    fn new(
        nominal: f64,
        add: impl FnMut(&Sample, &mut f64) -> Result<()> + Send + 'static,
    ) -> Self {
        Self {
            single_stamp: false,
            value: DcMismatchDerivative {
                nominal,
                derivative: 0.,
            },
            add: Box::new(add),
        }
    }

    fn single_stamp(mut self, single: bool) -> Self {
        self.single_stamp = single;
        self
    }

    fn mos1(
        c: &Circuit,
        name: &str,
        mos: &Arc<Mos1>,
        gate: Option<&Arc<crate::device::MeyerGate>>,
        axis: &str,
        instance: Mos1Instance,
        stamps: &super::sens::Mos1Stamps,
    ) -> Result<Self> {
        let unknown = || {
            error(format!(
                "unknown or unsupported transient parameter {name}.{axis}"
            ))
        };
        crate::device::positive_parameter(name, "m", instance.copies)?;
        let partial = MosPartial::new(mos, gate.map(Arc::as_ref), axis, instance.copies)
            .ok_or_else(unknown)?;
        let gate = gate.map(|gate| {
            (
                gate.clone(),
                gate.nodes.map(|n| c.residual_row(n)),
                axis.to_owned(),
            )
        });
        let rows = mos.terminals.map(|node| c.residual_row(node));
        let mut stamp = LocalStamp::default();
        // R_eff = R_card / m. Differentiate either G_eff * (Vp - Vn)
        // or the stiff branch equation Vp - Vn - R_eff * I = 0.
        let mut series = Vec::new();
        if axis == "m" {
            for index in stamps.series.clone() {
                let (p, n, r) = c.core.resistors[index];
                let (p, n, gain) = match c.core.resistor_branches.get(&index) {
                    Some(&branch) => (branch, GROUND, r / instance.copies),
                    None => (p, n, r.recip() / instance.copies),
                };
                series.push((p, n, gain, (c.residual_row(p), c.residual_row(n))));
            }
        }
        let mut junctions = Vec::new();
        if axis == "m" && instance.junctions > 0 {
            // SPICE stamps area and sidewall charges immediately before
            // their MOS. Use the original laws, including temperature.
            let end = stamps.channel;
            let start = end.checked_sub(instance.junctions).ok_or_else(unknown)?;
            for device in &c.core.devices[start..end] {
                let law = device.0.clone();
                let &[p, n] = law.nodes() else {
                    return Err(error("invalid MOS1 junction stamp"));
                };
                let [d, _, s, b] = mos.terminals;
                let (bulk, pin) = if mos.kind == MosType::Nmos {
                    (p, n)
                } else {
                    (n, p)
                };
                if bulk != b || (pin != d && pin != s) || law.has_nonlinear_resist() {
                    return Err(error(format!("invalid MOS1 junction for {name}")));
                }
                let rows = (c.residual_row(p), c.residual_row(n));
                junctions.push((law, p, n, rows));
            }
        }
        Ok(Self::new(partial.nominal, move |s, sum| {
            partial.evaluate(s.t, &s.x, s.flags(), &mut stamp);
            for (i, &row) in rows.iter().enumerate() {
                let (wf, wq) = s.weight(row);
                *sum += wf * stamp.f[i] + wq * stamp.q[i];
            }
            if let Some((gate, rows, axis)) = &gate {
                gate.partial(axis, &s.x, &mut stamp);
                for (i, &row) in rows.iter().enumerate() {
                    let (wf, wq) = s.weight(row);
                    *sum += wf * stamp.f[i] + wq * stamp.q[i];
                }
            }
            for &(p, n, gain, rows) in &series {
                *sum += s.pair(rows, gain * (voltage(&s.x, p) - voltage(&s.x, n)), 0.);
            }
            for (law, p, n, rows) in &junctions {
                law.evaluate(
                    &EvalPoint {
                        x: &[voltage(&s.x, *p), voltage(&s.x, *n)],
                        time: s.t,
                        init_lim: false,
                        enable_lim: false,
                        tran: s.flags() & ANALYSIS_TRAN != 0,
                    },
                    &mut stamp,
                );
                let q = stamp
                    .q
                    .first()
                    .ok_or_else(|| error("missing MOS1 junction charge"))?;
                *sum += s.pair(*rows, 0., q / partial.nominal);
            }
            Ok(())
        }))
    }

    fn prepare(
        c: &Circuit,
        catalog: &Catalog,
        param: &TransientParameter,
        mos1: &BTreeMap<String, Mos1Instance>,
    ) -> Result<Self> {
        let name = match param {
            TransientParameter::Primitive(name) => name,
            TransientParameter::Osdi(spec) => {
                let mut column = NativeColumn::new(c, spec)?;
                return Ok(Self::new(column.nominal(), move |s, sum| {
                    column.add(
                        &s.x,
                        s.t,
                        s.flags(),
                        &s.weights,
                        Some((&s.tral, s.affine.as_deref())),
                        sum,
                    )
                }));
            }
        };
        let key = name.to_ascii_lowercase();
        if let Some(axis) = c.thermal_axis(&key) {
            return Ok(Self::new(axis.r, move |s, sum| {
                *sum += s.pair(axis.rows, axis.residual(&s.x), 0.);
                Ok(())
            }));
        }
        let unknown = || error(format!("unknown or unsupported transient parameter {name}"));
        let ambiguous = || error(format!("ambiguous transient parameter {name}"));
        let (base, axis) = key.rsplit_once('.').unwrap_or(("", ""));
        let axis = if axis == "vth0" { "vto" } else { axis };
        let sources = &c.core.named_sources;
        let exact = sources.get(&key);
        let bare = matches!(axis, "dc" | "offset" | "lo" | "hi")
            .then(|| sources.get(base))
            .flatten();
        if exact.is_some() && bare.is_some() {
            return Err(ambiguous());
        }
        if let Some(src) = exact.or(bare) {
            let (p, n, ref source) = c.core.sources[src.index];
            let rows = (c.residual_row(p), c.residual_row(n));
            if let (None, Source::Pulse(pulse), "lo" | "hi") = (exact, source, axis) {
                // Interpolate the unit level using the source's own corner times.
                let mut unit = *pulse;
                unit.lo = f64::from(axis == "lo");
                unit.hi = 1. - unit.lo;
                let nominal = if axis == "lo" { pulse.lo } else { pulse.hi };
                let unit = Source::Pulse(unit);
                let corrected = c.euler_ramp_plate(p, n);
                return Ok(Self::new(nominal, move |s, sum| {
                    let correction = s
                        .ramp_start
                        .filter(|_| corrected)
                        .map_or(0., |t| -0.5 * unit.slope(t) * (s.t - t));
                    *sum += s.pair(rows, -unit.value(s.t), 0.) - s.pair(rows, correction, 0.);
                    Ok(())
                }));
            }
            // Delegate DC and SIN name aliases and bias validation to the tape.
            let nominal = c.transient_derivative(param, std::iter::empty())?.nominal;
            return Ok(Self::new(nominal, move |s, sum| {
                *sum += s.pair(rows, -1., 0.);
                Ok(())
            })
            .single_stamp(true));
        }

        if let Some(device) = catalog.transistors.get(base) {
            let (axis, nominal) = device
                .parameters()
                .into_iter()
                .find(|&(key, _)| key == axis)
                .ok_or_else(unknown)?;
            let device = device.clone();
            let rows: Vec<_> = device.nodes().iter().map(|&n| c.residual_row(n)).collect();
            let mut local = vec![0.; rows.len()];
            let mut stamp = LocalStamp::default();
            return Ok(Self::new(nominal, move |s, sum| {
                for (value, &node) in local.iter_mut().zip(device.nodes()) {
                    *value = voltage(&s.x, node);
                }
                device.partial(axis, &local, &mut stamp)?;
                for (i, &row) in rows.iter().enumerate() {
                    let (wf, wq) = s.weight(row);
                    *sum += wf * stamp.f[i] + wq * stamp.q[i];
                }
                Ok(())
            }));
        }
        if let Some(entry) = catalog.nonlinear.get(base).filter(|_| axis != "rs") {
            let (name, device) = entry.ok_or_else(ambiguous)?;
            match device {
                Device::Mos1(mos, gate, stamps) => {
                    let instance = mos1.get(name).copied().unwrap_or(Mos1Instance {
                        copies: mos.multiplier,
                        junctions: stamps.junctions,
                    });
                    return Self::mos1(c, name, mos, gate.as_ref(), axis, instance, stamps);
                }
                Device::FoundryDiode(d) => {
                    let (nominal, laws) = d.model.foundry_partials(d.kelvin, axis)?;
                    let paths: Vec<_> = d
                        .junctions
                        .iter()
                        .zip(laws)
                        .map(|(&(p, n), law)| ((p, n), (c.residual_row(p), c.residual_row(n)), law))
                        .collect();
                    return Ok(Self::new(nominal, move |s, sum| {
                        for &((p, n), rows, ref law) in &paths {
                            let (di, _, dq, _) =
                                law.evaluate(voltage(&s.x, p) - voltage(&s.x, n))?;
                            *sum += s.pair(rows, di, dq);
                        }
                        Ok(())
                    }));
                }
                &Device::Diode { index, cap } => {
                    let d = c.core.diodes[index].clone();
                    let (i, (_, nominal, _)) = diode_partials(&d, 0., cap)
                        .enumerate()
                        .find(|(_, p)| p.0 == axis)
                        .ok_or_else(unknown)?;
                    let rows = (c.residual_row(d.p), c.residual_row(d.n));
                    return Ok(Self::new(nominal, move |s, sum| {
                        let dv = voltage(&s.x, d.p) - voltage(&s.x, d.n);
                        let (_, _, part) = diode_partials(&d, dv, cap)
                            .nth(i)
                            .ok_or_else(|| error("missing diode partial"))?;
                        *sum += s.pair(rows, -part.rhs, part.q);
                        Ok(())
                    }));
                }
                _ => return Err(unknown()),
            }
        }

        let &(nominal, ref stamps) = catalog
            .linear
            .get(&key)
            .ok_or_else(unknown)?
            .as_ref()
            .ok_or_else(ambiguous)?;
        let single = stamps.len() == 1;
        let stamps = stamps.clone();
        Ok(Self::new(nominal, move |s, sum| {
            for stamp in stamps.iter() {
                let v = voltage(&s.x, stamp.control.0) - voltage(&s.x, stamp.control.1);
                *sum += s.pair(stamp.rows, stamp.g * v, stamp.c * v);
            }
            Ok(())
        })
        .single_stamp(single))
    }
}

/// The MOS1 stamp already includes the instance multiplier. A front end
/// retaining the original card can supply it to recover per-copy parameters.
#[derive(Clone, Copy, Debug)]
pub struct Mos1Instance {
    pub copies: f64,
    /// Number of separate SPICE area and sidewall charge stamps.
    pub junctions: usize,
}

impl Default for Mos1Instance {
    fn default() -> Self {
        Self {
            copies: 1.,
            junctions: 0,
        }
    }
}

impl Circuit {
    /// MOS1 sensitivity names in assembly order, including positional names
    /// allocated by CircuitBuilder::mos1 for front ends with external labels.
    pub fn transient_mos1_names(&self) -> impl Iterator<Item = &str> {
        self.transient_mos1_instances().map(|(name, _)| name)
    }

    /// Assembly-order labels and whether the device has a SPICE TOX axis.
    pub fn transient_mos1_instances(&self) -> impl Iterator<Item = (&str, bool)> {
        self.core.sens_devices.iter().filter_map(|(name, d)| {
            if let Device::Mos1(_, gate, ..) = d {
                Some((name.as_str(), gate.is_some()))
            } else {
                None
            }
        })
    }

    /// Continuous geometry and multiplicity coordinates in native units.
    /// Use the actual assembly recipe (after scaling and model routing) and
    /// descriptor IDs so that aliases do not generate duplicate columns.
    pub fn transient_osdi_parameters(&self, instance: usize) -> Result<Vec<ScopedParam>> {
        let (recipe, _) = self
            .core
            .recipes
            .get(instance)
            .ok_or_else(|| error(format!("unknown OSDI instance {instance}")))?;
        let mut arena = recipe.build()?;
        let mut seen = Vec::new();
        let mut params = Vec::new();
        for axis in [
            "w", "l", "nf", "m", "$mfactor", "mult", "ad", "as", "pd", "ps", "nrd", "nrs", "sa",
            "sb", "sd",
        ] {
            // Berkeley's NF can be declared real but only accepts integers.
            if axis == "nf"
                && (recipe.model.eq_ignore_ascii_case("bsim4_ecl")
                    || recipe.model.eq_ignore_ascii_case("bsim4va"))
            {
                continue;
            }
            let id = match arena.real_instance_param_id(axis) {
                Ok(id) => id,
                Err(OsdiError::UnknownParam(_) | OsdiError::UnsupportedFeature(_)) => continue,
                Err(e) => return Err(crate::native_error(e)),
            };
            if seen.contains(&id) {
                continue;
            }
            let value = match recipe
                .instance
                .iter()
                .rev()
                .find(|(key, _)| arena.real_instance_param_id(key).ok() == Some(id))
            {
                Some((_, v)) => *v,
                None if matches!(axis, "w" | "l" | "m" | "$mfactor" | "mult") => arena
                    .get_real_param(ParamScope::Instance, axis)
                    .map_err(crate::native_error)?,
                None => continue,
            };
            // Never straddle a zero geometry boundary or enable a disabled
            // parasitic. The stencil independently checks nominal equivalence.
            if value.is_finite() && value > 0. {
                seen.push(id);
                params.push(ScopedParam {
                    instance,
                    name: axis.into(),
                    scope: ParamScope::Instance,
                    step: value * f64::EPSILON.cbrt(),
                });
            }
        }
        Ok(params)
    }

    /// Validate smooth replay before even attempting the initial DC solve.
    pub fn check_checkpointed_adjoint(&self) -> Result<()> {
        self.check_wire_adjoint()?;
        if !self.switches.is_empty() {
            return Err(error(
                "checkpointed adjoint does not support switches or hysteresis (omit --checkpoints for fixed or smooth switches)",
            ));
        }
        if matches!(self.reduced_preset, Some(ReducedPreset::Mx { .. })) {
            return Err(error("checkpointed adjoint does not support --preset mx"));
        }
        if !self.supports_adjoint() || self.has_delay_history() {
            return Err(error(
                "checkpointed adjoint requires memoryless devices without delay history",
            ));
        }
        if let Some((i, (recipe, _))) = self
            .core
            .recipes
            .iter()
            .enumerate()
            .find(|(_, (_, report))| !report.periodic_memoryless())
        {
            return Err(error(format!(
                "checkpointed adjoint requires memoryless OSDI devices: osdi[{i}] ({}) has hidden state or cannot replay",
                recipe.model
            )));
        }
        Ok(())
    }
}

pub(crate) fn check_adjoint_endpoint(sim: &Simulator, step: &DenseStep) -> Result<()> {
    if Arc::ptr_eq(&sim.x, &step.last)
        || sim.x == step.last
        || (step.method == Method::BackwardEuler
            && sim
                .circuit
                .prescribed_voltage_step(&step.first, &step.last, &sim.x))
    {
        return Ok(());
    }
    Err(error(
        "non-differentiable event projection inside transient adjoint",
    ))
}

struct Frame {
    tral: TralStep,
    prior: [Option<f64>; 2],
    step: DenseStep,
    previous: Option<(f64, Arc<[f64]>)>,
    ramp: bool,
}

impl Frame {
    fn advance(
        sim: &mut Simulator,
        stop: f64,
        times: &mut [Option<f64>; 2],
        trace: &mut TralTrace,
    ) -> Result<(Self, AcceptedStep)> {
        let previous = sim.previous_charge_sample().map(|s| (s.time, s.x.clone()));
        let (step, events, tral) = trace.advance(sim, stop)?;
        let dt = step.end - step.start;
        if !dt.is_finite() || dt <= 0. {
            return Err(error("invalid step in checkpointed transient"));
        }
        check_adjoint_endpoint(sim, &step)?;
        let record = AcceptedStep {
            start: step.start,
            end: step.end,
            dt,
            method: step.method,
            order: if step.method == Method::BackwardEuler {
                1
            } else {
                2
            },
            breakpoint: sim.circuit.is_corner(step.end),
            events,
            tral_path: tral.path,
            digest: {
                let digest = sim.trajectory_digest().unwrap_or_else(|| {
                    crate::integrate::hash_state(crate::FNV_OFFSET, step.end, &step.last)
                });
                if sim.circuit.tral_enabled() {
                    crate::hash_state(digest, step.middle, &step.stage)
                } else {
                    digest
                }
            },
        };
        let prior = *times;
        *times = [Some(step.start), prior[0]];
        Ok((
            Self {
                ramp: sim.config.method == Method::BackwardEuler
                    && sim.config.adaptive
                    && sim.config.noise_seed().is_none(),
                step,
                tral,
                previous,
                prior,
            },
            record,
        ))
    }
}

impl Boundary {
    fn reverse_step(
        &mut self,
        solver: &mut StageSolver,
        circuit: &Circuit,
        frame: Frame,
        index: usize,
        tape: &mut Tape,
        objective: &Measurement,
    ) -> Result<()> {
        let mut step = frame.step;
        let h = step.end - step.start;
        let stationary = crate::adjoint::stationary_tr_bdf2(&step);
        let previous_h = frame.previous.as_ref().map(|(t, _)| step.start - t);
        let (alpha, back) = match step.method {
            Method::TrBdf2 => (2. / (GAMMA * h), 0.),
            Method::BackwardEuler => (1. / h, 0.),
            Method::Trapezoidal | Method::SpiceTrap => (2. / h, 0.),
            Method::Gear2 => crate::integrate::gear_coefficients(
                h,
                previous_h.ok_or_else(|| error("missing Gear history"))?,
            ),
        };
        let n = step.first.len();
        let left = std::mem::replace(&mut self.older, tape.blank(n, false));
        let mut end = std::mem::replace(&mut self.current, left);
        if let Some(t) = frame.prior[0] {
            objective.seed(frame.prior[1], t, Some(step.start), &mut self.older.rhs);
        }
        let cached = solver
            .left
            .take()
            .filter(|(t, x, _)| t.to_bits() == step.end.to_bits() && Arc::ptr_eq(x, &step.last));
        let mut tral = frame.tral;
        self.pending.apply(index + 1, &mut end.rhs);
        let mut assembled = cached.as_ref().map(|(_, _, m)| m.as_ref());
        let mut matrices;
        if !tral.end.is_empty() {
            matrices = circuit.transient_jacobians(step.end, &step.last)?;
            tral.end.patch(&mut matrices);
            assembled = Some(&matrices);
            tral.end.history(&end.weights, &mut end.rhs);
        }
        end.solve(solver, circuit, step.end, &step.last, alpha, assembled)?;
        let affine = tral.end.solve_weights(&end.rhs, alpha);
        tral.end.propagate(
            index + 1,
            affine.as_deref().unwrap_or(&end.weights),
            &mut self.pending,
        );
        drop(cached);
        tape.samples.push(Sample {
            tral: tral.end,
            affine,
            t: step.end,
            x: SampleState::Endpoint(step.last),
            ramp_start: frame.ramp.then_some(step.start),
            weights: end.weights,
        });
        let left = match &solver.constant {
            Some(m) => m.clone(),
            None => Arc::new(circuit.transient_jacobians(step.start, &step.first)?),
        };
        let seed = objective.stage_seed(step.start);
        // Trap and adaptive Euler have a separate half-step from the left
        // endpoint. Only the crossing step needs this extra transpose solve.
        if let Some((node, weight, Midpoint::Half { alpha, flow })) = seed {
            let t = step.start + 0.5 * h;
            let mut half = tape.blank(n, true);
            half.weights.resize(n, (0., 0.));
            half.rhs[node.0] = weight;
            let mut matrices;
            let assembled = if tral.middle.is_empty() {
                None
            } else {
                matrices = circuit.transient_jacobians(t, &step.stage)?;
                tral.middle.patch(&mut matrices);
                Some(&matrices)
            };
            half.solve(solver, circuit, t, &step.stage, alpha, assembled)?;
            tral.middle
                .propagate(index + 1, &half.weights, &mut self.pending);
            self.current.history(&left, &half.rhs, alpha, flow);
            tape.mid_rhs = half.rhs;
            tape.samples.push(Sample {
                t,
                tral: std::mem::take(&mut tral.middle),
                affine: None,
                x: SampleState::Stage(std::mem::take(&mut step.stage)),
                ramp_start: frame.ramp.then_some(step.start),
                weights: half.weights,
            });
        }
        match step.method {
            Method::TrBdf2 => {
                let (left_weight, middle_weight) =
                    crate::adjoint::tr_bdf2_history_weights(alpha, stationary);
                self.current.history(&left, &end.rhs, left_weight, 0.);
                let t = step.start + GAMMA * h;
                let mut middle = tape.blank(n, true);
                if let Some((node, weight, _)) = seed {
                    middle.rhs[node.0] = weight;
                }
                let mut mid = solver
                    .constant
                    .is_none()
                    .then(|| circuit.transient_jacobians(t, &step.stage))
                    .transpose()?;
                let matrices = solver.constant.as_deref().or(mid.as_ref()).unwrap();
                middle.history(matrices, &end.rhs, middle_weight, 0.);
                if let Some(m) = &mut mid {
                    tral.middle.patch(m);
                    tral.middle.history(&middle.weights, &mut middle.rhs);
                }
                middle.solve(solver, circuit, t, &step.stage, alpha, mid.as_ref())?;
                let affine = tral.middle.solve_weights(&middle.rhs, alpha);
                tral.middle.propagate(
                    index + 1,
                    affine.as_deref().unwrap_or(&middle.weights),
                    &mut self.pending,
                );
                self.current.history(&left, &middle.rhs, alpha, 1.);
                tape.mid_rhs = middle.rhs;
                tape.samples.push(Sample {
                    t,
                    tral: tral.middle,
                    affine,
                    x: SampleState::Stage(step.stage),
                    ramp_start: None,
                    weights: middle.weights,
                });
            }
            Method::Gear2 => {
                // An older state outside the requested interval is fixed.
                if index != 0 {
                    let (t, x) = frame
                        .previous
                        .ok_or_else(|| error("missing Gear history"))?;
                    let old;
                    let matrices = if let Some(m) = solver.constant.as_deref() {
                        m
                    } else {
                        old = circuit.transient_jacobians(t, &x)?;
                        &old
                    };
                    self.older.history(matrices, &end.rhs, -back, 0.);
                }
                self.current.history(&left, &end.rhs, alpha + back, 0.);
            }
            Method::BackwardEuler => self.current.history(&left, &end.rhs, alpha, 0.),
            Method::Trapezoidal | Method::SpiceTrap => {
                self.current.history(&left, &end.rhs, alpha, 1.)
            }
        }
        tape.end_rhs = end.rhs;
        if solver.constant.is_none() && circuit.core.recipes.is_empty() {
            solver.left = Some((step.start, step.first, left));
        }
        Ok(())
    }
}

struct Sweep<'a> {
    trace: TralTrace,
    probe: Option<Circuit>,
    solver: StageSolver,
    single_pass: bool,
    sim: &'a mut Simulator,
    stop: f64,
    budget: usize,
    objective: Measurement,
    columns: Columns,
    result: CheckpointSensitivity,
}

// Both replay schedules keep the same running sums across window boundaries.
pub(super) struct Columns {
    single_stamps: bool,
    columns: Vec<Column>,
}

impl Columns {
    pub(super) fn gradients(self) -> Vec<DcMismatchDerivative> {
        self.columns
            .into_iter()
            .map(|column| column.value)
            .collect()
    }

    pub(super) fn contract(&mut self, samples: &[Sample], workers: usize) -> Result<()> {
        // A single linear stamp is just a few scalar operations. Budget
        // lanes by sample visits, keeping expensive device columns independent.
        let grain = if self.single_stamps {
            128usize.div_ceil(samples.len().max(1))
        } else {
            1
        };
        crate::linear::parallel(&mut self.columns, workers, grain, |_, column| {
            for sample in samples {
                (column.add)(sample, &mut column.value.derivative)?;
            }
            if !column.value.nominal.is_finite() || !column.value.derivative.is_finite() {
                return Err(error("non-finite transient parameter gradient"));
            }
            Ok(())
        })?;
        Ok(())
    }
}

impl Sweep<'_> {
    fn contract(&mut self, samples: &[Sample]) -> Result<()> {
        self.columns.contract(samples, self.sim.config.osdi_workers)
    }

    fn initial(&mut self, t: f64, x: Arc<[f64]>, mut initial: Pullback, dc: bool) -> Result<()> {
        if initial.rhs.iter().any(|v| !v.is_finite())
            || initial
                .weights
                .iter()
                .any(|(f, q)| !f.is_finite() || !q.is_finite())
        {
            return Err(error("non-finite checkpointed adjoint at entry"));
        }
        if dc {
            let circuit = self.probe.as_ref().unwrap_or(&self.sim.circuit);
            self.solver.last = None;
            let lu = self.solver.pool.initial_dc(circuit, t, &x)?;
            let result = lu.solve_transpose(&mut initial.rhs, &mut self.solver.work);
            // Preserve the DC overflow diagnostic when HELIX rejects the result.
            if initial.rhs.iter().any(|v| !v.is_finite()) {
                return Err(error("non-finite initial DC adjoint"));
            }
            result?;
            self.contract(&[Sample {
                t,
                tral: TralStage::default(),
                affine: None,
                x: SampleState::Dc(x.clone()),
                ramp_start: None,
                weights: initial.rhs.into_iter().map(|l| (-l, 0.)).collect(),
            }])?;
        }
        self.contract(&[Sample {
            t,
            tral: TralStage::default(),
            affine: None,
            x: SampleState::Endpoint(x),
            ramp_start: None,
            weights: initial.weights,
        }])
    }

    fn replay(
        &mut self,
        range: Range<usize>,
        prior: &mut [Option<f64>; 2],
        frames: &mut Vec<Frame>,
    ) -> Result<()> {
        debug_assert!(frames.is_empty() && range.len() <= self.budget);
        self.result.peak_replay_window = self.result.peak_replay_window.max(range.len());
        self.result.replayed_steps += range.len();
        for i in range {
            frames.push(self.recompute(i, prior)?);
        }
        Ok(())
    }

    fn recompute(&mut self, i: usize, prior: &mut [Option<f64>; 2]) -> Result<Frame> {
        // Restore the entire controller to reproduce Newton seeds and retries.
        // Never allow a newly selected grid or event path into the sweep.
        let (frame, record) = Frame::advance(self.sim, self.stop, prior, &mut self.trace)?;
        self.result.grid[i].verify(&record)?;
        Ok(frame)
    }

    // Check the state itself even when the host disabled trajectory hashing.
    fn check_replay(&self, time: f64, x: &[f64], digest: u64) -> Result<()> {
        if self.sim.time != time
            || self.sim.trajectory_hash != digest
            || self.sim.x.len() != x.len()
            || self
                .sim
                .x
                .iter()
                .zip(x)
                .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            return Err(error("checkpoint replay diverged from forward trajectory"));
        }
        Ok(())
    }

    // Save right-hand seeds for chronological contraction. For more than
    // 2B windows, subdivide again on demand, reusing all B snapshot slots.
    fn reverse(
        &mut self,
        pass: &mut Pass,
        mut seed: Boundary,
        pending: &mut Vec<(usize, Boundary)>,
    ) -> Result<Boundary> {
        let start = pass.marks[0].index;
        let width = pass.width;
        let slots = if self.trace.from_entry {
            1
        } else {
            self.budget
        };
        let mut end = pass.end;
        let windows = (end - start).div_ceil(width);
        let available = self.budget.saturating_mul(2) - pending.len();
        debug_assert!(available >= 2);
        let group = if windows <= available {
            1
        } else if available == 2 {
            windows - 1
        } else {
            windows.div_ceil(self.budget.min(available - 1))
        };
        let tape = &mut pass.tape;
        let batch = if self.sim.config.osdi_workers == 1 {
            1
        } else {
            32
        };
        for i in (0..windows).rev() {
            if !self.single_pass && (windows - 1 - i).is_multiple_of(group) {
                // A subdivision ends here. Transfer the last seed instead of
                // copying four vectors immediately before dropping them.
                let done = i < group && pass.subdivide;
                let saved = if done {
                    std::mem::take(&mut seed)
                } else {
                    seed.clone()
                };
                pending.push((end, saved));
                self.result.peak_boundaries = self.result.peak_boundaries.max(pending.len());
                if done {
                    break;
                }
            }
            let left = start + i * width;
            if pass.frames.is_empty() {
                // Release the expired snapshot before allocating replacements.
                // Keep just its endpoint to verify this replay.
                let expected = pass
                    .marks
                    .pop_if(|m| m.index == end)
                    .map(|m| (m.state.time, m.state.x.clone(), m.state.trajectory_hash));
                let mark = pass.marks.last().unwrap();
                self.sim.restore(&mark.state)?;
                self.trace.origins.clone_from(&mark.origins);
                let mut prior = mark.prior;
                let mut cursor = mark.index;
                while cursor < left {
                    let next =
                        next_mark(cursor, end, width, slots - pass.marks.len() + 1).min(left);
                    self.result.replayed_steps += next - cursor;
                    for k in cursor..next {
                        self.recompute(k, &mut prior)?;
                    }
                    if pass.marks.len() < slots {
                        pass.marks.push(Mark {
                            index: next,
                            origins: self.trace.origins.clone(),
                            state: self.sim.snapshot()?,
                            prior,
                        });
                        self.result.peak_checkpoints =
                            self.result.peak_checkpoints.max(pass.marks.len());
                    }
                    cursor = next;
                }
                self.replay(left..end, &mut prior, &mut pass.frames)?;
                if let Some((t, x, hash)) = expected {
                    self.check_replay(t, &x, hash)?;
                }
            }
            debug_assert_eq!(pass.frames.len(), end - left);
            for (k, frame) in (left..end).rev().zip(pass.frames.drain(..).rev()) {
                seed.reverse_step(
                    &mut self.solver,
                    self.probe.as_ref().unwrap_or(&self.sim.circuit),
                    frame,
                    k,
                    tape,
                    &self.objective,
                )?;
                // Amortize dispatch across a bounded run of consecutive
                // samples. Each column still sees the exact reverse order.
                if !self.single_pass || k == left || tape.samples.len() >= batch {
                    self.result.reverse_stages += tape.samples.len();
                    if self.single_pass {
                        self.contract(&tape.samples)?;
                    }
                    tape.clear();
                }
            }
            self.solver.left = None;
            end = left;
        }
        self.sim.restore(&pass.marks[0].state)?;
        self.trace.origins.clone_from(&pass.marks[0].origins);
        pass.marks.clear();
        Ok(seed)
    }

    // Two-pass schedules contract each window in chronological order.
    fn window_samples(
        &mut self,
        seed: &mut Boundary,
        start: usize,
        frames: &mut Vec<Frame>,
        tape: &mut Tape,
    ) -> Result<()> {
        for (i, frame) in frames.drain(..).enumerate().rev() {
            seed.reverse_step(
                &mut self.solver,
                self.probe.as_ref().unwrap_or(&self.sim.circuit),
                frame,
                start + i,
                tape,
                &self.objective,
            )?;
        }
        self.solver.left = None;
        self.result.reverse_stages += tape.samples.len();
        tape.samples.reverse();
        Ok(())
    }

    fn segmented(&mut self, mut pass: Pass, boundary: Boundary, dc: bool) -> Result<()> {
        let terminal = self.sim.x.clone();
        let digest = self.sim.trajectory_hash;
        let width = pass.width;
        let mut pending = Vec::new();
        let initial = self.reverse(&mut pass, boundary, &mut pending)?;
        self.initial(self.sim.time, self.sim.x.clone(), initial.current, dc)?;
        let mut start = 0;
        let mut prior = [None; 2];
        while let Some((end, mut seed)) = pending.pop() {
            if end - start > width {
                pass.marks.push(Mark {
                    index: start,
                    origins: self.trace.origins.clone(),
                    state: self.sim.snapshot()?,
                    prior,
                });
                pass.end = end;
                pass.subdivide = true;
                self.reverse(&mut pass, seed, &mut pending)?;
                continue;
            }
            self.replay(start..end, &mut prior, &mut pass.frames)?;
            self.window_samples(&mut seed, start, &mut pass.frames, &mut pass.tape)?;
            self.contract(&pass.tape.samples)?;
            pass.tape.clear();
            start = end;
        }
        self.check_replay(self.stop, &terminal, digest)
    }
}

struct Pass {
    marks: Vec<Mark>,
    end: usize,
    width: usize,
    frames: Vec<Frame>,
    tape: Tape,
    subdivide: bool,
}

/// Advance `sim` to `stop` and differentiate the terminal voltage on the
/// accepted grid. Uses `sim.config.osdi_workers` for independent parameter
/// columns. The entry DC solve is differentiated. TRAL keeps the forward
/// policy and records the affine anchor path. Other runs disable native
/// bypass and Newton chord reuse. Adaptive runs freeze the accepted path. DC
/// startup with active `.ic` clamps is rejected before advancing. A
/// mid-trajectory entry holds its state and pre-interval history fixed.
/// Uncertified TRAL rejects latent anchors at entry before advancing.
/// TRAL keeps the accepted grid and anchor path fixed. A grazing trust
/// radius, unresolved wake or missing pre-interval anchor returns an error.
///
/// Parameters follow [TransientParameter], including named R, C, V.dc, I.dc,
/// SIN .offset, PULSE .lo and .hi, diode axes, scoped memoryless OSDI
/// parameters and MOS1 .w, .l, .m, .kp, .lambda, .cox, .cgso, .cgdo, .cgbo,
/// .vto or .vth0 (signed) and .vth (polarity normalized). MOS model axes refer to
/// the individual device's temperature-adjusted values. The .m axis uses
/// the assembled multiplier, including SPICE series and junction stamps.
/// Use [checkpointed_transient_sensitivity_with_mos1] for front ends
/// that fold the multiplier into model coefficients.
pub fn checkpointed_transient_sensitivity(
    sim: &mut Simulator,
    stop: f64,
    output: Node,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
) -> Result<CheckpointSensitivity> {
    checkpointed_transient_sensitivity_with_mos1(
        sim,
        stop,
        output,
        params,
        schedule,
        &BTreeMap::new(),
    )
}

/// As [checkpointed_transient_sensitivity], with original multipliers and
/// junction counts keyed by the assembled MOS1 sensitivity names.
pub fn checkpointed_transient_sensitivity_with_mos1(
    sim: &mut Simulator,
    stop: f64,
    output: Node,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
    mos1: &BTreeMap<String, Mos1Instance>,
) -> Result<CheckpointSensitivity> {
    checkpointed_objective_sensitivity_with_mos1(
        sim,
        stop,
        TransientObjective::Terminal(output),
        params,
        schedule,
        mos1,
    )
}

/// As [checkpointed_transient_sensitivity], for any scalar transient objective.
/// [CheckpointSensitivity::voltage] holds the value in the objective's units.
pub fn checkpointed_objective_sensitivity(
    sim: &mut Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
) -> Result<CheckpointSensitivity> {
    checkpointed_objective_sensitivity_with_mos1(
        sim,
        stop,
        objective,
        params,
        schedule,
        &BTreeMap::new(),
    )
}

/// As [checkpointed_objective_sensitivity], with original MOS1 card data.
pub fn checkpointed_objective_sensitivity_with_mos1(
    sim: &mut Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    schedule: CheckpointSchedule,
    mos1: &BTreeMap<String, Mos1Instance>,
) -> Result<CheckpointSensitivity> {
    let (objective, columns) = prepare(sim, stop, objective, params, mos1)?;
    solve_grid(sim, stop, objective, schedule, columns)
}

pub(super) fn prepare(
    sim: &Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    mos1: &BTreeMap<String, Mos1Instance>,
) -> Result<(Measurement, Columns)> {
    let n = sim.x.len();
    if !sim.time.is_finite() || !stop.is_finite() || stop <= sim.time {
        return Err(error(
            "invalid checkpointed interval: expected finite start < stop",
        ));
    }
    let objective = Measurement::new(objective, sim.time, stop, n)?;
    if sim.config.osdi_workers == 0 {
        return Err(error("invalid checkpointed output or worker count"));
    }

    crate::adjoint::check_adjoint_start(sim)?;
    let dc = sim.at_initial_dc();
    // The reverse pass has no derivative for the projection at clamp release.
    if dc && !sim.circuit.dc_clamps().is_empty() {
        return Err(error(
            "checkpointed adjoint does not support .ic clamp release at DC startup",
        ));
    }
    sim.circuit.check_checkpointed_adjoint()?;
    if sim.config.white_noise_seed.is_some() {
        return Err(error("checkpointed adjoint does not support noise"));
    }
    if !dc && sim.adjoint_dc_bias().is_some() {
        return Err(error(
            "checkpointed adjoint does not support projected startup",
        ));
    }

    let catalog = Catalog::new(&sim.circuit, params)?;
    let columns = params
        .iter()
        .map(|p| Column::prepare(&sim.circuit, &catalog, p, mos1))
        .collect::<Result<Vec<_>>>()?;
    Ok((
        objective,
        Columns {
            single_stamps: columns.iter().all(|c| c.single_stamp),
            columns,
        },
    ))
}

pub(super) fn solve_grid(
    sim: &mut Simulator,
    stop: f64,
    mut objective: Measurement,
    schedule: CheckpointSchedule,
    columns: Columns,
) -> Result<CheckpointSensitivity> {
    let n = sim.x.len();
    let dc = sim.at_initial_dc();
    let mut trace = TralTrace::new(sim)?;
    if !sim.circuit.tral_enabled() && sim.config.tral.is_none() {
        sim.prepare_adjoint_replay()?;
    }
    let schedule = CheckpointSchedule {
        single_pass: schedule.single_pass || sim.config.adaptive || trace.from_entry,
        ..schedule
    };
    let Forward {
        grid,
        peak,
        marks,
        prior,
        mut frames,
    } = schedule.forward(sim, stop, &mut objective, &mut trace)?;
    let steps = grid.len();
    if marks.is_empty() {
        return Err(error("missing initial checkpoint for transient adjoint"));
    }
    let budget = schedule.max_checkpoints;
    let (mut result, anchor_bytes) = CheckpointSensitivity::storage(sim, steps.min(budget), peak);
    result.voltage = objective.value()?;
    result.forward_steps = steps;
    result.grid = grid;
    let state_bytes = size_of_val(sim.x.as_ref());
    // Keep the accepted caller state in place. The reverse workspace
    // starts from the entry mark and uses the same B snapshot slots.
    let mut replay;
    let sim = if schedule.single_pass {
        replay = sim.replay(&marks[0].state)?;
        &mut replay
    } else {
        sim
    };
    let mut sweep = Sweep {
        trace,
        probe: sim
            .circuit
            .tral_enabled()
            .then(|| sim.circuit.worker_clone())
            .transpose()?,
        single_pass: schedule.single_pass,
        solver: StageSolver::new(sim)?,
        sim,
        stop,
        budget,
        objective,
        columns,
        result,
    };
    let mut boundary = Boundary {
        pending: AnchorAdjoints::default(),
        current: Pullback::zero(n),
        older: Pullback::zero(n),
    };
    sweep
        .objective
        .seed(prior[0], stop, None, &mut boundary.current.rhs);
    if let Some(t) = prior[0] {
        sweep
            .objective
            .seed(prior[1], t, Some(stop), &mut boundary.older.rhs);
    }
    if sweep.single_pass {
        // Contract immediately in reverse order, independent of the window
        // width, including when every step fits in the first window.
        let initial = sweep.reverse(
            &mut Pass {
                marks,
                end: steps,
                width: budget.min(steps),
                frames,
                tape: Tape::default(),
                subdivide: false,
            },
            boundary,
            &mut Vec::new(),
        )?;
        sweep.initial(sweep.sim.time, sweep.sim.x.clone(), initial.current, dc)?;
    } else if steps > budget {
        let width = steps.div_ceil(budget).min(budget);
        sweep.segmented(
            Pass {
                marks,
                end: steps,
                width,
                frames,
                tape: Tape::default(),
                subdivide: false,
            },
            boundary,
            dc,
        )?;
    } else {
        let mut tape = Tape::default();
        sweep.window_samples(&mut boundary, 0, &mut frames, &mut tape)?;
        sweep.initial(
            marks[0].state.time,
            marks[0].state.x.clone(),
            boundary.current,
            dc,
        )?;
        sweep.contract(&tape.samples)?;
    }
    sweep.result.boundary_bytes = sweep.result.peak_boundaries * (6 * state_bytes + anchor_bytes);
    sweep.result.gradients = sweep.columns.gradients();
    Ok(sweep.result)
}

// Reuse MOS1's unlimited device evaluator. These are local partials at a
// fixed bias, including the intrinsic charge derivatives.
pub(crate) struct MosPartial {
    pub(crate) nominal: f64,
    model: Mos1,
    gate_scale: Option<f64>,
    modulation: bool,
    multiplier: bool,
}

impl MosPartial {
    pub(crate) fn new(
        mos: &Mos1,
        gate: Option<&crate::device::MeyerGate>,
        axis: &str,
        copies: f64,
    ) -> Option<Self> {
        let mut model = mos.clone();
        let mut gate_scale = None;
        let sign = if mos.kind == MosType::Pmos { -1. } else { 1. };
        // SPICE keeps per-copy coefficients and Mos1::evaluate scales the
        // entire stamp. Only front ends that folded m into the coefficients
        // (leaving the stamp multiplier at unity) need it here too.
        let folded = if mos.multiplier == 1. { copies } else { 1. };
        // Remove junction and overlap terms independent of the channel.
        model.gmin = 0.;
        model.isat = 0.;
        model.js = 0.;
        model.cj = 0.;
        model.cgdo = 0.;
        model.cgso = 0.;
        model.cgbo = 0.;
        let nominal = match axis {
            "m" => {
                model = mos.clone();
                model.gmin = 0.;
                copies
            }
            "w" | "l" => {
                let (_, value, partial) =
                    mos.geometry_partials().into_iter().find(|p| p.0 == axis)?;
                model = partial;
                value
            }
            "tox" | "cox" if gate.is_some() => {
                // The differential gate stamp owns the oxide derivatives,
                // including the process-derived channel terms for TOX.
                model.kp = 0.;
                model.cox = 0.;
                if axis == "tox" {
                    gate?.oxide.tox
                } else {
                    gate?.model.cox
                }
            }
            "cox" | "cgdo" | "cgso" | "cgbo" => {
                // Each capacitance coefficient scales only its own charge.
                model.kp = 0.;
                model.cox = folded * f64::from(axis == "cox");
                model.cgdo = folded * f64::from(axis == "cgdo");
                model.cgso = folded * f64::from(axis == "cgso");
                model.cgbo = folded * f64::from(axis == "cgbo");
                (match axis {
                    "cox" => mos.cox,
                    "cgdo" => mos.cgdo,
                    "cgso" => mos.cgso,
                    _ => mos.cgbo,
                }) / folded
            }
            "kp" => {
                model.kp = folded;
                model.cox = 0.;
                mos.kp / folded
            }
            "lambda" => {
                model.lambda = 0.;
                model.cox = 0.;
                mos.lambda
            }
            // Threshold enters every channel overdrive with the opposite
            // sign to the polarity-normalized gate potential.
            "vth" | "vto" | "vt0" => {
                let polarity = if axis == "vth" { 1. } else { sign };
                gate_scale = Some(-sign * polarity);
                mos.vth * polarity
            }
            _ => return None,
        };
        Some(Self {
            nominal,
            model,
            gate_scale,
            modulation: axis == "lambda",
            multiplier: axis == "m",
        })
    }

    pub(crate) fn evaluate(&self, t: f64, x: &[f64], flags: u32, stamp: &mut LocalStamp) {
        let local = self.model.terminals.map(|node| voltage(x, node));
        self.model.evaluate(
            &EvalPoint {
                x: &local,
                time: t,
                init_lim: false,
                enable_lim: false,
                tran: flags & ANALYSIS_TRAN != 0,
            },
            stamp,
        );
        if self.multiplier {
            for v in stamp.f.iter_mut().chain(&mut stamp.q) {
                *v /= self.nominal;
            }
        } else if let Some(scale) = self.gate_scale {
            for i in 0..4 {
                stamp.f[i] = scale * stamp.jf[i * 4 + 1];
                stamp.q[i] = scale * stamp.jq[i * 4 + 1];
            }
        } else if self.modulation {
            for f in &mut stamp.f {
                *f *= (local[0] - local[2]).abs();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{beta, split};

    #[test]
    fn inspection_of_tape_and_replay_factors_preserves_gradient_bits() -> crate::Result<()> {
        use super::{checkpointed_transient_sensitivity, CheckpointSchedule, StageSolver};
        use crate::adjoint::{AdjointTape, TransientParameter};
        use crate::{parse_netlist, Config, Method, Simulator};

        let h = 2_f64.powi(-34);
        let stop = 8. * h;
        let params = ["r1", "c1"].map(|s| TransientParameter::Primitive(s.into()));
        let mut reference = None;
        for workers in [1, 4] {
            let make = || {
                let c = parse_netlist("V1 in 0 PWL(0 0 2n 1)\nR1 in out 1k\nC1 out 0 1p")?;
                let config = Config {
                    method: Method::BackwardEuler,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    osdi_workers: workers,
                    ..Default::default()
                };
                Simulator::new(c, config, vec![], true)
            };
            let mut sim = make()?;
            let out = sim.circuit.node("out").unwrap();
            let tape = AdjointTape::record(&mut sim, stop)?;
            let count = tape.samples().len();
            let mut weights = vec![vec![0.; sim.x.len()]; count];
            weights[count - 1][out.0] = 1.;
            let bits = |g: Vec<crate::DcMismatchDerivative>| {
                g.iter().map(|p| p.derivative.to_bits()).collect::<Vec<_>>()
            };
            let expected = bits(tape.stage_gradient(&weights, &params, 1)?);
            assert_eq!(&expected, reference.get_or_insert_with(|| expected.clone()));
            assert_eq!(tape.factor_plan(0).unwrap().dimension, sim.x.len());
            assert!(tape.factor_plan(count).is_none());
            assert!(tape.factor_plan(usize::MAX).is_none());

            // Replay owns one factor and its scratch. Observe it between
            // solves with the same coefficient, without retaining a copy.
            let mut solver = StageSolver::new(&sim)?;
            let solve = |solver: &mut StageSolver| -> crate::Result<Vec<u64>> {
                let mut rhs = weights[count - 1].clone();
                solver.solve(&sim.circuit, sim.time, &sim.x, 1. / h, &mut rhs, None)?;
                Ok(rhs.into_iter().map(f64::to_bits).collect())
            };
            let first = solve(&mut solver)?;
            let plan = solver.last.as_ref().unwrap().1.plan_metadata();
            for i in 1..count {
                assert_eq!(tape.factor_plan(i), Some(plan));
            }
            assert_eq!(solve(&mut solver)?, first);
            assert_eq!(
                bits(tape.stage_gradient(&weights, &params, workers)?),
                expected
            );
            let replay = checkpointed_transient_sensitivity(
                &mut make()?,
                stop,
                out,
                &params,
                CheckpointSchedule::new(2)?,
            )?;
            assert!(replay.replayed_steps > 0);
            assert_eq!(bits(replay.gradients), expected);
        }
        Ok(())
    }

    #[test]
    fn rejects_nonfinite_rhs_before_factorization() -> crate::Result<()> {
        let c = crate::parse_netlist("R1 out 0 1k\nC1 out 0 1p")?;
        let sim = crate::Simulator::new(c, crate::Config::default(), vec![], true)?;
        let mut solver = super::StageSolver::new(&sim)?;
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut seed = super::Pullback::zero(sim.x.len());
            seed.rhs[0] = v;
            let err = seed
                .solve(&mut solver, &sim.circuit, 0., &sim.x, 1., None)
                .unwrap_err();
            assert!(err.to_string().contains("RHS"));
            assert!(solver.last.is_none());
        }
        Ok(())
    }

    #[test]
    fn binomial_split_attains_minimum_for_partial_trees() {
        // Independent dynamic program over every legal split, including
        // incomplete levels and the single-slot triangular base case.
        let mut fewer = [0; 101];
        for (n, cost) in fewer.iter_mut().enumerate().skip(1) {
            *cost = n * (n - 1) / 2;
        }
        for slots in 2..=12 {
            let mut best = [0; 101];
            for n in 2..best.len() {
                best[n] = (1..n).map(|k| k + best[k] + fewer[n - k]).min().unwrap();
                let k = split(n, slots);
                assert_eq!(k + best[k] + fewer[n - k], best[n], "n={n}, slots={slots}");
            }
            fewer = best;
        }
        assert_eq!(beta(0, usize::MAX), 1);
        assert_eq!(beta(usize::MAX, usize::MAX), usize::MAX);
    }
}

#[cfg(test)]
mod tral_adjoint {
    use super::*;
    use crate::{
        adjoint::AdjointTape, linear::Backend, CircuitBuilder, Config, TralConfig, FNV_OFFSET,
    };

    const H: f64 = 1. / 131072.;
    const STOP: f64 = 24. * H;
    const QCOEF: f64 = 1. / 1048576.;
    const VALUES: [f64; 5] = [470., 4e-7, 10e-6, 1e-6, 1e-12];
    const NAMES: [&str; 5] = ["r1", "c1", "m1.w", "m1.l", "d1.is"];
    const METHODS: [Method; 5] = [
        Method::TrBdf2,
        Method::Gear2,
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
    ];

    fn latency(certify: bool) -> TralConfig {
        if certify {
            // Refresh before the quadratic charge defect forces a mid-step wake.
            return TralConfig {
                certify: true,
                max_latent_steps: 1,
                ..Default::default()
            };
        }
        TralConfig {
            rho_v: 5., // 5 mV after full-Newton tolerance scaling.
            max_latent_steps: 5,
            ..Default::default()
        }
    }

    fn circuit(values: [f64; 5], tral: bool, osdi_workers: usize) -> Result<(Simulator, Node)> {
        quadratic_circuit(values, QCOEF, tral.then_some(latency(false)), osdi_workers)
    }

    fn quadratic_circuit(
        [r, c, w, l, is]: [f64; 5],
        qcoef: f64,
        tral: Option<TralConfig>,
        osdi_workers: usize,
    ) -> Result<(Simulator, Node)> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let backend = if tral.is_some_and(|cfg| cfg.certify) {
            // The sparse factors certify the correction at standard tolerances.
            Backend::Sparse
        } else {
            b.set_newton_tolerances(1e-10, 1e-16, 1e-13)?;
            Backend::Auto
        };
        let [vdd, gate, out] = ["vdd", "gate", "out"].map(|s| b.node(s));
        b.voltage(vdd, GROUND, Source::Dc(0.65));
        b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.78), (STOP, 1.07)]));
        b.resistor(vdd, out, r);
        b.record_sens_primitive("r1", 'r', None);
        b.capacitor(out, GROUND, c);
        b.record_sens_primitive("c1", 'c', None);
        b.named_mos1(
            "m1",
            Mos1 {
                w,
                l,
                ..Mos1::new(MosType::Nmos, out, gate, GROUND, GROUND)
            },
        );
        b.diode(out, GROUND, is, 0.026);
        b.record_sens_diode("d1", Default::default());
        // This nonlinear OSDI charge shares the measured node with all four devices.
        b.add_osdi_instance(
            "quadratic",
            &[("qcoef".into(), qcoef)],
            &[],
            &[],
            &[out, GROUND],
            27.,
        )?;
        let config = Config {
            backend,
            osdi_workers,
            adaptive: false,
            initial_step: H,
            max_step: H,
            tral,
            ..Default::default()
        };
        Ok((Simulator::new(b.build()?, config, vec![], true)?, out))
    }

    fn forward(values: [f64; 5], method: Method) -> Result<(f64, u64)> {
        let (mut sim, out) = circuit(values, true, 1)?;
        sim.config.method = method;
        let mut hash = crate::hash_state(FNV_OFFSET, 0., &sim.x);
        let mut steps = 0;
        while sim.time < STOP {
            let (step, _) = sim.step(STOP)?;
            steps += 1;
            assert_eq!(step.end, steps as f64 * H);
            hash = crate::hash_state(
                hash,
                step.start + step.middle * (step.end - step.start),
                &step.stage,
            );
            hash = crate::hash_state(hash, step.end, &step.last);
        }
        let stats = sim.tral_stats();
        assert!(stats.latent_hits > 0 && stats.wake_events > 0);
        Ok((sim.x[out.0], hash))
    }

    fn gradient_hash(g: &[DcMismatchDerivative]) -> u64 {
        g.iter().fold(FNV_OFFSET, |hash, v| {
            crate::fnv1a(hash, &v.derivative.to_le_bytes())
        })
    }

    #[test]
    fn rejects_latent_entry_before_advancing() -> Result<()> {
        for method in METHODS {
            let (mut sim, out) = circuit(VALUES, true, 1)?;
            sim.config.method = method;
            sim.step(STOP)?;
            sim.step(STOP)?;
            assert!(sim.tral_stats().latent_hits > 0 && sim.active_tral_rows().is_empty());
            let start = sim.time;
            // Landing directly on stop forces a native step. A longer
            // interval would encounter the missing origin only after stepping.
            let stop = start + H;
            let schedule = CheckpointSchedule::new(1)?;
            let err = AdjointTape::record(&mut sim, stop).err().unwrap();
            assert!(err.to_string().contains("latent TRAL anchor"), "{err}");
            assert_eq!(sim.time, start);
            let err =
                checkpointed_transient_sensitivity(&mut sim, stop, out, &[], schedule).unwrap_err();
            assert!(err.to_string().contains("latent TRAL anchor"), "{err}");
            assert_eq!(sim.time, start);

            // Record the same grid from a native landing at the entry time.
            let (mut reference, _) = circuit(VALUES, true, 1)?;
            reference.config.method = method;
            reference.advance(start)?;
            let result =
                checkpointed_transient_sensitivity(&mut reference, stop, out, &[], schedule)?;
            let err = result
                .replay_objective(sim, TransientObjective::Terminal(out))
                .unwrap_err();
            assert!(err.to_string().contains("latent TRAL anchor"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn pre_change_bits() -> Result<()> {
        // Recorded on 03f21441, including the DC point and both implicit
        // samples per step, then the five signed terminal derivatives.
        let (value, waveform) = forward(VALUES, Method::TrBdf2)?;
        assert_eq!(waveform, 0x53b774eba20c15f4);
        let (mut sim, _) = circuit(VALUES, true, 1)?;
        let tape = AdjointTape::record(&mut sim, STOP)?;
        assert_eq!(
            tape.samples()
                .fold(FNV_OFFSET, |hash, (t, x)| crate::hash_state(hash, t, x)),
            waveform
        );
        let (mut sim, out) = circuit(VALUES, false, 1)?;
        let params = NAMES.map(|s| TransientParameter::Primitive(s.into()));
        let tape = AdjointTape::record(&mut sim, STOP)?;
        let (off, g) = tape.objective_gradient(TransientObjective::Terminal(out), &params, 1)?;
        assert!((off - value).abs() > 1e-7);
        assert_eq!(gradient_hash(&g), 0x6b21cefc25d730d1);
        let (mut sim, _) = circuit(VALUES, false, 1)?;
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &params,
            CheckpointSchedule::new(3)?,
        )?;
        assert_eq!(gradient_hash(&result.gradients), gradient_hash(&g));
        Ok(())
    }

    fn checkpoint(method: Method, workers: usize) -> Result<CheckpointSensitivity> {
        let (mut sim, out) = circuit(VALUES, true, workers)?;
        sim.config.method = method;
        let params = NAMES.map(|s| TransientParameter::Primitive(s.into()));
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &params,
            CheckpointSchedule::new(3)?,
        )?;
        assert!(sim.tral_stats().latent_hits > 0);
        assert_eq!(result.forward_steps, 24);
        assert!(result.peak_checkpoints <= 3 && result.peak_buffered_steps <= 3);
        assert!(result.replayed_steps > result.forward_steps);
        assert_eq!(sim.time, STOP);
        assert_eq!(sim.x[out.0].to_bits(), result.voltage.to_bits());
        Ok(result)
    }

    #[test]
    fn checkpoint_workers_are_bit_exact() -> Result<()> {
        let a = checkpoint(Method::TrBdf2, 1)?;
        let b = checkpoint(Method::TrBdf2, 4)?;
        assert_eq!(a.voltage.to_bits(), b.voltage.to_bits());
        for (x, y) in a.gradients.iter().zip(b.gradients) {
            assert_eq!(x.derivative.to_bits(), y.derivative.to_bits());
        }
        Ok(())
    }

    #[test]
    fn adaptive_replay_preserves_anchor_history() -> Result<()> {
        compare_windows(true)
    }

    #[test]
    fn gear_chord_survives_window_boundaries() -> Result<()> {
        compare_windows(false)
    }

    fn compare_windows(adaptive: bool) -> Result<()> {
        let run = || -> Result<_> {
            let (mut sim, out) = circuit(VALUES, true, 1)?;
            if adaptive {
                sim.config.adaptive = true;
                sim.set_replay_step(0.5 * H);
                sim.config.max_step = H;
            } else {
                sim.config.method = Method::Gear2;
                sim.config.chord_depth = 3;
            }
            Ok((sim, out))
        };
        let (mut sim, out) = run()?;
        let params = NAMES.map(|s| TransientParameter::Primitive(s.into()));
        let tape = AdjointTape::record(&mut sim, STOP)?;
        let (value, g) = tape.objective_gradient(TransientObjective::Terminal(out), &params, 1)?;
        let (mut sim, _) = run()?;
        let replay = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &params,
            CheckpointSchedule::new(3)?,
        )?;
        assert!(sim.tral_stats().latent_hits > 0 && replay.replayed_steps > 0);
        if adaptive {
            assert!(replay.grid.windows(2).any(|s| s[0].dt != s[1].dt));
        } else {
            assert_eq!(replay.peak_checkpoints, 1);
        }
        assert_eq!(value.to_bits(), replay.voltage.to_bits());
        for (a, b) in g.iter().zip(replay.gradients) {
            // Single-sweep contraction visits samples in reverse order.
            assert!((a.derivative / b.derivative - 1.).abs() <= 1e-13);
        }
        Ok(())
    }

    #[test]
    fn nonlinear_richardson() -> Result<()> {
        for method in METHODS {
            let (mut sim, out) = circuit(VALUES, true, 1)?;
            sim.config.method = method;
            let params = NAMES.map(|s| TransientParameter::Primitive(s.into()));
            let tape = AdjointTape::record(&mut sim, STOP)?;
            let (value, g) =
                tape.objective_gradient(TransientObjective::Terminal(out), &params, 1)?;
            let replay = checkpoint(method, 1)?;
            assert_eq!(value.to_bits(), replay.voltage.to_bits());
            assert_eq!(value.to_bits(), forward(VALUES, method)?.0.to_bits());
            assert_eq!(g.len(), VALUES.len());
            assert_eq!(replay.gradients.len(), VALUES.len());
            for (i, p) in VALUES.iter().enumerate() {
                // Independent reassembly, DC solve and ordinary sim.step for
                // all four perturbations. No adjoint or frozen-grid replay.
                let difference = |h: f64| -> Result<f64> {
                    let evaluate = |d: f64| {
                        let mut perturbed = VALUES;
                        perturbed[i] += d;
                        forward(perturbed, method).map(|p| p.0)
                    };
                    Ok((evaluate(h)? - evaluate(-h)?) / (2. * h))
                };
                let h = p * 2e-4;
                let (coarse, fine) = (difference(h)?, difference(0.5 * h)?);
                let oracle = fine + (fine - coarse) / 3.;
                let direct = g[i].derivative;
                let segmented = replay.gradients[i].derivative;
                let rel = |x: f64| ((x - oracle) / oracle).abs();
                eprintln!("{method:?} {} h={coarse:.12e} h/2={fine:.12e} oracle={oracle:.12e} direct={direct:.12e} checkpoint={segmented:.12e} rel={:.3e}",NAMES[i],rel(direct));
                assert!(oracle.is_finite() && oracle != 0.);
                assert!(((fine - coarse) / oracle).abs() <= 1e-5);
                assert_eq!(direct.to_bits(), segmented.to_bits());
                assert!(rel(direct) <= 1e-5 && rel(segmented) <= 1e-5);
            }
        }
        Ok(())
    }

    #[test]
    fn quadratic_osdi_parameter_matches_central_differences() -> Result<()> {
        METHODS
            .into_iter()
            .try_for_each(|method| quadratic_gradient(method, false))
    }

    #[test]
    fn certified_nonlinear_history_matches_central_differences() -> Result<()> {
        METHODS
            .into_iter()
            .try_for_each(|method| quadratic_gradient(method, true))
    }

    fn quadratic_gradient(method: Method, certify: bool) -> Result<()> {
        let build = |qcoef| -> Result<_> {
            let (mut sim, out) = quadratic_circuit(VALUES, qcoef, Some(latency(certify)), 1)?;
            sim.config.method = method;
            Ok((sim, out))
        };
        let (mut sim, out) = build(QCOEF)?;
        let params = [TransientParameter::Osdi(ScopedParam {
            instance: 0,
            name: "qcoef".into(),
            scope: ParamScope::Model,
            step: QCOEF * 1e-5,
        })];
        let objective = TransientObjective::Terminal(out);
        let tape = AdjointTape::record(&mut sim, STOP)?;
        let (value, g) = tape.objective_gradient(objective, &params, 1)?;
        let (mut sim, _) = build(QCOEF)?;
        let replay = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &params,
            CheckpointSchedule::new(3)?,
        )?;
        assert!(sim.tral_stats().latent_hits > 0 && replay.replayed_steps > 0);
        if certify {
            assert!(sim.tral_stats().certify_evals > 0);
            assert_eq!(sim.tral_stats().defect_wakes, 0);
        }
        assert_eq!(value.to_bits(), replay.voltage.to_bits());
        assert_eq!(
            g[0].derivative.to_bits(),
            replay.gradients[0].derivative.to_bits()
        );

        // Rebuild and solve the perturbed devices independently of either tape.
        let evaluate = |qcoef| -> Result<f64> {
            let (mut sim, _) = build(qcoef)?;
            sim.step(STOP)?;
            sim.step(STOP)?;
            assert!(sim.has_latent_tral_anchor());
            sim.advance(STOP)?;
            Ok(sim.voltage(out))
        };
        let difference = |h: f64| -> Result<f64> {
            Ok((evaluate(QCOEF + h)? - evaluate(QCOEF - h)?) / (2. * h))
        };
        let coarse = difference(QCOEF * 2e-4)?;
        let fine = difference(QCOEF * 1e-4)?;
        let direct = g[0].derivative;
        eprintln!("{method:?} certify={certify} qcoef h={coarse:.12e} h/2={fine:.12e} direct={direct:.12e}");
        for fd in [coarse, fine] {
            assert!(fd.is_finite() && fd != 0.);
            assert!((direct / fd - 1.).abs() <= 1e-5);
        }
        Ok(())
    }

    fn driven_native(delta: f64, certify: bool) -> Result<(Simulator, Node)> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let p = b.node("p");
        let branch = b.voltage(
            p,
            GROUND,
            Source::Pwl(vec![(0., 0.), (H, 0.), (4. * H, 3. * delta)]),
        );
        b.add_osdi_instance(
            "resistor",
            &[("tnom".into(), 25.)],
            &[],
            &[],
            &[p, GROUND],
            25.,
        )?;
        let config = Config {
            method: Method::BackwardEuler,
            initial_step: H,
            max_step: H,
            adaptive: false,
            tral: Some(TralConfig {
                rho_v: 1. / 1024.,
                certify,
                ..Default::default()
            }),
            ..Default::default()
        };
        Ok((Simulator::new(b.build()?, config, vec![], true)?, branch))
    }

    #[test]
    fn rejects_grazing_trust_radius() -> Result<()> {
        let (mut sim, _) = driven_native(1. / 1024., false)?;
        let err = AdjointTape::record(&mut sim, 4. * H).err().unwrap();
        assert!(err.to_string().contains("grazing TRAL"), "{err}");
        let (mut sim, branch) = driven_native(1. / 1024., false)?;
        let err = checkpointed_transient_sensitivity(
            &mut sim,
            4. * H,
            branch,
            &[],
            CheckpointSchedule::new(1)?,
        )
        .unwrap_err();
        assert!(err.to_string().contains("grazing TRAL"), "{err}");
        Ok(())
    }

    #[test]
    fn native_parameter_differentiates_anchor_tangent() -> Result<()> {
        native_tangent(false)?;
        native_tangent(true)
    }

    fn native_tangent(certify: bool) -> Result<()> {
        // Zero anchor voltage makes the entire derivative come from dJ/dp.
        let delta = 1. / 4096.;
        let (mut sim, branch) = driven_native(delta, certify)?;
        let params = [TransientParameter::Osdi(ScopedParam {
            instance: 0,
            name: "tnom".into(),
            scope: ParamScope::Model,
            step: 1e-3,
        })];
        let objective = TransientObjective::Sample {
            node: branch,
            time: 2. * H,
        };
        let tape = AdjointTape::record(&mut sim, 4. * H)?;
        let (_, g) = tape.objective_gradient(objective, &params, 1)?;
        let (mut sim, _) = driven_native(delta, certify)?;
        let r = checkpointed_objective_sensitivity(
            &mut sim,
            4. * H,
            objective,
            &params,
            CheckpointSchedule::single_sweep(1)?,
        )?;
        assert!(sim.tral_stats().latent_hits > 0);
        if certify {
            assert!(sim.tral_stats().certify_evals > 0);
        }
        let expected = -0.004 * delta / 1000.;
        for v in [g[0].derivative, r.gradients[0].derivative] {
            assert!((v / expected - 1.).abs() < 1e-8, "{v} v {expected}");
        }
        let (sim, _) = driven_native(delta, certify)?;
        assert_eq!(
            r.replay_objective(sim, objective)?.to_bits(),
            r.voltage.to_bits()
        );
        if !certify {
            let (sim, _) = driven_native(0.0015, false)?;
            assert!(r.replay_objective(sim, objective).is_err());
        }
        Ok(())
    }
}
