//! Accepted-grid discrete adjoints for replayable OSDI devices.
//!
//! Each checkpoint pairs the simulator's accepted image (including controller,
//! bound step and native history) with independent native images for every
//! parameter stencil. Images never cross arena owners. Advance the stencils
//! chronologically, including TRAN origins and accept callbacks, even when
//! regenerating a discarded prefix. Only the current window needs matrices
//! and local parameter partials.
//!
//! For a fixed grid and scalar objective, "O(1) linear solves" in the
//! parameter count means one reverse sweep with one transpose solve per
//! implicit stage and one for DC. Local stencil evaluations scale with the
//! number of OSDI parameters. Checkpoint replay adds forward work.
//!
//! Limiter scratch may depend on voltage. Physical memory coupled to voltage
//! must be represented by MNA unknowns. Opaque voltage-dependent updates have
//! no state Jacobian in OSDI and cannot be differentiated by this interface.
//! Steps, breakpoints and controller decisions are held fixed.

use crate::adjoint::{Measurement, PencilLu, TransientObjective, TransientParameter};
use crate::linear::{all_finite, parallel, Matrix};
use crate::{
    error, fnv1a, native_error, CheckpointSchedule, Circuit, DcMismatchDerivative, Method, Node,
    ReducedPreset, Result, SimSnapshot, Simulator, FNV_OFFSET, GAMMA, GROUND,
};
use std::sync::Arc;
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN, ENABLE_LIM};
use zams_osdi::{InstanceEvalOutput, OsdiArena, OsdiStateSnapshot, SlotClass};

const DC: u32 = ANALYSIS_DC | ANALYSIS_STATIC;

/// Recording policy for one scalar objective.
#[derive(Clone, Copy, Debug, Default)]
pub struct Options<'a> {
    /// `None` and [CheckpointSchedule::single_sweep] record a full tape
    /// without replay. [CheckpointSchedule::new] with B slots retains at most
    /// B checkpoints and one window of B steps, plus scalar grid metadata.
    pub schedule: Option<CheckpointSchedule>,
    /// Indices of audited OSDI accept callbacks whose history depends only
    /// on time, parameters and prior such history. An undeclared callback
    /// is rejected. Do not list devices that integrate terminal signals in
    /// private storage or depend on the Newton iteration sequence.
    pub bias_independent_accept: &'a [usize],
}

/// Work counts exclude local device evaluations from the transient solve count.
#[derive(Debug)]
pub struct Sensitivity {
    pub value: f64,
    pub gradients: Vec<DcMismatchDerivative>,
    pub forward_steps: usize,
    pub replayed_steps: usize,
    pub peak_checkpoints: usize,
    pub peak_buffered_steps: usize,
    /// Number of shared backward sweeps.
    pub reverse_sweeps: usize,
    /// One solve per implicit stage plus one solve for the initial DC point.
    pub transpose_solves: usize,
    /// Digest of the nominal trajectory, native laws and assembled Jacobians.
    pub trajectory: u64,
}

pub(crate) type Pair = (f64, [OsdiArena; 2]);

fn word(hash: &mut u64, bits: u64) {
    *hash = fnv1a(*hash, &bits.to_le_bytes());
}

fn numbers(hash: &mut u64, values: &[f64]) {
    word(hash, values.len() as u64);
    for v in values {
        word(hash, v.to_bits());
    }
}

fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[derive(Clone, Copy)]
struct Bias<'a> {
    time: f64,
    x: &'a Arc<[f64]>,
    flags: u32,
    origin: Option<f64>,
    commit: bool,
}

#[derive(Default)]
struct Law {
    f: Vec<f64>,
    q: Vec<f64>,
    digest: u64,
    #[cfg(test)]
    jacobian_bits: Vec<u64>,
}

impl Law {
    fn read(out: InstanceEvalOutput<'_>, instance: usize, time: f64) -> Result<Self> {
        if out.limited
            || out
                .lim_rhs_resist
                .iter()
                .chain(out.lim_rhs_react)
                .any(|&v| v != 0.)
        {
            return Err(error(format!(
                "OSDI limiting transition at instance {instance}, t={time}"
            )));
        }
        let mut digest = FNV_OFFSET;
        for values in [out.f, out.q, out.jr, out.jq] {
            if !all_finite(values) {
                return Err(error(format!(
                    "non-finite OSDI stamp at instance {instance}, t={time}"
                )));
            }
            numbers(&mut digest, values);
        }
        word(&mut digest, out.bound_step.map_or(u64::MAX, f64::to_bits));
        Ok(Self {
            f: out.f.to_vec(),
            q: out.q.to_vec(),
            #[cfg(test)]
            jacobian_bits: out.jr.iter().chain(out.jq).map(|v| v.to_bits()).collect(),
            digest,
        })
    }
}

struct Lane {
    instance: usize,
    rows: Vec<usize>,
    gmin: f64,
    arena: OsdiArena,
    law: Law,
    scale: Vec<[f64; 2]>,
}

impl Lane {
    fn new(
        instance: usize,
        arena: OsdiArena,
        gmin: f64,
        allow_accept: bool,
        n: usize,
    ) -> Result<Self> {
        let report = arena.purity_report();
        // A time law or accept callback fails the periodic test by design.
        // Still require repeatable speculative evaluations and exact rollback.
        if !report.snapshot_replays
            || !report.limiter_replays
            || !report.repeatable
            || !(report.unlimited_pure || report.bias_independent)
            || arena.has_events()
            || arena.has_absdelay()
            || arena.has_accept() != allow_accept
        {
            return Err(error(format!(
                "unsupported OSDI history or undeclared accept callback at instance {instance}"
            )));
        }
        let rows: Vec<_> = arena
            .scatter()
            .local_to_external
            .iter()
            .map(|&row| row as usize)
            .collect();
        if rows.iter().any(|&row| row >= n) {
            return Err(error("invalid OSDI adjoint scatter mapping"));
        }
        Ok(Self {
            instance,
            rows,
            gmin,
            arena,
            law: Law::default(),
            scale: Vec::new(),
        })
    }

    fn eval(&mut self, b: Bias<'_>, flags: u32, probe: Option<&Circuit>) -> Result<Law> {
        let out = self
            .arena
            .eval_dae_mapped(b.x, &self.rows, b.time, flags, self.gmin, true)
            .map_err(native_error)?;
        // An accept callback can change the next law without registering
        // any state. Compare all four local arrays before accepting or
        // contracting the stencil, while both Jacobians are still borrowed.
        if let Some(circuit) = probe {
            circuit.probe_adjoint_osdi(self.instance, b.x, b.time, flags, |actual| {
                if !same(out.f, actual.f)
                    || !same(out.q, actual.q)
                    || !same(out.jr, actual.jr)
                    || !same(out.jq, actual.jq)
                {
                    return Err(error(format!(
                        "OSDI shadow state diverged from simulator at instance {}, t={}",
                        self.instance, b.time
                    )));
                }
                Ok(())
            })?;
            // Near zero Vds channel terms can cancel at either rail. Use
            // ||J_row||_1 * ||V_device||_inf: the drain may be at ground
            // while the gate is biased. Keep non-voltage columns separate
            // and condition current and charge in their own units.
            let voltage = |i: usize| {
                matches!(
                    out.scatter.slot_class[i],
                    SlotClass::Terminal | SlotClass::Internal
                )
            };
            let bias = (0..self.rows.len())
                .filter(|&i| voltage(i))
                .map(|i| b.x[self.rows[i]].abs())
                .fold(0., f64::max);
            self.scale.clear();
            self.scale.resize(self.rows.len(), [0.; 2]);
            for k in out.scatter.active_jacobian_indices() {
                let (r, c) = out.scatter.jacobian[k];
                let c = c as usize;
                let v = if voltage(c) { bias } else { b.x[self.rows[c]] };
                self.scale[r as usize][0] += (out.jr[k] * v).abs();
                self.scale[r as usize][1] += (out.jq[k] * v).abs();
            }
        }
        Law::read(out, self.instance, b.time)
    }

    fn advance(&mut self, b: Bias<'_>, probe: Option<&Circuit>) -> Result<()> {
        self.arena
            .set_transient_origin(b.origin)
            .map_err(native_error)?;
        // A solved stage must be on the unlimited branch, on both signs of
        // every stencil. Keep the limiter update for the endpoint SAMPLE.
        let limited = b
            .origin
            .is_some()
            .then(|| self.eval(b, b.flags | ENABLE_LIM, None))
            .transpose()?;
        self.law = self.eval(b, b.flags, probe)?;
        if limited.is_some_and(|l| l.digest != self.law.digest) {
            return Err(error(format!(
                "OSDI limiting changed the law at instance {}, t={}",
                self.instance, b.time
            )));
        }
        if b.commit {
            self.arena.accept_step(b.time).map_err(native_error)?;
        }
        if !all_finite(self.arena.state_slice()) {
            return Err(error("non-finite OSDI shadow state"));
        }
        Ok(())
    }
}

struct Axis {
    column: usize,
    instance: usize,
    first: usize,
    spans: [f64; 2],
}

impl Axis {
    // At fixed accepted voltages each sign has followed its own parameter-
    // dependent history. Extrapolate the two centered local slopes. A jump
    // or kink can cancel in a centered difference, so also check the even
    // differences against the nominal law (including parameter-given bits).
    fn partial(&self, center: f64, [p, m, pp, mm]: [f64; 4], conditioning: f64) -> Result<f64> {
        let [fine, coarse] = self.spans;
        let a = (p - m) / fine;
        let b = (pp - mm) / coarse;
        let ratio = (coarse / fine).powi(2);
        let slope = a + (a - b) / (ratio - 1.);
        let even = (p - center) + (m - center) - ((pp - center) + (mm - center)) / ratio;
        let scale = [p, m, pp, mm, center]
            .into_iter()
            .map(f64::abs)
            .fold(0., f64::max);
        let roundoff = 128. * f64::EPSILON * scale + 8. * f64::EPSILON * conditioning;
        if !slope.is_finite()
            || !roundoff.is_finite()
            || !ratio.is_finite()
            || ratio <= 1.
            || even.abs() > roundoff + 1e-5 * (p - m).abs()
            || (a - b).abs() * fine > roundoff + 1e-4 * (p - m).abs()
        {
            return Err(error(format!(
                "unresolved OSDI parameter tangent at column {}",
                self.column
            )));
        }
        Ok(slope)
    }
}

struct Bank {
    lanes: Vec<Lane>,
    devices: usize,
    axes: Vec<Axis>,
    workers: usize,
}

type Partials = Vec<Vec<(f64, f64)>>;

impl Bank {
    fn new(
        sim: &Simulator,
        params: &[TransientParameter],
        declared: &[usize],
    ) -> Result<(Self, Vec<DcMismatchDerivative>)> {
        let c = &sim.circuit;
        let n = sim.x.len();
        let mut lanes = Vec::new();
        for (i, card) in c.adjoint_osdi_cards().enumerate() {
            let (arena, gmin) = card?;
            let info = c
                .osdi_model_info(i)
                .ok_or_else(|| error("missing OSDI descriptor"))?;
            // The descriptor catalog also lists accept for 0.5. Its
            // semantics are checked separately for each lane below.
            if info
                .unsupported_extensions
                .iter()
                .any(|&ext| ext != "accept")
                || arena.module_flags() & zams_osdi::abi::MODULEFLAG_INITIAL_STEP != 0
            {
                return Err(error(format!(
                    "unsupported OSDI extensions at instance {i}"
                )));
            }
            lanes.push(Lane::new(i, arena, gmin, declared.contains(&i), n)?);
        }
        let devices = lanes.len();
        if devices == 0 || declared.iter().any(|&i| i >= devices) {
            return Err(error("missing OSDI instance for shadow adjoint"));
        }
        let mut axes = Vec::new();
        let mut gradients = Vec::with_capacity(params.len());
        for (column, param) in params.iter().enumerate() {
            let nominal = match param {
                TransientParameter::Primitive(_) => {
                    c.transient_derivative(param, std::iter::empty())?.nominal
                }
                TransientParameter::Osdi(p) => {
                    let (value, pairs) = c.adjoint_osdi_pairs(p)?;
                    let i = p.instance;
                    axes.push(Axis {
                        column,
                        instance: i,
                        first: lanes.len(),
                        spans: [pairs[0].0, pairs[1].0],
                    });
                    for (_, pair) in pairs {
                        for arena in pair {
                            lanes.push(Lane::new(
                                i,
                                arena,
                                lanes[i].gmin,
                                declared.contains(&i),
                                n,
                            )?);
                        }
                    }
                    value
                }
            };
            gradients.push(DcMismatchDerivative {
                nominal,
                derivative: 0.,
            });
        }
        Ok((
            Self {
                lanes,
                devices,
                axes,
                workers: sim.config.osdi_workers,
            },
            gradients,
        ))
    }

    fn snapshot(&self) -> Vec<OsdiStateSnapshot> {
        self.lanes.iter().map(|l| l.arena.snapshot()).collect()
    }

    fn restore(&mut self, images: &[OsdiStateSnapshot]) -> Result<()> {
        if images.len() != self.lanes.len() {
            return Err(error("incomplete OSDI shadow checkpoint"));
        }
        for (l, image) in self.lanes.iter_mut().zip(images) {
            l.arena.restore(image).map_err(native_error)?;
        }
        Ok(())
    }

    fn advance(&mut self, circuit: &Circuit, b: Bias<'_>, digest: &mut u64) -> Result<Partials> {
        parallel(&mut self.lanes, self.workers, 1, |i, lane| {
            lane.advance(b, (i < self.devices).then_some(circuit))
        })?;
        for l in &self.lanes[..self.devices] {
            word(digest, l.law.digest);
            numbers(digest, l.arena.state_slice());
        }
        self.axes
            .iter()
            .map(|axis| {
                let nominal = &self.lanes[axis.instance];
                let sides = [0, 1, 2, 3].map(|i| &self.lanes[axis.first + i].law);
                (0..nominal.law.f.len())
                    .map(|r| {
                        Ok((
                            axis.partial(
                                nominal.law.f[r],
                                sides.map(|s| s.f[r]),
                                nominal.scale[r][0],
                            )?,
                            // The static solve uses only F. Its Q may be a
                            // cancellation residue with no accompanying C.
                            // The separate TRAN sample supplies initial dQ/dp.
                            if b.flags == DC {
                                0.
                            } else {
                                axis.partial(
                                    nominal.law.q[r],
                                    sides.map(|s| s.q[r]),
                                    nominal.scale[r][1],
                                )?
                            },
                        ))
                    })
                    .collect()
            })
            .collect()
    }
}

// A stage owns no live LU or native handles. The only parameter-sized
// payload is device-local dF/dp and dQ/dp, never a global n by P matrix.
struct Stage {
    time: f64,
    x: Arc<[f64]>,
    g: Matrix,
    c: Matrix,
    partials: Partials,
}

impl Stage {
    fn sample(circuit: &Circuit, bank: &mut Bank, b: Bias<'_>, digest: &mut u64) -> Result<Self> {
        let x = b.x.clone();
        let partials = bank.advance(circuit, b, digest)?;
        let (g, c) = if b.flags == DC {
            circuit.jacobians(b.time, &x)?
        } else {
            circuit.transient_jacobians(b.time, &x)?
        };
        word(digest, b.time.to_bits());
        numbers(digest, &x);
        for matrix in [&g, &c] {
            for i in 0..matrix.dim() {
                word(digest, matrix.row(i).len() as u64);
                for &(col, value) in matrix.row(i) {
                    if !value.is_finite() {
                        return Err(error("non-finite OSDI adjoint Jacobian"));
                    }
                    word(digest, col as u64);
                    word(digest, value.to_bits());
                }
            }
        }
        Ok(Self {
            time: b.time,
            x,
            g,
            c,
            partials,
        })
    }
}

struct Frame {
    middle: Option<Stage>,
    end: Stage,
}

#[derive(Clone, Copy)]
struct Record {
    prior: Option<f64>,
    start: f64,
    end: f64,
    method: Method,
    digest: u64,
    tangents: u64,
}

struct Recorder {
    bank: Bank,
    workspace: Option<Circuit>,
    stop: f64,
}

// A change of slope can change the current supplying a capacitive pin
// at fixed charge. An unobserved source or series meter enters only its
// terminal KCL rows. The TR stage absorbs the change in that same branch
// current, which never enters the BDF charge history.
fn source_currents_only(
    sim: &Simulator,
    before: &[f64],
    step: &crate::DenseStep,
    objective: Option<&Measurement>,
) -> Result<bool> {
    if step.method != Method::TrBdf2
        || !sim.config.adaptive
        || !sim.circuit.capacitive_source_corner(step.start)
    {
        return Ok(false);
    }
    let independent = sim.circuit.unobserved_source_currents()?;
    // Interpolated objectives can read the outgoing current directly.
    let mut seed = vec![0.; before.len()];
    if let Some(measure) = objective {
        measure.seed(None, step.start, Some(step.end), &mut seed);
    }
    Ok(before
        .iter()
        .zip(step.first.iter())
        .enumerate()
        .all(|(i, (a, b))| a == b || (independent[i] && seed[i] == 0.)))
}

impl Recorder {
    // Restore the *incoming* native image in isolated Newton scratch. An
    // OSDI 0.5 accept may have already changed the outgoing private bytes.
    // with_isolated_replay puts the caller's winning image back on all exits.
    fn initial(&mut self, sim: &Simulator, digest: &mut u64) -> Result<(Stage, Stage)> {
        let x = &sim.x;
        let mut b = Bias {
            time: sim.time,
            x,
            flags: DC,
            origin: None,
            commit: false,
        };
        sim.with_isolated_replay(sim.snapshot()?.as_ref(), &mut self.workspace, |probe| {
            let dc = Stage::sample(&probe.circuit, &mut self.bank, b, digest)?;
            b.flags = ANALYSIS_TRAN;
            let start = Stage::sample(&probe.circuit, &mut self.bank, b, digest)?;
            Ok((dc, start))
        })
    }

    fn step(
        &mut self,
        sim: &mut Simulator,
        objective: Option<&mut Measurement>,
    ) -> Result<(Record, Frame)> {
        let before = sim.snapshot()?;
        let prior = sim.previous_charge_sample().map(|s| s.time);
        let (step, events) = sim.step(self.stop)?;
        let h = step.end - step.start;
        let projected = !same(&before.x, &step.first);
        if !h.is_finite()
            || h <= 0.
            || !events.is_empty()
            || (projected && !source_currents_only(sim, &before.x, &step, objective.as_deref())?)
            || !same(&sim.x, &step.last)
            || sim
                .circuit
                .before_source_jump(step.start, step.end)
                .is_some()
            || sim.circuit.evolution.is_some()
            || sim.circuit.floating_jump.is_some()
        {
            return Err(error(format!(
                "unsupported event or projection at t={}",
                step.end
            )));
        }
        if let Some(measure) = objective {
            measure.observe_step(sim, &step, prior)?;
        }
        let mut digest = FNV_OFFSET;
        word(&mut digest, step.method as u64);
        if projected {
            numbers(&mut digest, &step.first);
        }
        numbers(&mut digest, sim.accepted_charge());
        numbers(&mut digest, sim.accepted_qdot());
        numbers(&mut digest, &step.stage);
        let frame = sim.with_isolated_replay(&before, &mut self.workspace, |probe| {
            let c = &mut probe.circuit;
            c.native_step_origin(Some(step.start))?;
            let result = (|| {
                let mut sample = |time, x: Arc<[f64]>, commit| {
                    let b = Bias {
                        time,
                        x: &x,
                        flags: ANALYSIS_TRAN,
                        origin: Some(step.start),
                        commit,
                    };
                    Stage::sample(c, &mut self.bank, b, &mut digest)
                };
                let middle = (step.method == Method::TrBdf2)
                    .then(|| sample(step.start + GAMMA * h, step.stage.into(), false))
                    .transpose()?;
                let end = sample(step.end, step.last, true)?;
                Ok(Frame { middle, end })
            })();
            c.native_step_origin(None)?;
            result
        })?;
        for l in &self.bank.lanes[..self.bank.devices] {
            if let Some(state) = sim.accepted_osdi_states(l.instance) {
                if !same(state, l.arena.state_slice()) {
                    return Err(error(format!(
                        "OSDI shadow state mismatch at instance {}, t={}",
                        l.instance, step.end
                    )));
                }
                numbers(&mut digest, state);
            }
        }
        // Keep the nominal digest independent of the requested parameter list.
        let mut tangents = FNV_OFFSET;
        for stage in frame.middle.iter().chain([&frame.end]) {
            for &(df, dq) in stage.partials.iter().flatten() {
                numbers(&mut tangents, &[df, dq]);
            }
        }
        Ok((
            Record {
                prior,
                start: step.start,
                end: step.end,
                method: step.method,
                digest,
                tangents,
            },
            frame,
        ))
    }
}

// Carry weights of F and Q across window boundaries. Apply the transposed
// Jacobians only when their stage is reached, so Gear needs no saved matrices
// from the preceding window.
type Weights = Vec<(f64, f64)>;

fn history(w: &mut Weights, lambda: &[f64], flow: f64, charge: f64) {
    for ((f, q), l) in w.iter_mut().zip(lambda) {
        *f += flow * l;
        *q += charge * l;
    }
}

struct Reverse<'a> {
    objective: Measurement,
    params: &'a [TransientParameter],
    result: Sensitivity,
    pending: Weights,
    older: Weights,
    work: Vec<f64>,
    lu: PencilLu,
}

impl Reverse<'_> {
    fn rhs(stage: &Stage, weights: &Weights, mut seed: Vec<f64>) -> Vec<f64> {
        for (i, &(f, q)) in weights.iter().enumerate() {
            for &(j, g) in stage.g.row(i) {
                seed[j] += g * f;
            }
            for &(j, c) in stage.c.row(i) {
                seed[j] += c * q;
            }
        }
        seed
    }

    fn contract(
        &mut self,
        circuit: &Circuit,
        bank: &Bank,
        stage: &Stage,
        flags: u32,
        weights: &Weights,
    ) -> Result<()> {
        for (p, value) in self.params.iter().zip(&mut self.result.gradients) {
            if let TransientParameter::Primitive(_) = p {
                // Reuse the solver's exact R/C stamps, including stiff branch
                // equations, card scaling and representative-row routing.
                let sample = (stage.time, stage.x.as_ref(), flags, weights.as_slice());
                value.derivative += circuit
                    .transient_derivative(p, std::iter::once(sample))?
                    .derivative;
            }
        }
        for (axis, partials) in bank.axes.iter().zip(&stage.partials) {
            let sum = &mut self.result.gradients[axis.column].derivative;
            for (&row, &(df, dq)) in bank.lanes[axis.instance].rows.iter().zip(partials) {
                let dest = circuit.residual_row(Node(row));
                if dest != GROUND {
                    let (wf, wq) = weights[dest.0];
                    *sum += wf * df + wq * dq;
                }
            }
        }
        Ok(())
    }

    fn solve(&mut self, stage: &Stage, alpha: f64, mut rhs: Vec<f64>) -> Result<Vec<f64>> {
        if !alpha.is_finite() || !all_finite(&rhs) {
            return Err(error("non-finite OSDI adjoint right hand side"));
        }
        self.lu
            .factor(&stage.g, &stage.c, alpha)?
            .solve_transpose(&mut rhs, &mut self.work);
        self.result.transpose_solves += 1;
        if !all_finite(&rhs) {
            return Err(error("non-finite OSDI adjoint solution"));
        }
        Ok(rhs)
    }

    fn window(
        &mut self,
        circuit: &Circuit,
        bank: &Bank,
        grid: &[Record],
        end: usize,
        window: &mut Vec<Frame>,
    ) -> Result<usize> {
        let mut i = end;
        let n = self.work.len();
        while let Some(frame) = window.pop() {
            i -= 1;
            let r = grid[i];
            let h = r.end - r.start;
            let (alpha, back) = match r.method {
                Method::TrBdf2 => (2. / (GAMMA * h), 0.),
                Method::Trapezoidal | Method::SpiceTrap => (2. / h, 0.),
                Method::BackwardEuler => (1. / h, 0.),
                Method::Gear2 => {
                    let prev = i
                        .checked_sub(1)
                        .ok_or_else(|| error("missing Gear history"))?;
                    if r.prior.map(f64::to_bits) != Some(grid[prev].start.to_bits()) {
                        return Err(error(format!(
                            "Gear2 charge history mismatch at step {i}, t={}",
                            r.end
                        )));
                    }
                    crate::integrate::gear_coefficients(h, r.start - grid[prev].start)
                }
            };
            let mut seed = vec![0.; n];
            self.objective.seed(
                Some(r.start),
                r.end,
                grid.get(i + 1).map(|s| s.end),
                &mut seed,
            );
            let mut w = std::mem::replace(&mut self.older, vec![(0., 0.); n]);
            std::mem::swap(&mut self.pending, &mut w);
            let rhs = Self::rhs(&frame.end, &w, seed);
            let lambda = self.solve(&frame.end, alpha, rhs)?;
            history(&mut w, &lambda, -1., -alpha);
            self.contract(circuit, bank, &frame.end, ANALYSIS_TRAN, &w)?;
            if let Some(mid) = frame.middle {
                let weight = 1. / (GAMMA * (2. - GAMMA));
                history(&mut self.pending, &lambda, 0., alpha * (1. - weight));
                w.fill((0., 0.));
                history(&mut w, &lambda, 0., alpha * weight);
                let rhs = Self::rhs(&mid, &w, vec![0.; n]);
                let tr = self.solve(&mid, alpha, rhs)?;
                history(&mut w, &tr, -1., -alpha);
                self.contract(circuit, bank, &mid, ANALYSIS_TRAN, &w)?;
                history(&mut self.pending, &tr, -1., alpha);
            } else {
                let trap = matches!(r.method, Method::Trapezoidal | Method::SpiceTrap);
                history(&mut self.pending, &lambda, -f64::from(trap), alpha + back);
                if back != 0. {
                    history(&mut self.older, &lambda, 0., -back);
                }
            }
        }
        Ok(i)
    }

    fn initial(
        mut self,
        circuit: &Circuit,
        bank: &Bank,
        first_end: f64,
        dc: Stage,
        start: Stage,
    ) -> Result<Sensitivity> {
        let mut seed = vec![0.; self.work.len()];
        self.objective
            .seed(None, start.time, Some(first_end), &mut seed);
        let mut w = std::mem::take(&mut self.pending);
        self.contract(circuit, bank, &start, ANALYSIS_TRAN, &w)?;
        let rhs = Self::rhs(&start, &w, seed);
        let lambda = self.solve(&dc, 0., rhs)?;
        w.fill((0., 0.));
        history(&mut w, &lambda, -1., 0.);
        self.contract(circuit, bank, &dc, DC, &w)?;
        if self
            .result
            .gradients
            .iter()
            .any(|g| !g.derivative.is_finite())
        {
            return Err(error("non-finite OSDI adjoint gradient"));
        }
        Ok(self.result)
    }
}

struct Mark {
    index: usize,
    sim: Arc<SimSnapshot>,
    shadows: Vec<OsdiStateSnapshot>,
}

impl Mark {
    fn new(index: usize, sim: &Simulator, bank: &Bank) -> Result<Self> {
        Ok(Self {
            index,
            sim: sim.snapshot()?,
            shadows: bank.snapshot(),
        })
    }
}

// C(s+t,s) windows fit in s slots with t levels of recomputation.
// Saturate as soon as the binomial covers every addressable horizon.
fn capacity(s: usize, t: usize) -> usize {
    let mut c = 1u128;
    for j in 1..=s.min(t) {
        c = c.saturating_mul(s.max(t) as u128 + j as u128) / j as u128;
        if c >= usize::MAX as u128 {
            return usize::MAX;
        }
    }
    c as usize
}

// Follow the right spine. The left subtree reuses the start image, the
// right subtree consumes a slot. Handle a short final window like a full one.
fn next_mark(start: usize, end: usize, width: usize, slots: usize) -> usize {
    let n = end.saturating_sub(start).div_ceil(width);
    if slots <= 1 || n <= 1 {
        return end;
    }
    let (mut lo, mut hi) = (0, n - 1);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if capacity(slots, mid) < n {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let split = capacity(slots, lo).min(n - capacity(slots - 1, lo));
    start + split * width
}

struct Tape {
    grid: Vec<Record>,
    marks: Vec<Mark>,
    window: Vec<Frame>,
    width: usize,
}

impl Tape {
    fn width(schedule: Option<CheckpointSchedule>) -> Result<usize> {
        let Some(schedule) = schedule else {
            return Ok(usize::MAX);
        };
        let slots = schedule.max_checkpoints();
        // The schedule exposes its budget but keeps the mode private.
        // Compare both constructors in this build without parsing field
        // names or assuming a layout. Reject an ambiguous representation.
        let selected = format!("{schedule:?}");
        let bounded = format!("{:?}", CheckpointSchedule::new(slots)?);
        let direct = format!("{:?}", CheckpointSchedule::single_sweep(slots)?);
        match (selected == bounded, selected == direct) {
            (true, false) => Ok(slots),
            (false, true) => Ok(usize::MAX),
            _ => Err(error("ambiguous OSDI adjoint checkpoint schedule")),
        }
    }

    fn record(
        &mut self,
        recorder: &mut Recorder,
        sim: &mut Simulator,
        objective: &mut Measurement,
        result: &mut Sensitivity,
    ) -> Result<()> {
        // A rejected step can invalidate the predicted horizon. The reverse
        // sweep always reschedules against the actual number of acceptances.
        let h = sim.config.initial_step.min(sim.config.max_step);
        let hint = (((recorder.stop - sim.time) / h).ceil() as usize).max(1);
        let mut next = 0;
        while sim.time < recorder.stop {
            let i = self.grid.len();
            if i == next && i < hint && self.width != usize::MAX {
                next = next_mark(i, hint, self.width, self.width - self.marks.len());
                self.marks.push(Mark::new(i, sim, &recorder.bank)?);
            }
            if self.window.len() == self.width {
                self.window.clear();
            }
            let (r, frame) = recorder.step(sim, Some(objective))?;
            word(&mut result.trajectory, r.digest);
            self.grid.push(r);
            self.window.push(frame);
            result.peak_buffered_steps = result.peak_buffered_steps.max(self.window.len());
        }
        result.forward_steps = self.grid.len();
        result.peak_checkpoints = self.marks.len();
        result.value = objective.value()?;
        Ok(())
    }

    fn reverse(
        &mut self,
        recorder: &mut Recorder,
        sim: &Simulator,
        sweep: &mut Reverse<'_>,
    ) -> Result<()> {
        sweep.result.reverse_sweeps += 1;
        let mut end = sweep.window(
            &sim.circuit,
            &recorder.bank,
            &self.grid,
            self.grid.len(),
            &mut self.window,
        )?;
        if end == 0 {
            return Ok(());
        }
        // A memoryless native worker has its own topology identity. Start
        // each window through the isolated replay API instead of restoring
        // a caller-owned mark directly on that worker. Reuse its scratch.
        let mut workspace = None;
        while end > 0 {
            while self.marks.last().is_some_and(|m| m.index >= end) {
                self.marks.pop();
            }
            let mark = self
                .marks
                .last()
                .ok_or_else(|| error("missing shadow checkpoint"))?;
            recorder.bank.restore(&mark.shadows)?;
            let start = mark.index;
            let state = mark.sim.clone();
            sim.with_isolated_replay(&state, &mut workspace, |replay| {
                let mut next = next_mark(start, end, self.width, self.width + 1 - self.marks.len());
                for i in start..end {
                    if i == next {
                        next = next_mark(i, end, self.width, self.width - self.marks.len());
                        self.marks.push(Mark::new(i, replay, &recorder.bank)?);
                        sweep.result.peak_checkpoints =
                            sweep.result.peak_checkpoints.max(self.marks.len());
                    }
                    let (r, frame) = recorder.step(replay, None)?;
                    sweep.result.replayed_steps += 1;
                    let original = self.grid[i];
                    if r.prior.map(f64::to_bits) != original.prior.map(f64::to_bits)
                        || r.start.to_bits() != original.start.to_bits()
                        || r.end.to_bits() != original.end.to_bits()
                        || r.method != original.method
                        || r.digest != original.digest
                        || r.tangents != original.tangents
                    {
                        return Err(error(format!(
                            "OSDI shadow replay diverged at step {i}, t={}",
                            original.end
                        )));
                    }
                    if end - i <= self.width {
                        self.window.push(frame);
                    }
                }
                end = sweep.window(
                    &replay.circuit,
                    &recorder.bank,
                    &self.grid,
                    end,
                    &mut self.window,
                )?;
                Ok(())
            })?;
        }
        Ok(())
    }
}

/// Advance to `stop` and differentiate a scalar endpoint or linearly
/// interpolated objective. Model parameters have per-instance scope, as in
/// [crate::adjoint::ScopedParam]. The local half-step and twice that step
/// are both evaluated. No perturbed circuit is solved. Direct and binomial
/// recording contract the same stages in reverse chronological order.
///
/// Start from an unclamped initial DC solve. Discontinuous projections,
/// active limiters, opaque iteration history and delay laws are rejected.
/// Uses the solver's exact replay policy (bypass off and chord depth one).
/// The final accepted simulator state remains available after the sweep.
/// A mid-run error leaves `sim` advanced to its last accepted forward point.
pub fn transient_sensitivity(
    sim: &mut Simulator,
    stop: f64,
    objective: TransientObjective,
    params: &[TransientParameter],
    options: Options<'_>,
) -> Result<Sensitivity> {
    crate::adjoint::check_adjoint_start(sim)?;
    let c = &sim.circuit;
    if !stop.is_finite()
        || stop <= sim.time
        || !sim.time.is_finite()
        || !sim.at_initial_dc()
        || !c.dc_clamps().is_empty()
        || c.initial_source_jump()
    {
        return Err(error(
            "OSDI adjoint requires an unclamped initial DC point and finite forward interval",
        ));
    }
    if sim.config.osdi_workers == 0
        || !c.supports_adjoint()
        || c.has_delay_history()
        || !c.switches.is_empty()
        || !sim.guards.is_empty()
        || c.native_events()
        || c.native_final_step()
        || sim.config.white_noise_seed.is_some()
        || sim.config.tral.is_some()
        || c.tral.is_some()
        || matches!(c.reduced_preset, Some(ReducedPreset::Mx { .. }))
        || matches!(objective, TransientObjective::Crossing { .. })
    {
        return Err(error(
            "OSDI adjoint requires smooth deterministic stages and an endpoint objective",
        ));
    }
    let n = sim.x.len();
    let width = Tape::width(options.schedule)?;
    let mut objective = Measurement::new(objective, sim.time, stop, n)?;
    let (bank, gradients) = Bank::new(sim, params, options.bias_independent_accept)?;
    sim.prepare_adjoint_replay()?;
    let mut recorder = Recorder {
        bank,
        workspace: None,
        stop,
    };
    let mut result = Sensitivity {
        value: 0.,
        gradients,
        forward_steps: 0,
        replayed_steps: 0,
        peak_checkpoints: 0,
        peak_buffered_steps: 0,
        reverse_sweeps: 0,
        transpose_solves: 0,
        trajectory: FNV_OFFSET,
    };
    let (dc, start) = recorder.initial(sim, &mut result.trajectory)?;
    let mut tape = Tape {
        grid: Vec::new(),
        marks: Vec::new(),
        window: Vec::new(),
        width,
    };
    tape.record(&mut recorder, sim, &mut objective, &mut result)?;
    let mut sweep = Reverse {
        params,
        objective,
        result,
        pending: vec![(0., 0.); n],
        older: vec![(0., 0.); n],
        work: vec![0.; n],
        lu: PencilLu::new(),
    };
    tape.reverse(&mut recorder, sim, &mut sweep)?;
    sweep.initial(&sim.circuit, &recorder.bank, tape.grid[0].end, dc, start)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adjoint::{ParamScope, ScopedParam};
    use crate::{CircuitBuilder, Config, DeckModelCache, Source};
    use std::{path::Path, sync::OnceLock};

    const STOP: f64 = 1.;
    const BASE: [f64; 9] = [350., 160., 1e-3, 7e-4, 1.2e-6, 1e-6, 0.025, 80000., 1e11];

    #[test]
    fn sens_cancellation_allowance_is_local_and_still_rejects_kinks() {
        let axis = Axis {
            column: 0,
            instance: 0,
            first: 0,
            spans: [2., 4.],
        };
        let noisy = [1e-14 + 1e-17, -1e-14, 2e-14, -2e-14];
        assert!(axis.partial(0., noisy, 0.).is_err());
        let slope = axis.partial(0., noisy, 0.01).unwrap();
        assert!((slope - 1e-14).abs() < 1e-17);
        assert!(axis
            .partial(0., [1e-14, 1e-14, 2e-14, 2e-14], 0.01)
            .is_err());
    }

    fn parameters() -> Vec<TransientParameter> {
        let mut axes: Vec<_> = ["RD", "RG", "CD", "CG"]
            .into_iter()
            .map(|name| TransientParameter::Primitive(name.into()))
            .collect();
        for (instance, scope, name) in [
            (0, ParamScope::Instance, "w"),
            (0, ParamScope::Instance, "l"),
            (0, ParamScope::Model, "delvto"),
            (1, ParamScope::Model, "R"),
            (2, ParamScope::Model, "nqsmod"),
        ] {
            axes.push(
                ScopedParam {
                    instance,
                    name: name.into(),
                    step: BASE[axes.len()] * 1e-4,
                    scope,
                }
                .into(),
            );
        }
        axes
    }

    // Three compiled in-tree descriptors. mos4 has a private drain, a
    // registered fetlim state and different DC and TRAN current laws.
    // resistor_2 stores the number of accepted steps in opaque bytes.
    // The family fixture's model parameter changes only its gate charge.
    fn circuit(v: [f64; 9], workers: usize, method: Method) -> Result<(Simulator, Node)> {
        static CACHE: OnceLock<DeckModelCache> = OnceLock::new();
        const FIXTURES: [&str; 3] = ["mos4", "step400", "family"];
        let cache = CACHE.get_or_init(|| {
            let mut cache = DeckModelCache::default();
            for fixture in FIXTURES {
                let lib = CircuitBuilder::mock_osdi_library(fixture).unwrap();
                cache.register_library(Path::new(fixture), &lib);
            }
            cache
        });
        let mut b = CircuitBuilder::new();
        for fixture in FIXTURES {
            cache.attach_registered(&mut b, Path::new(fixture))?;
        }
        b.set_osdi_bypass(false);
        b.set_newton_tolerances(1e-11, 1e-15, 1e-13)?;
        let d = b.node("d");
        let g = b.node("g");
        let supply = b.node("supply");
        let input = b.node("input");
        b.voltage(supply, GROUND, Source::Dc(1.05));
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.60), (0.625, 0.87), (1., 0.72)]),
        );
        b.resistor(supply, d, v[0]);
        b.record_sens_primitive("RD", 'r', None);
        b.resistor(input, g, v[1]);
        b.record_sens_primitive("RG", 'r', None);
        b.capacitor(d, GROUND, v[2]);
        b.record_sens_primitive("CD", 'c', None);
        b.capacitor(g, GROUND, v[3]);
        b.record_sens_primitive("CG", 'c', None);
        b.add_osdi_instance(
            "mos4",
            &[("delvto".into(), v[6])],
            &[],
            &[
                ("w".into(), v[4]),
                ("l".into(), v[5]),
                ("rd".into(), 17.),
                ("stateful_mode".into(), 4.),
            ],
            &[d, g, GROUND, GROUND],
            27.,
        )?;
        b.add_osdi_instance(
            "resistor_2",
            &[("R".into(), v[7])],
            &[],
            &[],
            &[d, GROUND],
            27.,
        )?;
        b.add_osdi_instance(
            "bsimcmg_va",
            &[("nqsmod".into(), v[8])],
            &[],
            &[],
            &[d, g, GROUND, GROUND, GROUND],
            27.,
        )?;
        let config = Config {
            method,
            osdi_workers: workers,
            adaptive: false,
            initial_step: 1. / 32.,
            max_step: 1. / 32.,
            ..Config::default()
        };
        Ok((Simulator::new(b.build()?, config, vec![], true)?, d))
    }

    fn run(
        workers: usize,
        slots: Option<usize>,
        count: usize,
        method: Method,
    ) -> Result<(Simulator, Sensitivity)> {
        let (mut sim, d) = circuit(BASE, workers, method)?;
        assert!(!sim.circuit.periodic_memoryless());
        assert!(sim.circuit.check_checkpointed_adjoint().is_err());
        assert_eq!(sim.accepted_osdi_states(0).unwrap().len(), 1);
        assert!(sim
            .circuit
            .native_snapshot()
            .unwrap()
            .iter()
            .any(|(i, s)| *i == 1 && !s.inst_bytes().is_empty()));
        let result = transient_sensitivity(
            &mut sim,
            STOP,
            TransientObjective::Terminal(d),
            &parameters()[..count],
            Options {
                schedule: slots.map(CheckpointSchedule::new).transpose()?,
                bias_independent_accept: &[1],
            },
        )?;
        assert_eq!(sim.time, STOP);
        assert_eq!(result.gradients.len(), count);
        assert_eq!(sim.voltage(d).to_bits(), result.value.to_bits());
        Ok((sim, result))
    }

    fn compare(a: &Sensitivity, b: &Sensitivity) {
        assert_eq!(a.value.to_bits(), b.value.to_bits());
        assert_eq!(a.trajectory, b.trajectory);
        assert_eq!(a.forward_steps, b.forward_steps);
        assert_eq!(a.transpose_solves, b.transpose_solves);
        for (x, y) in a.gradients.iter().zip(&b.gradients) {
            assert_eq!(x.nominal.to_bits(), y.nominal.to_bits());
            assert_eq!(x.derivative.to_bits(), y.derivative.to_bits());
        }
    }

    fn oracle(index: usize, fraction: f64, method: Method, runs: &mut usize) -> Result<f64> {
        let delta = BASE[index] * fraction;
        let mut terminal = |p| -> Result<f64> {
            let mut v = BASE;
            v[index] = p;
            let (mut sim, d) = circuit(v, 1, method)?;
            sim.advance(STOP)?;
            *runs += 1;
            Ok(sim.voltage(d))
        };
        let (hi, lo) = (BASE[index] + delta, BASE[index] - delta);
        Ok((terminal(hi)? - terminal(lo)?) / (hi - lo))
    }

    #[test]
    fn static_charge_is_not_a_transient_initial_condition() -> Result<()> {
        let solve = |workers, mode| -> Result<_> {
            let mut b = CircuitBuilder::with_mock_model("mos4")?;
            let [d, g, supply] = ["d", "g", "supply"].map(|name| b.node(name));
            b.voltage(supply, GROUND, Source::Dc(1.));
            b.voltage(g, GROUND, Source::Pwl(vec![(0., 0.), (1., 0.8)]));
            b.resistor(supply, d, 500.);
            b.capacitor(d, GROUND, 1e-3);
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &[
                    ("w".into(), 1e-6),
                    ("rd".into(), 8.),
                    ("stateful_mode".into(), mode),
                ],
                &[d, g, GROUND, GROUND],
                27.,
            )?;
            let config = Config {
                osdi_workers: workers,
                adaptive: false,
                initial_step: 1. / 32.,
                max_step: 1. / 32.,
                ..Config::default()
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
            let w = ScopedParam {
                instance: 0,
                name: "w".into(),
                scope: ParamScope::Instance,
                step: 1e-10,
            };
            transient_sensitivity(
                &mut sim,
                STOP,
                TransientObjective::Terminal(d),
                &[w.into()],
                Options::default(),
            )
        };
        let reference = solve(1, 0.)?;
        assert!(reference.gradients[0].derivative < 0.);
        let one = solve(1, 6.)?;
        assert_eq!(
            one.gradients[0].derivative.to_bits(),
            reference.gradients[0].derivative.to_bits()
        );
        for workers in [4, 8] {
            compare(&one, &solve(workers, 6.)?);
        }
        Ok(())
    }

    #[test]
    fn stateful_multi_parameter_two_step_central_fd() -> Result<()> {
        let method = Method::TrBdf2;
        let (_, tape) = run(1, None, BASE.len(), method)?;
        let (_, revolve) = run(1, Some(3), BASE.len(), method)?;
        compare(&tape, &revolve);
        assert_eq!(tape.replayed_steps, 0);
        assert_eq!(revolve.peak_checkpoints, 3);
        assert_eq!(revolve.peak_buffered_steps, 3);
        assert!(revolve.replayed_steps > revolve.forward_steps);
        let mut runs = 0;
        for (i, (p, g)) in parameters().iter().zip(&revolve.gradients).enumerate() {
            assert_eq!(g.nominal, BASE[i]);
            for step in [2e-4, 5e-5] {
                let fd = oracle(i, step, method, &mut runs)?;
                let rel = ((g.derivative - fd) / fd).abs();
                println!(
                    "{p:?} h/p={step:e} adj={:.12e} fd={fd:.12e} rel={rel:.3e}",
                    g.derivative
                );
                assert!(fd.is_finite() && fd != 0. && rel <= 1e-6, "{p:?} rel={rel}");
            }
        }
        assert_eq!(runs, 4 * BASE.len());
        Ok(())
    }

    #[test]
    fn deterministic_workers_forward_invariance_and_solve_counts() -> Result<()> {
        let method = Method::BackwardEuler;
        let (mut plain, _) = circuit(BASE, 1, method)?;
        plain.advance(STOP)?;
        let (_, one) = run(1, Some(2), 1, method)?;
        let (mut a, all) = run(1, Some(2), BASE.len(), method)?;
        let (mut b, four) = run(4, Some(2), BASE.len(), method)?;
        compare(&one, &all);
        compare(&all, &four);
        assert_eq!(one.replayed_steps, all.replayed_steps);
        assert_eq!(all.replayed_steps, four.replayed_steps);
        assert_eq!(all.transpose_solves, all.forward_steps + 1);
        assert_eq!(one.reverse_sweeps, 1);
        assert_eq!(all.reverse_sweeps, 1);
        for sim in [&a, &b] {
            assert_eq!(
                plain.trajectory_digest().unwrap(),
                sim.trajectory_digest().unwrap()
            );
            assert!(same(&plain.x, &sim.x));
            assert!(same(plain.accepted_charge(), sim.accepted_charge()));
            assert!(same(plain.accepted_qdot(), sim.accepted_qdot()));
            assert!(same(
                plain.accepted_osdi_states(0).unwrap(),
                sim.accepted_osdi_states(0).unwrap()
            ));
        }
        // Continuation detects an accepted-state image left behind by replay.
        for sim in [&mut plain, &mut a, &mut b] {
            sim.advance(STOP + 0.125)?;
        }
        assert!(same(&plain.x, &a.x) && same(&plain.x, &b.x));
        let mut runs = 0;
        for (i, g) in all.gradients.iter().enumerate() {
            let fd = oracle(i, 5e-5, method, &mut runs)?;
            assert!(((g.derivative - fd) / fd).abs() <= 1e-6, "column {i}");
        }
        assert_eq!(runs, 2 * BASE.len());
        println!("P=1 and P={} each used {} sweep, {} transpose solves and {} replayed steps, FD used {runs} transients",
            BASE.len(), all.reverse_sweeps, all.transpose_solves, all.replayed_steps);
        Ok(())
    }

    #[test]
    fn charge_history_and_method_restarts_match_independent_transients() -> Result<()> {
        for method in [Method::Gear2, Method::SpiceTrap, Method::Trapezoidal] {
            let (_, tape) = run(1, None, BASE.len(), method)?;
            let (_, checkpointed) = run(1, Some(3), BASE.len(), method)?;
            compare(&tape, &checkpointed);
            // Exercise a passive, the MOS current, the accept callback and
            // the charge-only model parameter across the PWL corner.
            let mut runs = 0;
            for i in [2, 4, 7, 8] {
                let fd = oracle(i, 5e-5, method, &mut runs)?;
                let rel = ((checkpointed.gradients[i].derivative - fd) / fd).abs();
                assert!(rel <= 1e-6, "{method:?} column {i} rel={rel}");
            }
            assert_eq!(runs, 8);
        }
        Ok(())
    }

    #[test]
    fn extra_shadow_accept_diverges_without_registered_states() -> Result<()> {
        let (mut sim, _) = circuit(BASE, 1, Method::TrBdf2)?;
        let (bank, _) = Bank::new(&sim, &parameters(), &[1])?;
        sim.prepare_adjoint_replay()?;
        let mut recorder = Recorder {
            bank,
            workspace: None,
            stop: STOP,
        };
        let mut digest = FNV_OFFSET;
        recorder.initial(&sim, &mut digest)?;

        // Only step400's nominal shadow accepts this extra endpoint. Its
        // hidden counter changes even though both state slices stay empty.
        let h = sim.config.initial_step;
        let shadow = &mut recorder.bank.lanes[1];
        shadow.advance(
            Bias {
                time: h,
                x: &sim.x,
                flags: ANALYSIS_TRAN,
                origin: Some(sim.time),
                commit: true,
            },
            None,
        )?;
        assert!(shadow.arena.state_slice().is_empty());
        assert!(sim.accepted_osdi_states(1).unwrap().is_empty());
        let err = recorder.step(&mut sim, None).err().unwrap();
        let expected = format!(
            "shadow state diverged from simulator at instance 1, t={}",
            GAMMA * h
        );
        assert!(err.to_string().contains(&expected), "{err}");
        assert_eq!(sim.time, h);
        Ok(())
    }

    #[test]
    fn rejects_undeclared_history_discrete_axes_and_limiter_transitions() -> Result<()> {
        let (mut sim, d) = circuit(BASE, 1, Method::BackwardEuler)?;
        let output = TransientObjective::Terminal(d);
        let err = transient_sensitivity(&mut sim, STOP, output, &parameters(), Options::default())
            .unwrap_err();
        assert!(err.to_string().contains("undeclared accept"), "{err}");
        let discrete = ScopedParam {
            instance: 0,
            name: "stateful_mode".into(),
            scope: ParamScope::Instance,
            step: 0.1,
        };
        let opts = Options {
            bias_independent_accept: &[1],
            ..Options::default()
        };
        assert!(transient_sensitivity(&mut sim, STOP, output, &[discrete.into()], opts).is_err());
        assert_eq!(sim.time, 0.);

        // This mode remembers the previous trial gate voltage in private
        // bytes, changing the next current even on the unlimited branch.
        let opaque = sim
            .circuit
            .worker_clone_with_recipe(&[(0, "stateful_mode", 2.)])?;
        let (arena, gmin) = opaque.adjoint_osdi_cards().next().unwrap()?;
        assert!(Lane::new(0, arena, gmin, false, sim.x.len()).is_err());

        // A 5 V gate jump crosses fetlim even though repeated Newton
        // evaluations could eventually produce an unlimited endpoint.
        let (mut bank, _) = Bank::new(&sim, &parameters(), &[1])?;
        let mut x = sim.x.to_vec();
        let gate = sim.circuit.node("g").unwrap();
        x[gate.0] = 5.;
        let x = x.into();
        let trial = Bias {
            time: 0.125,
            x: &x,
            flags: ANALYSIS_TRAN,
            origin: Some(0.),
            commit: true,
        };
        let mut digest = FNV_OFFSET;
        let err = bank.advance(&sim.circuit, trial, &mut digest).unwrap_err();
        assert!(err.to_string().contains("limiting transition"), "{err}");
        Ok(())
    }

    #[test]
    fn projected_meter_current_cannot_seed_a_sample_at_a_corner() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let input = b.node("in");
        let pin = b.node("pin");
        let meter = b.voltage(pin, input, Source::Dc(0.));
        b.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.), (0.5, 0.), (1., 1.)]),
        );
        b.capacitor(pin, GROUND, 1e-3);
        b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
        let c = b.build()?;
        let sample = |node| {
            let config = Config {
                method: Method::TrBdf2,
                adaptive: true,
                initial_step: 0.1,
                max_step: 0.1,
                ..Config::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            transient_sensitivity(
                &mut sim,
                1.,
                TransientObjective::Sample { node, time: 0.5 },
                &[],
                Options::default(),
            )
        };
        assert_eq!(sample(pin)?.value, 0.);
        let err = sample(meter).unwrap_err();
        assert!(err.to_string().contains("unsupported event or projection"));
        Ok(())
    }

    #[test]
    fn bound_step_rejection_replays_across_single_slot_windows() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("limit_history")?;
        b.set_osdi_bypass(false);
        let pin = b.node("pin");
        let out = b.node("out");
        b.voltage(
            pin,
            GROUND,
            Source::Pwl(vec![(0., 0.125), (2., 0.4), (4., 1.)]),
        );
        b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.resistor(pin, out, 1000.);
        b.record_sens_primitive("r", 'r', None);
        b.capacitor(out, GROUND, 0.001);
        let c = b.build()?;
        let run = |schedule| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                ..Config::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            let result = transient_sensitivity(
                &mut sim,
                4.,
                TransientObjective::Terminal(out),
                &[TransientParameter::Primitive("r".into())],
                Options {
                    schedule,
                    ..Options::default()
                },
            )?;
            assert_eq!(sim.stats.rejection_reasons.bound_step, 1);
            assert_eq!(result.forward_steps, 5);
            assert_eq!(sim.accepted_osdi_states(0).unwrap().len(), 3);
            Ok(result)
        };
        let tape = run(None)?;
        let direct = run(Some(CheckpointSchedule::single_sweep(1)?))?;
        compare(&tape, &direct);
        assert_eq!(direct.reverse_sweeps, 1);
        assert_eq!(direct.replayed_steps, 0);
        assert_eq!(direct.peak_checkpoints, 0);
        assert_eq!(direct.peak_buffered_steps, direct.forward_steps);
        let one = run(Some(CheckpointSchedule::new(1)?))?;
        compare(&tape, &one);
        assert_eq!(one.peak_checkpoints, 1);
        assert_eq!(one.replayed_steps, 10);
        Ok(())
    }

    #[test]
    fn every_mark_replays_native_laws_and_jacobians_bit_for_bit() -> Result<()> {
        let (mut sim, _) = circuit(BASE, 1, Method::Gear2)?;
        let (mut plain, _) = circuit(BASE, 1, Method::Gear2)?;
        let (bank, _) = Bank::new(&sim, &parameters(), &[1])?;
        let mut recorder = Recorder {
            bank,
            workspace: None,
            stop: STOP,
        };
        let mut digest = FNV_OFFSET;
        recorder.initial(&sim, &mut digest)?;
        let observe = |recorder: &mut Recorder, sim: &mut Simulator| -> Result<_> {
            let (record, frame) = recorder.step(sim, None)?;
            let mut bits = vec![record.end.to_bits(), record.digest, record.tangents];
            for v in [sim.x.as_ref(), sim.accepted_charge(), sim.accepted_qdot()] {
                bits.extend(v.iter().map(|x| x.to_bits()));
            }
            for lane in &recorder.bank.lanes {
                bits.extend(lane.law.f.iter().chain(&lane.law.q).map(|v| v.to_bits()));
                bits.extend_from_slice(&lane.law.jacobian_bits);
                bits.extend(lane.arena.state_slice().iter().map(|v| v.to_bits()));
            }
            for matrix in [&frame.end.g, &frame.end.c] {
                for i in 0..matrix.dim() {
                    bits.extend(matrix.row(i).iter().map(|&(_, v)| v.to_bits()));
                }
            }
            Ok(bits)
        };
        let mut marks = Vec::new();
        let mut raw = Vec::new();
        while sim.time < STOP {
            marks.push(Mark::new(marks.len(), &sim, &recorder.bank)?);
            raw.push(observe(&mut recorder, &mut sim)?);
            plain.step(STOP)?;
            assert_eq!(plain.time.to_bits(), sim.time.to_bits());
            assert!(same(&plain.x, &sim.x));
            assert!(same(plain.accepted_charge(), sim.accepted_charge()));
            assert!(same(plain.accepted_qdot(), sim.accepted_qdot()));
        }
        // Test the restoration primitive independently of the sweep's
        // scalar digests, including multiple steps after every restore.
        for mark in marks.iter().rev() {
            sim.restore(&mark.sim)?;
            recorder.bank.restore(&mark.shadows)?;
            for expected in &raw[mark.index..] {
                assert_eq!(&observe(&mut recorder, &mut sim)?, expected);
            }
        }
        Ok(())
    }
}
