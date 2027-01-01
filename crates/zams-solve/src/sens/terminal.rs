//! Terminal-only replay. A checkpoint carries the controller and a running
//! digest. No accepted-step record has to survive its replay window.
use super::*;
use crate::adjoint::{AdjointPool, TransientParameter};
use crate::checkpoint_sens::{AnchorAdjoints, NativeColumn, TralStage, TralStep, TralTrace};
use crate::{
    checkpointed_transient_sensitivity, fnv1a, hash_state, CheckpointSchedule,
    CheckpointSensitivity, DenseStep, Method, SimSnapshot, Simulator, FNV_OFFSET, GAMMA,
};
use std::sync::Arc;

struct Mark {
    index: usize,
    state: Arc<SimSnapshot>,
    digest: u64,
}

struct Frame {
    step: DenseStep,
    previous: Option<(f64, Arc<[f64]>)>,
    tral: TralStep,
}

// Saving a checkpoint clears the reduced retry factor. Match the every-step
// recording even at steps where we omit a snapshot. TRAL with reduced Newton
// always replays from entry and keeps the live factors between steps.
fn prepare_step(sim: &Simulator) {
    if sim.circuit.reduced_newton && !sim.circuit.tral_enabled() && sim.config.tral.is_none() {
        sim.circuit.clear_reduced_retry();
    }
}

fn advance(
    sim: &mut Simulator,
    stop: f64,
    trace: &mut TralTrace,
    digest: &mut u64,
) -> Result<Frame> {
    prepare_step(sim);
    let previous = sim.previous_charge_sample().map(|s| (s.time, s.x.clone()));
    let (step, events, tral) = trace.advance(sim, stop)?;
    if !(step.end - step.start).is_finite() || step.end <= step.start {
        return Err(error("invalid step in checkpointed transient"));
    }
    crate::checkpoint_sens::check_adjoint_endpoint(sim, &step)?;
    // Verify the whole interval at the next mark, including retries' method
    // choices and events, even when trajectory observation is disabled.
    *digest = fnv1a(*digest, &[step.method as u8]);
    *digest = hash_state(*digest, step.end, &step.last);
    if step.method == Method::TrBdf2 {
        *digest = hash_state(*digest, step.middle, &step.stage);
    }
    for event in events {
        *digest = fnv1a(*digest, &event.time.to_le_bytes());
        *digest = fnv1a(*digest, &event.part.to_le_bytes());
        *digest = fnv1a(*digest, &event.slot.to_le_bytes());
        *digest = fnv1a(*digest, &event.driver.net.0.to_le_bytes());
        *digest = fnv1a(*digest, &event.driver.ordinal.to_le_bytes());
        *digest = fnv1a(*digest, &[event.value as u8]);
    }
    Ok(Frame {
        step,
        previous,
        tral,
    })
}

// Thin the forward marks in place as the unknown horizon grows. Reserve
// half the slots to refill the gaps in reverse, one interval at a time.
struct Replay {
    sim: Simulator,
    stop: f64,
    width: usize,
    stride: usize,
    marks: Vec<Mark>,
    local: Vec<Mark>,
    digest: u64,
}

impl Replay {
    fn record(
        sim: &mut Simulator,
        stop: f64,
        width: usize,
        entry: Arc<SimSnapshot>,
        result: &mut CheckpointSensitivity,
    ) -> Result<Self> {
        let circuit = sim.circuit.clone();
        let mut trace = TralTrace::new(sim)?;
        let mut digest = FNV_OFFSET;
        let mut marks = vec![Mark {
            index: 0,
            state: entry,
            digest,
        }];
        // An affine anchor's origin lives in TralTrace. Restore from entry
        // so every latent hit sees its original anchor.
        let from_entry =
            circuit.tral_enabled() || (sim.config.tral.is_some() && sim.needs_window_replay());
        let mut stride = if from_entry || width == 1 {
            usize::MAX
        } else {
            width
        };
        let mut steps = 0usize;
        while sim.time < stop {
            if steps != 0 && steps.is_multiple_of(stride) {
                if marks.len() >= width.div_ceil(2) {
                    stride = stride.saturating_mul(2);
                    marks.retain(|m| m.index.is_multiple_of(stride));
                }
                if steps.is_multiple_of(stride) {
                    marks.push(Mark {
                        index: steps,
                        state: sim.snapshot()?,
                        digest,
                    });
                    result.peak_checkpoints = result.peak_checkpoints.max(marks.len());
                }
            }
            let frame = advance(sim, stop, &mut trace, &mut digest)?;
            sim.recycle_step(frame.step);
            if !circuit.same_devices(&sim.circuit) {
                return Err(error("switch jump inside checkpointed adjoint interval"));
            }
            steps += 1;
        }
        result.forward_steps = steps;
        Ok(Self {
            sim: sim.replay(&marks[0].state)?,
            stop,
            width,
            stride,
            marks,
            local: Vec::new(),
            digest,
        })
    }

    fn window(&mut self, start: usize, result: &mut CheckpointSensitivity) -> Result<Vec<Frame>> {
        let end = (start + self.width).min(result.forward_steps);
        let block = start / self.stride;
        let base = &self.marks[block];
        if self
            .local
            .first()
            .is_some_and(|m| m.index / self.stride != block)
        {
            self.local.clear();
        }
        // Each interior checkpoint splits one more interval. The base
        // checkpoint is already counted in marks.
        let slots = self.width - self.marks.len();
        let spacing = self.stride.div_ceil(self.width).div_ceil(slots + 1);
        let i = self.local.partition_point(|m| m.index <= start);
        let mark = self.local[..i].last().unwrap_or(base);
        let mut digest = mark.digest;
        let mut cursor = mark.index;
        self.sim.restore(&mark.state)?;
        let mut trace = TralTrace::new(&self.sim)?;
        result.replayed_steps += end - cursor;
        let mut frames = Vec::with_capacity(end - start);
        while cursor < end {
            let frame = advance(&mut self.sim, self.stop, &mut trace, &mut digest)?;
            if cursor >= start {
                frames.push(frame);
            } else {
                self.sim.recycle_step(frame.step);
            }
            cursor += 1;
            if cursor <= start
                && self.stride != usize::MAX
                && (cursor - base.index).is_multiple_of(self.width * spacing)
                && self.local.len() < slots
            {
                self.local.push(Mark {
                    index: cursor,
                    state: self.sim.snapshot()?,
                    digest,
                });
                result.peak_checkpoints = result
                    .peak_checkpoints
                    .max(self.marks.len() + self.local.len());
            }
        }
        result.peak_replay_window = result.peak_replay_window.max(frames.len());
        let next = self
            .local
            .get(i)
            .filter(|m| m.index == end)
            .or_else(|| self.marks.get(block + 1).filter(|m| m.index == end));
        if next.is_some_and(|m| m.digest != digest)
            || (end == result.forward_steps && digest != self.digest)
        {
            return Err(error("checkpoint replay diverged from forward trajectory"));
        }
        Ok(frames)
    }
}

type Jacobians = (Matrix, Matrix);

#[derive(Clone)]
struct Pullback {
    rhs: Vec<f64>,
    weights: Vec<(f64, f64)>,
}

impl Pullback {
    fn zero(n: usize) -> Self {
        Self {
            rhs: vec![0.; n],
            weights: vec![(0., 0.); n],
        }
    }

    // Match the row and multiply order of the accepted-grid adjoint.
    fn history(&mut self, (f, q): &Jacobians, lambda: &[f64], charge: f64, flow: f64) {
        for (i, &l) in lambda.iter().enumerate() {
            self.weights[i].0 -= flow * l;
            self.weights[i].1 += charge * l;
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

#[derive(Clone)]
struct Boundary {
    current: Pullback,
    older: Pullback,
    anchors: AnchorAdjoints,
}

struct Sample {
    time: f64,
    x: Arc<[f64]>,
    flags: u32,
    weights: Vec<(f64, f64)>,
    tral: TralStage,
    affine: Option<Vec<(f64, f64)>>,
    ramp_start: Option<f64>,
}

struct Sweep<'a> {
    replay: Replay,
    circuit: Circuit,
    pool: AdjointPool,
    lu: Option<Arc<AdjointLu>>,
    last_alpha: Option<f64>,
    reverse_order: bool,
    work: Vec<f64>,
    params: &'a [TransientParameter],
    result: CheckpointSensitivity,
    dc: bool,
}

impl Sweep<'_> {
    fn solve_stage(
        &mut self,
        pull: &mut Pullback,
        mut matrices: Cow<'_, Jacobians>,
        alpha: f64,
        tral: &TralStage,
        step: usize,
        anchors: &mut AnchorAdjoints,
    ) -> Result<Option<Vec<(f64, f64)>>> {
        if !tral.is_empty() {
            tral.patch(matrices.to_mut());
            tral.history(&pull.weights, &mut pull.rhs);
        }
        if !alpha.is_finite() || pull.rhs.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite checkpointed adjoint RHS or coefficient"));
        }
        if self.last_alpha != Some(alpha) {
            self.lu = Some(
                self.pool
                    .reuse(&matrices.0, &matrices.1, alpha, self.lu.take())?,
            );
            self.last_alpha = self.circuit.core.passive_rlc.then_some(alpha);
        }
        self.lu
            .as_ref()
            .unwrap()
            .solve_transpose(&mut pull.rhs, &mut self.work)?;
        for (&l, w) in pull.rhs.iter().zip(&mut pull.weights) {
            w.0 -= l;
            w.1 -= alpha * l;
            if !w.0.is_finite() || !w.1.is_finite() {
                return Err(error("non-finite checkpointed adjoint"));
            }
        }
        self.result.reverse_stages += 1;
        let affine = tral.solve_weights(&pull.rhs, alpha);
        tral.propagate(step, affine.as_deref().unwrap_or(&pull.weights), anchors);
        Ok(affine)
    }

    fn reverse(&mut self, window: usize, seed: &mut Boundary, contract: bool) -> Result<()> {
        let start = window * self.replay.width;
        let frames = self.replay.window(start, &mut self.result)?;
        let c = self.circuit.clone();
        let constant = c
            .core
            .passive_rlc
            .then(|| c.transient_jacobians(frames[0].step.start, &frames[0].step.first))
            .transpose()?;
        let jacobians = |t, x: &[f64]| match &constant {
            Some(m) => Ok(Cow::Borrowed(m)),
            None => c.transient_jacobians(t, x).map(Cow::Owned),
        };
        let mut samples = Vec::new();
        let mut cached = None;
        for (offset, frame) in frames.into_iter().enumerate().rev() {
            let index = start + offset;
            let step = frame.step;
            let h = step.end - step.start;
            let stationary = crate::adjoint::stationary_tr_bdf2(&step);
            let (alpha, back) = match step.method {
                Method::TrBdf2 => (2. / (GAMMA * h), 0.),
                Method::BackwardEuler => (1. / h, 0.),
                Method::SpiceTrap | Method::Trapezoidal => (2. / h, 0.),
                Method::Gear2 => {
                    let (t, _) = frame
                        .previous
                        .as_ref()
                        .ok_or_else(|| error("missing Gear history"))?;
                    crate::integrate::gear_coefficients(h, step.start - t)
                }
            };
            let n = step.first.len();
            let left = std::mem::replace(&mut seed.older, Pullback::zero(n));
            let mut end = std::mem::replace(&mut seed.current, left);
            // TralTrace first captures origins at accepted step 1.
            // TralStage::propagate excludes targets at or before entry.
            seed.anchors.apply(index + 1, &mut end.rhs);
            let matrices = match cached.take() {
                Some((x, m)) if Arc::ptr_eq(&step.last, &x) => m,
                _ => jacobians(step.end, &step.last)?,
            };
            let tral = frame.tral;
            let affine = self.solve_stage(
                &mut end,
                matrices,
                alpha,
                &tral.end,
                index + 1,
                &mut seed.anchors,
            )?;
            if contract {
                samples.push(Sample {
                    time: step.end,
                    x: step.last,
                    flags: abi::ANALYSIS_TRAN,
                    weights: end.weights,
                    tral: tral.end,
                    affine,
                    ramp_start: Some(step.start),
                });
            }
            let left = jacobians(step.start, &step.first)?;
            match step.method {
                Method::TrBdf2 => {
                    let (left_weight, middle_weight) =
                        crate::adjoint::tr_bdf2_history_weights(alpha, stationary);
                    seed.current.history(&left, &end.rhs, left_weight, 0.);
                    let time = step.start + GAMMA * h;
                    let matrices = jacobians(time, &step.stage)?;
                    let mut mid = Pullback::zero(n);
                    mid.history(&matrices, &end.rhs, middle_weight, 0.);
                    let affine = self.solve_stage(
                        &mut mid,
                        matrices,
                        alpha,
                        &tral.middle,
                        index + 1,
                        &mut seed.anchors,
                    )?;
                    seed.current.history(&left, &mid.rhs, alpha, 1.);
                    if contract {
                        samples.push(Sample {
                            time,
                            x: step.stage.into(),
                            flags: abi::ANALYSIS_TRAN,
                            weights: mid.weights,
                            tral: tral.middle,
                            affine,
                            ramp_start: None,
                        });
                    }
                }
                Method::Gear2 => {
                    if index != 0 {
                        let (t, x) = frame.previous.unwrap();
                        let older = jacobians(t, &x)?;
                        seed.older.history(&older, &end.rhs, -back, 0.);
                    }
                    seed.current.history(&left, &end.rhs, alpha + back, 0.);
                }
                Method::BackwardEuler => seed.current.history(&left, &end.rhs, alpha, 0.),
                Method::Trapezoidal | Method::SpiceTrap => {
                    seed.current.history(&left, &end.rhs, alpha, 1.)
                }
            }
            if self.circuit.core.recipes.is_empty() {
                cached = Some((step.first, left));
            }
        }
        if contract {
            if !self.reverse_order {
                samples.reverse();
                if start == 0 {
                    self.initial(seed)?;
                }
            }
            self.contract(&samples)?;
        }
        Ok(())
    }

    fn initial(&mut self, seed: &mut Boundary) -> Result<()> {
        let entry = &self.replay.marks[0].state;
        if seed.current.rhs.iter().any(|v| !v.is_finite())
            || seed
                .current
                .weights
                .iter()
                .any(|(f, q)| !f.is_finite() || !q.is_finite())
        {
            return Err(error("non-finite checkpointed adjoint at entry"));
        }
        let mut samples = Vec::new();
        let mut add = |weights, flags| {
            samples.push(Sample {
                time: entry.time,
                x: entry.x.clone(),
                flags,
                weights,
                tral: TralStage::default(),
                affine: None,
                ramp_start: None,
            })
        };
        if self.dc {
            let (f, q) = self.circuit.jacobians(entry.time, &entry.x)?;
            self.pool
                .linearize(&f, &q, 0., &[])?
                .solve_transpose(&mut seed.current.rhs, &mut self.work)?;
            add(
                seed.current.rhs.iter().map(|l| (-l, 0.)).collect(),
                abi::ANALYSIS_DC | abi::ANALYSIS_STATIC,
            );
        }
        add(
            std::mem::take(&mut seed.current.weights),
            abi::ANALYSIS_TRAN,
        );
        self.contract(&samples)
    }

    fn contract(&mut self, samples: &[Sample]) -> Result<()> {
        let c = &self.circuit;
        let params = self.params;
        let cfg = &self.replay.sim.config;
        crate::linear::parallel(&mut self.result.gradients, cfg.osdi_workers, 1, |i, g| {
            let param = &params[i];
            if let TransientParameter::Osdi(spec) = param {
                let mut column = NativeColumn::new(c, spec)?;
                for s in samples {
                    column.add(
                        &s.x,
                        s.time,
                        s.flags,
                        &s.weights,
                        Some((&s.tral, s.affine.as_deref())),
                        &mut g.derivative,
                    )?;
                }
            } else if let Some((unit, p, n)) = pulse_axis(c, param) {
                let ramp = cfg.method == Method::BackwardEuler
                    && cfg.adaptive
                    && cfg.noise_seed().is_none()
                    && c.euler_ramp_plate(p, n);
                for s in samples {
                    let weight = |node: Node| {
                        if node == GROUND {
                            (0., 0.)
                        } else {
                            s.weights[node.0]
                        }
                    };
                    let (fp, qp) = weight(c.residual_row(p));
                    let (fn_, qn) = weight(c.residual_row(n));
                    let pair = |df| (fp - fn_) * df + (qp - qn) * 0.;
                    let correction = s
                        .ramp_start
                        .filter(|_| ramp)
                        .map_or(0., |t| -0.5 * unit.slope(t) * (s.time - t));
                    g.derivative += pair(-unit.value(s.time)) - pair(correction);
                }
            } else {
                let points = samples
                    .iter()
                    .map(|s| (s.time, s.x.as_ref(), s.flags, s.weights.as_slice()));
                *g = c.accumulate_transient::<true>(param, points, g.derivative)?;
            }
            if !g.derivative.is_finite() {
                return Err(error("non-finite transient parameter gradient"));
            }
            Ok(())
        })?;
        Ok(())
    }

    // Fixed grids sum in chronological order. Retain at most two seeds per
    // slot and regenerate the interior boundaries of larger groups on demand.
    fn chronological(&mut self, count: usize, seed: Boundary) -> Result<()> {
        let mut pending = vec![(0, count, seed)];
        while let Some((start, end, mut seed)) = pending.pop() {
            if end - start == 1 {
                self.reverse(start, &mut seed, true)?;
                continue;
            }
            let slots = 2 * self.replay.width - pending.len();
            let group = (end - start).div_ceil(slots - 1).min(end - start - 1);
            let mut right = end;
            while right - start > group {
                let left = right - group;
                pending.push((left, right, seed.clone()));
                for i in (left..right).rev() {
                    self.reverse(i, &mut seed, false)?;
                }
                right = left;
            }
            pending.push((start, right, seed));
            self.result.peak_boundaries = self.result.peak_boundaries.max(pending.len());
        }
        // Two pullbacks each keep an RHS and two weights per unknown.
        // The shared solve scratch can grow during residual verification.
        let mut bytes = 6 * size_of_val(self.replay.sim.x.as_ref());
        if self.circuit.tral_enabled() {
            for layout in self.circuit.core.layouts.iter() {
                bytes += size_of::<usize>() + layout.rows().len() * size_of::<(usize, f64)>();
            }
        }
        self.result.boundary_bytes = self.result.peak_boundaries * bytes;
        Ok(())
    }
}

fn pulse_axis(c: &Circuit, param: &TransientParameter) -> Option<(Source, Node, Node)> {
    let TransientParameter::Primitive(name) = param else {
        return None;
    };
    let key = name.to_ascii_lowercase();
    let (base, axis @ ("lo" | "hi")) = key.rsplit_once('.')? else {
        return None;
    };
    let (p, n, Source::Pulse(mut unit)) = c.core.sources[c.core.named_sources.get(base)?.index]
    else {
        return None;
    };
    unit.lo = f64::from(axis == "lo");
    unit.hi = 1. - unit.lo;
    Some((Source::Pulse(unit), p, n))
}

pub(super) fn solve(
    sim: &mut Simulator,
    stop: f64,
    output: Node,
    params: &[TransientParameter],
    width: usize,
) -> Result<CheckpointSensitivity> {
    let schedule = CheckpointSchedule::new(width)?;
    if !sim.time.is_finite() || !stop.is_finite() || stop <= sim.time {
        return Err(error(
            "invalid checkpointed interval: expected finite start < stop",
        ));
    }
    crate::adjoint::check_adjoint_start(sim)?;
    sim.circuit.check_checkpointed_adjoint()?;
    if sim.config.white_noise_seed.is_some() {
        return Err(error("checkpointed adjoint does not support noise"));
    }
    if sim.config.osdi_workers == 0 || output.0 >= sim.x.len() {
        return Err(error("invalid checkpointed output or worker count"));
    }
    // Check the terminal contraction path before even the lookahead.
    // The grid API below prepares its own parameter columns.
    for param in params {
        if let TransientParameter::Osdi(spec) = param {
            NativeColumn::new(&sim.circuit, spec)?;
        } else if pulse_axis(&sim.circuit, param).is_none() {
            sim.circuit
                .accumulate_transient::<true>(param, std::iter::empty(), 0.)?;
        }
    }
    if !sim.circuit.tral_enabled() && sim.config.tral.is_none() {
        sim.prepare_adjoint_replay()?;
    }
    // Look ahead at most one window. Only a run known to fit may keep
    // its complete frozen grid. The caller follows its normal forward path.
    let entry = sim.snapshot()?;
    let mut probe = sim.replay(&entry)?;
    let first = probe.step(stop)?.0.end;
    for _ in 1..width {
        if probe.time == stop {
            break;
        }
        prepare_step(&probe);
        let step = probe.step(stop)?.0;
        probe.recycle_step(step);
    }
    if probe.time == stop {
        return checkpointed_transient_sensitivity(sim, stop, output, params, schedule);
    }
    // Get nominal values, integration fields and per-step byte counts
    // from the grid API on the first accepted interval. No state or
    // partial derivative from this probe enters the terminal sweep.
    probe.restore(&entry)?;
    let mut result = checkpointed_transient_sensitivity(
        &mut probe,
        first,
        output,
        params,
        CheckpointSchedule::new(1)?,
    )?;
    drop(probe);
    result.grid = Vec::new();
    result.reverse_stages = 0;
    for g in &mut result.gradients {
        g.derivative = 0.;
    }
    let dc = sim.at_initial_dc();
    let reverse_order = sim.config.adaptive
        || ((sim.circuit.tral_enabled() || sim.config.tral.is_some()) && sim.needs_window_replay());
    let replay = Replay::record(sim, stop, width, entry, &mut result)?;
    result.voltage = sim.voltage(output);
    if !result.voltage.is_finite() {
        return Err(error("non-finite transient objective"));
    }
    let n = sim.x.len();
    let windows = result.forward_steps.div_ceil(width);
    let mut seed = Boundary {
        current: Pullback::zero(n),
        older: Pullback::zero(n),
        anchors: AnchorAdjoints::default(),
    };
    seed.current.rhs[output.0] = 1.;
    let circuit = if sim.circuit.tral_enabled() {
        sim.circuit.worker_clone()?
    } else {
        replay.sim.circuit.clone()
    };
    let mut sweep = Sweep {
        pool: AdjointPool::new(replay.sim.config.osdi_workers),
        replay,
        circuit,
        lu: None,
        last_alpha: None,
        reverse_order,
        work: vec![0.; n],
        params,
        result,
        dc,
    };
    if reverse_order {
        for i in (0..windows).rev() {
            sweep.reverse(i, &mut seed, true)?;
        }
        sweep.initial(&mut seed)?;
    } else {
        sweep.chronological(windows, seed)?;
    }
    sweep.result.peak_buffered_steps = sweep.result.peak_replay_window;
    sweep.result.window_bytes *= sweep.result.peak_buffered_steps;
    sweep.result.checkpoint_bytes *= sweep.result.peak_checkpoints;
    Ok(sweep.result)
}

#[cfg(test)]
#[test]
fn terminal_adjoint_decays_through_subnormals_on_tape_and_replay() -> Result<()> {
    use crate::adjoint::{AdjointTape, TransientObjective};

    // At the 1 V bias, gm = 2 and the gate follows half the drain swing.
    // The effective conductance is 17/8, so each backward Euler step
    // multiplies the terminal seed by 8/25, eventually rounding it to zero.
    let c = crate::parse_netlist(
        "Rg gate 0 4\nRf gate out 4\nIg 0 gate 0.25\nIout 0 out 1.5\n\
         Rout out 0 1\nCload out 0 1\nMn out gate 0 0 nch W=1u L=1u\n\
         .model nch nmos(level=1 vto=0.5 kp=4)",
    )?;
    let out = c.node("out").unwrap();
    let start = || {
        Simulator::new(
            c.clone(),
            crate::Config {
                method: Method::BackwardEuler,
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let stop = 720.;
    let params = [TransientParameter::Primitive("iout".into())];
    let mut sim = start()?;
    let tape = AdjointTape::record(&mut sim, stop)?;
    let mut seed = vec![0.; sim.x.len()];
    seed[out.0] = 1.;
    let heat = tape.backward(&seed)?;
    assert!(heat.samples.iter().any(|s| s.lambda[out.0].is_subnormal()));
    assert_eq!(heat.samples[1].lambda[out.0], 0.);
    let (value, gradient) =
        tape.objective_gradient(TransientObjective::Terminal(out), &params, 1)?;
    assert!((gradient[0].derivative - 8. / 17.).abs() < 1e-8);

    let replay = solve(&mut start()?, stop, out, &params, 32)?;
    assert!(replay.grid.is_empty() && replay.replayed_steps > 0);
    assert_eq!(
        replay.boundary_bytes,
        replay.peak_boundaries * 6 * size_of_val(seed.as_slice())
    );
    assert_eq!(replay.forward_steps, heat.steps.len());
    assert_eq!(replay.voltage, value);
    assert_eq!(replay.gradients[0].derivative, gradient[0].derivative);
    Ok(())
}
