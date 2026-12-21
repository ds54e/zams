//! Fixed-grid terminal voltage adjoints for smooth cx/ax transients.
//!
//! The outer level retains uniformly spaced accepted states. The inner
//! level replays at most B steps into scratch at a time, where B is the
//! checkpoint budget. Only one stage factorization is live. With B near
//! sqrt(N) both levels together require linear work in the step count.
//!
//! The full tape contracts parameter stamps in *forward* order. To preserve
//! even its rounding, first sweep backwards to save the adjoint at segment
//! boundaries, then regenerate each segment's weights in chronological
//! windows. If the entire interval fits in the first window we keep its
//! stages and run a single uncheckpointed reverse pass with no replays.

use super::sens::{diode_partials, Device};
use super::{Source, GROUND};
use crate::adjoint::{step_linearize, ScopedParam, TransientParameter};
use crate::{
    error, voltage, Circuit, DcMismatchDerivative, DenseStep, DeviceEval, EvalPoint, LocalStamp,
    Method, Mos1, MosType, Node, ReducedPreset, Result, SimSnapshot, Simulator, GAMMA,
};
use std::collections::BTreeMap;
use std::{mem::size_of, ops::Range, sync::Arc};
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};
use zams_osdi::{OsdiError, ParamScope};

/// Online uniform schedule. The entry snapshot counts towards the budget.
/// One slot is sufficient if recomputation cost is unimportant.
#[derive(Clone, Copy, Debug)]
pub struct CheckpointSchedule {
    max_checkpoints: usize,
}

impl CheckpointSchedule {
    pub fn new(max_checkpoints: usize) -> Result<Self> {
        if max_checkpoints == 0 {
            return Err(error("at least one checkpoint is required"));
        }
        Ok(Self { max_checkpoints })
    }

    pub fn max_checkpoints(self) -> usize {
        self.max_checkpoints
    }

    fn forward(self, sim: &mut Simulator, stop: f64) -> Result<Forward> {
        let circuit = sim.circuit.clone();
        let mut marks: Vec<Mark> = Vec::new();
        let mut frames = Vec::new();
        let mut peak = 0;
        let mut stride = 1usize;
        let mut index = 0usize;
        while sim.time < stop {
            if index.is_multiple_of(stride) && marks.len() == self.max_checkpoints {
                // Thin *before* allocating the new snapshot. With an odd
                // budget the current index may no longer be on the grid.
                stride = stride
                    .checked_mul(2)
                    .ok_or_else(|| error("checkpoint stride overflow"))?;
                // The interval no longer fits on a single tape.
                if stride == 2 {
                    frames = Vec::new();
                }
                marks.retain(|m| m.index.is_multiple_of(stride));
            }
            if index.is_multiple_of(stride) {
                marks.push(Mark {
                    index,
                    state: sim.snapshot()?,
                });
                peak = peak.max(marks.len());
            }
            if stride == 1 {
                frames.push(Frame::advance(sim, stop)?);
            } else {
                sim.step(stop)?;
            }
            if !circuit.same_devices(&sim.circuit) {
                return Err(error("switch jump inside checkpointed adjoint interval"));
            }
            index += 1;
        }
        Ok(Forward {
            marks,
            peak,
            steps: index,
            frames,
        })
    }
}

struct Forward {
    marks: Vec<Mark>,
    peak: usize,
    steps: usize,
    frames: Vec<Frame>,
}

struct Mark {
    index: usize,
    state: Arc<SimSnapshot>,
}

/// Terminal result and high-water marks for this invocation.
#[derive(Debug)]
pub struct CheckpointSensitivity {
    pub voltage: f64,
    /// Nominal values and signed dV/dp in request order.
    pub gradients: Vec<DcMismatchDerivative>,
    pub forward_steps: usize,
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
    /// Peak logical payload of the saved adjoint boundary vectors in bytes.
    pub boundary_bytes: usize,
}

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

    // Keep the operation order of AdjointTape::reverse and ::derivatives.
    fn solve(&mut self, circuit: &Circuit, t: f64, x: &[f64], alpha: f64) -> Result<()> {
        let (f, q) = circuit.transient_jacobians(t, x)?;
        let lu = step_linearize(&f, &q, alpha, &[])?;
        lu.solve_transpose(&mut self.rhs, &mut vec![0.; x.len()]);
        for (&l, w) in self.rhs.iter().zip(&mut self.weights) {
            if !l.is_finite() {
                return Err(error("non-finite checkpointed adjoint"));
            }
            w.0 -= l;
            w.1 -= alpha * l;
        }
        Ok(())
    }

    fn history(
        &mut self,
        circuit: &Circuit,
        t: f64,
        x: &[f64],
        lambda: &[f64],
        charge: f64,
        flow: f64,
    ) -> Result<()> {
        let (f, q) = circuit.transient_jacobians(t, x)?;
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
        Ok(())
    }
}

// Gear can send a contribution past the left endpoint of a replay window.
#[derive(Clone)]
struct Boundary {
    current: Pullback,
    older: Pullback,
}

struct Sample {
    t: f64,
    x: Arc<[f64]>,
    flags: u32,
    weights: Vec<(f64, f64)>,
}

impl Sample {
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
    value: DcMismatchDerivative,
    add: Box<Contraction>,
}

impl Column {
    fn new(
        nominal: f64,
        add: impl FnMut(&Sample, &mut f64) -> Result<()> + Send + 'static,
    ) -> Self {
        Self {
            value: DcMismatchDerivative {
                nominal,
                derivative: 0.,
            },
            add: Box::new(add),
        }
    }

    fn mos1(
        c: &Circuit,
        name: &str,
        mos: &Arc<Mos1>,
        axis: &str,
        instance: Mos1Instance,
    ) -> Result<Self> {
        let unknown = || {
            error(format!(
                "unknown or unsupported transient parameter {name}.{axis}"
            ))
        };
        crate::device::positive_parameter(name, "m", instance.copies)?;
        let partial = MosPartial::new(mos, axis, instance.copies).ok_or_else(unknown)?;
        let rows = mos.terminals.map(|node| c.residual_row(node));
        let mut stamp = LocalStamp::default();
        let mut junctions = Vec::new();
        if axis == "m" && instance.junctions > 0 {
            // SPICE stamps area and sidewall charges immediately before
            // their MOS. Use the original laws, including temperature.
            let channel: Arc<dyn DeviceEval> = mos.clone();
            let end = c
                .core
                .devices
                .iter()
                .position(|d| Arc::ptr_eq(&d.0, &channel))
                .ok_or_else(unknown)?;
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
            partial.evaluate(s.t, &s.x, s.flags, &mut stamp);
            for (i, &row) in rows.iter().enumerate() {
                let (wf, wq) = s.weight(row);
                *sum += wf * stamp.f[i] + wq * stamp.q[i];
            }
            for (law, p, n, rows) in &junctions {
                law.evaluate(
                    &EvalPoint {
                        x: &[voltage(&s.x, *p), voltage(&s.x, *n)],
                        time: s.t,
                        init_lim: false,
                        enable_lim: false,
                        tran: s.flags & ANALYSIS_TRAN != 0,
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
        param: &TransientParameter,
        mos1: &BTreeMap<String, Mos1Instance>,
    ) -> Result<Self> {
        let name = match param {
            TransientParameter::Primitive(name) => name,
            TransientParameter::Osdi(spec) => {
                let mut stencil = c.transient_stencil(spec)?;
                let rows = stencil.rows().to_vec();
                if rows.iter().any(|&i| i as usize >= c.core.init.len()) {
                    return Err(error(format!(
                        "invalid transient scatter mapping for osdi[{}].{}",
                        spec.instance, spec.name
                    )));
                }
                let dest: Vec<_> = rows
                    .iter()
                    .map(|&i| c.residual_row(Node(i as usize)))
                    .collect();
                let mut local = vec![0.; rows.len()];
                return Ok(Self::new(stencil.value, move |s, sum| {
                    for (v, &i) in local.iter_mut().zip(&rows) {
                        *v = s.x[i as usize];
                    }
                    for (&row, (df, dq)) in dest
                        .iter()
                        .zip(stencil.checked_partial(&local, s.t, s.flags)?)
                    {
                        let (wf, wq) = s.weight(row);
                        *sum += wf * df + wq * dq;
                    }
                    Ok(())
                }));
            }
        };
        let key = name.to_ascii_lowercase();
        let unknown = || error(format!("unknown or unsupported transient parameter {name}"));
        let ambiguous = || error(format!("ambiguous transient parameter {name}"));
        let (base, axis) = key.rsplit_once('.').unwrap_or(("", ""));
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
                return Ok(Self::new(nominal, move |s, sum| {
                    *sum += s.pair(rows, -unit.value(s.t), 0.);
                    Ok(())
                }));
            }
            // Delegate DC and SIN name aliases and bias validation to the tape.
            let nominal = c.transient_derivative(param, std::iter::empty())?.nominal;
            return Ok(Self::new(nominal, move |s, sum| {
                *sum += s.pair(rows, -1., 0.);
                Ok(())
            }));
        }

        let mut nonlinear = c.core.sens_devices.iter().filter(|(n, d)| {
            n.eq_ignore_ascii_case(base) && matches!(d, Device::Mos1(_) | Device::Diode { .. })
        });
        if let Some((name, device)) = nonlinear.next().filter(|_| axis != "rs") {
            if nonlinear.next().is_some() {
                return Err(ambiguous());
            }
            match device {
                Device::Mos1(mos) => {
                    let instance = mos1.get(name).copied().unwrap_or_default();
                    return Self::mos1(c, name, mos, axis, instance);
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

        // Use the same routed G/C stamps as the full tape. Coupled inductor
        // axes can contribute more than one stamp per sample.
        let devices = c.core.sens_devices.iter().filter(|(n, d)| match d {
            Device::Inductor(_) | Device::Mutual { .. } => true,
            Device::Resistor(_)
            | Device::Capacitor(_)
            | Device::DiodeSeries(..)
            | Device::Gain { .. } => n.eq_ignore_ascii_case(&key),
            _ => false,
        });
        let parts = c.hb_linear_partials(devices)?;
        let mut matches = parts
            .labels
            .iter()
            .enumerate()
            .filter(|(_, p)| p.0.eq_ignore_ascii_case(&key));
        let (index, &(_, nominal)) = matches.next().ok_or_else(unknown)?;
        if matches.next().is_some() {
            return Err(ambiguous());
        }
        let stamps: Vec<_> = parts
            .stamps
            .into_iter()
            .filter(|s| s.param == index)
            .collect();
        Ok(Self::new(nominal, move |s, sum| {
            for stamp in &stamps {
                let v = voltage(&s.x, stamp.control.0) - voltage(&s.x, stamp.control.1);
                *sum += s.pair(stamp.rows, stamp.g * v, stamp.c * v);
            }
            Ok(())
        }))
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
        self.core
            .sens_devices
            .iter()
            .filter_map(|(name, d)| matches!(d, Device::Mos1(_)).then_some(name.as_str()))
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
        if !self.switches.is_empty() {
            return Err(error(
                "checkpointed adjoint does not support switches or hysteresis",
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
        if self.tral.is_some() {
            return Err(error("checkpointed adjoint does not support TRAL"));
        }
        Ok(())
    }
}

struct Frame {
    step: DenseStep,
    previous: Option<(f64, Arc<[f64]>)>,
}

impl Frame {
    fn advance(sim: &mut Simulator, stop: f64) -> Result<Self> {
        let previous = sim.previous_charge_sample().map(|s| (s.time, s.x.clone()));
        let (step, _) = sim.step(stop)?;
        Ok(Self { step, previous })
    }
}

impl Boundary {
    fn reverse_step(
        &mut self,
        circuit: &Circuit,
        frame: Frame,
        index: usize,
        samples: &mut Vec<Sample>,
    ) -> Result<()> {
        let step = frame.step;
        let h = step.end - step.start;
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
        let blank = || Pullback::zero(step.first.len());
        let left = std::mem::replace(&mut self.older, blank());
        let mut end = std::mem::replace(&mut self.current, left);
        end.solve(circuit, step.end, &step.last, alpha)?;
        samples.push(Sample {
            t: step.end,
            x: step.last,
            flags: ANALYSIS_TRAN,
            weights: end.weights,
        });
        let mut add_left = |lambda: &[f64], charge, flow| {
            self.current
                .history(circuit, step.start, &step.first, lambda, charge, flow)
        };
        match step.method {
            Method::TrBdf2 => {
                let weight = 1. / (GAMMA * (2. - GAMMA));
                add_left(&end.rhs, alpha * (1. - weight), 0.)?;
                let t = step.start + GAMMA * h;
                let mut middle = blank();
                middle.history(circuit, t, &step.stage, &end.rhs, alpha * weight, 0.)?;
                middle.solve(circuit, t, &step.stage, alpha)?;
                add_left(&middle.rhs, alpha, 1.)?;
                samples.push(Sample {
                    t,
                    x: step.stage.into(),
                    flags: ANALYSIS_TRAN,
                    weights: middle.weights,
                });
            }
            Method::Gear2 => {
                // An older state outside the requested interval is fixed.
                if index != 0 {
                    let (t, x) = frame
                        .previous
                        .ok_or_else(|| error("missing Gear history"))?;
                    self.older.history(circuit, t, &x, &end.rhs, -back, 0.)?;
                }
                add_left(&end.rhs, alpha + back, 0.)?;
            }
            Method::BackwardEuler => add_left(&end.rhs, alpha, 0.)?,
            Method::Trapezoidal | Method::SpiceTrap => add_left(&end.rhs, alpha, 1.)?,
        }
        Ok(())
    }
}

struct Sweep<'a> {
    sim: &'a mut Simulator,
    stop: f64,
    budget: usize,
    columns: Vec<Column>,
    result: CheckpointSensitivity,
}

impl Sweep<'_> {
    fn contract(&mut self, samples: &[Sample]) -> Result<()> {
        let workers = self.sim.config.osdi_workers;
        crate::linear::parallel(&mut self.columns, workers, 1, |_, column| {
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

    fn initial(&mut self, mark: &Mark, mut initial: Pullback, dc: bool) -> Result<()> {
        let t = mark.state.time;
        let x = &mark.state.x;
        if dc {
            let circuit = &self.sim.circuit;
            let (f, q) = circuit.jacobians(t, x)?;
            step_linearize(&f, &q, 0., &[])?
                .solve_transpose(&mut initial.rhs, &mut vec![0.; x.len()]);
            self.contract(&[Sample {
                t,
                x: x.clone(),
                flags: ANALYSIS_DC | ANALYSIS_STATIC,
                weights: initial.rhs.into_iter().map(|l| (-l, 0.)).collect(),
            }])?;
        }
        self.contract(&[Sample {
            t,
            x: x.clone(),
            flags: ANALYSIS_TRAN,
            weights: initial.weights,
        }])
    }

    // Recompute the prefix from its mark, retaining only the last window.
    fn reverse(
        &mut self,
        mark: &Mark,
        mut range: Range<usize>,
        mut seed: Boundary,
        emit: bool,
    ) -> Result<Boundary> {
        // Only a single window may materialize its weights. A longer
        // reverse pass propagates the boundary and discards each step.
        debug_assert!(!emit || range.len() <= self.budget);
        let mut frames = Vec::new();
        let mut samples = Vec::new();
        while !range.is_empty() {
            let start = range.start.max(range.end.saturating_sub(self.budget));
            self.sim.restore(&mark.state)?;
            for i in mark.index..range.end {
                if i >= start {
                    frames.push(Frame::advance(self.sim, self.stop)?);
                } else {
                    self.sim.step(self.stop)?;
                }
                self.result.replayed_steps += 1;
            }
            self.result.peak_replay_window = self.result.peak_replay_window.max(frames.len());
            for (i, frame) in (start..range.end).rev().zip(frames.drain(..).rev()) {
                seed.reverse_step(&self.sim.circuit, frame, i, &mut samples)?;
                if !emit {
                    samples.clear();
                }
            }
            range.end = start;
        }
        if emit {
            samples.reverse();
            self.contract(&samples)?;
        }
        Ok(seed)
    }

    // Bisect oversized segments. Bound the live stack of reverse seeds too:
    // when all slots are occupied, peel one window and recompute its suffix.
    fn chronological(
        &mut self,
        mark: &Mark,
        mut range: Range<usize>,
        seed: Boundary,
        saved: usize,
    ) -> Result<()> {
        self.result.peak_boundaries = self.result.peak_boundaries.max(saved);
        while range.len() > self.budget {
            // Limit nested boundary storage even for a one-slot schedule.
            let width = if saved + 1 >= self.budget.saturating_mul(2) {
                self.budget
            } else {
                range.len().div_ceil(2)
            };
            let mid = range.start + width;
            let left_seed = self.reverse(mark, mid..range.end, seed.clone(), false)?;
            self.chronological(mark, range.start..mid, left_seed, saved + 1)?;
            range.start = mid;
        }
        self.reverse(mark, range, seed, true)?;
        Ok(())
    }

    fn segmented(
        &mut self,
        marks: &[Mark],
        mut boundary: Boundary,
        dc: bool,
        terminal: &Arc<[f64]>,
        digest: u64,
    ) -> Result<()> {
        let mut seeds = Vec::new();
        let mut end = self.result.forward_steps;
        for mark in marks.iter().rev() {
            let range = mark.index..end;
            seeds.push((range.clone(), boundary.clone()));
            boundary = self.reverse(mark, range, boundary, false)?;
            end = mark.index;
        }
        drop(boundary.older);
        self.initial(&marks[0], boundary.current, dc)?;
        for (i, mark) in marks.iter().enumerate() {
            let saved = seeds.len();
            let (range, seed) = seeds
                .pop()
                .ok_or_else(|| error("missing adjoint boundary"))?;
            self.chronological(mark, range, seed, saved)?;
            // The final window of each segment ends at the next mark (or T).
            // Compare states even if trajectory hashing was disabled by the host.
            let (time, x, hash) = marks
                .get(i + 1)
                .map_or((self.stop, terminal, digest), |next| {
                    (next.state.time, &next.state.x, next.state.trajectory_hash)
                });
            if self.sim.time != time
                || self.sim.trajectory_hash != hash
                || self
                    .sim
                    .x
                    .iter()
                    .zip(x.iter())
                    .any(|(a, b)| a.to_bits() != b.to_bits())
            {
                return Err(error("checkpoint replay diverged from forward trajectory"));
            }
        }
        Ok(())
    }
}

/// Advance `sim` to `stop` and differentiate the terminal voltage on the
/// fixed grid. Uses `sim.config.osdi_workers` for independent parameter
/// columns. The entry DC solve is differentiated. Adaptive stepping and
/// startup with active `.ic` clamps are rejected before advancing. A
/// mid-trajectory entry holds its state and pre-interval history fixed.
///
/// Parameters follow [TransientParameter], including named R, C, V.dc, I.dc,
/// SIN .offset, PULSE .lo and .hi, diode axes, scoped memoryless OSDI
/// parameters and MOS1 .w, .l, .m, .kp, .lambda, .cox, .cgso, .cgdo, .cgbo,
/// .vto (signed) and .vth (polarity normalized). MOS model axes refer to
/// the individual device's temperature-adjusted values. Here .m scales the
/// assembled MOS1 stamp from unity. Use [checkpointed_transient_sensitivity_with_mos1]
/// for per-copy derivatives of cards with multipliers or separate junctions.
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
    let n = sim.x.len();
    if !sim.time.is_finite() || !stop.is_finite() || stop <= sim.time {
        return Err(error(
            "invalid checkpointed interval: expected finite start < stop",
        ));
    }
    if output.0 >= n || sim.config.osdi_workers == 0 {
        return Err(error("invalid checkpointed output or worker count"));
    }
    if sim.config.adaptive {
        return Err(error(
            "checkpointed adjoint does not support adaptive stepping",
        ));
    }
    let dc = sim.at_initial_dc();
    // The reverse pass has no derivative for the projection at clamp release.
    if dc && !sim.circuit.dc_clamps().is_empty() {
        return Err(error(
            "checkpointed adjoint does not support .ic clamp release at DC startup",
        ));
    }
    sim.circuit.check_checkpointed_adjoint()?;
    if sim.config.white_noise_seed.is_some() || sim.config.tral.is_some() {
        return Err(error("checkpointed adjoint does not support noise or TRAL"));
    }
    if sim.config.chord_depth > 1
        && (matches!(sim.config.method, Method::SpiceTrap | Method::Gear2)
            || (sim.config.method == Method::TrBdf2 && sim.config.step_ladder))
    {
        return Err(error(
            "checkpointed adjoint cannot retain cross-step Newton tangents",
        ));
    }
    if !dc && sim.adjoint_dc_bias().is_some() {
        return Err(error(
            "checkpointed adjoint does not support projected startup",
        ));
    }

    let columns = params
        .iter()
        .map(|p| Column::prepare(&sim.circuit, p, mos1))
        .collect::<Result<_>>()?;
    let Forward {
        marks,
        peak,
        steps,
        frames,
    } = schedule.forward(sim, stop)?;
    if marks.is_empty() {
        return Err(error("missing initial checkpoint for transient adjoint"));
    }
    let terminal = sim.x.clone();
    let digest = sim.trajectory_hash;
    let budget = schedule.max_checkpoints;
    let result = CheckpointSensitivity {
        voltage: sim.voltage(output),
        gradients: Vec::new(),
        forward_steps: steps,
        replayed_steps: 0,
        peak_checkpoints: peak,
        // The first window fills in lockstep with the initial snapshot grid.
        // Later windows never exceed that high-water mark. A frame holds up
        // to four states (older, left, stage, end). Each of two samples can
        // hold its state plus two weights per unknown.
        peak_buffered_steps: peak,
        peak_replay_window: 0,
        window_bytes: peak
            * (size_of::<Frame>() + 2 * size_of::<Sample>() + 10 * size_of_val(terminal.as_ref())),
        checkpoint_bytes: peak
            * (size_of::<SimSnapshot>()
                + size_of_val(sim.x.as_ref())
                + size_of_val(sim.accepted_charge())
                + size_of_val(sim.accepted_qdot())),
        peak_boundaries: 0,
        boundary_bytes: 0,
    };
    let mut sweep = Sweep {
        sim,
        stop,
        budget,
        columns,
        result,
    };
    let mut boundary = Boundary {
        current: Pullback::zero(n),
        older: Pullback::zero(n),
    };
    boundary.current.rhs[output.0] = 1.;
    if frames.is_empty() {
        sweep.segmented(&marks, boundary, dc, &terminal, digest)?;
    } else {
        let mut samples = Vec::new();
        for (i, frame) in frames.into_iter().enumerate().rev() {
            boundary.reverse_step(&sweep.sim.circuit, frame, i, &mut samples)?;
        }
        sweep.initial(&marks[0], boundary.current, dc)?;
        samples.reverse();
        sweep.contract(&samples)?;
    }
    sweep.result.boundary_bytes = sweep.result.peak_boundaries * 6 * size_of_val(terminal.as_ref());
    sweep.result.gradients = sweep
        .columns
        .into_iter()
        .map(|column| column.value)
        .collect();
    Ok(sweep.result)
}

// Reuse MOS1's unlimited device evaluator. These are local partials at a
// fixed bias, including the intrinsic charge derivatives.
struct MosPartial {
    nominal: f64,
    model: Mos1,
    gate_scale: Option<f64>,
    modulation: bool,
    multiplier: bool,
}

impl MosPartial {
    fn new(mos: &Mos1, axis: &str, copies: f64) -> Option<Self> {
        let mut model = mos.clone();
        let mut gate_scale = None;
        let sign = if mos.kind == MosType::Pmos { -1. } else { 1. };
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
                copies
            }
            "w" | "l" => {
                let (_, value, partial) =
                    mos.geometry_partials().into_iter().find(|p| p.0 == axis)?;
                model = partial;
                value
            }
            "cox" | "cgdo" | "cgso" | "cgbo" => {
                // Each capacitance coefficient scales only its own charge.
                model.kp = 0.;
                model.cox = copies * f64::from(axis == "cox");
                model.cgdo = copies * f64::from(axis == "cgdo");
                model.cgso = copies * f64::from(axis == "cgso");
                model.cgbo = copies * f64::from(axis == "cgbo");
                (match axis {
                    "cox" => mos.cox,
                    "cgdo" => mos.cgdo,
                    "cgso" => mos.cgso,
                    _ => mos.cgbo,
                }) / copies
            }
            "kp" => {
                model.kp = copies;
                model.cox = 0.;
                mos.kp / copies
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

    fn evaluate(&self, t: f64, x: &[f64], flags: u32, stamp: &mut LocalStamp) {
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
