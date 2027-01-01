//! Fixed-path adjoints for voltage-controlled switches.
//!
//! [EventSurface] is the continuous, local saltation operator. [SwitchTape]
//! differentiates the actual implicit steps of [Simulator], including the
//! intermediate TR-BDF2 solve, moving landings and charge-conserving resets.
//! It holds free step widths fixed. A prescribed breakpoint or the final
//! strobe ends the translation of the mesh started by a crossing.
//!
//! All derivatives are local to an isolated sequence of decisions. In
//! particular, crossing the boundary between the smooth and hard switch
//! models is not a differentiable parameter variation.

use crate::adjoint::{self, LuTemplatePool, TransientParameter};
use crate::linear::{all_finite, parallel, Matrix};
use crate::sparse_lu::{GpLu, SparseLuBackend};
use crate::{
    api::AmsError, voltage, Circuit, DcMismatchDerivative, DenseStep, Method, Node, Simulator,
    Switch, GAMMA, GROUND,
};
use std::fmt;
use std::sync::Arc;
use zams_osdi::abi::{ANALYSIS_DC, ANALYSIS_STATIC, ANALYSIS_TRAN};

#[derive(Debug, PartialEq)]
pub enum SaltationError {
    GrazingEvent,
    Sliding,
    Chattering,
    AmbiguousEvent,
    NonFinite,
    Invalid(&'static str),
    Solver(AmsError),
}

impl From<AmsError> for SaltationError {
    fn from(e: AmsError) -> Self {
        Self::Solver(e)
    }
}

impl fmt::Display for SaltationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GrazingEvent => f.write_str("unresolved or tangential guard crossing"),
            Self::Sliding => f.write_str("opposing or stationary flow on the active surface"),
            Self::Chattering => f.write_str("switch events are not separated in time"),
            Self::AmbiguousEvent => f.write_str("unisolated switch landing or reset"),
            Self::NonFinite => f.write_str("non-finite saltation input or result"),
            Self::Invalid(s) => f.write_str(s),
            Self::Solver(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for SaltationError {}
type Result<T> = std::result::Result<T, SaltationError>;

fn finite(x: &[f64]) -> Result<()> {
    if all_finite(x) {
        Ok(())
    } else {
        Err(SaltationError::NonFinite)
    }
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn transverse(rate: f64, eps: f64) -> Result<()> {
    finite(&[rate, eps])?;
    if eps < 0. {
        return Err(SaltationError::Invalid("negative grazing tolerance"));
    }
    if rate.abs() <= eps {
        return Err(SaltationError::GrazingEvent);
    }
    Ok(())
}

fn check_exit(before: f64, after: f64, eps: f64) -> Result<()> {
    finite(&[after])?;
    if after.abs() <= eps || after.is_sign_positive() != before.is_sign_positive() {
        return Err(SaltationError::Sliding);
    }
    Ok(())
}

/// Derivatives of h(x,t,p) at the incoming state.
pub struct EventSurface<'a> {
    pub dh_dx: &'a [f64],
    pub dh_dt: f64,
    pub dh_dp: &'a [f64],
    /// True only when a reset or hysteresis arms a different surface.
    /// On a shared surface both flows must cross in the same direction.
    pub rearmed: bool,
}

/// Row-major derivatives of x⁺ = R(x⁻,t,p), including algebraic branch resets.
pub struct Reset<'a> {
    pub dx: &'a [f64],
    pub dt: &'a [f64],
    pub dp: &'a [f64],
}

#[derive(Debug)]
pub struct Jump {
    pub lambda_minus: Vec<f64>,
    /// Incoming minus outgoing boundary term, λ⁺·(R_x f⁻ + R_t − f⁺) h_p / d.
    pub parameter_jump: Vec<f64>,
    /// Contribution to the fixed-time gradient, R_pᵀ λ⁺ − parameter_jump.
    /// The minus sign comes from dt*/dp = −(h_x x_p⁻ + h_p) / d.
    pub gradient: Vec<f64>,
}

impl EventSurface<'_> {
    fn rate(&self, velocity: &[f64], eps: f64) -> Result<f64> {
        if velocity.len() != self.dh_dx.len() || velocity.is_empty() {
            return Err(SaltationError::Invalid("inconsistent guard dimension"));
        }
        finite(self.dh_dp)?;
        let d = dot(self.dh_dx, velocity) + self.dh_dt;
        transverse(d, eps)?;
        Ok(d)
    }

    /// One landing time derivative per column of the row-major n by p
    /// incoming fixed-time state sensitivity.
    pub fn event_time_sensitivity(
        &self,
        f_minus: &[f64],
        dx_minus_dp: &[f64],
        eps_grazing: f64,
    ) -> Result<Vec<f64>> {
        let d = self.rate(f_minus, eps_grazing)?;
        let m = self.dh_dp.len();
        if f_minus.len().checked_mul(m) != Some(dx_minus_dp.len()) {
            return Err(SaltationError::Invalid("inconsistent state sensitivities"));
        }
        let mut times = self.dh_dp.to_vec();
        for (i, &normal) in self.dh_dx.iter().enumerate() {
            for (j, t) in times.iter_mut().enumerate() {
                *t += normal * dx_minus_dp[i * m + j];
            }
        }
        for t in &mut times {
            *t = -*t / d;
        }
        finite(&times)?;
        Ok(times)
    }

    // Eliminate the time variation from λ·δx + time_bar δt subject
    // to the linearized guard. The velocity is dx_end/dt_end on a tape.
    fn apply_border(
        &self,
        lambda: &mut [f64],
        velocity: &[f64],
        time_bar: f64,
        eps: f64,
    ) -> Result<f64> {
        let multiplier = (dot(lambda, velocity) + time_bar) / self.rate(velocity, eps)?;
        finite(&[multiplier])?;
        for (l, n) in lambda.iter_mut().zip(self.dh_dx) {
            *l -= multiplier * n;
        }
        finite(lambda)?;
        Ok(multiplier)
    }

    /// Apply Sᵀ without forming the rank-one update. Pass `None` for a
    /// continuous state with a discontinuous vector field.
    pub fn pullback(
        &self,
        f_minus: &[f64],
        f_plus: &[f64],
        lambda_plus: &[f64],
        reset: Option<Reset<'_>>,
        eps_grazing: f64,
    ) -> Result<Jump> {
        let n = f_minus.len();
        let m = self.dh_dp.len();
        if n != f_plus.len() || n != lambda_plus.len() {
            return Err(SaltationError::Invalid("inconsistent jump dimension"));
        }
        let d = self.rate(f_minus, eps_grazing)?;
        if !self.rearmed {
            check_exit(d, dot(self.dh_dx, f_plus) + self.dh_dt, eps_grazing)?;
        }
        let mut gradient = vec![0.; m];
        let mut time_bar = -dot(lambda_plus, f_plus);
        let mut lambda_minus = if let Some(r) = reset {
            if n.checked_mul(n) != Some(r.dx.len())
                || n.checked_mul(m) != Some(r.dp.len())
                || r.dt.len() != n
            {
                return Err(SaltationError::Invalid("inconsistent reset dimension"));
            }
            let mut state = vec![0.; n];
            time_bar += dot(lambda_plus, r.dt);
            for (i, &l) in lambda_plus.iter().enumerate() {
                for (j, v) in state.iter_mut().enumerate() {
                    *v += l * r.dx[i * n + j];
                }
                for (j, v) in gradient.iter_mut().enumerate() {
                    *v += l * r.dp[i * m + j];
                }
            }
            state
        } else {
            lambda_plus.to_vec()
        };
        let mu = self.apply_border(&mut lambda_minus, f_minus, time_bar, eps_grazing)?;
        let parameter_jump: Vec<_> = self.dh_dp.iter().map(|h| mu * h).collect();
        for (g, jump) in gradient.iter_mut().zip(&parameter_jump) {
            *g -= jump;
        }
        finite(&gradient)?;
        Ok(Jump {
            lambda_minus,
            parameter_jump,
            gradient,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SwitchEvent {
    pub time: f64,
    pub switch: usize,
    /// State after the crossing.
    pub on: bool,
}

#[derive(Clone, Copy, Debug)]
pub enum Objective {
    Terminal(Node),
    /// Absolute time of the zero-based crossing in [SwitchTape::events].
    EventTime(usize),
    /// Fraction of the recorded interval spent ON by this hard switch.
    DutyCycle(usize),
    /// Duty over a fixed window ending at the last recorded step. Earlier
    /// events still affect the state and the timing of later crossings.
    DutyCycleFrom {
        index: usize,
        start: f64,
    },
}

struct Step {
    dense: DenseStep,
    mode: usize,
    landing: bool,
}

/// Accepted steps, with one circuit per distinct interval between jumps.
pub struct SwitchTape {
    modes: Vec<Circuit>,
    steps: Vec<Step>,
    events: Vec<SwitchEvent>,
    initial_dc: bool,
    initial_charge_state: Option<Arc<[f64]>>,
    eps: f64,
}

fn control(s: &Switch, x: &[f64]) -> f64 {
    let (a, b) = s.control.expect("checked voltage control");
    voltage(x, a) - voltage(x, b)
}

fn threshold(s: &Switch) -> f64 {
    s.threshold + if s.on { -s.hysteresis } else { s.hysteresis }
}

fn landing(
    before: &Circuit,
    step: &DenseStep,
    sim: &Simulator,
    eps: f64,
) -> Result<Option<SwitchEvent>> {
    landing_at(before, step, sim, &sim.circuit, &sim.x, eps)
}

fn landing_at(
    before: &Circuit,
    step: &DenseStep,
    sim: &Simulator,
    after: &Circuit,
    projected: &[f64],
    eps: f64,
) -> Result<Option<SwitchEvent>> {
    let mut event = None;
    let detached = !Arc::ptr_eq(&before.switches, &after.switches);
    let law = |s: &Switch| {
        let pins = (s.p, s.n, s.control);
        (pins, s.ron, s.roff, s.threshold, s.hysteresis)
    };
    if before.switches.len() != after.switches.len() {
        return Err(SaltationError::AmbiguousEvent);
    }
    for (index, s) in before.switches.iter().enumerate() {
        let post = &after.switches[index];
        if detached && law(s) != law(post) {
            return Err(SaltationError::AmbiguousEvent);
        }
        if s.discrete_control().is_none() {
            if s.on != post.on {
                return Err(SaltationError::AmbiguousEvent);
            }
            continue;
        }
        let level = threshold(s);
        let poly = step.sample_polynomial(|x| control(s, x) - level);
        finite(&[poly.a, poly.b, poly.c])?;
        if poly.grazing(sim.config.atol) {
            return Err(SaltationError::GrazingEvent);
        }
        if s.on == post.on {
            continue;
        }
        if event.is_some() || before.is_corner(step.end) {
            return Err(SaltationError::AmbiguousEvent);
        }
        let left = before.startup_rates(step.end, &step.last)?;
        let d = control(s, &left);
        transverse(d, eps)?;
        let resolution = sim
            .config
            .atol
            .max(16. * f64::EPSILON * step.end.abs() * d.abs());
        if (control(s, &step.last) - level).abs() > resolution || (d > 0.) == s.on {
            return Err(SaltationError::AmbiguousEvent);
        }
        // Opposing slopes are normal at a Schmitt edge. The next guard
        // must be separated from the projected control in that case.
        let margin = (control(post, projected) - threshold(post)) * if post.on { 1. } else { -1. };
        finite(&[margin])?;
        if margin < -resolution || (s.hysteresis > 0. && margin <= resolution) {
            return Err(SaltationError::Chattering);
        }
        if margin <= resolution {
            let right = after.startup_rates(step.end, projected)?;
            check_exit(d, control(post, &right), eps)?;
        }
        event = Some(SwitchEvent {
            time: step.end,
            switch: index,
            on: post.on,
        });
    }
    let same = if event.is_some() {
        // same_devices compares Arc identities. The isolated flip above
        // detaches the switch array, and settle_events also takes a mutable
        // borrow of the channel array even when there are no channels.
        let mut expected = before.clone();
        expected.switches = after.switches.clone();
        if expected.channels.is_empty() && after.channels.is_empty() {
            expected.channels = after.channels.clone();
        }
        expected.same_devices(after)
    } else {
        before.same_devices(after)
    };
    if !same {
        return Err(SaltationError::AmbiguousEvent);
    }
    Ok(event)
}

impl SwitchTape {
    /// Advance the unmodified simulator to `stop`. Supports backward Euler,
    /// trapezoidal, SpiceTrap and TR-BDF2 steps. Gear2 steps, including
    /// SpiceTrap damping, are unsupported. Hard switches require time-independent
    /// device laws with DC or continuous piecewise-linear forcing. The rate
    /// tolerance is in control units per second. Events separated by no more
    /// than the simulator's minimum step are unresolved.
    ///
    /// Gradients hold the accepted free step widths and methods fixed, even
    /// with adaptive stepping. They differentiate crossing times and translate
    /// subsequent free steps up to the next prescribed breakpoint or `stop`.
    /// They exclude derivatives of the step controller and retry decisions.
    pub fn record(sim: &mut Simulator, stop: f64, eps_grazing: f64) -> Result<Self> {
        adjoint::check_adjoint_start(sim)?;
        let c = &sim.circuit;
        finite(&[eps_grazing, stop, sim.time, sim.config.atol])?;
        if eps_grazing < 0. || stop <= sim.time || sim.x.is_empty() {
            return Err(SaltationError::Invalid(
                "invalid interval or grazing tolerance",
            ));
        }
        if !sim.guards.is_empty()
            || !c.periodic_memoryless()
            || !c.supports_adjoint()
            || c.stateful()
            || c.tral.is_some()
            || sim.config.tral.is_some()
            || sim.config.white_noise_seed.is_some()
            || sim.config.method == Method::Gear2
            || c.floating_jump.is_some_and(|t| t >= sim.time)
        {
            return Err(SaltationError::Invalid(
                "expected a deterministic one-step circuit with switch guards only",
            ));
        }
        if c.has_discrete_switches()
            && (c.traits().smooth_src
                || c.max_source_step().is_finite()
                || !c.norton_drives.is_empty()
                || !c.drivers.is_empty()
                || !c.transitions.is_empty())
        {
            return Err(SaltationError::Invalid(
                "hard switches require DC or piecewise-linear drives",
            ));
        }
        let initial_dc = sim.at_initial_dc();
        let initial_charge_state = if sim.time == 0. && !initial_dc {
            if !c.capacitor_ics().is_empty()
                || c.jfet_ics().len() != 0
                || sim.adjoint_dc_bias().is_some()
            {
                return Err(SaltationError::Invalid(
                    "unsupported initial charge override",
                ));
            }
            Some(c.initial().into())
        } else {
            None
        };
        let mut tape = Self {
            modes: vec![c.clone()],
            steps: vec![],
            events: vec![],
            initial_dc,
            initial_charge_state,
            eps: eps_grazing,
        };
        let mut previous = sim.time;
        let mut left_resets = Vec::new();
        while sim.time < stop {
            let mut mode = tape.events.len();
            let start = sim.x.clone();
            let dense = sim.step_recording_left(stop, &mut left_resets)?;
            if dense.method == Method::Gear2
                || dense.end <= dense.start
                || dense.end != sim.time
                || sim.circuit.floating_jump.is_some_and(|t| t >= dense.start)
            {
                return Err(SaltationError::AmbiguousEvent);
            }
            let projected = !Arc::ptr_eq(&start, &dense.first);
            if projected && tape.steps.is_empty() {
                // Releasing a DC clamp can project the initial state at
                // fixed charge even if no contact changes its decision.
                if !initial_dc
                    || tape.modes[0].dc_clamps().is_empty()
                    || tape.modes[0].switch_state_snapshot() != sim.circuit.switch_state_snapshot()
                {
                    return Err(SaltationError::AmbiguousEvent);
                }
                tape.initial_charge_state = Some(start);
                tape.modes[0] = sim.circuit.clone();
            }
            let before = &tape.modes[mode];
            if before.has_discrete_switches() && before.exp_step_limit(dense.start).is_finite() {
                return Err(SaltationError::Invalid(
                    "exponential drive inside a switch interval",
                ));
            }
            finite(&dense.stage)?;
            finite(&dense.last)?;
            finite(&sim.x)?;
            // Attach a left reset to the incoming bracket. The outgoing
            // bracket has its own mode and may end on another isolated root.
            if left_resets.len() > 1 {
                return Err(SaltationError::AmbiguousEvent);
            }
            let middle = left_resets.pop();
            if projected && !tape.steps.is_empty() {
                let prior = tape.steps.last_mut().unwrap();
                if prior.landing {
                    return Err(SaltationError::AmbiguousEvent);
                }
                let after = middle.ok_or(SaltationError::AmbiguousEvent)?;
                let edge =
                    landing_at(before, &prior.dense, sim, &after, &dense.first, eps_grazing)?
                        .ok_or(SaltationError::AmbiguousEvent)?;
                prior.landing = true;
                mode += 1;
                tape.record_event(edge, after, &mut previous, sim.config.min_step, stop)?;
            } else if middle.is_some() {
                return Err(SaltationError::AmbiguousEvent);
            }
            let event = landing(&tape.modes[mode], &dense, sim, eps_grazing)?;
            if let Some(edge) = event {
                tape.record_event(
                    edge,
                    sim.circuit.clone(),
                    &mut previous,
                    sim.config.min_step,
                    stop,
                )?;
            }
            tape.steps.push(Step {
                dense,
                mode,
                landing: event.is_some(),
            });
        }
        Ok(tape)
    }

    fn record_event(
        &mut self,
        edge: SwitchEvent,
        after: Circuit,
        previous: &mut f64,
        min_step: f64,
        stop: f64,
    ) -> Result<()> {
        if edge.time - *previous <= min_step.max(16. * f64::EPSILON * edge.time) {
            return Err(SaltationError::Chattering);
        }
        if edge.time == stop {
            return Err(SaltationError::AmbiguousEvent);
        }
        *previous = edge.time;
        self.events.push(edge);
        self.modes.push(after);
        Ok(())
    }

    pub fn events(&self) -> &[SwitchEvent] {
        &self.events
    }

    /// Return the objective and absolute derivatives in request order. Use
    /// flattened primitive names (e.g. `Rload`, `Cfilt`, `L1`) or `S1.ron`,
    /// `S1.roff`, `S1.vt`, `S1.vh`. Each worker reduces a whole column.
    pub fn gradient(
        &self,
        objective: Objective,
        parameters: &[&str],
        workers: usize,
    ) -> Result<(f64, Vec<DcMismatchDerivative>)> {
        self.reverse(objective, parameters, workers, true)
    }

    fn seed(&self, objective: Objective, lambda: &mut [f64], times: &mut [f64]) -> Result<f64> {
        let first = self.steps[0].dense.start;
        let last = &self.steps.last().unwrap().dense;
        match objective {
            Objective::Terminal(node) if node.0 < lambda.len() => {
                lambda[node.0] = 1.;
                Ok(last.last[node.0])
            }
            Objective::EventTime(i) if i < self.events.len() => {
                times[i] = 1.;
                Ok(self.events[i].time)
            }
            Objective::DutyCycle(index) | Objective::DutyCycleFrom { index, .. } => {
                let start = match objective {
                    Objective::DutyCycleFrom { start, .. } => start,
                    _ => first,
                };
                if !(first..last.end).contains(&start) {
                    return Err(SaltationError::Invalid("invalid duty measurement window"));
                }
                let s = self.modes[0]
                    .switches
                    .get(index)
                    .filter(|s| s.discrete_control().is_some())
                    .ok_or(SaltationError::Invalid("expected a hard switch index"))?;
                let mut on = s.on;
                let mut left = start;
                let mut duration = 0.;
                for (edge, seed) in self.events.iter().zip(times) {
                    if edge.switch == index {
                        // At the fixed boundary, moving a crossing in opposite
                        // directions gives different one-sided derivatives.
                        if (edge.time - start).abs() <= 16. * f64::EPSILON * start.abs() {
                            return Err(SaltationError::AmbiguousEvent);
                        }
                        if edge.time < start {
                            on = edge.on;
                            continue;
                        }
                        if on {
                            duration += edge.time - left;
                        }
                        *seed = if on { 1. } else { -1. } / (last.end - start);
                        left = edge.time;
                        on = edge.on;
                    }
                }
                if on {
                    duration += last.end - left;
                }
                Ok(duration / (last.end - start))
            }
            _ => Err(SaltationError::Invalid("unknown terminal or crossing")),
        }
    }

    fn reverse(
        &self,
        objective: Objective,
        parameters: &[&str],
        workers: usize,
        saltation: bool,
    ) -> Result<(f64, Vec<DcMismatchDerivative>)> {
        if workers == 0 {
            return Err(SaltationError::Invalid("expected at least one worker"));
        }
        let first = &self.steps[0].dense;
        let n = first.first.len();
        let mut lambda = vec![0.; n];
        let mut time_seeds = vec![0.; self.events.len()];
        let value = self.seed(objective, &mut lambda, &mut time_seeds)?;
        let mut multipliers = vec![0.; self.events.len()];
        let mut time_bar = 0.;
        let mut samples = Vec::new();
        let mut pool = LuTemplatePool::new();
        let mut work = vec![0.; n];
        for (i, step) in self.steps.iter().enumerate().rev() {
            let mode = step.mode;
            let c = &self.modes[mode];
            let s = &step.dense;
            let moving = saltation && (step.landing || mode != 0);
            let mut slope = vec![0.; n];
            if moving {
                // A short landing can lose the entire source increment to
                // rounding. Differentiate the active affine segment directly.
                c.source_flow_slope(s.start, &mut slope);
            }
            let mut linear = LinearStep::new(c, s, moving, &slope, &mut pool)?;
            if step.landing {
                let post = &self.modes[mode + 1];
                let right = &self.steps[i + 1].dense.first;
                time_bar += projection(
                    Sample::new(c, s.end, &s.last),
                    Sample::new(post, s.end, right),
                    &slope,
                    &mut lambda,
                    &mut samples,
                    &mut work,
                )?;
                if saltation {
                    let event = self.events[mode];
                    let sw = &c.switches[event.switch];
                    let (p, m) = sw.discrete_control().unwrap();
                    let mut normal = vec![0.; n];
                    for (node, sign) in [(p, 1.), (m, -1.)] {
                        if node != GROUND {
                            normal[node.0] += sign;
                        }
                    }
                    let velocity = linear.end_velocity(&mut work)?;
                    let surface = EventSurface {
                        dh_dx: &normal,
                        dh_dt: 0.,
                        dh_dp: &[],
                        rearmed: sw.hysteresis > 0.,
                    };
                    let rate = surface.rate(&velocity, self.eps)?;
                    if (rate > 0.) != event.on {
                        return Err(SaltationError::AmbiguousEvent);
                    }
                    multipliers[mode] = surface.apply_border(
                        &mut lambda,
                        &velocity,
                        time_bar + time_seeds[mode],
                        self.eps,
                    )?;
                }
            }
            // Only a free endpoint inherits its start time. A guard was
            // already eliminated by the border above, and a strobe is fixed.
            let free = !step.landing && i + 1 < self.steps.len() && !c.is_corner(s.end);
            let [left, right] = linear.reverse(&mut lambda, &mut work)?;
            time_bar = left + if free { time_bar + right } else { 0. };
            finite(&[time_bar])?;
            samples.extend(linear.points.into_iter().map(|p| p.sample));
        }
        let c = &self.modes[0];
        let mut initial = Sample::new(c, first.start, &first.first);
        if let Some(x) = &self.initial_charge_state {
            // Both a released DC clamp and fixed nodal ICs imply a
            // parameter-dependent charge/flux target.
            projection(
                Sample::new(c, first.start, x),
                initial,
                &[],
                &mut lambda,
                &mut samples,
                &mut work,
            )?;
            initial = Sample::new(c, first.start, x);
        }
        if self.initial_dc {
            let (g, q) = c.jacobians(first.start, initial.x)?;
            pool.linearize(&g, &q, 0., c.dc_clamps())?
                .solve_transpose(&mut lambda, &mut work);
            finite(&lambda)?;
            for node in c.dc_clamps() {
                lambda[node.0] = 0.;
            }
            initial.analysis = ANALYSIS_DC | ANALYSIS_STATIC;
            for (w, l) in initial.weights.iter_mut().zip(lambda) {
                w.0 = -l;
            }
            samples.push(initial);
        }
        let mut result = vec![DcMismatchDerivative::default(); parameters.len()];
        parallel(&mut result, workers, 1, |i, out| {
            let name = parameters[i];
            if let Some((switch, axis)) = name
                .rsplit_once('.')
                .and_then(|(base, axis)| c.switch_index(base).map(|k| (k, axis)))
            {
                *out =
                    self.switch_column(switch, &axis.to_ascii_lowercase(), &samples, &multipliers)?;
            } else {
                *out = c.transient_derivative(
                    &TransientParameter::Primitive(name.into()),
                    samples
                        .iter()
                        .map(|p| (p.t, p.x, p.analysis, p.weights.as_slice())),
                )?;
            }
            Ok(())
        })?;
        for out in &result {
            finite(&[out.nominal, out.derivative])?;
        }
        Ok((value, result))
    }

    fn switch_column(
        &self,
        index: usize,
        axis: &str,
        samples: &[Sample<'_>],
        multipliers: &[f64],
    ) -> crate::Result<DcMismatchDerivative> {
        let c = &self.modes[0];
        let s = &c.switches[index];
        if s.hysteresis < 0. && s.control.is_none() {
            return Err(crate::error("missing smooth switch control"));
        }
        let nominal = match axis {
            "vt" => s.threshold,
            "vh" => s.hysteresis,
            "ron" => s.ron,
            "roff" => s.roff,
            _ => return Err(crate::error("unknown switch parameter")),
        };
        // The noise port gives the exact current injection rows for both
        // contact formulations, including unnamed branch-current unknowns.
        let (p, n, _) = c.switch_noise(index, s);
        let branch = (p, n) != (s.p, s.n);
        let rows = (c.residual_row(p), c.residual_row(n));
        if branch && s.ron <= 1e-12 && (axis == "ron" || s.hysteresis < 0.) {
            return Err(crate::error("clamped switch branch resistance"));
        }
        let mut derivative = 0.;
        if s.hysteresis >= 0. && matches!(axis, "vt" | "vh") {
            if s.control.is_none() || (axis == "vh" && s.hysteresis == 0.) {
                return Err(crate::error("undefined switch threshold derivative"));
            }
            // h = Vctrl - vt ∓ vh, so -h_p is +1 for vt and
            // alternates between +1 (turn on) and -1 (turn off) for vh.
            for (event, mu) in self.events.iter().zip(multipliers) {
                if event.switch == index {
                    derivative += if axis == "vt" || event.on { *mu } else { -*mu };
                }
            }
        } else {
            for sample in samples {
                let w = |row: Node| {
                    if row == GROUND {
                        0.
                    } else {
                        sample.weights[row.0].0
                    }
                };
                let dv = voltage(sample.x, s.p) - voltage(sample.x, s.n);
                let partial = if s.hysteresis < 0. {
                    let v = control(s, sample.x);
                    let width = -s.hysteresis;
                    let (f, df) = crate::device::SmoothSwitch::fraction(v, s.threshold, width);
                    let delta = s.ron.recip() - s.roff.recip();
                    let dg = match axis {
                        "ron" => -f / s.ron / s.ron,
                        "roff" => -(1. - f) / s.roff / s.roff,
                        "vt" => -delta * df,
                        _ if df == 0. => 0.,
                        _ => delta * df * ((v - s.threshold) / width),
                    };
                    dv * dg
                } else {
                    let on = sample.c.switches[index].on;
                    if on != (axis == "ron") {
                        continue;
                    }
                    if branch && on {
                        -sample.x[p.0] // Vp - Vn - Ron I
                    } else {
                        -dv / nominal / nominal
                    }
                };
                derivative += (w(rows.0) - w(rows.1)) * partial;
            }
        }
        Ok(DcMismatchDerivative {
            nominal,
            derivative,
        })
    }
}

struct Sample<'a> {
    c: &'a Circuit,
    t: f64,
    x: &'a [f64],
    analysis: u32,
    // Coefficients of the device-local flow and charge partials.
    weights: Vec<(f64, f64)>,
}

impl<'a> Sample<'a> {
    fn new(c: &'a Circuit, t: f64, x: &'a [f64]) -> Self {
        Self {
            c,
            t,
            x,
            analysis: ANALYSIS_TRAN,
            weights: vec![(0., 0.); x.len()],
        }
    }
}

fn transpose_add(out: &mut [f64], matrix: &Matrix, row: usize, scale: f64) {
    for &(j, a) in matrix.row(row) {
        out[j] += scale * a;
    }
}

// Implicit reset: Q_d⁺ = Q_d⁻, F_a⁺ = 0. Only conserved charge rows
// transport a state covector across the algebraic branch change.
fn projection<'a>(
    mut pre: Sample<'a>,
    mut post: Sample<'a>,
    slope: &[f64],
    lambda: &mut [f64],
    samples: &mut Vec<Sample<'a>>,
    work: &mut [f64],
) -> Result<f64> {
    let c = post.c;
    let (mut p, differential) = c.jump_linearization(post.t, post.x)?;
    let mut charge = vec![false; p.dim()];
    for i in differential {
        charge[i] = true;
    }
    // An ideal rail can supply charge at reset. Keep its KCL to determine
    // the source current and conserve charge only on the free plates.
    let driven = c.prescribed_charge_rows();
    let anchored = |group: &[usize]| !driven.is_empty() && group.iter().any(|&i| driven[i]);
    if driven.contains(&true) {
        let (g, q) = c.transient_jacobians(post.t, post.x)?;
        // A previously floating group's summed KCL is redundant once a
        // plate is prescribed. Restore the representative's own equation.
        for group in c.floating_charge_groups().iter().filter(|g| anchored(g)) {
            let i = group[0];
            p.replace_row(i, q.row(i).to_vec());
            charge[i] = true;
        }
        for (i, &fixed) in driven.iter().enumerate() {
            if fixed {
                p.replace_row(i, g.row(i).to_vec());
                charge[i] = false;
            }
        }
    }
    adjoint::factor(&p)?.solve_transpose(lambda, work);
    finite(lambda)?;
    for (w, &l) in post.weights.iter_mut().zip(lambda.iter()) {
        w.0 = -l;
    }
    for (i, &stored) in charge.iter().enumerate() {
        if stored {
            post.weights[i] = (0., -lambda[i]);
            pre.weights[i].1 = lambda[i];
        }
    }
    // jump_linearization replaces the first plate's charge equation by
    // summed KCL. Its flow multiplier applies to every plate in the group.
    for group in c.floating_charge_groups().iter().filter(|g| !anchored(g)) {
        let Some((&sum, plates)) = group.split_first() else {
            return Err(AmsError::FloatingChargeGroupAdjoint.into());
        };
        if charge[sum] || !plates.iter().all(|&i| charge[i]) {
            return Err(AmsError::FloatingChargeGroupAdjoint.into());
        }
        for &i in plates {
            post.weights[i].0 = -lambda[sum];
        }
    }
    let time = post.weights.iter().zip(slope).map(|(w, s)| w.0 * s).sum();
    let q = pre.c.capacitance(pre.t, pre.x)?;
    lambda.fill(0.);
    for (i, w) in pre.weights.iter().enumerate() {
        transpose_add(lambda, &q, i, w.1);
    }
    finite(lambda)?;
    samples.extend([pre, post]);
    Ok(time)
}

struct Point<'a> {
    sample: Sample<'a>,
    g: Matrix,
    q: Matrix,
}

struct Stage {
    lu: GpLu,
    // Coefficients (a,b) of each point in R = sum(a F + b Q).
    terms: Vec<(f64, f64)>,
    left_time: Vec<f64>,
    right_time: Vec<f64>,
}

struct LinearStep<'a> {
    points: Vec<Point<'a>>,
    stages: Vec<Stage>,
}

impl<'a> LinearStep<'a> {
    fn new(
        c: &'a Circuit,
        s: &'a DenseStep,
        moving: bool,
        slope: &[f64],
        pool: &mut LuTemplatePool,
    ) -> Result<Self> {
        let h = s.end - s.start;
        let mut points = Vec::new();
        let mut stages = Vec::new();
        let mut flows = Vec::new();
        let middle = s.method == Method::TrBdf2;
        let biases = std::iter::once((0., s.start, &*s.first))
            .chain(middle.then_some((GAMMA, s.start + GAMMA * h, s.stage.as_slice())))
            .chain([(1., s.end, &*s.last)]);
        for (u, t, x) in biases {
            let (g, q) = c.transient_jacobians(t, x)?;
            points.push(Point {
                sample: Sample::new(c, t, x),
                g,
                q,
            });
            if moving {
                flows.push((u, c.flow(t, x)?));
            }
        }
        let alpha = match s.method {
            Method::BackwardEuler => 1. / h,
            Method::TrBdf2 => 2. / (GAMMA * h),
            // SpiceTrap resamples -F after a jump and tags its Euler
            // restarts as BackwardEuler on the accepted dense step.
            Method::Trapezoidal | Method::SpiceTrap => 2. / h,
            Method::Gear2 => {
                return Err(SaltationError::Invalid(
                    "Gear history is not a one-step map",
                ))
            }
        };
        for (k, point) in points.iter().enumerate().skip(1) {
            let terms = if k == 1 {
                vec![
                    (f64::from(s.method != Method::BackwardEuler), -alpha),
                    (1., alpha),
                ]
            } else {
                let w = 1. / (GAMMA * (2. - GAMMA));
                vec![(0., alpha * (w - 1.)), (0., -alpha * w), (1., alpha)]
            };
            let lu = pool.linearize(&point.g, &point.q, alpha, &[])?;
            let mut left_time = vec![];
            let mut right_time = vec![];
            if moving {
                // b scales as 1/h. At a converged stage the width column
                // -sum(b Q)/h equals sum(a F)/h without charge cancellation.
                left_time.resize(slope.len(), 0.);
                right_time.resize(slope.len(), 0.);
                for (&(a, _), (u, flow)) in terms.iter().zip(&flows) {
                    if a != 0. {
                        for i in 0..slope.len() {
                            left_time[i] += a * ((1. - u) * slope[i] - flow[i] / h);
                            right_time[i] += a * (u * slope[i] + flow[i] / h);
                        }
                    }
                }
            }
            stages.push(Stage {
                lu,
                terms,
                left_time,
                right_time,
            });
        }
        Ok(Self { points, stages })
    }

    fn end_velocity(&self, work: &mut [f64]) -> Result<Vec<f64>> {
        // Only the TR-BDF2 endpoint depends on another implicit stage.
        let mut v = Vec::new();
        for (k, stage) in self.stages.iter().enumerate() {
            let mut rhs: Vec<_> = stage.right_time.iter().map(|r| -r).collect();
            if k == 1 {
                let b = stage.terms[1].1;
                for (r, q) in rhs.iter_mut().zip(self.points[1].q.product_rows(&v)) {
                    *r -= b * q;
                }
            }
            stage.lu.solve(&mut rhs, work);
            finite(&rhs)?;
            v = rhs;
        }
        Ok(v)
    }

    fn reverse(&mut self, lambda: &mut Vec<f64>, work: &mut [f64]) -> Result<[f64; 2]> {
        let mut times = [0.; 2];
        let mut bars = vec![vec![0.; lambda.len()]; self.points.len()];
        std::mem::swap(bars.last_mut().unwrap(), lambda);
        for stage in self.stages.iter().rev() {
            let (endpoint, parents) = bars.split_last_mut().unwrap();
            stage.lu.solve_transpose(endpoint, work);
            finite(endpoint)?;
            times[0] -= dot(endpoint, &stage.left_time);
            times[1] -= dot(endpoint, &stage.right_time);
            for (j, (&(a, b), point)) in stage.terms.iter().zip(&mut self.points).enumerate() {
                for (i, &l) in endpoint.iter().enumerate() {
                    let w = &mut point.sample.weights[i];
                    w.0 -= a * l;
                    w.1 -= b * l;
                    if j < parents.len() {
                        transpose_add(&mut parents[j], &point.g, i, -a * l);
                        transpose_add(&mut parents[j], &point.q, i, -b * l);
                    }
                }
            }
            bars.pop();
        }
        *lambda = bars.pop().unwrap();
        finite(lambda)?;
        Ok(times)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config};

    fn simulator(deck: &str, h: f64, dc: bool, workers: usize) -> Simulator {
        let config = Config {
            adaptive: false,
            initial_step: h,
            max_step: h,
            atol: 1e-11,
            rtol: 1e-10,
            osdi_workers: workers,
            ..Default::default()
        };
        Simulator::new(parse_netlist(deck).unwrap(), config, vec![], dc).unwrap()
    }

    // Independent forward-only oracle. Rebuild and relocalize every switch
    // on every perturbation. Do not replay the tape's nominal event times.
    struct Trace {
        output: f64,
        edges: Vec<(bool, f64)>,
        duty: f64,
        digest: u64,
    }

    fn forward(mut sim: Simulator, stop: f64) -> Trace {
        let out = sim.circuit.node("out").unwrap();
        let mut edges = Vec::new();
        let mut high = 0.;
        while sim.time < stop {
            let on = sim.circuit.switches[0].on;
            let (s, _) = sim.step(stop).unwrap();
            if on {
                high += s.end - s.start;
            }
            if sim.circuit.switches[0].on != on {
                edges.push((!on, s.end));
            }
        }
        Trace {
            output: sim.voltage(out),
            edges,
            duty: high / stop,
            digest: sim.trajectory_digest().unwrap(),
        }
    }

    fn certify<const N: usize>(
        names: [&str; N],
        p: [f64; N],
        gradient: &[DcMismatchDerivative],
        measure: impl Fn([f64; N]) -> f64,
    ) -> [f64; N] {
        let mut fine = [0.; N];
        assert_eq!(gradient.len(), N);
        for i in 0..N {
            let g = gradient[i];
            assert!((g.nominal / p[i] - 1.).abs() < 1e-14);
            for step in [2e-5, 1e-5] {
                let h = p[i].abs() * step;
                let mut plus = p;
                let mut minus = p;
                plus[i] += h;
                minus[i] -= h;
                let fd = (measure(plus) - measure(minus)) / (2. * h);
                let error = ((g.derivative - fd) / fd).abs();
                println!(
                    "{} h={h:e} adj={:.12e} FD={fd:.12e} relative={error:.3e}",
                    names[i], g.derivative
                );
                assert!(error <= 1e-6, "{} at h={h:e}: {error:e}", names[i]);
                fine[i] = fd;
            }
        }
        fine
    }

    const BUCK: [f64; 6] = [3., 10e-6, 10e-6, -0.1, 0.03, 0.35];
    const BUCK_STOP: f64 = 18.45e-6;
    const AXES: [&str; 6] = ["Rload", "Cfilt", "L1", "S1.vt", "S1.vh", "S1.ron"];

    fn buck([r, c, l, vt, vh, ron]: [f64; 6], workers: usize) -> Simulator {
        // Peak-current buck. A transresistance of 0.1 V/A senses the
        // inductor current. The freewheel diode conducts after turn-off.
        simulator(
            &format!(
                "Vin in 0 8
S1 in sw 0 sense {ron:e} 1meg {vt:e} {vh:e}
L1 sw mid {l:e}
Vsense mid out 0
H1 sense 0 Vsense 0.1
D1 0 sw 1e-10 0.026
Rload out 0 {r:e}
Cfilt out 0 {c:e}
.ic v(out)=2 i(L1)=0.65
.option switch=branch reltol=1e-12 vntol=1e-13 abstol=1e-14"
            ),
            4e-8,
            false,
            workers,
        )
    }

    #[test]
    fn buck_converter_saltation_and_fixed_event_ablation() -> Result<()> {
        let mut sim = buck(BUCK, 1);
        let target = Objective::Terminal(sim.circuit.node("out").unwrap());
        let tape = SwitchTape::record(&mut sim, BUCK_STOP, 1e-7)?;
        let (output, gradient) = tape.gradient(target, &AXES, 1)?;
        let (baseline, frozen) = tape.reverse(target, &AXES, 1, false)?;
        assert_eq!(output.to_bits(), baseline.to_bits());
        assert_eq!(tape.events().len(), 11);
        println!("buck Vout={output:.12} events={}", tape.events().len());
        let fd = certify(AXES, BUCK, &gradient, |p| {
            let y = forward(buck(p, 1), BUCK_STOP);
            assert_eq!(y.edges.len(), tape.events().len());
            for ((on, _), event) in y.edges.iter().zip(tape.events()) {
                assert_eq!(*on, event.on);
            }
            y.output
        });
        // Even a passive circuit parameter is wrong with frozen guards.
        for i in [2, 3, 4] {
            let error = ((frozen[i].derivative - fd[i]) / fd[i]).abs();
            println!("buck {} without saltation relative={error:.6e}", AXES[i]);
            assert!(error > 1e-2);
        }
        Ok(())
    }

    fn relaxation([vt, vh, r, c]: [f64; 4]) -> Simulator {
        simulator(
            &format!(
                "Vdd supply 0 1.2
R1 supply out {r:e}
C1 out 0 {c:e}
S1 out 0 out 0 360 2meg {vt:e} {vh:e}
.ic v(out)=0.32
.option switch=conductance"
            ),
            12e-9,
            true,
            1,
        )
    }

    #[test]
    fn schmitt_delay_and_duty_cycle() -> Result<()> {
        let p = [0.6, 0.12, 1200., 1e-9];
        let axes = ["S1.vt", "S1.vh", "R1", "C1"];
        let stop = 3.89e-6;
        let mut sim = relaxation(p);
        let tape = SwitchTape::record(&mut sim, stop, 1e-6)?;
        let nominal = forward(relaxation(p), stop);
        assert!(nominal.edges.len() >= 8);
        for objective in [Objective::EventTime(7), Objective::DutyCycle(0)] {
            let (value, g) = tape.gradient(objective, &axes, 4)?;
            let read = |y: &Trace| match objective {
                Objective::EventTime(i) => y.edges[i].1,
                _ => y.duty,
            };
            assert!((value / read(&nominal) - 1.).abs() < 1e-13);
            println!(
                "Schmitt {objective:?}={value:.12e} events={}",
                tape.events().len()
            );
            certify(axes, p, &g, |v| {
                let y = forward(relaxation(v), stop);
                assert_eq!(y.edges.len(), nominal.edges.len());
                read(&y)
            });
        }
        Ok(())
    }

    #[test]
    fn deterministic_workers_and_unmodified_forward_trajectory() -> Result<()> {
        let reference = forward(buck(BUCK, 1), BUCK_STOP);
        let run = |workers| -> Result<_> {
            let mut sim = buck(BUCK, workers);
            let out = sim.circuit.node("out").unwrap();
            let tape = SwitchTape::record(&mut sim, BUCK_STOP, 1e-7)?;
            let (value, gradient) = tape.gradient(Objective::Terminal(out), &AXES, workers)?;
            assert_eq!(sim.trajectory_digest(), Some(reference.digest));
            assert_eq!(reference.output.to_bits(), value.to_bits());
            assert_eq!(tape.events().len(), reference.edges.len());
            for (event, &(on, time)) in tape.events().iter().zip(&reference.edges) {
                assert_eq!((event.on, event.time.to_bits()), (on, time.to_bits()));
            }
            Ok(gradient
                .iter()
                .map(|g| g.derivative.to_bits())
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
        println!(
            "buck 1T = 4T, forward 0 ULP, trajectory digest {:016x}",
            reference.digest
        );
        Ok(())
    }

    #[test]
    fn smooth_switch_native_tape_and_two_step_oracle() -> Result<()> {
        let p = [160., 5000., 0.54, -0.22];
        let axes = ["S1.ron", "S1.roff", "S1.vt", "S1.vh"];
        let stop = 1.86e-6;
        for form in ["conductance", "branch"] {
            let build = |[ron, roff, vt, vh]: [f64; 4]| {
                simulator(
                    &format!(
                        "Vin in 0 1.8
Vctrl ctrl 0 PWL(0 0.45 0.4u 1 1.3u 0 2u 0.64)
S1 in out ctrl 0 {ron:e} {roff:e} {vt:e} {vh:e}
R1 out 0 1k
C1 out 0 3n
.option switch={form} reltol=1e-12 vntol=1e-13 abstol=1e-14"
                    ),
                    10e-9,
                    true,
                    1,
                )
            };
            let mut sim = build(p);
            let out = sim.circuit.node("out").unwrap();
            let mut tape = SwitchTape::record(&mut sim, stop, 1e-7)?;
            assert!(tape.events().is_empty());
            let objective = Objective::Terminal(out);
            let (value, g) = tape.gradient(objective, &axes, 4)?;
            let reference = forward(build(p), stop);
            assert_eq!(sim.trajectory_digest(), Some(reference.digest));
            assert_eq!(value.to_bits(), reference.output.to_bits());
            println!("smooth {form} Vout={value:.12}");
            certify(axes, p, &g, |v| forward(build(v), stop).output);

            // Cross-check the flow and charge weights against the native
            // adjoint on the same nonlinear trajectory, including DC startup.
            let native = adjoint::AdjointTape::record(&mut build(p), stop)?;
            let passive = ["R1", "C1"];
            let (_, expected) = native.objective_gradient(
                adjoint::TransientObjective::Terminal(out),
                &passive.map(|name| TransientParameter::Primitive(name.into())),
                1,
            )?;
            let (_, actual) = tape.gradient(objective, &passive, 1)?;
            for (a, e) in actual.iter().zip(expected) {
                assert!((a.derivative / e.derivative - 1.).abs() < 1e-12);
            }

            tape.modes[0].switch_mut(0).control = None;
            assert_eq!(
                tape.gradient(objective, &axes, 4).err(),
                Some(crate::error("missing smooth switch control").into())
            );
        }
        Ok(())
    }

    #[test]
    fn landing_rejects_a_coincident_device_change() -> Result<()> {
        let mut sim = relaxation([0.6, 0.12, 1200., 1e-9]);
        let before = sim.circuit.clone();
        let step = loop {
            let (step, _) = sim.step(1e-6)?;
            if before.switches[0].on != sim.circuit.switches[0].on {
                break step;
            }
            assert!(sim.time < 1e-6);
        };
        assert!(landing(&before, &step, &sim, 1e-6)?.is_some());
        let mut retuned = before.clone();
        retuned.switch_mut(0).ron *= 2.;
        assert_eq!(
            landing(&retuned, &step, &sim, 1e-6),
            Err(SaltationError::AmbiguousEvent)
        );
        let out = sim.circuit.node("out").unwrap();
        sim.circuit.add_test_tone(out, crate::Source::Dc(1e-6));
        assert_eq!(
            landing(&before, &step, &sim, 1e-6),
            Err(SaltationError::AmbiguousEvent)
        );
        Ok(())
    }

    #[test]
    fn issue_1545_reset_retains_source_currents_and_free_plate_charge() -> Result<()> {
        let build = |feed: f64, dc| {
            simulator(
                &format!(
                    "Vref ref 0 0.5
Vin in ref 0.5
Vctrl 0 ctrl PWL(0 0 1u -1)
S1 in out ctrl 0 120 8000 0.47 0.094
R1 out 0 1k
Cd in 0 1n
Cg ctrl 0 1p
Cf ctrl out {feed:e}
Cl out 0 3n"
                ),
                25e-9,
                dc,
                1,
            )
        };
        let stop = 0.853e-6;
        for dc in [true, false] {
            let mut sim = build(1e-9, dc);
            let out = sim.circuit.node("out").unwrap();
            let tape = SwitchTape::record(&mut sim, stop, 1e-6)?;
            let (_, g) = tape.gradient(Objective::Terminal(out), &["Cd", "Cg", "Cf"], 1)?;
            assert_eq!(g[0].derivative, 0.);
            assert_eq!(g[1].derivative, 0.);
            certify(["Cf"], [1e-9], &g[2..], |[v]| {
                forward(build(v, dc), stop).output
            });
            let (_, event) = tape.gradient(Objective::EventTime(0), &["Cg"], 1)?;
            assert_eq!(event[0].derivative, 0.);
        }
        Ok(())
    }

    #[test]
    fn floating_capacitor_reset_uses_summed_kcl_and_one_charge_row() -> Result<()> {
        let p = [120., 8000., 3e-9];
        let build = |[ron, roff, cap]: [f64; 3]| {
            simulator(
                &format!(
                    "Vin in 0 1.8
Vctrl ctrl 0 PWL(0 0 1u 1)
R1 out 0 1k
C1 out plate {cap:e}
R2 plate 0 1k
S1 in plate ctrl 0 {ron:e} {roff:e} 0.47 0.094
.option switch=conductance"
                ),
                25e-9,
                true,
                1,
            )
        };
        let stop = 0.853e-6;
        let mut sim = build(p);
        let tape = SwitchTape::record(&mut sim, stop, 1e-6)?;
        assert_eq!(tape.events().len(), 1);
        let c = &sim.circuit;
        let [out, plate] = ["out", "plate"].map(|name| c.node(name).unwrap());
        assert_eq!(c.floating_charge_groups(), &[vec![out.0, plate.0]]);
        let right = &tape.steps.iter().find(|s| s.mode == 1).unwrap().dense;
        let (jump, differential) = c.jump_linearization(right.start, &right.first)?;
        let (g, q) = c.transient_jacobians(right.start, &right.first)?;
        assert_eq!(differential, [plate.0]);
        for j in 0..right.first.len() {
            assert_eq!(jump.get(out.0, j), g.get(out.0, j) + g.get(plate.0, j));
            assert_eq!(jump.get(plate.0, j), q.get(plate.0, j));
        }
        let axes = ["S1.ron", "S1.roff", "C1"];
        let (_, gradient) = tape.gradient(Objective::Terminal(out), &axes, 1)?;
        certify(axes, p, &gradient, |v| forward(build(v), stop).output);
        Ok(())
    }

    #[test]
    fn grazing_sliding_and_chattering_fail_closed() -> Result<()> {
        let surface = EventSurface {
            dh_dx: &[1., -1.],
            dh_dt: -1.,
            dh_dp: &[1.],
            rearmed: false,
        };
        for rate in [0., 2_f64.powi(-42), -2_f64.powi(-42)] {
            let f = [2. + rate, 1.];
            let eps = 2_f64.powi(-42);
            assert_eq!(
                surface.event_time_sensitivity(&f, &[1., 2.], eps),
                Err(SaltationError::GrazingEvent)
            );
            assert!(matches!(
                surface.pullback(&f, &f, &[0., 1.], None, eps),
                Err(SaltationError::GrazingEvent)
            ));
        }
        assert_eq!(
            surface.event_time_sensitivity(&[f64::NAN, 0.], &[0., 0.], 0.),
            Err(SaltationError::NonFinite)
        );
        assert!(matches!(
            surface.pullback(&[2., 0.], &[0., 1.], &[1., 0.], None, 0.),
            Err(SaltationError::Sliding)
        ));

        // No jump is reported by the forward solver for this stationary
        // contact. A tape must still refuse to differentiate it.
        let mut grazing = simulator(
            "Vin in 0 1
Vctrl ctrl 0 0.625
S1 in out ctrl 0 20 1000 0.5 0.125
R1 out 0 100",
            1e-8,
            true,
            1,
        );
        assert!(matches!(
            SwitchTape::record(&mut grazing, 1e-7, 1e-7),
            Err(SaltationError::GrazingEvent)
        ));
        let mut slide = relaxation([0.6, 0., 1200., 1e-9]);
        assert!(matches!(
            SwitchTape::record(&mut slide, 1e-6, 1e-7),
            Err(SaltationError::Sliding)
        ));
        let mut chatter = relaxation([0.6, 1e-13, 1200., 1e-9]);
        assert!(matches!(
            SwitchTape::record(&mut chatter, 1e-6, 1e-7),
            Err(SaltationError::Chattering)
        ));
        Ok(())
    }

    #[test]
    fn continuous_and_reset_saltation_are_dual_to_moving_the_event() -> Result<()> {
        // h = x0 - 2 x1 + t - p0 + 2 p1.  Test a nonsymmetric reset
        // with both time and direct parameter dependence.
        let surface = EventSurface {
            dh_dx: &[1., -2.],
            dh_dt: 1.,
            dh_dp: &[-1., 2.],
            rearmed: true,
        };
        let incoming = [3., 1.];
        let outgoing = [1., 4.];
        let lambda = [2., -3.];
        let times = surface.event_time_sensitivity(&incoming, &[3., 2., 1., -1.], 1e-8)?;
        assert_eq!(times, [0., -3.]);
        let continuous = surface.pullback(&incoming, &outgoing, &lambda, None, 1e-8)?;
        assert_eq!(continuous.parameter_jump, [-6.5, 13.]);
        assert_eq!(continuous.gradient, [6.5, -13.]);
        assert_eq!(continuous.lambda_minus, [-4.5, 10.]);
        let reset = Reset {
            dx: &[0., 2., 1., -1.],
            dt: &[1., 2.],
            dp: &[1., 3., -2., 1.],
        };
        let jump = surface.pullback(&incoming, &outgoing, &lambda, Some(reset), 1e-8)?;
        for (j, [a, b]) in [[3., 1.], [2., -1.]].into_iter().enumerate() {
            let t = times[j];
            let left = [a + 3. * t, b + t];
            let right = [
                2. * left[1] + [1., 3.][j] + t - outgoing[0] * t,
                left[0] - left[1] + [-2., 1.][j] + 2. * t - outgoing[1] * t,
            ];
            let expected = dot(&lambda, &right);
            assert_eq!(
                dot(&jump.lambda_minus, &[a, b]) + jump.gradient[j],
                expected
            );
        }
        Ok(())
    }

    #[test]
    fn driven_switch_translates_steps_until_the_next_pwl_corner() -> Result<()> {
        let p = [120., 8000., 0.47, 0.094];
        let axes = ["S1.ron", "S1.roff", "S1.vt", "S1.vh"];
        let stop = 1.853e-6;
        for form in ["conductance", "branch"] {
            let build = |[ron, roff, vt, vh]: [f64; 4], method| {
                let mut sim = simulator(
                    &format!(
                        "Vin in 0 1.8
Vctrl ctrl 0 PWL(0 0 1u 1 2u 0)
S1 in out ctrl 0 {ron:e} {roff:e} {vt:e} {vh:e}
R1 out 0 1k
C1 out 0 3n
.option switch={form}"
                    ),
                    25e-9,
                    true,
                    1,
                );
                sim.config.method = method;
                sim
            };
            for method in [
                Method::BackwardEuler,
                Method::Trapezoidal,
                Method::SpiceTrap,
                Method::TrBdf2,
            ] {
                let mut sim = build(p, method);
                assert_eq!(sim.circuit.branch("S1").is_some(), form == "branch");
                let out = sim.circuit.node("out").unwrap();
                let tape = SwitchTape::record(&mut sim, stop, 1e-6)?;
                assert_eq!(tape.events().len(), 2);
                if method == Method::SpiceTrap {
                    for pair in tape.steps.windows(2).filter(|pair| pair[0].landing) {
                        assert_eq!(pair[0].dense.method, Method::SpiceTrap);
                        assert_eq!(pair[1].dense.method, Method::BackwardEuler);
                    }
                }
                let (_, g) = tape.gradient(Objective::Terminal(out), &axes, 1)?;
                println!("driven switch {form} {method:?}");
                certify(axes, p, &g, |v| {
                    let y = forward(build(v, method), stop);
                    assert!(matches!(y.edges.as_slice(), [(true, _), (false, _)]));
                    y.output
                });
            }
        }
        Ok(())
    }
}
