//! Fixed-path transient adjoint. Clock decisions are sampled on the left of
//! each edge. A controlled switch lands on its voltage guard in the simulator.
mod ledger;
mod timing;
use timing::Timing;
mod monodromy;
pub use ledger::{DefectEvaluator, ErrorLedger, LedgerWindow, Uncertified};
pub use monodromy::Monodromy;
pub(crate) use monodromy::Tone;

use super::{stage_history, AdjointLu, AdjointPool, Bias, History, ParamSpec, ScopedParam};
use crate::linear::all_finite;
use crate::{
    api::AmsError, error, linear::Matrix, Circuit, DenseStep, Logic, Method, Node, Simulator,
    Threshold, GROUND,
};
use std::{fmt, sync::Arc};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GuardId {
    Switch(usize),
    Monitor {
        part: u32,
        slot: u32,
        driver: crate::api::AmsDriverHandle,
    },
}

/// Discrete path signature. Guard times may move within the same path.
#[derive(Clone, Debug, PartialEq)]
pub enum Event {
    Clock {
        time: f64,
        switches: Vec<(usize, bool)>,
    },
    Guard {
        id: GuardId,
        level: Logic,
    },
}

impl GuardId {
    fn monitor(part: u32, slot: u32, driver: crate::api::AmsDriverHandle) -> Self {
        Self::Monitor { part, slot, driver }
    }
}

/// Reference signature for a fixed-path derivative, including the modes on entry.
#[derive(Clone, Debug, PartialEq)]
pub struct CellPath {
    initial_switches: Vec<bool>,
    initial_guards: Vec<(GuardId, Logic)>,
    pub events: Vec<Event>,
}

#[derive(Debug, PartialEq)]
pub enum CellError {
    Unstable(crate::Complex64, f64),
    Undecidable(crate::Complex64, f64),
    AmbiguousTie(usize),
    /// First differing or ambiguous event, indexed in forward order.
    PathChanged(usize),
    /// The guard crossing is unresolved at this event.
    Grazing(usize),
    /// The post-event charge projection has no regular local inverse.
    SingularProjection,
    Solver(AmsError),
}
impl From<AmsError> for CellError {
    fn from(e: AmsError) -> Self {
        Self::Solver(e)
    }
}
impl fmt::Display for CellError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unstable(v, d) | Self::Undecidable(v, d) => {
                let status = if matches!(self, Self::Unstable(..)) {
                    "UNSTABLE"
                } else {
                    "UNDECIDABLE"
                };
                write!(
                    f,
                    "{status} lambda={:.10e}{:+.10e}i delta={d:e}",
                    v.re, v.im
                )
            }
            Self::AmbiguousTie(i) => write!(
                f,
                "coincident guards at event {i} have unresolved order, add dead time"
            ),
            Self::PathChanged(i) => write!(f, "path changed at event {i}"),
            Self::Grazing(i) => write!(f, "grazing at event {i}"),
            Self::SingularProjection => write!(f, "singular jump projection"),
            Self::Solver(e) => e.fmt(f),
        }
    }
}
impl std::error::Error for CellError {}
type Result<T> = std::result::Result<T, CellError>;

#[derive(Clone)]
struct Point {
    t: f64,
    x: Arc<[f64]>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum TiePolicy {
    Strict,
    // Preserve all decisions but share a mesh point at coincident guards.
    Commuting,
}

#[derive(Clone)]
struct Tie {
    event: usize,
    normal: Vec<(Node, f64)>,
    // Change from turning just this contact. Pinned ties need no correction
    // unless the PAC drive separates their times.
    change: Option<(Vec<f64>, Vec<f64>)>,
}

#[derive(Clone)]
struct Guard {
    ties: Vec<Tie>,
    event: usize,
    normal: Vec<(Node, f64)>,
    min_rate: f64,
}

#[derive(Clone)]
struct Step {
    // A prescribed slope change can project the algebraic current at fixed
    // charge. The preceding window must retain its incoming endpoint.
    outgoing: Option<Point>,
    older: Option<Point>,
    moving_older: bool,
    interpolation: Option<Point>,
    fraction: f64,
    active: Vec<Node>,
    end: Point,
    method: Method,
    moving_start: bool,
    moving_end: bool,
    corner_origin: Option<usize>,
    guard: Option<Guard>,
}

impl Step {
    fn middle(&self) -> Option<&Point> {
        self.interpolation
            .as_ref()
            .filter(|_| self.method == Method::TrBdf2)
    }
}

struct Segment {
    circuit: Circuit,
    start: Point,
    steps: Vec<Step>,
    // Transition ramps translated by a previous guard time.
    ramp_origins: Vec<(usize, usize)>,
}
impl Segment {
    fn new(sim: &Simulator) -> Self {
        Self {
            circuit: sim.circuit.clone(),
            start: Point {
                t: sim.time,
                x: sim.x.clone(),
            },
            steps: vec![],
            ramp_origins: vec![],
        }
    }
    fn after_jump(&self, sim: &Simulator, origin: Option<usize>) -> Result<Self> {
        super::check_jump(&sim.circuit, sim.time)?;
        let mut next = Self::new(sim);
        for (i, (old, new)) in self
            .circuit
            .transitions
            .iter()
            .zip(sim.circuit.transitions.iter())
            .enumerate()
        {
            if old == new {
                next.ramp_origins
                    .extend(self.ramp_origins.iter().filter(|(id, _)| *id == i));
            } else if let Some(event) = origin {
                if old.next_break(sim.time).is_some() {
                    // Interrupting a queued ramp would also move its starting value.
                    return Err(CellError::PathChanged(event));
                }
                next.ramp_origins.push((i, event));
            } else if old.next_break(sim.time).is_some()
                && self.ramp_origins.iter().any(|(id, _)| *id == i)
            {
                return Err(error("clock interrupts a guard-driven ramp").into());
            }
        }
        Ok(next)
    }

    fn corner_origin(&self, t: f64, limit: f64, event: usize) -> Result<Option<usize>> {
        let mut fixed = t == limit || self.circuit.fixed_corner(t);
        let mut origin = None;
        for (i, _) in self
            .circuit
            .transitions
            .iter()
            .enumerate()
            .filter(|(_, tr)| tr.is_corner(t))
        {
            if let Some(&(_, id)) = self.ramp_origins.iter().find(|(k, _)| *k == i) {
                if origin.replace(id).is_some_and(|old| old != id) {
                    return Err(CellError::PathChanged(event));
                }
            } else {
                fixed = true;
            }
        }
        if fixed && origin.is_some() {
            return Err(CellError::PathChanged(event));
        }
        Ok(origin)
    }

    fn accumulate_ramp_times(&self, t: f64, h: f64, wf: &[f64], event_bars: &mut [f64]) {
        // KVL contains -V(t-tau). Its explicit tau derivative is +V'.
        // Use the same time stencil as the mesh column at a ramp corner.
        for &(i, event) in &self.ramp_origins {
            let tr = &self.circuit.transitions[i];
            let (lo, hi) = time_stencil(t, h);
            event_bars[event] += wf[tr.branch.0] * (tr.value(hi) - tr.value(lo)) / (hi - lo);
        }
    }

    fn last(&self) -> &Point {
        self.steps.last().map_or(&self.start, |s| &s.end)
    }
}

/// Accepted stage states and one circuit configuration per charge projection.
/// The reverse sweep restamps one step at a time and releases its factors.
pub struct CellTape {
    segments: Vec<Segment>,
    path: CellPath,
    initial_dc: bool,
    workers: usize,
}

impl CellTape {
    /// Advance through ordered, fixed clock times up to and including `until`.
    /// At each clock, `drive` reads the left state and returns simultaneous
    /// (externally controlled switch index, desired state) assignments.
    /// Their ordered values form the decision word used by the path check.
    /// The accepted step widths are frozen between landings. An isolated
    /// affine guard moves its landing, subsequent free mesh points and any
    /// transition ramp it starts, up to the next prescribed breakpoint.
    /// Pass the nominal tape's `path()` when differentiating a replay.
    pub fn record(
        sim: &mut Simulator,
        until: f64,
        clocks: &[f64],
        mut drive: impl FnMut(usize, &Simulator) -> Vec<(usize, bool)>,
    ) -> Result<Self> {
        Self::record_with(sim, until, clocks, &mut drive, TiePolicy::Strict)
    }

    pub fn record_with(
        sim: &mut Simulator,
        until: f64,
        clocks: &[f64],
        mut drive: impl FnMut(usize, &Simulator) -> Vec<(usize, bool)>,
        policy: TiePolicy,
    ) -> Result<Self> {
        Self::record_inner(sim, until, clocks, &mut drive, false, None, policy)
    }

    /// Stop on the right side of the next specified autonomous landing.
    /// The horizon is a strict upper bound, not a prescribed endpoint.
    pub fn record_to_section(
        sim: &mut Simulator,
        until: f64,
        id: GuardId,
        level: Logic,
    ) -> Result<Self> {
        Self::section_with(sim, until, id, level, TiePolicy::Strict)
    }

    pub(crate) fn section_with(
        sim: &mut Simulator,
        until: f64,
        id: GuardId,
        level: Logic,
        policy: TiePolicy,
    ) -> Result<Self> {
        if !sim.circuit.autonomous_after(sim.time) || !matches!(level, Logic::High | Logic::Low) {
            return Err(error("section requires autonomous forcing and a binary edge").into());
        }
        Self::record_inner(
            sim,
            until,
            &[],
            &mut |_, _| vec![],
            false,
            Some(Event::Guard { id, level }),
            policy,
        )
    }

    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        self.segments
            .iter()
            .flat_map(|seg| std::iter::once(&seg.start).chain(seg.steps.iter().map(|s| &s.end)))
            .map(|p| (p.t, p.x.as_ref()))
    }

    pub(crate) fn step_count(&self) -> usize {
        self.segments.iter().map(|seg| seg.steps.len()).sum()
    }

    pub(crate) fn dense_steps(&self) -> impl Iterator<Item = (&Circuit, DenseStep)> {
        self.segments.iter().flat_map(|seg| {
            let mut start = &seg.start;
            seg.steps.iter().map(move |s| {
                let a = s.outgoing.as_ref().unwrap_or(start);
                start = &s.end;
                let (middle, stage) = s.middle().map_or_else(
                    || {
                        (
                            0.5,
                            a.x.iter()
                                .zip(s.end.x.iter())
                                .map(|(x, y)| 0.5 * (x + y))
                                .collect(),
                        )
                    },
                    |m| (s.fraction, m.x.to_vec()),
                );
                (
                    &seg.circuit,
                    DenseStep {
                        start: a.t,
                        end: s.end.t,
                        first: a.x.clone(),
                        last: s.end.x.clone(),
                        method: s.method,
                        middle,
                        stage,
                    },
                )
            })
        })
    }

    fn record_inner(
        sim: &mut Simulator,
        until: f64,
        clocks: &[f64],
        drive: &mut impl FnMut(usize, &Simulator) -> Vec<(usize, bool)>,
        ledger: bool,
        section: Option<Event>,
        policy: TiePolicy,
    ) -> Result<Self> {
        if !sim.time.is_finite()
            || !until.is_finite()
            || until <= sim.time
            || clocks
                .iter()
                .any(|&t| !t.is_finite() || t <= sim.time || t > until)
            || clocks.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(error("invalid cell tape clock mesh").into());
        }
        if !sim.config.atol.is_finite() || sim.config.atol < 0. || !all_finite(&sim.x) {
            return Err(error("invalid cell tape initial state or tolerance").into());
        }
        super::check_jump(&sim.circuit, sim.time)?;
        if !sim.circuit.supports_adjoint() {
            return Err(error("device does not support ADJOINT recording").into());
        }
        if sim.config.white_noise_seed.is_some()
            || (!ledger && (sim.circuit.tral.is_some() || sim.config.tral.is_some()))
            || !sim.circuit.periodic_memoryless()
        {
            return Err(
                error("cell tape requires deterministic memoryless devices and TRAL=off").into(),
            );
        }
        let mut tape = Self {
            segments: vec![Segment::new(sim)],
            path: CellPath {
                initial_switches: sim.circuit.switches.iter().map(|s| s.on).collect(),
                initial_guards: sim
                    .guards
                    .iter()
                    .map(|g| (GuardId::monitor(g.part, g.slot, g.driver), g.state()))
                    .collect(),
                events: vec![],
            },
            initial_dc: sim.at_initial_dc(),
            workers: sim.config.osdi_workers,
        };
        let mut moving_start = false;
        for (tick, end) in clocks.iter().copied().chain([until]).enumerate() {
            while sim.time < end {
                let index = tape.path.events.len();
                moving_start = tape.record_step(sim, end, moving_start, ledger, policy)?;
                if let Some(target @ Event::Guard { id, .. }) = &section {
                    let events = &tape.path.events[index..];
                    if let Some(k) = events.iter().position(|e| e == target) {
                        // Passive observations can precede a different guard's landing.
                        // Complementary switches may share one affine guard.
                        let landed = tape.segments.iter().rev().take(2).any(|seg| {
                            seg.steps
                                .last()
                                .filter(|s| s.end.t == sim.time)
                                .and_then(|s| s.guard.as_ref())
                                .is_some_and(|g| {
                                    matches!(id, GuardId::Switch(_))
                                        || g.event == index + k
                                        || g.ties.iter().any(|t| t.event == index + k)
                                })
                        });
                        if !landed || events[k + 1..].contains(target) {
                            return Err(CellError::PathChanged(index));
                        }
                        return Ok(tape);
                    }
                }
            }
            if tick < clocks.len() {
                let switches = drive(tick, sim);
                tape.clock(sim, switches)?;
            }
        }
        if section.is_some() {
            return Err(CellError::PathChanged(tape.path.events.len()));
        }
        Ok(tape)
    }

    fn record_step(
        &mut self,
        sim: &mut Simulator,
        end: f64,
        moving_start: bool,
        ledger: bool,
        policy: TiePolicy,
    ) -> Result<bool> {
        let span = end - self.segments[0].start.t;
        let segment = self.segments.last_mut().unwrap();
        let c = &segment.circuit;
        let left_guards = sim.guards.clone();
        let previous = sim.previous_charge_sample().map(|p| Point {
            t: p.time,
            x: p.x.clone(),
        });
        let (s, edges) = sim.step(end)?;
        if !s.end.is_finite() || s.end <= s.start || !all_finite(&s.last) || !all_finite(&s.stage) {
            return Err(error("invalid cell waveform sample").into());
        }
        super::check_jump(&sim.circuit, s.start)?;
        let index = self.path.events.len();
        // Adaptive cycle-energy replay projects source currents at fixed
        // charge too. Keep both limits for quadrature at a gate corner.
        let source_corner = (ledger || (sim.event_shooting && sim.config.adaptive))
            && c.capacitive_source_corner(s.start);
        let projected = !Arc::ptr_eq(&s.first, &segment.last().x);
        if projected && !(source_corner && sim.circuit.same_devices(c)) {
            // A left-endpoint cascade has no isolated root on this step.
            return Err(CellError::PathChanged(index));
        }
        if left_guards.iter().any(|g| g.grazing(&s, sim.config.atol)) {
            return Err(CellError::Grazing(index));
        }
        // In shooting the uncertainty in a landing time is measured against
        // the cell duration. The final step can be arbitrarily short even
        // for a transverse crossing, and changes on each mesh refinement.
        let window = if sim.event_shooting {
            span
        } else {
            s.end - s.start
        };
        let min_rate = 8. * sim.config.atol / window;
        let (guard, observed) = landing(c, sim, &s, edges, index, policy, min_rate)?;
        let jumped = !sim.circuit.same_devices(c);
        let fixed = s.end == end || c.is_corner(s.end);
        if jumped && guard.is_none() {
            return Err(CellError::PathChanged(index));
        }
        if let Some(g) = guard.as_ref().filter(|_| fixed) {
            // A prescribed clock crossing cannot move relative to a forcing
            // corner under a perturbation of the shooting state. Retain the
            // landing and its normal for a PAC drive on the clock itself.
            let clock = |event: usize| {
                let Event::Guard {
                    id: GuardId::Switch(i),
                    ..
                } = observed[event - index]
                else {
                    return false;
                };
                c.switches[i]
                    .discrete_control()
                    .is_some_and(|(p, n)| c.prescribed_ramp(p, n, s.end))
            };
            if !sim.event_shooting
                || policy != TiePolicy::Commuting
                || s.end == end
                || !c.fixed_corner(s.end)
                || !clock(g.event)
                || g.ties.iter().any(|tie| !clock(tie.event))
            {
                return Err(CellError::PathChanged(index));
            }
        }
        let origin = guard.as_ref().map(|g| g.event);
        let corner_origin = segment.corner_origin(s.end, end, index)?;
        let moving_end = guard.is_some() || corner_origin.is_some() || (moving_start && !fixed);
        self.path.events.extend(observed);
        let DenseStep {
            start,
            end: t,
            method,
            mut stage,
            middle,
            last,
            first,
        } = s;
        let outgoing = if projected {
            Some(Point { t: start, x: first })
        } else if source_corner
            && !sim.config.adaptive
            && method == Method::BackwardEuler
            && !c.traits().nl_charge
        {
            // Fixed Euler restarts only need charge for the solve. Rebuild
            // the chord from the right-hand current for quadrature as well.
            let x = c.solve_consistent_ic_at_jump(start, &first, &sim.config.backend)?;
            for ((mid, a), b) in stage.iter_mut().zip(&x).zip(last.iter()) {
                *mid = 0.5 * (a + b);
            }
            Some(Point {
                t: start,
                x: x.into(),
            })
        } else {
            None
        };
        let moving_older = segment.steps.last().is_some_and(|s| s.moving_start);
        // Multistep dense output may be linear or slope-limited. Reconstruct
        // from its true previous endpoint when evaluating a smooth defect.
        let interpolation = if ledger && matches!(method, Method::Gear2 | Method::SpiceTrap) {
            segment
                .steps
                .last()
                .and_then(|s| s.outgoing.clone())
                .or_else(|| previous.clone())
        } else {
            None
        }
        .or_else(|| {
            (ledger || method == Method::TrBdf2).then(|| Point {
                t: start + middle * (t - start),
                x: stage.into(),
            })
        });
        segment.steps.push(Step {
            outgoing,
            older: previous.filter(|_| method == Method::Gear2),
            moving_older,
            method,
            moving_start,
            moving_end,
            corner_origin,
            guard,
            active: if ledger {
                sim.active_tral_rows()
            } else {
                vec![]
            },
            interpolation,
            fraction: middle,
            end: Point { t, x: last },
        });
        if jumped {
            let next = segment.after_jump(sim, origin)?;
            self.segments.push(next);
        }
        Ok(moving_end)
    }

    fn clock(&mut self, sim: &mut Simulator, switches: Vec<(usize, bool)>) -> Result<()> {
        for (k, &(i, _)) in switches.iter().enumerate() {
            if sim
                .circuit
                .switches
                .get(i)
                .is_none_or(|s| s.control.is_some())
                || switches[..k].iter().any(|&(j, _)| j == i)
            {
                return Err(error("invalid clock switch assignment").into());
            }
        }
        if switches
            .iter()
            .any(|&(i, on)| sim.circuit.switches[i].on != on)
        {
            let seed = sim.jump_seed()?;
            let old = sim.circuit.clone();
            for &(i, on) in &switches {
                sim.circuit.runtime_switch_mut(i).on = on;
            }
            let edges = match sim.jump_from(&seed) {
                Ok(e) => e,
                Err(e) => {
                    sim.circuit = old;
                    return Err(e.into());
                }
            };
            let next = self.segments.last().unwrap().after_jump(sim, None)?;
            self.segments.push(next);
            self.path.events.push(Event::Clock {
                time: sim.time,
                switches,
            });
            for edge in edges {
                self.path.events.push(Event::Guard {
                    id: GuardId::monitor(edge.part, edge.slot, edge.driver),
                    level: edge.value,
                });
            }
            // Include any dependent switches that settled at this clock.
            for (i, sw) in old.switches.iter().enumerate() {
                if sw.control.is_some() && sw.on != sim.circuit.switches[i].on {
                    self.path.events.push(Event::Guard {
                        id: GuardId::Switch(i),
                        level: if sw.on { Logic::Low } else { Logic::High },
                    });
                }
            }
        } else {
            self.path.events.push(Event::Clock {
                time: sim.time,
                switches,
            });
        }
        Ok(())
    }

    pub fn path(&self) -> &CellPath {
        &self.path
    }

    /// Compare against a reference run before differentiating a perturbed cell.
    pub fn check_path(&self, expected: &CellPath) -> Result<()> {
        if self.path.initial_switches != expected.initial_switches
            || self.path.initial_guards != expected.initial_guards
        {
            return Err(CellError::PathChanged(0));
        }
        if let Some(i) = self
            .path
            .events
            .iter()
            .zip(&expected.events)
            .position(|(a, b)| a != b)
        {
            return Err(CellError::PathChanged(i));
        }
        if self.path.events.len() != expected.events.len() {
            return Err(CellError::PathChanged(
                self.path.events.len().min(expected.events.len()),
            ));
        }
        Ok(())
    }

    /// Pull a terminal linear objective back to the initial state on this path.
    pub fn backward(&self, objective: &[f64], expected: &CellPath) -> Result<Vec<f64>> {
        self.reverse(objective, expected, &mut |_, _, _, _| Ok(()), None)
    }

    /// OSDI instance sensitivities, including the initial DC operating point
    /// and both sides of every charge projection. Other starting states are
    /// held fixed. Reductions are per parameter.
    pub fn param_gradient(
        &self,
        objective: &[f64],
        params: &[ParamSpec],
        workers: usize,
        expected: &CellPath,
    ) -> Result<Vec<f64>> {
        let params: Vec<_> = params.iter().map(ScopedParam::from).collect();
        self.param_gradient_scoped(objective, &params, workers, expected)
    }

    /// As in [`Self::param_gradient`], with per-device model or instance scope.
    pub fn param_gradient_scoped(
        &self,
        objective: &[f64],
        params: &[ScopedParam],
        workers: usize,
        expected: &CellPath,
    ) -> Result<Vec<f64>> {
        self.check_path(expected)?;
        if workers == 0 {
            return Err(error("parameter gradient needs at least one worker").into());
        }
        let first = &self.segments[0];
        // A shared endpoint can be five visits apart across two TR-BDF2
        // steps. Reuse only the memoryless partials, never the contractions.
        let mut recent: [Option<Point>; 5] = Default::default();
        let mut next = 0;
        let mut probes = Vec::with_capacity(params.len());
        for p in params {
            let probe = first.circuit.transient_stencil(p)?;
            let rows = probe.rows();
            let dest: Vec<_> = rows
                .iter()
                .map(|&i| first.circuit.residual_row(Node(i as usize)))
                .collect();
            let partials = vec![Vec::new(); recent.len()];
            probes.push((probe, vec![0.; dest.len()], partials, dest, 0.));
        }
        let mut visit = |point: &Point, dc: bool, wf: &[f64], wq: &[f64]| {
            #[cfg(test)]
            if super::tests::BASELINE.get() {
                recent.fill(None);
            }
            let hit = recent.iter().position(|p| {
                p.as_ref().is_some_and(|p| {
                    !dc && p.t.to_bits() == point.t.to_bits() && Arc::ptr_eq(&p.x, &point.x)
                })
            });
            let slot = hit.unwrap_or(next);
            if hit.is_none() {
                recent[slot] = Some(point.clone());
                next = (next + 1) % recent.len();
            }
            crate::linear::parallel(
                &mut probes,
                workers,
                1,
                |_, (probe, local, partials, dest, grad)| {
                    let partial = &mut partials[slot];
                    if hit.is_none() {
                        for (v, &row) in local.iter_mut().zip(probe.rows()) {
                            *v = point.x[row as usize];
                        }
                        let flags = if dc {
                            zams_osdi::abi::ANALYSIS_DC | zams_osdi::abi::ANALYSIS_STATIC
                        } else {
                            zams_osdi::abi::ANALYSIS_TRAN
                        };
                        partial.clear();
                        partial.extend(probe.checked_partial(local, point.t, flags)?);
                    }
                    for (&row, &(df, dq)) in dest.iter().zip(partial.iter()) {
                        if !df.is_finite() || !dq.is_finite() {
                            return Err(error("non-finite cell parameter partial"));
                        }
                        if row != GROUND {
                            *grad += wf[row.0] * df + wq[row.0] * dq;
                        }
                    }
                    Ok(())
                },
            )?;
            Ok(())
        };
        let mut pool = AdjointPool::new(self.workers);
        let mut initial =
            self.reverse_with_pool(objective, expected, &mut visit, None, None, &mut pool)?;
        if self.initial_dc && !params.is_empty() {
            let dc = pool.initial_dc(&first.circuit, first.start.t, &first.start.x)?;
            let zeros = vec![0.; initial.len()];
            let mut work = vec![0.; initial.len()];
            dc.solve_transpose(&mut initial, &mut work)?;
            for v in &mut initial {
                *v = -*v;
            }
            for node in first.circuit.dc_clamps() {
                initial[node.0] = 0.;
            }
            visit(&first.start, true, &initial, &zeros)?;
        }
        let result: Vec<_> = probes.into_iter().map(|p| p.4).collect();
        if result.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite cell parameter gradient").into());
        }
        Ok(result)
    }

    fn reverse(
        &self,
        objective: &[f64],
        expected: &CellPath,
        visit: &mut Visitor<'_>,
        ledger: Option<&mut ledger::Accumulator<'_>>,
    ) -> Result<Vec<f64>> {
        self.reverse_with_pool(
            objective,
            expected,
            visit,
            ledger,
            None,
            &mut AdjointPool::new(self.workers),
        )
    }

    fn reverse_with_pool(
        &self,
        objective: &[f64],
        expected: &CellPath,
        visit: &mut Visitor<'_>,
        mut ledger: Option<&mut ledger::Accumulator<'_>>,
        mut timing: Option<&mut Timing>,
        pool: &mut AdjointPool,
    ) -> Result<Vec<f64>> {
        self.check_path(expected)?;
        if let Some(g) = self
            .segments
            .iter()
            .flat_map(|seg| &seg.steps)
            .filter_map(|s| s.guard.as_ref())
            .find(|g| !g.ties.is_empty())
        {
            return Err(CellError::AmbiguousTie(g.event));
        }
        if objective.len() != self.segments[0].start.x.len()
            || !objective.iter().all(|v| v.is_finite())
        {
            return Err(error("invalid cell tape terminal objective").into());
        }
        let mut rhs = objective.to_vec();
        let mut time_bar = match &timing {
            Some(Timing::Section { time_seed, .. }) => *time_seed,
            _ => 0.,
        };
        let mut event_bars = vec![0.; self.path.events.len()];
        let mut scratch = ReverseScratch::new(rhs.len());
        for (i, segment) in self.segments.iter().enumerate().rev() {
            if let Some(post) = self.segments.get(i + 1) {
                if let Some(Timing::Phase(trace)) = &mut timing {
                    trace.outgoing(post, &rhs)?;
                }
                reverse_jump(
                    segment,
                    post,
                    &mut rhs,
                    &mut time_bar,
                    &mut event_bars,
                    visit,
                    (pool, &mut scratch.work),
                )?;
            }
            scratch.cache = StepCache::default();
            let mut lag = None;
            for (k, step) in segment.steps.iter().enumerate().rev() {
                let start = if k == 0 {
                    &segment.start
                } else {
                    &segment.steps[k - 1].end
                };
                let older = reverse_step(
                    segment,
                    step.outgoing.as_ref().unwrap_or(start),
                    step,
                    &mut rhs,
                    (&mut time_bar, &mut event_bars),
                    (visit, ledger.as_deref_mut(), timing.as_deref_mut()),
                    (pool, &mut scratch),
                )?;
                // The next BDF2 step also depends directly on this left endpoint.
                if let Some(time) = lag {
                    for (r, bar) in rhs.iter_mut().zip(&scratch.lag) {
                        *r += bar;
                    }
                    time_bar += time;
                }
                if older.is_some() {
                    std::mem::swap(&mut scratch.bars[0], &mut scratch.lag);
                }
                lag = older;
            }
        }
        if !rhs.iter().all(|v| v.is_finite()) || !time_bar.is_finite() {
            return Err(error("non-finite cell adjoint").into());
        }
        Ok(rhs)
    }
}

// For independent contacts the two saltation products agree if each
// leaves the other guard and rate unchanged and their flow jumps add.
// Check both intermediate projections, including algebraic outputs (PAC).
fn commuting_change(
    c: &Circuit,
    sim: &Simulator,
    s: &DenseStep,
    first: usize,
    second: usize,
) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
    let t = s.end;
    let left = &s.last;
    let mut work = Vec::new();
    let mut state = |c: &Circuit, x: &[f64]| -> Result<_> {
        let f = c.flow(t, x)?;
        let (m, rows) = c.jump_linearization(t, x)?;
        let (ft, qt) = time_partials(c, &Point { t, x: x.into() }, t - s.start)?;
        let mut v = ft;
        for i in rows {
            v[i] = qt[i] + f[i];
        }
        AdjointLu::factor(&m)?.solve(&mut v, &mut work)?;
        Ok((f, v))
    };
    let (base, velocity) = state(c, left)?;
    let mut dx: Vec<_> = sim.x.iter().zip(left.iter()).map(|(r, l)| r - l).collect();
    let mut df: Vec<_> = sim
        .circuit
        .flow(t, &sim.x)?
        .iter()
        .zip(&base)
        .map(|(r, l)| r - l)
        .collect();
    let mut scale_x = vec![0.; left.len()];
    let mut scale_f = scale_x.clone();
    let mut change = None;
    for (i, j) in [(first, second), (second, first)] {
        let mut mid = c.clone();
        mid.runtime_switch_mut(i).on = !c.switches[i].on;
        let x = mid.solve_consistent_ic_at_jump(t, left, &sim.config.backend)?;
        let (f, v) = state(&mid, &x)?;
        let (p, n) = c.switches[j].discrete_control().unwrap();
        let g = |x: &[f64]| crate::voltage(x, p) - crate::voltage(x, n);
        if (g(&x) - g(left)).abs() > 1e-10 * (1. + g(left).abs())
            || (g(&v) - g(&velocity)).abs() > 1e-8 * g(&velocity).abs()
        {
            return Ok(None);
        }
        let mut xdiff = vec![];
        let mut fdiff = vec![];
        for k in 0..x.len() {
            let a = x[k] - left[k];
            let b = f[k] - base[k];
            dx[k] -= a;
            df[k] -= b;
            scale_x[k] += a.abs();
            scale_f[k] += b.abs();
            xdiff.push(a);
            fdiff.push(b);
        }
        change = Some((xdiff, fdiff));
    }
    if dx
        .iter()
        .zip(scale_x)
        .chain(df.iter().zip(scale_f))
        .any(|(d, a)| d.abs() > 1e-10 * (1. + a))
    {
        return Ok(None);
    }
    Ok(change)
}

fn landing(
    c: &Circuit,
    sim: &Simulator,
    s: &DenseStep,
    edges: Vec<crate::Crossing>,
    index: usize,
    policy: TiePolicy,
    min_rate: f64,
) -> Result<(Option<Guard>, Vec<Event>)> {
    let mut guard: Option<Guard> = None;
    let mut observed = vec![];
    let pinned = |normal: &[(Node, f64)]| {
        let pins = c.pinned_supplies(s.first.len());
        normal.iter().all(|(p, _)| *p == GROUND || pins[p.0])
    };
    if policy == TiePolicy::Strict && edges.windows(2).any(|w| w[0].time == w[1].time) {
        return Err(CellError::PathChanged(index));
    }
    for edge in edges {
        let id = GuardId::monitor(edge.part, edge.slot, edge.driver);
        let g = sim
            .guards
            .iter()
            .find(|g| g.part == edge.part && g.slot == edge.slot && g.driver == edge.driver)
            .ok_or(CellError::PathChanged(index))?;
        if g.invasive {
            // At UVLO recovery a low/high publication can land on the supply
            // surface instead of either pad threshold. The pad normal below
            // only applies to an isolated pad crossing.
            let recovery = g.supply_surface(s).is_some_and(|(p, last)| {
                (last == 0. && edge.time == s.end && 2. * p.a + p.b > 0.)
                    || p.roots()
                        .into_iter()
                        .any(|u| 2. * p.a * u + p.b > 0. && s.time_at(u) == edge.time)
            });
            if recovery
                || (edge.time - s.end).abs() > 1e-12 * (s.end - s.start)
                || g.tx != 0.
                || !matches!(edge.value, Logic::High | Logic::Low)
            {
                return Err(CellError::PathChanged(index));
            }
            let mut normal = vec![(g.pad, 1.)];
            match g.threshold {
                Threshold::Absolute { .. } => {}
                Threshold::Differential { reference, .. } => normal.push((reference, -1.)),
                Threshold::Ratio {
                    vdd,
                    vss,
                    low,
                    high,
                } => {
                    let ratio = if edge.value == Logic::High { high } else { low };
                    normal.extend([(vdd, -ratio), (vss, ratio - 1.)]);
                }
                _ => return Err(error("cell tape requires an affine landing guard").into()),
            }
            let event = index + observed.len();
            if let Some(g) = &mut guard {
                if policy == TiePolicy::Strict {
                    return Err(CellError::PathChanged(index));
                }
                if !pinned(&g.normal) || !pinned(&normal) {
                    return Err(CellError::AmbiguousTie(event));
                }
                g.ties.push(Tie {
                    event,
                    normal,
                    change: None,
                });
            } else {
                guard = Some(Guard {
                    event,
                    normal,
                    min_rate,
                    ties: vec![],
                });
            }
        }
        observed.push(Event::Guard {
            id,
            level: edge.value,
        });
    }

    let mut surface = None;

    for (i, sw) in c.switches.iter().enumerate() {
        let Some((p, n)) = sw.discrete_control() else {
            continue;
        };
        let level = sw.threshold + if sw.on { -sw.hysteresis } else { sw.hysteresis };
        let poly = s.sample_polynomial(|x| crate::voltage(x, p) - crate::voltage(x, n) - level);
        if !all_finite(&[poly.a, poly.b, poly.c]) || poly.grazing(sim.config.atol) {
            return Err(CellError::Grazing(index + observed.len()));
        }
        let on = sim.circuit.switches[i].on;
        if sw.on != on {
            // One bordered equation for complementary contacts on exactly
            // the same affine surface. Retain both decisions in the path.
            // The transient root finder stops within eight absolute-time
            // ulps. On a long run the corresponding voltage can exceed atol.
            let rounding = (if policy == TiePolicy::Strict {
                8.
            } else {
                (sim.stats.accepted as f64 + 1.).max(1024.)
            }) * f64::EPSILON
                * s.end.abs()
                * (2. * poly.a + poly.b).abs()
                / (s.end - s.start);
            if poly.at(1.).abs()
                > sim
                    .config
                    .atol
                    .max(1e-12 * (1. + level.abs()))
                    .max(rounding)
            {
                return Err(CellError::PathChanged(index + observed.len()));
            }
            if let Some(g) = &mut guard {
                // Independent references have zero perturbation in the autonomous
                // solve. Keep distinct normals for PAC, which may drive a reference.
                let equivalent = surface.is_some_and(|(a, b, _)| {
                    sim.event_shooting && {
                        let fixed = c.pinned_supplies(s.last.len());
                        let free = |v: Node| if v == GROUND || fixed[v.0] { GROUND } else { v };
                        [free(a), free(b)] == [free(p), free(n)]
                            || [free(a), free(b)] == [free(n), free(p)]
                    }
                });
                if !(equivalent && policy == TiePolicy::Strict)
                    && surface != Some((p, n, level))
                    && surface != Some((n, p, -level))
                {
                    let event = index + observed.len();
                    if policy == TiePolicy::Strict {
                        return Err(CellError::PathChanged(event));
                    }
                    let normal = vec![(p, 1.), (n, -1.)];
                    let change = if equivalent || (pinned(&g.normal) && pinned(&normal)) {
                        None
                    } else if let Event::Guard {
                        id: GuardId::Switch(first),
                        ..
                    } = observed[g.event - index]
                    {
                        if !g.ties.is_empty() {
                            return Err(CellError::AmbiguousTie(event));
                        }
                        Some(
                            commuting_change(c, sim, s, first, i)
                                .ok()
                                .flatten()
                                .ok_or(CellError::AmbiguousTie(event))?,
                        )
                    } else {
                        return Err(CellError::AmbiguousTie(event));
                    };
                    g.ties.push(Tie {
                        event,
                        normal,
                        change,
                    });
                }
            } else {
                surface = Some((p, n, level));
                guard = Some(Guard {
                    ties: vec![],
                    event: index + observed.len(),
                    normal: vec![(p, 1.), (n, -1.)],
                    min_rate,
                });
            }
            observed.push(Event::Guard {
                id: GuardId::Switch(i),
                level: if on { Logic::High } else { Logic::Low },
            });
        }
    }
    Ok((guard, observed))
}

// Weights contract the raw device residual and charge partials at fixed bias.
type Visitor<'a> = dyn FnMut(&Point, bool, &[f64], &[f64]) -> crate::Result<()> + 'a;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn transpose_add(out: &mut [f64], m: &Matrix, rhs: &[f64], scale: f64) {
    for (i, &v) in rhs.iter().enumerate() {
        for &(j, a) in m.row(i) {
            out[j] += a * (scale * v);
        }
    }
}

fn time_stencil(t: f64, h: f64) -> (f64, f64) {
    let dt = (1e-5 * h).max(8. * f64::EPSILON * t.abs());
    ((t - dt).max(0.), t + dt)
}

// Explicit time partials of unlimited residuals at fixed x, including devices
// with time-dependent charge. Only evaluated for moving mesh points.
fn time_partials(c: &Circuit, p: &Point, h: f64) -> crate::Result<(Vec<f64>, Vec<f64>)> {
    let (lo, hi) = time_stencil(p.t, h);
    let diff = |mut right: Vec<f64>, left: Vec<f64>| {
        for (v, l) in right.iter_mut().zip(left) {
            *v = (*v - l) / (hi - lo);
        }
        right
    };
    Ok((
        diff(c.flow(hi, &p.x)?, c.flow(lo, &p.x)?),
        diff(c.charges_at(hi, &p.x)?, c.charges_at(lo, &p.x)?),
    ))
}

fn reverse_jump(
    pre: &Segment,
    post: &Segment,
    rhs: &mut [f64],
    time_bar: &mut f64,
    event_bars: &mut [f64],
    visit: &mut Visitor<'_>,
    (pool, work): (&mut AdjointPool, &mut Vec<f64>),
) -> Result<()> {
    let left = pre.last();
    let right = &post.start;
    let n = rhs.len();
    super::check_jump(&post.circuit, right.t)?;
    let (projection, differential) = post.circuit.jump_linearization(right.t, &right.x)?;
    let lu = pool
        .factor_matrix(&projection)
        .map_err(|_| CellError::SingularProjection)?;
    lu.solve_transpose(rhs, work)?;
    // Transfer only the conserved charge rows. S^T copies each floating
    // group's summed KCL multiplier to all its constituent residual rows.
    let mut flow: Vec<_> = rhs.iter().map(|v| -v).collect();
    let mut charge = vec![0.; n];
    for i in differential {
        charge[i] = rhs[i];
        flow[i] = 0.;
    }
    for group in post.circuit.floating_charge_groups() {
        for &i in group {
            flow[i] = -rhs[group[0]];
        }
    }
    let negative_charge: Vec<_> = charge.iter().map(|v| -v).collect();
    visit(right, false, &flow, &negative_charge)?;
    visit(left, false, &vec![0.; n], &charge)?;
    let h = left.t
        - pre
            .steps
            .iter()
            .rev()
            .nth(1)
            .map_or(pre.start.t, |s| s.end.t);
    post.accumulate_ramp_times(right.t, h, &flow, event_bars);
    if pre.steps.last().is_some_and(|s| s.guard.is_some()) {
        let (ft, qt) = time_partials(&post.circuit, right, h)?;
        let (_, left_qt) = time_partials(&pre.circuit, left, h)?;
        *time_bar += dot(&flow, &ft) + dot(&negative_charge, &qt) + dot(&charge, &left_qt);
    }
    rhs.fill(0.);
    transpose_add(rhs, &pre.circuit.capacitance(left.t, &left.x)?, &charge, 1.);
    Ok(())
}

struct Stage {
    lu: Arc<AdjointLu>,
    alpha: f64,
    history: Vec<History>,
    // Left, right and optional older mesh-time columns.
    time: [Vec<f64>; 3],
}

#[derive(Default)]
struct TimeSample {
    fraction: f64,
    flow: Vec<f64>,
    charge: Vec<f64>,
    stencil: Option<(f64, f64)>,
    ft: Vec<f64>,
    qt: Vec<f64>,
}

impl TimeSample {
    fn differentiate(&mut self, c: &Circuit, p: &Point, h: f64) -> Result<()> {
        // The same mesh point can have different incoming and outgoing widths.
        let stencil = time_stencil(p.t, h);
        if self.stencil != Some(stencil) {
            (self.ft, self.qt) = time_partials(c, p, h)?;
            self.stencil = Some(stencil);
        }
        Ok(())
    }
}

// Local to one reverse segment. Retain at most the two Gear parents and
// one numeric workspace per implicit stage. No samples cross a projection.
#[derive(Default)]
struct StepCache {
    parents: Vec<Bias>,
    temporal: [TimeSample; 3],
    factors: [Option<Arc<AdjointLu>>; 2],
}

impl StepCache {
    fn factor(
        &mut self,
        pool: &mut AdjointPool,
        k: usize,
        bias: &Bias,
        alpha: f64,
    ) -> Result<Arc<AdjointLu>> {
        #[cfg(test)]
        if super::tests::BASELINE.get() {
            return Ok(Arc::new(pool.linearize(&bias.f, &bias.q, alpha, &[])?));
        }
        Ok(pool.reuse(&bias.f, &bias.q, alpha, self.factors[k].take())?)
    }
}

fn linearize_step(
    c: &Circuit,
    points: &[&Point],
    step: &Step,
    h: f64,
    map: impl Fn(Matrix) -> Matrix,
) -> Result<(Vec<Bias>, Vec<Stage>)> {
    let mut pool = AdjointPool::new(1);
    let mut cache = StepCache::default();
    linearize_step_with_pool(c, points, step, h, map, &mut pool, &mut cache)
}

fn linearize_step_with_pool(
    c: &Circuit,
    points: &[&Point],
    step: &Step,
    h: f64,
    map: impl Fn(Matrix) -> Matrix,
    pool: &mut AdjointPool,
    cache: &mut StepCache,
) -> Result<(Vec<Bias>, Vec<Stage>)> {
    if step.method == Method::Gear2 && (step.older.is_none() || points.len() != 3) {
        return Err(error("cell Gear2 linearization requires the older charge sample").into());
    }
    let n = points[0].x.len();
    let mut biases = Vec::with_capacity(points.len());
    let mut prior = std::mem::take(&mut cache.temporal);
    let moving = step.moving_start || step.moving_end;
    for (p, sample) in points.iter().zip(&mut cache.temporal) {
        if let Some(j) = cache
            .parents
            .iter()
            .position(|b| b.t.to_bits() == p.t.to_bits() && Arc::ptr_eq(&b.x, &p.x))
        {
            biases.push(cache.parents.swap_remove(j));
            *sample = std::mem::take(&mut prior[j]);
            prior.swap(j, cache.parents.len());
        } else {
            let (f, q) = c.transient_jacobians(p.t, &p.x)?;
            biases.push(Bias {
                t: p.t,
                x: p.x.clone(),
                f: map(f),
                q: map(q),
            });
        }
        if moving && step.older.is_none() {
            // Partial t at each sample is needed only in a moving column.
            let fraction = (p.t - points[0].t) / h;
            sample.fraction = fraction;
            if (fraction != 0. && step.moving_end) || (fraction != 1. && step.moving_start) {
                sample.differentiate(c, p, h)?;
            } else {
                sample.stencil = None;
                sample.ft = vec![0.; n];
                sample.qt = vec![0.; n];
            }
            if sample.flow.is_empty() {
                sample.flow = c.flow(p.t, &p.x)?;
            }
        }
    }
    if let Some(old) = &step.older {
        let hp = points[1].t - old.t;
        let (alpha, history) = stage_history(step.method, h, 2, Some(hp), false);
        let mut time = [vec![], vec![], vec![]];
        if moving || step.moving_older {
            // k=1/h+1/(h+hp), back=1/hp-1/(h+hp). Both widths move
            // independently when the guard lands. Differentiate the actual residual.
            for (p, sample) in points.iter().zip(&mut cache.temporal) {
                if sample.charge.is_empty() {
                    sample.charge = c.charges_at(p.t, &p.x)?;
                }
            }
            for (column, (j, active)) in [
                (1, step.moving_start),
                (2, step.moving_end),
                (0, step.moving_older),
            ]
            .into_iter()
            .enumerate()
            {
                if !active {
                    continue;
                }
                cache.temporal[j].differentiate(c, points[j], if j == 0 { hp } else { h })?;
                let [qo, ql, qe] = cache.temporal.each_ref().map(|s| &s.charge);
                let TimeSample { ft, qt, .. } = &cache.temporal[j];
                time[column] = (0..n)
                    .map(|i| {
                        let shared = (qe[i] - qo[i]) / (h + hp).powi(2);
                        let dh = -(qe[i] - ql[i]) / h.powi(2) - shared;
                        let dhp = (ql[i] - qo[i]) / hp.powi(2) - shared;
                        match j {
                            0 => -history[0].charge * qt[i] - dhp,
                            1 => -history[1].charge * qt[i] + dhp - dh,
                            _ => ft[i] + alpha * qt[i] + dh,
                        }
                    })
                    .collect();
            }
        }
        let lu = cache.factor(pool, 0, &biases[2], alpha)?;
        return Ok((
            biases,
            vec![Stage {
                lu,
                alpha,
                history,
                time,
            }],
        ));
    }
    let mut stages = Vec::with_capacity(biases.len() - 1);
    // A stationary orbit can have time-varying perturbations. Keep the
    // original linearized map for cell products, including Floquet modes.
    for (k, bias) in biases.iter().enumerate().skip(1) {
        let (alpha, history) = stage_history(step.method, h, k, None, false);
        let mut time = [vec![], vec![], vec![]];
        for (end, column) in time[..2].iter_mut().enumerate() {
            if ![step.moving_start, step.moving_end][end] {
                continue;
            }
            column.resize(n, 0.);
            // R = sum(a*f + b*q), b proportional to 1/h. At the accepted
            // solution -(sum b*q)/h = (sum a*f)/h.
            for (j, a, b) in std::iter::once((k, 1., alpha))
                .chain(history.iter().map(|v| (v.parent, v.flow, -v.charge)))
            {
                let sample = &cache.temporal[j];
                let frac = sample.fraction;
                let dt = if end == 1 { frac } else { 1. - frac };
                let dh = if end == 1 { 1. } else { -1. };
                for i in 0..n {
                    column[i] +=
                        dt * (a * sample.ft[i] + b * sample.qt[i]) + dh * a * sample.flow[i] / h;
                }
            }
        }
        stages.push(Stage {
            lu: cache.factor(pool, k - 1, bias, alpha)?,
            alpha,
            history,
            time,
        });
    }
    Ok((biases, stages))
}

fn add_guard_history(v: &mut [f64], hist: &History, bias: &Bias, velocity: &[f64]) {
    #[cfg(test)]
    if super::tests::BASELINE.get() {
        let q = bias.q.product(velocity);
        let f = bias.f.product(velocity);
        for i in 0..v.len() {
            v[i] += hist.charge * q[i] - hist.flow * f[i];
        }
        return;
    }
    // Stream both products in row order. product_rows uses sum::<f64>()
    // (including its -0.0 seed for empty and all-negative-zero rows).
    let q = bias.q.product_rows(velocity);
    let f = bias.f.product_rows(velocity);
    for ((value, q), f) in v.iter_mut().zip(q).zip(f) {
        *value += hist.charge * q - hist.flow * f;
    }
}

fn guard_velocity(
    g: &Guard,
    biases: &[Bias],
    stages: &[Stage],
    work: &mut Vec<f64>,
) -> Result<(Vec<f64>, f64)> {
    let v = endpoint_velocity(biases, stages, work)?;
    let rate: f64 = g
        .normal
        .iter()
        .map(|&(node, a)| a * crate::voltage(&v, node))
        .sum();
    if !rate.is_finite() || rate.abs() <= g.min_rate || !all_finite(&v) {
        return Err(CellError::Grazing(g.event));
    }
    Ok((v, rate))
}

fn endpoint_velocity(biases: &[Bias], stages: &[Stage], work: &mut Vec<f64>) -> Result<Vec<f64>> {
    // Schur complement of the bordered system [R_x R_tau; g_x 0].
    // Eliminate all implicit stages (including the intermediate TR stage)
    // to obtain v = -R_x^-1 R_tau and the discrete crossing rate g_x v.
    let initial_count = biases.len() - stages.len();
    // Initial mesh points are fixed, so only store implicit stage velocities.
    let mut velocity: Vec<Vec<f64>> = Vec::with_capacity(stages.len());
    for stage in stages {
        let mut v: Vec<_> = stage.time[1].iter().map(|r| -r).collect();
        for hist in stage.history.iter().filter(|t| t.parent >= initial_count) {
            let j = hist.parent;
            add_guard_history(&mut v, hist, &biases[j], &velocity[j - initial_count]);
        }
        stage.lu.solve(&mut v, work)?;
        velocity.push(v);
    }
    Ok(velocity.pop().unwrap())
}

fn apply_guard_border(
    g: &Guard,
    biases: &[Bias],
    stages: &[Stage],
    downstream: f64,
    rhs: &mut [f64],
    work: &mut Vec<f64>,
) -> Result<(f64, Vec<f64>)> {
    let (v, rate) = guard_velocity(g, biases, stages, work)?;
    let multiplier = (downstream + dot(rhs, &v)) / rate;
    if !multiplier.is_finite() {
        return Err(error("non-finite cell crossing sensitivity").into());
    }
    for &(node, a) in &g.normal {
        if node != GROUND {
            rhs[node.0] -= multiplier * a;
        }
    }
    Ok((multiplier, v))
}

type ReverseVisitors<'a, 'b, 'c, 'd> = (
    &'a mut Visitor<'b>,
    Option<&'a mut ledger::Accumulator<'c>>,
    Option<&'a mut Timing<'d>>,
);

struct ReverseScratch {
    cache: StepCache,
    bars: [Vec<f64>; 3],
    weights: [(Vec<f64>, Vec<f64>); 3],
    lag: Vec<f64>,
    work: Vec<f64>,
}

impl ReverseScratch {
    fn new(n: usize) -> Self {
        Self {
            cache: StepCache::default(),
            bars: std::array::from_fn(|_| vec![0.; n]),
            weights: std::array::from_fn(|_| (vec![0.; n], vec![0.; n])),
            lag: vec![0.; n],
            work: vec![0.; n],
        }
    }
}

fn reverse_step(
    segment: &Segment,
    start: &Point,
    step: &Step,
    rhs: &mut Vec<f64>,
    (time_bar, event_bars): (&mut f64, &mut [f64]),
    (visit, mut ledger, mut timing): ReverseVisitors<'_, '_, '_, '_>,
    (pool, scratch): (&mut AdjointPool, &mut ReverseScratch),
) -> Result<Option<f64>> {
    let c = &segment.circuit;
    let points: &[_] = if let Some(old) = &step.older {
        &[old, start, &step.end]
    } else if let Some(mid) = step.middle() {
        &[start, mid, &step.end]
    } else {
        &[start, &step.end]
    };
    let h = step.end.t - start.t;
    let cache = &mut scratch.cache;
    #[cfg(test)]
    if super::tests::BASELINE.get() {
        cache.parents.clear();
    }
    let (biases, stages) = linearize_step_with_pool(c, points, step, h, |m| m, pool, cache)?;
    if let Some(g) = &step.guard {
        let (multiplier, velocity) = apply_guard_border(
            g,
            &biases,
            &stages,
            *time_bar + event_bars[g.event],
            rhs,
            &mut scratch.work,
        )?;
        match &mut timing {
            Some(Timing::Phase(trace)) => {
                trace.incoming(g, &step.end, rhs, &velocity, multiplier)?
            }
            Some(Timing::Section { weights, .. }) => weights[g.event] = multiplier,
            None => {}
        }
    }
    let count = points.len();
    let bars = &mut scratch.bars[..count];
    for bar in &mut bars[..count - 1] {
        bar.fill(0.);
    }
    std::mem::swap(&mut bars[count - 1], rhs);
    let weights = &mut scratch.weights[..count];
    for (wf, wq) in &mut *weights {
        wf.fill(0.);
        wq.fill(0.);
    }
    let mut times = [0., *time_bar, 0.];
    for (j, stage) in stages.iter().enumerate().rev() {
        let k = j + count - stages.len();
        let (parents, tail) = bars.split_at_mut(k);
        let lambda = &mut tail[0];
        stage.lu.solve_transpose(lambda, &mut scratch.work)?;
        if let Some(ledger) = ledger.as_deref_mut() {
            ledger.stage(c, start, step, stage, &points[..=k], lambda)?;
        }
        for (time, col) in times.iter_mut().zip(&stage.time) {
            *time -= dot(lambda, col);
        }
        for (i, &l) in lambda.iter().enumerate() {
            weights[k].0[i] -= l;
            weights[k].1[i] -= stage.alpha * l;
        }
        for hist in &stage.history {
            let j = hist.parent;
            transpose_add(&mut parents[j], &biases[j].q, lambda, hist.charge);
            if hist.flow != 0. {
                transpose_add(&mut parents[j], &biases[j].f, lambda, -hist.flow);
            }
            for (i, &l) in lambda.iter().enumerate() {
                weights[j].0[i] -= hist.flow * l;
                weights[j].1[i] += hist.charge * l;
            }
        }
    }
    if !all_finite(&times) {
        return Err(error("non-finite cell timing sensitivity").into());
    }
    if let Some(
        Timing::Phase(trace)
        | Timing::Section {
            trace: Some(trace), ..
        },
    ) = timing
    {
        trace.interval(start, step, weights)?;
    }
    for (p, (wf, wq)) in points.iter().zip(weights) {
        if p.t < segment.start.t {
            continue; // An accepted charge supplied on tape entry is fixed.
        }
        segment.accumulate_ramp_times(p.t, h, wf, event_bars);
        visit(p, false, wf, wq)?;
    }
    if let Some(event) = step.corner_origin {
        event_bars[event] += times[1];
    }
    *time_bar = if step.moving_start {
        times[0]
            + if step.moving_end && step.guard.is_none() && step.corner_origin.is_none() {
                times[1]
            } else {
                0.
            }
    } else {
        0.
    };
    let left = usize::from(step.older.is_some());
    std::mem::swap(rhs, &mut bars[left]);
    cache.parents = biases;
    cache.parents.truncate(left + 1);
    for (slot, stage) in cache.factors.iter_mut().zip(stages) {
        *slot = Some(stage.lu);
    }
    Ok(step.older.as_ref().map(|_| times[2]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Source, Switch};

    #[test]
    fn model_partials_match_settled_dividers_and_workers() -> Result<()> {
        let c = CircuitBuilder::mock_rc_ramp(8, false)?;
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        let tape = CellTape::record(&mut sim, 50e-9, &[], |_, _| vec![])?;
        let mut objective = vec![0.; sim.x.len()];
        let mut params = vec![];
        for instance in 0..8 {
            let pad = sim.circuit.node(&format!("p{instance}")).unwrap();
            objective[pad.0] = (instance + 1) as f64;
            params.push(ScopedParam {
                instance,
                scope: super::super::ParamScope::Model,
                name: "tnom".into(),
                step: 1e-3,
            });
        }
        let run = |n| tape.param_gradient_scoped(&objective, &params, n, tape.path());
        let previous = super::super::tests::BASELINE.replace(true);
        let reference = run(1);
        super::super::tests::BASELINE.set(previous);
        let reference = reference?;
        // 10 mV into two 1 kΩ resistors, dR_load/dTnom = -4 Ω/K.
        for (i, &v) in reference.iter().enumerate() {
            assert!((v + (i + 1) as f64 * 1e-5).abs() < 1e-11, "{v:e}");
        }
        for n in [1, 4, 8] {
            for (a, b) in reference.iter().zip(run(n)?) {
                assert_eq!(a.to_bits(), b.to_bits());
            }
        }
        params[0].step = f64::NAN;
        assert!(tape
            .param_gradient_scoped(&objective, &params, 1, tape.path())
            .is_err());
        Ok(())
    }

    #[test]
    fn guard_history_signed_zero_four_way_zero_ulp() -> crate::Result<()> {
        super::super::tests::four_way(|case, _| {
            let mut f = Matrix::new(3);
            let mut q = Matrix::new(3);
            for i in 0..3 {
                f.add(i, 0, 1.);
            }
            // Empty row, single negative zero, and exact cancellation.
            q.add(1, 1, 1.);
            q.add(2, 0, 1.);
            q.add(2, 2, -1.);
            let x = (case + 1) as f64;
            let bias = Bias {
                t: 0.,
                x: Arc::from([x, -0., x]),
                f,
                q,
            };
            let hist = History {
                parent: 0,
                charge: 1.,
                flow: 0.,
            };
            let mut v = [-0.; 3];
            add_guard_history(&mut v, &hist, &bias, &bias.x);
            assert_eq!(v.map(f64::to_bits), [-0.0_f64, -0., 0.].map(f64::to_bits));
            Ok(v.map(f64::to_bits).to_vec())
        })
    }

    #[test]
    fn moving_guard_and_projection_four_way_zero_ulp() -> crate::Result<()> {
        super::super::tests::four_way(|case, osdi_workers| {
            let mut b = CircuitBuilder::new();
            let gate = b.node("gate");
            let out = b.node("out");
            b.ic(gate, 0.021);
            for node in [gate, out] {
                b.capacitor(node, GROUND, 1e-12);
                b.current(GROUND, node, Source::Dc(1e-4));
            }
            b.switch(Switch {
                p: out,
                n: GROUND,
                control: Some((gate, GROUND)),
                threshold: 0.153 + case as f64 * 1e-4,
                hysteresis: 0.,
                ron: 500.,
                roff: 2e4,
                on: false,
            });
            let config = Config {
                method: [Method::BackwardEuler, Method::Gear2, Method::TrBdf2][case % 3],
                adaptive: false,
                initial_step: 1e-10,
                max_step: 1e-10,
                atol: 1e-9,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
            let tape = CellTape::record(&mut sim, 2.487e-9, &[], |_, _| vec![]).unwrap();
            assert_eq!(tape.segments.len(), 2);
            let mut objective = vec![-0.; sim.x.len()];
            objective[out.0] = 1.;
            let mut bits = vec![];
            let initial = tape
                .reverse(
                    &objective,
                    tape.path(),
                    &mut |p, _, wf, wq| {
                        bits.push(p.t.to_bits());
                        bits.extend(wf.iter().chain(wq).map(|v| v.to_bits()));
                        Ok(())
                    },
                    None,
                )
                .unwrap();
            assert!(initial[gate.0].abs() > 0.01);
            bits.extend(initial.into_iter().map(f64::to_bits));
            Ok(bits)
        })
    }
}
