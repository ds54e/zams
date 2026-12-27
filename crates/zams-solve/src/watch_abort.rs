//! Prefix certificates for transient specifications.
//!
//! The signal model is the accepted waveform, piecewise linear between
//! successive endpoints. A solver jump contributes both limits at one time.
//! No assertion is made about unobserved excursions of the physical circuit
//! between solves. The observer never introduces a breakpoint or observes a
//! rejected trial. All times are in seconds, starting at the initial bias.

use crate::{error, voltage, Circuit, Config, Node, Result, Simulator, GROUND};
use std::sync::Arc;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum WatchVerdict {
    Pending,
    Satisfied,
    IrreversiblyFailed,
}

use WatchVerdict::{IrreversiblyFailed, Pending, Satisfied};

impl WatchVerdict {
    pub fn and(self, other: Self) -> Self {
        match (self, other) {
            (IrreversiblyFailed, _) | (_, IrreversiblyFailed) => IrreversiblyFailed,
            (Satisfied, Satisfied) => Satisfied,
            _ => Pending,
        }
    }

    pub fn or(self, other: Self) -> Self {
        match (self, other) {
            (Satisfied, _) | (_, Satisfied) => Satisfied,
            (IrreversiblyFailed, IrreversiblyFailed) => IrreversiblyFailed,
            _ => Pending,
        }
    }
}

/// Resolve probes on the circuit being simulated, e.g. with [Circuit::node].
/// Windows, voltage bounds and deadlines are inclusive.
#[derive(Clone, Debug)]
pub enum WatchSpec {
    MustStayWithin {
        probe: Node,
        lo: f64,
        hi: f64,
        window: [f64; 2],
    },
    /// A directional arrival from strictly below (rising) or above (falling).
    /// The initial level alone is never a crossing.
    MustCrossBy {
        probe: Node,
        threshold: f64,
        rising: bool,
        deadline: f64,
    },
    NoRailCollapse {
        probe: Node,
        min_voltage: f64,
        after_t: f64,
    },
    /// Any uninterrupted hold in [target - band, target + band] qualifies.
    SettleWithinBy {
        probe: Node,
        target: f64,
        band: f64,
        hold_duration: f64,
        deadline: f64,
    },
    And(Box<Self>, Box<Self>),
    Or(Box<Self>, Box<Self>),
}

impl WatchSpec {
    pub fn and(self, other: Self) -> Self {
        Self::And(Box::new(self), Box::new(other))
    }

    pub fn or(self, other: Self) -> Self {
        Self::Or(Box::new(self), Box::new(other))
    }

    /// Compile once and clone the unstarted watch for independent corners
    /// with the same node layout. Every clause must fit within the horizon.
    pub fn compile(&self, t_stop: f64) -> Result<CompiledWatch> {
        if !t_stop.is_finite() || t_stop <= 0. {
            return Err(error("invalid watch horizon"));
        }
        let mut watch = CompiledWatch {
            t_stop,
            time: None,
            sequence: 0,
            program: Vec::new(),
            probes: Vec::new(),
        };
        watch.emit(self)?;
        Ok(watch)
    }
}

#[derive(Clone, Debug)]
enum Predicate {
    Within {
        lo: f64,
        hi: f64,
        start: f64,
        end: f64,
    },
    Cross {
        threshold: f64,
        rising: bool,
        deadline: f64,
    },
    Settle {
        target: f64,
        band: f64,
        hold: f64,
        deadline: f64,
        since: Option<Point>,
    },
}

#[derive(Clone, Debug)]
enum Op {
    Test { clause: usize, predicate: Predicate },
    And(usize, usize),
    Or(usize, usize),
}

#[derive(Clone, Debug)]
struct Gate {
    op: Op,
    verdict: WatchVerdict,
    latched_at: u64,
}

/// A postorder program. Children always precede their parent. Storage is
/// proportional to the specification and evaluation allocates nothing.
#[derive(Clone, Debug)]
pub struct CompiledWatch {
    t_stop: f64,
    time: Option<f64>,
    sequence: u64,
    program: Vec<Gate>,
    // One entry per leaf in declaration order, with the last observed value.
    probes: Vec<(Node, f64)>,
}

impl CompiledWatch {
    fn emit(&mut self, spec: &WatchSpec) -> Result<usize> {
        let in_horizon = |t: f64| (0. ..=self.t_stop).contains(&t);
        let mut test = |probe, predicate| {
            let clause = self.probes.len();
            self.probes.push((probe, 0.));
            Op::Test { clause, predicate }
        };
        let op = match *spec {
            WatchSpec::MustStayWithin {
                probe,
                lo,
                hi,
                window: [start, end],
            } if lo.is_finite()
                && hi.is_finite()
                && lo <= hi
                && in_horizon(start)
                && in_horizon(end)
                && start <= end =>
            {
                test(probe, Predicate::Within { lo, hi, start, end })
            }
            WatchSpec::NoRailCollapse {
                probe,
                min_voltage,
                after_t,
            } if min_voltage.is_finite() && in_horizon(after_t) => test(
                probe,
                Predicate::Within {
                    lo: min_voltage,
                    hi: f64::MAX,
                    start: after_t,
                    end: self.t_stop,
                },
            ),
            WatchSpec::MustCrossBy {
                probe,
                threshold,
                rising,
                deadline,
            } if threshold.is_finite() && in_horizon(deadline) => test(
                probe,
                Predicate::Cross {
                    threshold,
                    rising,
                    deadline,
                },
            ),
            WatchSpec::SettleWithinBy {
                probe,
                target,
                band,
                hold_duration,
                deadline,
            } if target.is_finite()
                && band.is_finite()
                && band >= 0.
                && crate::linear::two_sum(target.abs(), band) <= (f64::MAX, 0.)
                && hold_duration.is_finite()
                && hold_duration > 0.
                && in_horizon(deadline) =>
            {
                test(
                    probe,
                    Predicate::Settle {
                        target,
                        band,
                        hold: hold_duration,
                        deadline,
                        since: None,
                    },
                )
            }
            WatchSpec::And(ref a, ref b) => Op::And(self.emit(a)?, self.emit(b)?),
            WatchSpec::Or(ref a, ref b) => Op::Or(self.emit(a)?, self.emit(b)?),
            _ => return Err(error("invalid watch bounds, duration or time window")),
        };
        let index = self.program.len();
        self.program.push(Gate {
            op,
            verdict: Pending,
            latched_at: 0,
        });
        Ok(index)
    }

    pub fn verdict(&self) -> WatchVerdict {
        self.program.last().unwrap().verdict
    }

    /// Zero-based leaf in left-to-right declaration order. For a failed
    /// disjunction, follow the last alternative to fail. Ties go left.
    /// Only failures in the same record tie, even at a jump.
    pub fn violated_clause(&self) -> Option<usize> {
        if self.verdict() != IrreversiblyFailed {
            return None;
        }
        let mut gate = self.program.last()?;
        loop {
            let index = match gate.op {
                Op::Test { clause, .. } => return Some(clause),
                Op::And(a, b) | Op::Or(a, b) => {
                    let left = &self.program[a];
                    if left.verdict == IrreversiblyFailed && left.latched_at == gate.latched_at {
                        a
                    } else {
                        b
                    }
                }
            };
            gate = &self.program[index];
        }
    }

    /// Feed the bias at zero, then strictly increasing accepted times and
    /// solver state vectors. The last sample at the horizon closes the watch.
    /// Invalid input leaves every latch and the previous sample unchanged.
    pub fn observe(&mut self, time: f64, state: &[f64]) -> Result<WatchVerdict> {
        if self.time.is_some_and(|last| time <= last) {
            return Err(error("watch timestamps must strictly increase"));
        }
        self.record(time, state, time == self.t_stop)
    }

    // Only the solver adapter may present both limits of a discontinuity.
    // Seal the horizon after all its instantaneous transitions.
    pub(crate) fn record(&mut self, time: f64, state: &[f64], close: bool) -> Result<WatchVerdict> {
        let start = self.time.unwrap_or(0.);
        if !(start..=self.t_stop).contains(&time) || (self.time.is_none() && time != 0.) {
            return Err(error("invalid watch timestamp or missing initial bias"));
        }
        for &(probe, _) in &self.probes {
            if probe != GROUND && !state.get(probe.0).is_some_and(|x| x.is_finite()) {
                return Err(error("missing or non-finite watch probe"));
            }
        }
        self.sequence = self
            .sequence
            .checked_add(1)
            .ok_or_else(|| error("watch record limit exceeded"))?;
        for i in 0..self.program.len() {
            let (inputs, rest) = self.program.split_at_mut(i);
            let gate = &mut rest[0];
            if gate.verdict != Pending {
                continue;
            }
            gate.verdict = match &mut gate.op {
                Op::And(a, b) => inputs[*a].verdict.and(inputs[*b].verdict),
                Op::Or(a, b) => inputs[*a].verdict.or(inputs[*b].verdict),
                Op::Test { clause, predicate } => {
                    let (probe, previous) = &mut self.probes[*clause];
                    let y = voltage(state, *probe);
                    let x = if self.time.is_some() { *previous } else { y };
                    *previous = y;
                    predicate.check(Segment { start, time, x, y }, close)
                }
            };
            if gate.verdict != Pending {
                gate.latched_at = self.sequence;
            }
        }
        self.time = Some(time);
        Ok(self.verdict())
    }
}

#[derive(Clone, Copy)]
struct Segment {
    start: f64,
    time: f64,
    x: f64,
    y: f64,
}

impl Segment {
    fn at(self, t: f64) -> Point {
        Point::interpolate(self.start, self.time, [t, 0.], self.x, self.y)
    }

    fn arrival(self, level: [f64; 2]) -> Point {
        Point::interpolate(self.x, self.y, level, self.start, self.time)
    }
}

// Never round a clipped voltage or a band entry/exit time before testing
// an inclusive limit. For example, interpolating -1 to 2 at 1/3 using
// rounded weights can give a negative voltage and a false deadline miss.
#[derive(Clone, Copy, Debug)]
enum Point {
    Sample(f64),
    Between {
        a: f64,
        b: f64,
        at: [f64; 2], // Exact sum, e.g. [target, -band].
        x: f64,
        y: f64,
    },
}

use Point::Sample;

impl Point {
    // The coordinate is bracketed. Prefer the outgoing limit for a jump.
    fn interpolate(a: f64, b: f64, at: [f64; 2], x: f64, y: f64) -> Self {
        if at == [b, 0.] {
            Sample(y)
        } else if at == [a, 0.] || x == y {
            Sample(x)
        } else if a < b {
            Self::Between { a, b, at, x, y }
        } else {
            Self::Between {
                a: b,
                b: a,
                at,
                x: y,
                y: x,
            }
        }
    }

    // (x*(b-at) + y*(at-a)) / (b-a), with a positive denominator.
    fn terms(self) -> ([(f64, f64); 6], [f64; 2]) {
        const ZERO: (f64, f64) = (0., 0.);
        match self {
            Sample(x) => ([(x, 1.), ZERO, ZERO, ZERO, ZERO, ZERO], [1., 0.]),
            Self::Between { a, b, at, x, y } => {
                let [t, u] = at;
                ([(x, b), (-x, t), (-x, u), (y, t), (y, u), (-y, a)], [b, -a])
            }
        }
    }

    // self >= other + offset. With a nonzero offset both samples are
    // nonnegative times, so their difference cannot overflow.
    fn reaches(self, other: Self, offset: f64) -> bool {
        if let (Sample(x), Sample(y)) = (self, other) {
            if offset == 0. {
                return x >= y;
            }
            let (hi, lo) = crate::linear::two_sum(x, -y);
            return hi > offset || (hi == offset && lo >= 0.);
        }
        // Cross-multiply only for interpolated boundaries. Keep products
        // exact even when the two times are on different chords.
        let (lhs, ld) = self.terms();
        let (rhs, rd) = other.terms();
        let mut sum = ProductSum([0; 99]);
        for d in rd {
            for (x, y) in lhs {
                sum.add(x, y, d);
            }
            for e in ld {
                sum.add(-offset, d, e);
            }
        }
        for d in ld {
            for (x, y) in rhs {
                sum.add(-x, y, d);
            }
        }
        sum.nonnegative()
    }
}

// A finite binary64 is an integer of at most 2098 bits in units of 2^-1074.
// The sign of at most 28 triple products needs 3*2098+5 bits, or 99 base-2^64
// digits. Signed i128 bins leave room to defer carries until the final sum.
struct ProductSum([i128; 99]);

impl ProductSum {
    fn add(&mut self, a: f64, b: f64, c: f64) {
        if a == 0. || b == 0. || c == 0. {
            return;
        }
        let parts = |v: f64| {
            let bits = v.abs().to_bits();
            let e = (bits >> 52) as usize;
            let significand = bits & ((1 << 52) - 1) | (u64::from(e != 0) << 52);
            (u128::from(significand), e.saturating_sub(1))
        };
        let sign = if a.is_sign_negative() ^ b.is_sign_negative() ^ c.is_sign_negative() {
            -1
        } else {
            1
        };
        let (x, ex) = parts(a);
        let (y, ey) = parts(b);
        let (z, ez) = parts(c);
        let shift = ex + ey + ez;
        // The first product fits in 106 bits. Split it once for the third factor.
        let xy = x * y;
        let low = u128::from(xy as u64) * z;
        let high = (xy >> 64) * z + (low >> 64);
        for (i, limb) in [low as u64, high as u64, (high >> 64) as u64]
            .into_iter()
            .enumerate()
        {
            let word = shift / 64 + i;
            let bits = u128::from(limb) << (shift % 64);
            self.0[word] += sign * i128::from(bits as u64);
            self.0[word + 1] += sign * (bits >> 64) as i128;
        }
    }

    fn nonnegative(&self) -> bool {
        self.0.iter().fold(0_i128, |carry, x| (carry + x) >> 64) >= 0
    }
}

impl Predicate {
    fn check(&mut self, s: Segment, close: bool) -> WatchVerdict {
        let Segment {
            start: a,
            time: b,
            x,
            y,
        } = s;
        match *self {
            Self::Within { lo, hi, start, end } => {
                // Both extrema of the clipped chord are at its endpoints.
                let outside = |v: Point| !v.reaches(Sample(lo), 0.) || !Sample(hi).reaches(v, 0.);
                if b >= start
                    && a <= end
                    && (outside(s.at(a.max(start))) || outside(s.at(b.min(end))))
                {
                    IrreversiblyFailed
                } else if b > end || close {
                    Satisfied
                } else {
                    Pending
                }
            }
            Self::Cross {
                threshold,
                rising,
                deadline,
            } => {
                let v = s.at(b.min(deadline));
                if (rising && x < threshold && v.reaches(Sample(threshold), 0.))
                    || (!rising && x > threshold && Sample(threshold).reaches(v, 0.))
                {
                    Satisfied
                } else if b > deadline || close {
                    IrreversiblyFailed
                } else {
                    Pending
                }
            }
            Self::Settle {
                target,
                band,
                hold,
                deadline,
                ref mut since,
            } => {
                // The intersection of a chord and the closed band is one
                // interval, possibly empty. Check it *before* resetting the
                // clock, even when both samples are outside on opposite sides.
                // Compare the residual only on a tie with the rounded difference.
                let [x, y] = [x, y].map(|v| crate::linear::two_sum(v, -target));
                let (lo, hi) = ((-band, 0.), (band, 0.));
                let inside = |v| (lo..=hi).contains(&v);
                let from = if inside(x) {
                    since.unwrap_or(Sample(a))
                } else if x < lo && y >= lo {
                    s.arrival([target, -band])
                } else if x > hi && y <= hi {
                    s.arrival([target, band])
                } else {
                    Sample(b)
                };
                let until = if y > hi && x <= hi {
                    s.arrival([target, band])
                } else if y < lo && x >= lo {
                    s.arrival([target, -band])
                } else {
                    Sample(b)
                };
                let fits = Sample(deadline).reaches(from, hold);
                if fits && until.reaches(from, hold) {
                    return Satisfied;
                }
                *since = inside(y).then_some(from);
                // Even an immediate recovery cannot start earlier than b
                // when outside, or earlier than the current entry when inside.
                if !fits || (since.is_none() && !Sample(deadline).reaches(Sample(b), hold)) || close
                {
                    IrreversiblyFailed
                } else {
                    Pending
                }
            }
        }
    }
}

/// Only complete trajectories can be used to extract continuous quantities.
///
/// ```
/// use zams_solve::watch_abort::{CompleteRun, ContinuousQoi, FullWaveform, IndicatorOutcome};
/// fn extract(run: &CompleteRun, _: IndicatorOutcome) -> (&FullWaveform, ContinuousQoi) {
///     (run.waveform(), run.continuous_qoi(|w| w.samples().len() as f64).unwrap())
/// }
/// ```
///
/// ```compile_fail,E0599
/// use zams_solve::watch_abort::{FullWaveform, IndicatorOutcome};
/// fn waveform(aborted: &IndicatorOutcome) -> &FullWaveform {
///     aborted.waveform()
/// }
/// ```
///
/// ```compile_fail,E0277
/// use zams_solve::watch_abort::{ContinuousQoi, IndicatorOutcome};
/// fn estimate(_: ContinuousQoi) {}
/// fn misuse(aborted: IndicatorOutcome) {
///     estimate(aborted.into());
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IndicatorOutcome {
    pub passed: bool,
    pub abort_time: f64,
    pub accepted_steps: u64,
    /// As in [CompiledWatch::violated_clause]. Absent on early success.
    pub violated_clause: Option<usize>,
}

impl IndicatorOutcome {
    /// Exact savings against the same corner without early exit. The future
    /// adaptive mesh cannot be inferred from the abort time or max step.
    pub fn steps_saved(&self, full_accepted_steps: u64) -> Result<u64> {
        full_accepted_steps
            .checked_sub(self.accepted_steps)
            .ok_or_else(|| error("reference shorter than watched prefix"))
    }
}

/// Initial bias and accepted states through the requested horizon. At a
/// discontinuity the incoming and outgoing limits share a timestamp.
#[derive(Debug)]
pub struct FullWaveform {
    samples: Vec<(f64, Arc<[f64]>)>,
}

impl FullWaveform {
    pub fn samples(&self) -> impl ExactSizeIterator<Item = (f64, &[f64])> {
        self.samples.iter().map(|(t, x)| (*t, x.as_ref()))
    }
}

/// Finite scalar extracted from a [CompleteRun]. The constructor is private.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ContinuousQoi(f64);

impl ContinuousQoi {
    pub fn value(self) -> f64 {
        self.0
    }
}

#[derive(Debug)]
pub struct CompleteRun {
    pub verdict: WatchVerdict,
    pub violated_clause: Option<usize>,
    pub accepted_steps: u64,
    waveform: FullWaveform,
}

impl CompleteRun {
    pub fn waveform(&self) -> &FullWaveform {
        &self.waveform
    }

    pub fn continuous_qoi(
        &self,
        extract: impl FnOnce(&FullWaveform) -> f64,
    ) -> Result<ContinuousQoi> {
        let value = extract(&self.waveform);
        if !value.is_finite() {
            return Err(error("non-finite continuous quantity"));
        }
        Ok(ContinuousQoi(value))
    }
}

#[derive(Debug)]
pub enum WatchRunOutcome {
    AbortedIndicator(IndicatorOutcome),
    Complete(CompleteRun),
}

struct RecordedRun(Simulator);

impl Drop for RecordedRun {
    fn drop(&mut self) {
        self.0.finish_flight_record();
    }
}

/// Consume a fresh watch and a circuit so no partially advanced simulator
/// escapes on abort. Steps are limited only by the original horizon.
/// A terminal verdict *at* the horizon still produces a complete run.
pub fn run_transient_with_watch(
    circuit: Circuit,
    config: Config,
    mut watch: CompiledWatch,
    stop_on_satisfied: bool,
) -> Result<WatchRunOutcome> {
    if watch.time.is_some() {
        return Err(error("transient requires an unstarted watch"));
    }
    let stop = watch.t_stop;
    let mut run = RecordedRun(Simulator::new(circuit, config, vec![], true)?);
    let sim = &mut run.0;
    // Bind full-state output before the first step can replace interior
    // voltage rows with modal coordinates.
    if sim.circuit.reduced_preset.is_some() {
        // initial() registers all rows as observed. The bias is already in sim.x.
        drop(sim.circuit.initial());
    }
    watch.observe(sim.time, &sim.x)?;
    let mut samples = vec![(sim.time, sim.x.clone())];
    while sim.time < stop {
        let verdict = watch.verdict();
        if verdict == IrreversiblyFailed || (stop_on_satisfied && verdict == Satisfied) {
            return Ok(WatchRunOutcome::AbortedIndicator(IndicatorOutcome {
                passed: verdict == Satisfied,
                abort_time: sim.time,
                accepted_steps: sim.stats.accepted,
                violated_clause: watch.violated_clause(),
            }));
        }
        let (step, _) = sim.step(stop)?;
        if step.start != watch.time.unwrap() || step.end <= step.start || step.end != sim.time {
            return Err(error("invalid accepted watch interval"));
        }
        // Releasing initial conditions may change the outgoing start. A
        // switch can similarly change the incoming end before sim.x settles.
        if !Arc::ptr_eq(&samples.last().unwrap().1, &step.first) {
            watch.record(step.start, &step.first, false)?;
            samples.push((step.start, step.first.clone()));
        }
        if !Arc::ptr_eq(&step.last, &sim.x) {
            watch.record(step.end, &step.last, false)?;
            samples.push((step.end, step.last.clone()));
        }
        sim.recycle_step(step);
        if sim.time == stop {
            let settled = sim.x.clone();
            sim.finish_transient()?;
            if !Arc::ptr_eq(&settled, &sim.x) {
                watch.record(stop, &settled, false)?;
                samples.push((stop, settled));
            }
        }
        watch.record(sim.time, &sim.x, sim.time == stop)?;
        samples.push((sim.time, sim.x.clone()));
    }
    Ok(WatchRunOutcome::Complete(CompleteRun {
        verdict: watch.verdict(),
        violated_clause: watch.violated_clause(),
        accepted_steps: sim.stats.accepted,
        waveform: FullWaveform { samples },
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Mos1, MosType, Source};
    use std::{thread, time::Instant};

    const OUT: Node = Node(0);
    const RAIL: Node = Node(1);

    fn crossing(probe: Node, threshold: f64, rising: bool, deadline: f64) -> WatchSpec {
        WatchSpec::MustCrossBy {
            probe,
            threshold,
            rising,
            deadline,
        }
    }

    fn bounds(lo: f64, hi: f64, window: [f64; 2]) -> WatchSpec {
        WatchSpec::MustStayWithin {
            probe: OUT,
            lo,
            hi,
            window,
        }
    }

    fn rail(min_voltage: f64, after_t: f64) -> WatchSpec {
        WatchSpec::NoRailCollapse {
            probe: RAIL,
            min_voltage,
            after_t,
        }
    }

    fn settle(target: f64, band: f64, hold_duration: f64, deadline: f64) -> WatchSpec {
        WatchSpec::SettleWithinBy {
            probe: OUT,
            target,
            band,
            hold_duration,
            deadline,
        }
    }

    #[test]
    fn three_valued_truth_tables_and_terminal_latches() -> Result<()> {
        let states = [Pending, Satisfied, IrreversiblyFailed];
        let and = [
            [Pending, Pending, IrreversiblyFailed],
            [Pending, Satisfied, IrreversiblyFailed],
            [IrreversiblyFailed; 3],
        ];
        let or = [
            [Pending, Satisfied, Pending],
            [Satisfied; 3],
            [Pending, Satisfied, IrreversiblyFailed],
        ];
        for (i, a) in states.into_iter().enumerate() {
            for (j, b) in states.into_iter().enumerate() {
                assert_eq!(a.and(b), and[i][j]);
                assert_eq!(a.or(b), or[i][j]);
            }
        }

        let edge = crossing(OUT, 1., true, 2.);
        let stay = bounds(0., 1., [0., 3.]);
        let mut both = edge.clone().and(stay.clone()).compile(5.)?;
        let mut either = edge.clone().or(stay.clone()).compile(5.)?;
        for (t, v, all, any) in [
            (0., 0., Pending, Pending),
            (1., 1., Pending, Satisfied),
            (2., 2., IrreversiblyFailed, Satisfied),
            (5., 0., IrreversiblyFailed, Satisfied),
        ] {
            assert_eq!(both.observe(t, &[v])?, all);
            assert_eq!(either.observe(t, &[v])?, any);
        }
        assert_eq!(both.violated_clause(), Some(1));
        assert_eq!(either.violated_clause(), None);

        let mut both = edge.clone().and(stay.clone()).compile(5.)?;
        let mut either = stay.or(edge.and(rail(0.9, 0.))).compile(5.)?;
        for (t, v, all, any) in [
            (0., 0., Pending, Pending),
            (1., 1., Pending, Pending),
            (3., 1., Pending, IrreversiblyFailed),
            (4., 1., Satisfied, IrreversiblyFailed),
            (5., 2., Satisfied, IrreversiblyFailed),
        ] {
            assert_eq!(both.observe(t, &[v])?, all);
            assert_eq!(either.observe(t, &[-v, 1.])?, any);
        }
        assert_eq!(either.violated_clause(), Some(1));
        Ok(())
    }

    #[test]
    fn incoming_failure_owns_the_jump() -> Result<()> {
        let a = bounds(0., 1., [0., 1.]);
        let b = bounds(-1., 0., [0., 1.]);
        let mut watch = a.and(b).compile(1.)?;
        watch.observe(0., &[0.])?;
        assert_eq!(watch.record(1., &[1.], false)?, IrreversiblyFailed);
        assert_eq!(watch.record(1., &[-1.], true)?, IrreversiblyFailed);
        assert_eq!(watch.violated_clause(), Some(1));
        Ok(())
    }

    fn check(spec: WatchSpec, samples: &[(f64, f64, WatchVerdict)]) -> Result<()> {
        let mut watch = spec.compile(10.)?;
        for &(t, value, expected) in samples {
            assert_eq!(
                watch.observe(t, &[value, value])?,
                expected,
                "{spec:?} at {t}"
            );
        }
        Ok(())
    }

    #[test]
    fn inclusive_windows_and_rail_check_even_between_samples() -> Result<()> {
        check(
            bounds(1., 3., [1., 3.]),
            &[
                (0., 0., Pending),
                (1., 1., Pending),
                (3., 3., Pending),
                (4., 4., Satisfied),
                (10., -4., Satisfied),
            ],
        )?;
        check(
            bounds(1., 3., [1., 3.]),
            &[(0., 0., Pending), (4., 4., Satisfied)],
        )?;
        check(
            bounds(1., 3., [1., 1.]),
            &[(0., 0., Pending), (4., 2., IrreversiblyFailed)],
        )?;
        check(
            bounds(0., 1., [0., 2.]),
            &[
                (0., 0., Pending),
                (2., 1.01, IrreversiblyFailed),
                (10., 0., IrreversiblyFailed),
            ],
        )?;
        check(
            rail(1., 2.),
            &[
                (0., 0., Pending),
                (2., 1., Pending),
                (3., 0.9, IrreversiblyFailed),
                (10., 2., IrreversiblyFailed),
            ],
        )?;
        check(
            rail(1., 2.),
            &[(0., 0., Pending), (2., 0.99, IrreversiblyFailed)],
        )?;
        check(
            rail(1., 2.),
            &[(0., 0., Pending), (2., 1., Pending), (10., 1., Satisfied)],
        )
    }

    #[test]
    fn directional_arrivals_are_clipped_before_declaring_a_miss() -> Result<()> {
        let rise = crossing(OUT, 1., true, 2.);
        check(
            rise.clone(),
            &[
                (0., 0., Pending),
                (2., 1., Satisfied),
                (10., -1., Satisfied),
            ],
        )?;
        check(rise.clone(), &[(0., 0., Pending), (4., 3., Satisfied)])?;
        check(rise.clone(), &[(0., 0., Pending), (4., 2., Satisfied)])?;
        check(
            rise.clone(),
            &[(0., 0., Pending), (4., 1.5, IrreversiblyFailed)],
        )?;
        check(
            rise,
            &[
                (0., 1., Pending),
                (1., 2., Pending),
                (2., 0., Pending),
                (3., 2., IrreversiblyFailed),
                (10., 3., IrreversiblyFailed),
            ],
        )?;
        check(
            crossing(OUT, 1., false, 2.),
            &[(0., 0., Pending), (1., 2., Pending), (3., 0., Satisfied)],
        )?;
        check(
            crossing(OUT, 1., false, 10.),
            &[(0., 0., Pending), (10., 2., IrreversiblyFailed)],
        )
    }

    #[test]
    fn exact_boundary_comparisons_survive_cancellation_and_extreme_scales() -> Result<()> {
        let tiny = f64::from_bits(1);
        for scale in [tiny, 1., f64::MAX / 4.] {
            // The exact zero crossing is at t=1. Ordinary rounded linear
            // weights can put it a little after the inclusive deadline.
            for (deadline, expected) in [(1_f64.next_down(), IrreversiblyFailed), (1., Satisfied)] {
                check(
                    crossing(OUT, 0., true, deadline),
                    &[(0., -scale, Pending), (3., 2. * scale, expected)],
                )?;
            }
            check(
                bounds(0., 0., [1., 1.]),
                &[(0., -scale, Pending), (3., 2. * scale, Satisfied)],
            )?;
            // Two different chords. The hold runs from scale/3 to
            // 4*scale/3, even if neither time is representable.
            for (hold, expected) in [(scale, Satisfied), (scale.next_up(), IrreversiblyFailed)] {
                let mut watch = settle(scale, scale, hold, 2. * scale).compile(2. * scale)?;
                assert_eq!(watch.observe(0., &[-scale])?, Pending);
                let _ = watch.observe(scale, &[2. * scale])?;
                assert_eq!(watch.observe(2. * scale, &[-4. * scale])?, expected);
            }
        }
        // A rounded subtraction would leave an entire second.
        check(
            settle(0., 0., 1., 1.),
            &[(0., -1., Pending), (tiny, 0., IrreversiblyFailed)],
        )
    }

    #[test]
    fn half_ulp_band_edges_are_exact_on_samples_and_chords() -> Result<()> {
        let target = 1.5_f64.next_up();
        let band = f64::EPSILON / 2.;
        // The lower tie rounds outwards. The ramp is in band only on [0.5, 1.5].
        assert_eq!(target - band, 1.5);
        for (end, hold, verdict) in [
            (1.5, 1., IrreversiblyFailed),
            (target.next_up(), 1., Satisfied),
            (target.next_up(), 1_f64.next_up(), IrreversiblyFailed),
        ] {
            let spec = settle(target, band, hold, 2.);
            check(spec, &[(0., 1.5, Pending), (2., end, verdict)])?;
        }
        Ok(())
    }

    #[test]
    fn holds_include_entry_exit_and_reset_only_on_real_violations() -> Result<()> {
        let spec = settle(2., 1., 2., 5.);
        // The entire hold can precede the next sample, even with no
        // accepted endpoint in the band.
        check(spec.clone(), &[(0., 0., Pending), (6., 6., Satisfied)])?;
        check(spec.clone(), &[(0., 4., Pending), (4., 0., Satisfied)])?;
        check(
            spec.clone(),
            &[
                (0., 2., Pending),
                (1., 0., Pending),
                (2., 2., Pending),
                (3., 2., Pending),
                (3.5, 2., Satisfied),
                (9., 0., Satisfied),
            ],
        )?;
        check(
            spec.clone(),
            &[
                (0., 0., Pending),
                (3., 0., Pending),
                (3.01, 0., IrreversiblyFailed),
                (10., 2., IrreversiblyFailed),
            ],
        )?;
        // One second remains but the hold began a second earlier.
        check(
            spec.clone(),
            &[
                (0., 0., Pending),
                (3., 1., Pending),
                (4., 2., Pending),
                (5., 3., Satisfied),
            ],
        )?;
        check(
            spec,
            &[
                (0., 0., Pending),
                (2., 0., Pending),
                (7., 2., IrreversiblyFailed),
            ],
        )?;
        check(settle(1., 0., 2., 1.), &[(0., 1., IrreversiblyFailed)])
    }

    #[test]
    fn every_terminal_prefix_agrees_with_an_independent_integer_grid() -> Result<()> {
        let window = bounds(-1., 1., [0.5, 3.25]);
        let edge = crossing(OUT, 0., true, 2.5);
        let supply = rail(-1., 0.75);
        let hold = settle(0., 1., 1.25, 3.5);
        let composite = window
            .clone()
            .and(edge.clone())
            .or(supply.clone().and(hold.clone()));
        let programs = [window, edge, supply, hold, composite].map(|s| s.compile(4.).unwrap());
        // All 5^5 paths through {-2,-1,0,1,2}. Slopes have magnitude at
        // most four, so all integer-level contacts occur on twelfths.
        // Work in twelfths of a second and twelfths of a volt throughout
        // the oracle, with both endpoints of each interval included.
        for mut code in 0..5_i32.pow(5) {
            let levels: [i32; 5] = std::array::from_fn(|_| {
                let v = code % 5 - 2;
                code /= 5;
                v
            });
            let ticks: [i32; 49] = std::array::from_fn(|i| {
                let j = (i / 12).min(3);
                let k = (i - 12 * j) as i32;
                (12 - k) * levels[j] + k * levels[j + 1]
            });
            let within = ticks[6..=39].iter().all(|v| v.abs() <= 12);
            let crossed = ticks[..=30].windows(2).any(|w| w[0] < 0 && w[1] >= 0);
            let healthy = ticks[9..].iter().all(|v| *v >= -12);
            let held = ticks[..=42].split(|v| v.abs() > 12).any(|w| w.len() > 15);
            let passes = [
                within,
                crossed,
                healthy,
                held,
                (within && crossed) || (healthy && held),
            ];
            for (mut watch, pass) in programs.clone().into_iter().zip(passes) {
                let expected = if pass { Satisfied } else { IrreversiblyFailed };
                let mut last = Pending;
                for (i, v) in levels.into_iter().enumerate() {
                    let now = watch.observe(i as f64, &[f64::from(v); 2])?;
                    if last != Pending || now != Pending || i == 4 {
                        assert_eq!(now, expected, "{levels:?} at {i} with {watch:?}");
                    }
                    last = now;
                }
            }
        }
        Ok(())
    }

    #[test]
    fn reject_invalid_specs_and_samples_atomically() -> Result<()> {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(rail(1., 0.).compile(bad).is_err());
            for invalid in [
                bounds(bad, 2., [0., 1.]),
                bounds(0., bad, [0., 1.]),
                bounds(0., 1., [bad, 1.]),
                bounds(0., 1., [0., bad]),
                crossing(OUT, bad, true, 1.),
                crossing(OUT, 1., true, bad),
                rail(bad, 1.),
                rail(1., bad),
                settle(bad, 0., 1., 1.),
                settle(1., bad, 1., 1.),
                settle(1., 0., bad, 1.),
                settle(1., 0., 1., bad),
            ] {
                assert!(rail(1., 0.).or(invalid).compile(2.).is_err());
            }
        }
        for invalid in [
            bounds(2., 1., [0., 1.]),
            bounds(0., 1., [2., 1.]),
            bounds(0., 1., [-1., 1.]),
            rail(1., -1.),
            crossing(OUT, 1., false, 3.),
            settle(1., -1., 1., 1.),
            settle(1., 1., 0., 1.),
            settle(1., 1., -1., 1.),
            settle(f64::MAX, f64::MAX, 1., 1.),
        ] {
            assert!(invalid.compile(2.).is_err());
        }
        let mut w = bounds(0., 1., [0., 2.]).and(rail(1., 0.)).compile(2.)?;
        assert!(w.observe(1., &[0., 1.]).is_err());
        w.observe(0., &[0., 1.])?;
        assert!(w.observe(1., &[2.]).is_err());
        assert!(w.observe(1., &[2., f64::NAN]).is_err());
        assert_eq!(w.observe(1., &[1., 1.])?, Pending);
        for t in [1., 0.5, f64::NAN, f64::INFINITY, 3.] {
            assert!(w.observe(t, &[2., 0.]).is_err());
        }
        assert_eq!(w.observe(2., &[1., 1.])?, Satisfied);
        assert!(w.observe(2., &[2., 0.]).is_err());
        assert_eq!(w.verdict(), Satisfied);
        Ok(())
    }

    const CORNERS: usize = 40;
    const STOP: f64 = 50e-9;
    const DEADLINE: f64 = 4e-9;
    const HOLD: f64 = 0.8e-9;
    const SETTLE_BY: f64 = 7e-9;

    // Ten load/width variations each at nominal supply, high series R,
    // a transient supply boost, and a collapsing rail. The PMOS charges
    // the load through R. A diode clamps OUT to the falling supply.
    fn corner(i: usize) -> Result<(Circuit, Config)> {
        let mut b = CircuitBuilder::new();
        assert_eq!(b.node("out"), OUT);
        assert_eq!(b.node("vdd"), RAIL);
        let gate = b.node("gate");
        let drain = b.node("drain");
        let variant = i % 4;
        let k = (i / 4) as f64;
        let peak = if variant == 2 { 1.65 } else { 1.2 };
        let low = if variant == 3 { 0.48 } else { 1.2 };
        b.voltage(
            RAIL,
            GROUND,
            Source::Pwl(vec![
                (0., 1.2),
                (0.4e-9, 1.2),
                (0.7e-9, peak),
                (2.8e-9, peak),
                (3.2e-9, low),
            ]),
        );
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 1.2), (0.1e-9, 1.2), (0.3e-9, 0.)]),
        );
        let mut switch = Mos1::new(MosType::Pmos, drain, gate, RAIL, RAIL);
        switch.w = (35. + k) * 1e-6;
        b.mos1(switch);
        b.resistor(drain, OUT, if variant == 1 { 12_000. } else { 500. });
        b.resistor(OUT, GROUND, 100_000.);
        b.capacitor(OUT, GROUND, (0.85 + 0.04 * k) * 1e-12);
        b.diode(OUT, RAIL, 1e-14, 0.026);
        Ok((
            b.build()?,
            Config {
                max_step: 50e-12,
                ..Config::default()
            },
        ))
    }

    fn campaign_watch() -> Result<CompiledWatch> {
        bounds(-0.08, 1.32, [0., STOP])
            .and(crossing(OUT, 0.68, true, DEADLINE))
            .and(rail(0.9, 0.))
            .and(settle(1.2, 0.12, HOLD, SETTLE_BY))
            .compile(STOP)
    }

    #[test]
    fn only_a_full_horizon_produces_a_continuous_quantity() -> Result<()> {
        let run = |spec: WatchSpec, early_pass| {
            let (circuit, config) = corner(0)?;
            run_transient_with_watch(circuit, config, spec.compile(STOP)?, early_pass)
        };
        let spec = crossing(OUT, 0.68, true, DEADLINE);
        let WatchRunOutcome::AbortedIndicator(pass) = run(spec.clone(), true)? else {
            panic!("expected early success");
        };
        assert!(pass.passed && pass.abort_time < DEADLINE && pass.violated_clause.is_none());
        let WatchRunOutcome::Complete(full) = run(spec, false)? else {
            panic!("expected completion after success");
        };
        assert_eq!(full.verdict, Satisfied);
        assert_eq!(full.waveform().samples().next().unwrap().0, 0.);
        let qoi = full.continuous_qoi(|w| {
            let (t, x) = w.samples().last().unwrap();
            assert_eq!(t, STOP);
            voltage(x, OUT)
        })?;
        assert!((qoi.value() - 1.2).abs() < 0.12);
        assert!(full.continuous_qoi(|_| f64::NAN).is_err());
        assert_eq!(
            pass.steps_saved(full.accepted_steps)?,
            full.accepted_steps - pass.accepted_steps
        );
        assert!(pass.steps_saved(0).is_err());

        let WatchRunOutcome::AbortedIndicator(fail) = run(rail(1.3, 0.), false)? else {
            panic!("expected initial bias failure");
        };
        assert!(!fail.passed);
        assert_eq!(
            (fail.abort_time, fail.accepted_steps, fail.violated_clause),
            (0., 0, Some(0))
        );
        let WatchRunOutcome::Complete(miss) = run(crossing(OUT, 2., true, STOP), true)? else {
            panic!("a miss at the horizon has a complete waveform");
        };
        assert_eq!(miss.verdict, IrreversiblyFailed);
        assert_eq!(miss.accepted_steps, full.accepted_steps);
        Ok(())
    }

    #[test]
    fn source_jump_at_the_deadline_is_not_a_ramp() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let n = b.node("step");
        let jump = 1e-9;
        b.voltage(
            n,
            GROUND,
            Source::Pwl(vec![(0., 0.), (jump, 0.), (jump, 1.)]),
        );
        b.resistor(n, GROUND, 1000.);
        let circuit = b.build()?;
        let config = Config {
            initial_step: jump,
            max_step: jump,
            adaptive: false,
            ..Config::default()
        };
        for (deadline, expected) in [(jump * 0.9, IrreversiblyFailed), (jump, Satisfied)] {
            let watch = crossing(n, 0.5, true, deadline).compile(jump)?;
            let WatchRunOutcome::Complete(run) =
                run_transient_with_watch(circuit.clone(), config.clone(), watch, true)?
            else {
                panic!("unexpected early stop");
            };
            assert_eq!(run.verdict, expected);
            let limits: Vec<_> = run
                .waveform()
                .samples()
                .filter(|&(t, _)| t == jump)
                .map(|(_, x)| voltage(x, n))
                .collect();
            assert_eq!(limits, [0., 1.]);
        }
        Ok(())
    }

    #[derive(Debug, PartialEq, Eq)]
    struct Summary {
        verdict: WatchVerdict,
        time_bits: u64,
        steps: u64,
        clause: Option<usize>,
    }

    fn watched(i: usize, watch: CompiledWatch) -> Result<Summary> {
        let (circuit, config) = corner(i)?;
        Ok(
            match run_transient_with_watch(circuit, config, watch, true)? {
                WatchRunOutcome::AbortedIndicator(indicator) => Summary {
                    verdict: if indicator.passed {
                        Satisfied
                    } else {
                        IrreversiblyFailed
                    },
                    time_bits: indicator.abort_time.to_bits(),
                    steps: indicator.accepted_steps,
                    clause: indicator.violated_clause,
                },
                WatchRunOutcome::Complete(run) => {
                    let t = run.waveform().samples().last().unwrap().0;
                    assert_eq!(t, STOP);
                    Summary {
                        verdict: run.verdict,
                        time_bits: t.to_bits(),
                        steps: run.accepted_steps,
                        clause: run.violated_clause,
                    }
                }
            },
        )
    }

    fn sweep(workers: usize, watch: &CompiledWatch) -> Result<Vec<Summary>> {
        thread::scope(|s| {
            let chunk = CORNERS.div_ceil(workers);
            let jobs: Vec<_> = (0..CORNERS)
                .step_by(chunk)
                .map(|start| {
                    s.spawn(move || {
                        (start..(start + chunk).min(CORNERS))
                            .map(|i| watched(i, watch.clone()))
                            .collect::<Result<Vec<_>>>()
                    })
                })
                .collect();
            let mut rows = Vec::new();
            for job in jobs {
                rows.extend(job.join().unwrap()?);
            }
            Ok(rows)
        })
    }

    struct Reference {
        full_steps: u64,
        campaign: Summary,
        crossing: Summary,
    }

    // Independent full-run oracle. These corners have continuous sources
    // and no topology events. Bound the extrema with all endpoints, find
    // the first rising edge offline and look for a whole in-band interval.
    fn reference(i: usize) -> Result<Reference> {
        let (circuit, config) = corner(i)?;
        let mut sim = Simulator::new(circuit, config, vec![], true)?;
        let sample = |s: &Simulator| (s.time, s.voltage(OUT), s.voltage(RAIL));
        let mut trace = vec![sample(&sim)];
        while sim.time < STOP {
            let (step, _) = sim.step(STOP)?;
            sim.recycle_step(step);
            trace.push(sample(&sim));
        }
        sim.finish_transient()?;
        assert_eq!(sim.time, STOP);
        assert_eq!(trace.len() as u64, sim.stats.accepted + 1);
        assert!(trace
            .iter()
            .all(|&(_, v, r)| v.is_finite() && r.is_finite()));
        let excursions = trace
            .iter()
            .position(|&(_, v, _)| !(-0.08..=1.32).contains(&v));
        let collapse = trace.iter().position(|&(_, _, r)| r < 0.9);
        let rise = trace.windows(2).position(|w| {
            let (a, x, _) = w[0];
            let (b, y, _) = w[1];
            x < 0.68 && y >= 0.68 && a + (b - a) * (0.68 - x) / (y - x) <= DEADLINE
        });
        let miss = rise
            .is_none()
            .then(|| trace.partition_point(|p| p.0 <= DEADLINE));
        // Any run of samples entirely inside the band proves a hold, since
        // every intermediate voltage lies between two such samples.
        let held = trace
            .split(|&(t, v, _)| t > SETTLE_BY || (v - 1.2).abs() > 0.12)
            .any(|w| !w.is_empty() && w.last().unwrap().0 - w[0].0 >= HOLD);
        let first = [excursions, miss, collapse]
            .into_iter()
            .enumerate()
            .filter_map(|(id, idx)| Some((idx?, id)))
            .min();
        let (index, clause) = first.map_or((trace.len() - 1, None), |(idx, id)| (idx, Some(id)));
        // All failing corners already have a witness before a settle
        // failure is possible. Passing corners must prove the hold too.
        if clause.is_some() {
            assert!(trace[index].0 < SETTLE_BY - HOLD);
        } else {
            assert!(held);
        }
        assert_eq!(
            clause,
            [None, Some(1), Some(0), Some(2)][i % 4],
            "corner {i}"
        );
        let summary = |index: usize, clause: Option<usize>| Summary {
            verdict: if clause.is_some() {
                IrreversiblyFailed
            } else {
                Satisfied
            },
            time_bits: trace[index].0.to_bits(),
            steps: index as u64,
            clause,
        };
        Ok(Reference {
            full_steps: sim.stats.accepted,
            campaign: summary(index, clause),
            crossing: summary(rise.map(|j| j + 1).or(miss).unwrap(), miss.map(|_| 0)),
        })
    }

    #[test]
    fn nominal_corner_cannot_hold_an_unreachable_voltage() -> Result<()> {
        let miss = watched(0, settle(1.5, 0.1, HOLD, SETTLE_BY).compile(STOP)?)?;
        assert_eq!((miss.verdict, miss.clause), (IrreversiblyFailed, Some(0)));
        let t = f64::from_bits(miss.time_bits);
        assert!(t > SETTLE_BY - HOLD && t < SETTLE_BY);
        Ok(())
    }

    #[test]
    fn certify_40_corners_against_full_transients_and_parallel_replays() -> Result<()> {
        let t = Instant::now();
        let full = (0..CORNERS).map(reference).collect::<Result<Vec<_>>>()?;
        let reference_time = t.elapsed();
        let watch = campaign_watch()?;
        let t = Instant::now();
        let serial = sweep(1, &watch)?;
        let watch_time = t.elapsed();
        let mut failures = 0;
        // The rail check requires the entire horizon. Also certify early
        // successes against the same full traces with the edge alone.
        let edge = crossing(OUT, 0.68, true, DEADLINE).compile(STOP)?;
        let early = sweep(1, &edge)?;
        for (i, expected) in full.iter().enumerate() {
            assert_eq!(serial[i], expected.campaign, "corner {i}");
            assert_eq!(early[i], expected.crossing, "edge at corner {i}");
            failures += usize::from(expected.campaign.verdict == IrreversiblyFailed);
        }
        assert_eq!(early.iter().filter(|s| s.verdict == Satisfied).count(), 30);
        let baseline: u64 = full.iter().map(|r| r.full_steps).sum();
        let observed: u64 = serial.iter().map(|s| s.steps).sum();
        eprintln!(
            "watch_abort: {failures}/{CORNERS} failures, 0 false failures, 0 false successes, \
             {baseline}/{observed} accepted steps = {}x, wall full {reference_time:?}, watched {watch_time:?}",
            baseline as f64 / observed as f64
        );
        assert!(failures * 5 >= CORNERS * 2);
        assert!(baseline >= 2 * observed);
        for workers in [3, 4, 8] {
            assert_eq!(sweep(workers, &watch)?, serial, "{workers}T vs 1T");
            assert_eq!(sweep(workers, &edge)?, early, "edge {workers}T vs 1T");
        }
        Ok(())
    }
}
