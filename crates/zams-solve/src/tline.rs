//! Transport delay taps and Branin's lossless two-port share accepted endpoint history.
//! Both branch currents of a two-port point into the line.
#[path = "tline/checkpoint.rs"]
mod checkpoint;
use super::*;
use std::{ops::Range, sync::Mutex};

#[derive(Clone, Copy, Debug)]
pub struct Tline {
    pub p1: Node,
    pub n1: Node,
    pub p2: Node,
    pub n2: Node,
    /// Finite, positive characteristic impedance in ohms.
    pub z0: f64,
    /// Finite, positive one-way propagation time in seconds.
    pub td: f64,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Line {
    pub spec: Tline,
    internal: bool,
    pub currents: [Node; 2],
}

/// Private unknowns of a unidirectional transport delay. Stamp the input
/// expression as a current `-u(x)` on `a`. The solver supplies the unit
/// diagonal on `a` and the complete delayed output equation on `y`.
#[derive(Clone, Copy, Debug)]
pub struct DelayTap {
    pub a: Node,
    pub y: Node,
    pub td: f64,
}

impl CircuitBuilder {
    /// Allocate a tap. At zero delay the output aliases the launch unknown.
    pub fn delay_tap(&mut self, td: f64) -> Result<DelayTap> {
        if !td.is_finite() || td < 0. {
            return Err(error("delay tap requires a finite nonnegative delay"));
        }
        let a = self.aux_unknown();
        self.stamp_vccs(a, GROUND, a, GROUND, 1.);
        let y = if td == 0. { a } else { self.aux_unknown() };
        let tap = DelayTap { a, y, td };
        if td > 0. {
            self.stamp_vccs(y, GROUND, y, GROUND, 1.);
            self.delay_taps.push(tap);
        }
        Ok(tap)
    }

    // Loss cells mix all arriving modes. Propagating every smooth slope
    // change through every internal junction creates exponentially many
    // breakpoints. Limit the step across the cascade in refresh_line_bound instead.
    // Continue scheduling true discontinuities at their exact arrivals.
    pub(crate) fn internal_flights(
        &mut self,
        stamp: impl FnOnce(&mut Self) -> Result<()>,
    ) -> Result<()> {
        let start = self.tlines.len();
        stamp(self)?;
        for line in &mut self.tlines[start..] {
            line.internal = true;
        }
        Ok(())
    }

    /// Connect a differential lossless line and return its two port-current unknowns.
    pub fn tline(&mut self, spec: Tline) -> Result<[Node; 2]> {
        let Tline {
            p1,
            n1,
            p2,
            n2,
            z0,
            td,
        } = spec;
        if !z0.is_finite() || z0 <= 0. {
            return Err(error(format!(
                "TLINE-Z0 characteristic impedance must be finite and positive [Z0={z0:e}]"
            )));
        }
        if !td.is_finite() || td <= 0. {
            return Err(error(format!(
                "TLINE-TD propagation delay must be finite and positive [TD={td:e}]"
            )));
        }
        if [p1, n1, p2, n2]
            .iter()
            .any(|p| *p != GROUND && p.0 >= self.init.len())
        {
            return Err(error("unallocated Tline terminal"));
        }
        let currents = [self.branch(), self.branch()];
        for ((p, n), i) in [(p1, n1), (p2, n2)].into_iter().zip(currents) {
            self.stamp_vccs(p, n, i, GROUND, 1.);
        }
        self.tlines.push(Line {
            spec,
            currents,
            internal: false,
        });
        Ok(currents)
    }
}

type Term = (Node, Node, f64);

impl Line {
    fn ports(&self) -> [(Node, Node); 2] {
        [(self.spec.p1, self.spec.n1), (self.spec.p2, self.spec.n2)]
    }
    // The DC limit is an ideal differential through, even at nonzero DC current.
    pub fn dc_terms(&self) -> [Term; 6] {
        let [a, b] = self.currents;
        let [(p, n), (q, m)] = self.ports();
        [
            (a, p, 1.),
            (a, n, -1.),
            (a, q, -1.),
            (a, m, 1.),
            (b, a, 1.),
            (b, b, 1.),
        ]
    }
    // V_k - Z0 I_k = (V_other + Z0 I_other)(t - td).
    pub fn wave_terms(&self, remote: bool) -> [Term; 6] {
        let ports = self.ports();
        let sign = if remote { -1. } else { 1. };
        std::array::from_fn(|i| {
            let k = i / 3;
            let j = if remote { 1 - k } else { k };
            let (col, gain) = match i % 3 {
                0 => (ports[j].0, sign),
                1 => (ports[j].1, -sign),
                _ => (self.currents[j], -self.spec.z0),
            };
            (self.currents[k], col, gain)
        })
    }
    fn outgoing(&self, x: &[f64]) -> [f64; 2] {
        std::array::from_fn(|k| {
            let (p, n) = self.ports()[k];
            voltage(x, p) - voltage(x, n) + self.spec.z0 * x[self.currents[k].0]
        })
    }
}

#[derive(Clone, Copy, Debug)]
struct Endpoint {
    time: f64,
    left: [f64; 2],
    right: [f64; 2],
}

// Snapshots retain a slice of an append-only log. The leading trajectory
// extends it in place. A diverging writer detaches once, and ordinary pruning
// compacts only after enough entries expire to pay for copying the live slice.
#[derive(Clone, Debug)]
struct Window<T> {
    log: Arc<Mutex<Vec<T>>>,
    range: Range<usize>,
}

impl<T> Default for Window<T> {
    fn default() -> Self {
        Self {
            log: Default::default(),
            range: 0..0,
        }
    }
}

impl<T: Copy> Window<T> {
    fn read<R>(&self, f: impl FnOnce(&[T]) -> R) -> R {
        f(&self.log.lock().unwrap()[self.range.clone()])
    }

    fn push(&mut self, value: T) {
        let compact = self.range.start > self.range.len();
        if compact && self.try_compact_and_push(value) {
            return;
        }
        let mut log = self.log.lock().unwrap();
        if self.range.end != log.len() || compact {
            let mut live = log[self.range.clone()].to_vec();
            drop(log);
            live.push(value);
            self.range = 0..live.len();
            self.log = Arc::new(Mutex::new(live));
        } else {
            log.push(value);
            self.range.end += 1;
        }
    }

    fn try_compact_and_push(&mut self, value: T) -> bool {
        #[cfg(test)]
        if tests::BASELINE.get() {
            return false;
        }
        // Only probe ownership at the compaction threshold. A snapshot may
        // still need the expired prefix, or have appended beyond our end.
        let Some(log) = Arc::get_mut(&mut self.log) else {
            return false;
        };
        let log = log.get_mut().unwrap();
        log.copy_within(self.range.clone(), 0);
        log.truncate(self.range.len());
        log.push(value);
        self.range = 0..log.len();
        true
    }
}

// Pruning leaves the next arrival near the front. Larger time steps can
// cross many arrivals, so keep the logarithmic search beyond the head.
fn history_partition<T>(values: &[T], before: impl Fn(&T) -> bool) -> usize {
    #[cfg(test)]
    if tests::BASELINE.get() {
        return values.partition_point(before);
    }
    let (head, tail) = values.split_at(values.len().min(3));
    head.iter()
        .position(|v| !before(v))
        .unwrap_or_else(|| head.len() + tail.partition_point(before))
}

#[derive(Default, Clone, Debug)]
pub(crate) struct LineHistory {
    // The newest endpoint can still acquire a right limit at the same time.
    // Publish it to the shared log only when the next endpoint is accepted.
    samples: Window<Endpoint>,
    last: Option<Endpoint>,
    breaks: Window<f64>,
}

#[derive(Default)]
struct Corners {
    internal: bool,
    current: bool,
    previous_strict: bool,
    // Departure of the accepted scalar launch from its endpoint secant.
    // A smooth curved waveform changes secant slope at every mesh point.
    curvature: Option<f64>,
}

impl LineHistory {
    // Treat rounded times within this distance as a single smooth corner.
    const CORNER_ULPS: u64 = 4;

    // Repeated addition of TD and a periodic source's cycle multiplication
    // can drift farther apart than the arrival coalescing threshold. Keep
    // both landings, but use the integrator's source-break rounding window
    // when deciding whether a secant is long enough to establish a slope.
    fn short_secant(start: f64, end: f64) -> bool {
        end - start <= 8. * f64::EPSILON * end
    }

    fn bracket(&self, before: impl Fn(&Endpoint) -> bool) -> (Option<Endpoint>, Option<Endpoint>) {
        if self.last.as_ref().is_some_and(&before) {
            return (self.last, None);
        }
        self.samples.read(|samples| {
            let (lo, hi) = samples.split_at(history_partition(samples, before));
            (lo.last().copied(), hi.first().copied().or(self.last))
        })
    }

    // Compare arrival times directly: (launch + td) - td can round below launch.
    // Integrate up to a discontinuity on its left; once that endpoint is
    // accepted, the charge-conserving jump at the same time sees its right limit.
    fn delayed(&self, time: f64, td: f64) -> [f64; 2] {
        match self.bracket(|s| s.time + td <= time) {
            (None, hi) => hi.map_or([0.; 2], |s| s.left),
            (Some(lo), _) if time == lo.time + td && self.last.is_some_and(|s| s.time < time) => {
                lo.left
            }
            (Some(lo), Some(hi)) => {
                let u = ((time - (lo.time + td)) / (hi.time - lo.time)).clamp(0., 1.);
                std::array::from_fn(|k| lo.right[k] + u * (hi.left[k] - lo.right[k]))
            }
            (Some(lo), None) => lo.right,
        }
    }
    pub fn incoming(&self, time: f64, td: f64) -> [f64; 2] {
        let wave = self.delayed(time, td);
        [wave[1], wave[0]]
    }
    pub fn tap_value(&self, time: f64, td: f64) -> f64 {
        self.delayed(time, td)[0]
    }
    fn jump_arrives(&self, t: f64, td: f64) -> bool {
        self.bracket(|s| s.time + td < t)
            .1
            .is_some_and(|s| s.time + td == t && s.left != s.right)
    }
    fn schedule(&mut self, t: f64, jump: bool) {
        // Each accept schedules last.time + td before t + td. Launch times
        // never decrease, including repeated accepts at a resolved jump.
        if self.breaks.read(|b| {
            b.last().is_none_or(|&last| {
                t > last && (jump || t.to_bits() - last.to_bits() > Self::CORNER_ULPS)
            })
        }) {
            self.breaks.push(t);
        }
    }
    pub fn next_break(&self, t: f64) -> Option<f64> {
        self.breaks
            .read(|b| b.get(history_partition(b, |&v| v <= t)).copied())
    }
    pub fn corner(&self, t: f64) -> bool {
        self.breaks
            .read(|b| b.binary_search_by(|v| v.total_cmp(&t)).is_ok())
    }
    fn accept(&mut self, t: f64, wave: [f64; 2], td: f64, tol: [f64; 3], corners: Corners) {
        let [rel, _, abs] = tol;
        self.breaks.range.start += self
            .breaks
            .read(|b| b.iter().take_while(|&&v| v < t).count());
        if let Some(last) = &mut self.last {
            if last.time == t {
                // A resolved jump has distinct left and right limits, even for
                // a small signal. The slope heuristic applies to smooth steps.
                last.right = wave;
                if wave != last.left {
                    self.schedule(t + td, true);
                }
                return;
            }
            let last = *last;
            let h = t - last.time;
            let (prev, older, short_tail) = self.samples.read(|s| {
                let mut it = s.iter().rev().copied();
                // A source corner and a returning reflection can round to
                // adjacent times. Their tiny secant cannot resolve a slope.
                // Look back to the incoming segment, stopping at any jump.
                let mut short_tail = false;
                let mut prev = it.next();
                while last.left == last.right
                    && prev
                        .is_some_and(|p| p.left == p.right && Self::short_secant(p.time, last.time))
                {
                    short_tail = true;
                    prev = it.next();
                }
                (prev, it.next(), short_tail)
            });
            let mut kink = false;
            let mut moving = false;
            // A TD-limited step may land a few ulps before a corner.
            // The tiny tail alone cannot establish motion or a reliable
            // slope. Include the preceding secant for that endpoint.
            let motion_start =
                if corners.current && Self::short_secant(last.time, t) && last.left == last.right {
                    prev.unwrap_or(last).right
                } else {
                    last.right
                };
            for (k, w) in wave.into_iter().enumerate() {
                let delta = w - last.right[k];
                let slope = delta / h;
                let (old, span) = prev.map_or((0., h), |p| {
                    let span = last.time - p.time;
                    ((last.left[k] - p.right[k]) / span, span)
                });
                let rounding = 64.
                    * f64::EPSILON
                    * w.abs()
                        .max(last.right[k].abs())
                        .max(prev.map_or(0., |p| p.right[k].abs()));
                let slope_tol = if corners.previous_strict || short_tail {
                    0.
                } else {
                    abs / h.min(span) + rel * slope.abs().max(old.abs())
                };
                // Single-stage methods can supply a linear dense interpolant.
                // Estimate smooth curvature on the preceding cells as well.
                let curvature = corners.curvature.map_or(0., |dense| {
                    let before = prev.zip(older).map_or(0., |(p, q)| {
                        let previous_h = p.time - q.time;
                        let previous_slope = (p.left[k] - q.right[k]) / previous_h;
                        (old - previous_slope).abs() / (span + previous_h)
                    });
                    2. * dense.max(before) * (h + span)
                });
                kink |= (slope - old).abs() > rounding / h.min(span) + curvature + slope_tol;
                // Starting/stopping a ramp is distinguishable from small
                // changes in a nonzero secant on an otherwise smooth signal.
                kink |=
                    ((old == 0.) != (slope == 0.)) && delta.abs().max(old.abs() * span) > rounding;
                let start = motion_start[k];
                moving |= (w - start).abs() > rounding + abs + rel * w.abs().max(start.abs());
            }
            // Two consecutive secants locate the change at their shared endpoint.
            // At a known corner we can also propagate the end of a ramp immediately.
            if !corners.internal && kink && last.time + td >= t {
                self.schedule(last.time + td, false);
            }
            if !corners.internal && moving && corners.current {
                self.schedule(t + td, false);
            }
        }
        if let Some(previous) = self.last.replace(Endpoint {
            time: t,
            left: wave,
            right: wave,
        }) {
            self.samples.push(previous);
        }
        // Retain the bracketing left endpoint and at least one before last.
        self.samples.range.start += self
            .samples
            .read(|s| s.iter().skip(1).take_while(|p| p.time + td < t).count());
    }
}

impl Core {
    // Trace each launch equation back to delayed outputs through the stamped
    // Jacobian pattern. A tap output is fixed by its history during a step:
    // stop there, before traversing its reserved DC coupling to the input.
    pub(super) fn tap_upstream(&self, pattern: &Matrix) -> Vec<Vec<usize>> {
        if self.delay_taps.is_empty() {
            return Vec::new();
        }
        let mut outputs = vec![None; pattern.dim()];
        for (i, tap) in self.delay_taps.iter().enumerate() {
            outputs[tap.y.0] = Some(self.tlines.len() + i);
        }
        let mut visited = vec![usize::MAX; pattern.dim()];
        self.delay_taps
            .iter()
            .enumerate()
            .map(|(index, tap)| {
                let mut upstream = Vec::new();
                let mut pending = vec![tap.a.0];
                while let Some(row) = pending.pop() {
                    if visited[row] == index {
                        continue;
                    }
                    visited[row] = index;
                    if let Some(history) = outputs[row] {
                        upstream.push(history);
                    } else {
                        pending.extend(pattern.row(row).iter().map(|&(col, _)| col));
                    }
                }
                upstream
            })
            .collect()
    }

    // TLINHST1 order is stable: two-port lines first, then scalar taps.
    fn delays(&self) -> impl Iterator<Item = f64> + '_ {
        self.tlines
            .iter()
            .map(|line| line.spec.td)
            .chain(self.delay_taps.iter().map(|tap| tap.td))
    }

    fn launches<'a>(&'a self, x: &'a [f64]) -> impl Iterator<Item = (f64, [f64; 2])> + 'a {
        self.tlines
            .iter()
            .map(|line| (line.spec.td, line.outgoing(x)))
            .chain(self.delay_taps.iter().map(|tap| (tap.td, [x[tap.a.0], 0.])))
    }

    /// Visit one transport operator at a time so all terms share one phase.
    pub(super) fn for_each_delay_stamp(
        &self,
        mut stamp: impl FnMut(f64, &[Term]) -> Result<()>,
    ) -> Result<()> {
        for line in &self.tlines {
            stamp(line.spec.td, &line.wave_terms(true))?;
        }
        for tap in &self.delay_taps {
            stamp(tap.td, &[(tap.y, tap.a, -1.)])?;
        }
        Ok(())
    }
}

impl Circuit {
    // A disk image can restore a historical realization with a different
    // propagation bound than the one built for a fresh simulation.
    pub(crate) fn refresh_line_bound(&mut self) {
        let bound = self
            .core
            .delays()
            .chain(self.channels.iter().filter_map(|c| c.flight_time()))
            .fold(f64::INFINITY, f64::min);
        // Each linear interpolation adds up to h²/4 of time variance.
        // Across 33 flights keep the rms spread below 2.3% of a ramp.
        let bound = if self.core.tlines.iter().any(|line| line.internal) {
            let ramp = self
                .core
                .sources
                .iter()
                .map(|(_, _, source)| match source {
                    Source::Pwl(points) | Source::RepeatingPwl(RepeatingPwl { points, .. }) => {
                        // Dense samples of a smooth drive are not separate
                        // full-scale transitions. Use swing / maximum slew.
                        let (lo, hi) = points
                            .iter()
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(_, v)| {
                                (lo.min(v), hi.max(v))
                            });
                        let slew = points
                            .windows(2)
                            .filter(|p| p[1].0 > p[0].0)
                            .map(|p| (p[1].1 - p[0].1).abs() / (p[1].0 - p[0].0))
                            .fold(0., f64::max);
                        if slew > 0. {
                            (hi - lo) / slew
                        } else {
                            f64::INFINITY
                        }
                    }
                    _ => source.min_edge_time_before(f64::INFINITY),
                })
                .filter(|&t| t > 0.)
                .fold(f64::INFINITY, f64::min);
            bound.min(ramp / 128.)
        } else {
            bound
        };
        if self.core.line_bound != bound {
            Arc::make_mut(&mut self.core).line_bound = bound;
        }
    }
    /// Whether continuation depends on accepted delay or scattering history.
    pub fn has_delay_history(&self) -> bool {
        !self.line_history.is_empty() || !self.channels.is_empty()
    }
    pub(crate) fn tap_histories(&self) -> impl Iterator<Item = (&DelayTap, &LineHistory)> + Clone {
        self.core
            .delay_taps
            .iter()
            .zip(&self.line_history[self.core.tlines.len()..])
    }
    pub(crate) fn initialize_lines(&mut self, dc: bool, x: &[f64]) {
        let source_corner = !self.core.delay_taps.is_empty() && self.source_corner(0.);
        for (i, ((td, wave), history)) in self
            .core
            .launches(x)
            .zip(Arc::make_mut(&mut self.line_history))
            .enumerate()
        {
            let left = if dc { wave } else { [0.; 2] };
            *history = LineHistory::default();
            history.last = Some(Endpoint {
                time: 0.,
                left,
                right: wave,
            });
            if left != wave || (source_corner && i >= self.core.tlines.len()) {
                history.schedule(td, left != wave);
            }
        }
    }
    pub(crate) fn tap_corner(&self, t: f64) -> bool {
        self.line_history[self.core.tlines.len()..]
            .iter()
            .any(|h| h.corner(t))
    }

    pub(crate) fn line_jump_arrives(&self, t: f64) -> bool {
        self.core
            .delays()
            .zip(self.line_history.iter())
            .any(|(td, h)| h.jump_arrives(t, td))
            || self.channels.iter().any(|channel| channel.jump_arrives(t))
    }
    pub(crate) fn accept_wave_step(
        &mut self,
        step: &crate::DenseStep,
        merged_corner: bool,
    ) -> Result<()> {
        if !self.channels.is_empty() {
            let previous_source = self.source_corner(step.start);
            let source_corner = merged_corner || self.source_corner(step.end);
            for channel in Arc::make_mut(&mut self.channels) {
                channel.accept(step, source_corner, previous_source, self.core.tolerances)?;
            }
        }
        self.accept_lines(step.end, &step.last, Some(step), merged_corner);
        Ok(())
    }
    pub(crate) fn accept_lines(
        &mut self,
        t: f64,
        x: &[f64],
        step: Option<&crate::DenseStep>,
        merged_corner: bool,
    ) {
        if self.line_history.is_empty() {
            return;
        }
        let source_corner = merged_corner || self.source_corner(t);
        let corner = merged_corner || self.is_corner(t);
        let previous_arrival = !self.core.delay_taps.is_empty()
            && self.line_history[0]
                .last
                .is_some_and(|p| self.is_corner(p.time));
        let upstream_corners = if previous_arrival {
            let previous = self.line_history[0].last.unwrap().time;
            self.workspace
                .lock()
                .unwrap()
                .tap_upstream
                .iter()
                .map(|deps| deps.iter().any(|&j| self.line_history[j].corner(previous)))
                .collect::<Vec<_>>()
        } else {
            Vec::new()
        };
        for (i, ((td, wave), hist)) in self
            .core
            .launches(x)
            .zip(Arc::make_mut(&mut self.line_history))
            .enumerate()
        {
            let tap = i >= self.core.tlines.len();
            // A tap can verify a launch from the next accepted secant,
            // since the solver caps its step at the smallest positive TD.
            // A known upstream kink changes the secant abruptly. Subtracting
            // curvature inferred across the preceding kink can hide this one.
            let curvature =
                if tap && !(previous_arrival && upstream_corners[i - self.core.tlines.len()]) {
                    let a = self.core.delay_taps[i - self.core.tlines.len()].a;
                    step.map(|s| s.curvature(a))
                } else {
                    None
                };
            hist.accept(
                t,
                wave,
                td,
                self.core.tolerances,
                Corners {
                    internal: !tap && self.core.tlines[i].internal,
                    current: !tap && corner,
                    previous_strict: tap && previous_arrival,
                    curvature,
                },
            );
            // Source times are known even at the start of a ramp, before
            // the first nonzero secant, and for sub-tolerance amplitudes.
            if source_corner && tap {
                hist.schedule(t + td, false);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::api::AmsError;

    #[test]
    fn invalid_line_parameters_fail_before_allocating_currents() {
        let mut b = CircuitBuilder::new();
        let line = Tline {
            p1: b.node("near"),
            n1: GROUND,
            p2: b.node("far"),
            n2: GROUND,
            z0: 50.,
            td: 1e-9,
        };
        let unknowns = b.init.len();
        for v in [0., -0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for (spec, key) in [
                (Tline { z0: v, ..line }, "Z0"),
                (Tline { td: v, ..line }, "TD"),
            ] {
                let err = b.tline(spec).unwrap_err();
                assert!(
                    matches!(&err, AmsError::ProtocolViolation(msg)
                    if msg.starts_with(&format!("TLINE-{key} "))
                        && msg.contains("finite and positive")
                        && msg.contains(&format!("[{key}={v:e}]"))),
                    "{err}"
                );
                assert_eq!(b.init.len(), unknowns);
                assert!(b.tlines.is_empty());
            }
        }
    }

    fn assert_invalid_card(card: &str, reason: &str) {
        let compact = crate::parse_netlist(card);
        let spice = crate::parse_spice_str(&format!("line test\n{card}"), None)
            .and_then(|deck| unsafe { deck.build_circuit() });
        for result in [compact, spice] {
            let err = result.expect_err("invalid line accepted");
            assert!(
                matches!(&err, AmsError::ProtocolViolation(msg) if msg.contains(reason)),
                "{card}: {err}"
            );
        }
    }

    #[test]
    fn line_cards_identify_invalid_and_overflowed_delays_in_both_readers() {
        for (args, reason) in [
            ("Z0=0 TD=1n", "TLINE-Z0"),
            ("Z0=50 TD=-1n", "TLINE-TD"),
            ("Z0=50 TD=1e999", "td=1e999"),
            ("Z0=50 NL=1e200 F=1e-200", "TLINE-TD"),
        ] {
            assert_invalid_card(&format!("Tbad a 0 b 0 {args}"), reason);
        }
    }

    #[test]
    fn mtl_cards_reject_invalid_parameters_in_both_readers() {
        for (args, reason) in [
            ("len=0", "RLGC-LENGTH"),
            ("len=1 z0=0", "MTL-Z0"),
            ("len=1 z0=-50", "MTL-Z0"),
            ("len=1 l12=250n", "RLGC-DEFINITENESS L"),
            ("len=1 c12=-120p", "RLGC-DEFINITENESS C"),
        ] {
            let card = format!(
                "Obad (a 0 b 0 x 0 y 0) wire\n.model wire MTL({args} l11=250n l22=250n c11=100p c22=100p)"
            );
            assert_invalid_card(&card, reason);
        }
    }

    // The baseline takes the original locked push and full partition search.
    // Each serial history stays on one worker for the entire trace.
    thread_local! {
        pub(super) static BASELINE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }

    fn four_way(trace: fn(usize) -> Result<Vec<u64>>) -> Result<()> {
        let run = |workers, baseline| -> Result<_> {
            let mut traces = vec![Vec::new(); 20];
            crate::linear::parallel(&mut traces, workers, 1, |i, bits| {
                let previous = BASELINE.replace(baseline);
                let result = trace(i);
                BASELINE.set(previous);
                *bits = result?;
                Ok(())
            })?;
            Ok(traces)
        };
        let reference = run(1, true)?;
        for (name, actual) in [
            ("baseline 20T", run(20, true)?),
            ("candidate 1T", run(1, false)?),
            ("candidate 20T", run(20, false)?),
        ] {
            for (i, (expected, got)) in reference.iter().zip(actual).enumerate() {
                assert!(!expected.is_empty());
                assert_eq!(expected.len(), got.len(), "{name} case {i}");
                for (j, (&a, b)) in expected.iter().zip(got).enumerate() {
                    assert_eq!(a, b, "{name} case {i} word {j}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn open_line_reflections_four_way_zero_ulp() -> Result<()> {
        four_way(|i| {
            let circuit = crate::parse_netlist("V1 src 0 1\nT1 src 0 far 0 Z0=64 TD=1")?;
            let far = circuit.node("far").unwrap();
            let step = (i + 1) as f64 / 32.;
            let mut sim = crate::Simulator::new(
                circuit,
                crate::Config {
                    initial_step: step,
                    max_step: step,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                false,
            )?;
            let mut bits = Vec::new();
            let mut arrivals = 0;
            while sim.time < 12. {
                let s = sim.step(12.)?.0;
                bits.extend([s.start, s.middle, s.end].map(f64::to_bits));
                for x in [&*s.first, &s.stage, &*s.last, &*sim.x] {
                    bits.extend(x.iter().map(|v| v.to_bits()));
                }
                // Open load and stiff source reflect at full amplitude forever.
                if s.end.fract() == 0. {
                    arrivals += 1;
                    assert_eq!(s.end, f64::from(arrivals));
                    assert_eq!(
                        sim.x[far.0],
                        if matches!(arrivals % 4, 1 | 2) {
                            2.
                        } else {
                            0.
                        }
                    );
                }
            }
            assert_eq!(arrivals, 12);
            Ok(bits)
        })
    }

    #[test]
    fn opposing_cold_launches_cancel_at_both_ports_four_way_zero_ulp() -> Result<()> {
        four_way(|i| {
            let mut b = CircuitBuilder::new();
            let [a, p, q, z] = ["a", "p", "q", "z"].map(|name| b.node(name));
            b.voltage(a, GROUND, Source::Dc(2.));
            b.voltage(z, GROUND, Source::Dc(-2.));
            b.resistor(a, p, 64.);
            b.resistor(z, q, 64.);
            let [ip, iq] = b.tline(Tline {
                p1: p,
                n1: GROUND,
                p2: q,
                n2: GROUND,
                z0: 64.,
                td: 1.,
            })?;
            let step = (i + 3) as f64 / 32.;
            let mut sim = crate::Simulator::new(
                b.build()?,
                crate::Config {
                    initial_step: step,
                    max_step: step,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                false,
            )?;
            // The matched sources launch +1 V and -1 V. On arrival the
            // voltages cancel, but the currents double and remain steady.
            let mut trace = Vec::new();
            let mut arrivals = 0;
            while sim.time < 2.5 {
                let end = sim.step(2.5)?.0.end;
                arrivals += usize::from(end == 1.);
                let (v, current) = if end < 1. {
                    (1., 1. / 64.)
                } else {
                    (0., 2. / 64.)
                };
                assert_eq!([sim.x[p.0], sim.x[q.0]], [v, -v], "t={end}");
                assert_eq!([sim.x[ip.0], sim.x[iq.0]], [current, -current], "t={end}");
                trace.push(end.to_bits());
                trace.extend(sim.x.iter().map(|x| x.to_bits()));
            }
            assert_eq!(arrivals, 1);
            Ok(trace)
        })
    }

    #[test]
    fn history_lookups_four_way_zero_ulp() -> Result<()> {
        four_way(|i| {
            let mut h = LineHistory::default();
            let mut bits = Vec::new();
            let td = (i + 1) as f64;
            let nan = f64::from_bits(0x7ff8_0000_0000_1234);
            for n in 0..80 {
                let t = f64::from(n);
                let value = [-0., 0., nan, f64::INFINITY, f64::NEG_INFINITY, t][n as usize % 6];
                // Each launch has distinct limits. Both windows repeatedly
                // expire entries while queries cross the head/tail boundary.
                for wave in [[-0., 0.], [value, -1. - t]] {
                    h.accept(t, wave, td, [0.; 3], Corners::default());
                }
                for q in [
                    t.next_down(),
                    t,
                    t.next_up(),
                    t + 2.5,
                    t + 3.,
                    t + td,
                    f64::INFINITY,
                    nan,
                ] {
                    bits.extend(h.incoming(q, td).map(f64::to_bits));
                    bits.push(h.tap_value(q, td).to_bits());
                    bits.push(h.next_break(q).map_or(u64::MAX, f64::to_bits));
                    bits.push(u64::from(h.jump_arrives(q, td)));
                    bits.push(u64::from(h.corner(q)));
                }
            }
            Ok(bits)
        })
    }

    #[test]
    fn compaction_reuses_unique_storage_and_preserves_snapshots() {
        let mut window: Window<_> = vec![0, 1, 2, 3, 4].into();
        let allocation = window.read(|s| s.as_ptr());
        window.range.start = 3;
        window.push(5);
        window.read(|s| {
            assert_eq!(s.as_ptr(), allocation);
            assert_eq!(s, [3, 4, 5]);
        });
        let snapshot = window.clone();
        window.range.start = 2;
        window.push(6);
        assert!(!Arc::ptr_eq(&window.log, &snapshot.log));
        snapshot.read(|s| assert_eq!(s, [3, 4, 5]));
        window.read(|s| assert_eq!(s, [5, 6]));
    }

    #[test]
    fn nearby_smooth_arrivals_merge_but_a_step_lands_at_its_exact_time() {
        let mut h = LineHistory::default();
        h.schedule(2., false);
        h.schedule(2_f64.next_up(), false);
        h.breaks.read(|b| assert_eq!(b, [2.]));
        h.schedule(2_f64.next_up(), true);
        h.breaks.read(|b| assert_eq!(b, [2., 2_f64.next_up()]));
    }

    #[test]
    fn adjacent_line_reflections_merge_only_when_the_first_is_smooth() -> Result<()> {
        let mut c =
            crate::parse_netlist("V1 src 0 1\nT1 src 0 a 0 Z0=50 TD=1\nT2 src 0 b 0 Z0=50 TD=1")?;
        let first = 1_f64;
        let second = first.next_up();
        c.initialize_lines(true, &c.initial());
        let histories = Arc::make_mut(&mut c.line_history);
        histories[0].schedule(first, false);
        histories[1].schedule(second, false);
        assert_eq!(c.coincident_break_end(first, first), first);
        assert_eq!(c.coincident_break_end(first, second), second);
        Arc::make_mut(&mut c.line_history)[0]
            .last
            .as_mut()
            .unwrap()
            .right[0] = 1.;
        assert_eq!(c.coincident_break_end(first, second), first);
        Ok(())
    }

    #[test]
    fn accepted_steps_share_the_log_until_a_replay_diverges() {
        let mut history = LineHistory::default();
        let td = 2048.;
        let tol = [0.; 3];
        let log = history.samples.log.clone();
        let mut saved = None;
        for i in 0..1024 {
            let old = history.clone();
            let t = f64::from(i);
            history.accept(
                t,
                [t, -t],
                td,
                tol,
                Corners {
                    current: true,
                    ..Default::default()
                },
            );
            assert!(Arc::ptr_eq(&history.samples.log, &log));
            assert!(Arc::ptr_eq(&history.breaks.log, &old.breaks.log));
            if i == 256 {
                saved = Some(history.clone());
            }
        }
        let mut fork = saved.unwrap();
        assert_eq!(fork.incoming(td + 257., td), [-256., 256.]);
        assert_eq!(fork.next_break(td + 256.), None);
        fork.accept(
            257.,
            [10., -20.],
            td,
            tol,
            Corners {
                current: true,
                ..Default::default()
            },
        );
        assert!(!Arc::ptr_eq(&history.samples.log, &fork.samples.log));
        assert_eq!(fork.incoming(td + 257.5, td), [-20., 10.]);
        assert_eq!(history.incoming(td + 257.5, td), [-257.5, 257.5]);
    }

    #[test]
    fn accepted_secants_interpolate_both_ports_and_only_propagate_corners() {
        let mut history = LineHistory::default();
        let tol = [1e-4, 1e-12, 1e-6];
        for (t, w) in [
            (0., 0.),
            (0.25, 0.),
            (0.75, 2.),
            (1., 3.),
            (1.25, 4. + 1e-8),
        ] {
            history.accept(t, [w, -2. * w], 2., tol, Corners::default());
        }
        assert_eq!(history.incoming(2.5, 2.), [-2., 1.]);
        history.breaks.read(|b| assert_eq!(b, [2.25]));
        history.accept(1.5, [4., -8.], 2., tol, Corners::default());
        history.breaks.read(|b| assert_eq!(b, [2.25, 3.25]));
    }
}
