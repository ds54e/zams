//! Transport delay taps and Branin's lossless two-port share accepted endpoint history.
//! Both branch currents of a two-port point into the line.
#[path = "tline/checkpoint.rs"]
mod checkpoint;
#[path = "tline/sensitivity.rs"]
mod sensitivity;
#[path = "tline/window.rs"]
mod window;
use super::*;
use crate::detmath;
use window::Window;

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
    // The branch currents sum all parallel copies, so spec.z0 is Z0 / copies.
    pub spec: Tline,
    pub copies: f64,
    internal: bool,
    modal: bool,
    pub(super) dc_chord: bool,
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

    // Loss cells mix all arriving modes. Bound the interpolation spread
    // across the cascade in refresh_line_bound.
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

    // A shorted end has zero differential voltage at any common potential.
    pub(crate) fn valid_line_ports(&self, ports: &[(Node, Node)], count: usize) -> bool {
        ports.len() == count && ports.iter().all(|&(p, n)| self.allocated_terminals(p, n))
    }

    // The transformer creates private terminals, so dc_link cannot see
    // dependencies between modes. Each scalar stamps one line or channel.
    pub(crate) fn stamp_line_mode(
        &mut self,
        model: &crate::passive::RlgcModel,
        ends: &[Port; 2],
        dc_chord: bool,
    ) -> Result<()> {
        let line = self.tlines.len();
        let channel = self.channels.len();
        let currents = model.stamp(self, ends)?;
        if currents.is_some() {
            self.tlines[line].modal = true;
            self.tlines[line].dc_chord |= dc_chord;
        } else if dc_chord {
            self.channels[channel].dc_chord = true;
        }
        Ok(())
    }

    // A winding or jumper may be declared after the line. Contract
    // passive DC shorts once all branches are known. Voltage sources
    // must stay out of this forest, even when their DC value is zero.
    pub(super) fn constrain_line_loops(&mut self) {
        if self.tlines.is_empty()
            || (self.inductors.is_empty() && self.resistor_branches.is_empty())
        {
            return;
        }
        let ground = self.init.len();
        let mut sets = circuit_components::Components::new(ground + 1);
        let pin = |node: Node| node.0.min(ground);
        for &(p, n, ..) in &self.inductors {
            sets.join(pin(p), pin(n));
        }
        for &i in self.resistor_branches.keys() {
            let (p, n, r) = self.resistors[i];
            if r == 0. {
                sets.join(pin(p), pin(n));
            }
        }
        for line in &mut self.tlines {
            if line.dc_chord {
                continue;
            }
            // Cancel a common terminal in Vp - Vn = Vq - Vm. The
            // remaining pair is itself a short for subsequent lines.
            let [(p, n), (q, m)] = line
                .ports()
                .map(|(a, b)| (sets.root(pin(a)), sets.root(pin(b))));
            let (a, b) = if n == m {
                (p, q)
            } else if p == q {
                (n, m)
            } else if p == n {
                (q, m)
            } else if q == m {
                (p, n)
            } else {
                continue;
            };
            line.dc_chord = a == b;
            sets.join(a, b);
        }
    }

    /// Connect a differential lossless line and return its two port-current unknowns.
    /// A line completing a loop of ideal throughs carries zero current at DC.
    pub fn tline(&mut self, spec: Tline) -> Result<[Node; 2]> {
        self.tline_with_copies(spec, 1.)
    }

    /// Connect one lossless mode whose voltage is combined with other
    /// modes at the physical conductors of a multiconductor line.
    pub fn modal_tline(&mut self, spec: Tline) -> Result<[Node; 2]> {
        let line = self.tlines.len();
        let currents = self.tline(spec)?;
        self.tlines[line].modal = true;
        Ok(currents)
    }

    pub(crate) fn tline_with_copies(&mut self, mut spec: Tline, copies: f64) -> Result<[Node; 2]> {
        spec.z0 /= copies;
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
        let ports = [(p1, n1), (p2, n2)];
        if !self.valid_line_ports(&ports, 2) {
            return Err(error("unallocated Tline terminal"));
        }
        let currents = [self.branch(), self.branch()];
        for ((p, n), i) in ports.into_iter().zip(currents) {
            self.stamp_vccs(p, n, i, GROUND, 1.);
        }
        let dc_chord = self.dc_link(ports);
        self.tlines.push(Line {
            spec,
            copies,
            currents,
            internal: false,
            modal: false,
            dc_chord,
        });
        Ok(currents)
    }

    // Share differential voltage components across ideal lines and
    // scalar zero-R RLGC channels. Never fold in unrelated voltage laws.
    pub(super) fn dc_link(&mut self, ports: [Port; 2]) -> bool {
        const ZERO: Port = (GROUND, GROUND);
        let reverse = |(p, n)| (n, p);
        let lookup = |(p, n)| {
            if p == n {
                return Some(ZERO);
            }
            self.dc_links
                .get(&(p, n))
                .copied()
                .or_else(|| self.dc_links.get(&(n, p)).copied().map(reverse))
        };
        let (root, chord) = match ports.map(lookup) {
            [None, None] if ports[0] == reverse(ports[1]) => (ZERO, false),
            [None, None] => (ports[0], ports[0] == ports[1]),
            [Some(port), None] | [None, Some(port)] => (port, false),
            [Some(a), Some(b)] if a == b => return true,
            [Some(a), Some(b)] => {
                // V = -V independently forces V = 0.
                let (from, to) = if b == ZERO || a == reverse(b) {
                    (a, ZERO)
                } else {
                    (b, a)
                };
                for port in self.dc_links.values_mut() {
                    if *port == from {
                        *port = to;
                    } else if *port == reverse(from) {
                        *port = reverse(to);
                    }
                }
                (to, false)
            }
        };
        for port in ports {
            self.dc_links.insert(port, root);
        }
        chord
    }
}

type Port = (Node, Node);
type Term = (Node, Node, f64);

impl Line {
    fn ports(&self) -> [Port; 2] {
        [(self.spec.p1, self.spec.n1), (self.spec.p2, self.spec.n2)]
    }

    // The DC limit is an ideal differential through, even at nonzero DC current.
    pub fn dc_terms(&self) -> [Term; 6] {
        let [a, b] = self.currents;
        // A chord's voltage equation already follows from the tree.
        // Substitute I1 = 0 for that row and retain I1 + I2 = 0.
        let [(p, n), (q, m)] = if self.dc_chord {
            [(a, GROUND), (GROUND, GROUND)]
        } else {
            self.ports()
        };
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

    // Contract -h^T dF for V_k - Z0 I_k - exp(-jω TD)(V_j + Z0 I_j).
    // Match the phase evaluation order in the forward frequency sweep.
    pub(super) fn ac_partials(
        &self,
        hz: f64,
        x: &[crate::Complex64],
        h: &[crate::Complex64],
    ) -> [crate::Complex64; 2] {
        use crate::Complex64 as Z;
        use std::f64::consts::TAU;
        let (sin, cos) = detmath::sin_cos(-(hz * self.spec.td) * TAU);
        let phase = Z::new(cos, sin);
        let mut dz = Z::default();
        let mut dt = Z::default();
        for k in 0..2 {
            let row = self.currents[k].0;
            let other = x[self.currents[1 - k].0];
            let wave = sens::difference(x, self.ports()[1 - k]) + other * self.spec.z0;
            dz += h[row] * (x[row] + phase * other);
            dt += h[row] * (phase * wave) * Z::new(0., -hz) * TAU;
        }
        [Z::new(dz.re / self.copies, dz.im / self.copies), dt]
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Endpoint {
    time: f64,
    left: [f64; 2],
    right: [f64; 2],
}

// Only the latest secant needs a cancellation scale. Store one per
// snapshot so the shared launch log stays compact.
#[derive(Default, Clone, Debug)]
struct LaunchSamples {
    window: Window<Endpoint>,
    line_scale: [f64; 2],
}

impl From<Vec<Endpoint>> for LaunchSamples {
    fn from(samples: Vec<Endpoint>) -> Self {
        // TLINHST1 stores waves only. At a returning edge the first
        // retained launch precedes the edge. Half its incident wave is
        // the voltage scale at the opposite, matched termination.
        let [a, b] = samples.first().map_or([0.; 2], |p| p.right);
        Self {
            window: samples.into(),
            line_scale: [0.5 * b.abs(), 0.5 * a.abs()],
        }
    }
}

impl std::ops::Deref for LaunchSamples {
    type Target = Window<Endpoint>;

    fn deref(&self) -> &Self::Target {
        &self.window
    }
}

#[derive(Default, Clone, Debug)]
pub(crate) struct LineHistory {
    // The newest endpoint can still acquire a right limit at the same time.
    // Publish it to the shared log only when the next endpoint is accepted.
    samples: LaunchSamples,
    last: Option<Endpoint>,
    breaks: Window<f64>,
}

#[derive(Default)]
struct Corners {
    // Sensitivities reuse the forward history's interpolation stencil.
    jumps_only: bool,
    tap: bool,
    modal: bool,
    current: bool,
    line_scale: [f64; 2],
    coarse: bool,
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
        #[cfg(test)]
        if tests::BASELINE.get() {
            return self.samples.read(|s| {
                let (lo, hi) = s.split_at(s.partition_point(before));
                (lo.last().copied(), hi.first().copied().or(self.last))
            });
        }
        let (lo, hi) = self.samples.bracket(before);
        (lo, hi.or(self.last))
    }

    // Compare arrival times directly: (launch + td) - td can round below launch.
    // Integrate up to a discontinuity on its left; once that endpoint is
    // accepted, the charge-conserving jump at the same time sees its right limit.
    fn delayed(&self, time: f64, td: f64, line: Option<&Self>) -> [f64; 2] {
        self.delayed_before(time, td, line, time)
    }

    fn delayed_before(&self, time: f64, td: f64, line: Option<&Self>, cutoff: f64) -> [f64; 2] {
        // Distinct launches can round to one arrival. Approach the first
        // launch from the left and leave the last one on the right.
        let incoming = self.last.is_some_and(|s| s.time < time);
        match self.bracket(|s| s.time + td < time || (!incoming && s.time + td == time)) {
            (None, hi) => hi.map_or([0.; 2], |s| s.left),
            (_, Some(hi)) if time == hi.time + td => hi.left,
            (Some(lo), Some(hi)) => {
                let h = hi.time - lo.time;
                let u = ((time - (lo.time + td)) / h).clamp(0., 1.);
                // Repeated linear interpolation damps off-grid reflections.
                // Use the next accepted launch for a quadratic correction
                // on smooth line segments. Exclude the current solve even
                // on replay, and avoid amplifying roundoff on tiny tails.
                // Scalar taps retain their linear interpolation and LTE.
                let next = line
                    .filter(|l| hi.left == hi.right && !l.corner(hi.time + td))
                    .and_then(|_| self.bracket(|s| s.time <= hi.time).1)
                    .filter(|p| p.time < cutoff && p.time - hi.time >= h / 8.);
                std::array::from_fn(|k| {
                    let delta = hi.left[k] - lo.right[k];
                    let chord = lo.right[k] + u * delta;
                    let Some(p) = next else { return chord };
                    let span = p.time - hi.time;
                    let bend = (p.left[k] - hi.left[k]) * (h / span) - delta;
                    chord - u * (1. - u) * (h / (h + span)) * bend
                })
            }
            (Some(lo), None) => lo.right,
        }
    }
    pub fn incoming(&self, time: f64, td: f64) -> [f64; 2] {
        let wave = self.delayed(time, td, Some(self));
        [wave[1], wave[0]]
    }
    pub fn tap_value(&self, time: f64, td: f64) -> f64 {
        self.delayed(time, td, None)[0]
    }
    fn jump_arrives(&self, t: f64, td: f64) -> bool {
        let Some(first) = self.bracket(|s| s.time + td < t).1 else {
            return false;
        };
        if first.time + td != t {
            return false;
        }
        let last = self.bracket(|s| s.time + td <= t).0.unwrap();
        // A moving wave can have different outer limits even when every
        // launch is smooth. Only an actual, uncancelled jump needs a restart.
        first.left != last.right
            && (first.left != first.right
                || last.left != last.right
                || self.samples.read(|s| {
                    let start = s.partition_point(|p| p.time <= first.time);
                    s[start..]
                        .iter()
                        .take_while(|p| p.time < last.time)
                        .any(|p| p.left != p.right)
                }))
    }
    // Reordering a long sequence of flights can accumulate several times
    // the rounding error of a single sum. Retire only pending smooth copies
    // of an accepted reflection. Keep the current corner and every jump.
    fn absorb_reflection(&mut self, time: f64, td: f64) {
        let slack = (64. * f64::EPSILON * time).min(0.125 * td);
        while let Some(next) = self.next_break(time.next_down()) {
            if next <= time || next - time > slack || self.jump_arrives(next, td) {
                break;
            }
            self.breaks.prune(|&v| v <= next);
        }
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
        #[cfg(test)]
        if tests::BASELINE.get() {
            return self
                .breaks
                .read(|b| b.get(b.partition_point(|&v| v <= t)).copied());
        }
        self.breaks.bracket(|&v| v <= t).1
    }
    pub fn corner(&self, t: f64) -> bool {
        #[cfg(test)]
        if tests::BASELINE.get() {
            return self
                .breaks
                .read(|b| b.binary_search_by(|v| v.total_cmp(&t)).is_ok());
        }
        self.breaks
            .bracket(|v| v.total_cmp(&t).is_lt())
            .1
            .is_some_and(|v| v.total_cmp(&t).is_eq())
    }
    fn accept(&mut self, t: f64, wave: [f64; 2], td: f64, tol: [f64; 3], corners: Corners) {
        let [rel, _, abs] = tol;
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
        }
        let Some(last) = self.last.replace(Endpoint {
            time: t,
            left: wave,
            right: wave,
        }) else {
            return;
        };
        let previous_scale = std::mem::replace(&mut self.samples.line_scale, corners.line_scale);
        let secants = self.samples.window.append(
            last,
            |p| p.time + td < t,
            |s| {
                if corners.jumps_only {
                    return None;
                }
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
                Some((prev, it.next(), short_tail))
            },
        );
        // Estimate smooth line curvature only within one segment. Check
        // the prior knot before its arrival expires. Linear taps already
        // check upstream kinks separately.
        let smooth = secants
            .and_then(|(p, q, _)| p.zip(q))
            .filter(|(p, _)| corners.tap || !self.corner(p.time + td));
        self.breaks.prune(|&v| v < t);
        if let Some((prev, _, short_tail)) = secants {
            let h = t - last.time;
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
                let wave_scale = w
                    .abs()
                    .max(last.right[k].abs())
                    .max(prev.map_or(0., |p| p.right[k].abs()));
                let rounding = 64.
                    * f64::EPSILON
                    * wave_scale.max(corners.line_scale[k]).max(previous_scale[k]);
                // A slope reversal can be large relative to both secants
                // while moving the launched wave by less than its voltage
                // tolerance. Use the wave itself, since V and Z0*I can
                // cancel at a matched port. Taps retain their kink test.
                // Modal waves can cancel when transformed back to conductors.
                // Their individual amplitudes cannot set a terminal tolerance.
                let resolution = if corners.tap || corners.modal {
                    0.
                } else {
                    rel * wave_scale
                };
                let slope_tol = if corners.previous_strict || short_tail {
                    0.
                } else {
                    let rel = if corners.coarse { rel.max(0.5) } else { rel };
                    (abs + resolution) / h.min(span) + rel * slope.abs().max(old.abs())
                };
                // Single-stage methods can supply a linear dense interpolant.
                // Estimate smooth curvature on the preceding cells as well.
                let curvature = corners.curvature.map_or(0., |dense| {
                    let before = smooth.map_or(0., |(p, q)| {
                        let previous_h = p.time - q.time;
                        let previous_slope = (p.left[k] - q.right[k]) / previous_h;
                        (old - previous_slope).abs() / (span + previous_h)
                    });
                    2. * dense.max(before) * (h + span)
                });
                kink |= (slope - old).abs() > rounding / h.min(span) + curvature + slope_tol;
                // A ramp can stop just one step after it started. Ignore
                // curvature across that start, but treat numerical noise
                // on a plateau consistently with an exactly flat secant.
                let prior = old.abs() * span;
                let floor = resolution + if corners.coarse { abs } else { 0. };
                kink |=
                    delta.abs().min(prior) <= rounding && delta.abs().max(prior) > rounding + floor;
                let start = motion_start[k];
                moving |= (w - start).abs() > rounding + abs + rel * w.abs().max(start.abs());
            }
            // Two consecutive secants locate the change at their shared endpoint.
            // At a known corner we can also propagate the end of a ramp immediately.
            if kink && last.time + td >= t {
                self.schedule(last.time + td, false);
            }
            if moving && corners.current {
                self.schedule(t + td, false);
            }
        }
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
    pub(super) fn delays(&self) -> impl Iterator<Item = f64> + '_ {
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
    fn line_ramp(&self) -> f64 {
        let stop = self.core.channel_stop;
        let mut ramp = f64::INFINITY;
        for (_, _, source) in &self.core.sources {
            let edge = match source {
                Source::Pwl(points) | Source::RepeatingPwl(RepeatingPwl { points, .. }) => {
                    // Keep the far endpoint of a ramp spanning the stop.
                    let end = points.partition_point(|&(t, _)| t < stop);
                    let points = &points[..(end + 1).min(points.len())];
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
                    if slew == 0. {
                        continue;
                    }
                    (hi - lo) / slew
                }
                _ => source.min_edge_time_before(stop),
            };
            if edge > 0. {
                ramp = ramp.min(edge);
            }
        }
        ramp
    }

    // A disk image can restore a historical realization with a different
    // propagation bound than the one built for a fresh simulation.
    pub(crate) fn refresh_line_bound(&mut self) {
        let mut bound = self
            .core
            .delays()
            .chain(self.channels.iter().filter_map(|c| c.flight_time()))
            .fold(f64::INFINITY, f64::min);
        let cascade = self.core.tlines.iter().any(|line| line.internal);
        if cascade || !self.channels.is_empty() {
            let ramp = self.line_ramp();
            if cascade {
                // Each linear interpolation adds up to h²/4 of time variance.
                // Across 33 flights keep the rms spread below 2.3% of a ramp.
                bound = bound.min(ramp / 128.);
            }
            // Fits can have poles far above the source spectrum. For a
            // ramp use the first null of its rectangular derivative.
            let stop = self.core.channel_stop;
            let hz = self
                .analytic_sources()
                .map(|w| w.transient_bandwidth(stop))
                .chain(self.transitions.iter().map(|tr| tr.bandwidth()))
                .fold(self.device_tone_frequency().max(ramp.recip()), f64::max);
            // A discrete contact can launch a full-band step even when its
            // control is a slow ramp. Its crossing time is solution-dependent.
            let jump = self.has_discrete_switches()
                || self.core.source_jumps.first().is_some_and(|&t| t <= stop)
                || self.next_pulse_reset(0.).is_some_and(|t| t <= stop);
            for channel in self.channels.iter() {
                bound = bound.min(channel.modal_step_limit(hz, jump, self.core.tolerances[0]));
            }
        }
        if self.core.line_bound != bound {
            Arc::make_mut(&mut self.core).line_bound = bound;
        }
    }

    // For pole-free paths the chord error is bounded by h² max|u''|/8.
    // PWL and pulse ramps are affine between scheduled launch and arrival
    // corners. Their inverse slew is not a tone frequency. Resolve curved
    // forcing only while launching a wave visible before stop or receiving it.
    pub(crate) fn interpolation_step_limit(&self, time: f64) -> f64 {
        let mut delays = self.channels.iter().flat_map(|c| c.interpolation_delays());
        let Some(&first) = delays.next() else {
            return f64::INFINITY;
        };
        let rate = |t| self.analytic_sources().map(|w| w.interpolation_rate(t)).fold(0., f64::max);
        let mut fastest = 0_f64;
        let mut launch = false;
        let mut arrival = false;
        for delay in std::iter::once(first).chain(delays.copied()) {
            launch |= time + delay < self.core.channel_stop;
            if time >= delay {
                arrival = true;
                fastest = fastest.max(rate(time - delay));
            }
        }
        if launch {
            fastest = fastest.max(rate(time));
        }
        if launch || arrival {
            fastest = fastest.max(std::f64::consts::TAU * self.device_tone_frequency());
        }
        detmath::sqrt(8. * self.core.tolerances[0]) / fastest
    }

    /// Whether continuation depends on accepted delay or scattering history.
    pub fn has_delay_history(&self) -> bool {
        !self.line_history.is_empty() || !self.channels.is_empty()
    }

    // Only a grounded RC at a physical port has a scalar charge scale
    // and an independent incoming-wave error check in arrival_error.
    pub(crate) fn line_rc_rows(&self) -> BTreeSet<usize> {
        self.core
            .tlines
            .iter()
            .filter(|line| !line.internal)
            .flat_map(Line::ports)
            .filter_map(|(p, n)| circuit_components::grounded_rail(p, n))
            .map(|(pin, _)| pin.0)
            .filter(|&i| self.startup_rc(i).is_some())
            .collect()
    }
    pub(crate) fn tap_histories(&self) -> impl Iterator<Item = (&DelayTap, &LineHistory)> + Clone {
        self.core
            .delay_taps
            .iter()
            .zip(&self.line_history[self.core.tlines.len()..])
    }

    // A series of sub-tolerance launch increments can turn around and
    // return to bias between trial samples. Track each running extremum
    // until the wave has moved away from it by a full voltage tolerance.
    // Leave monotone segments to the usual curvature control.
    pub(crate) fn limit_line_excursions(&self, start: f64, mut end: f64) -> f64 {
        let [rel, _, abs] = self.core.tolerances;
        let above = |x: f64, y: f64| x - y > abs + rel * x.abs().max(y.abs());
        for (line, hist) in self.core.tlines.iter().zip(self.line_history.iter()) {
            let td = line.spec.td;
            if line.internal || end <= td {
                continue;
            }
            let next = hist.bracket(|p| p.time + td <= start).1;
            if next.is_none_or(|p| p.time + td >= end) {
                continue;
            }
            let [a, b] = [start, end].map(|t| hist.delayed_before(t, td, Some(hist), end));
            end = hist.samples.read(|samples| {
                let mut high = a.map(|v| (v, start));
                let mut low = high;
                let knots = samples
                    .iter()
                    .map(|p| (p.time + td, p.left))
                    .skip_while(|&(t, _)| t <= start)
                    .take_while(|&(t, _)| t < end);
                let mut limit = end;
                for (t, wave) in knots.chain([(end, b)]) {
                    for (k, v) in wave.into_iter().enumerate() {
                        if v > high[k].0 {
                            high[k] = (v, t);
                        } else if above(high[k].0, a[k].max(v)) {
                            limit = limit.min(high[k].1);
                        }
                        if v < low[k].0 {
                            low[k] = (v, t);
                        } else if above(a[k].min(v), low[k].0) {
                            limit = limit.min(low[k].1);
                        }
                    }
                    if limit < end {
                        break;
                    }
                }
                limit
            });
        }
        end
    }

    // Breakpoints carry discontinuities and slope changes. A smooth launch
    // can still traverse many accepted cells in one step at the receiver.
    // Sample the prescribed wave itself, including on a multistep restart.
    pub(crate) fn arrival_error(
        &self,
        start: f64,
        end: f64,
        atol: f64,
        rtol: f64,
    ) -> Option<(usize, f64)> {
        let mid = start + 0.5 * (end - start);
        if mid <= start || mid >= end {
            return None;
        }
        let fraction = (mid - start) / (end - start);
        let mut worst = None;
        let mut check = |row: Node, a: f64, b: f64, c: f64| {
            let chord = a + fraction * (c - a);
            let tol = atol + rtol * a.abs().max(c.abs());
            let score = (b - chord).abs() / tol;
            if score.is_nan() || score > worst.map_or(0., |(_, v)| v) {
                worst = Some((row.0, score));
            }
        };
        for (line, hist) in self.core.tlines.iter().zip(self.line_history.iter()) {
            let td = line.spec.td;
            // Internal loss cells share the cascade's ramp bound. Controlling
            // every microscopic reflection separately multiplies that work.
            if !line.internal && end > td {
                // Use the same accepted stencil throughout the trial. The
                // launch at start can supply a new quadratic coefficient
                // even as the trial length tends to zero.
                let [a, b, c] =
                    [start, mid, end].map(|t| hist.delayed_before(t, td, Some(hist), end));
                for i in 0..2 {
                    check(line.currents[1 - i], a[i], b[i], c[i]);
                }
            }
        }
        for (tap, hist) in self.tap_histories() {
            if end > tap.td {
                let [a, b, c] = [start, mid, end].map(|t| hist.tap_value(t, tap.td));
                check(tap.y, a, b, c);
            }
        }
        for channel in self.channels.iter() {
            channel.check_arrivals(mid, end, &mut check);
        }
        worst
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

    pub(super) fn delayed_jump_between(&self, start: f64, end: f64) -> bool {
        self.core
            .delays()
            .zip(self.line_history.iter())
            .any(|(td, h)| {
                h.next_break(start)
                    .is_some_and(|t| t < end && h.jump_arrives(t, td))
            })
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
        let taps = !self.core.delay_taps.is_empty();
        let source_corner = merged_corner || self.source_corner(t);
        let line_corner = self.core.tlines.len() > 1
            && self.line_history[..self.core.tlines.len()]
                .iter()
                .any(|h| h.corner(t))
            && !self.line_jump_arrives(t);
        let previous_arrival = self.line_history[0]
            .last
            .map(|p| p.time)
            .filter(|&time| self.is_corner(time));
        // Read dependencies from the pre-accept snapshot even when an
        // earlier line in launch order has already advanced. The accepted
        // circuit shares this slice with the previous step.
        let upstream = previous_arrival.filter(|_| taps).map(|time| {
            (
                self.line_history.clone(),
                self.workspace.lock().unwrap(),
                time,
            )
        });
        for (i, ((td, wave), hist)) in self
            .core
            .launches(x)
            .zip(Arc::make_mut(&mut self.line_history))
            .enumerate()
        {
            let line = self.core.tlines.get(i);
            let tap = line.is_none();
            let active = line.filter(|l| !l.internal);
            // Check every launch for a slope change exceeding half the
            // larger slope. At a known event also resolve weak reflections
            // superimposed on a ramp. Internal junctions mix many modes,
            // so keep the coarse threshold there even at arrivals.
            let recheck = active.is_some() && previous_arrival.is_some();
            // Scale roundoff before subtracting common mode or cancelling
            // V against Z0*I at a matched termination.
            let line_scale = line.map_or([0.; 2], |l| {
                l.ports().map(|(p, n)| {
                    let v = |x: &[f64]| voltage(x, p).abs().max(voltage(x, n).abs());
                    v(x).max(step.map_or(0., |s| v(&s.first)))
                })
            });
            // A tap can verify a launch from the next accepted secant,
            // since the solver caps its step at the smallest positive TD.
            // A known upstream kink changes the secant abruptly. Subtracting
            // curvature inferred across the preceding kink can hide this one.
            let curvature = step.and_then(|s| {
                if !tap {
                    // The preceding secants still describe smooth curvature
                    // on a BE restart after another line's arrival.
                    return Some(0.);
                }
                let index = i - self.core.tlines.len();
                let kink = upstream
                    .as_ref()
                    .is_some_and(|(history, workspace, previous)| {
                        workspace.tap_upstream[index]
                            .iter()
                            .any(|&j| history[j].corner(*previous))
                    });
                (!kink).then(|| s.curvature(self.core.delay_taps[index].a))
            });
            hist.accept(
                t,
                wave,
                td,
                self.core.tolerances,
                Corners {
                    jumps_only: false,
                    tap,
                    modal: line.is_some_and(|l| l.modal),
                    current: active.is_some() && source_corner,
                    line_scale,
                    coarse: !tap && !recheck,
                    previous_strict: tap && previous_arrival.is_some(),
                    curvature,
                },
            );
            if line_corner && !tap {
                hist.absorb_reflection(t, td);
            }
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
    fn passive_dc_line_loops_retain_their_ac_delay() -> Result<()> {
        for (cards, expected) in [
            (
                "T1 a 0 0 0 z0=50 td=250p\nL1 a 0 7.957747n\nRL a 0 50",
                (0.308624, 0.243029),
            ),
            (
                "R1 a b 0\nT1 a 0 b 0 z0=50 td=1n\nRL b 0 50",
                (0.327254, 0.237764),
            ),
            (
                "O1 a 0 b 0 lo\n.model lo LTRA(R=0 L=250n G=0 C=100p LEN=0.2)\nR1 a b 0\nRL b 0 50",
                (0.327254, 0.237764),
            ),
        ] {
            let c = crate::parse_netlist(&format!("V1 s 0 DC 1 AC 1\nRs s a 50\n{cards}"))?;
            let a = c.node("a").unwrap().0;
            let ac = c.map_ac_frequencies(&[0., 8e8], None, 1, &Backend::Auto, |p| p.x[a])?;
            let dc = if c.node("b").is_some() { 0.5 } else { 0. };
            assert!((ac[0].re - dc).abs() < 1e-12);
            assert!((ac[1].re - expected.0).abs() < 1e-6);
            assert!((ac[1].im - expected.1).abs() < 1e-6);
        }
        Ok(())
    }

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
            ("Z0=50 TD=1n m=0", "instance multiplier"),
            ("Z0=50 TD=1n m=2 m=3", "repeated Tline parameter m"),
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

    // Compare the cached head with a full partition search of the shared log.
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
    fn coincident_launches_use_the_outer_jump_limits() {
        // Adding TD rounds both launches to 2, even if only the second
        // carries a jump. There is no time to observe the middle level.
        let td = 1.;
        let second = 1_f64.next_up();
        let arrival = 1. + td;
        assert_eq!(second + td, arrival);
        for middle in [0., 1., 2.] {
            let mut h = LineHistory::default();
            for (time, value) in [(1., 0.), (1., middle), (second, middle), (second, 2.)] {
                h.accept(time, [value, 0.], td, [0.; 3], Corners::default());
            }
            assert_eq!(h.next_break(second), Some(arrival));
            assert!(h.jump_arrives(arrival, td));
            assert_eq!(h.tap_value(arrival, td), 0.);
            h.accept(arrival, [2., 0.], td, [0.; 3], Corners::default());
            assert!(h.jump_arrives(arrival, td));
            assert_eq!(h.tap_value(arrival, td), 2.);
        }
    }

    #[test]
    fn coincident_smooth_launches_do_not_restart_a_moving_wave() {
        let td = 3.;
        let middle = 1_f64.next_up();
        let last = middle.next_up();
        let arrival = 1. + td;
        assert_eq!(last + td, arrival);
        for jump in [false, true] {
            let mut h = LineHistory::default();
            let mut launch = |time, v| h.accept(time, [v, 0.], td, [0.; 3], Corners::default());
            launch(1., 0.);
            launch(middle, 1.);
            assert!(!h.jump_arrives(arrival, td));
            if jump {
                h.accept(middle, [2., 0.], td, [0.; 3], Corners::default());
            }
            h.accept(last, [3., 0.], td, [0.; 3], Corners::default());
            assert_eq!(h.jump_arrives(arrival, td), jump);
            h.accept(arrival, [3., 0.], td, [0.; 3], Corners::default());
            assert_eq!(h.jump_arrives(arrival, td), jump);
        }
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
    fn reflected_corner_keeps_the_next_jump_and_distinct_smooth_arrival() {
        let t = 1_f64;
        let td = t + 16. * f64::EPSILON;
        let later = t + 128. * f64::EPSILON;
        let mut h = LineHistory::default();
        h.accept(0., [0.; 2], td, [0.; 3], Corners::default());
        h.schedule(t + 7. * f64::EPSILON, false);
        h.accept(0., [1e-12, 0.], td, [0.; 3], Corners::default());
        h.schedule(later, false);
        h.absorb_reflection(t, td);
        h.breaks.read(|b| assert_eq!(b, [td, later]));
        assert!(h.jump_arrives(td, td));
    }

    #[test]
    fn only_a_smooth_tap_can_share_the_following_source_corner() -> Result<()> {
        let first = 1_f64;
        let second = first.next_up();
        let mut b = CircuitBuilder::new();
        let tap = b.delay_tap(first)?;
        b.current(GROUND, tap.a, Source::Pwl(vec![(0., 1.), (second, 2.)]));
        let mut c = b.build()?;
        let mut x = c.initial();
        x[tap.a.0] = 1.;
        for dc in [true, false] {
            c.initialize_lines(dc, &x);
            assert_eq!(c.next_break(0.), Some(first));
            assert_eq!(
                c.coincident_break_end(first, second),
                if dc { second } else { first }
            );
        }
        Ok(())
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

    #[test]
    fn line_interpolation_respects_nonuniform_launch_times_and_corners() {
        let mut h = LineHistory::default();
        let td = 4.;
        for t in [0., 1., 3.] {
            h.accept(
                t,
                [t * t, -t * t],
                td,
                [0.; 3],
                Corners {
                    jumps_only: true,
                    ..Default::default()
                },
            );
        }
        assert_eq!(h.incoming(4.5, td), [-0.25, 0.25]);
        assert_eq!(h.tap_value(4.5, td), 0.5);
        h.schedule(5., false);
        assert_eq!(h.incoming(4.5, td), [-0.5, 0.5]);
    }

    #[test]
    fn a_ramp_can_steepen_one_step_after_its_start() {
        let mut h = LineHistory::default();
        let td = 4.;
        for (t, w) in [(0., 0.), (1., 0.), (2., 1.), (3., 7.)] {
            h.accept(
                t,
                [w, 0.],
                td,
                [1e-4, 1e-12, 1e-6],
                Corners {
                    coarse: true,
                    curvature: Some(0.),
                    ..Default::default()
                },
            );
        }
        // A parabola through 0, 1, 7 would dip below zero on the first rise.
        assert_eq!(h.incoming(5.25, td)[1], 0.25);
        h.breaks.read(|b| assert_eq!(b, [5., 6.]));
    }

    #[test]
    fn matched_port_roundoff_and_a_real_small_ramp_are_distinct() {
        let mut h = LineHistory::default();
        let tol = [1e-4, 1e-12, 1e-6];
        for t in [0., 1.] {
            h.accept(t, [0.; 2], 4., tol, Corners::default());
        }
        // A one-ulp residual of a 1 V incident wave is numerical noise.
        // A smaller signal scale can still make that same ramp significant.
        for scale in [1., 1e-6] {
            let mut line = h.clone();
            line.accept(
                2.,
                [0., f64::EPSILON],
                4.,
                tol,
                Corners {
                    line_scale: [0., scale],
                    ..Default::default()
                },
            );
            assert_eq!(line.corner(5.), scale == 1e-6);
        }
    }
}
