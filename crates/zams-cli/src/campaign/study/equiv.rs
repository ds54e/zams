//! Single-probe correlation over the full declared observation window.
use std::collections::VecDeque;

#[derive(Clone, Copy)]
pub struct Trace<'a> {
    pub t: &'a [f64],
    pub v: &'a [f64],
}

#[derive(Clone, Copy)]
pub struct Limits {
    pub epsilon: f64,
    pub delta: f64,
    pub width: f64,
    pub amplitude: f64,
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Mode {
    Linear,
    RnmA,
    RnmB,
    MetricsOnly,
}

#[derive(Debug, PartialEq)]
pub struct Report {
    pub reason: &'static str,
    pub(super) invalid_cause: Option<&'static str>,
    pub time_axes_identical: bool,
    pub events: [usize; 2],
    pub covered: [bool; 2],
}

impl Report {
    pub(super) fn invalid() -> Self {
        Self {
            reason: "TUBE_USAGE_INVALID",
            invalid_cause: None,
            time_axes_identical: false,
            events: [0; 2],
            covered: [false; 2],
        }
    }

    pub fn exit(&self) -> u8 {
        match self.reason {
            "PASS" => 0,
            "TUBE_USAGE_INVALID" => 3,
            _ => 1,
        }
    }
}

impl Trace<'_> {
    fn valid(self) -> bool {
        self.t.len() >= 2
            && self.t.len() == self.v.len()
            && self.t.windows(2).all(|p| p[0] < p[1])
            && self.span().is_finite()
            && self.v.iter().all(|v| v.is_finite())
            && self.v.windows(2).all(|p| (p[1] - p[0]).is_finite())
    }

    fn end(self) -> f64 {
        self.t[self.t.len() - 1]
    }

    fn span(self) -> f64 {
        self.end() - self.t[0]
    }

    // Once the endpoint shifts agree, use the actual boundary knots.
    // Adding the shift again can sample just before the final edge.
    fn shifted_time(self, i: usize, target: Trace<'_>, shift: f64) -> f64 {
        if i == 0 {
            target.t[0]
        } else if i + 1 == self.t.len() {
            target.end()
        } else {
            self.t[i] + shift
        }
    }

    fn at(self, t: f64, steps: &[bool], left: bool) -> f64 {
        let i = self.t.partition_point(|&x| x <= t).saturating_sub(1);
        if left && self.t[i] == t && i > 0 && steps[i - 1] {
            return self.v[i - 1];
        }
        if self.t[i] == t || i + 1 == self.t.len() || steps.get(i) == Some(&true) {
            return self.v[i];
        }
        let u = (t - self.t[i]) / (self.t[i + 1] - self.t[i]);
        self.v[i] + u * (self.v[i + 1] - self.v[i])
    }

    // Measure excursions from the running extrema so gradual ramps count
    // even when each individual sample moves less than the threshold.
    fn extrema(self, steps: &[bool], threshold: f64) -> Vec<usize> {
        let mut turns = Vec::new();
        let mut rising = None;
        let (mut low, mut high) = (0, 0);
        for i in 1..self.v.len() {
            if self.v[i] <= self.v[low] {
                low = i;
            }
            if self.v[i] >= self.v[high] {
                high = i;
            }
            if low == high || self.v[high] - self.v[low] < threshold {
                continue;
            }
            let up = Some(high > low);
            // A matched analog edge inherits the same step as the held
            // signal. Intermediate samples on a resolved ramp stay linear.
            if steps[i - 1] || rising != up {
                turns.push(low.min(high));
            }
            rising = up;
            low = i;
            high = i;
        }
        // A small rebound at the end must not reduce the final pulse's prominence.
        if let Some(up) = rising {
            turns.push(if up { high } else { low });
        }
        turns
    }

    // Scan out from the peak. Track the full voltage range in a sliding
    // window so a series of small ramp steps cannot pass as a level.
    fn settled_level(self, peak: usize, base: usize, l: Limits) -> Option<usize> {
        let band = 0.01 * l.amplitude;
        let dwell = if l.width > 0. { l.width } else { l.delta };
        let (p, b) = (self.v[peak], self.v[base]);
        let index = |offset: usize| {
            if base < peak {
                peak - offset
            } else {
                peak + offset
            }
        };
        let voltage = |offset| self.v[index(offset)];
        let (mut lows, mut highs) = (VecDeque::new(), VecDeque::new());
        let mut first = 1;
        for offset in 1..peak.abs_diff(base) {
            let v = voltage(offset);
            if v <= p.min(b)
                || v >= p.max(b)
                || (p - v).abs() < l.amplitude
                || (b - v).abs() < l.amplitude
            {
                first = offset + 1;
                lows.clear();
                highs.clear();
                continue;
            }
            // Each offset enters and leaves each queue at most once.
            while lows.back().is_some_and(|&n| voltage(n) >= v) {
                lows.pop_back();
            }
            while highs.back().is_some_and(|&n| voltage(n) <= v) {
                highs.pop_back();
            }
            lows.push_back(offset);
            highs.push_back(offset);
            // Drop only through the older extreme. The rest of the window
            // may already span a settled level next to an edge sample.
            while voltage(highs[0]) - voltage(lows[0]) > band {
                let older = if lows[0] < highs[0] {
                    &mut lows
                } else {
                    &mut highs
                };
                first = older.pop_front().unwrap() + 1;
            }
            let (near, far) = (index(first), index(offset));
            let duration = (self.t[near] - self.t[far]).abs();
            if duration < dwell {
                continue;
            }
            // A slow ramp can stay in band for the full dwell. Require the
            // net slope to be at most 10% of each adjoining mean slope.
            // Compare voltage and time ratios to avoid extreme slope values.
            let drift = (self.v[near] - self.v[far]).abs();
            let has_knee = |edge: usize, turn: usize| {
                let swing = (self.v[edge] - self.v[turn]).abs();
                let span = (self.t[edge] - self.t[turn]).abs();
                drift / swing <= 0.1 * (duration / span)
            };
            if has_knee(near, peak) && has_knee(far, base) {
                return Some(near);
            }
        }
        None
    }

    // Width at half prominence for analog pulses, edge to edge for steps.
    fn pulses(self, turns: &[usize], steps: &[bool], l: Limits) -> Vec<(f64, bool, f64, f64)> {
        let mut pulses = Vec::new();
        let mut record = |i: usize, j: usize, end: usize| {
            let peak = self.v[j];
            let left = peak - self.v[i];
            let right = peak - self.v[end];
            if left.signum() != right.signum() {
                return;
            }
            let amp = left.abs().min(right.abs());
            let half = peak - left.signum() * amp * 0.5;
            let crossing = |n: usize| {
                if steps[n - 1] {
                    return self.t[n];
                }
                let f = (half - self.v[n - 1]) / (self.v[n] - self.v[n - 1]);
                self.t[n - 1] + f * (self.t[n] - self.t[n - 1])
            };
            let start = (i + 1..=j)
                .find(|&n| (peak - self.v[n]).abs() <= amp * 0.5)
                .unwrap();
            let stop = (j + 1..=end)
                .find(|&n| (peak - self.v[n]).abs() >= amp * 0.5)
                .unwrap();
            pulses.push((
                crossing(start),
                left > 0.,
                amp,
                crossing(stop) - crossing(start),
            ));
        };
        for &[i, j, end] in turns.array_windows() {
            record(i, j, end);
            // An excursion beyond a settled level can share its extremum
            // with the enclosing clock pulse. Measure it separately between
            // the nearest settled sections on either side.
            let before = self.settled_level(j, i, l);
            let after = self.settled_level(j, end, l);
            if let (Some(a), Some(b)) = (before, after) {
                record(a, j, b);
            }
        }
        pulses
    }
}

// For every source segment, project each intersecting target segment's
// feasible (source time, target time) polygon onto the source axis. Its
// projection is an interval. Their union must cover even between samples.
fn covers(a: Trace<'_>, b: Trace<'_>, l: Limits, sa: &[bool], sb: &[bool]) -> bool {
    let mut ranges = Vec::new();
    for (i, x) in a.t.windows(2).enumerate() {
        ranges.clear();
        let first =
            b.t.partition_point(|&t| t < x[0] - l.delta)
                .saturating_sub(1);
        for j in first..b.t.len() {
            let y = b.t[j];
            if y > x[1] + l.delta {
                break;
            }
            let last = j + 1 == b.t.len();
            let z = if last { y } else { b.t[j + 1] };
            let mut lo = x[0].max(y - l.delta);
            let mut hi = x[1].min(z + l.delta);
            if lo > hi {
                continue;
            }
            let v = b.v[j];
            let w = if last || sb[j] { v } else { b.v[j + 1] };
            if sa[i] && (last || sb[j]) {
                if (a.v[i] - v).abs() > l.epsilon || last && lo == hi {
                    continue;
                }
            } else {
                // Clip by the two voltage bounds at each end of the
                // moving time window and by the segment's voltage range.
                let sign = (w - v).signum();
                let slope = (w - v).abs();
                let bounds = |t: f64, u: f64| {
                    let d = (u - v) * sign;
                    [
                        u - v.min(w) + l.epsilon,
                        v.max(w) - u + l.epsilon,
                        (d + l.epsilon) * (z - y) - slope * (t - y - l.delta),
                        slope * (t - y + l.delta) - (d - l.epsilon) * (z - y),
                    ]
                };
                let p = bounds(x[0], a.v[i]);
                let q = bounds(x[1], if sa[i] { a.v[i] } else { a.v[i + 1] });
                for (s, e) in p.into_iter().zip(q) {
                    if s < 0. && e < 0. {
                        hi = f64::NEG_INFINITY;
                        break;
                    }
                    if s < 0. || e < 0. {
                        let cut = x[0] + (x[1] - x[0]) * (s / (s - e));
                        if s < 0. {
                            lo = lo.max(cut);
                        } else {
                            hi = hi.min(cut);
                        }
                    }
                }
            }
            if lo <= hi {
                ranges.push((lo, hi));
            }
        }
        ranges.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut reached = x[0];
        for &(lo, hi) in &ranges {
            if lo > reached {
                break;
            }
            reached = reached.max(hi);
            if reached >= x[1] {
                break;
            }
        }
        if reached < x[1] {
            return false;
        }
    }
    // A right-continuous step at the final timestamp has no following span.
    let t = a.t[a.t.len() - 1];
    let u = a.v[a.v.len() - 1];
    b.t.iter().enumerate().any(|(i, &s)| {
        if s > t + l.delta {
            return false;
        }
        let Some(&e) = b.t.get(i + 1) else {
            return s >= t - l.delta && (b.v[i] - u).abs() <= l.epsilon;
        };
        if sb[i] {
            return e > t - l.delta && (b.v[i] - u).abs() <= l.epsilon;
        }
        if e < t - l.delta {
            return false;
        }
        let p = b.at(s.max(t - l.delta), sb, false);
        let q = b.at(e.min(t + l.delta), sb, false);
        u >= p.min(q) - l.epsilon && u <= p.max(q) + l.epsilon
    })
}

pub fn compare(a: Trace<'_>, b: Trace<'_>, l: Limits, mode: Mode, bidirectional: bool) -> Report {
    let mut r = Report::invalid();
    r.invalid_cause = if !bidirectional {
        Some("comparison must be bidirectional")
    } else if !a.valid() || !b.valid() {
        Some("each recording needs finite voltages at two or more strictly increasing times")
    } else if ![l.epsilon, l.delta, l.width, l.amplitude]
        .iter()
        .all(|&x| x.is_finite() && x >= 0.)
    {
        Some("all comparison limits must be finite and nonnegative")
    } else if l.delta == 0. || l.delta >= 0.1 * a.span().min(b.span()) {
        Some("--delta-t must be positive and less than one tenth of each recording span")
    } else {
        None
    };
    if r.invalid_cause.is_some() {
        return r;
    }
    r.time_axes_identical = a.t == b.t;
    if mode == Mode::MetricsOnly {
        if let (Some(x), Some(y)) = (metrics(a), metrics(b)) {
            r.reason = if (x.0 - y.0).abs() <= l.delta
                && (x.1 - y.1).abs() <= l.delta
                && x.2.iter().zip(y.2).all(|(p, q)| (p - q).abs() <= l.epsilon)
            {
                "PASS"
            } else {
                "TUBE_EXCEEDED"
            };
        } else {
            r.invalid_cause =
                Some("metrics-only requires three rising mid-swing crossings and finite metrics");
        }
        return r;
    }
    // Hold the RNM side. Only a full transition within the time tolerance
    // can share its edge. Two widely spaced knots can define an entire ramp.
    let steps = |x: Trace<'_>, y: Trace<'_>, rnm: bool| {
        let mut mask = vec![rnm; x.t.len() - 1];
        if !rnm && mode != Mode::Linear {
            for (i, p) in x.v.windows(2).enumerate() {
                if p[0] == p[1] || x.t[i + 1] > x.t[i] + l.delta {
                    continue;
                }
                let t = x.t[i + 1];
                let lo = y.t.partition_point(|&s| s < t - l.delta).max(1);
                let hi = y.t.partition_point(|&s| s <= t + l.delta);
                mask[i] = (lo..hi).any(|j| {
                    y.v[j] != y.v[j - 1]
                        && (p[0] - y.v[j - 1]).abs() <= l.epsilon
                        && (p[1] - y.v[j]).abs() <= l.epsilon
                });
            }
        }
        mask
    };
    let sa = steps(a, b, mode == Mode::RnmA);
    let sb = steps(b, a, mode == Mode::RnmB);
    let ea = a.extrema(&sa, l.epsilon);
    let eb = b.extrema(&sb, l.epsilon);
    r.events = [ea.windows(2).len(), eb.windows(2).len()];
    let shift = b.t[0] - a.t[0];
    // Nondecreasing shift implies span(B) >= span(A). The reverse
    // implies equality, pinning both endpoint shifts and every shift
    // in between. Check the union of knots (affine extrema) both ways.
    let aligned = |x: Trace<'_>, y: Trace<'_>, d: f64, sx: &[bool], sy: &[bool]| {
        (0..x.t.len()).all(|i| {
            let t = x.shifted_time(i, y, d);
            let before = if i > 0 && sx[i - 1] {
                x.v[i - 1]
            } else {
                x.v[i]
            };
            (x.v[i] - y.at(t, sy, false)).abs() <= l.epsilon
                && (before - y.at(t, sy, true)).abs() <= l.epsilon
        })
    };
    // With a held signal even identical knots can disagree just before an edge.
    let ordered = if r.time_axes_identical && mode == Mode::Linear {
        a.v.iter().zip(b.v).all(|(x, y)| (x - y).abs() <= l.epsilon)
    } else {
        // A late window's endpoints can be much coarser than its span.
        // Keep the ULP finite even at the largest representable time.
        let equal_span = if shift == 0. {
            a.end() == b.end()
        } else {
            let end = a.end().abs().max(b.end().abs()).min(f64::MAX.next_down());
            ((b.end() - a.end()) - shift).abs() <= 4. * (end.next_up() - end)
        };
        shift.abs() <= l.delta
            && equal_span
            && aligned(a, b, shift, &sa, &sb)
            && aligned(b, a, -shift, &sb, &sa)
    };
    r.covered = if ordered {
        [true; 2]
    } else {
        [covers(a, b, l, &sa, &sb), covers(b, a, l, &sb, &sa)]
    };
    // A turn near epsilon can clear the threshold in just one recording.
    // Count it on both sides only if the aligned trace moves the same way
    // over that excursion and its swing also qualifies or agrees to epsilon.
    // A flat or opposite segment cannot supply a missing event.
    if ordered && r.events[0] != r.events[1] {
        let confirms = |x: Trace<'_>, turns: &[usize], y: Trace<'_>, steps: &[bool], d: f64| {
            let at = |i: usize| {
                if r.time_axes_identical {
                    y.v[i]
                } else {
                    y.at(x.shifted_time(i, y, d), steps, false)
                }
            };
            turns.array_windows().all(|&[i, j]| {
                let dx = x.v[j] - x.v[i];
                let dy = at(j) - at(i);
                dy != 0.
                    && dx.signum() == dy.signum()
                    && (dy.abs() >= l.epsilon || (dx - dy).abs() <= l.epsilon)
            })
        };
        if confirms(a, &ea, b, &sb, shift) && confirms(b, &eb, a, &sa, -shift) {
            r.events = [r.events[0].max(r.events[1]); 2];
        }
    }
    // Glitch prominence and width are independent of the voltage tube.
    // A narrower pulse inside the tube must not add two ordinary events.
    let qualified = |x: Trace<'_>, steps: &[bool]| {
        let turns = x.extrema(steps, l.amplitude);
        x.pulses(&turns, steps, l)
            .into_iter()
            .filter(|&(_, _, amp, width)| amp >= l.amplitude && width >= l.width)
            .collect::<Vec<_>>()
    };
    let pa = qualified(a, &sa);
    let pb = qualified(b, &sb);
    r.reason = if pa.len() != pb.len()
        || pa
            .iter()
            .zip(pb)
            .any(|(x, y)| x.1 != y.1 || (x.0 - y.0).abs() > l.delta)
    {
        "UNMATCHED_GLITCH"
    } else if r.events[0] != r.events[1] {
        "EVENT_COUNT_MISMATCH"
    } else if ordered {
        "PASS"
    } else if r.time_axes_identical || r.covered != [true; 2] {
        "TUBE_EXCEEDED"
    } else {
        "ORDER_VIOLATED"
    };
    r
}

// Compare frequency in period units, integrated phase fluctuations in
// seconds RMS, and harmonic power as RMS voltage. Phase-lock each cycle
// at its rising mid-swing crossing before projecting onto harmonics 1..3.
pub(super) fn metrics(x: Trace<'_>) -> Option<(f64, f64, [f64; 3])> {
    let min = x.v.iter().copied().fold(f64::INFINITY, f64::min);
    let max = x.v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mid = min * 0.5 + max * 0.5;
    let mut crossings = Vec::new();
    for (i, p) in x.v.windows(2).enumerate() {
        if p[0] < mid && p[1] >= mid {
            let frac = (mid - p[0]) / (p[1] - p[0]);
            crossings.push(x.t[i] + frac * (x.t[i + 1] - x.t[i]));
        }
    }
    if crossings.len() < 3 {
        return None;
    }
    let n = (crossings.len() - 1) as f64;
    let period = (crossings.last()? - crossings[0]) / n;
    let mut variance = 0.;
    let mut power = [0.; 3];
    for (i, p) in crossings.windows(2).enumerate() {
        if p[1] <= p[0] {
            return None;
        }
        variance += ((p[0] - crossings[0]) - i as f64 * period).powi(2) / n;
        let first = x.t.partition_point(|&t| t <= p[0]);
        let end = x.t.partition_point(|&t| t < p[1]);
        for (h, sum) in power.iter_mut().enumerate() {
            // Integrate the linear segments between crossings. Integration
            // by parts cancels the equal endpoint voltages. Each constant
            // slope contributes its voltage change times a sinc at midphase.
            let omega = std::f64::consts::TAU * (h + 1) as f64;
            let (mut re, mut im) = (0., 0.);
            let (mut phase, mut voltage) = (0., mid);
            for k in first..=end {
                let (next, v) = if k == end {
                    (omega, mid)
                } else {
                    (omega * ((x.t[k] - p[0]) / (p[1] - p[0])), x.v[k])
                };
                let half = (next - phase) * 0.5;
                let sinc = if half == 0. { 1. } else { half.sin() / half };
                let weight = (v - voltage) * sinc / omega;
                let (s, c) = (phase + half).sin_cos();
                re += weight * c;
                im += weight * s;
                (phase, voltage) = (next, v);
            }
            *sum += 2. * (re * re + im * im) / n;
        }
    }
    (variance.is_finite() && power.iter().all(|p| p.is_finite())).then_some((
        period,
        variance.sqrt(),
        power.map(f64::sqrt),
    ))
}
