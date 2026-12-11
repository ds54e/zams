//! Streaming measurements over transient endpoints and DC/AC sweep points.
pub(super) mod checkpoint;
use crate::{deck::Probe, Result};
use zams_solve::{Circuit, Node, GROUND};

#[derive(Debug)]
pub(super) struct Signal {
    probe: Probe,
    negative: Option<String>,
    component: Component,
}
#[derive(Clone, Copy, Debug)]
enum Component {
    Real,
    Imaginary,
    Magnitude,
    Decibels,
    Phase,
}
impl Signal {
    pub(super) fn parse(
        s: &str,
        analysis: &str,
        node: &impl Fn(&str) -> String,
        branch: &impl Fn(&str) -> String,
    ) -> Result<Self> {
        let (kind, args) = s
            .strip_suffix(')')
            .and_then(|s| s.split_once('('))
            .ok_or("expected measurement probe")?;
        let (access, component) = match kind {
            "v" | "i" => (kind, Component::Real),
            "vm" | "im" | "vdb" | "idb" | "vi" | "ii" | "vp" | "ip" | "vr" | "ir"
                if analysis == "ac" =>
            {
                (
                    &kind[..1],
                    match &kind[1..] {
                        "m" => Component::Magnitude,
                        "db" => Component::Decibels,
                        "i" => Component::Imaginary,
                        "p" => Component::Phase,
                        _ => Component::Real,
                    },
                )
            }
            _ => return Err(format!("unsupported measurement probe {s}").into()),
        };
        let (p, n) = args
            .split_once(',')
            .map_or((args, None), |(p, n)| (p, Some(n)));
        let p = p.trim();
        let n = n.map(str::trim);
        if p.is_empty()
            || n.is_some_and(|s| s.is_empty() || s.contains(','))
            || (n.is_some() && access == "i")
        {
            return Err("invalid measurement probe".into());
        }
        let probe = if access == "i" {
            Probe::Current(branch(p))
        } else {
            Probe::Voltage(node(p))
        };
        Ok(Self {
            probe,
            negative: n.map(node),
            component,
        })
    }
    pub(super) fn label(&self) -> String {
        if let (Probe::Voltage(p), Some(n)) = (&self.probe, &self.negative) {
            format!("v({p},{n})")
        } else {
            self.probe.to_string()
        }
    }
    pub(super) fn nodes(&self, c: &Circuit) -> Result<(Node, Node)> {
        let neg = match &self.negative {
            None => GROUND,
            Some(n) => c
                .probe_node(n)
                .ok_or_else(|| format!("unknown measurement node {n}"))?,
        };
        Ok((self.probe.resolve(c)?, neg))
    }
    pub(crate) fn builder_nodes(&self, b: &zams_solve::CircuitBuilder) -> Result<(Node, Node)> {
        let node = |s: &str| {
            b.probe_node(s)
                .ok_or_else(|| format!("unknown HB output node {s}"))
        };
        let p = match &self.probe {
            Probe::Voltage(s) => node(s)?,
            Probe::Current(s) => b.lookup_branch(s)?,
        };
        Ok((
            p,
            self.negative
                .as_deref()
                .map(node)
                .transpose()?
                .unwrap_or(GROUND),
        ))
    }
    fn resolve(&self, c: &Circuit) -> Result<(Node, Node, Component)> {
        let (p, n) = self.nodes(c)?;
        Ok((p, n, self.component))
    }
}
#[derive(Debug)]
pub struct Measure {
    pub name: String,
    pub analysis: String,
    kind: Kind,
}
#[derive(Debug)]
enum Kind {
    Find(Signal, f64),
    Deriv(Signal, f64),
    DerivWhen(Signal, Edge),
    Window(String, Signal, f64, f64),
    Delay(Trigger, Trigger),
    When(Edge),
}
#[derive(Debug)]
enum Trigger {
    At(f64),
    Crossing(Edge),
}
impl Trigger {
    fn probe(&self) -> Option<&Signal> {
        match self {
            Self::At(_) => None,
            Self::Crossing(e) => Some(&e.probe),
        }
    }
    fn hit(&self, t0: f64, t: f64, x: f64, y: f64, count: &mut u64) -> Option<f64> {
        match self {
            Self::At(at) => (t0.min(t) <= *at && *at <= t0.max(t)).then_some(*at),
            Self::Crossing(e) => e.hit(t0, t, x, y, count),
        }
    }
}
#[derive(Debug)]
struct Edge {
    probe: Signal,
    level: f64,
    direction: String,
    count: Option<u64>,
    delay: f64,
}
impl Edge {
    fn parse(
        parts: &[&str],
        probe: &impl Fn(&str) -> Result<Signal>,
        parse_value: &impl Fn(&str) -> Result<f64>,
    ) -> Result<Self> {
        let (p, parts) = parts.split_first().ok_or("missing crossing probe")?;
        let mut e = Self {
            probe: probe(p)?,
            level: f64::NAN,
            direction: "cross".into(),
            count: Some(1),
            delay: f64::NEG_INFINITY,
        };
        for pair in parts.chunks(2) {
            let [key, value] = pair else {
                return Err("missing crossing option value".into());
            };
            match *key {
                "val" => e.level = parse_value(value)?,
                "rise" | "fall" | "cross" => {
                    e.direction = key.to_string();
                    e.count = if *value == "last" {
                        None
                    } else {
                        Some(value.parse()?)
                    };
                }
                "td" => e.delay = parse_value(value)?,
                _ => return Err(format!("unsupported crossing option {key}").into()),
            }
        }
        if !e.level.is_finite() || e.count == Some(0) {
            return Err("invalid crossing threshold or count".into());
        }
        Ok(e)
    }
    fn hit(&self, t0: f64, t: f64, x: f64, y: f64, count: &mut u64) -> Option<f64> {
        let rise = x < self.level && y >= self.level && self.direction != "fall";
        let fall = x > self.level && y <= self.level && self.direction != "rise";
        if !rise && !fall {
            return None;
        }
        let hit = crossing_coordinate(t0, t, x, y, self.level);
        if hit < self.delay {
            return None;
        }
        *count += 1;
        self.count.is_none_or(|n| n == *count).then_some(hit)
    }
}
impl Measure {
    pub fn parse(
        s: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
        value: impl Fn(&str) -> Result<f64>,
    ) -> Result<Self> {
        let lower = s.to_ascii_lowercase();
        let w: Vec<_> = crate::front::tokens(&lower)?
            .into_iter()
            .filter(|s| *s != "=")
            .collect();
        let [analysis @ ("tran" | "dc" | "ac"), name, op, tail @ ..] = w.as_slice() else {
            return Err("expected .meas tran|dc|ac NAME operation".into());
        };
        let probe = |s: &str| Signal::parse(s, analysis, &node, &branch);
        let kind = match (*op, tail) {
            ("deriv", [p, "at", t]) => Kind::Deriv(probe(p)?, value(t)?),
            ("deriv", [p, "when", q, level, opts @ ..]) => {
                let mut fields = vec![*q, "val", *level];
                fields.extend_from_slice(opts);
                Kind::DerivWhen(probe(p)?, Edge::parse(&fields, &probe, &value)?)
            }
            ("find", [p, "at", t]) => Kind::Find(probe(p)?, value(t)?),
            (op @ ("min" | "max" | "avg" | "rms" | "integ"), [p, opts @ ..]) => {
                let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
                for pair in opts.chunks(2) {
                    match pair {
                        ["from", t] => from = value(t)?,
                        ["to", t] => to = value(t)?,
                        _ => return Err("expected FROM/TO".into()),
                    }
                }
                if from > to {
                    return Err("invalid measurement interval".into());
                }
                Kind::Window(op.into(), probe(p)?, from, to)
            }
            ("trig", parts) => {
                let i = parts
                    .iter()
                    .position(|s| *s == "targ")
                    .ok_or("missing TARG")?;
                let trigger = |parts: &[&str]| -> Result<Trigger> {
                    match parts {
                        ["at", t] => Ok(Trigger::At(value(t)?)),
                        _ => Ok(Trigger::Crossing(Edge::parse(parts, &probe, &value)?)),
                    }
                };
                Kind::Delay(trigger(&parts[..i])?, trigger(&parts[i + 1..])?)
            }
            ("when", [p, val, opts @ ..]) => {
                let mut fields = vec![*p, "val", *val];
                fields.extend_from_slice(opts);
                Kind::When(Edge::parse(&fields, &probe, &value)?)
            }
            _ => return Err(format!("unsupported .meas {s}").into()),
        };
        Ok(Self {
            name: name.to_string(),
            analysis: analysis.to_string(),
            kind,
        })
    }
    pub(crate) fn signals(&self) -> [Option<&Signal>; 2] {
        let (p, q) = match &self.kind {
            Kind::DerivWhen(p, e) => (Some(p), Some(&e.probe)),
            Kind::Find(p, _) | Kind::Deriv(p, _) | Kind::Window(_, p, _, _) => (Some(p), None),
            Kind::Delay(a, b) => (a.probe(), b.probe()),
            Kind::When(a) => (Some(&a.probe), None),
        };
        [p, q]
    }

    pub fn start(&self, c: &Circuit) -> Result<Reading<'_>> {
        let [p, q] = self.signals();
        let resolve = |probe: Option<&Signal>| {
            probe.map_or(Ok((GROUND, GROUND, Component::Real)), |p| p.resolve(c))
        };
        Ok(Reading {
            nodes: [resolve(p)?, resolve(q)?],
            accumulator: self.accumulator(),
        })
    }

    pub(crate) fn accumulator(&self) -> Accumulator<'_> {
        Accumulator {
            spec: self,
            prev: None,
            result: None,
            edges: [None; 2],
            counts: [0; 2],
            duration: 0.,
        }
    }
}
pub struct Reading<'a> {
    nodes: [(Node, Node, Component); 2],
    accumulator: Accumulator<'a>,
}
pub(crate) struct Accumulator<'a> {
    spec: &'a Measure,
    prev: Option<(f64, [f64; 2])>,
    result: Option<f64>,
    edges: [Option<f64>; 2],
    counts: [u64; 2],
    duration: f64,
}
impl Reading<'_> {
    pub fn sample(&mut self, t: f64, read: impl Fn(Node) -> f64) {
        let y = self.values(|n| (read(n), 0.));
        self.record(t, y);
    }
    pub fn values(&self, read: impl Fn(Node) -> (f64, f64)) -> [f64; 2] {
        self.nodes.map(|(p, n, c)| {
            let (a, b) = read(p);
            let (c1, d) = read(n);
            let (re, im) = (a - c1, b - d);
            match c {
                Component::Real => re,
                Component::Imaginary => im,
                Component::Magnitude => re.hypot(im),
                Component::Decibels => 20. * re.hypot(im).log10(),
                Component::Phase => im.atan2(re).to_degrees(),
            }
        })
    }
    pub fn finish(&self) -> Result<(&str, f64)> {
        self.accumulator.finish()
    }
    pub fn record(&mut self, t: f64, y: [f64; 2]) {
        self.accumulator.record(t, y);
    }
}
// The two endpoints can be finite even when their difference overflows.
fn fraction(start: f64, end: f64, at: f64) -> f64 {
    let span = end - start;
    if span.is_finite() {
        (at - start) / span
    } else {
        (0.5 * at - 0.5 * start) / (0.5 * end - 0.5 * start)
    }
}

// Error-free subtraction (TwoDiff). Both parts matter when the threshold is
// close to the signal at coordinate zero.
fn difference(a: f64, b: f64) -> (f64, f64) {
    let hi = a - b;
    let b_virtual = a - hi;
    (hi, (a - (hi + b_virtual)) + (b_virtual - b))
}

pub(crate) fn crossing_coordinate(t0: f64, t: f64, x: f64, y: f64, level: f64) -> f64 {
    if y == level {
        return t;
    }
    let straddles_zero = |a: f64, b: f64| (a < 0. && b > 0.) || (b < 0. && a > 0.);
    let left = fraction(y, x, level);
    let right = fraction(x, y, level);
    if !straddles_zero(t0, t) {
        // A weight can round to zero even when its product with the
        // coordinate span is normal. Form the offset with its own exponent.
        if !left.is_normal() || !right.is_normal() {
            use crate::scaled::Scaled;
            let (base, end, signal, other) = if right < left {
                (t0, t, x, y)
            } else {
                (t, t0, y, x)
            };
            let mut denominator = Scaled::new(other - signal);
            if !denominator.mantissa.is_finite() {
                denominator = Scaled::new(0.5 * other - 0.5 * signal);
                denominator.exponent += 1;
            }
            let offset = Scaled::new(end - base)
                .mul(Scaled::new(level - signal))
                .div(denominator);
            return (base + offset.value()).clamp(t0.min(t), t0.max(t));
        }
        return weighted_interpolation(t0, t, left, right);
    }
    // Away from cancellation, the ordinary weights preserve the distance to
    // either endpoint without scaling a small signal difference down further.
    let (u, v) = (t0 * left, t * right);
    if left.is_normal() && right.is_normal() && (u.abs() * 0.5 > v.abs() || v.abs() * 0.5 > u.abs())
    {
        return u + v;
    }

    // Solve t0*(y-level) - t*(x-level) over y-x. Scale the coordinates
    // by a power of two to keep products finite. Compute both distances to
    // the threshold before the determinant so a rounded intercept cannot
    // turn a small, nonzero crossing into zero.
    let exponent = t0.abs().max(t.abs()).to_bits() & f64::INFINITY.to_bits();
    let scale = f64::from_bits(exponent).max(f64::MIN_POSITIVE);
    let a = (t0 / scale) * 0.25;
    let b = (t / scale) * 0.25;
    if a.is_normal() && b.is_normal() {
        let magnitude = x.abs().max(y.abs());
        // Leave headroom for differences and lift small residuals before
        // multiplying by the scaled coordinates. Even unit-sized signals
        // can have a subnormal threshold at a resolvable crossing time.
        let exponent = (magnitude.to_bits() >> 52) as i32 - 1023;
        let factor = 2_f64.powi((1020 - exponent).min(1022));
        let (x, y, level) = (x * factor, y * factor, level * factor);
        let (dx, ex) = difference(x, level);
        let (dy, ey) = difference(y, level);
        let product = b * dx;
        let numerator =
            (a.mul_add(dy, -product) - b.mul_add(dx, -product)) + a.mul_add(ey, -b * ex);
        let denominator = ((y - x) * 0.25) / scale;
        let hit = if denominator.is_normal() {
            numerator / denominator
        } else {
            (numerator / (y - x) * 4.) * scale
        };
        return hit.clamp(t0.min(t), t0.max(t));
    }
    if !straddles_zero(x, y) {
        // A weight may underflow before multiplying its large coordinate.
        // For like-signed signals all three differences are representable.
        use crate::scaled::Scaled;
        let span = Scaled::new(y - x);
        let from_left = Scaled::new(t0).mul(Scaled::new(y - level)).div(span);
        let from_right = Scaled::new(t).mul(Scaled::new(level - x)).div(span);
        return from_left
            .add(from_right)
            .value()
            .clamp(t0.min(t), t0.max(t));
    }
    // At extreme scale ratios one normalized coordinate can vanish.
    // Anchor at the nearer endpoint to preserve its contribution.
    let (near_t, near_y, far_t, far_y) = if t0.abs() < t.abs() {
        (t0, x, t, y)
    } else {
        (t, y, t0, x)
    };
    let slope = far_y / far_t - near_y / far_t;
    let intercept = if slope.is_finite() {
        slope.mul_add(-near_t, near_y)
    } else {
        weighted_interpolation(x, y, fraction(t, t0, 0.), fraction(t0, t, 0.))
    }
    .clamp(x.min(y), x.max(y));
    if level == intercept {
        return 0.;
    }
    let (end, signal) = if (level > intercept) == (x > intercept) {
        (t0, x)
    } else {
        (t, y)
    };
    let slope = end / (signal - intercept);
    let offset = level - intercept;
    if slope.is_normal() && offset.is_finite() {
        (slope * offset).clamp(0_f64.min(end), 0_f64.max(end))
    } else {
        end * fraction(intercept, signal, level)
    }
}

/// Linear interpolation with exact sampled endpoints, even at very different scales.
pub(crate) fn interpolate(x: f64, y: f64, t: f64) -> f64 {
    if t <= 0. {
        x
    } else if t >= 1. {
        y
    } else {
        weighted_interpolation(x, y, 1. - t, t)
    }
}

fn weighted_interpolation(x: f64, y: f64, left: f64, right: f64) -> f64 {
    if x == y {
        return x;
    }
    // Anchor at the smaller magnitude for like signs. The difference is
    // finite and a single rounded multiply-add is monotone in the weight.
    let value = if x.is_sign_positive() != y.is_sign_positive() {
        x * left + y * right
    } else if x.abs() <= y.abs() {
        (y - x).mul_add(right, x)
    } else {
        (x - y).mul_add(left, y)
    };
    if value.is_nan() {
        value
    } else {
        value.clamp(x.min(y), x.max(y))
    }
}

impl Accumulator<'_> {
    /// Index 0 is time; indices 1 and 2 are signal extrema including the
    /// incoming endpoint. Every contributing segment must pass this test.
    pub(crate) fn may_contribute<E>(
        &self,
        mut bounds: impl FnMut(usize) -> std::result::Result<Option<(f64, f64)>, E>,
    ) -> std::result::Result<bool, E> {
        let mut overlaps =
            |index, a, b| {
                Ok(bounds(index)?
                    .is_some_and(|(lo, hi)| lo <= b && a <= hi && (index == 0 || lo < hi)))
            };
        match &self.spec.kind {
            Kind::Find(_, t) | Kind::Deriv(_, t) => overlaps(0, *t, *t),
            Kind::When(e) => overlaps(1, e.level, e.level),
            Kind::DerivWhen(_, e) => overlaps(2, e.level, e.level),
            Kind::Delay(a, b) => {
                let mut hit = |index, t: &Trigger| match t {
                    Trigger::At(t) => overlaps(0, *t, *t),
                    Trigger::Crossing(e) => overlaps(index, e.level, e.level),
                };
                Ok(hit(1, a)? || hit(2, b)?)
            }
            Kind::Window(op, _, a, b) => {
                let Some((start, end)) = bounds(0)? else {
                    return Ok(false);
                };
                if end < *a || start > *b {
                    return Ok(false);
                }
                let Some(best) = self.result.filter(|v| v.is_finite()) else {
                    return Ok(true);
                };
                if !matches!(op.as_str(), "min" | "max") {
                    return Ok(true);
                }
                let Some((lo, hi)) = bounds(1)? else {
                    return Ok(false);
                };
                // A clipped boundary uses rounded interpolation. Fully contained
                // segments use recorded endpoints, so their bounds are exact.
                Ok(start < *a || end > *b || if op == "min" { lo <= best } else { hi >= best })
            }
        }
    }

    pub fn record(&mut self, t: f64, y: [f64; 2]) {
        let (t0, x) = self.prev.replace((t, y)).unwrap_or((t, y));
        self.record_segment(t0, x, t, y);
    }

    pub(crate) fn record_segment(&mut self, t0: f64, x: [f64; 2], t: f64, y: [f64; 2]) {
        let at = |u: f64| {
            if u == t {
                y[0]
            } else if u == t0 {
                x[0]
            } else {
                weighted_interpolation(x[0], y[0], fraction(t, t0, u), fraction(t0, t, u))
            }
        };
        match &self.spec.kind {
            Kind::Deriv(_, time) => {
                if self.result.is_none() && t != t0 && t0.min(t) <= *time && *time <= t0.max(t) {
                    self.result = Some((y[0] - x[0]) / (t - t0));
                }
            }
            Kind::Find(_, time) => {
                if t0.min(t) <= *time && *time <= t0.max(t) {
                    self.result = Some(at(*time));
                }
            }
            Kind::Window(op, _, from, to) => {
                let (a, b) = (from.max(t0.min(t)), to.min(t0.max(t)));
                if a > b {
                    return;
                }
                let (u, v) = (at(a), at(b));
                let dt = if t >= t0 { b - a } else { a - b };
                let last = self.result.unwrap_or(0.);
                self.result = Some(match op.as_str() {
                    "min" => self.result.unwrap_or(u).min(u).min(v),
                    "max" => self.result.unwrap_or(u).max(u).max(v),
                    "rms" => last + dt * (u * u + u * v + v * v) / 3.,
                    _ => last + dt * (u + v) * 0.5,
                });
                self.duration += dt;
            }
            Kind::Delay(a, b) => {
                for (i, edge) in [a, b].into_iter().enumerate() {
                    if let Some(hit) = edge.hit(t0, t, x[i], y[i], &mut self.counts[i]) {
                        self.edges[i] = Some(hit);
                    }
                }
                self.result = self.edges[0].zip(self.edges[1]).map(|(a, b)| b - a);
            }
            Kind::When(e) => {
                if let Some(hit) = e.hit(t0, t, x[0], y[0], &mut self.counts[0]) {
                    self.result = Some(hit);
                }
            }
            Kind::DerivWhen(_, e) => {
                if e.hit(t0, t, x[1], y[1], &mut self.counts[1]).is_some() {
                    self.result = Some((y[0] - x[0]) / (t - t0));
                }
            }
        }
    }
    pub fn finish(&self) -> Result<(&str, f64)> {
        let mut v = self.result.unwrap_or(f64::NAN);
        if let Kind::Window(op, ..) = &self.spec.kind {
            if op == "rms" {
                v = (v / self.duration).sqrt();
            } else if op == "avg" {
                v /= self.duration;
            }
        }
        if !v.is_finite() {
            return Err(format!("measurement {} did not resolve", self.spec.name).into());
        }
        Ok((&self.spec.name, v))
    }
}

pub fn start<'a>(specs: &'a [Measure], analysis: &str, c: &Circuit) -> Result<Vec<Reading<'a>>> {
    specs
        .iter()
        .filter(|s| s.analysis == analysis)
        .map(|s| s.start(c))
        .collect()
}
pub fn report(readings: &[Reading], mut out: impl std::io::Write) -> Result<()> {
    for m in readings {
        let (name, value) = m.finish()?;
        writeln!(out, "{name} = {value:.17e}")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn when_preserves_crossings_near_the_small_endpoint() -> Result<()> {
        let when = Measure::parse("dc hit when v(a)=1", str::to_owned, str::to_owned, |s| {
            Ok(s.parse()?)
        })?;
        for (start, end) in [
            (1e20, 0.),
            (0., 1e20),
            (-1e20, 1e20),
            (1e20, -1e20),
            (-f64::MAX, f64::MAX),
        ] {
            let mut accumulator = when.accumulator();
            accumulator.record(start, [start, 0.]);
            accumulator.record(end, [end, 0.]);
            assert_eq!(accumulator.finish()?.1, 1.);
        }
        Ok(())
    }

    #[test]
    fn when_tracks_nonunit_slope_and_asymmetric_sign_crossings() {
        for (t0, t, x, y, level, expected) in [
            (-1e20, 2e20, -3e20, 6e20, 3., 1.),
            (2e20, -1e20, -6e20, 3e20, 3., -1.),
            (-1e-20, 1e308, -1e-20, 1e308, 5e-21, 5e-21),
            (-4., 2., -2., 10., 0., -3.),
            (
                -2_f64.powi(-800),
                2_f64.powi(800),
                2_f64.powi(400),
                2_f64.powi(-400),
                2_f64.powi(399),
                2_f64.powi(799),
            ),
        ] {
            assert_eq!(crossing_coordinate(t0, t, x, y, level), expected);
        }
    }

    #[test]
    fn when_retains_offset_with_unrepresentable_interpolation_weight() -> Result<()> {
        let far = 2_f64.powi(600);
        let level = 2_f64.powi(-500);
        let when = Measure::parse(
            &format!("dc hit when v(a)={level:e}"),
            str::to_owned,
            str::to_owned,
            |s| Ok(s.parse()?),
        )?;
        for endpoints in [[0., far], [far, 0.]] {
            let mut acc = when.accumulator();
            for x in endpoints {
                acc.record(x, [x, 0.]);
            }
            assert_eq!(acc.finish()?.1, level);
        }
        Ok(())
    }

    #[test]
    fn when_resolves_subnormal_thresholds_on_large_coordinate_spans() -> Result<()> {
        for (time, signal, expected) in [
            (2_f64.powi(274), 2_f64.powi(-800), 1.),
            (2_f64.powi(1022), 2., 2_f64.powi(-53)),
        ] {
            for sign in [-1., 1.] {
                let level = sign * f64::from_bits(1);
                let when = Measure::parse(
                    &format!("dc hit when v(a)={level:e}"),
                    str::to_owned,
                    str::to_owned,
                    |s| Ok(s.parse()?),
                )?;
                for direction in [-1., 1.] {
                    let mut acc = when.accumulator();
                    acc.record(-direction * time, [-direction * signal, 0.]);
                    acc.record(direction * time, [direction * signal, 0.]);
                    assert_eq!(acc.finish()?.1, sign * expected);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn when_resolves_large_opposite_coordinates_at_half_scale() -> Result<()> {
        let h = 2_f64.powi(60);
        let when = Measure::parse(
            &format!("dc hit when v(a)={}", h / 2.),
            str::to_owned,
            str::to_owned,
            |s| Ok(s.parse()?),
        )?;
        // Moving the lower signal endpoint by one moves the crossing by one
        // to within rounding, even though the level and coordinates are huge.
        for (x, expected) in [(-1., 1.), (0., 0.), (1., -1.), (-h, h / 2.)] {
            for points in [[(-h, x), (h, h)], [(h, h), (-h, x)]] {
                let mut acc = when.accumulator();
                for (time, signal) in points {
                    acc.record(time, [signal, 0.]);
                }
                assert_eq!(acc.finish()?.1, expected);
            }
        }
        Ok(())
    }

    #[test]
    fn interpolation_is_bounded_and_monotone_for_adjacent_endpoints() {
        let a = 0.1_f64;
        let b = a.next_up();
        for (x, y) in [(a, a), (a, b), (b, a)] {
            let mut prev = x;
            for i in 0..=10000 {
                let value = interpolate(x, y, f64::from(i) / 10000.);
                assert!((x.min(y)..=x.max(y)).contains(&value));
                assert!(if x <= y { value >= prev } else { value <= prev });
                prev = value;
            }
        }
    }

    #[test]
    fn dc_when_retains_crossing_sign_with_an_underflowing_weight() -> Result<()> {
        let near = 2_f64.powi(-700);
        let far = 2_f64.powi(600);
        for sign in [-1., 1.] {
            let level = sign * 2_f64.powi(-500);
            let when = Measure::parse(
                &format!("dc hit when v(a)={level:e}"),
                str::to_owned,
                str::to_owned,
                |s| Ok(s.parse()?),
            )?;
            let a = (-sign * near, 0.);
            let b = (sign * far, sign * far);
            for points in [[a, b], [b, a]] {
                let mut acc = when.accumulator();
                for (coordinate, sample) in points {
                    acc.record(coordinate, [sample, 0.]);
                }
                assert_eq!(acc.finish()?.1, level);
            }
        }
        Ok(())
    }
}
