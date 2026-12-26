//! Shared probe binding, transient sampling and scalar waveform operations.
pub(crate) mod edge;
use crate::devices::{resistance::Resistances, VoltageDrive};
use crate::{
    deck::{LoadedDeck, Probe},
    scaled::Scaled,
    Result,
};
use edge::fraction;
pub(crate) use edge::{arrival, Direction};
use std::borrow::Cow;
use zams_solve::{Circuit, Complex64, DenseStep, Node, Simulator, GROUND};

pub(crate) fn voltage_difference(state: &[f64], (p, n): (Node, Node)) -> f64 {
    zams_solve::voltage(state, p) - zams_solve::voltage(state, n)
}

pub(crate) fn dense_difference(step: &DenseStep, (p, n): (Node, Node), u: f64) -> f64 {
    step.node_at(p, u) - step.node_at(n, u)
}

pub(crate) fn ac_value(point: &zams_solve::AcPoint, node: Node) -> Complex64 {
    if node == GROUND {
        Complex64::default()
    } else {
        point.x[node.0]
    }
}

pub(crate) fn ac_difference(point: &zams_solve::AcPoint, (p, n): (Node, Node)) -> Complex64 {
    ac_value(point, p) - ac_value(point, n)
}

impl Probe {
    pub(crate) fn parse_list(list: &str) -> Result<Vec<Self>> {
        crate::deck::probe::list(list).map(Self::parse).collect()
    }

    // Measurements have already bound their names during elaboration.
    fn resolve(&self, circuit: &Circuit, deck: Option<&LoadedDeck>) -> Result<Node> {
        match self {
            Self::Device(_) => None,
            Self::Voltage(name) => circuit.probe_node(match deck {
                Some(d) => d.node_name(name)?,
                None => name,
            }),
            Self::Current(name) => match deck {
                Some(d) => circuit.branch(&d.current_probe_name(name)?),
                None => circuit.branch(name),
            },
        }
        .ok_or_else(|| format!("unknown probe {self}").into())
    }
}

impl LoadedDeck {
    // The solver accepts i(v.x1.vs) as well as i(x1.vs). The leading
    // "v." isn't part of the instance path when resolving literal dots.
    fn current_probe_name<'a>(&'a self, name: &'a str) -> Result<Cow<'a, str>> {
        let direct = self.element_name(name)?;
        // A real element with the full spelling takes precedence.
        if direct.eq_ignore_ascii_case(name)
            && name.get(..3).is_some_and(|s| s.eq_ignore_ascii_case("v.x"))
        {
            let path = &name[2..];
            let bound = self.element_name(path)?;
            if !bound.eq_ignore_ascii_case(path) {
                // Keep the prefix so the solver still requires a voltage source.
                return Ok(Cow::Owned(format!("v.{bound}")));
            }
        }
        Ok(Cow::Borrowed(direct))
    }

    pub fn resolve(&self, probe: &Probe, circuit: &Circuit) -> Result<Node> {
        probe.resolve(circuit, Some(self))
    }

    pub(crate) fn resolve_probes(&self, probes: &[Probe], circuit: &Circuit) -> Result<Vec<Node>> {
        probes.iter().map(|p| self.resolve(p, circuit)).collect()
    }

    pub(crate) fn resolve_pair(&self, label: &str, circuit: &Circuit) -> Result<(Node, Node)> {
        let (probe, reference) = Probe::parse_pair(label)?;
        let p = self.resolve(&probe, circuit)?;
        let n = match reference {
            Some(name) => self.resolve(&Probe::Voltage(name), circuit)?,
            None => GROUND,
        };
        Ok((p, n))
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Signal {
    pub(crate) probe: Probe,
    pub(crate) negative: Option<String>,
    pub(crate) component: Component,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Component {
    Real,
    Imaginary,
    Magnitude,
    Decibels,
    Phase,
}
impl Signal {
    fn component(kind: &str, analysis: &str) -> Option<Component> {
        match kind {
            "v" | "i" => Some(Component::Real),
            _ if analysis != "ac" => None,
            "vm" | "im" => Some(Component::Magnitude),
            "vdb" | "idb" => Some(Component::Decibels),
            "vi" | "ii" => Some(Component::Imaginary),
            "vp" | "ip" => Some(Component::Phase),
            "vr" | "ir" => Some(Component::Real),
            _ => None,
        }
    }

    pub(crate) fn supports(label: &str, analysis: &str) -> bool {
        // Control save accepts bare vectors even when named v, i or p.
        let Some((kind, args)) = label.split_once('(') else {
            return false;
        };
        if kind.eq_ignore_ascii_case("p") {
            // Only a well-formed P(device) can be skipped as an advisory
            // power request. The sampled device vector is @device[p].
            return args.strip_suffix(')').is_none_or(|device| {
                crate::deck::probe::validate_name(device.trim_matches(' '), "device").is_err()
            });
        }
        // A detached argument list, as in "V (out)", has no extension
        // name. Let parse report it instead of silently skipping it.
        kind.is_empty() || Self::component(&kind.to_ascii_lowercase(), analysis).is_some()
    }

    pub(crate) fn parse(
        s: &str,
        analysis: &str,
        node: &impl Fn(&str) -> String,
        branch: &impl Fn(&str) -> String,
    ) -> Result<Self> {
        let (kind, args) = s
            .strip_suffix(')')
            .and_then(|s| s.split_once('('))
            .ok_or_else(|| {
                format!("expected measurement probe v(node), v(node,ref) or i(branch), got {s:?}")
            })?;
        let kind = kind.to_ascii_lowercase();
        let component = Self::component(&kind, analysis)
            .ok_or_else(|| format!("unsupported measurement probe {s:?}"))?;
        let current = kind.starts_with('i');
        let (p, n) = crate::deck::probe::arguments(args, current)
            .map_err(|e| format!("invalid measurement probe {s:?}: {e}"))?;
        let probe = if current {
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
    pub(crate) fn bind_names(&mut self, deck: &LoadedDeck) -> Result<()> {
        let bind_node = |name: &mut String| -> Result<()> {
            if name.contains(['.', '%']) {
                *name = deck.node_name(name)?.to_owned();
            }
            Ok(())
        };
        match &mut self.probe {
            Probe::Device(_) => return Err("device vectors require .save".into()),
            Probe::Current(name) => *name = deck.current_probe_name(name)?.into_owned(),
            Probe::Voltage(name) => bind_node(name)?,
        }
        if let Some(n) = &mut self.negative {
            bind_node(n)?;
        }
        Ok(())
    }
    pub(crate) fn label(&self) -> String {
        if let (Probe::Voltage(p), Some(n)) = (&self.probe, &self.negative) {
            format!("v({p},{n})")
        } else {
            self.probe.to_string()
        }
    }
    pub(crate) fn display_label(&self, deck: &LoadedDeck) -> String {
        match &self.probe {
            Probe::Current(name) => format!("i({})", deck.probe_name(name)),
            Probe::Voltage(_) | Probe::Device(_) => self.label(),
        }
    }
    pub(crate) fn nodes(&self, c: &Circuit) -> Result<(Node, Node)> {
        let p = self.probe.resolve(c, None)?;
        self.with_reference(p, |name| c.probe_node(name))
    }
    pub(crate) fn builder_nodes(&self, b: &zams_solve::CircuitBuilder) -> Result<(Node, Node)> {
        let p = match &self.probe {
            Probe::Device(_) => return Err("device vectors require .save".into()),
            Probe::Voltage(s) => b.probe_node(s),
            Probe::Current(s) => b.lookup_branch(s).ok(),
        }
        .ok_or_else(|| format!("unknown probe {}", self.probe))?;
        self.with_reference(p, |name| b.probe_node(name))
    }
    // Both binders resolve the primary terminal before the reference.
    fn with_reference(
        &self,
        p: Node,
        node: impl FnOnce(&str) -> Option<Node>,
    ) -> Result<(Node, Node)> {
        let neg = match &self.negative {
            None => GROUND,
            Some(n) => node(n).ok_or_else(|| format!("unknown measurement node {n}"))?,
        };
        Ok((p, neg))
    }
    pub(crate) fn resolve(&self, c: &Circuit) -> Result<(Node, Node, Component)> {
        let (p, n) = self.nodes(c)?;
        Ok((p, n, self.component))
    }
}

// Only the waveform header needs aliases. Coordinate lookup and JSON use
// the original axis names, even when an axis is named like the sample clock.
pub(crate) fn waveform_labels(axes: &[String]) -> Vec<String> {
    let mut labels = axes.to_vec();
    if axes.iter().any(|axis| axis.eq_ignore_ascii_case("time_s")) {
        let mut reserved: std::collections::BTreeSet<_> =
            axes.iter().map(|axis| axis.to_ascii_lowercase()).collect();
        for label in &mut labels {
            if label.eq_ignore_ascii_case("time_s") {
                *label = "sweep_time_s".into();
                let mut suffix = 2;
                while !reserved.insert(label.clone()) {
                    *label = format!("sweep_time_s_{suffix}");
                    suffix += 1;
                }
            }
        }
    }
    labels.push("time_s".into());
    labels
}

fn sample_time_roundoff(time: f64) -> f64 {
    8. * f64::EPSILON * time
}

// Both the dense writer and the reference breakpoints must use the same
// multiply/add, edge snapping and final partial interval.
pub(crate) struct PrintGrid {
    start: f64,
    dt: f64,
    stop: f64,
}

impl PrintGrid {
    // Derive the first interior index from the step itself so replay and
    // restart need no separate measurement cursor.
    pub(super) fn interior(
        &self,
        step: &zams_solve::DenseStep,
        config: &zams_solve::Config,
        jumps: &[f64],
        mut sample: impl FnMut(f64) -> Result<()>,
    ) -> Result<()> {
        let mut index = (((step.start - self.start) / self.dt) as u64).max(self.first_index());
        let mut previous = None;
        loop {
            let (time, _) = self.sample(index, config, jumps);
            if time >= step.end {
                return Ok(());
            }
            if previous.is_some_and(|last| time <= last) {
                return Err("unrepresentable sample interval".into());
            }
            if time > step.start {
                sample(time)?;
            }
            previous = Some(time);
            index = index
                .checked_add(1)
                .ok_or("unrepresentable sample interval")?;
        }
    }

    pub(crate) fn new(start: f64, dt: f64, stop: f64) -> Self {
        Self { start, dt, stop }
    }

    pub(crate) fn first_index(&self) -> u64 {
        u64::from(self.start == 0.)
    }

    pub(crate) fn end(&self, config: &zams_solve::Config) -> f64 {
        config.noise_sample_time(self.stop).min(self.stop)
    }

    pub(crate) fn time(&self, index: u64, config: &zams_solve::Config, jumps: &[f64]) -> f64 {
        let time = config.noise_sample_time(self.start + self.dt * index as f64);
        // A decimal TD and index * dt can round to adjacent floats.
        let i = jumps.partition_point(|&td| td < time);
        if let Some(&td) = jumps.get(i).filter(|&&td| td <= time.next_up()) {
            td
        } else if i > 0 && jumps[i - 1] == time.next_down() {
            jumps[i - 1]
        } else {
            time
        }
    }

    pub(crate) fn sample(
        &self,
        index: u64,
        config: &zams_solve::Config,
        jumps: &[f64],
    ) -> (f64, f64) {
        let time = self.time(index, config, jumps);
        if self.stop - time <= sample_time_roundoff(self.stop) {
            (self.end(config), self.stop)
        } else {
            (time, time)
        }
    }
}

// A decimal AT, a print-grid time and delay + k * period can round to
// different floats. Point queries on either side use the settled limit.
pub(super) fn pulse_reset_sample<'a>(
    sim: &'a Simulator,
    step: &'a DenseStep,
    time: f64,
) -> Result<Option<Cow<'a, [f64]>>> {
    let tolerance = sample_time_roundoff(time);
    if time - step.start <= tolerance && sim.circuit.is_pulse_reset(step.start) {
        return Ok(Some(Cow::Borrowed(&step.first)));
    }
    if step.end - time > tolerance {
        return Ok(None);
    }
    let Some(reset) = sim.circuit.next_pulse_reset(step.start) else {
        return Ok(None);
    };
    if (reset - time).abs() > tolerance {
        return Ok(None);
    }
    if reset <= step.end {
        return Ok(Some(Cow::Borrowed(&sim.x)));
    }
    // TSTOP can round just below the reset. Project the right limit
    // without stepping past the stop or skipping another breakpoint.
    if sim.circuit.next_break(step.end) != Some(reset) {
        return Ok(None);
    }
    let state =
        sim.circuit
            .jump_with_charge(reset, &sim.x, sim.accepted_charge(), &sim.config.backend)?;
    Ok(Some(Cow::Owned(state)))
}

// A jump prints the settled right limit. In static circuits charge LTE
// cannot bound interpolation error, so project all rows together.
pub(crate) enum PrintSample<'a> {
    State(Cow<'a, [f64]>),
    Dense(&'a DenseStep, f64, f64),
}

impl<'a> PrintSample<'a> {
    pub(crate) fn at(
        sim: &'a Simulator,
        step: &'a DenseStep,
        time: f64,
        jump: bool,
        project: Option<&Resistances>,
    ) -> Result<Self> {
        if time <= step.start {
            return Err("unrepresentable sample interval".into());
        }
        if let Some(state) = pulse_reset_sample(sim, step, time)? {
            return Ok(Self::State(state));
        }
        if time == step.end && (jump || project.is_some()) {
            return Ok(Self::State(Cow::Borrowed(&sim.x)));
        }
        if let Some(resistances) = project {
            // An edge assembled from delay, cycle and width can round a few ulps
            // above index * dt. At a coincident jump publish the outgoing solution.
            if step.end - time <= sample_time_roundoff(step.end)
                && step.last != sim.x
                && sim.circuit.next_break(time) == Some(step.end)
            {
                return Ok(Self::State(Cow::Borrowed(&sim.x)));
            }

            let state = sim.circuit.jump_with_charge(
                time,
                &step.first,
                sim.accepted_charge(),
                &sim.config.backend,
            )?;
            resistances.check(time, &state)?;
            return Ok(Self::State(Cow::Owned(state)));
        }
        Ok(Self::Dense(
            step,
            (time - step.start) / (step.end - step.start),
            time,
        ))
    }

    pub(crate) fn node(&self, n: Node, drive: Option<(&VoltageDrive, &mut Vec<f64>)>) -> f64 {
        match self {
            Self::State(x) => zams_solve::voltage(x, n),
            Self::Dense(step, u, time) => match drive {
                Some((law, inputs)) => law.sample(step, *u, *time, inputs),
                None => step.node_at(n, *u),
            },
        }
    }
}

// Sample-only folds retain the f64 seeds and iteration order. Streaming
// measurements additionally track coordinates and use the last tied sample.
pub(crate) fn minimum(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(f64::INFINITY, f64::min)
}
pub(crate) fn maximum(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(f64::NEG_INFINITY, f64::max)
}
pub(crate) fn peak_to_peak(values: impl Iterator<Item = f64> + Clone) -> f64 {
    maximum(values.clone()) - minimum(values)
}

// Inclusive intersection. Keep operand order for tied signed-zero endpoints.
pub(crate) fn intersection((a, b): (f64, f64), (from, to): (f64, f64)) -> Option<(f64, f64)> {
    let (left, right) = (a.max(from), b.min(to));
    (left <= right).then_some((left, right))
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Reduction {
    Min,
    Max,
    MinAt,
    MaxAt,
    Pp,
    Avg,
    Rms,
    Integ,
}

impl Reduction {
    pub(crate) fn parse(name: &str) -> Option<Self> {
        use Reduction::*;
        [Min, Max, MinAt, MaxAt, Pp, Avg, Rms, Integ]
            .into_iter()
            .find(|op| op.name() == name)
    }
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Min => "min",
            Self::Max => "max",
            Self::MinAt => "min_at",
            Self::MaxAt => "max_at",
            Self::Pp => "pp",
            Self::Avg => "avg",
            Self::Rms => "rms",
            Self::Integ => "integ",
        }
    }
    pub(crate) fn uses_integral(self) -> bool {
        matches!(self, Self::Integ | Self::Avg | Self::Rms)
    }
}

// Measurement checkpoints and prefix keys include the original quoted keyword.
impl std::fmt::Debug for Reduction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.name().fmt(f)
    }
}

#[derive(Default)]
pub(crate) struct Window {
    pub(crate) integral: Option<WindowIntegral>,
    pub(crate) extrema: Option<Extrema>,
}

impl Window {
    pub(crate) fn record(
        &mut self,
        arc: SignalArc,
        component: Component,
        bounds: (f64, f64),
        op: Reduction,
    ) {
        let (t0, t) = (arc.t0, arc.t);
        let Some((a, b)) = intersection(bounds, (t0.min(t), t0.max(t))) else {
            return;
        };
        let Some(arc) = arc.window(a, b, component) else {
            return;
        };
        // Accumulate the clipped length and area before rounding to
        // f64, including the return legs of reversing DC sweeps.
        if op.uses_integral() {
            self.integral
                .get_or_insert_with(WindowIntegral::default)
                .add(a, b, arc, component, op == Reduction::Rms);
            return;
        }
        let bounds = if t < t0 { [b, a] } else { [a, b] };
        for time in bounds {
            if let Some(value) = arc.find(time, component) {
                let point = (value, time);
                self.extrema
                    .get_or_insert(Extrema {
                        min: point,
                        max: point,
                    })
                    .include(value, time);
            }
        }
    }
    pub(crate) fn value(&self, op: Reduction) -> Option<f64> {
        match &self.integral {
            Some(window) => window.value(op),
            None => self.extrema.map(|e| e.value(op)),
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Extrema {
    pub(crate) min: (f64, f64), // (value, coordinate)
    pub(crate) max: (f64, f64),
}

impl Extrema {
    fn include(&mut self, value: f64, coordinate: f64) {
        // ngspice-47 reports the last visit to a tied extremum in sweep order.
        if value <= self.min.0 {
            self.min = (value, coordinate);
        }
        if value >= self.max.0 {
            self.max = (value, coordinate);
        }
    }

    fn value(self, op: Reduction) -> f64 {
        match op {
            Reduction::Min => self.min.0,
            Reduction::Max => self.max.0,
            Reduction::MinAt => self.min.1,
            Reduction::MaxAt => self.max.1,
            Reduction::Pp => self.max.0 - self.min.0,
            _ => unreachable!(),
        }
    }
}

#[derive(Default)]
pub(crate) struct WindowIntegral {
    pub(crate) length: Scaled,
    pub(crate) area: Scaled,
    pub(crate) mean_bounds: Option<(f64, f64)>,
}

impl WindowIntegral {
    fn add(&mut self, a: f64, b: f64, arc: SignalArc, component: Component, squared: bool) {
        if a == b {
            return;
        }
        let length = Scaled::new(b).add(Scaled::new(-a));
        if let Some((zero, other, db)) = arc.zero_magnitude(component) {
            // FIND interpolates magnitude on this chord. Its log singularity
            // at zero is integrable, even when the window includes that end.
            let near = (a - zero).abs().min((b - zero).abs());
            let far = (a - zero).abs().max((b - zero).abs());
            let gain = 20. / std::f64::consts::LN_10;
            let peak = db + gain * (far / (other - zero).abs()).ln();
            // Mean and variance of ln(s) for s uniform on [r, 1].
            let r = near / far;
            let (mean, variance) = if r == 0. {
                (-1., 1.)
            } else {
                let h = (b - a) / far;
                if h < 1e-4 {
                    // Retain the variance of a narrow slice near unity.
                    (-h * (0.5 + h * (1. / 6. + h / 12.)), h * h * (1. + h) / 12.)
                } else {
                    let ratio = if h <= 0.5 { (-h).ln_1p() } else { r.ln() } / h;
                    (-1. - r * ratio, 1. - r * ratio * ratio)
                }
            };
            let mean = peak + gain * mean;
            self.accumulate(
                length,
                Scaled::new(if squared {
                    mean * mean + gain * gain * variance
                } else {
                    mean
                }),
            );
            return;
        }
        let (u, v) = (Scaled::new(arc.at(a)), Scaled::new(arc.at(b)));
        // In clipped coordinates the curve is u*(1-s) + v*s + k*s*(s-1).
        // Integrate it or its square before rounding back to f64. Squaring
        // even a constant trace can exceed the range of an unscaled sum.
        let k = if arc.curvature == 0. {
            Scaled::default()
        } else {
            let width = length.div(Scaled::new(arc.t - arc.t0));
            Scaled::new(arc.curvature).mul(width).mul(width)
        };
        let mean = if squared {
            let chord = u.mul(u).add(u.mul(v)).add(v.mul(v)).div(Scaled::new(3.));
            if arc.curvature == 0. {
                chord
            } else {
                chord
                    .add(k.mul(u.add(v)).div(Scaled::new(-6.)))
                    .add(k.mul(k).div(Scaled::new(30.)))
            }
        } else {
            let chord = u.add(v).mul(Scaled::new(0.5));
            if arc.curvature == 0. {
                chord
            } else {
                chord.add(k.div(Scaled::new(-6.)))
            }
        };
        self.accumulate(length, mean);
    }

    fn accumulate(&mut self, length: Scaled, mean: Scaled) {
        // Each clipped arc has positive length. The combined average is a
        // convex combination of the individual means, even on a reversing
        // sweep. Keep those bounds independent of area and length roundoff.
        let value = mean.value();
        if !value.is_nan() {
            let (lo, hi) = self.mean_bounds.get_or_insert((value, value));
            *lo = lo.min(value);
            *hi = hi.max(value);
        }
        let area = length.mul(mean);
        // Adding the initial +0 would erase a first contribution of -0.
        self.area = if self.length.mantissa == 0. {
            area
        } else {
            self.area.add(area)
        };
        self.length = self.length.add(length);
    }

    fn value(&self, op: Reduction) -> Option<f64> {
        if op == Reduction::Integ {
            return Some(self.area.value());
        }
        if self.length.mantissa == 0. {
            return None;
        }
        let mean = self.area.div(self.length);
        Some(if op == Reduction::Rms {
            let exponent = mean.exponent.div_euclid(2);
            crate::scaled::scale(mean.relative_to(2 * exponent).sqrt(), exponent)
        } else {
            let (lo, hi) = self.mean_bounds?;
            mean.value().clamp(lo, hi)
        })
    }
}
// Error-free subtraction (TwoDiff). Both parts matter when the threshold is
// close to the signal at coordinate zero.
pub(crate) fn difference(a: f64, b: f64) -> (f64, f64) {
    let hi = a - b;
    let b_virtual = a - hi;
    (hi, (a - (hi + b_virtual)) + (b_virtual - b))
}

pub(crate) fn crossing_coordinate(t0: f64, t: f64, x: f64, y: f64, level: f64) -> f64 {
    if t0 == t || y == level {
        return t;
    }
    let straddles_zero = |a: f64, b: f64| (a < 0. && b > 0.) || (b < 0. && a > 0.);
    let left = fraction(y, x, level);
    let right = fraction(x, y, level);
    if !straddles_zero(t0, t) {
        // A weight can round to zero even when its product with the
        // coordinate span is normal. Form the offset with its own exponent.
        if !left.is_normal() || !right.is_normal() {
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

#[derive(Clone, Copy)]
pub(crate) enum ArcKind {
    Ordinary,
    Dc,
}

// Allow a few rounding steps in a solved DC point. An absolute tolerance
// would erase small signals and a relative tolerance can underflow near zero.
pub(crate) fn dc_equal(value: f64, level: f64) -> bool {
    value == level
        || (value.is_finite()
            && level.is_finite()
            && value != 0.
            && level != 0.
            && value.to_bits().abs_diff(level.to_bits()) <= 4)
}

// Move by at most one turn, preserving the sign of a half-turn tie and -0.
pub(crate) fn phase_near(angle: f64, reference: f64) -> f64 {
    if angle - reference > 180. {
        angle - 360.
    } else if angle - reference < -180. {
        angle + 360.
    } else {
        angle
    }
}

/// A monotone sub-arc. In local coordinates s in [0,1], the quadratic
/// differs from its endpoint chord by curvature * s * (s - 1).
#[derive(Clone, Copy)]
pub(crate) struct SignalArc {
    pub(crate) kind: ArcKind,
    pub(crate) t0: f64,
    pub(crate) t: f64,
    pub(crate) x: f64,
    pub(crate) y: f64,
    pub(crate) defined: [bool; 2],
    pub(crate) curvature: f64,
}

impl SignalArc {
    pub(crate) fn hit(
        self,
        level: f64,
        component: Component,
        direction: Option<Direction>,
        delay: f64,
        to: f64,
    ) -> Option<(f64, f64)> {
        if !self.defined() {
            return None;
        }
        let level = self.edge_level(level)?;
        let edge = arrival(self.x, self.y, level)?;
        if direction.is_some_and(|wanted| wanted != edge) {
            return None;
        }
        let (chord, threshold) = self.crossing_chord(level, component);
        let (mut hit, mut residual) = chord.crossing(threshold);
        if hit < delay || (hit == delay && residual < 0.) {
            // TD is inclusive. Limit rounding slack to one coordinate ulp
            // and to the interpolation error scale of this step. At large
            // offsets one coordinate ulp can span the entire step.
            if self.y == level
                || hit.next_up() < delay
                || !self.contains(delay)
                || (delay - hit) - residual > f64::EPSILON * (self.t - self.t0).abs()
            {
                return None;
            }
            hit = delay;
            residual = 0.;
        }
        if hit > to || (hit == to && residual > 0.) {
            if self.y == level
                || hit.next_down() > to
                || !self.contains(to)
                || (hit - to) + residual > f64::EPSILON * (self.t - self.t0).abs()
            {
                return None;
            }
            hit = to;
            residual = 0.;
        }
        Some((hit, residual))
    }

    pub(crate) fn edge_level(self, level: f64) -> Option<f64> {
        match self.kind {
            ArcKind::Dc => {
                // Count arrival at a plateau, never departure or chatter
                // within it. Use the actual endpoint for both axes of FIND.
                if !self.x.is_finite() || !self.y.is_finite() || dc_equal(self.x, level) {
                    return None;
                }
                Some(if dc_equal(self.y, level) {
                    self.y
                } else {
                    level
                })
            }
            ArcKind::Ordinary => Some(level),
        }
    }

    pub(crate) fn defined(self) -> bool {
        self.defined == [true; 2]
    }

    /// Coordinates of the zero and nonzero endpoints, and the latter's dB value.
    fn zero_magnitude(self, component: Component) -> Option<(f64, f64, f64)> {
        if !matches!(component, Component::Decibels) {
            return None;
        }
        if self.x == f64::NEG_INFINITY && self.y.is_finite() {
            Some((self.t0, self.t, self.y))
        } else if self.y == f64::NEG_INFINITY && self.x.is_finite() {
            Some((self.t, self.t0, self.x))
        } else {
            None
        }
    }

    // At a transmission zero the dB chord is linear in magnitude relative
    // to the finite endpoint. Use that coordinate for both event timing
    // (including the sub-ulp offset) and sampling a second probe.
    pub(crate) fn crossing_chord(mut self, level: f64, component: Component) -> (Self, f64) {
        if let Some((_, _, db)) = self.zero_magnitude(component) {
            self.x = f64::from(self.x.is_finite());
            self.y = f64::from(self.y.is_finite());
            (self, 10_f64.powf((level - db) / 20.))
        } else {
            (self, level)
        }
    }

    pub(crate) fn find(self, time: f64, component: Component) -> Option<f64> {
        if !self.defined() {
            // From zero the complex chord is a positive multiple of the
            // nonzero endpoint everywhere except at the zero itself.
            return match self.defined {
                [true, false] if time != self.t => Some(self.x),
                [false, true] if time != self.t0 => Some(self.y),
                _ => None,
            };
        }
        if let Some((zero, other, db)) = self.zero_magnitude(component) {
            return Some(db + 20. * fraction(zero, other, time).log10());
        }
        Some(self.at(time))
    }

    fn window(self, a: f64, b: f64, component: Component) -> Option<Self> {
        if self.defined() {
            return Some(self);
        }
        // A zero phasor has no phase, but its one-sided limit contributes
        // over the whole chord. A window touching only the zero has no value.
        let phase = self
            .find(a, component)
            .or_else(|| self.find(b, component))?;
        Some(Self {
            x: phase,
            y: phase,
            defined: [true; 2],
            ..self
        })
    }

    pub(crate) fn contains(self, time: f64) -> bool {
        self.t0.min(self.t) <= time && time <= self.t0.max(self.t)
    }

    fn at(self, time: f64) -> f64 {
        let Self {
            t0,
            t,
            x,
            y,
            curvature,
            ..
        } = self;
        if time == t {
            return y;
        }
        if time == t0 {
            return x;
        }
        if curvature == 0. && x.is_finite() && y.is_finite() {
            // FIND AT is the inverse of WHEN with the axes exchanged.
            // Retain small residuals on large, reversing sweep chords.
            return crossing_coordinate(x, y, t0, t, time);
        }
        let s = fraction(t0, t, time);
        let chord = weighted_interpolation(x, y, fraction(t, t0, time), s);
        chord + curvature * s * (s - 1.)
    }

    pub(crate) fn slope(self, time: f64, residual: f64, component: Component) -> f64 {
        if let Some((zero, ..)) = self.zero_magnitude(component) {
            return (20. / std::f64::consts::LN_10) / ((time - zero) + residual);
        }
        let mut delta = self.y - self.x;
        if self.curvature != 0. {
            delta += self.curvature * (2. * fraction(self.t0, self.t, time) - 1.);
        }
        let span = self.t - self.t0;
        if self.curvature == 0. && (!delta.is_finite() || !span.is_finite()) {
            return Scaled::new(self.y)
                .add(Scaled::new(-self.x))
                .div(Scaled::new(self.t).add(Scaled::new(-self.t0)))
                .value();
        }
        delta / span
    }

    fn crossing(self, level: f64) -> (f64, f64) {
        let Self {
            t0,
            t,
            x,
            y,
            curvature,
            ..
        } = self;
        if t0 == t || y == level {
            return (t, 0.);
        }
        if curvature == 0. {
            let hit = crossing_coordinate(t0, t, x, y, level);
            // Recenter the chord at the rounded hit when both translations
            // are exact. The remaining offset can be smaller than one clock
            // ulp and still matter when subtracting two nearby events.
            let (a, da) = difference(t0, hit);
            let (b, db) = difference(t, hit);
            if da == 0. && db == 0. && (a != t0 || b != t) {
                let offset = crossing_coordinate(a, b, x, y, level);
                return difference(hit, -offset);
            }
            return (hit, 0.);
        }
        // Start at the flatter endpoint. With this orientation the quadratic
        // formula adds two nonnegative terms and needs no subtractive root.
        let (start, end, d) = if curvature.is_sign_positive() == (y > x) {
            (t0, t, (level - x).abs())
        } else {
            (t, t0, (level - y).abs())
        };
        let a = curvature.abs();
        let b = ((y - x).abs() - a).max(0.);
        let scale = a.max(b).max(d);
        let (a, b, d) = (a / scale, b / scale, d / scale);
        let weight = (2. * d / (b + b.mul_add(b, 4. * a * d).sqrt())).clamp(0., 1.);
        let hit = interpolate(start, end, weight);
        let residual = (end - start).mul_add(weight, start - hit);
        (hit, residual)
    }
}

#[test]
fn reduction_keywords_keep_checkpoint_spelling() {
    for name in [
        "min", "max", "min_at", "max_at", "pp", "integ", "avg", "rms",
    ] {
        let op = Reduction::parse(name).unwrap();
        assert_eq!(format!("{op:?}"), format!("{name:?}"));
    }
}
