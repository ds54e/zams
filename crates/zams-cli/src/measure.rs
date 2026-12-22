//! Streaming measurements over transient endpoints and DC/AC sweep points.
pub(super) mod checkpoint;
use crate::{deck::Probe, expr::Expr, scaled::Scaled, Result};
use zams_solve::{Circuit, DenseStep, Node, Quadratic, GROUND};

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) struct Signal {
    probe: Probe,
    negative: Option<String>,
    component: Component,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Component {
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

    pub(super) fn supports(label: &str, analysis: &str) -> bool {
        label.split_once('(').is_some_and(|(kind, _)| {
            Self::component(&kind.to_ascii_lowercase(), analysis).is_some()
        })
    }

    pub(super) fn parse(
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
            .ok_or_else(|| format!("unsupported measurement probe {s}"))?;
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
    pub(super) fn bind_names(&mut self, deck: &crate::deck::LoadedDeck) -> Result<()> {
        let bind_node = |name: &mut String| -> Result<()> {
            if name.contains(['.', '%']) {
                *name = deck.node_name(name)?.to_owned();
            }
            Ok(())
        };
        match &mut self.probe {
            Probe::Device(_) => return Err("device vectors require .save".into()),
            Probe::Current(name) => *name = deck.element_name(name)?.to_owned(),
            Probe::Voltage(name) => bind_node(name)?,
        }
        if let Some(n) = &mut self.negative {
            bind_node(n)?;
        }
        Ok(())
    }
    pub(super) fn label(&self) -> String {
        if let (Probe::Voltage(p), Some(n)) = (&self.probe, &self.negative) {
            format!("v({p},{n})")
        } else {
            self.probe.to_string()
        }
    }
    pub(super) fn display_label(&self, deck: &crate::deck::LoadedDeck) -> String {
        match &self.probe {
            Probe::Current(name) => format!("i({})", deck.probe_name(name)),
            Probe::Voltage(_) | Probe::Device(_) => self.label(),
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
            Probe::Device(_) => return Err("device vectors require .save".into()),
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
    Param(Expr, Vec<String>),
    Find(Signal, f64),
    FindWhen(Signal, Edge),
    Deriv(Signal, f64),
    DerivWhen(Signal, Edge),
    Window(String, Signal, f64, f64),
    Supply(Supply),
    Delay(Trigger, Trigger),
    When(Edge),
}

impl Kind {
    fn is_derivative_or_integral(&self) -> bool {
        matches!(self, Self::Deriv(..) | Self::DerivWhen(..)) || self.integral_bounds().is_some()
    }

    fn integral_bounds(&self) -> Option<(f64, f64)> {
        match self {
            Self::Window(op, _, from, to) if op == "integ" => Some((*from, *to)),
            Self::Supply(s) if !s.average => Some((s.from, s.to)),
            _ => None,
        }
    }
}

#[derive(Debug)]
struct MeasurementError {
    name: String,
    operation: String,
    reason: &'static str,
}

impl std::fmt::Display for MeasurementError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "measurement {} did not resolve ({} {})",
            self.name, self.operation, self.reason
        )
    }
}

impl std::error::Error for MeasurementError {}

#[derive(Debug)]
struct Supply {
    aperture_rail: bool,
    voltage: Option<Signal>, // None integrates delivered charge.
    current: Signal,
    average: bool,
    from: f64,
    to: f64,
}

impl Supply {
    fn clip(&self, t0: f64, t1: f64) -> Option<(f64, [f64; 2])> {
        let (left, right) = (t0.max(self.from), t1.min(self.to));
        if right < left {
            return None;
        }
        let dt = right - left;
        if dt == 0. {
            return Some((0., [0., 0.]));
        }
        Some((dt, [left, right].map(|t| (t - t0) / (t1 - t0))))
    }

    fn integral(&self, dt: f64, [a, b]: [f64; 2], signals: impl Fn(f64) -> [f64; 2]) -> f64 {
        if dt == 0. {
            return 0.;
        }
        // Work in local coordinates so quadrature points need not be
        // representable as absolute timestamps. Vpn and I are quadratic in
        // dense output and linear between recorded endpoints during replay.
        let mid = (a + b) * 0.5;
        let offset = (b - a) * 0.5 * (3_f64 / 5.).sqrt();
        let delivered = |s| {
            let [v, i] = signals(s);
            if self.voltage.is_some() {
                -v * i
            } else {
                -i
            }
        };
        dt * (5. * delivered(mid - offset) + 8. * delivered(mid) + 5. * delivered(mid + offset))
            / 18.
    }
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
    fn hit(&self, arc: SignalArc, count: &mut u64) -> Option<(f64, f64)> {
        match self {
            Self::At(at) => arc.contains(*at).then_some((*at, 0.)),
            Self::Crossing(e) => e.hit(arc, count),
        }
    }

    fn unresolved(&self, count: u64) -> String {
        match self {
            Self::At(at) => format!("AT={at} outside the sampled range"),
            Self::Crossing(e) => {
                let direction = e.direction.to_ascii_uppercase();
                let requested = e.count.map_or_else(|| "LAST".into(), |n| n.to_string());
                let td = if e.delay.is_finite() {
                    format!(" TD={}", e.delay)
                } else {
                    String::new()
                };
                let found = match count {
                    0 => "no matching crossing".into(),
                    1 => "only 1 matching crossing".into(),
                    n => format!("only {n} matching crossings"),
                };
                format!(
                    "{} VAL={} {direction}={requested}{td} had {found}",
                    e.probe.label(),
                    e.level
                )
            }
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
        clause: &str,
        parse_value: &impl Fn(&str, &str, &str) -> Result<f64>,
    ) -> Result<Self> {
        let (p, parts) = parts.split_first().ok_or("missing crossing probe")?;
        let probe = probe(p)?;
        let (mut level, mut selector, mut delay) = (None, None, None);
        for pair in parts.chunks(2) {
            let [key, value] = pair else {
                return Err("missing crossing option value".into());
            };
            match *key {
                "val" if level.is_none() => level = Some(parse_value(clause, key, value)?),
                "td" if delay.is_none() => delay = Some(parse_value(clause, key, value)?),
                "val" | "td" => return Err(format!("duplicate crossing option {key}").into()),
                "rise" | "fall" | "cross" => {
                    if selector.is_some() {
                        return Err("expected only one RISE, FALL or CROSS selector".into());
                    }
                    let count = match *value {
                        "last" => None,
                        s => {
                            let n = s
                                .parse::<std::num::NonZeroU64>()
                                .map_err(|_| "expected a positive crossing count or LAST")?;
                            Some(n.get())
                        }
                    };
                    selector = Some((*key, count));
                }
                _ => return Err(format!("unsupported crossing option {key}").into()),
            }
        }
        let level = level.ok_or("missing crossing threshold VAL")?;
        let (direction, count) = selector.unwrap_or(("cross", Some(1)));
        if !level.is_finite() {
            return Err("non-finite crossing threshold VAL".into());
        }
        if delay.is_some_and(|td| !td.is_finite()) {
            return Err("non-finite crossing TD".into());
        }
        Ok(Self {
            probe,
            level,
            direction: direction.into(),
            count,
            delay: delay.unwrap_or(f64::NEG_INFINITY),
        })
    }
    fn hit(&self, arc: SignalArc, count: &mut u64) -> Option<(f64, f64)> {
        if !arc.defined() {
            return None;
        }
        let SignalArc { x, y, .. } = arc;
        let level = arc.edge_level(self.level)?;
        let rise = x < level && y >= level && self.direction != "fall";
        let fall = x > level && y <= level && self.direction != "rise";
        if !rise && !fall {
            return None;
        }
        let (chord, threshold) = arc.crossing_chord(level, self.probe.component);
        let (mut hit, mut residual) = chord.crossing(threshold);
        if hit < self.delay || (hit == self.delay && residual < 0.) {
            // TD is inclusive. Limit rounding slack to one coordinate ulp
            // and to the interpolation error scale of this step. At large
            // offsets one coordinate ulp can span the entire step.
            if y == level
                || hit.next_up() < self.delay
                || !arc.contains(self.delay)
                || (self.delay - hit) - residual > f64::EPSILON * (arc.t - arc.t0).abs()
            {
                return None;
            }
            hit = self.delay;
            residual = 0.;
        }
        *count += 1;
        self.count
            .is_none_or(|n| n == *count)
            .then_some((hit, residual))
    }
}
impl Measure {
    fn uses_scaled_window(&self) -> bool {
        matches!(&self.kind, Kind::Window(op, ..)
            if matches!(op.as_str(), "integ" | "avg" | "rms"))
    }

    pub(super) fn default_tran_start(&mut self, start: f64) {
        if self.analysis != "tran" {
            return;
        }
        let bound = |edge: &mut Edge| edge.delay = edge.delay.max(start);
        match &mut self.kind {
            Kind::Window(_, _, from, _) | Kind::Supply(Supply { from, .. })
                if *from == f64::NEG_INFINITY =>
            {
                *from = start;
            }
            Kind::When(e) | Kind::FindWhen(_, e) | Kind::DerivWhen(_, e) => bound(e),
            Kind::Delay(a, b) => {
                for trigger in [a, b] {
                    if let Trigger::Crossing(e) = trigger {
                        bound(e);
                    }
                }
            }
            _ => {}
        }
    }

    pub fn parse(
        s: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
        value: impl Fn(&str) -> Result<f64>,
    ) -> Result<Self> {
        Self::parse_with_roles(s, node, branch, |_, _| move |_, _, s| value(s))
    }

    // Bind the normalized measurement identity once. A numeric operand is
    // identified by its clause and keyword, independent of option order.
    pub(super) fn parse_with_roles<F>(
        s: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
        bind: impl FnOnce(&str, &str) -> F,
    ) -> Result<Self>
    where
        F: Fn(&str, &str, &str) -> Result<f64>,
    {
        // Fold keywords, leaving numeric suffixes and probe arguments for
        // the caller's language and name resolution rules.
        let words: Vec<_> = crate::front::tokens(s)?
            .into_iter()
            .filter(|s| *s != "=")
            .map(|s| {
                if s.bytes().all(|b| b.is_ascii_alphabetic() || b == b'_') {
                    s.to_ascii_lowercase()
                } else {
                    s.to_owned()
                }
            })
            .collect();
        let w: Vec<_> = words.iter().map(String::as_str).collect();
        let [analysis @ ("tran" | "dc" | "ac"), name, op, tail @ ..] = w.as_slice() else {
            return Err("expected .meas tran|dc|ac NAME operation".into());
        };
        let name = name.to_ascii_lowercase();
        let value = bind(analysis, &name);
        let probe = |s: &str| Signal::parse(s, analysis, &node, &branch);
        let coordinate = |clause: &str, key: &str, s: &str| -> Result<f64> {
            let t = value(clause, key, s)?;
            if !t.is_finite() {
                return Err(format!("non-finite {} coordinate", key.to_ascii_uppercase()).into());
            }
            Ok(t)
        };
        let kind = match (*op, tail) {
            ("param", [source]) => {
                // Fold deck parameters now, leaving only references to earlier
                // measurements for the reporting pass.
                let mut names = Vec::new();
                let expr = if let Ok(x) = value("", "param", source) {
                    Expr::Number(x)
                } else {
                    let mut expr =
                        Expr::parse_with_numbers(source, None, crate::expr::measurement_scalar)?;
                    if expr.uses_time() {
                        return Err("time in measurement PARAM".into());
                    }
                    expr.bind(&mut |term| {
                        let Expr::Name(key) = term else {
                            return Err("expected scalar expression in measurement PARAM".into());
                        };
                        if let Ok(x) = value("", "param", key) {
                            return Ok(Expr::Number(x));
                        }
                        names.push(key.clone());
                        Ok(Expr::Input(names.len() - 1))
                    })?;
                    expr
                };
                Kind::Param(expr, names)
            }
            ("deriv", [p, "at", t]) => Kind::Deriv(probe(p)?, coordinate("", "at", t)?),
            (op @ ("deriv" | "find"), [p, "when", q, level, opts @ ..]) => {
                let mut fields = vec![*q, "val", *level];
                fields.extend_from_slice(opts);
                let edge = Edge::parse(&fields, &probe, "when", &value)?;
                if op == "find" {
                    Kind::FindWhen(probe(p)?, edge)
                } else {
                    Kind::DerivWhen(probe(p)?, edge)
                }
            }
            ("find", [p, "at", t]) => Kind::Find(probe(p)?, coordinate("", "at", t)?),
            (
                op @ ("min" | "max" | "pp" | "min_at" | "max_at" | "avg" | "rms" | "integ"),
                [p, opts @ ..],
            ) => {
                let (mut from, mut to) = (None, None);
                for pair in opts.chunks(2) {
                    match pair {
                        ["from", t] if from.is_none() => from = Some(coordinate("", "from", t)?),
                        ["to", t] if to.is_none() => to = Some(coordinate("", "to", t)?),
                        [key @ ("from" | "to"), _] => {
                            return Err(format!("duplicate window option {key}").into())
                        }
                        _ => return Err("expected FROM/TO".into()),
                    }
                }
                let from = from.unwrap_or(f64::NEG_INFINITY);
                let to = to.unwrap_or(f64::INFINITY);
                if from > to {
                    return Err("invalid measurement interval".into());
                }
                if let Some(args) = p
                    .strip_prefix(['p', 'P'])
                    .and_then(|s| s.strip_prefix('('))
                    .and_then(|s| s.strip_suffix(')'))
                {
                    if *analysis != "tran" || !matches!(op, "integ" | "avg") {
                        return Err("p(...) requires .meas tran integ or avg".into());
                    }
                    let (volts, amps) = args
                        .rsplit_once(',')
                        .ok_or("expected p(node[,ref],branch)")?;
                    Kind::Supply(Supply {
                        aperture_rail: false,
                        voltage: Some(probe(&format!("v({volts})"))?),
                        current: probe(&format!("i({amps})"))?,
                        average: op == "avg",
                        from,
                        to,
                    })
                } else {
                    Kind::Window(op.into(), probe(p)?, from, to)
                }
            }
            ("trig", parts) => {
                let i = parts
                    .iter()
                    .position(|s| *s == "targ")
                    .ok_or("missing TARG")?;
                let trigger = |clause: &str, parts: &[&str]| -> Result<Trigger> {
                    match parts {
                        ["at", t] => Ok(Trigger::At(coordinate(clause, "at", t)?)),
                        ["at", ..] => Err("expected AT followed by a single coordinate".into()),
                        _ => Ok(Trigger::Crossing(Edge::parse(
                            parts, &probe, clause, &value,
                        )?)),
                    }
                };
                Kind::Delay(
                    trigger("trig", &parts[..i])?,
                    trigger("targ", &parts[i + 1..])?,
                )
            }
            ("when", [p, val, opts @ ..]) => {
                let mut fields = vec![*p, "val", *val];
                fields.extend_from_slice(opts);
                Kind::When(Edge::parse(&fields, &probe, "when", &value)?)
            }
            _ => return Err(format!("unsupported .meas {s}").into()),
        };
        Ok(Self {
            name,
            analysis: analysis.to_string(),
            kind,
        })
    }
    pub(super) fn bind_names(&mut self, deck: &crate::deck::LoadedDeck) -> Result<()> {
        match &mut self.kind {
            Kind::Param(..) => Ok(()),
            Kind::DerivWhen(p, e) | Kind::FindWhen(p, e) => {
                p.bind_names(deck)?;
                e.probe.bind_names(deck)
            }
            Kind::Find(p, _) | Kind::Deriv(p, _) | Kind::Window(_, p, _, _) => p.bind_names(deck),
            Kind::Delay(a, b) => {
                for trigger in [a, b] {
                    if let Trigger::Crossing(edge) = trigger {
                        edge.probe.bind_names(deck)?;
                    }
                }
                Ok(())
            }
            Kind::When(e) => e.probe.bind_names(deck),
            Kind::Supply(s) => {
                if let Some(v) = &mut s.voltage {
                    v.bind_names(deck)?;
                }
                s.current.bind_names(deck)
            }
        }
    }
    pub(crate) fn signals(&self) -> [Option<&Signal>; 2] {
        let (p, q) = match &self.kind {
            Kind::Param(..) => (None, None),
            Kind::DerivWhen(p, e) | Kind::FindWhen(p, e) => (Some(p), Some(&e.probe)),
            Kind::Find(p, _) | Kind::Deriv(p, _) | Kind::Window(_, p, _, _) => (Some(p), None),
            Kind::Delay(a, b) => (a.probe(), b.probe()),
            Kind::When(a) => (Some(&a.probe), None),
            Kind::Supply(s) => (s.voltage.as_ref(), Some(&s.current)),
        };
        [p, q]
    }

    pub(crate) fn rail(name: &str, node: &str, reference: &str, branch: &str) -> [Self; 3] {
        [
            ("charge_c", false, false),
            ("energy_j", true, false),
            ("avg_power_w", true, true),
        ]
        .map(|(label, energy, average)| Self {
            name: format!("rail_{name}_{label}"),
            analysis: "tran".into(),
            kind: Kind::Supply(Supply {
                aperture_rail: energy && !average,
                voltage: energy.then(|| Signal {
                    probe: Probe::Voltage(node.into()),
                    negative: Some(reference.into()),
                    component: Component::Real,
                }),
                current: Signal {
                    probe: Probe::Current(branch.into()),
                    negative: None,
                    component: Component::Real,
                },
                average,
                from: f64::NEG_INFINITY,
                to: f64::INFINITY,
            }),
        })
    }

    pub fn start(&self, c: &Circuit) -> Result<Reading<'_>> {
        let [p, q] = self.signals();
        let resolve = |probe: Option<&Signal>| {
            probe.map_or(Ok((GROUND, GROUND, Component::Real)), |p| p.resolve(c))
        };
        Ok(Reading {
            nodes: [resolve(p)?, resolve(q)?],
            prev_defined: [true; 2],
            accumulator: self.accumulator(),
        })
    }

    pub(crate) fn accumulator(&self) -> Accumulator<'_> {
        Accumulator {
            spec: self,
            prev: None,
            invalid_time: None,
            result: None,
            edges: [None; 2],
            edge_residuals: [0.; 2],
            counts: [0; 2],
            duration: 0.,
            window: None,
            extrema: None,
            inputs: Vec::new(),
            output: None,
        }
    }
}
pub struct Reading<'a> {
    nodes: [(Node, Node, Component); 2],
    prev_defined: [bool; 2],
    accumulator: Accumulator<'a>,
}
pub(crate) type Sample = (f64, [f64; 2]);

// Keep step.first even at t=0. Releasing .ic can change algebraic voltages
// instantly after the clamped bias sample. At a switch or line arrival,
// the incoming endpoint precedes the settled state, even at tstop.
pub(super) fn accepted_samples<'a>(
    step: &'a DenseStep,
    sim: &'a zams_solve::Simulator,
) -> impl Iterator<Item = (f64, &'a [f64])> {
    [(step.start, &*step.first), (step.end, &*step.last)]
        .into_iter()
        .chain((!std::sync::Arc::ptr_eq(&step.last, &sim.x)).then_some((step.end, &*sim.x)))
}

// Modulated sources are zero before TD, but the solver evaluates the
// carrier at TD itself. Only a nonzero starting value introduces a jump.
pub(super) fn modulation_jumps(deck: &zams_solve::SpiceDeck) -> Result<Vec<f64>> {
    let (step, stop) = deck.tran.ok_or("missing .tran")?;
    let mut jumps = Vec::new();
    for e in deck.elements() {
        if !matches!(e.kind, 'v' | 'i') {
            continue;
        }
        // Source sweeps and explicit biases both elaborate to DC value waveform.
        let waveform = match e.args.as_slice() {
            [dc, _, rest @ ..] if dc == "dc" => rest,
            args => args,
        };
        let Some((name, params)) = waveform.split_first() else {
            continue;
        };
        if !matches!(name.as_str(), "sffm" | "am") || params.len() < 6 {
            continue;
        }
        let args = params
            .iter()
            .map(|v| crate::expr::scalar(v))
            .collect::<Result<Vec<_>>>()?;
        let td = args[5];
        if td > 0. && td <= stop {
            let wave = zams_solve::AnalyticWaveform::parse(name, &args, step, stop)?;
            if zams_solve::Source::Analytic(wave).value(td) != 0. {
                jumps.push(td);
            }
        }
    }
    jumps.sort_by(f64::total_cmp);
    jumps.dedup();
    Ok(jumps)
}

// Recover the incoming circuit state just before the source edge, including
// dependent probes and branch currents. Restore the accepted right limit so
// measuring a jump cannot perturb the trajectory or checkpoint.
pub(super) fn transient_step(
    sim: &mut zams_solve::Simulator,
    stop: f64,
    jumps: &[f64],
    readings: &mut [Reading],
    mut observe_part: impl FnMut(&zams_solve::Simulator, &DenseStep, &[Reading]) -> Result<()>,
) -> Result<(DenseStep, bool)> {
    // Save only near the next edge, allowing for the solver's endpoint snap.
    let before = jumps
        .get(jumps.partition_point(|&td| td <= sim.time))
        .filter(|&&td| td <= sim.time + 2. * sim.config.max_step)
        .map(|&td| sim.snapshot().map(|snapshot| (td, snapshot)))
        .transpose()?;
    let mut settled = sim.x.clone();
    let (mut step, _) = sim.step(stop)?;
    let landing = before.filter(|(td, _)| *td <= step.end);
    let jump = landing.is_some();
    if let Some((td, before)) = landing {
        let left = td.next_down();
        if step.start == left {
            // Another breakpoint already landed at the last representable
            // instant before TD. Hold that state over the one-ulp interval.
            step.stage.copy_from_slice(&step.first);
            step.last = step.first.clone();
        } else {
            let after = sim.snapshot()?;
            sim.restore(&before)?;
            loop {
                settled = sim.x.clone();
                let (mut part, _) = sim.step(left)?;
                if part.end == left {
                    part.end = step.end;
                    step = part;
                    break;
                }
                for reading in &mut *readings {
                    reading.sample_step(&part, sim, &settled);
                }
                observe_part(sim, &part, readings)?;
            }
            sim.restore(&after)?;
        }
    }
    for reading in readings {
        reading.sample_step(&step, sim, &settled);
    }
    Ok((step, jump))
}

// Scalar slots belong to one sweep/run. Only measurements consumed by
// PARAM need one. All reporters visit readings in declaration order.
type ScalarSlot = std::sync::Arc<std::sync::Mutex<Option<f64>>>;

pub(crate) struct Accumulator<'a> {
    spec: &'a Measure,
    prev: Option<Sample>,
    invalid_time: Option<&'static str>,
    result: Option<f64>,
    edges: [Option<f64>; 2],
    edge_residuals: [f64; 2],
    counts: [u64; 2],
    duration: f64,
    window: Option<WindowIntegral>,
    extrema: Option<Extrema>,
    inputs: Vec<ScalarSlot>,
    output: Option<ScalarSlot>,
}

#[derive(Clone, Copy)]
struct Extrema {
    min: (f64, f64), // (value, coordinate)
    max: (f64, f64),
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

    fn value(self, op: &str) -> f64 {
        match op {
            "min" => self.min.0,
            "max" => self.max.0,
            "min_at" => self.min.1,
            "max_at" => self.max.1,
            "pp" => self.max.0 - self.min.0,
            _ => unreachable!(),
        }
    }
}

#[derive(Default)]
struct WindowIntegral {
    length: Scaled,
    area: Scaled,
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
        let area = length.mul(mean);
        // Adding the initial +0 would erase a first contribution of -0.
        self.area = if self.length.mantissa == 0. {
            area
        } else {
            self.area.add(area)
        };
        self.length = self.length.add(length);
    }

    fn value(&self, op: &str) -> Option<f64> {
        if op == "integ" {
            return Some(self.area.value());
        }
        if self.length.mantissa == 0. {
            return None;
        }
        let mean = self.area.div(self.length);
        Some(if op == "rms" {
            let exponent = mean.exponent.div_euclid(2);
            crate::scaled::scale(mean.relative_to(2 * exponent).sqrt(), exponent)
        } else {
            mean.value()
        })
    }
}
impl Reading<'_> {
    pub(crate) fn probe_pairs(&self) -> impl Iterator<Item = [Node; 2]> + '_ {
        self.nodes.iter().map(|&(p, n, _)| [p, n])
    }

    /// The bridge may commit only an interior portion of a speculative step.
    pub(crate) fn sample_committed(
        &mut self,
        segment: &zams_solve::CommittedSegment,
        tick: crate::cosim::Tick,
    ) {
        if let Kind::Supply(s) = &self.accumulator.spec.kind {
            // Clip and subtract on the bridge's 64.64 clock before rounding to
            // seconds. Adjacent fractional seals can share an f64 timestamp.
            use zams_api::PhysTime;
            let boundary = |t: f64| {
                PhysTime::from_sec(t.max(0.), tick.seconds()).unwrap_or(PhysTime(u128::MAX))
            };
            let a = segment.start.max(boundary(s.from));
            let b = segment.end.min(boundary(s.to));
            if a <= b && s.to >= 0. {
                self.dense_supply(
                    s,
                    segment.step,
                    b.diff_sec(a, tick.seconds()),
                    [a, b].map(|t| segment.fraction(t)),
                );
            }
            return;
        }
        let times = [segment.start, segment.end];
        self.sample_dense(
            segment.step,
            times.map(|at| segment.fraction(at)),
            times.map(|at| tick.measure_seconds(at)),
        );
        if let Some(right) = segment.right_limit {
            self.sample(tick.measure_seconds(segment.end), |n| {
                zams_solve::voltage(right, n)
            });
        }
    }

    fn curves(&self, step: &DenseStep) -> [Quadratic; 2] {
        self.nodes.map(|(p, n, _)| {
            let [first, stage, last] =
                [0., step.middle, 1.].map(|u| step.node_at(p, u) - step.node_at(n, u));
            Quadratic::through(first, stage, last, step.middle)
        })
    }

    pub(crate) fn aperture_energy(
        &self,
        segment: &zams_solve::CommittedSegment,
        tick: crate::cosim::Tick,
        window: [zams_api::PhysTime; 2],
    ) -> Option<f64> {
        let Kind::Supply(s) = &self.accumulator.spec.kind else {
            return None;
        };
        let (a, b) = (segment.start.max(window[0]), segment.end.min(window[1]));
        if !s.aperture_rail || a >= b {
            return None;
        }
        let curves = self.curves(segment.step);
        Some(s.integral(
            b.diff_sec(a, tick.seconds()),
            [a, b].map(|t| segment.fraction(t)),
            |u| curves.map(|q| q.at(u)),
        ))
    }

    fn dense_supply(&mut self, s: &Supply, step: &DenseStep, dt: f64, bounds: [f64; 2]) {
        let curves = self.curves(step);
        self.accumulator
            .add_supply(s.integral(dt, bounds, |u| curves.map(|q| q.at(u))), dt);
    }

    fn sample_dense(&mut self, step: &DenseStep, [u0, u1]: [f64; 2], [t0, t1]: [f64; 2]) {
        if !self.accumulator.valid_interval(t0, t1) {
            return;
        }
        let nodes = self.nodes;
        let signals = |u| nodes.map(|(p, n, _)| step.node_at(p, u) - step.node_at(n, u));
        if let Kind::Supply(s) = &self.accumulator.spec.kind {
            if let Some((dt, bounds)) = s.clip(t0, t1) {
                self.dense_supply(s, step, dt, bounds.map(|f| interpolate(u0, u1, f)));
            }
            self.accumulator.prev = Some((t1, signals(u1)));
            return;
        }
        let start = signals(u0);
        let curves = self.curves(step);
        let acc = &mut self.accumulator;
        if u0 > 0.
            && acc.prev.is_some_and(|(t, _)| t == t0)
            && matches!(
                acc.spec.kind,
                Kind::Deriv(..) | Kind::Find(..) | Kind::Window(..)
            )
        {
            // Hand off the interpolant. Only crossing measurements count the
            // instantaneous change between the old and new values at the seal.
            acc.prev = Some((t0, start));
        } else if acc.prev != Some((t0, start)) {
            acc.record(t0, start);
        }
        if u0 == u1 {
            acc.record(t1, start);
            return;
        }
        // Split on extrema of either differential probe (TRIG and TARG
        // can refer to different signals). Each resulting arc is monotone.
        let mut cuts = curves.map(|q| {
            let v = -0.5 * q.b / q.a;
            if u0 < v && v < u1 {
                v
            } else {
                u1
            }
        });
        cuts.sort_by(f64::total_cmp);
        let (mut u, mut t, mut x) = (u0, t0, start);
        for end in [cuts[0], cuts[1], u1] {
            if end <= u {
                continue;
            }
            let time = interpolate(t0, t1, (end - u0) / (u1 - u0));
            let y = if end == u1 {
                signals(end)
            } else {
                curves.map(|q| q.at(end))
            };
            let arcs = std::array::from_fn(|i| SignalArc {
                kind: ArcKind::Ordinary,
                t0: t,
                t: time,
                x: x[i],
                y: y[i],
                defined: [true; 2],
                curvature: curves[i].a * (end - u).powi(2),
            });
            acc.record_arcs(arcs);
            acc.prev = Some((time, y));
            (u, t, x) = (end, time, y);
        }
    }

    pub(crate) fn sample_seal(
        &mut self,
        bridge: &zams_solve::AnalogSolverBridge,
        group: usize,
        at: zams_api::PhysTime,
        time: f64,
    ) -> Result<()> {
        let mut values = [0.; 2];
        // Transient measurements use real-valued node and branch differences.
        for (value, (p, n, _)) in values.iter_mut().zip(self.nodes) {
            *value =
                bridge.group_voltage_at(group, at, p)? - bridge.group_voltage_at(group, at, n)?;
        }
        if matches!(self.accumulator.spec.kind, Kind::Supply(_)) {
            // Sealed endpoint samples carry no area, including post-event jumps.
            self.accumulator.prev = Some((time, values));
        } else {
            self.record(time, values);
        }
        Ok(())
    }

    fn sample_step(&mut self, step: &DenseStep, sim: &zams_solve::Simulator, settled: &[f64]) {
        if matches!(self.accumulator.spec.kind, Kind::Supply(_)) {
            self.sample_dense(step, [0., 1.], [step.start, step.end]);
            return;
        }
        if sim.config.method == zams_solve::Method::SpiceTrap
            && matches!(&self.accumulator.spec.kind, Kind::Window(op, signal, ..)
                if matches!(op.as_str(), "integ" | "avg") && matches!(signal.probe, Probe::Current(_)))
        {
            // A switch spike is already present in the settled state before
            // stepping. Integrate that restart as h * I_end (backward Euler).
            // A PWL slope change projects a new current only in step.first,
            // which starts the outgoing chord even for a clipped window.
            let first = self.values(|n| zams_solve::voltage(&step.first, n));
            let last = self.values(|n| zams_solve::voltage(&step.last, n));
            let jumped = step.method == zams_solve::Method::BackwardEuler
                && self.accumulator.prev.is_some_and(|(t, v)| {
                    t == step.start
                        && v != first
                        && v != self.values(|n| zams_solve::voltage(settled, n))
                });
            let left = if jumped { last } else { first };
            self.record(step.start, left);
            self.record(step.end, last);
            return;
        }
        for (time, state) in accepted_samples(step, sim) {
            let values = self.values(|n| zams_solve::voltage(state, n));
            if self.accumulator.prev != Some((time, values)) {
                self.record(time, values);
            }
        }
    }
    pub fn sample(&mut self, t: f64, read: impl Fn(Node) -> f64) {
        self.record(t, self.values(read));
    }
    fn values(&self, read: impl Fn(Node) -> f64) -> [f64; 2] {
        self.nodes.map(|(p, n, _)| read(p) - read(n))
    }
    pub fn ac_values(&self, read: impl Fn(Node) -> (f64, f64)) -> [Option<f64>; 2] {
        self.nodes.map(|(p, n, c)| {
            let (a, b) = read(p);
            let (c1, d) = read(n);
            let (re, im) = (a - c1, b - d);
            Some(match c {
                Component::Real => re,
                Component::Imaginary => im,
                Component::Magnitude => re.hypot(im),
                Component::Decibels => 20. * re.hypot(im).log10(),
                Component::Phase if re == 0. && im == 0. => return None,
                Component::Phase => im.atan2(re).to_degrees(),
            })
        })
    }
    pub fn record_ac(&mut self, t: f64, values: [Option<f64>; 2]) {
        let defined = values.map(|v| v.is_some());
        let sample = (t, values.map(|v| v.unwrap_or(f64::NAN)));
        let acc = &mut self.accumulator;
        let previous = acc.prev.unwrap_or(sample);
        let left = if acc.prev.is_some() {
            self.prev_defined
        } else {
            defined
        };
        acc.record_linear(previous, sample, left, defined);
        self.prev_defined = defined;
    }
    pub(crate) fn name(&self) -> &str {
        &self.accumulator.spec.name
    }
    pub fn value(&self) -> Option<f64> {
        self.accumulator.value()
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
enum ArcKind {
    Ordinary,
    Dc,
    // The chord uses a local unwrapped angle. Keep the sampled end for FIND.
    Phase { sampled_end: f64 },
}

// Allow a few rounding steps in a solved DC point. An absolute tolerance
// would erase small signals and a relative tolerance can underflow near zero.
fn dc_equal(value: f64, level: f64) -> bool {
    value == level
        || (value.is_finite()
            && level.is_finite()
            && value != 0.
            && level != 0.
            && value.to_bits().abs_diff(level.to_bits()) <= 4)
}

// Move by at most one turn, preserving the sign of a half-turn tie and -0.
fn phase_near(angle: f64, reference: f64) -> f64 {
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
struct SignalArc {
    kind: ArcKind,
    t0: f64,
    t: f64,
    x: f64,
    y: f64,
    defined: [bool; 2],
    curvature: f64,
}

impl SignalArc {
    fn edge_level(self, level: f64) -> Option<f64> {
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
            ArcKind::Phase { .. } => {
                let principal = phase_near(level % 360., 0.);
                Some(phase_near(principal, self.x.midpoint(self.y)))
            }
            ArcKind::Ordinary => Some(level),
        }
    }

    fn defined(self) -> bool {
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
    fn crossing_chord(mut self, level: f64, component: Component) -> (Self, f64) {
        if let Some((_, _, db)) = self.zero_magnitude(component) {
            self.x = f64::from(self.x.is_finite());
            self.y = f64::from(self.y.is_finite());
            (self, 10_f64.powf((level - db) / 20.))
        } else {
            (self, level)
        }
    }

    fn find(self, time: f64, component: Component) -> Option<f64> {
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
        Some(self.endpoint(time))
    }

    // Interpolate on the short arc, then report the principal phase. At
    // the recorded endpoint preserve the sample's sign at the branch cut.
    fn endpoint(self, time: f64) -> f64 {
        match self.kind {
            ArcKind::Phase { sampled_end } if time == self.t => sampled_end,
            ArcKind::Phase { .. } => phase_near(self.at(time), 0.),
            _ => self.at(time),
        }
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

    fn contains(self, time: f64) -> bool {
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

    fn slope(self, time: f64, residual: f64, component: Component) -> f64 {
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

impl Accumulator<'_> {
    // A computed pulse corner or AC grid point and the parsed AT coordinate
    // can round to adjacent floats. Keep reversing DC sweeps exact.
    fn deriv_at_bounds(&self, at: f64) -> (f64, f64) {
        if self.spec.analysis == "dc" {
            (at, at)
        } else {
            (at.next_down(), at.next_up())
        }
    }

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
            Kind::Param(..) => Ok(false),
            Kind::Supply(s) => overlaps(0, s.from, s.to),
            Kind::Find(_, t) => overlaps(0, *t, *t),
            Kind::Deriv(_, t) => {
                let (lo, hi) = self.deriv_at_bounds(*t);
                overlaps(0, lo, hi)
            }
            Kind::When(e) => overlaps(1, e.level, e.level),
            Kind::DerivWhen(_, e) => {
                // A jump at the selected crossing can start the next block,
                // even if its trigger is flat throughout that block.
                if let Some(hit) = self.edges[0] {
                    if overlaps(0, hit, hit)? {
                        return Ok(true);
                    }
                }
                overlaps(2, e.level, e.level)
            }
            Kind::FindWhen(_, e) => overlaps(2, e.level, e.level),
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
                let Some(extrema) = self.extrema else {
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
                Ok(start < *a
                    || end > *b
                    || if op == "min" {
                        lo <= extrema.min.0
                    } else {
                        hi >= extrema.max.0
                    })
            }
        }
    }

    pub fn record(&mut self, t: f64, y: [f64; 2]) {
        let sample = (t, y);
        self.record_segment(self.prev.unwrap_or(sample), sample);
    }

    // Equal times with different values represent an instantaneous crossing.
    pub(crate) fn record_segment(&mut self, previous: Sample, sample: Sample) {
        self.record_linear(previous, sample, [true; 2], [true; 2]);
    }

    fn record_linear(
        &mut self,
        (t0, x): Sample,
        (t, y): Sample,
        left: [bool; 2],
        right: [bool; 2],
    ) {
        let signals = self.spec.signals();
        let mut next = y;
        self.record_arcs(std::array::from_fn(|i| {
            let mut arc = SignalArc {
                kind: ArcKind::Ordinary,
                t0,
                t,
                x: x[i],
                y: y[i],
                defined: [left[i], right[i]],
                curvature: 0.,
            };
            if self.spec.analysis == "dc" {
                arc.kind = ArcKind::Dc;
            } else if arc.defined() && signals[i].is_some_and(|s| s.component == Component::Phase) {
                arc.kind = ArcKind::Phase { sampled_end: arc.y };
                if self.spec.uses_scaled_window() {
                    // Carry the same phase branch across successive chords.
                    // A zero phasor breaks the chain and starts a fresh turn.
                    let turns = (arc.x / 360.).trunc();
                    arc.y = phase_near(arc.y + turns * 360., arc.x);
                    next[i] = arc.y;
                } else {
                    arc.y = phase_near(arc.y, arc.x);
                }
            }
            arc
        }));
        self.prev = Some((t, next));
    }

    // Equal timestamps are valid jump limits. A backward transient step
    // would double count area, but a reversing DC sweep is intentional.
    fn valid_interval(&mut self, t0: f64, t: f64) -> bool {
        if self.invalid_time.is_some() {
            return false;
        }
        let finite = t0.is_finite() && t.is_finite();
        if finite
            && (self.spec.analysis != "tran"
                || (t >= t0 && self.prev.is_none_or(|(prev, _)| t0 >= prev)))
        {
            return true;
        }
        if self.spec.kind.is_derivative_or_integral() || matches!(self.spec.kind, Kind::Window(..))
        {
            self.invalid_time = Some(if finite {
                "encountered decreasing transient timestamps"
            } else {
                "encountered a non-finite coordinate"
            });
        }
        self.invalid_time.is_none()
    }

    fn record_arcs(&mut self, arcs: [SignalArc; 2]) {
        let arc = arcs[0];
        let SignalArc { t0, t, x, y, .. } = arc;
        if !self.valid_interval(t0, t) {
            return;
        }
        match &self.spec.kind {
            Kind::Param(..) => (),
            Kind::Supply(s) => {
                if let Some((dt, bounds)) = s.clip(t0, t) {
                    self.add_supply(
                        s.integral(dt, bounds, |f| arcs.map(|arc| interpolate(arc.x, arc.y, f))),
                        dt,
                    );
                }
            }
            Kind::Deriv(signal, at) => {
                if !arc.defined() {
                    return;
                }
                // Snap to the incoming endpoint before testing containment.
                // A jump at that same endpoint must still invalidate the slope.
                let (lo, hi) = self.deriv_at_bounds(*at);
                let time = if t0 != *at && lo <= t && t <= hi {
                    t
                } else {
                    *at
                };
                if t == t0 && t == time && x != y && self.edges[0].is_none() {
                    // Remember the jump so the outgoing chord cannot supply a slope.
                    self.edges[0] = Some(t);
                    self.result = None;
                } else if self.edges[0].is_none()
                    // An exact endpoint supersedes a rounded match if the
                    // entire segment spans just one representable step.
                    && (self.result.is_none() || (t0 == lo && t == *at))
                    && t != t0
                    && arc.contains(time)
                {
                    self.result = Some(arc.slope(time, 0., signal.component));
                }
                // A jump on a later traversal cannot invalidate the first
                // visit once the sweep has moved beyond it.
                if self.spec.analysis == "dc" && self.result.is_some() && t != time {
                    self.edges[0] = Some(time);
                }
            }
            Kind::Find(signal, time) => {
                let time = *time;
                // At a shared endpoint the emitted waveform uses the incoming segment.
                if self.result.is_none() && arc.contains(time) {
                    self.result = arc.find(time, signal.component);
                }
            }
            Kind::Window(op, signal, from, to) => {
                let (a, b) = (from.max(t0.min(t)), to.min(t0.max(t)));
                if a > b {
                    return;
                }
                let Some(arc) = arc.window(a, b, signal.component) else {
                    return;
                };
                // Accumulate the clipped length and area before rounding to
                // f64, including the return legs of reversing DC sweeps.
                if self.spec.uses_scaled_window() {
                    self.window.get_or_insert_with(WindowIntegral::default).add(
                        a,
                        b,
                        arc,
                        signal.component,
                        op == "rms",
                    );
                    return;
                }
                let bounds = if t < t0 { [b, a] } else { [a, b] };
                for time in bounds {
                    if let Some(value) = arc.find(time, signal.component) {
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
            Kind::Delay(a, b) => {
                for (i, edge) in [a, b].into_iter().enumerate() {
                    if let Some((hit, residual)) = edge.hit(arcs[i], &mut self.counts[i]) {
                        self.edges[i] = Some(hit);
                        self.edge_residuals[i] = residual;
                    }
                }
                let [da, db] = self.edge_residuals;
                self.result = self.edges[0]
                    .zip(self.edges[1])
                    .map(|(a, b)| (b - a) + (db - da));
            }
            Kind::When(e) => {
                if let Some((hit, _)) = e.hit(arc, &mut self.counts[0]) {
                    self.result = Some(hit);
                }
            }
            Kind::FindWhen(signal, e) => {
                if let Some((hit, _)) = e.hit(arcs[1], &mut self.counts[1]) {
                    // On a linear chord map the trigger straight to the output.
                    // Time cannot distinguish the two limits of a jump, and
                    // rounding a large bias or frequency can lose an interior crossing.
                    let trigger = arcs[1];
                    self.result = if (t0 != t || self.spec.analysis == "tran")
                        && arc.curvature == 0.
                        && trigger.curvature == 0.
                    {
                        trigger.edge_level(e.level).and_then(|level| {
                            let (chord, threshold) =
                                trigger.crossing_chord(level, e.probe.component);
                            SignalArc {
                                t0: chord.x,
                                t: chord.y,
                                ..arc
                            }
                            .find(threshold, signal.component)
                        })
                    } else {
                        arc.find(hit, signal.component)
                    };
                }
            }
            Kind::DerivWhen(signal, e) => {
                if let Some((hit, residual)) = e.hit(arcs[1], &mut self.counts[1]) {
                    // Only an actual endpoint can share a subsequent jump.
                    // An interior hit may round to the same timestamp.
                    self.edges[0] =
                        (t0 == t || arcs[1].edge_level(e.level) == Some(arcs[1].y)).then_some(hit);
                    self.result = (t0 != t && arc.defined())
                        .then(|| arc.slope(hit, residual, signal.component));
                } else if self.spec.analysis == "dc" && t != t0 {
                    self.edges[0] = None;
                } else if t == t0 && self.edges[0] == Some(t) && x != y {
                    self.result = None;
                }
            }
        }
    }
    fn add_supply(&mut self, area: f64, dt: f64) {
        self.result = Some(self.result.unwrap_or(0.) + area);
        self.duration += dt;
    }

    fn raw_value(&self) -> Option<f64> {
        if let Kind::Param(expr, names) = &self.spec.kind {
            if names.len() != self.inputs.len() {
                return None;
            }
            let inputs = self
                .inputs
                .iter()
                .map(|slot| *slot.lock().ok()?)
                .collect::<Option<Vec<_>>>()?;
            return Some(expr.value(&inputs, 0.));
        }
        if let (Some(window), Kind::Window(op, ..)) = (&self.window, &self.spec.kind) {
            return window.value(op);
        }
        if let (Some(extrema), Kind::Window(op, ..)) = (self.extrema, &self.spec.kind) {
            return Some(extrema.value(op));
        }
        let v = self.result?;
        // A point can supply an extremum or zero area, but has no mean.
        let mean = || (self.duration != 0.).then(|| v / self.duration);
        match &self.spec.kind {
            Kind::Supply(s) if s.average => mean(),
            _ => Some(v),
        }
    }
    fn value(&self) -> Option<f64> {
        // Other measurements retain non-finite values for trial classification
        // (e.g. FIND of a transmission zero in dB is a failed MC trial).
        let result = self
            .invalid_time
            .is_none()
            .then(|| self.raw_value())
            .flatten()
            .filter(|v| v.is_finite() || !self.spec.kind.is_derivative_or_integral());
        if let Some(slot) = &self.output {
            *slot.lock().ok()? = result.filter(|v| v.is_finite());
        }
        result
    }

    fn measurement_error(&self) -> Option<MeasurementError> {
        let (operation, reason) = match &self.spec.kind {
            Kind::Find(signal, at) => {
                let reason = if signal.component == Component::Phase {
                    "outside the sampled range or at undefined phase"
                } else {
                    "outside the sampled range"
                };
                (format!("FIND AT={at}"), reason)
            }
            Kind::When(edge) => (
                format!("WHEN {}={}", edge.probe.label(), edge.level),
                "did not reach the requested crossing",
            ),
            Kind::FindWhen(_, edge) => {
                let reason = if self.counts[1] >= edge.count.unwrap_or(1) {
                    "is undefined at the requested crossing"
                } else {
                    "did not reach the requested crossing"
                };
                ("FIND WHEN".into(), reason)
            }
            Kind::Deriv(_, at) => {
                let reason = if self.edges[0].is_some() {
                    "is undefined at a jump"
                } else if self.prev.is_some_and(|(t, _)| t == *at) {
                    "requires two distinct sample coordinates"
                } else {
                    "outside the sampled range"
                };
                (format!("DERIV AT={at}"), reason)
            }
            Kind::DerivWhen(signal, edge) => {
                let reason = if self.counts[1] < edge.count.unwrap_or(1) {
                    "did not reach the requested crossing"
                } else if signal.component == Component::Phase {
                    "requires two defined phases at the crossing"
                } else {
                    "is undefined at a jump"
                };
                ("DERIV WHEN".into(), reason)
            }
            Kind::Window(op, _, from, to) if op != "integ" => {
                let reason = if self.window.is_some() {
                    "requires a nonzero window length"
                } else {
                    "outside the sampled range or without defined samples"
                };
                (format!("{} FROM={from} TO={to}", op.to_uppercase()), reason)
            }
            kind => {
                let (from, to) = kind.integral_bounds()?;
                let mut op = String::from("INTEG");
                if from.is_finite() {
                    op.push_str(&format!(" FROM={from}"));
                }
                if to.is_finite() {
                    op.push_str(&format!(" TO={to}"));
                }
                (op, "outside the sampled range")
            }
        };
        let reason = self.invalid_time.unwrap_or_else(|| {
            if self.raw_value().is_some() {
                "has a non-finite result"
            } else {
                reason
            }
        });
        Some(MeasurementError {
            name: self.spec.name.clone(),
            operation,
            reason,
        })
    }

    pub fn finish(&self) -> Result<(&str, f64)> {
        self.value()
            .filter(|v| v.is_finite())
            .map(|v| (self.spec.name.as_str(), v))
            .ok_or_else(|| {
                if let Some(error) = self.measurement_error() {
                    return error.into();
                }
                let mut message = format!("measurement {} did not resolve", self.spec.name);
                if let Kind::Delay(a, b) = &self.spec.kind {
                    for (i, (side, trigger)) in [("TRIG", a), ("TARG", b)].into_iter().enumerate() {
                        if self.edges[i].is_none() {
                            let reason = trigger.unresolved(self.counts[i]);
                            message.push_str(&format!(" ({side} {reason})"));
                        }
                    }
                }
                message.into()
            })
    }
}

pub fn start<'a>(specs: &'a [Measure], analysis: &str, c: &Circuit) -> Result<Vec<Reading<'a>>> {
    let mut readings: Vec<Reading<'a>> = Vec::new();
    for spec in specs.iter().filter(|s| s.analysis == analysis) {
        let mut reading = spec.start(c)?;
        if let Kind::Param(_, names) = &spec.kind {
            let scope = spec.name.rsplit_once('.').map(|(scope, _)| scope);
            for name in names {
                let key = scope.map_or_else(|| name.clone(), |s| format!("{s}.{name}"));
                let prior = readings
                    .iter_mut()
                    .find(|m| m.name() == key)
                    .ok_or_else(|| {
                        format!(
                            "measurement {} PARAM requires an earlier {analysis} measurement {key}",
                            spec.name
                        )
                    })?;
                let slot = prior
                    .accumulator
                    .output
                    .get_or_insert_with(ScalarSlot::default);
                reading.accumulator.inputs.push(slot.clone());
            }
        }
        readings.push(reading);
    }
    Ok(readings)
}
pub(crate) enum MeasOutcome {
    Resolved(f64),
    Unresolved(String),
}

#[derive(Default)]
pub(crate) struct Measurements(Vec<(String, MeasOutcome)>);

impl Measurements {
    pub fn record(&mut self, readings: &[Reading]) {
        self.0.extend(readings.iter().map(|m| {
            let outcome = match m.finish() {
                Ok((_, v)) => MeasOutcome::Resolved(v),
                Err(e) => MeasOutcome::Unresolved(e.to_string()),
            };
            (m.name().to_owned(), outcome)
        }));
    }

    pub fn diagnostics(&self) -> impl Iterator<Item = &str> {
        self.0.iter().filter_map(|(_, value)| match value {
            MeasOutcome::Unresolved(reason) => Some(reason.as_str()),
            MeasOutcome::Resolved(_) => None,
        })
    }

    pub fn resolved(&self) -> impl Iterator<Item = (&str, f64)> {
        self.0.iter().filter_map(|(name, value)| match value {
            MeasOutcome::Unresolved(_) => None,
            MeasOutcome::Resolved(v) => Some((name.as_str(), *v)),
        })
    }

    pub fn report(&self, mut out: impl std::io::Write) -> Result<()> {
        for (name, value) in self.resolved() {
            writeln!(out, "{name} = {value:.17e}")?;
        }
        for reason in self.diagnostics() {
            writeln!(out, "{reason}")?;
        }
        Ok(())
    }

    pub fn json(&self) -> String {
        self.0
            .iter()
            .map(|(name, value)| {
                let number = match value {
                    MeasOutcome::Resolved(v) => format!("{v:e}"),
                    MeasOutcome::Unresolved(_) => "null".into(),
                };
                format!("{}:{number}", crate::quoted(name))
            })
            .collect::<Vec<_>>()
            .join(",")
    }

    pub fn fields(&self) -> String {
        if self.0.is_empty() {
            return String::new();
        }
        let mut fields = format!(r#","measurements":{{{}}}"#, self.json());
        let diagnostics = self.diagnostics().map(crate::quoted).collect::<Vec<_>>();
        if !diagnostics.is_empty() {
            fields.push_str(&format!(
                r#","measurement_diagnostics":[{}]"#,
                diagnostics.join(",")
            ));
        }
        fields
    }
}

pub(crate) fn status(unresolved: bool) -> Result<()> {
    if unresolved {
        return Err("one or more measurements did not resolve".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn measurement_probes_resolve_spice_node_names() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("names.sp");
        let names = ["out+", "vdd!", "net<3>", "bus<7:0>", "in-"];
        let mut text = String::from("schematic nodes\n.tran 1n 2n\n");
        for (i, name) in names.iter().enumerate() {
            text.push_str(&format!(
                "R{i} {name} 0 1k\n.meas tran m{i} max v({name})\n"
            ));
        }
        std::fs::write(&file, text)?;
        let deck = crate::deck::load_deck(&file, &Default::default())?;
        let circuit = deck.circuit()?;
        assert_eq!(deck.measures.len(), names.len());
        for (measure, name) in deck.measures.iter().zip(names) {
            let signal = measure.signals()[0].unwrap();
            assert_eq!(signal.label(), format!("v({name})"));
            assert_eq!(Some(signal.nodes(&circuit)?.0), circuit.probe_node(name));
        }
        Ok(())
    }

    #[test]
    fn when_rounds_the_interpolated_coordinate_and_counts_a_plateau_once() -> Result<()> {
        // Rounding the weight 1/3 before multiplying by 10 loses one ulp.
        for (selector, expected) in [
            ("rise=1", 10. / 3.),
            ("cross=2", 12.),
            ("cross=1 td=12s", 12.),
            ("cross=last", 15.),
        ] {
            let spec = Measure::parse(
                &format!("tran m when v(a)=1V {selector}"),
                str::to_owned,
                str::to_owned,
                crate::expr::measurement_scalar,
            )?;
            let mut acc = spec.accumulator();
            for (t, x) in [
                (0., 0.),
                (10., 3.),
                (12., 1.),
                (13., 1.),
                (14., 0.),
                (16., 2.),
            ] {
                acc.record(t, [x, 0.]);
            }
            assert_eq!(acc.finish()?.1, expected, "{selector}");
        }
        Ok(())
    }

    fn delay(trig: &str, targ: &str) -> Result<Measure> {
        Measure::parse(
            &format!("tran d TRIG {trig} TARG {targ}"),
            str::to_owned,
            str::to_owned,
            |s| Ok(s.parse()?),
        )
    }

    #[test]
    fn delay_selects_last_on_each_side_in_sample_order() -> Result<()> {
        // A rises at 1, 5 and 8 (a jump), and falls at 3 and 7.
        // B falls at 1 and 5, and rises at 3 and 7 (a plateau).
        for (trig, targ, expected) in [
            ("RISE=LaSt", "fall=LAST", -3.),
            ("fall=last", "rise=last", 0.),
            ("cross=last", "cross=last", -1.),
            ("rise=1", "cross=last", 6.),
            ("cross=last", "rise=1", -5.),
            ("td=5 rise=1", "rise=1 td=4", 2.),
            ("fall=LAST td=3", "td=1 fall=2", -2.),
        ] {
            let spec = delay(&format!("v(a) VAL=1 {trig}"), &format!("v(b) VAL=1 {targ}"))?;
            let mut acc = spec.accumulator();
            for (t, a, b) in [
                (0., 0., 2.),
                (2., 2., 0.),
                (4., 0., 2.),
                (6., 2., 0.),
                (7., 1., 1.),
                (8., 0., 1.),
                (8., 2., 1.),
                (9., 2., 2.),
            ] {
                acc.record(t, [a, b]);
            }
            assert_eq!(acc.finish()?.1, expected, "{trig} / {targ}");
        }
        Ok(())
    }

    #[test]
    fn delay_includes_at_endpoints_and_jumps_at_td() -> Result<()> {
        for (trig, targ, expected) in [
            ("at=4", "at=2", Some(-2.)),
            ("at=3", "v(b) val=1 cross=last td=4", Some(1.)),
            ("v(a) val=1 rise=last td=4", "at=4", Some(0.)),
            ("v(a) val=1 rise=last td=5", "at=4", None),
            ("at=2", "v(b) val=0 cross=last", None),
        ] {
            let spec = delay(trig, targ)?;
            let mut acc = spec.accumulator();
            acc.record(2., [0.; 2]);
            acc.record(4., [0.; 2]);
            acc.record(4., [2.; 2]);
            assert_eq!(acc.value(), expected, "{trig} / {targ}");
        }
        Ok(())
    }

    #[test]
    fn delay_reports_only_the_unresolved_sides() -> Result<()> {
        for (trig, targ, missing) in [
            ("at=1", "at=4", &["TRIG AT=1"][..]),
            ("at=2", "at=5", &["TARG AT=5"]),
            (
                "v(a) val=1 fall=last",
                "at=3",
                &["TRIG", "FALL=LAST", "no matching crossing"],
            ),
            (
                "at=3",
                "v(b) val=1 rise=2",
                &["TARG", "RISE=2", "only 1 matching crossing"],
            ),
            (
                "v(a) val=1 td=3.1",
                "v(b) val=3 cross=last",
                &["TRIG", "TD=3.1", "TARG", "CROSS=LAST"],
            ),
        ] {
            let spec = delay(trig, targ)?;
            let mut acc = spec.accumulator();
            acc.record(2., [0.; 2]);
            acc.record(4., [2.; 2]);
            assert_eq!(acc.value(), None);
            let message = acc.finish().unwrap_err().to_string();
            assert!(
                message.contains("measurement d did not resolve"),
                "{message}"
            );
            for part in missing {
                assert!(message.contains(part), "{message}");
            }
            for side in ["TRIG", "TARG"] {
                assert_eq!(
                    message.contains(side),
                    missing.iter().any(|s| s.starts_with(side)),
                    "{message}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn delay_td_excludes_earlier_crossings_on_a_one_ulp_step() -> Result<()> {
        let base = 2_f64.powi(52);
        for level in [0.25, 0.75, 1.] {
            let spec = delay(
                &format!("at={base}"),
                &format!("v(b) val={level} rise=last td={}", base + 1.),
            )?;
            let mut acc = spec.accumulator();
            acc.record(base, [0.; 2]);
            acc.record(base + 1., [1.; 2]);
            assert_eq!(acc.value(), (level == 1.).then_some(1.), "{level}");
        }
        Ok(())
    }

    #[test]
    fn delay_rejects_ambiguous_selectors_and_invalid_bounds() {
        for side in [
            "v(a) val=1 rise=0",
            "v(a) val=1 cross=-1",
            "v(a) val=1 fall=latest",
            "v(a) val=1 rise=0 fall=last",
            "v(a) val=1 rise=last cross=1",
            "v(a) val=1 fall=2 fall=last",
            "v(a) val=1 val=2",
            "v(a) val=1 td=0 td=1",
            "v(a) val=1 td=NaN",
            "at=inf",
            "at=0 td=1",
        ] {
            assert!(delay(side, "at=1").is_err(), "TRIG {side}");
            assert!(delay("at=1", side).is_err(), "TARG {side}");
        }
    }

    #[test]
    fn delay_retains_sub_sample_offsets_at_large_coordinates() -> Result<()> {
        let base = 2_f64.powi(52);
        for (op, expected) in [
            ("trig v(a) val=0.25 targ v(b) val=0.75", 0.5),
            ("trig v(a) val=0.75 targ v(b) val=0.25", -0.5),
            ("trig v(a) val=0.75 targ v(b) val=1.25", 0.5),
            ("trig at=4503599627370496 targ v(b) val=0.25", 0.25),
        ] {
            let spec = Measure::parse(
                &format!("tran d {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            for i in [0., 1., 2.] {
                acc.record(base + i, [i, i]);
            }
            assert_eq!(acc.finish()?.1, expected, "{op}");
        }
        Ok(())
    }

    #[test]
    fn sparse_linear_segments_give_local_slopes_and_clipped_areas() -> Result<()> {
        // Slopes are +2 and -1. The incoming segment owns the shared endpoint.
        let samples = [(1., 1.), (3., 5.), (6., 2.)];
        for (op, expected) in [
            ("deriv v(a) at=1", 2.),
            ("deriv v(a) at=3", 2.),
            ("deriv v(a) at=4.5", -1.),
            ("deriv v(a) at=6", -1.),
            ("deriv v(a) when v(a)=4 fall=1", -1.),
            ("integ v(a)", 16.5),
            ("integ v(a) from=2 to=4", 8.5),
            ("integ v(a) from=1.5 to=2.5", 3.),
            ("integ v(a) from=-1 to=3", 6.),
            ("integ v(a) from=3 to=9", 10.5),
            ("integ v(a) from=-1 to=9", 16.5),
        ] {
            assert_eq!(transient_value(op, &samples)?, expected, "{op}");
        }
        Ok(())
    }

    fn transient_value(op: &str, samples: &[(f64, f64)]) -> Result<f64> {
        let spec = Measure::parse(
            &format!("tran m {op}"),
            str::to_owned,
            str::to_owned,
            crate::expr::measurement_scalar,
        )?;
        let mut acc = spec.accumulator();
        for &(t, x) in samples {
            acc.record(t, [x, x]);
        }
        let result = acc.finish().map(|(_, v)| v);
        assert_eq!(acc.value(), result.as_ref().ok().copied(), "{op}");
        result
    }

    fn assert_unresolved(op: &str, samples: &[(f64, f64)], reason: &str) {
        let error = transient_value(op, samples).unwrap_err();
        let diagnostic = error.downcast_ref::<MeasurementError>().unwrap();
        assert_eq!(diagnostic.name, "m");
        assert_eq!(diagnostic.reason, reason, "{op}");
        assert!(diagnostic
            .operation
            .starts_with(&op.split_whitespace().next().unwrap().to_uppercase()));
    }

    #[test]
    fn disjoint_windows_and_derivatives_report_the_requested_range() {
        for op in [
            "deriv v(a) at=0",
            "deriv v(a) at=4",
            "integ v(a) to=0",
            "integ v(a) from=4",
            "integ v(a) from=4 to=4",
            "integ p(a,vs) from=-2 to=0",
        ] {
            assert_unresolved(op, &[(1., 1.), (3., 5.)], "outside the sampled range");
        }
        for op in ["deriv v(a) at=0", "integ v(a)"] {
            assert_unresolved(op, &[], "outside the sampled range");
        }
        assert!(transient_value("integ v(a) from=3 to=1", &[])
            .unwrap_err()
            .to_string()
            .contains("invalid measurement interval"));
    }

    #[test]
    fn point_overlap_and_single_samples_have_exactly_zero_area() -> Result<()> {
        for op in [
            "integ v(a) from=1 to=1",
            "integ v(a) from=2 to=2",
            "integ v(a) from=3 to=3",
            "integ v(a) to=1",
            "integ v(a) from=3",
            "integ p(a,vs) from=2 to=2",
        ] {
            assert_eq!(transient_value(op, &[(1., 1.), (3., 5.)])?, 0., "{op}");
        }
        for samples in [&[(2., 7.)][..], &[(2., 7.), (2., 7.)]] {
            assert_eq!(transient_value("integ v(a)", samples)?, 0.);
            assert_eq!(transient_value("integ v(a) from=2 to=2", samples)?, 0.);
            assert_unresolved(
                "deriv v(a) at=2",
                samples,
                "requires two distinct sample coordinates",
            );
            assert_unresolved(
                "deriv v(a) when v(a)=7",
                samples,
                "did not reach the requested crossing",
            );
            assert_unresolved("integ v(a) from=3", samples, "outside the sampled range");
        }
        Ok(())
    }

    #[test]
    fn repeated_samples_preserve_slopes_but_jumps_have_no_derivative() -> Result<()> {
        let repeated = [(0., 0.), (1., 2.), (1., 2.), (2., 3.)];
        assert_eq!(transient_value("deriv v(a) at=1", &repeated)?, 2.);
        assert_eq!(transient_value("integ v(a)", &repeated)?, 3.5);
        let jump = [(0., 0.), (1., 2.), (1., 6.), (2., 7.)];
        assert_eq!(transient_value("integ v(a)", &jump)?, 7.5);
        for op in ["deriv v(a) at=1", "deriv v(a) when v(a)=4"] {
            assert_unresolved(op, &jump, "is undefined at a jump");
        }
        Ok(())
    }

    #[test]
    fn issue_395_deriv_at_snaps_only_one_ulp_and_preserves_jumps() -> Result<()> {
        let corner = 1_f64;
        let samples = [(0., 0.), (corner, 2.), (2., 1.)];
        for at in [corner.next_down(), corner, corner.next_up()] {
            let op = format!("deriv v(a) at={at}");
            assert_eq!(transient_value(&op, &samples)?, 2.);
            let jump = [(0., 0.), (corner, 2.), (corner, 3.), (2., 1.)];
            assert_unresolved(&op, &jump, "is undefined at a jump");
        }
        let beyond = corner.next_up().next_up();
        assert_eq!(
            transient_value(&format!("deriv v(a) at={beyond}"), &samples)?,
            -1.
        );
        let base = 2_f64.powi(52);
        let adjacent = [(base, 0.), (base + 1., 2.), (base + 2., 1.)];
        assert_eq!(
            transient_value(&format!("deriv v(a) at={}", base + 2.), &adjacent)?,
            -1.
        );
        Ok(())
    }

    #[test]
    fn replay_keeps_a_jump_following_a_deriv_when_at_a_block_boundary() -> Result<()> {
        let spec = Measure::parse(
            "tran m deriv v(a) when v(b)=1",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut acc = spec.accumulator();
        let hit = (1., [2., 1.]);
        acc.record_segment((0., [0., 0.]), hit);
        assert_eq!(acc.finish()?.1, 2.);
        let keep = acc.may_contribute(|i| -> Result<_> {
            Ok(Some(if i == 1 { (2., 6.) } else { (1., 1.) }))
        })?;
        assert!(keep);
        acc.record_segment(hit, (1., [6., 1.]));
        assert!(acc.finish().unwrap_err().to_string().contains("jump"));
        Ok(())
    }

    #[test]
    fn backward_time_invalidates_even_a_previously_resolved_measurement() {
        let samples = [(0., 0.), (2., 4.), (2., 4.), (1., 2.), (3., 6.)];
        for op in [
            "deriv v(a) at=1",
            "deriv v(a) when v(a)=1",
            "integ v(a) from=0 to=1",
            "integ p(a,vs)",
        ] {
            assert_unresolved(op, &samples, "encountered decreasing transient timestamps");
        }
    }

    #[test]
    fn non_finite_coordinates_and_results_are_unresolved() {
        for op in [
            "deriv v(a) at=NaN",
            "integ v(a) from=-inf",
            "integ v(a) to=inf",
        ] {
            let err = Measure::parse(&format!("tran m {op}"), str::to_owned, str::to_owned, |s| {
                Ok(s.parse()?)
            })
            .unwrap_err();
            assert!(err.to_string().contains("non-finite"), "{err}");
        }
        for op in ["deriv v(a) at=1", "integ v(a)"] {
            assert_unresolved(
                op,
                &[(0., 0.), (f64::NAN, 1.), (2., 2.)],
                "encountered a non-finite coordinate",
            );
            assert_unresolved(op, &[(0., 0.), (2., f64::NAN)], "has a non-finite result");
        }
    }

    #[test]
    fn clipped_windows_use_the_correct_side_of_an_instantaneous_jump() -> Result<()> {
        // The incoming ramp ends at 2. The outgoing ramp begins at 6.
        for (op, expected) in [
            ("avg v(a) from=.5 to=1", Some(1.5)),
            ("avg v(a) from=1 to=1.5", Some(6.5)),
            ("integ v(a) from=.5 to=1.5", Some(4.)),
            ("integ v(a) from=1 to=1", Some(0.)),
            ("avg v(a) from=1 to=1", None),
            ("integ v(a) from=3 to=4", None),
        ] {
            let spec = Measure::parse(
                &format!("tran m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            for (t, x) in [(0., 0.), (1., 2.), (1., 6.), (2., 8.)] {
                acc.record(t, [x, 0.]);
            }
            assert_eq!(acc.value(), expected, "{op}");
        }
        Ok(())
    }

    #[test]
    fn clipped_transient_windows_keep_representable_results_at_extreme_scales() -> Result<()> {
        for (op, end, level, expected) in [
            ("avg", 1., 1.6e308, 1.2e308),
            ("integ", 1., 1.6e308, 6e307),
            ("avg", 1e-200, 4e-200, 3e-200),
        ] {
            let spec = Measure::parse(
                &format!("tran m {op} v(a) from={:e} to={:e}", end * 0.5, end),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            acc.record(0., [0., 0.]);
            acc.record(end, [level, 0.]);
            let actual = acc.finish()?.1;
            assert!((actual / expected - 1.).abs() < 1e-14, "{op}: {actual}");
        }
        Ok(())
    }

    #[test]
    fn reversing_dc_find_and_deriv_retain_small_residuals_and_finite_slopes() -> Result<()> {
        for op in ["find", "deriv"] {
            let spec = Measure::parse(
                &format!("dc m {op} v(x) at=1"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            for start in [f64::MAX, -f64::MAX] {
                let mut acc = spec.accumulator();
                for x in [start, -start, start] {
                    acc.record(x, [x, 0.]);
                }
                assert_eq!(acc.finish()?.1, 1.);
            }
        }
        Ok(())
    }

    #[test]
    fn find_when_interpolates_across_a_transient_jump() -> Result<()> {
        for (condition, expected) in [
            ("when v(in)=0.25 rise=1", 1.),
            ("when v(in)=0.25 fall=1", 7.),
            ("when v(in)=0.25 cross=last", 7.),
            ("when v(in)=0.25 cross=1 td=2", 7.),
            ("at=1", 0.),
        ] {
            let spec = Measure::parse(
                &format!("tran m find v(out) {condition}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            acc.record(1., [0., 0.]);
            acc.record(1., [4., 1.]);
            acc.record(2., [4., 1.]);
            acc.record(2., [8., 0.]);
            assert_eq!(acc.finish()?.1, expected, "{condition}");
        }
        Ok(())
    }

    #[test]
    fn find_when_uses_local_chord_before_rounding_the_bias() -> Result<()> {
        let find = Measure::parse(
            "dc m find v(out) when v(in)=0.25 cross=last",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut acc = find.accumulator();
        let base = 2_f64.powi(52);
        acc.record(base, [0., 0.]);
        acc.record(base + 1., [4., 1.]);
        assert_eq!(acc.finish()?.1, 1.);
        acc.record(base, [8., 0.]);
        assert_eq!(acc.finish()?.1, 7.);
        Ok(())
    }

    #[test]
    fn later_dc_jump_does_not_rewrite_an_earlier_derivative() -> Result<()> {
        for condition in ["at=1", "when v(in)=1 rise=1"] {
            let measure = Measure::parse(
                &format!("dc d deriv v(out) {condition}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = measure.accumulator();
            for (bias, value) in [(0., 0.), (1., 2.), (2., 5.), (1., 3.), (1., 4.)] {
                acc.record(bias, [value, bias]);
            }
            assert_eq!(acc.finish()?.1, 2.);
        }
        Ok(())
    }

    #[test]
    fn dc_window_normalizes_before_rounding_extreme_areas() -> Result<()> {
        for (op, level, span, expected) in [
            ("rms", 1e-220, 1., 1e-220),
            ("rms", 1e200, 1e300, 1e200),
            ("avg", 1e308, 1e308, 1e308),
            ("integ", 1e308, 0.25, 5e307),
        ] {
            let measure = Measure::parse(
                &format!("dc m {op} v(out)"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = measure.accumulator();
            for bias in [0., span, span, 0.] {
                acc.record(bias, [level, 0.]);
            }
            assert!((acc.finish()?.1 / expected - 1.).abs() < 1e-14);
        }
        Ok(())
    }

    fn parabola() -> DenseStep {
        // Both nodes rise monotonically, but v(p,n) = 4u(1-u).
        DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            first: [2., 2.].into(),
            stage: vec![7., 6.],
            last: [10., 10.].into(),
            method: zams_solve::Method::TrBdf2,
        }
    }

    #[test]
    fn clipped_quartic_supply_work_survives_a_checkpoint() -> Result<()> {
        let mut builder = zams_solve::CircuitBuilder::new();
        let p = builder.node("p");
        let n = builder.node("n");
        builder.dependent_voltage("vs", p, n)?;
        let circuit = builder.build()?;
        // Moving common mode 2+4u, differential voltage 1+u², current -u².
        let step = DenseStep {
            first: [3., 2., 0.].into(),
            stage: vec![5.25, 4., -0.25],
            last: [8., 6., -1.].into(),
            ..parabola()
        };
        let primitive = |u: f64| u.powi(3) / 3. + u.powi(5) / 5.;
        let expected = primitive(0.75) - primitive(0.125);
        for op in ["integ", "avg"] {
            let spec = Measure::parse(
                &format!("tran e {op} p(p, n, vs) from=0.125 to=0.75"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut cold = [spec.start(&circuit)?];
            cold[0].sample_dense(&step, [0., 0.3], [0., 0.3]);
            let image = checkpoint::encode(&cold)?;
            let mut restored = [spec.start(&circuit)?];
            checkpoint::restore(&mut restored, &image)?;
            for rows in [&mut cold, &mut restored] {
                rows[0].sample_dense(&step, [0.3, 0.9], [0.3, 0.9]);
                let value = rows[0].finish()?.1;
                assert!((value - expected / if op == "avg" { 0.625 } else { 1. }).abs() < 2e-15);
            }
            assert_eq!(checkpoint::encode(&cold)?, checkpoint::encode(&restored)?);
        }
        Ok(())
    }

    #[test]
    fn committed_differential_quadratic_is_invariant_under_extra_seals() -> Result<()> {
        let mut builder = zams_solve::CircuitBuilder::new();
        builder.node("p");
        builder.node("n");
        let circuit = builder.build()?;
        let step = parabola();
        for (op, expected) in [
            ("max v(p,n)", 1.),
            ("min v(n,p)", -1.),
            ("when v(p,n)=0.75 rise=1", 0.25),
            ("when v(p,n)=0.75 cross=2", 0.75),
            ("trig v(p,n) val=0.75 rise=1 targ v(n) val=8 rise=1", 0.5),
            ("deriv v(p,n) when v(p,n)=0.75 fall=1", -2.),
            ("find v(p,n) at=0.375", 0.9375),
            ("deriv v(p,n) at=0.375", 1.),
            ("integ v(p,n) from=0.25 to=0.75", 11. / 24.),
            ("avg v(p,n) from=0.25 to=0.75", 11. / 12.),
            ("rms v(p,n) from=0.25 to=0.75", (203_f64 / 240.).sqrt()),
        ] {
            let spec = Measure::parse(
                &format!("tran m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            for cuts in [&[0.125, 0.875][..], &[0.125, 0.3, 0.5, 0.8, 0.875]] {
                let mut reading = spec.start(&circuit)?;
                for pair in cuts.windows(2) {
                    let bounds = [pair[0], pair[1]];
                    reading.sample_dense(&step, bounds, bounds);
                }
                let actual = reading.finish()?.1;
                assert!((actual - expected).abs() < 1e-12, "{op} {cuts:?}: {actual}");
            }
        }
        Ok(())
    }

    #[test]
    fn reintegrated_interior_hands_off_but_cell_start_records_a_jump() -> Result<()> {
        let mut builder = zams_solve::CircuitBuilder::new();
        builder.node("p");
        builder.node("n");
        let circuit = builder.build()?;
        for (op, seam, cell) in [
            ("deriv v(n) at=0.25", Some(8.), None),
            ("find v(n) at=0.25", Some(0.), Some(0.)),
            ("integ v(n) from=0.25 to=0.75", Some(3.), Some(2.)),
            ("when v(n)=1 rise=1", Some(0.25), Some(0.25)),
            ("trig v(n) val=1 rise=1 targ at=0.75", Some(0.5), Some(0.5)),
            // Count the rise at the seam so the fall at the outgoing endpoint
            // supplies the derivative at the second crossing.
            ("deriv v(n) when v(p,n)=0.75 cross=2", Some(8.), None),
        ] {
            let spec = Measure::parse(
                &format!("tran m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            for (u, expected) in [(0.25, seam), (0., cell)] {
                let mut reading = spec.start(&circuit)?;
                reading.record(0.25, [0., 0.]);
                reading.sample_dense(&parabola(), [u, u + 0.5], [0.25, 0.75]);
                assert_eq!(reading.value(), expected, "{op}, start {u}");
            }
        }
        Ok(())
    }

    #[test]
    fn deriv_at_jump_is_unresolved_even_after_an_outgoing_chord() -> Result<()> {
        for time in [0., 1.] {
            let measure = Measure::parse(
                &format!("tran slope deriv v(a) at={time}"),
                str::to_owned,
                str::to_owned,
                |s| Ok(s.parse()?),
            )?;
            let mut acc = measure.accumulator();
            if time > 0. {
                acc.record(0., [0., 0.]);
            }
            acc.record(time, [2., 0.]);
            if time > 0. {
                assert_eq!(acc.value(), Some(2.));
            }
            acc.record(time, [3., 0.]);
            assert_eq!(acc.value(), None);
            acc.record(time + 1., [7., 0.]);
            assert_eq!(acc.value(), None);
        }
        Ok(())
    }

    #[test]
    fn ac_phase_uses_the_short_arc_for_find_slope_and_edges() -> Result<()> {
        for (op, expected) in [
            ("min vp(a) from=1 to=4", Some(-170.)),
            ("max vp(a) from=1 to=4", Some(175.)),
            ("min vp(a) from=3 to=5", Some(-175.)),
            ("max vp(a) from=5 to=7", Some(175.)),
            ("min vp(a) from=5 to=7", Some(-175.)),
            ("find vp(a) at=1", Some(175.)),
            ("find ip(v1) at=3", Some(-175.)),
            ("find vp(a) when ip(v1)=-175 rise=1", Some(-175.)),
            ("when vp(a)=0 cross=1", None),
            ("when ip(v1)=-180 rise=1", Some(2.)),
            ("when vp(a)=180 fall=1", Some(6.)),
            ("when vp(a)=185 cross=last", Some(5.)),
            (
                "trig vp(a) val=175 rise=1 targ ip(v1) val=-175 rise=1",
                Some(2.),
            ),
            ("deriv vp(a) at=1", Some(5.)),
            ("deriv ip(v1) when vp(a)=-175 fall=1", Some(-5.)),
        ] {
            let spec = Measure::parse(
                &format!("ac m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            for (t, phase) in [(0., 170.), (4., -170.), (8., 170.)] {
                acc.record(t, [phase; 2]);
            }
            assert_eq!(acc.value(), expected, "{op}");
        }
        for end in [-180., -0.] {
            let spec = Measure::parse(
                "ac m find ip(v1) at=1",
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            acc.record(0., [170.; 2]);
            acc.record(1., [end; 2]);
            assert_eq!(acc.finish()?.1.to_bits(), end.to_bits());
        }
        Ok(())
    }

    #[test]
    fn dc_threshold_roundoff_counts_only_arrivals_and_keeps_sample_bits() -> Result<()> {
        let below = 1_f64.next_down();
        let above = 1_f64.next_up();
        for (op, expected) in [
            ("when v(a)=1 rise=1 td=1", Some(1.)),
            ("when v(a)=1 cross=2", Some(5.)),
            ("when v(a)=1 cross=3", None),
            ("find v(b) when v(a)=1", Some(-0.)),
            ("deriv v(b) when v(a)=1 fall=1", Some(4.)),
        ] {
            let spec = Measure::parse(
                &format!("dc m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            for (i, a) in [0., below, above, below, 2., above].into_iter().enumerate() {
                let b = if i == 1 { -0. } else { 4. * i as f64 };
                acc.record(
                    i as f64,
                    if op.starts_with("when") {
                        [a, b]
                    } else {
                        [b, a]
                    },
                );
            }
            assert_eq!(
                acc.value().map(f64::to_bits),
                expected.map(f64::to_bits),
                "{op}"
            );
        }
        assert!(!dc_equal(0., f64::from_bits(1)));
        assert!(!dc_equal(f64::MAX, f64::INFINITY));
        assert!(!dc_equal(1., f64::from_bits(1_f64.to_bits() + 5)));
        assert!(dc_equal(-1., -above));
        Ok(())
    }

    #[test]
    fn ac_phase_find_uses_only_defined_phasors_and_crossings_skip_gaps() -> Result<()> {
        let mut builder = zams_solve::CircuitBuilder::new();
        let out = builder.node("out");
        let circuit = builder.build()?;
        for (op, expected) in [
            ("find vp(out) at=0.5", Some(-0.)),
            ("find vp(out) at=1", None),
            ("find vp(out) at=1.5", None),
            ("find vp(out) at=2.5", Some(90.)),
            ("find vp(out) at=3", Some(90.)),
            ("find vp(out) at=3.5", Some(45.)),
            ("avg vp(out) from=0.5 to=1", Some(-0.)),
            ("integ vp(out) from=0.5 to=1", Some(-0.)),
            ("avg vp(out) from=1 to=2", None),
            ("integ vp(out) from=1 to=2", None),
            ("avg vp(out) from=2.5 to=4", Some(60.)),
            ("integ vp(out) from=2.5 to=4", Some(90.)),
            ("avg vp(out) from=0 to=3", Some(45.)),
            ("find vp(out) when vm(out)=0.5 rise=1", Some(90.)),
            ("find vp(out) when vm(out)=0 fall=1", None),
            ("when vp(out)=45 rise=1", None),
            ("when vp(out)=45 cross=1", Some(3.5)),
            ("trig at=1 targ vp(out) val=45 cross=1", Some(2.5)),
            ("deriv vp(out) at=2.5", None),
        ] {
            let spec = Measure::parse(
                &format!("ac m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut reading = spec.start(&circuit)?;
            for (i, z) in [(1., -0.), (-0., -0.), (0., 0.), (0., 1.), (1., 0.)]
                .into_iter()
                .enumerate()
            {
                let values = reading.ac_values(|n| if n == out { z } else { (0., 0.) });
                reading.record_ac(i as f64, values);
            }
            assert_eq!(
                reading.value().map(f64::to_bits),
                expected.map(f64::to_bits),
                "{op}"
            );
        }
        Ok(())
    }

    #[test]
    fn falling_db_crossing_uses_magnitude_only_at_zero() -> Result<()> {
        let when = Measure::parse(
            "ac hit when vdb(out)=-20 fall=1",
            str::to_owned,
            str::to_owned,
            |s| Ok(s.parse()?),
        )?;
        for (end, expected) in [(f64::NEG_INFINITY, 19.), (-40., 15.)] {
            let mut acc = when.accumulator();
            acc.record(10., [0., 0.]);
            acc.record(20., [end, 0.]);
            assert_eq!(acc.finish()?.1, expected);
        }
        Ok(())
    }

    #[test]
    fn dc_when_includes_interpolated_crossing_at_td() -> Result<()> {
        let when = Measure::parse(
            "dc hit when v(out)=0.5 td=0.75",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        // A 1k/2k divider on a 1.4 V sweep step. The interpolated bias
        // rounds one representable value below the inclusive delay.
        let low = (0., 0.);
        let high = (1.4, 0.9333333333333333);
        for endpoints in [[low, high], [high, low]] {
            let mut acc = when.accumulator();
            for (bias, sample) in endpoints {
                acc.record(bias, [sample, 0.]);
            }
            assert_eq!(acc.finish()?.1, 0.75);
        }
        let mut early = when.accumulator();
        early.record(0., [0., 0.]);
        early.record(0.75_f64.next_down(), [0.5, 0.]);
        assert_eq!(early.value(), None);
        Ok(())
    }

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

    #[test]
    fn nonuniform_window_reductions_include_both_interpolated_ends() -> Result<()> {
        // Clipping leaves a unit ramp 1..3 followed by a half-slope fall 3..2.
        let samples = [(0., 0.), (3., 3.), (9., 0.)];
        for (op, expected) in [
            ("avg", 2.25),
            ("integ", 9.),
            ("rms", (16_f64 / 3.).sqrt()),
            ("min", 1.),
            ("max", 3.),
            ("min_at", 1.),
            ("max_at", 3.),
            ("pp", 2.),
        ] {
            let actual = transient_value(&format!("{op} v(a) from=1 to=5"), &samples)?;
            assert!((actual - expected).abs() < 1e-14, "{op}: {actual}");
        }
        for op in ["avg v(a) from=1 from=2", "min v(a) to=3 to=4"] {
            assert!(transient_value(op, &samples)
                .unwrap_err()
                .to_string()
                .contains("duplicate"));
        }
        for op in ["avg v(a)", "rms v(a)", "max v(a)"] {
            assert_unresolved(
                op,
                &[(0., 1.), (2., 2.), (1., 1.)],
                "encountered decreasing transient timestamps",
            );
        }
        Ok(())
    }

    #[test]
    fn tran_and_ac_rms_keep_finite_values_at_extreme_scales() -> Result<()> {
        for op in ["tran m rms v(a)", "ac m rms vm(a)"] {
            let spec = Measure::parse(op, str::to_owned, str::to_owned, crate::expr::scalar)?;
            for scale in [1e-220, 1e200] {
                let mut acc = spec.accumulator();
                for t in [1., 10., 100.] {
                    acc.record(t, [scale * t, 0.]);
                }
                // Integral of f^2 from 1 to 100, divided by 99.
                let expected = (10101_f64 / 3.).sqrt() * scale;
                assert!((acc.finish()?.1 / expected - 1.).abs() < 1e-14);
            }
        }
        Ok(())
    }

    #[test]
    fn ac_window_uses_a_continuous_phase_through_the_branch_cut() -> Result<()> {
        for (op, expected) in [
            ("avg", 190.),
            ("integ", 760.),
            ("rms", (190_f64.powi(2) + 400. / 3.).sqrt()),
        ] {
            let spec = Measure::parse(
                &format!("ac m {op} vp(a)"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            for grid in [
                &[(1., 170.), (5., -150.)][..],
                &[(1., 170.), (3., -170.), (5., -150.)],
            ] {
                let mut acc = spec.accumulator();
                for &(f, phase) in grid {
                    acc.record(f, [phase, 0.]);
                }
                assert!((acc.finish()?.1 - expected).abs() < 1e-12, "{op}");
            }
        }
        Ok(())
    }

    #[test]
    fn ac_db_windows_and_derivatives_match_find_next_to_zero() -> Result<()> {
        // Magnitude grows linearly from zero to one. The integrals of
        // ln(x) and ln(x)^2 on [0,1] are -1 and 2 respectively.
        let k = 20. / std::f64::consts::LN_10;
        for (op, expected) in [
            ("min vdb(a) from=2 to=4", k * 0.25_f64.ln()),
            ("max vdb(a) from=2 to=4", k * 0.75_f64.ln()),
            ("avg vdb(a)", -k),
            ("integ vdb(a)", -4. * k),
            ("avg vdb(a) from=3 to=5", k * (2_f64.ln() - 1.)),
            ("rms vdb(a)", k * 2_f64.sqrt()),
            ("deriv vdb(a) at=3", k / 2.),
            ("deriv vdb(a) when vm(a)=0.5", k / 2.),
        ] {
            let spec = Measure::parse(
                &format!("ac m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            acc.record(1., [f64::NEG_INFINITY, 0.]);
            acc.record(5., [0., 1.]);
            assert!((acc.finish()?.1 - expected).abs() < 1e-12, "{op}");
        }
        Ok(())
    }

    #[test]
    fn rounded_interior_crossing_retains_local_value_and_slope() -> Result<()> {
        let base = 2_f64.powi(52);
        for (op, expected) in [
            ("ac m find vp(a) when vm(b)=0.75", -175.),
            ("ac m find vr(a) when vm(b)=0.75", -85.),
            ("tran m deriv v(a) when v(b)=0.75", -340.),
        ] {
            let spec = Measure::parse(op, str::to_owned, str::to_owned, crate::expr::scalar)?;
            let mut acc = spec.accumulator();
            acc.record(base, [170., 0.]);
            acc.record(base + 1., [-170., 1.]);
            acc.record(base + 1., [0., 1.]);
            assert_eq!(acc.finish()?.1, expected, "{op}");
        }
        Ok(())
    }

    #[test]
    fn find_and_when_report_out_of_range_and_missing_hits() {
        let samples = [(0., 0.), (1., 1.)];
        assert_unresolved("find v(a) at=2", &samples, "outside the sampled range");
        for op in ["when v(a)=1 rise=2", "find v(a) when v(a)=1 fall=last"] {
            assert_unresolved(op, &samples, "did not reach the requested crossing");
        }
        assert!(Measure::parse(
            "tran m find v(a) at=NaN",
            str::to_owned,
            str::to_owned,
            |s| Ok(s.parse()?)
        )
        .is_err());
    }

    #[test]
    fn ac_half_turn_tie_preserves_the_sign_of_the_sampled_change() -> Result<()> {
        let spec = Measure::parse(
            "ac m avg vp(a)",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        for sign in [1., -1.] {
            let mut acc = spec.accumulator();
            for (f, phase) in [(1., 0.), (2., sign * 180.), (3., 0.)] {
                acc.record(f, [phase, 0.]);
            }
            assert_eq!(acc.finish()?.1, sign * 90.);
        }
        Ok(())
    }

    #[test]
    fn ac_zero_db_chord_retains_the_crossing_offset_for_all_operations() -> Result<()> {
        let base = 2_f64.powi(52);
        for (op, expected) in [
            ("trig at=4503599627370496 targ vdb(b) val=-20", 0.1),
            ("find vm(a) when vdb(b)=-20", 0.1),
            ("find vdb(a) when vdb(b)=-20", -20.),
            (
                "deriv vdb(a) when vdb(b)=-20",
                200. / std::f64::consts::LN_10,
            ),
        ] {
            let spec = Measure::parse(
                &format!("ac m {op}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            let mut acc = spec.accumulator();
            let magnitude = op.starts_with("find vm");
            acc.record(
                base,
                [
                    if magnitude { 0. } else { f64::NEG_INFINITY },
                    f64::NEG_INFINITY,
                ],
            );
            acc.record(base + 1., [f64::from(magnitude), 0.]);
            assert!((acc.finish()?.1 - expected).abs() < 1e-12, "{op}");
        }
        Ok(())
    }
}
