//! Streaming measurements over transient endpoints and DC/AC sweep points.
pub(super) mod checkpoint;
use crate::{deck::Probe, scaled::Scaled, Result};
use zams_solve::{Circuit, DenseStep, Node, Quadratic, GROUND};

#[derive(Clone, Debug)]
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
        let kind = kind.to_ascii_lowercase();
        let (access, component) = match kind.as_str() {
            access @ ("v" | "i") => (access, Component::Real),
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
    pub(super) fn bind_names(&mut self, deck: &crate::deck::LoadedDeck) -> Result<()> {
        let bind_node = |name: &mut String| -> Result<()> {
            if name.contains(['.', '%']) {
                *name = deck.node_name(name)?.to_owned();
            }
            Ok(())
        };
        match &mut self.probe {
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
            Probe::Current(name) => format!("i({})", deck.display_name(name)),
            Probe::Voltage(_) => self.label(),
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
    FindWhen(Signal, Edge),
    Deriv(Signal, f64),
    DerivWhen(Signal, Edge),
    Window(String, Signal, f64, f64),
    Supply(Supply),
    Delay(Trigger, Trigger),
    When(Edge),
}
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
    fn hit(&self, arc: SignalArc, count: &mut u64) -> Option<f64> {
        match self {
            Self::At(at) => arc.contains(*at).then_some(*at),
            Self::Crossing(e) => e.hit(arc, count),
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
    fn hit(&self, arc: SignalArc, count: &mut u64) -> Option<f64> {
        let SignalArc { x, y, .. } = arc;
        let rise = x < self.level && y >= self.level && self.direction != "fall";
        let fall = x > self.level && y <= self.level && self.direction != "rise";
        if !rise && !fall {
            return None;
        }
        let mut hit = if let Some((zero, other, db)) = arc.zero_magnitude(self.probe.component) {
            // A zero magnitude is -inf dB. Interpolate the magnitude relative
            // to the finite endpoint instead of taking a difference of infinities.
            interpolate(zero, other, 10_f64.powf((self.level - db) / 20.))
        } else {
            arc.crossing(self.level)
        };
        if hit < self.delay {
            // TD is inclusive. Allow one rounding step for an interpolated
            // crossing, without moving a sampled hit or leaving the segment.
            if y == self.level || hit.next_up() != self.delay || !arc.contains(self.delay) {
                return None;
            }
            hit = self.delay;
        }
        *count += 1;
        self.count.is_none_or(|n| n == *count).then_some(hit)
    }
}
impl Measure {
    pub(super) fn default_tran_start(&mut self, start: f64) {
        match &mut self.kind {
            Kind::Window(_, _, from, _) | Kind::Supply(Supply { from, .. })
                if self.analysis == "tran" && *from == f64::NEG_INFINITY =>
            {
                *from = start;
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
        // Fold keywords, leaving numeric suffixes and probe arguments for
        // the caller's language and name resolution rules.
        let words: Vec<_> = crate::front::tokens(s)?
            .into_iter()
            .filter(|s| *s != "=")
            .map(|s| {
                if s.bytes().all(|b| b.is_ascii_alphabetic()) {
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
        let probe = |s: &str| Signal::parse(s, analysis, &node, &branch);
        let kind = match (*op, tail) {
            ("deriv", [p, "at", t]) => Kind::Deriv(probe(p)?, value(t)?),
            (op @ ("deriv" | "find"), [p, "when", q, level, opts @ ..]) => {
                let mut fields = vec![*q, "val", *level];
                fields.extend_from_slice(opts);
                let edge = Edge::parse(&fields, &probe, &value)?;
                if op == "find" {
                    Kind::FindWhen(probe(p)?, edge)
                } else {
                    Kind::DerivWhen(probe(p)?, edge)
                }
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
            name: name.to_ascii_lowercase(),
            analysis: analysis.to_string(),
            kind,
        })
    }
    pub(super) fn bind_names(&mut self, deck: &crate::deck::LoadedDeck) -> Result<()> {
        match &mut self.kind {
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
            dc_window: None,
        }
    }
}
pub struct Reading<'a> {
    nodes: [(Node, Node, Component); 2],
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
        if !matches!(e.kind, 'v' | 'i')
            || e.args.len() < 7
            || !matches!(e.args[0].as_str(), "sffm" | "am")
        {
            continue;
        }
        let args = e.args[1..]
            .iter()
            .map(|v| crate::expr::scalar(v))
            .collect::<Result<Vec<_>>>()?;
        let td = args[5];
        if td > 0. && td <= stop {
            let wave = zams_solve::AnalyticWaveform::parse(&e.args[0], &args, step, stop)?;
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
                let (mut part, _) = sim.step(left)?;
                if part.end == left {
                    part.end = step.end;
                    step = part;
                    break;
                }
                for reading in &mut *readings {
                    reading.sample_step(&part, sim);
                }
                observe_part(sim, &part, readings)?;
            }
            sim.restore(&after)?;
        }
    }
    for reading in readings {
        reading.sample_step(&step, sim);
    }
    Ok((step, jump))
}

pub(crate) struct Accumulator<'a> {
    spec: &'a Measure,
    prev: Option<Sample>,
    result: Option<f64>,
    edges: [Option<f64>; 2],
    counts: [u64; 2],
    duration: f64,
    // DC lists can reverse, revisit a bias, and span the entire f64 range.
    // Transient checkpoints use the ordinary running area and duration above.
    dc_window: Option<DcWindow>,
}

#[derive(Default)]
struct DcWindow {
    length: Scaled,
    area: Scaled,
}

impl DcWindow {
    fn add(&mut self, a: f64, b: f64, u: f64, v: f64, squared: bool) {
        if a == b {
            return;
        }
        let length = Scaled::new(b).add(Scaled::new(-a));
        let (u, v) = (Scaled::new(u), Scaled::new(v));
        let mean = if squared {
            u.mul(u).add(u.mul(v)).add(v.mul(v)).div(Scaled::new(3.))
        } else {
            u.add(v).mul(Scaled::new(0.5))
        };
        self.length = self.length.add(length);
        self.area = self.area.add(length.mul(mean));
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
                t0: t,
                t: time,
                x: x[i],
                y: y[i],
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

    pub fn sample_step(&mut self, step: &zams_solve::DenseStep, sim: &zams_solve::Simulator) {
        if matches!(self.accumulator.spec.kind, Kind::Supply(_)) {
            self.sample_dense(step, [0., 1.], [step.start, step.end]);
            return;
        }
        if sim.config.method == zams_solve::Method::SpiceTrap
            && matches!(&self.accumulator.spec.kind, Kind::Window(op, signal, ..)
                if matches!(op.as_str(), "integ" | "avg") && matches!(signal.probe, Probe::Current(_)))
        {
            // Keep the incoming endpoint until the next step so we can
            // distinguish a switch jump from a continuous source corner.
            // The trap restart advances charge by h * I_end (backward Euler).
            // A chord from the instantaneous turn-on spike adds fictitious
            // charge when the switch RC time is much shorter than h.
            let first = self.values(|n| (zams_solve::voltage(&step.first, n), 0.));
            let last = self.values(|n| (zams_solve::voltage(&step.last, n), 0.));
            let jumped = self
                .accumulator
                .prev
                .is_some_and(|(t, v)| t == step.start && v != first);
            let left = if jumped && step.method == zams_solve::Method::BackwardEuler {
                last
            } else {
                first
            };
            self.record(step.start, left);
            self.record(step.end, last);
            return;
        }
        for (time, state) in accepted_samples(step, sim) {
            let values = self.values(|n| (zams_solve::voltage(state, n), 0.));
            if self.accumulator.prev != Some((time, values)) {
                self.record(time, values);
            }
        }
    }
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

/// A monotone sub-arc. In local coordinates s in [0,1], the quadratic
/// differs from its endpoint chord by curvature * s * (s - 1).
#[derive(Clone, Copy)]
struct SignalArc {
    t0: f64,
    t: f64,
    x: f64,
    y: f64,
    curvature: f64,
}

impl SignalArc {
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

    fn find(self, time: f64, component: Component) -> f64 {
        if let Some((zero, other, db)) = self.zero_magnitude(component) {
            return db + 20. * fraction(zero, other, time).log10();
        }
        self.at(time)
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

    fn slope(self, time: f64) -> f64 {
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

    fn crossing(self, level: f64) -> f64 {
        let Self {
            t0,
            t,
            x,
            y,
            curvature,
        } = self;
        if curvature == 0. || t0 == t || y == level {
            return crossing_coordinate(t0, t, x, y, level);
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
        interpolate(start, end, 2. * d / (b + b.mul_add(b, 4. * a * d).sqrt()))
    }

    fn integral(self, dt: f64, u: f64, v: f64, squared: bool) -> f64 {
        if self.curvature == 0. {
            return if squared {
                dt * (u * u + u * v + v * v) / 3.
            } else {
                dt * (u + v) * 0.5
            };
        }
        // Evaluate in the clipped arc's local coordinates to avoid rounding
        // quadrature abscissas to an endpoint at large absolute times.
        let k = self.curvature * (dt / (self.t - self.t0)).powi(2);
        let mid = 0.5 * (u + v) - 0.25 * k;
        if squared {
            // Three-point Gauss-Legendre is exact through degree five.
            let offset = (3_f64 / 5.).sqrt() * 0.5 * (v - u);
            let center = 0.5 * (u + v) - 0.1 * k;
            dt * (5. * (center - offset).powi(2)
                + 8. * mid.powi(2)
                + 5. * (center + offset).powi(2))
                / 18.
        } else {
            dt * (u + 4. * mid + v) / 6.
        }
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
            Kind::Supply(s) => overlaps(0, s.from, s.to),
            Kind::Find(_, t) | Kind::Deriv(_, t) => overlaps(0, *t, *t),
            Kind::When(e) => overlaps(1, e.level, e.level),
            Kind::DerivWhen(_, e) | Kind::FindWhen(_, e) => overlaps(2, e.level, e.level),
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
        let sample = (t, y);
        self.record_segment(self.prev.unwrap_or(sample), sample);
        self.prev = Some(sample);
    }

    // Equal times with different values represent an instantaneous crossing.
    pub(crate) fn record_segment(&mut self, (t0, x): Sample, (t, y): Sample) {
        self.record_arcs(std::array::from_fn(|i| SignalArc {
            t0,
            t,
            x: x[i],
            y: y[i],
            curvature: 0.,
        }));
    }

    fn record_arcs(&mut self, arcs: [SignalArc; 2]) {
        let arc = arcs[0];
        let SignalArc { t0, t, x, y, .. } = arc;
        match &self.spec.kind {
            Kind::Supply(s) => {
                if let Some((dt, bounds)) = s.clip(t0, t) {
                    self.add_supply(
                        s.integral(dt, bounds, |f| arcs.map(|arc| interpolate(arc.x, arc.y, f))),
                        dt,
                    );
                }
            }
            Kind::Deriv(_, time) => {
                let time = *time;
                if t == t0 && t == time && x != y && self.edges[0].is_none() {
                    // Remember the jump so the outgoing chord cannot supply a slope.
                    self.edges[0] = Some(t);
                    self.result = None;
                } else if self.edges[0].is_none()
                    && self.result.is_none()
                    && t != t0
                    && arc.contains(time)
                {
                    self.result = Some(arc.slope(time));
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
                    self.result = Some(arc.find(time, signal.component));
                }
            }
            Kind::Window(op, _, from, to) => {
                let (a, b) = (from.max(t0.min(t)), to.min(t0.max(t)));
                if a > b {
                    return;
                }
                let (u, v) = (arc.at(a), arc.at(b));
                // Each DC traversal contributes its clipped length, including
                // return legs. Normalize only after accumulating all legs.
                if self.spec.analysis == "dc" && matches!(op.as_str(), "integ" | "avg" | "rms") {
                    self.dc_window.get_or_insert_with(DcWindow::default).add(
                        a,
                        b,
                        u,
                        v,
                        op == "rms",
                    );
                    return;
                }
                let dt = if t >= t0 { b - a } else { a - b };
                let last = self.result.unwrap_or(0.);
                self.result = Some(match op.as_str() {
                    "min" => self.result.unwrap_or(u).min(u).min(v),
                    "max" => self.result.unwrap_or(u).max(u).max(v),
                    _ if dt == 0. => last,
                    _ => last + arc.integral(dt, u, v, op == "rms"),
                });
                self.duration += dt;
            }
            Kind::Delay(a, b) => {
                for (i, edge) in [a, b].into_iter().enumerate() {
                    if let Some(hit) = edge.hit(arcs[i], &mut self.counts[i]) {
                        self.edges[i] = Some(hit);
                    }
                }
                self.result = self.edges[0].zip(self.edges[1]).map(|(a, b)| b - a);
            }
            Kind::When(e) => {
                if let Some(hit) = e.hit(arc, &mut self.counts[0]) {
                    self.result = Some(hit);
                }
            }
            Kind::FindWhen(signal, e) => {
                if let Some(hit) = e.hit(arcs[1], &mut self.counts[1]) {
                    // On a linear chord map the trigger straight to the output.
                    // Rounding an intermediate sweep coordinate can move an
                    // interior crossing to an endpoint at a large DC offset.
                    let trigger = arcs[1];
                    self.result = Some(
                        if t0 != t
                            && self.spec.analysis != "ac"
                            && arc.curvature == 0.
                            && trigger.curvature == 0.
                        {
                            crossing_coordinate(x, y, trigger.x, trigger.y, e.level)
                        } else {
                            arc.find(hit, signal.component)
                        },
                    );
                }
            }
            Kind::DerivWhen(_, e) => {
                if let Some(hit) = e.hit(arcs[1], &mut self.counts[1]) {
                    self.edges[0] = Some(hit);
                    self.result = (t0 != t).then(|| arc.slope(hit));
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

    fn value(&self) -> Option<f64> {
        if let (Some(window), Kind::Window(op, ..)) = (&self.dc_window, &self.spec.kind) {
            return window.value(op);
        }
        let v = self.result?;
        // A point can supply an extremum or zero area, but has no mean.
        let mean = || (self.duration != 0.).then(|| v / self.duration);
        match &self.spec.kind {
            Kind::Window(op, ..) if op == "rms" => mean().map(f64::sqrt),
            Kind::Window(op, ..) if op == "avg" => mean(),
            Kind::Supply(s) if s.average => mean(),
            _ => Some(v),
        }
    }
    pub fn finish(&self) -> Result<(&str, f64)> {
        self.value()
            .filter(|v| v.is_finite())
            .map(|v| (self.spec.name.as_str(), v))
            .ok_or_else(|| format!("measurement {} did not resolve", self.spec.name).into())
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
}
