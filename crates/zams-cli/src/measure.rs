//! Streaming measurements over transient endpoints and DC/AC sweep points.
mod ac;
pub(super) mod checkpoint;
use crate::probe_core::{
    interpolate, intersection, phase_near, ArcKind, Component, Direction, Reduction, Signal,
    SignalArc, Window,
};
use crate::{
    analysis::op::Signals,
    deck::{LoadedDeck, Probe},
    expr::Expr,
    wave::raw::{self, BoundSignal, Observable, SampleLaw},
    Result,
};
use zams_solve::{Circuit, DenseStep, Node, Quadratic, GROUND};

const DECK_ANALYSES: [&str; 3] = ["tran", "dc", "ac"];

pub(super) fn plot_analysis(plot: &str) -> &str {
    if plot == "op" {
        "dc"
    } else {
        plot
    }
}

// Other plots contribute names for PARAM, but never bind their operands here.
pub(super) fn declaration_only(target: &str, plot: &str) -> bool {
    let active = plot_analysis(plot);
    target != active && DECK_ANALYSES.contains(&target) && DECK_ANALYSES.contains(&active)
}

#[derive(PartialEq)]
pub struct Measure {
    pub(crate) origin: Option<zams_solve::SourceLine>,
    pub name: String,
    pub analysis: String,
    kind: Kind,
    par: Option<Box<Expressions>>,
    tran_start: f64,
    radians: bool,
}

// Both incremental cache keys and saved accumulator state use this
// representation. A source location is only for diagnostics.
impl std::fmt::Debug for Measure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self {
            origin: _,
            name,
            analysis,
            kind,
            par,
            tran_start,
            radians,
        } = self;
        let mut debug = f.debug_struct("Measure");
        if let Some(expressions) = par {
            debug.field("par", expressions);
        }
        debug
            .field("name", name)
            .field("analysis", analysis)
            .field("kind", kind)
            .field("tran_start", tran_start)
            .field("radians", radians)
            .finish()
    }
}

// All PAR operands of one measurement share an input vector. Keep the
// expression and its bound names in the checkpoint identity.
#[derive(Debug, Default, PartialEq)]
struct Expressions {
    inputs: Vec<Signal>,
    outputs: Vec<(usize, Expr)>,
}

fn par_body(text: &str) -> Option<&str> {
    let (name, body) = text.strip_suffix(')')?.split_once('(')?;
    name.eq_ignore_ascii_case("par").then_some(body)
}

impl Measure {
    pub(crate) fn integrated_current(&self) -> Option<usize> {
        match &self.kind {
            Kind::Supply(_) => Some(1),
            Kind::Window(Reduction::Integ | Reduction::Avg, signal, ..)
                if matches!(signal.probe, Probe::Current(_)) =>
            {
                Some(0)
            }
            _ => None,
        }
    }

    pub(crate) fn wire_objective(&self) -> Result<(Signal, f64, bool)> {
        if let Kind::Find(signal, hz) = &self.kind {
            if self.analysis == "ac" {
                return Ok((signal.clone(), *hz, self.result_radians()));
            }
        }
        Err(format!("non-differentiable or unsupported wire measure {} (expected AC FIND at a fixed frequency)",self.name).into())
    }
}

#[derive(Debug, PartialEq)]
enum Kind {
    Param(Expr, Vec<String>),
    Find(Signal, f64),
    FindWhen(Signal, Edge, Option<Box<WhenRhs>>),
    Deriv(Signal, f64),
    DerivWhen(Signal, Edge, Option<Box<WhenRhs>>),
    Window(Reduction, Signal, f64, f64),
    Supply(Supply),
    Delay(Trigger, Trigger),
    When(Edge, Option<Box<WhenRhs>>),
}

// A WHEN expression may refer to its left operand and one more probe.
// FIND and DERIV have an independent output probe.
#[derive(Debug, PartialEq)]
struct WhenRhs {
    signal: Option<Signal>,
    expr: Expr,
    text: String,
}

// Keep the scale of a voltage subtraction until its trigger level is
// known. Only trigger samples are snapped, never the measured output.
#[derive(Clone, Copy, Default, PartialEq)]
pub(crate) struct Operand {
    pub value: f64,
    pub scale: f64,
}

impl Operand {
    pub(crate) fn sample(law: SampleLaw, p: f64, n: f64) -> Self {
        Self {
            value: law.value(p - n),
            scale: if matches!(law, SampleLaw::Difference) {
                p.abs().max(n.abs())
            } else {
                0.
            },
        }
    }

    fn trigger(self, level: f64, kind: ArcKind) -> f64 {
        if self.scale > self.value.abs().max(level.abs())
            && (self.value - level).abs() <= kind.roundoff(self.scale)
        {
            level
        } else {
            self.value
        }
    }
}

impl WhenRhs {
    fn parse(
        text: &str,
        lhs: &Signal,
        probe: &impl Fn(&str) -> Result<Signal>,
        value: &impl Fn(&str) -> Result<f64>,
    ) -> Result<Self> {
        // Preserve case-sensitive island names in a direct probe, just as
        // on the left side. General SPICE expressions fold identifiers.
        if text.starts_with('@')
            || par_body(text).is_some()
            || Signal::supports(text, "tran")
            || text.starts_with("d(")
            || text.starts_with("D(")
        {
            if let Ok(signal) = probe(text) {
                return Ok(Self {
                    signal: Some(signal),
                    expr: Expr::Input(1),
                    text: text.into(),
                });
            }
        }
        let mut signal = None;
        let mut expr = Expr::parse_par(text, crate::expr::measurement_scalar, false)?;
        expr.bind(&mut |term| {
            let input = match term {
                Expr::Name(name) => return Ok(Expr::Number(value(name)?)),
                Expr::Voltage(p, n) if n == "0" => probe(&format!("v({p})"))?,
                Expr::Voltage(p, n) => probe(&format!("v({p},{n})"))?,
                Expr::Current(i) => probe(&format!("i({i})"))?,
                _ => return Err("expected a WHEN probe or parameter".into()),
            };
            if &input == lhs {
                return Ok(Expr::Input(0));
            }
            if signal.as_ref().is_some_and(|other| other != &input) {
                return Err("WHEN supports up to two distinct probes".into());
            }
            signal = Some(input);
            Ok(Expr::Input(1))
        })?;
        Ok(Self {
            signal,
            expr,
            text: text.into(),
        })
    }

    fn comparison(&self, t: f64, lhs: Operand, other: Operand, kind: ArcKind) -> [f64; 2] {
        let inputs = [lhs.value, other.value];
        let target = self.expr.value(&inputs, t);
        // Cancellation can occur in the probe or in the expression itself.
        // A replayed single-ended probe has only its value for scale.
        let slope = self.expr.eval(&inputs, t, 1).1;
        let rhs_band = kind.roundoff(other.scale.max(other.value.abs())) * slope.abs();
        let x = if kind.level_equal(lhs.value, target)
            || (rhs_band.is_finite() && (lhs.value - target).abs() <= rhs_band)
        {
            target
        } else {
            lhs.trigger(target, kind)
        };
        [x, target]
    }
}

impl Kind {
    fn signals_mut(&mut self) -> [Option<&mut Signal>; 3] {
        match self {
            Self::Param(..) => [None, None, None],
            Self::DerivWhen(p, e, rhs) | Self::FindWhen(p, e, rhs) => [
                Some(p),
                Some(&mut e.probe),
                rhs.as_mut().and_then(|r| r.signal.as_mut()),
            ],
            Self::Find(p, _) | Self::Deriv(p, _) | Self::Window(_, p, _, _) => {
                [Some(p), None, None]
            }
            Self::Delay(a, b) => [Some(a), Some(b), None].map(|t| match t {
                Some(Trigger::Crossing(e)) => Some(&mut e.probe),
                _ => None,
            }),
            Self::When(a, rhs) => [
                Some(&mut a.probe),
                rhs.as_mut().and_then(|r| r.signal.as_mut()),
                None,
            ],
            Self::Supply(s) => [s.voltage.as_mut(), Some(&mut s.current), None],
        }
    }

    fn edges_mut(&mut self) -> impl Iterator<Item = &mut Edge> {
        match self {
            Self::When(e, _) | Self::FindWhen(_, e, _) | Self::DerivWhen(_, e, _) => {
                [Some(e), None]
            }
            Self::Delay(a, b) => [a, b].map(|t| match t {
                Trigger::Crossing(e) => Some(e),
                Trigger::At(_) => None,
            }),
            _ => [None, None],
        }
        .into_iter()
        .flatten()
    }

    fn is_derivative_or_integral(&self) -> bool {
        matches!(self, Self::Deriv(..) | Self::DerivWhen(..)) || self.integral_bounds().is_some()
    }

    fn integral_bounds(&self) -> Option<(f64, f64)> {
        match self {
            Self::Window(Reduction::Integ, _, from, to) => Some((*from, *to)),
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

#[derive(Debug, PartialEq)]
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
        let (left, right) = intersection((t0, t1), (self.from, self.to))?;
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
        let samples = [mid - offset, mid, mid + offset].map(signals);
        let [l, m, r] = samples.map(|[v, i]| if self.voltage.is_some() { -v * i } else { -i });
        let area = dt * (5. * l + 8. * m + 5. * r) / 18.;
        if area.is_finite() {
            return area;
        }
        // The products or unnormalized sum can overflow even when the
        // delivered work fits. Keep the ordinary path's rounding unchanged.
        use crate::scaled::Scaled;
        let [l, m, r] = samples.map(|[v, i]| {
            let current = Scaled::new(-i);
            self.voltage
                .as_ref()
                .map_or(current, |_| Scaled::new(v).mul(current))
        });
        l.mul(Scaled::new(5.))
            .add(m.mul(Scaled::new(8.)))
            .add(r.mul(Scaled::new(5.)))
            .mul(Scaled::new(dt))
            .div(Scaled::new(18.))
            .value()
    }
}
#[derive(Debug, PartialEq)]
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
    fn unresolved(&self, count: u64, radians: bool) -> String {
        match self {
            Self::At(at) => format!("AT={at} outside the sampled range"),
            Self::Crossing(e) => {
                let direction = e.direction.to_ascii_uppercase();
                let requested = e.count.map_or_else(|| "LAST".into(), |n| n.to_string());
                let td = if e.start().is_finite() {
                    format!(" TD={}", e.start())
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
                    e.label(),
                    e.threshold(radians)
                )
            }
        }
    }
}
#[derive(Debug, PartialEq)]
struct Edge {
    probe: Signal,
    level: f64,
    direction: String,
    count: Option<u64>,
    delay: f64,
    from: f64,
    to: f64,
}
impl Edge {
    fn start(&self) -> f64 {
        self.delay.max(self.from)
    }

    fn label(&self) -> String {
        match &self.probe.probe {
            // Control operands retain the complete expression.
            Probe::Voltage(key) if key.contains('(') => key.clone(),
            _ if self.probe.component == Component::Phase => {
                self.probe.label().replacen('(', "p(", 1)
            }
            _ => self.probe.label(),
        }
    }

    fn threshold(&self, radians: bool) -> String {
        if self.probe.component != Component::Phase {
            self.level.to_string()
        } else if radians {
            format!("{} rad", self.level.to_radians())
        } else {
            format!("{} deg", self.level)
        }
    }

    fn parse(
        parts: &[&str],
        probe: &impl Fn(&str) -> Result<Signal>,
        clause: &str,
        mut parse_value: impl FnMut(&str, &str, &str) -> Result<f64>,
    ) -> Result<Self> {
        let (p, parts) = parts.split_first().ok_or("missing crossing probe")?;
        let probe = probe(p)?;
        let (mut from, mut to) = (None, None);
        let (mut level, mut selector, mut delay) = (None, None, None);
        for pair in parts.chunks(2) {
            let [key, value] = pair else {
                return Err("missing crossing option value".into());
            };
            match *key {
                "from" | "to" if clause == "when" => {
                    let slot = if *key == "from" { &mut from } else { &mut to };
                    let bound = parse_value(clause, key, value)?;
                    if !bound.is_finite() {
                        return Err(format!("non-finite crossing {key}").into());
                    }
                    if slot.replace(bound).is_some() {
                        return Err(format!("duplicate crossing option {key}").into());
                    }
                }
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
                            // Keep literal counts exact above 2^53. For evaluated
                            // operands the first out-of-range value is 2^64.
                            if let Ok(n) = s.parse::<std::num::NonZeroU64>() {
                                Some(n.get())
                            } else {
                                let n = parse_value(clause, key, s)?;
                                if !(1.0..u64::MAX as f64).contains(&n) || n.fract() != 0. {
                                    return Err("expected a positive crossing count or LAST".into());
                                }
                                Some(n as u64)
                            }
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
        let from = from.unwrap_or(f64::NEG_INFINITY);
        let to = to.unwrap_or(f64::INFINITY);
        if from > to {
            return Err("invalid measurement interval".into());
        }
        Ok(Self {
            probe,
            level,
            direction: direction.into(),
            count,
            delay: delay.unwrap_or(f64::NEG_INFINITY),
            from,
            to,
        })
    }
    fn hit(&self, arc: SignalArc, count: &mut u64, dc_scale: f64) -> Option<(f64, f64)> {
        let direction = match self.direction.as_str() {
            "rise" => Some(Direction::Rise),
            "fall" => Some(Direction::Fall),
            _ => None,
        };
        let (hit, residual) = arc.hit(
            self.level,
            self.probe.component,
            direction,
            self.delay,
            (self.from, self.to),
            dc_scale,
        )?;
        zams_cli::crossing_contract::select_occurrence(count, self.count).then_some((hit, residual))
    }
}
impl Measure {
    // The short-arc interpolator works in degrees. Convert edge thresholds
    // on entry and phase-valued results before publishing scalar slots.
    pub(crate) fn phase_radians(&mut self) {
        if self.analysis != "ac" || self.radians {
            return;
        }
        self.radians = true;
        for edge in self.kind.edges_mut() {
            if edge.probe.component == Component::Phase {
                edge.level = edge.level.to_degrees();
            }
        }
    }

    // A crossing can use a phase threshold and return a frequency.
    fn result_radians(&self) -> bool {
        self.radians
            && match &self.kind {
                Kind::Window(Reduction::MinAt | Reduction::MaxAt, ..) => false,
                Kind::Find(..)
                | Kind::FindWhen(..)
                | Kind::Deriv(..)
                | Kind::DerivWhen(..)
                | Kind::Window(..) => {
                    self.signals()[0].is_some_and(|p| p.component == Component::Phase)
                }
                _ => false,
            }
    }

    pub(crate) fn on_vectors(
        &self,
        axis: &[f64],
        outer: &[f64],
        mut read: impl FnMut(&str, bool) -> Result<Vec<Operand>>,
        mut emit: impl FnMut(Option<f64>, MeasOutcome),
    ) -> Result<()> {
        if !outer.is_empty() && outer.len() != axis.len() {
            return Err("outer sweep length differs from scale".into());
        }
        if let Kind::Param(expr, names) = &self.kind {
            if outer.is_empty() {
                emit(None, self.accumulator().finish().into());
                return Ok(());
            }
            // Earlier measurements on this plot have one value per curve.
            // A PARAM expression reads the corresponding entry of each.
            let curves = outer.chunk_by(|a, b| a == b);
            let count = curves.clone().count();
            let columns = names
                .iter()
                .map(|name| read(name, false))
                .collect::<Result<Vec<_>>>()?;
            if columns.iter().any(|c| c.len() != count) {
                return Err("PARAM requires one value per outer bias".into());
            }
            let mut inputs = vec![0.; columns.len()];
            for (i, curve) in curves.enumerate() {
                for (value, column) in inputs.iter_mut().zip(&columns) {
                    *value = column[i].value;
                }
                let x = expr.value(&inputs, 0.);
                let outcome = if x.is_finite() {
                    MeasOutcome::Resolved(x)
                } else {
                    MeasOutcome::Unresolved(format!("measurement {} did not resolve", self.name))
                };
                emit(Some(curve[0]), outcome);
            }
            return Ok(());
        }
        let mut columns = [vec![], vec![], vec![]];
        for (column, signal) in columns.iter_mut().zip(self.signals()) {
            if let Some(signal) = signal {
                let Probe::Voltage(key) = &signal.probe else {
                    return Err("expected vector operand".into());
                };
                *column = read(key, signal.component == Component::Phase)?;
                if column.len() != 1 && column.len() != axis.len() {
                    return Err("measurement vector length differs from scale".into());
                }
            }
        }
        // Evaluate each operand once for the whole plot, but start a fresh
        // window and crossing history at each change of the outer bias.
        let mut acc = self.accumulator();
        for (i, &t) in axis.iter().enumerate() {
            if i > 0 && outer.get(i) != outer.get(i - 1) {
                emit(outer.get(i - 1).copied(), acc.finish().into());
                acc = self.accumulator();
            }
            let probes = columns.each_ref().map(|column| match column.as_slice() {
                [] => Operand::default(),
                [v] => *v,
                v => v[i],
            });
            acc.record(t, self.project_operands(t, probes));
        }
        emit(outer.last().copied(), acc.finish().into());
        Ok(())
    }

    pub(crate) fn is_derivative(&self) -> bool {
        matches!(self.kind, Kind::Deriv(..) | Kind::DerivWhen(..))
    }

    pub(super) fn needs_projection(&self, curved_waveforms: bool) -> bool {
        // Even a linear ramp can produce a discontinuous PAR result.
        (curved_waveforms || self.par.is_some())
            && self.analysis == "tran"
            && matches!(self.kind, Kind::Find(..) | Kind::Window(..))
            && !self.uses_scaled_window()
    }

    fn uses_scaled_window(&self) -> bool {
        matches!(&self.kind, Kind::Window(op, ..) if op.uses_integral())
    }

    pub(super) fn default_tran_start(&mut self, start: f64) {
        if self.analysis != "tran" {
            return;
        }
        self.tran_start = start;
        if let Kind::Window(_, _, from, _) | Kind::Supply(Supply { from, .. }) = &mut self.kind {
            *from = from.max(start);
        }
        for edge in self.kind.edges_mut() {
            edge.delay = edge.delay.max(start);
        }
    }

    pub fn parse(
        s: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
        value: impl Fn(&str) -> Result<f64>,
    ) -> Result<Self> {
        Self::parse_with_roles(
            s,
            node,
            branch,
            |_| Err("PAR requires a deck measurement".into()),
            |_, _| move |_, _, s| value(s),
        )
    }

    // Bind the normalized measurement identity once. A numeric operand is
    // identified by its clause and keyword, independent of option order.
    pub(super) fn parse_with_roles<F>(
        s: &str,
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
        mut parse_par: impl FnMut(&str) -> Result<Expr>,
        bind: impl FnOnce(&str, &str) -> F,
    ) -> Result<Self>
    where
        F: Fn(&str, &str, &str) -> Result<f64>,
    {
        let mut spec = Self::parse_operands(s, bind, |s, analysis| {
            if par_body(s).is_some() {
                // Keep the full label for crossing diagnostics. The expression
                // is bound once the grammar has assigned its operand slot.
                return Ok(Signal {
                    probe: Probe::Device(s.to_owned()),
                    negative: None,
                    component: Component::Real,
                });
            }
            Self::probe(s, analysis, &node, &branch)
        })?;
        let mut par = Expressions::default();
        for (slot, signal) in spec.kind.signals_mut().into_iter().enumerate() {
            let Some(Signal {
                probe: Probe::Device(label),
                component,
                ..
            }) = signal
            else {
                continue;
            };
            let Some(body) = par_body(label) else {
                continue;
            };
            let mut expr = parse_par(body)?;
            // Only a projection of the entire PAR operand carries its units.
            // Arithmetic such as vp(a) + 180 remains a scalar expression.
            if let Expr::Call(name, _) = &expr {
                *component = Signal::component(name, &spec.analysis).unwrap_or(Component::Real);
            }
            expr.bind(&mut |term| {
                let (probe, negative) = match term {
                    Expr::Voltage(p, n) => (Probe::Voltage(p.clone()), Some(n.clone())),
                    Expr::Current(branch) => (Probe::Current(branch.clone()), None),
                    _ => return Err("unbound PAR operand".into()),
                };
                par.inputs.push(Signal {
                    probe,
                    negative,
                    component: Component::Real,
                });
                Ok(Expr::Input(par.inputs.len() - 1))
            })?;
            par.outputs.push((slot, expr));
        }
        if !par.outputs.is_empty() {
            spec.par = Some(Box::new(par));
        }
        Ok(spec)
    }

    /// The VM resolves operands against a completed plot, including vectors
    /// that do not correspond to circuit unknowns. Keep the same grammar,
    /// interpolation, windows and crossing counters as native measurements.
    pub(crate) fn control(
        analysis: &str,
        body: &str,
        value: impl Fn(&str) -> Result<f64>,
    ) -> Result<Self> {
        // Only a call spanning the entire operand carries its component.
        // Accept db(v(out)), but keep vdb(out)*v(in) as ordinary arithmetic.
        fn single_call(operand: &str) -> Option<&str> {
            let (function, args) = operand.strip_suffix(')')?.split_once('(')?;
            let depth = args.bytes().try_fold(0usize, |depth, c| match c {
                b'(' => Some(depth + 1),
                b')' => depth.checked_sub(1),
                _ => Some(depth),
            })?;
            (depth == 0).then_some(function)
        }

        let mode = match analysis {
            "op" | "noise" => "dc",
            _ => analysis,
        };
        Self::parse_operands(
            &format!("{mode} {body}"),
            |_, _| move |_, _, s| value(s),
            |operand, analysis| {
                let name = operand.to_ascii_lowercase();
                let component = match (analysis, single_call(&name)) {
                    // cph already yields a continuous vector in the selected
                    // units. Only principal angles need short-arc unwrapping.
                    ("ac", Some("vp" | "ip" | "ph" | "phase" | "arg")) => Component::Phase,
                    ("ac", Some("vdb" | "idb" | "db" | "db20")) => Component::Decibels,
                    _ => Component::Real,
                };
                Ok(Signal {
                    probe: Probe::Voltage(name),
                    negative: None,
                    component,
                })
            },
        )
    }

    pub(super) fn probe(
        s: &str,
        analysis: &str,
        node: &impl Fn(&str) -> String,
        branch: &impl Fn(&str) -> String,
    ) -> Result<Signal> {
        if s.contains('@') {
            if let Observable::Device { device, param } = Observable::parse(s)? {
                return Ok(Signal {
                    probe: Probe::Device(format!("@{}[{param}]", branch(&device))),
                    negative: None,
                    component: Component::Real,
                });
            }
        }
        Signal::parse(s, analysis, node, branch)
    }

    pub(super) fn parse_operands<F>(
        s: &str,
        bind: impl FnOnce(&str, &str) -> F,
        operand: impl Fn(&str, &str) -> Result<Signal>,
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
        let (analysis, name, op, tail) = match w.as_slice() {
            [analysis, name, op, tail @ ..] if DECK_ANALYSES.contains(analysis) => {
                (analysis, name, op, tail)
            }
            _ => return Err("expected .meas tran|dc|ac NAME operation".into()),
        };
        let name = name.to_ascii_lowercase();
        let value = bind(analysis, &name);
        let probe = |s: &str| operand(s, analysis);
        let coordinate = |clause: &str, key: &str, s: &str| -> Result<f64> {
            let t = value(clause, key, s)?;
            if !t.is_finite() {
                return Err(format!("non-finite {} coordinate", key.to_ascii_uppercase()).into());
            }
            Ok(t)
        };
        let when = |p: &str, level: &str, opts: &[&str]| -> Result<_> {
            let mut fields = vec![p, "val", level];
            fields.extend_from_slice(opts);
            let mut rhs = None;
            let edge = Edge::parse(&fields, &probe, "when", |clause, key, text| {
                match value(clause, key, text) {
                    Err(_) if *analysis != "ac" && key == "val" => {
                        rhs = Some(Box::new(WhenRhs::parse(text, &probe(p)?, &probe, &|s| {
                            value(clause, key, s)
                        })?));
                        Ok(0.)
                    }
                    result => result,
                }
            })?;
            Ok((edge, rhs))
        };
        let kind = match (*op, tail) {
            ("param", [source]) => {
                // Fold deck parameters now, leaving only references to earlier
                // measurements for the reporting pass.
                let mut names = Vec::new();
                let expr = if let Ok(x) = value("", "param", source) {
                    Expr::Number(x)
                } else {
                    let mut expr = crate::front::measurement_expr(
                        source,
                        None,
                        crate::expr::measurement_scalar,
                    )?;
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
                let (edge, rhs) = when(q, level, opts)?;
                if op == "find" {
                    Kind::FindWhen(probe(p)?, edge, rhs)
                } else {
                    Kind::DerivWhen(probe(p)?, edge, rhs)
                }
            }
            ("find", [p, "at", t]) => Kind::Find(probe(p)?, coordinate("", "at", t)?),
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
                let (edge, rhs) = when(p, val, opts)?;
                Kind::When(edge, rhs)
            }
            (op, [p, opts @ ..]) => {
                let op = Reduction::parse(op).ok_or_else(|| format!("unsupported .meas {s}"))?;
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
                    if *analysis != "tran" || !matches!(op, Reduction::Integ | Reduction::Avg) {
                        return Err("p(...) requires .meas tran integ or avg".into());
                    }
                    let (volts, amps) = args
                        .rsplit_once(',')
                        .ok_or("expected p(node[,ref],branch)")?;
                    Kind::Supply(Supply {
                        aperture_rail: false,
                        voltage: Some(probe(&format!("v({volts})"))?),
                        current: probe(&format!("i({amps})"))?,
                        average: op == Reduction::Avg,
                        from,
                        to,
                    })
                } else {
                    Kind::Window(op, probe(p)?, from, to)
                }
            }
            _ => return Err(format!("unsupported .meas {s}").into()),
        };
        Ok(Self {
            name,
            analysis: analysis.to_string(),
            kind,
            par: None,
            origin: None,
            tran_start: f64::NEG_INFINITY,
            radians: false,
        })
    }
    // Dots can be part of a local measurement name. Qualify PARAM references
    // while the actual instance path is still available.
    pub(super) fn qualify(&mut self, path_to: impl Fn(&str) -> String) {
        self.name = path_to(&self.name);
        if let Kind::Param(_, names) = &mut self.kind {
            for name in names {
                *name = path_to(name);
            }
        }
    }

    pub(super) fn bind_names(&mut self, deck: &crate::deck::LoadedDeck) -> Result<()> {
        for signal in self.kind.signals_mut().into_iter().flatten() {
            signal.bind_names(deck)?;
        }
        if let Some(par) = &mut self.par {
            for input in &mut par.inputs {
                input.bind_names(deck)?;
            }
        }
        Ok(())
    }

    // A computed slot has a display label but no corresponding circuit node.
    fn direct_signals(&self) -> impl Iterator<Item = (usize, &Signal)> {
        self.signals()
            .into_iter()
            .enumerate()
            .filter_map(|(i, s)| Some((i, s?)))
            .filter(|(i, _)| {
                self.par
                    .as_ref()
                    .is_none_or(|par| !par.outputs.iter().any(|(slot, _)| slot == i))
            })
    }

    pub(super) fn input_signals(&self) -> impl Iterator<Item = &Signal> {
        self.direct_signals()
            .map(|(_, signal)| signal)
            .chain(self.par.iter().flat_map(|par| &par.inputs))
    }

    pub(crate) fn signals(&self) -> [Option<&Signal>; 3] {
        let (p, q) = match &self.kind {
            Kind::Param(..) => (None, None),
            Kind::DerivWhen(p, e, _) | Kind::FindWhen(p, e, _) => (Some(p), Some(&e.probe)),
            Kind::Find(p, _) | Kind::Deriv(p, _) | Kind::Window(_, p, _, _) => (Some(p), None),
            Kind::Delay(a, b) => (a.probe(), b.probe()),
            Kind::When(a, rhs) => (Some(&a.probe), rhs.as_ref().and_then(|r| r.signal.as_ref())),
            Kind::Supply(s) => (s.voltage.as_ref(), Some(&s.current)),
        };
        [
            p,
            q,
            self.output_condition().and_then(|rhs| rhs.signal.as_ref()),
        ]
    }

    fn output_condition(&self) -> Option<&WhenRhs> {
        match &self.kind {
            Kind::FindWhen(_, _, rhs) | Kind::DerivWhen(_, _, rhs) => rhs.as_deref(),
            _ => None,
        }
    }

    fn arc_kind(&self) -> ArcKind {
        match self.analysis.as_str() {
            "tran" => ArcKind::Tran,
            "dc" => ArcKind::Dc,
            _ => ArcKind::Ordinary,
        }
    }

    pub(crate) fn project_operands(&self, t: f64, [a, b, c]: [Operand; 3]) -> [f64; 2] {
        let kind = self.arc_kind();
        match &self.kind {
            Kind::When(_, Some(rhs)) => rhs.comparison(t, a, b, kind),
            Kind::When(edge, None) => [a.trigger(edge.level, kind), b.value],
            Kind::Delay(first, last) => {
                let trigger = |edge: &Trigger, sample: Operand| match edge {
                    Trigger::At(_) => sample.value,
                    Trigger::Crossing(e) => sample.trigger(e.level, kind),
                };
                [trigger(first, a), trigger(last, b)]
            }
            Kind::FindWhen(_, edge, rhs) | Kind::DerivWhen(_, edge, rhs) => {
                let trigger = if let Some(rhs) = rhs {
                    // Halving both operands keeps opposite finite extremes representable.
                    let [lhs, target] = rhs.comparison(t, b, c, kind);
                    lhs * 0.5 - target * 0.5
                } else {
                    b.trigger(edge.level, kind)
                };
                [a.value, trigger]
            }
            _ => [a.value, b.value],
        }
    }

    pub(crate) fn rail(name: &str, node: &str, reference: &str, branch: &str) -> [Self; 3] {
        Self::rail_window(
            name,
            node,
            reference,
            branch,
            f64::NEG_INFINITY,
            f64::INFINITY,
        )
    }

    pub(crate) fn rail_window(
        name: &str,
        node: &str,
        reference: &str,
        branch: &str,
        from: f64,
        to: f64,
    ) -> [Self; 3] {
        [
            ("charge_c", false, false),
            ("energy_j", true, false),
            ("avg_power_w", true, true),
        ]
        .map(|(label, energy, average)| Self {
            name: format!("rail_{name}_{label}"),
            analysis: "tran".into(),
            par: None,
            origin: None,
            tran_start: f64::NEG_INFINITY,
            radians: false,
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
                from,
                to,
            }),
        })
    }

    pub fn start(&self, c: &Circuit) -> Result<Reading<'_>> {
        self.bind(c, None)
    }

    pub(crate) fn start_in_deck(&self, deck: &LoadedDeck, c: &Circuit) -> Result<Reading<'_>> {
        self.bind(c, Some(deck))
    }

    fn bind(&self, c: &Circuit, deck: Option<&LoadedDeck>) -> Result<Reading<'_>> {
        let mut reading = self.unbound();
        // A memoryless linear branch has no charge history. Use the same
        // endpoint chords as the recording for its integral and average.
        // Keep dense quadrature for supply work and dynamic charge.
        reading.trap_current = self
            .integrated_current()
            .filter(|&i| i != 0 || !c.is_purely_linear_for_lu_reuse() || c.has_storage());
        if let Some(dc) = deck.and_then(|d| d.dc.as_ref()) {
            reading.accumulator.dc_scale = dc.start.abs().max(dc.stop.abs());
        }
        if let Some(par) = &self.par {
            reading.par_inputs = par
                .inputs
                .iter()
                .map(|s| s.nodes(c))
                .collect::<Result<_>>()?;
        }
        for (i, signal) in self.direct_signals() {
            if let Some(deck) = deck {
                if let Some(label) = signal.device_label(deck, c) {
                    if self.analysis == "ac" {
                        reading.nodes[i] = (raw::bind_ac(deck, c, &label)?, signal.component);
                    } else if let Ok(mut bound) = raw::bind_static(deck, c, &label) {
                        crate::analysis::op::use_card_units(deck, c, &label, &mut bound)?;
                        reading.nodes[i] = (bound, signal.component);
                    } else {
                        // MOS operating variables need the full accepted state.
                        // Dense supply quadrature requires a branch or static law.
                        if matches!(self.kind, Kind::Supply(_)) {
                            return Err("supply measurements require a branch current".into());
                        }
                        let vars = reading.opvars.get_or_insert_with(Default::default);
                        vars.signals.bind_label(deck, c, &label)?;
                        vars.slots.push(i);
                    }
                    continue;
                }
            }
            let (p, n, component) = signal.resolve(c)?;
            reading.nodes[i] = (BoundSignal(p, n, SampleLaw::Difference), component);
        }
        Ok(reading)
    }

    fn unbound(&self) -> Reading<'_> {
        Reading {
            nodes: [(
                BoundSignal(GROUND, GROUND, SampleLaw::Difference),
                Component::Real,
            ); 3],
            trap_current: None,
            par_inputs: Vec::new(),
            opvars: None,
            prev_defined: [true; 2],
            accumulator: self.accumulator(),
        }
    }

    pub(crate) fn accumulator(&self) -> Accumulator<'_> {
        Accumulator {
            spec: self,
            prev: None,
            dc_scale: 0.,
            invalid_time: None,
            result: None,
            voltage_scale: None,
            edges: [None; 2],
            edge_residuals: [0.; 2],
            counts: [0; 2],
            duration: 0.,
            window: Window::default(),
            inputs: Vec::new(),
            output: None,
        }
    }
}

#[derive(Default)]
struct OperatingVariables {
    signals: Signals,
    slots: Vec<usize>,
}

pub struct Reading<'a> {
    nodes: [(BoundSignal, Component); 3],
    trap_current: Option<usize>,
    par_inputs: Vec<(Node, Node)>,
    opvars: Option<Box<OperatingVariables>>,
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

fn derivative_tolerance(value: f64, slope: f64, td: f64) -> f64 {
    let time_roundoff = 8. * f64::EPSILON * td.abs().max(1e-18);
    8. * f64::EPSILON * value.abs().max(1.) + slope.abs() * time_roundoff
}

// The incoming modulation limit is evaluated at TD.next_down(). Estimate
// the change over that time ulp using only the slope before the jump.
pub(crate) fn snap_derivative_limit(
    (start, first): Sample,
    incoming: &mut [f64; 2],
    (td, settled): Sample,
) {
    for ((left, right), x) in incoming.iter_mut().zip(settled).zip(first) {
        let slope = if td > start {
            (*left - x) / (td - start)
        } else {
            0.
        };
        let tolerance = derivative_tolerance(left.abs().max(right.abs()), slope, td);
        if tolerance.is_finite() && (*left - right).abs() <= tolerance {
            *left = right;
        }
    }
}

// Modulated sources are zero before TD, but the solver evaluates the
// carrier at TD itself. Only a nonzero starting value introduces a jump.
pub(super) fn modulation_jumps(deck: &zams_solve::SpiceDeck) -> Result<Vec<f64>> {
    let (step, stop) = deck.tran.ok_or("missing .tran")?;
    let mut jumps = Vec::new();
    for (_, args, _) in deck.source_cards() {
        // Source sweeps and explicit biases both elaborate to DC value waveform.
        let waveform = match args {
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
    grid: &Projection,
    readings: &mut [Reading],
    mut observe_part: impl FnMut(&zams_solve::Simulator, &DenseStep, &mut [Reading]) -> Result<()>,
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
    // For stepped sources the solver already supplies the left limit in
    // the dense step. Publish the settled right limit at the edge without
    // replaying an extra interval to reconstruct the incoming state.
    let jump = landing.is_some()
        || (!std::sync::Arc::ptr_eq(&step.last, &sim.x)
            && sim
                .circuit
                .before_source_jump(step.start, step.end)
                .is_some());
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
                    sim.recycle_step(step);
                    step = part;
                    break;
                }
                sample_readings(readings, &part, sim, &settled, false, grid, jumps)?;
                observe_part(sim, &part, readings)?;
                sim.recycle_step(part);
            }
            sim.restore(&after)?;
        }
    }
    sample_readings(readings, &step, sim, &settled, jump, grid, jumps)?;
    Ok((step, jump))
}

// Accepted recordings must be replayable without the original circuit.
// Otherwise use the writer's projected states when available, or generate
// just the print samples needed for measurements (e.g. in batch and MC).
pub(super) enum Projection {
    Accepted,
    Writer,
    Measurements(crate::probe_core::PrintGrid),
}

impl Reading<'_> {
    fn needs_extrema(&self, step: &DenseStep) -> bool {
        let spec = self.accumulator.spec;
        matches!(spec.kind, Kind::Window(_, _, from, to)
            if from <= to && from < step.end && to > step.start && !spec.uses_scaled_window())
    }
}

// Both the print writer and measurement-only runs retain accepted endpoints
// around the interior samples, including both sides of discontinuities.
pub(super) struct Peaks<'a, 'm>(Vec<&'a mut Reading<'m>>);

impl<'a, 'm> Peaks<'a, 'm> {
    pub(super) fn start(
        readings: &'a mut [Reading<'m>],
        step: &DenseStep,
        c: &Circuit,
    ) -> Result<Self> {
        let mut peaks = Self(
            readings
                .iter_mut()
                .filter(|r| r.needs_extrema(step))
                .collect(),
        );
        peaks.sample(c, step.start, &step.first)?;
        Ok(peaks)
    }

    pub(super) fn sample(&mut self, c: &Circuit, time: f64, state: &[f64]) -> Result<()> {
        for reading in &mut self.0 {
            reading.sample_at(c, time, state)?;
        }
        Ok(())
    }

    pub(super) fn finish(mut self, step: &DenseStep, sim: &zams_solve::Simulator) -> Result<()> {
        for (time, state) in accepted_samples(step, sim).skip(1) {
            self.sample(&sim.circuit, time, state)?;
        }
        Ok(())
    }
}

fn sample_readings(
    readings: &mut [Reading],
    step: &DenseStep,
    sim: &zams_solve::Simulator,
    settled: &[f64],
    jump: bool,
    grid: &Projection,
    jumps: &[f64],
) -> Result<()> {
    let project = |time| {
        sim.circuit.jump_with_charge(
            time,
            &step.first,
            sim.accepted_charge(),
            &sim.config.backend,
        )
    };
    let mut peaks = false;
    for reading in &mut *readings {
        // FIND is a point query. Keep both limits for crossings and windows.
        if let Kind::Find(_, at) = reading.accumulator.spec.kind {
            if at >= reading.accumulator.spec.tran_start && step.start < at && at <= step.end {
                if let Some(state) = crate::probe_core::pulse_reset_sample(sim, step, at)? {
                    reading.sample_at(&sim.circuit, at, &state)?;
                    continue;
                }
                if !matches!(grid, Projection::Accepted) && at < step.end {
                    let state = project(at)?;
                    reading.sample_at(&sim.circuit, at, &state)?;
                    continue;
                }
            }
        } else if !matches!(grid, Projection::Accepted) && reading.needs_extrema(step) {
            peaks = true;
            continue;
        }
        reading.sample_step(step, sim, settled, jump)?;
    }
    if let Projection::Measurements(grid) = grid {
        if peaks {
            let mut windows = Peaks::start(readings, step, &sim.circuit)?;
            grid.interior([step.start, step.end], &sim.config, jumps, |time| {
                let state = project(time)?;
                windows.sample(&sim.circuit, time, &state)
            })?;
            windows.finish(step, sim)?;
        }
    }
    Ok(())
}

// Keep the incoming drive stamps for the interval that ends at a digital
// exchange. Its final input update may already have replaced them at SEAL.
pub(super) struct CommittedProjection {
    grid: crate::probe_core::PrintGrid,
    config: zams_solve::Config,
    generation: Option<u64>,
    circuit: Circuit,
}

impl CommittedProjection {
    pub(super) fn new(deck: &LoadedDeck, sim: &zams_solve::Simulator) -> Option<Self> {
        let Projection::Measurements(grid) = crate::sim::measurement_projection(deck, sim) else {
            return None;
        };
        Some(Self {
            grid,
            config: sim.config.clone(),
            generation: None,
            circuit: sim.circuit.clone(),
        })
    }

    pub(super) fn capture(&mut self, circuit: &Circuit, generation: u64) -> Result<()> {
        // Keep numerical scratch private and reuse it across quiet seals.
        if self.generation != Some(generation) {
            self.circuit = circuit.worker_clone()?;
            self.generation = Some(generation);
        }
        Ok(())
    }

    pub(super) fn sample(
        &self,
        readings: &mut [Reading],
        segment: &zams_solve::CommittedSegment,
        tick: crate::cosim::Tick,
        jumps: &[f64],
    ) -> Result<()> {
        let step = segment.step;
        let times = [segment.start, segment.end].map(|t| tick.measure_seconds(t));
        let [start, end] = times;
        let c = &self.circuit;
        let project = |t| c.solve_consistent_ic_at_jump(t, &step.first, &self.config.backend);
        let [u0, u1] = [segment.start, segment.end].map(|t| segment.fraction(t));
        let mut peaks = Vec::new();
        for reading in readings {
            if reading.tracks_terminals() {
                reading.sample_committed(segment, tick, jumps)?;
                continue;
            }
            let spec = reading.accumulator.spec;
            if let Kind::Find(_, at) = spec.kind {
                // A true mesh endpoint keeps its incoming limit. A seal
                // inside a speculative step still needs the point solve.
                if at >= spec.tran_start
                    && start < at
                    && (at < end || (at == end && segment.right_limit.is_none()))
                {
                    reading.sample_at(c, at, &project(at)?)?;
                    continue;
                }
            } else if reading.needs_extrema(step) {
                // A smooth extremum can lie between print samples. Use the
                // dense curve only to locate it, since the polynomial may
                // overshoot the physical signal at a switch.
                let turn = interior_turn(reading.curves(step)[0], u0, u1)
                    .map(|u| interpolate(start, end, (u - u0) / (u1 - u0)));
                peaks.push((reading, turn));
                continue;
            }
            reading.sample_committed(segment, tick, jumps)?;
        }
        if !peaks.is_empty() {
            // Insert each probe's turn in time order, once, without adding
            // its samples to other probes or crossing a seal.
            let mut previous = start;
            let mut sample = |time: f64, state: &[f64]| -> Result<()> {
                for (reading, turn) in &mut peaks {
                    if let Some(t) = turn.filter(|&t| previous < t && t < time) {
                        reading.sample_at(c, t, &project(t)?)?;
                    }
                    reading.sample_at(c, time, state)?;
                }
                previous = time;
                Ok(())
            };
            if u0 == 0. {
                sample(start, &step.first)?;
            }
            self.grid
                .interior(times, &self.config, jumps, |t| sample(t, &project(t)?))?;
            if let Some(right) = segment.right_limit {
                sample(end, &step.last)?;
                sample(end, right)?;
            } else {
                sample(end, &project(end)?)?;
            }
        }
        Ok(())
    }
}

fn interior_turn(q: Quadratic, u0: f64, u1: f64) -> Option<f64> {
    let u = -0.5 * q.b / q.a;
    (u0 < u && u < u1).then_some(u)
}

// Scalar slots belong to one sweep/run. Only measurements consumed by
// PARAM need one. All reporters visit readings in declaration order.
type ScalarSlot = std::sync::Arc<std::sync::Mutex<Option<f64>>>;

// A near-zero voltage may be the difference of two large signals, even
// for a single-ended probe between split supplies. Exclude branch currents.
pub(crate) fn voltage_scale(c: &Circuit, read: impl Fn(Node) -> f64) -> f64 {
    c.named_nodes()
        .map(|(_, n)| read(n).abs())
        .fold(0., f64::max)
}

// Only the selected ECO voltage needs this extra channel. Follow the
// measurement's interpolation and window, including projected samples.
#[derive(Default)]
struct VoltageScale {
    previous: f64,
    current: f64,
    selected: f64,
}

impl VoltageScale {
    fn push(&mut self, scale: f64) {
        self.previous = self.current;
        self.current = scale;
    }

    fn at(&self, arc: SignalArc, time: f64) -> f64 {
        crate::probe_core::crossing_coordinate(self.previous, self.current, arc.t0, arc.t, time)
    }
}

pub(crate) struct Accumulator<'a> {
    spec: &'a Measure,
    prev: Option<Sample>,
    dc_scale: f64,
    // A malformed coordinate or contributing sample invalidates the stream
    // and must also prevent the partial result from being checkpointed.
    invalid_time: Option<&'static str>,
    result: Option<f64>,
    voltage_scale: Option<Box<VoltageScale>>,
    edges: [Option<f64>; 2],
    edge_residuals: [f64; 2],
    counts: [u64; 2],
    duration: f64,
    window: Window,
    inputs: Vec<(usize, ScalarSlot)>,
    output: Option<ScalarSlot>,
}

pub(crate) fn sample_state(readings: &mut [Reading], at: f64, state: &[f64]) {
    for m in readings {
        m.sample(at, |n| zams_solve::voltage(state, n));
    }
}

pub(crate) fn sample_at(
    readings: &mut [Reading],
    c: &Circuit,
    at: f64,
    state: &[f64],
) -> Result<()> {
    for m in readings {
        m.sample_at(c, at, state)?;
    }
    Ok(())
}

pub(crate) fn ac_readings(
    point: &zams_solve::AcPoint,
    readings: &[Reading],
) -> Vec<[Option<f64>; 2]> {
    readings.iter().map(|m| m.at_ac(point)).collect()
}

impl Reading<'_> {
    pub(crate) fn track_voltage_scale(&mut self) -> bool {
        let signal = match &self.accumulator.spec.kind {
            Kind::Find(s, _)
            | Kind::FindWhen(s, ..)
            | Kind::Window(
                Reduction::Min | Reduction::Max | Reduction::Pp | Reduction::Avg | Reduction::Rms,
                s,
                ..,
            ) => s,
            _ => return false,
        };
        if !matches!(signal.probe, Probe::Voltage(_))
            || matches!(signal.component, Component::Phase | Component::Decibels)
        {
            return false;
        }
        self.accumulator.voltage_scale = Some(Box::default());
        true
    }

    pub(crate) fn result_scale(&self, value: f64) -> f64 {
        let acc = &self.accumulator;
        if let Some(scale) = &acc.voltage_scale {
            return scale.selected;
        }
        if acc.spec.analysis == "tran" && matches!(acc.spec.kind, Kind::Delay(..)) {
            if let [Some(a), Some(b)] = acc.edges {
                return a.abs().max(b.abs());
            }
        }
        value.abs()
    }

    pub(crate) fn record_voltage_scale(&mut self, scale: f64) {
        if let Some(channel) = &mut self.accumulator.voltage_scale {
            channel.push(scale);
        }
    }

    pub(crate) fn at_ac(&self, point: &zams_solve::AcPoint) -> [Option<f64>; 2] {
        self.ac_values(|n| {
            let z = crate::probe_core::ac_value(point, n);
            (z.re, z.im)
        })
    }

    pub(crate) fn probe_pairs(&self) -> impl Iterator<Item = [Node; 2]> + '_ {
        self.nodes
            .iter()
            .map(|&(BoundSignal(p, n, _), _)| [p, n])
            .chain(self.par_inputs.iter().map(|&(p, n)| [p, n]))
    }

    /// The bridge may commit only an interior portion of a speculative step.
    pub(crate) fn sample_committed(
        &mut self,
        segment: &zams_solve::CommittedSegment,
        tick: crate::cosim::Tick,
        jumps: &[f64],
    ) -> Result<()> {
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
            return Ok(());
        }
        let times = [segment.start, segment.end];
        if self.needs_circuit() {
            // As in sample_step, evaluate device outputs on the accepted
            // states, including the settled side of a jump. A seal can
            // clip either endpoint into the interior of a dense step.
            let step = segment.step;
            for at in times {
                let u = segment.fraction(at);
                let interior;
                let state = if u == 0. {
                    &*step.first
                } else if u == 1. {
                    &*step.last
                } else {
                    interior = (0..step.first.len())
                        .map(|i| step.node_at(Node(i), u))
                        .collect::<Vec<_>>();
                    &interior
                };
                // The bridge clock can round a mesh endpoint. Look up
                // terminal samples on the solver clock before recording.
                let time = interpolate(step.start, step.end, u);
                let values = self.state_values_at(segment.circuit, time, state, u == 1.)?;
                self.record_state(segment.circuit, tick.measure_seconds(at), state, values);
            }
            if let Some(right) = segment.right_limit {
                let values = self.state_values(segment.circuit, step.end, right)?;
                self.record_state(
                    segment.circuit,
                    tick.measure_seconds(segment.end),
                    right,
                    values,
                );
            }
            return Ok(());
        }
        let bounds = times.map(|at| segment.fraction(at));
        let seconds = times.map(|at| tick.measure_seconds(at));
        let step = segment.step;
        if matches!(self.accumulator.spec.kind, Kind::Deriv(..))
            && step.start == step.end.next_down()
            && jumps.binary_search_by(|td| td.total_cmp(&step.end)).is_ok()
        {
            // TD.next_down() and TD are the two limits of one instant. Keep
            // the incoming slope already selected by DERIV AT. A genuine
            // jump must still invalidate it, even when both times round to TD.
            let td = seconds[1];
            let [mut left, right] = bounds.map(|u| self.values(td, |n| segment.step.node_at(n, u)));
            let slope = self.accumulator.result.unwrap_or(0.);
            let tol = derivative_tolerance(left[0].abs().max(right[0].abs()), slope, td);
            if tol.is_finite() && (left[0] - right[0]).abs() <= tol {
                left[0] = right[0];
            }
            self.accumulator.record_segment((td, left), (td, right));
        } else {
            self.sample_dense(segment.step, bounds, seconds);
        }
        if let Some(right) = segment.right_limit {
            self.sample(tick.measure_seconds(segment.end), |n| {
                zams_solve::voltage(right, n)
            });
        }
        Ok(())
    }

    fn curves(&self, step: &DenseStep) -> [Quadratic; 2] {
        // Fit PAR at the same three states as a behavioral voltage source.
        // Its slot in self.nodes is grounded, so use the evaluated values.
        // Split a moving trigger at extrema of the difference, which can
        // fall between extrema of the individual probes.
        let [first, stage, last] = [0., step.middle, 1.].map(|u| {
            self.values(interpolate(step.start, step.end, u), |node| {
                step.node_at(node, u)
            })
        });
        std::array::from_fn(|i| Quadratic::through(first[i], stage[i], last[i], step.middle))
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
        let last = self.values(t1, |node| step.node_at(node, u1));
        if let Kind::Supply(s) = &self.accumulator.spec.kind {
            if let Some((dt, bounds)) = s.clip(t0, t1) {
                self.dense_supply(s, step, dt, bounds.map(|f| interpolate(u0, u1, f)));
            }
            self.accumulator.prev = Some((t1, last));
            return;
        }
        let start = self.values(t0, |node| step.node_at(node, u0));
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
        let mut cuts = curves.map(|q| interior_turn(q, u0, u1).unwrap_or(u1));
        cuts.sort_by(f64::total_cmp);
        let (mut u, mut t, mut x) = (u0, t0, start);
        for end in [cuts[0], cuts[1], u1] {
            if end <= u {
                continue;
            }
            let time = interpolate(t0, t1, (end - u0) / (u1 - u0));
            let y = if end == u1 {
                last
            } else {
                curves.map(|q| q.at(end))
            };
            let arcs = std::array::from_fn(|i| SignalArc {
                kind: ArcKind::Tran,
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
        projected: bool,
    ) -> Result<()> {
        // Projected windows already include the settled endpoint. Adding
        // the dense interpolant at an interior seal can invent an extremum.
        // Tracked currents were likewise sampled from the committed span,
        // and the live simulator can already be on a later step.
        if time > 0.
            && (self.tracks_terminals()
                || (projected && self.accumulator.spec.needs_projection(true)))
            && self.accumulator.prev.is_some_and(|(t, _)| t == time)
        {
            return Ok(());
        }
        if self.needs_circuit() {
            let sim = bridge.group(group).ok_or("unknown measurement group")?;
            // The simulator may have speculated beyond the committed seal.
            let state = (0..sim.x.len())
                .map(|i| bridge.group_voltage_at(group, at, Node(i)))
                .collect::<zams_solve::Result<Vec<_>>>()?;
            return self.sample_at(&sim.circuit, time, &state);
        }
        let values = self.try_operands(time, |node| bridge.group_voltage_at(group, at, node))?;
        let values = self.accumulator.spec.project_operands(time, values);
        if matches!(self.accumulator.spec.kind, Kind::Supply(_)) {
            // Sealed endpoint samples carry no area, including post-event jumps.
            self.accumulator.prev = Some((time, values));
        } else {
            self.record(time, values);
        }
        Ok(())
    }

    fn sample_step(
        &mut self,
        step: &DenseStep,
        sim: &zams_solve::Simulator,
        settled: &[f64],
        modulation_jump: bool,
    ) -> Result<()> {
        if let Some(i) = self.trap_current.filter(|&i| {
            sim.config.method == zams_solve::Method::SpiceTrap
                && self.opvars.is_none()
                && matches!(
                    self.nodes[i].0,
                    BoundSignal(_, GROUND, SampleLaw::Difference)
                )
        }) {
            // At a switch jump the BE restart transfers h * I_end.
            // A PWL slope change projects a new current only in step.first.
            // Keep the dense current for both work and charge otherwise,
            // even when the voltage is constant.
            if step.method != zams_solve::Method::BackwardEuler {
                self.sample_dense(step, [0., 1.], [step.start, step.end]);
                return Ok(());
            }
            let mut first = self.values(step.start, |n| zams_solve::voltage(&step.first, n));
            let last = self.values(step.end, |n| zams_solve::voltage(&step.last, n));
            let jumped = self.accumulator.prev.is_some_and(|(t, v)| {
                t == step.start
                    && v[i] != first[i]
                    && v[i] != self.values(step.start, |n| zams_solve::voltage(settled, n))[i]
            });
            if !jumped {
                self.sample_dense(step, [0., 1.], [step.start, step.end]);
                return Ok(());
            }
            first[i] = last[i];
            if let Kind::Supply(s) = &self.accumulator.spec.kind {
                if self.accumulator.valid_interval(step.start, step.end) {
                    if let Some((dt, bounds)) = s.clip(step.start, step.end) {
                        let [voltage, _] = self.curves(step);
                        let area = s.integral(dt, bounds, |u| [voltage.at(u), last[i]]);
                        self.accumulator.add_supply(area, dt);
                    }
                    self.accumulator.prev = Some((step.end, last));
                }
            } else {
                self.record(step.start, first);
                self.record(step.end, last);
            }
            return Ok(());
        }
        if matches!(self.accumulator.spec.kind, Kind::Supply(_)) {
            self.sample_dense(step, [0., 1.], [step.start, step.end]);
            return Ok(());
        }
        for (time, state) in accepted_samples(step, sim) {
            let incoming = time == step.end && std::ptr::eq(state, &*step.last);
            let mut values = self.state_values_at(&sim.circuit, time, state, incoming)?;
            if modulation_jump && incoming && self.accumulator.spec.is_derivative() {
                if let Some(start) = self.accumulator.prev {
                    let settled = (time, self.state_values(&sim.circuit, time, &sim.x)?);
                    snap_derivative_limit(start, &mut values, settled);
                }
            }
            if self.accumulator.prev != Some((time, values)) {
                self.record_state(&sim.circuit, time, state, values);
            }
        }
        Ok(())
    }
    pub fn sample(&mut self, t: f64, read: impl Fn(Node) -> f64) {
        self.record(t, self.values(t, read));
    }
    pub(crate) fn sample_rebuilt(
        &mut self,
        deck: &LoadedDeck,
        c: &Circuit,
        t: f64,
        x: &[f64],
    ) -> Result<()> {
        let bound = self.accumulator.spec.start_in_deck(deck, c)?;
        self.nodes = bound.nodes;
        self.par_inputs = bound.par_inputs;
        self.opvars = bound.opvars;
        self.sample_at(c, t, x)
    }

    fn tracks_terminals(&self) -> bool {
        self.opvars
            .as_ref()
            .is_some_and(|v| v.signals.terminals().next().is_some())
    }

    pub(crate) fn needs_circuit(&self) -> bool {
        self.opvars.is_some()
    }

    fn sample_at(&mut self, c: &Circuit, t: f64, x: &[f64]) -> Result<()> {
        self.record_state(c, t, x, self.state_values(c, t, x)?);
        Ok(())
    }

    fn record_state(&mut self, c: &Circuit, t: f64, x: &[f64], values: [f64; 2]) {
        let acc = &mut self.accumulator;
        if let Some(scale) = &mut acc.voltage_scale {
            if acc.result.is_none() || !matches!(acc.spec.kind, Kind::Find(..)) {
                scale.push(voltage_scale(c, |n| zams_solve::voltage(x, n)));
            }
        }
        self.record(t, values);
    }

    pub(crate) fn state_values(&self, c: &Circuit, t: f64, x: &[f64]) -> Result<[f64; 2]> {
        self.state_values_at(c, t, x, false)
    }

    fn state_values_at(&self, c: &Circuit, t: f64, x: &[f64], incoming: bool) -> Result<[f64; 2]> {
        let spec = self.accumulator.spec;
        let mut inputs = self.operands(t, |n| zams_solve::voltage(x, n));
        if let Some(opvars) = &self.opvars {
            let mut values = [0.; 3];
            let time = if spec.analysis == "tran" { t } else { 0. };
            opvars
                .signals
                .sample_transient(c, x, time, incoming, &mut values[..opvars.slots.len()])
                .map_err(|e| crate::front::located_at(spec.origin.as_ref(), e))?;
            for (&slot, value) in opvars.slots.iter().zip(values) {
                inputs[slot] = Operand { value, scale: 0. };
            }
        }
        Ok(spec.project_operands(t, inputs))
    }

    fn try_operands<E>(
        &self,
        t: f64,
        read: impl Fn(Node) -> std::result::Result<f64, E>,
    ) -> std::result::Result<[Operand; 3], E> {
        let mut values = [Operand::default(); 3];
        for (value, (BoundSignal(p, n, law), _)) in values.iter_mut().zip(self.nodes) {
            *value = Operand::sample(law, read(p)?, read(n)?);
        }
        let spec = self.accumulator.spec;
        if let Some(par) = &spec.par {
            let time = if spec.analysis == "tran" { t } else { 0. };
            // Avoid an allocation per sample for small expressions.
            let mut local = [0.; 8];
            let mut spill;
            let inputs = if let Some(slice) = local.get_mut(..self.par_inputs.len()) {
                slice
            } else {
                spill = vec![0.; self.par_inputs.len()];
                &mut spill[..]
            };
            for (value, &(p, n)) in inputs.iter_mut().zip(&self.par_inputs) {
                *value = read(p)? - read(n)?;
            }
            for (slot, expr) in &par.outputs {
                // Preserve a non-finite value on its own channel. The
                // accumulator knows which endpoints its window needs.
                values[*slot] = Operand {
                    value: expr.value(inputs, time),
                    scale: 0.,
                };
            }
        }
        Ok(values)
    }

    fn operands(&self, t: f64, read: impl Fn(Node) -> f64) -> [Operand; 3] {
        let Ok(values) = self.try_operands(t, |n| Ok::<_, std::convert::Infallible>(read(n)));
        values
    }

    pub(crate) fn values(&self, t: f64, read: impl Fn(Node) -> f64) -> [f64; 2] {
        self.accumulator
            .spec
            .project_operands(t, self.operands(t, read))
    }
    pub fn ac_values(&self, read: impl Fn(Node) -> (f64, f64)) -> [Option<f64>; 2] {
        let phasor = |node| {
            let (re, im) = read(node);
            zams_solve::Complex64 { re, im }
        };
        let mut values = [self.nodes[0], self.nodes[1]]
            .map(|(signal, c)| ac::component(c, signal.phasor(phasor)));
        if let Some(par) = &self.accumulator.spec.par {
            let input = |i: usize| {
                let (p, n) = self.par_inputs[i];
                phasor(p) - phasor(n)
            };
            for (slot, expr) in &par.outputs {
                values[*slot] = ac::evaluate(expr, &input).map(|z| z.re);
            }
        }
        values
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

// A zero AC phasor has an undefined phase and a defined -infinity dB
// magnitude. Both have explicit one-sided interpolation rules.
fn valid_signal(arc: SignalArc, component: Component) -> bool {
    let valid = |v: f64, defined: bool| {
        !defined || v.is_finite() || (component == Component::Decibels && v == f64::NEG_INFINITY)
    };
    valid(arc.x, arc.defined[0]) && valid(arc.y, arc.defined[1]) && arc.curvature.is_finite()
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
        // Missing or infinite signal bounds cannot rule out a bad sample.
        let mut overlaps = |index, a, b| {
            Ok(bounds(index)?.is_none_or(|(lo, hi)| {
                if !lo.is_finite() || !hi.is_finite() {
                    return true;
                }
                if index == 0 {
                    return lo <= b && a <= hi;
                }
                // Keep a block whose last sample can count as a
                // plateau arrival even if it just misses the level.
                lo < hi
                    && (lo <= b || ArcKind::Tran.level_equal(lo, b))
                    && (a <= hi || ArcKind::Tran.level_equal(hi, a))
            }))
        };
        match &self.spec.kind {
            Kind::Param(..) => Ok(false),
            Kind::Supply(s) => overlaps(0, s.from, s.to),
            Kind::Find(_, t) => overlaps(0, *t, *t),
            Kind::Deriv(_, t) => {
                let (lo, hi) = self.deriv_at_bounds(*t);
                overlaps(0, lo, hi)
            }
            Kind::When(_, Some(_))
            | Kind::FindWhen(_, _, Some(_))
            | Kind::DerivWhen(_, _, Some(_)) => Ok(true), // A moving threshold can cross a flat signal.
            Kind::When(e, None) => overlaps(1, e.level, e.level),
            Kind::DerivWhen(_, e, _) => {
                // A jump at the selected crossing can start the next block,
                // even if its trigger is flat throughout that block.
                if let Some(hit) = self.edges[0] {
                    if overlaps(0, hit, hit)? {
                        return Ok(true);
                    }
                }
                overlaps(2, e.level, e.level)
            }
            Kind::FindWhen(_, e, _) => overlaps(2, e.level, e.level),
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
                // An instantaneous edge in the adjacent float can contribute
                // either limit to a closed transient window.
                let (lo, hi) = if self.spec.analysis == "tran" && !op.uses_integral() {
                    (a.next_down(), b.next_up())
                } else {
                    (*a, *b)
                };
                if end < lo || start > hi {
                    return Ok(false);
                }
                let Some(extrema) = self.window.extrema else {
                    return Ok(true);
                };
                if !matches!(op, Reduction::Min | Reduction::Max) {
                    return Ok(true);
                }
                let Some((lo, hi)) = bounds(1)? else {
                    return Ok(true);
                };
                // A clipped boundary uses rounded interpolation. Fully contained
                // segments use recorded endpoints, so their bounds are exact.
                Ok(start < *a
                    || end > *b
                    || !lo.is_finite()
                    || !hi.is_finite()
                    || if *op == Reduction::Min {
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
        // PARAM reads scalar slots only. Checkpoints still need an endpoint.
        if matches!(self.spec.kind, Kind::Param(..)) {
            self.valid_interval(t0, t);
            self.prev = Some((t, y));
            return;
        }
        let signals = self.spec.signals();
        let mut next = y;
        self.record_arcs(std::array::from_fn(|i| {
            let mut arc = SignalArc {
                kind: self.spec.arc_kind(),
                t0,
                t,
                x: x[i],
                y: y[i],
                defined: [left[i], right[i]],
                curvature: 0.,
            };
            if matches!(arc.kind, ArcKind::Ordinary)
                && arc.defined()
                && signals[i].is_some_and(|s| s.component == Component::Phase)
            {
                // Carry the short arc across the entire trace, including
                // edge thresholds. An undefined phasor starts a new chain.
                let turns = (arc.x / 360.).trunc();
                let angle = if turns == 0. {
                    arc.y
                } else {
                    arc.y + turns * 360.
                };
                arc.y = phase_near(angle, arc.x);
                next[i] = arc.y;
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
        self.invalid_time = Some(if finite {
            "encountered decreasing transient timestamps"
        } else {
            "encountered a non-finite coordinate"
        });
        false
    }

    fn crossing(&mut self, edge: &Edge, arc: SignalArc, i: usize) -> Option<(f64, f64)> {
        if edge.count.is_some_and(|n| self.counts[i] >= n) || !arc.defined() {
            return None;
        }
        if !valid_signal(arc, edge.probe.component) {
            // An unknown chord inside the search interval makes the ordinal
            // of every subsequent arrival uncertain, including LAST.
            // A departure from the far boundary is outside the search.
            let start = edge.start();
            if !(arc.t < start && arc.t0 <= start || arc.t > edge.to && arc.t0 >= edge.to) {
                self.invalid_time = Some("encountered a non-finite crossing sample");
            }
            return None;
        }
        edge.hit(arc, &mut self.counts[i], self.dc_scale)
    }

    fn find(&mut self, arc: SignalArc, at: f64, component: Component) -> Option<f64> {
        if let Some(scale) = &mut self.voltage_scale {
            scale.selected = scale.at(arc, at);
        }
        arc.find(at, component)
    }

    fn record_arcs(&mut self, arcs: [SignalArc; 2]) {
        let arc = arcs[0];
        let SignalArc { t0, t, x, y, .. } = arc;
        if !self.valid_interval(t0, t) {
            return;
        }
        // Replayed DC vectors can arrive without a declared sweep.
        if matches!(arc.kind, ArcKind::Dc) {
            self.dc_scale = self.dc_scale.max(t0.abs()).max(t.abs());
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
            // Warm-up arcs are needed to interpolate the start boundary,
            // but an AT before it must never resolve, even via ULP snapping.
            Kind::Find(_, at) | Kind::Deriv(_, at) if *at < self.spec.tran_start => (),
            Kind::Deriv(signal, at) => {
                // Skip the incoming warm-up slope, but retain jumps at TSTART.
                if t < self.spec.tran_start
                    || (t == self.spec.tran_start && t0 < t)
                    || !arc.defined()
                {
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
                    self.result = self.find(arc, time, signal.component);
                }
            }
            Kind::Window(op, signal, from, to) => {
                if !valid_signal(arc, signal.component) {
                    if let Some((a, b)) = intersection((t0.min(t), t0.max(t)), (*from, *to)) {
                        // A window can touch only the good endpoint of a bad chord.
                        if a != b || !arc.find(a, signal.component).is_some_and(f64::is_finite) {
                            self.invalid_time = Some("has a non-finite result");
                            return;
                        }
                    }
                }
                self.window.record(arc, signal.component, (*from, *to), *op);
                if let Some(scale) = &mut self.voltage_scale {
                    // MIN and MAX select one point. Other voltage reductions
                    // combine samples across the clipped window.
                    let point = match (op, self.window.extrema) {
                        (Reduction::Min, Some(e)) => Some(e.min),
                        (Reduction::Max, Some(e)) => Some(e.max),
                        _ => None,
                    };
                    if let Some((level, at)) = point {
                        if arc.contains(at) && arc.find(at, signal.component) == Some(level) {
                            scale.selected = scale.at(arc, at);
                        }
                    } else if let Some((a, b)) = intersection((t0.min(t), t0.max(t)), (*from, *to))
                    {
                        scale.selected = scale.selected.max(scale.at(arc, a)).max(scale.at(arc, b));
                    }
                }
            }
            Kind::Delay(a, b) => {
                for (i, edge) in [a, b].into_iter().enumerate() {
                    let event = match edge {
                        Trigger::At(at) => arcs[i].contains(*at).then_some((*at, 0.)),
                        Trigger::Crossing(e) => self.crossing(e, arcs[i], i),
                    };
                    if let Some((hit, residual)) = event {
                        self.edges[i] = Some(hit);
                        self.edge_residuals[i] = residual;
                    }
                }
                let [da, db] = self.edge_residuals;
                self.result = self.edges[0]
                    .zip(self.edges[1])
                    .map(|(a, b)| (b - a) + (db - da));
            }
            Kind::When(e, rhs) => {
                if self.result.is_some() && e.count.is_some() {
                    return;
                }
                let trigger = if rhs.is_some() {
                    let (a, b) = (arcs[1].x, arcs[1].y);
                    let (mut left, mut right) = (x - a, y - b);
                    if left.is_infinite() || right.is_infinite() {
                        // Opposite finite terminals can overflow the residual.
                        // Scaling both differences keeps the zero crossing.
                        left = x * 0.5 - a * 0.5;
                        right = y * 0.5 - b * 0.5;
                    }
                    SignalArc {
                        x: left,
                        y: right,
                        curvature: 0.,
                        ..arc
                    }
                } else {
                    arc
                };
                if let Some((hit, _)) = self.crossing(e, trigger, 0) {
                    self.result = Some(hit);
                }
            }
            Kind::FindWhen(signal, e, _) => {
                if let Some((hit, _)) = self.crossing(e, arcs[1], 1) {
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
                            let output = SignalArc {
                                t0: chord.x,
                                t: chord.y,
                                ..arc
                            };
                            self.find(output, threshold, signal.component)
                        })
                    } else {
                        self.find(arc, hit, signal.component)
                    };
                }
            }
            Kind::DerivWhen(signal, e, _) => {
                if let Some((hit, residual)) = self.crossing(e, arcs[1], 1) {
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
                .map(|(_, slot)| *slot.lock().ok()?)
                .collect::<Option<Vec<_>>>()?;
            return Some(expr.value(&inputs, 0.));
        }
        if let Kind::Window(op, ..) = &self.spec.kind {
            return self.window.value(*op);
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
            .map(|x| {
                if self.spec.result_radians() {
                    x.to_radians()
                } else {
                    x
                }
            })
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
            Kind::When(edge, rhs) => (
                format!(
                    "WHEN {}={}",
                    edge.label(),
                    rhs.as_ref()
                        .map_or_else(|| edge.threshold(self.spec.radians), |r| r.text.clone())
                ),
                "did not reach the requested crossing",
            ),
            Kind::FindWhen(_, edge, _) => {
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
            Kind::DerivWhen(signal, edge, _) => {
                let reason = if self.counts[1] < edge.count.unwrap_or(1) {
                    "did not reach the requested crossing"
                } else if signal.component == Component::Phase {
                    "requires two defined phases at the crossing"
                } else {
                    "is undefined at a jump"
                };
                ("DERIV WHEN".into(), reason)
            }
            Kind::Window(op, _, from, to) if *op != Reduction::Integ => {
                let reason = if self.window.integral.is_some() {
                    "requires a nonzero window length"
                } else {
                    "outside the sampled range or without defined samples"
                };
                (
                    format!("{} FROM={from} TO={to}", op.name().to_uppercase()),
                    reason,
                )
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
                if let Some(reason) = self.invalid_time {
                    message.push_str(&format!(" ({reason})"));
                } else if let Kind::Delay(a, b) = &self.spec.kind {
                    for (i, (side, trigger)) in [("TRIG", a), ("TARG", b)].into_iter().enumerate() {
                        if self.edges[i].is_none() {
                            let reason = trigger.unresolved(self.counts[i], self.spec.radians);
                            message.push_str(&format!(" ({side} {reason})"));
                        }
                    }
                }
                message.into()
            })
    }
}

/// Final readings in declaration order for numerical grading. `None` is a
/// measurement that never resolved. A non-finite result stays non-finite, as
/// does a PARAM that depends on one, so callers can tell the two apart.
pub(crate) fn graded_values<'a>(readings: &'a [Reading]) -> Vec<(&'a str, Option<f64>)> {
    let mut out: Vec<(&str, Option<f64>)> = Vec::with_capacity(readings.len());
    for reading in readings {
        let acc = &reading.accumulator;
        // This also publishes the scalar read by later PARAM measurements.
        let value = acc.value().or_else(|| {
            if acc.invalid_time.is_some() {
                return None;
            }
            if let Some(raw) = acc.raw_value() {
                return Some(raw);
            }
            // Inputs refer only to earlier readings in this same run.
            acc.inputs
                .iter()
                .any(|(i, _)| out[*i].1.is_some_and(|v| !v.is_finite()))
                .then_some(f64::NAN)
        });
        out.push((reading.name(), value));
    }
    out
}

pub fn start<'a>(specs: &'a [Measure], analysis: &str, c: &Circuit) -> Result<Vec<Reading<'a>>> {
    start_readings(specs, analysis, |spec| spec.start(c))
}

pub(crate) fn terminal_probes<'a>(
    readings: &'a [Reading<'_>],
) -> impl Iterator<Item = zams_solve::Terminal> + 'a {
    readings
        .iter()
        .filter_map(|r| r.opvars.as_ref())
        .flat_map(|v| v.signals.terminals())
}

pub(crate) fn track_terminals(sim: &mut zams_solve::Simulator, readings: &[Reading]) -> Result<()> {
    sim.track_terminal_currents(&terminal_probes(readings).collect::<Vec<_>>())?;
    Ok(())
}

pub(crate) fn start_deck<'a>(
    deck: &'a LoadedDeck,
    analysis: &str,
    c: &Circuit,
) -> Result<Vec<Reading<'a>>> {
    start_selected(&deck.measures, deck, analysis, c)
}

pub(crate) fn start_selected<'a>(
    specs: &'a [Measure],
    deck: &LoadedDeck,
    analysis: &str,
    c: &Circuit,
) -> Result<Vec<Reading<'a>>> {
    start_readings(specs, analysis, |spec| {
        spec.start_in_deck(deck, c)
            .map_err(|e| crate::front::located_at(spec.origin.as_ref(), e).into())
    })
}

// Rebuilt DC points bind their signals on different circuits. Ordered
// replay receives the two signal values directly, so needs no node IDs.
pub(crate) fn replay_dc<'a>(
    specs: &'a [Measure],
    samples: &[(f64, Vec<[f64; 2]>)],
) -> Result<Vec<Reading<'a>>> {
    let mut readings = start_readings(specs, "dc", |spec| Ok(spec.unbound()))?;
    for (at, values) in samples {
        if values.len() != readings.len() {
            return Err("DC measurement set changed during sweep".into());
        }
        for (reading, &value) in readings.iter_mut().zip(values) {
            reading.record(*at, value);
        }
    }
    Ok(readings)
}

fn start_readings<'a>(
    specs: &'a [Measure],
    analysis: &str,
    bind_probes: impl Fn(&'a Measure) -> Result<Reading<'a>>,
) -> Result<Vec<Reading<'a>>> {
    let mut readings: Vec<Reading<'a>> = Vec::new();
    // Index prior declarations only. This rejects cycles without walking
    // dependency chains and preserves the first binding of a control name.
    let mut prior = std::collections::BTreeMap::<&str, usize>::new();
    let bind = specs.iter().any(|s| {
        s.analysis == analysis && matches!(&s.kind, Kind::Param(_, names) if !names.is_empty())
    });
    for spec in specs.iter().filter(|s| s.analysis == analysis) {
        let mut reading = bind_probes(spec)?;
        if let Kind::Param(_, names) = &spec.kind {
            for key in names {
                let &index = prior.get(key.as_str()).ok_or_else(|| {
                    format!(
                        "measurement {} PARAM requires an earlier {analysis} measurement {key}",
                        spec.name
                    )
                })?;
                let slot = readings[index]
                    .accumulator
                    .output
                    .get_or_insert_with(ScalarSlot::default);
                reading.accumulator.inputs.push((index, slot.clone()));
            }
        }
        if bind {
            prior.entry(&spec.name).or_insert(readings.len());
        }
        readings.push(reading);
    }
    Ok(readings)
}
#[derive(Clone)]
pub(crate) enum MeasOutcome {
    Resolved(f64),
    Unresolved(String),
}

impl From<Result<(&str, f64)>> for MeasOutcome {
    fn from(result: Result<(&str, f64)>) -> Self {
        match result {
            Ok((_, x)) => Self::Resolved(x),
            Err(e) => Self::Unresolved(e.to_string()),
        }
    }
}

#[derive(Default)]
pub(crate) struct Measurements(Vec<(String, MeasOutcome)>);

impl Measurements {
    pub(crate) fn add(&mut self, name: &str, mut value: MeasOutcome, coordinate: Option<&str>) {
        let name = if let Some(coordinate) = coordinate {
            if let MeasOutcome::Unresolved(reason) = &mut value {
                *reason = format!("{coordinate}: {reason}");
            }
            format!("{name}@{coordinate}")
        } else {
            name.to_owned()
        };
        self.0.push((name, value));
    }

    pub fn record(&mut self, readings: &[Reading]) {
        for m in readings {
            self.add(m.name(), m.finish().into(), None);
        }
    }

    pub fn record_slice(&mut self, readings: &[Reading], coordinate: &str) {
        for m in readings {
            self.add(m.name(), m.finish().into(), Some(coordinate));
        }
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

    pub fn json_values(&self) -> impl Iterator<Item = (&str, String)> {
        self.0.iter().map(|(name, value)| {
            let number = match value {
                MeasOutcome::Resolved(v) => format!("{v:e}"),
                MeasOutcome::Unresolved(_) => "null".into(),
            };
            (name.as_str(), number)
        })
    }

    pub fn fields(&self) -> String {
        if self.0.is_empty() {
            return String::new();
        }
        let values = self
            .json_values()
            .map(|(name, value)| format!("{}:{value}", crate::quoted(name)))
            .collect::<Vec<_>>()
            .join(",");
        let mut fields = format!(r#","measurements":{{{values}}}"#);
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
        return Err(crate::Exit::Inconclusive.error("one or more measurements did not resolve"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::probe_core::crossing_coordinate;

    #[test]
    fn pulse_restart_point_samples_use_the_new_cycle_even_at_stop() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("pulse.sp");
        std::fs::write(
            &file,
            format!(
                "Pulse restart
V1 x 0 PULSE(0 1 0 1n 1n 4n 2n)
R1 x 0 1k
.tran 0.5n 4n
.meas tran before FIND v(x) AT={}
.meas tran restart FIND v(x) AT=2n
.meas tran last FIND v(x) AT=4n
.end",
                2e-9 - 16. * f64::EPSILON * 2e-9
            ),
        )?;
        let deck = crate::deck::load_deck(&file, &Default::default())?;
        let mut circuit = deck.circuit()?;
        let x = circuit.node("x").unwrap();
        let mut readings = start(&deck.measures, "tran", &circuit)?;
        let mut resets = Vec::new();
        let solver = crate::solver_options::Surface::BatchPlan.resolve(&Default::default())?;
        let config = crate::sim::control::transient_config(&deck, &mut circuit, 0, &solver)?;
        crate::sim::control::transient(
            &deck,
            circuit,
            config,
            &mut readings,
            vec![],
            |_| Ok(()),
            |time, _, read| {
                if time == 2e-9 || time == 4e-9 {
                    resets.push(read(x));
                }
                Ok(())
            },
        )?;
        assert_eq!(resets, [0., 0.]);
        assert_eq!(readings[0].finish()?.1, 1.);
        assert_eq!(readings[1].finish()?.1, 0.);
        assert_eq!(readings[2].finish()?.1, 0.);
        Ok(())
    }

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
    fn issue_2138_expression_thresholds_never_prune_replay_blocks() -> Result<()> {
        for op in ["when", "find v(c) when", "deriv v(c) when"] {
            let spec = Measure::parse(
                &format!("tran m {op} v(a)='100*v(b,ref)' rise=1"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            assert!(spec.accumulator().may_contribute(|_| -> Result<_> {
                panic!("raw bounds cannot exclude a crossing of a scaled threshold")
            })?);
        }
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
            "find v(a) at=1",
            "when v(a)=1",
            "find v(a) when v(a)=1",
            "deriv v(a) at=1",
            "deriv v(a) when v(a)=1",
            "integ v(a) from=0 to=1",
            "integ p(a,vs)",
        ] {
            assert_unresolved(op, &samples, "encountered decreasing transient timestamps");
        }
        for op in ["trig at=0 targ v(a) val=1", "avg p(a,vs)"] {
            let err = transient_value(op, &samples).unwrap_err();
            assert!(err.to_string().contains("decreasing transient timestamps"));
        }
    }

    #[test]
    fn derivative_at_print_start_rejects_an_instantaneous_jump() -> Result<()> {
        let mut m = Measure::parse(
            "tran slope deriv v(a) at=1",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        m.default_tran_start(1.);
        for (start, expected) in [(1., Some(2.)), (2., None)] {
            let mut acc = m.accumulator();
            for (t, v) in [(0., 0.), (1., 1.), (1., start), (2., 3.)] {
                acc.record(t, [v, 0.]);
            }
            assert_eq!(acc.value(), expected);
        }
        Ok(())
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
        for op in [
            "find v(a) at=0",
            "when v(a)=1",
            "find v(a) when v(a)=1",
            "deriv v(a) at=1",
            "integ v(a)",
        ] {
            assert_unresolved(
                op,
                &[(0., 0.), (f64::NAN, 1.), (2., 2.)],
                "encountered a non-finite coordinate",
            );
        }
        for op in ["deriv v(a) at=1", "integ v(a)"] {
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
    fn trap_constant_rail_integrates_dense_current_between_restarts() -> Result<()> {
        let mut builder = zams_solve::CircuitBuilder::new();
        let p = builder.node("p");
        let n = builder.node("n");
        builder.named_voltage("vs", p, n, zams_solve::Source::Dc(2.), Default::default())?;
        builder.resistor(n, GROUND, 1.);
        let circuit = builder.build()?;
        let spec = Measure::parse(
            "tran e integ p(p, n, vs)",
            str::to_owned,
            str::to_owned,
            crate::expr::scalar,
        )?;
        let mut reading = spec.start(&circuit)?;
        let sim = zams_solve::Simulator::new(
            circuit,
            zams_solve::Config {
                method: zams_solve::Method::SpiceTrap,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        // V=2, I=-u². Endpoint interpolation alone would give 1 J.
        let step = DenseStep {
            first: [2., 0., 0.].into(),
            stage: vec![2., 0., -0.25],
            last: [2., 0., -1.].into(),
            method: zams_solve::Method::SpiceTrap,
            ..parabola()
        };
        reading.sample_step(&step, &sim, &step.first, false)?;
        assert!((reading.finish()?.1 - 2. / 3.).abs() < 2e-15);
        Ok(())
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
    fn dense_par_find_and_when_match_behavioral_sources_across_a_turn() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("dense.sp");
        std::fs::write(
            &file,
            "One ramp step
V1 a 0 PWL(0 0 1 1)
Bx x 0 V={4 * v(a) * (1 - v(a))}
By y 0 V={2 + v(a) * v(a)}
.tran 1 1
.meas tran reference FIND v(y) WHEN v(x)=0.75 FALL=1
.meas tran output FIND PAR('2 + v(a) * v(a)') WHEN v(x)=0.75 FALL=1
.meas tran both FIND PAR('2 + v(a) * v(a)') WHEN PAR('4 * v(a) * (1 - v(a))')=0.75 FALL=1
.end",
        )?;
        let deck = crate::deck::load_deck(&file, &Default::default())?;
        let config = zams_solve::Config {
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = zams_solve::Simulator::new(deck.circuit()?, config, vec![], true)?;
        let (step, _) = sim.step(1.)?;
        assert_eq!((step.start, step.end), (0., 1.));
        // Both endpoints are below threshold. Splitting at the peak at
        // t=0.5 exposes the falling crossing at t=0.75, where y=2+0.75².
        let x = sim.circuit.node("x").unwrap();
        assert!(step.node_at(x, 0.) < 0.75 && step.node_at(x, 1.) < 0.75);
        assert!(step.node_at(x, 0.5) > 0.75);
        let mut readings = start(&deck.measures, "tran", &sim.circuit)?;
        assert_eq!(readings.len(), 3);
        for reading in &mut readings {
            reading.sample_dense(&step, [0., 1.], [step.start, step.end]);
        }
        let reference = readings[0].finish()?.1;
        assert!((reference - 2.5625).abs() < 1e-12);
        for reading in &readings[1..] {
            let (name, value) = reading.finish()?;
            assert!((value - reference).abs() < 1e-12, "{name}: {value}");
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
            ("find v(n) when v(p)='v(n)+0.75' rise=1", 4.),
            ("deriv v(p,n) when v(p)='v(n)+0.75' fall=1", -2.),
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
            // The window follows 170 -> 190 -> 170 through the cut.
            ("min vp(a) from=1 to=4", Some(175.)),
            ("max vp(a) from=1 to=4", Some(190.)),
            ("min vp(a) from=3 to=5", Some(185.)),
            ("max vp(a) from=5 to=7", Some(185.)),
            ("min vp(a) from=5 to=7", Some(175.)),
            ("find vp(a) at=1", Some(175.)),
            ("find ip(v1) at=3", Some(185.)),
            ("find vp(a) when ip(v1)=185 rise=1", Some(185.)),
            ("when vp(a)=0 cross=1", None),
            ("when ip(v1)=-180 rise=1", None),
            ("when ip(v1)=180 rise=1", Some(2.)),
            ("when vp(a)=180 fall=1", Some(6.)),
            ("when vp(a)=185 cross=last", Some(5.)),
            (
                "trig vp(a) val=175 rise=1 targ ip(v1) val=185 rise=1",
                Some(2.),
            ),
            ("deriv vp(a) at=1", Some(5.)),
            ("deriv ip(v1) when vp(a)=185 fall=1", Some(-5.)),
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
            assert_eq!(acc.finish()?.1.to_bits(), phase_near(end, 170.).to_bits());
        }
        Ok(())
    }

    #[test]
    fn first_transient_segment_retains_steep_edges_and_real_jumps() -> Result<()> {
        // Earlier than the spurious 7e-22 s crossing in #1485. Rounding
        // the weight 1/5 before multiplying by this span loses one ulp.
        let dt = 7. * 2_f64.powi(-72);
        for (selector, x, y) in [("rise", 1., 3.5), ("fall", 2., -0.5)] {
            let op = format!("when v(a)=1.5 {selector}=1");
            let hit = transient_value(&op, &[(0., x), (dt, y)])?;
            assert_eq!(hit.to_bits(), (dt / 5.).to_bits());
            assert_eq!(transient_value(&op, &[(0., x), (0., y)])?, 0.);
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
        assert!(!ArcKind::Dc.level_equal(0., f64::from_bits(1)));
        assert!(!ArcKind::Dc.level_equal(f64::MAX, f64::INFINITY));
        assert!(!ArcKind::Dc.level_equal(1., f64::from_bits(1_f64.to_bits() + 5)));
        assert!(ArcKind::Dc.level_equal(-1., -above));
        Ok(())
    }

    #[test]
    fn ac_par_phase_interpolates_across_the_branch_cut() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("phase.sp");
        std::fs::write(
            &file,
            "phase\nV1 a 0 ac 1\n.ac lin 2 1 3\n.meas ac mid find par('vp(a)') at=2\n.end",
        )?;
        let deck = crate::deck::load_deck(&file, &Default::default())?;
        let circuit = deck.circuit()?;
        let a = circuit.node("a").unwrap();
        let mut reading = deck.measures[0].start(&circuit)?;
        for (f, degrees) in [(1., 170_f64), (3., -170.)] {
            let (im, re) = degrees.to_radians().sin_cos();
            let values = reading.ac_values(|n| if n == a { (re, im) } else { (0., 0.) });
            reading.record_ac(f, values);
        }
        assert_eq!(reading.value(), Some(180.));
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
    fn dc_when_bounds_grid_roundoff_on_both_sides() -> Result<()> {
        for (window, sign) in [("from=0.5", -1.), ("to=0.5", 1.)] {
            let when = Measure::parse(
                &format!("dc hit when v(out)=1 {window}"),
                str::to_owned,
                str::to_owned,
                crate::expr::scalar,
            )?;
            for (steps, expected) in [(3., Some(0.5)), (5., None)] {
                let mut acc = when.accumulator();
                acc.record(-1., [0., 0.]);
                acc.record(0.5 + sign * steps * f64::EPSILON, [1., 0.]);
                assert_eq!(acc.value(), expected, "{window} {steps}");
            }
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
            ("ac m find vp(a) when vm(b)=0.75", 185.),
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
