use crate::{
    cards::{positional, positional_pair},
    expr::{scalar, Expr},
    Result,
};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::sync::{
    atomic::{AtomicBool, Ordering},
    Arc,
};
use zams_solve::{
    CircuitBuilder, DerivativeLaw, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Mos1, Node,
    Source, SpiceDeck, GROUND,
};

pub(crate) mod laplace;
pub(crate) mod poly;
pub(crate) mod resistance;
pub(crate) mod table;

// A local M has its own draw index, separate from the source coefficients.
pub(crate) const SOURCE_M_INDEX: usize = usize::MAX;

#[derive(PartialEq)]
pub enum Control {
    Voltage {
        p: String,
        n: String,
        td: Option<f64>,
    },
    Current(String),
}
pub type LocatedExtra = (Extra, Option<zams_solve::SourceLine>);

#[derive(PartialEq)]
pub struct SpectreMos1 {
    pub model: Mos1,
    pub junctions: [f64; 2],
}

impl std::ops::Deref for SpectreMos1 {
    type Target = Mos1;
    fn deref(&self) -> &Mos1 {
        &self.model
    }
}

#[derive(PartialEq)]
pub struct Relay {
    pub closed: f64,
    pub open: f64,
    position: Expr,
    multiplier: f64,
}

impl Relay {
    pub fn bind(
        name: String,
        pins: &[String],
        [lo, hi]: [f64; 2],
        [closed, open]: [f64; 2],
        multiplier: f64,
    ) -> Result<Extra> {
        let [p, n, cp, cn] = pins else {
            return Err("expected four relay terminals".into());
        };
        if !multiplier.is_finite() || multiplier <= 0. {
            return Err(format!(
                "{name}: multiplier m must be finite and positive, got {multiplier}"
            )
            .into());
        }
        let mut position = Expr::parse(&format!("min(1,max(0,(control-({lo}))/({})))", hi - lo))?;
        position.bind(&mut |_| Ok(Expr::Voltage(cp.clone(), cn.clone())))?;
        let relay = Self {
            closed,
            open,
            position,
            multiplier,
        };
        let conductance = relay.interpolate(
            Expr::Number(open.recip()),
            Expr::Number(closed.recip() - open.recip()),
        );
        let voltage = Expr::Voltage(p.clone(), n.clone());
        let expr = relay.scaled(Self::product(voltage, conductance));
        Ok(Extra::Behavior {
            name,
            p: p.clone(),
            n: n.clone(),
            kind: BehaviorKind::Relay(Box::new(relay)),
            expr,
            td: None,
        })
    }

    fn product(a: Expr, b: Expr) -> Expr {
        Expr::Op("*".into(), Box::new(a), Box::new(b))
    }

    // Keep the original cubic law and evaluation order, base + span*x*x*(3-2*x).
    fn interpolate(&self, base: Expr, span: Expr) -> Expr {
        let x = &self.position;
        let quadratic = Self::product(Self::product(span, x.clone()), x.clone());
        let twice = Self::product(Expr::Number(2.), x.clone());
        let factor = Expr::Op("-".into(), Box::new(Expr::Number(3.)), Box::new(twice));
        let weighted = Self::product(quadratic, factor);
        Expr::Op("+".into(), Box::new(base), Box::new(weighted))
    }

    fn scaled(&self, value: Expr) -> Expr {
        if self.multiplier == 1. {
            value
        } else {
            Self::product(value, Expr::Number(self.multiplier))
        }
    }

    fn sensitivity(
        &self,
        name: &str,
        nodes: &mut Vec<Node>,
        b: &mut CircuitBuilder,
    ) -> Result<Expr> {
        // Solve R * I = V(p,n) for each contact. Interpolating these two
        // currents retains the control slope as well as both R derivatives.
        let mut current = |axis: &str, r: f64| -> Result<Expr> {
            if r == f64::INFINITY {
                return Ok(Expr::Number(0.));
            }
            let i = b.aux_unknown();
            b.vccs(i, GROUND, nodes[0], nodes[1], -1.);
            b.vccs(i, GROUND, i, GROUND, r);
            b.record_sens_gain(
                &format!("{name}.{axis}"),
                (i, GROUND),
                (i, GROUND),
                r,
                false,
            )?;
            nodes.push(i);
            Ok(Expr::Input(nodes.len() - 1))
        };
        let closed = current("rclosed", self.closed)?;
        let open = current("ropen", self.open)?;
        let span = Expr::Op("-".into(), Box::new(closed), Box::new(open.clone()));
        Ok(self.scaled(self.interpolate(open, span)))
    }
}

#[derive(PartialEq)]
pub enum BehaviorKind {
    Voltage,
    /// An internal voltage observable used only by a PAR measurement.
    Measurement,
    Current,
    Relay(Box<Relay>),
    Poly {
        voltage: bool,
        polynomial: Box<poly::Polynomial>,
    },
    Charge,
    /// L(x) * dI/dt, stamped as a voltage law with an explicit derivative.
    Inductance,
    Flux,
    Resistance {
        noise: Option<zams_solve::ResistorNoise>,
        kelvin: f64,
    },
}

// A constant-folded behavioral law has no scalar card parameter to vary.
#[derive(Clone, Copy, PartialEq)]
pub enum Resistance {
    Card(f64),
    Folded(f64),
}

impl Resistance {
    pub fn ohms(self) -> f64 {
        match self {
            Self::Card(r) | Self::Folded(r) => r,
        }
    }
}

pub(crate) enum TransientAdjoint<'a> {
    Sens,
    Mismatch(crate::front::DrawKey<'a>),
}

#[derive(PartialEq)]
pub enum Extra {
    FileSource {
        name: String,
        multiplier: f64,
        voltage: bool,
        pins: [String; 2],
        points: crate::spectre::pwl::Points,
        repeat: Option<f64>,
        delay: f64,
        ac: zams_solve::Complex64,
        polar: Option<(f64, f64)>,
        dc: Option<f64>,
        keep_waveform: bool,
    },
    CurrentSwitch {
        name: String,
        pins: [String; 2],
        control: String,
        multiplier: f64,
        ron: f64,
        roff: Option<f64>,
        threshold: f64,
        hysteresis: f64,
        on: bool,
    },
    Mos1([String; 4], Box<SpectreMos1>, String, String),
    Resistor(String, [String; 2], Resistance),
    Nodeset(String, f64),
    Linear {
        name: String,
        p: String,
        n: String,
        voltage: bool,
        control: Control,
        gain: f64,
    },
    Behavior {
        name: String,
        p: String,
        n: String,
        kind: BehaviorKind,
        expr: Expr,
        td: Option<f64>,
    },
    Laplace {
        name: String,
        p: String,
        n: String,
        voltage: bool,
        input: [String; 2],
        transfer: laplace::Transfer,
    },
    Mutual(String, String, String, f64),
}

fn eg_assignment(tail: &str) -> Option<(&str, &str)> {
    // VALUE can also be the first control node of a linear source. Without
    // '=', require a delimited expression, which may itself contain '='.
    let (mode, rhs) = positional(tail);
    if mode.eq_ignore_ascii_case("value") && rhs.starts_with(['{', '\'']) {
        return Some((mode, rhs));
    }
    let (lhs, rhs) = tail.split_once('=')?;
    let mode = lhs.trim();
    ["value", "vol", "cur"]
        .iter()
        .any(|key| mode.eq_ignore_ascii_case(key))
        .then_some((mode, rhs))
}

pub(crate) fn eg_value(tail: &str) -> Option<&str> {
    eg_assignment(tail).map(|(_, rhs)| rhs)
}

// Share E/G pin recognition between extraction and port ERC. Rewriting
// requires slices of the original card, including when TD precedes a pin.
pub(crate) fn eg_control_pins<'a>(name: &str, tail: &'a str) -> Result<Vec<&'a str>> {
    let delay = crate::cards::scalar_option(tail, "TD")?;
    let tail = match delay {
        Some((before, _, after)) if before.trim().is_empty() => {
            after.trim_start_matches(|c: char| c.is_whitespace() || c == ',')
        }
        _ => tail,
    };
    if let Some(card) = laplace::Card::recognize(tail)? {
        return Ok(card.input.into());
    }
    if let Some(args) = poly::arguments(tail) {
        return Ok(poly::parse(args)?.controls.into_iter().flatten().collect());
    }
    if eg_value(tail).is_some() {
        return Ok(Vec::new());
    }
    if let Some(card) = table::Card::recognize(tail) {
        return Ok(card.control_pins());
    }
    // A TD assignment can also sit between the two control pins.
    let (cp, cn, _) = match delay {
        Some((before, _, after))
            if positional(before).1.is_empty() && !before.trim().is_empty() =>
        {
            let (cn, rest) = positional(after);
            (positional(before).0, cn, rest)
        }
        _ => source_pair(name, tail, "control")?,
    };
    Ok(vec![cp, cn])
}

fn freq_table(law: &str) -> bool {
    let law = law.trim_start();
    law.get(..4).is_some_and(|s| s.eq_ignore_ascii_case("freq"))
        && law[4..].trim_start().starts_with(['{', '('])
}

fn b_source(tail: &str) -> Result<(bool, &str)> {
    let expected = "expected V= or I= assignment";
    let (mode, rhs) = tail
        .split_once('=')
        .filter(|(_, rhs)| !rhs.starts_with('='))
        .ok_or(expected)?;
    let mode = mode.trim();
    let voltage = match mode {
        "V" | "v" => true,
        "I" | "i" => false,
        _ => return Err(expected.into()),
    };

    // Check inside an outer SPICE quote, but pass the original law to Expr.
    let rhs = rhs.trim();
    let body = rhs
        .strip_prefix('\'')
        .and_then(|s| s.strip_suffix('\''))
        .unwrap_or(rhs);
    // The field scanner checks nesting and keeps comparison operators intact.
    let fields = crate::front::comma_fields(body)
        .map_err(|_| format!("unbalanced braces, parentheses or quotes in {mode}={rhs}"))?;
    for pair in fields.windows(2) {
        if pair[1] == "=" && matches!(pair[0], "V" | "v" | "I" | "i") {
            if pair[0].eq_ignore_ascii_case(mode) {
                return Err(format!("duplicate {mode}= assignment").into());
            }
            return Err("cannot specify both V= and I=".into());
        }
    }
    if body
        .chars()
        .all(|c| c.is_whitespace() || matches!(c, '{' | '}' | '(' | ')'))
    {
        return Err(format!("empty expression after {mode}=").into());
    }
    Ok((voltage, rhs))
}

// Keep bus names such as a(4) intact inside a parenthesized pair. Never
// register an option (e.g. TD=1n in place of a return pin) as a new node.
pub(crate) fn source_pair<'a>(
    name: &str,
    text: &'a str,
    role: &str,
) -> Result<(&'a str, &'a str, &'a str)> {
    let expected = || format!("{name}: expected two {role} nodes");
    let (a, b, tail) = if let Some(group) = text.strip_prefix('(') {
        let mut depth = 1;
        let end = group
            .find(|c| {
                match c {
                    '(' => depth += 1,
                    ')' => depth -= 1,
                    _ => (),
                }
                depth == 0
            })
            .ok_or_else(expected)?;
        let (a, b, rest) = positional_pair(&group[..end]);
        if !rest.is_empty() {
            return Err(expected().into());
        }
        (a, b, group[end + 1..].trim_start_matches([',', ' ', '\t']))
    } else {
        positional_pair(text)
    };
    for pin in [a, b] {
        if pin.is_empty()
            || pin.contains('=')
            || (pin.contains(['(', ')']) && crate::front::comma_fields(pin).is_err())
        {
            return Err(expected().into());
        }
    }
    Ok((a, b, tail))
}

// Use the source reader's pin and option grammar for positional gain edits.
pub(crate) fn replace_linear_gain(name: &str, args: &str, value: &str) -> Result<String> {
    use std::fmt::Write as _;
    let kind = name.as_bytes()[0].to_ascii_lowercase();
    let voltage_control = matches!(kind, b'e' | b'g');
    let (p, n, tail) = source_pair(name, args, "output")?;
    let (law, option) = if voltage_control {
        source_option(name, kind, tail, "TD")?
    } else {
        source_option(name, kind, tail, "M")?
    };
    let law = law.trim();
    if poly::arguments(law).is_some()
        || (voltage_control
            && (eg_value(law).is_some()
                || table::Card::recognize(law).is_some()
                || laplace::Card::recognize(law)?.is_some()))
    {
        return Err(format!(
            "unsupported alter target {name}: gain requires a linear {} source",
            (kind as char).to_ascii_uppercase()
        )
        .into());
    }
    let mut card = format!("{name} {p} {n}");
    let (gain, multiplier) = if voltage_control {
        let (a, b, gain) = source_pair(name, law, "control")?;
        write!(card, " {a} {b}")?;
        if kind == b'g' {
            source_option(name, kind, gain, "M")?
        } else {
            (gain.into(), None)
        }
    } else {
        let (branch, gain) = positional(law);
        if branch.is_empty() || branch.contains('=') {
            return Err(format!("{name}: expected a controlling branch").into());
        }
        write!(card, " {branch}")?;
        (gain.into(), option)
    };
    if gain.trim().is_empty() {
        return Err(format!("{name}: missing gain").into());
    }
    Expr::check_syntax(&gain).map_err(|e| format!("{name}: invalid gain: {e}"))?;
    write!(card, " {value}")?;
    if let Some(m) = multiplier {
        write!(card, " M={m}")?;
    }
    if let Some(td) = option.filter(|_| voltage_control) {
        write!(card, " TD={td}")?;
    }
    Ok(card)
}

// Removing an option must not join fragments of a malformed expression.
// Linear gains may follow options. Keep B and VALUE laws together.
fn source_option<'a>(
    name: &str,
    kind: u8,
    text: &'a str,
    key: &str,
) -> Result<(Cow<'a, str>, Option<&'a str>)> {
    let Some((before, value, after)) =
        crate::cards::scalar_option(text, key).map_err(|e| format!("{name}: {e}"))?
    else {
        return Ok((text.into(), None));
    };
    let separator = |c: char| c.is_whitespace() || c == ',';
    let left = before.trim_end_matches(separator);
    let right = after.trim_start_matches(separator);
    let split = match (key, kind) {
        ("M", b'b') => true,
        ("M", b'g') => !left.is_empty(),
        ("M", b'f' | b'h') => poly::arguments(left).is_none() && !positional(left).1.is_empty(),
        _ => {
            let rhs = eg_value(left);
            rhs == Some("")
                || rhs.unwrap_or_else(|| positional_pair(left).2).ends_with([
                    '+', '-', '*', '/', '^', '%', '?', ':', '!', '=', '<', '>', '&', '|',
                ])
        }
    };
    if split && !right.is_empty() {
        return Err(format!("{name}: {key} cannot split a source expression").into());
    }
    let rest = match (left, right) {
        ("", rest) | (rest, "") => rest.into(),
        _ => format!("{left} {right}").into(),
    };
    Ok((rest, Some(value)))
}

fn scaled_gain(name: &str, gain: f64, scaled: f64) -> Result<f64> {
    if !scaled.is_finite() {
        return Err(format!("{name}: non-finite multiplied gain").into());
    }
    if gain != 0. && scaled == 0. {
        return Err(format!("{name}: multiplied gain underflow").into());
    }
    Ok(scaled)
}

// Storage quadrature and knot finding require a memoryless affine law.
pub(crate) fn affine_law(expr: &Expr) -> bool {
    affine_expression(expr, false, &|_| false)
}

// Prove affinity from the complete law, before or after binding inputs.
// Matching slopes at sampled phases cannot exclude an inactive nonlinear arm.
fn affine_expression(expr: &Expr, allow_ddt: bool, fixed: &dyn Fn(&Expr) -> bool) -> bool {
    let affine = |x: &Expr| affine_expression(x, allow_ddt, fixed);
    let constant = |x: &Expr| x.constant_value().is_ok() || fixed(x);
    match expr {
        Expr::Number(_) | Expr::Voltage(..) | Expr::Current(_) | Expr::Input(_) => true,
        Expr::Neg(x) => affine(x),
        // Before derivative rows are allocated, C and L coefficients
        // multiply ddt(V) and ddt(I). The operand must itself be affine.
        Expr::Call(name, args) if allow_ddt && name == "ddt" => {
            matches!(args.as_slice(), [x] if affine_law(x))
        }
        Expr::Op(op, x, y) => match op.as_str() {
            "+" | "-" => affine(x) && affine(y),
            "*" => constant(x) && affine(y) || constant(y) && affine(x),
            "/" => (y.constant_value().is_ok_and(|v| v != 0.) || fixed(y)) && affine(x),
            _ => false,
        },
        _ => false,
    }
}

fn affine_load(expr: &Expr, resistor: bool) -> bool {
    if resistor {
        // The actual current is (Vp - Vn) / R.
        expr.constant_value().is_ok_and(|r| r > 0.)
    } else {
        affine_expression(expr, true, &|_| false)
    }
}

fn bind_per_copy_currents(expr: &mut Expr, m: f64) -> Result<()> {
    expr.bind(&mut |input| match input {
        Expr::Current(name) => Ok(Expr::per_copy_current(name.clone(), m)),
        _ => Ok(input.clone()),
    })
}

fn step_predicates(expr: &Expr) -> Vec<Expr> {
    let mut guards = Vec::new();
    if expr.uses_time() && !expr.is_continuous_expr() {
        crate::expr::knots::thresholds(expr, &mut guards, &mut Vec::new());
        guards.retain(Expr::uses_time);
    }
    guards
}

impl Extra {
    pub(crate) fn voltage_law(&self) -> Option<(&str, &Expr)> {
        match self {
            Self::Behavior {
                name,
                kind: BehaviorKind::Voltage,
                expr,
                ..
            } => Some((name, expr)),
            _ => None,
        }
    }

    // Mismatch compares the bound predicates on both sides of each draw.
    // A named but fixed threshold need not disable a load sensitivity.
    pub(crate) fn step_predicates(&self) -> Vec<Expr> {
        self.voltage_law()
            .map_or_else(Vec::new, |(_, expr)| step_predicates(expr))
    }

    pub(super) fn bind_fixed_load(&mut self, voltage: impl Fn(&str) -> Option<f64>) -> Result<()> {
        let Self::Behavior {
            kind,
            expr,
            td: None,
            ..
        } = self
        else {
            return Ok(());
        };
        let resistor = match kind {
            BehaviorKind::Current
            | BehaviorKind::Charge
            | BehaviorKind::Inductance
            | BehaviorKind::Flux
            | BehaviorKind::Poly { voltage: false, .. } => false,
            BehaviorKind::Resistance { .. } => true,
            _ => return Ok(()),
        };
        if affine_load(expr, resistor) {
            return Ok(());
        }
        let mut candidate = expr.clone();
        candidate.bind(&mut |input| {
            if let Expr::Voltage(p, n) = input {
                if let (Some(a), Some(b)) = (voltage(p), voltage(n)) {
                    return Ok(Expr::Number(a - b));
                }
            }
            Ok(input.clone())
        })?;
        // Leave the original control columns intact for all nonlinear laws.
        if affine_load(&candidate, resistor) {
            *expr = candidate;
        }
        Ok(())
    }

    // Prove linearity structurally. Sampling the slope would mistake
    // saturating and piecewise laws for ideal parallel windings.
    fn linear_inductance(&self) -> Option<f64> {
        let Self::Behavior {
            kind: BehaviorKind::Flux,
            expr,
            name,
            td: None,
            ..
        } = self
        else {
            return None;
        };
        fn affine(expr: &Expr, name: &str) -> Option<(f64, f64)> {
            match expr {
                Expr::Current(id) if id == name => Some((1., 0.)),
                Expr::Number(v) => Some((0., *v)),
                Expr::Neg(arg) => {
                    let (a, b) = affine(arg, name)?;
                    Some((-a, -b))
                }
                Expr::Op(op, x, y) => {
                    let (a, b) = affine(x, name)?;
                    let (c, d) = affine(y, name)?;
                    match op.as_str() {
                        "^" | "**" if c == 0. && d == 1. => Some((a, b)),
                        "+" => Some((a + c, b + d)),
                        "-" => Some((a - c, b - d)),
                        "*" if a == 0. || c == 0. => Some((a * d + b * c, b * d)),
                        "/" if c == 0. && d != 0. => Some((a / d, b / d)),
                        _ => None,
                    }
                }
                _ => None,
            }
        }
        let (l, offset) = affine(expr, name)?;
        (offset == 0. && l.is_finite() && l > 0.).then_some(l)
    }

    fn constant_voltage(&self) -> Option<f64> {
        match self {
            Self::Behavior {
                kind: BehaviorKind::Voltage | BehaviorKind::Poly { voltage: true, .. },
                expr,
                td: None,
                ..
            } => expr.constant_value().ok(),
            _ => None,
        }
    }

    pub(crate) fn mos1_name(&self) -> Option<&String> {
        match self {
            Self::Mos1(_, _, name, _) => Some(name),
            _ => None,
        }
    }

    pub(crate) fn branch_name(&self) -> Option<&String> {
        match self {
            Self::Behavior {
                kind: BehaviorKind::Measurement,
                ..
            } => None,
            Self::FileSource { name, .. }
            | Self::CurrentSwitch { name, .. }
            | Self::Linear { name, .. }
            | Self::Behavior { name, .. }
            | Self::Laplace { name, .. } => Some(name),
            _ => None,
        }
    }

    // Local branches carry the sum over parallel copies. Evaluate the law
    // with per-copy inputs, then sum only current outputs.
    pub(crate) fn apply_multiplicity(&mut self, m: f64) -> Result<()> {
        match self {
            Self::Behavior { kind, expr, .. } => {
                bind_per_copy_currents(expr, m)?;
                if let BehaviorKind::Poly {
                    voltage,
                    polynomial,
                } = kind
                {
                    polynomial.multiply(m, !*voltage)?;
                }
                if matches!(
                    kind,
                    BehaviorKind::Current
                        | BehaviorKind::Charge
                        | BehaviorKind::Poly { voltage: false, .. }
                ) {
                    let law = std::mem::replace(expr, Expr::Number(0.));
                    *expr = Expr::Op("*".into(), Box::new(law), Box::new(Expr::Number(m)));
                }
            }
            Self::Linear {
                name,
                voltage,
                control,
                gain,
                ..
            } => {
                match (control, *voltage) {
                    (Control::Voltage { .. }, false) => {
                        *gain = scaled_gain(name, *gain, *gain * m)?
                    }
                    (Control::Current(_), true) => *gain = scaled_gain(name, *gain, *gain / m)?,
                    // For F the input and output factors cancel exactly.
                    _ => (),
                }
            }
            Self::Laplace {
                voltage: false,
                transfer,
                ..
            } => transfer.multiply_gain(m)?,
            _ => (),
        }
        Ok(())
    }

    pub fn parse(
        (name, cmd, args, adjoint): (&str, &str, &str, Option<TransientAdjoint<'_>>),
        node: impl Fn(&str) -> String,
        branch: impl Fn(&str) -> String,
        probe: impl Fn(&Expr) -> Expr,
        value: impl Fn(&str) -> Result<f64>,
        coefficient: impl Fn(usize, &str) -> Result<f64>,
        record_gain: impl FnOnce(f64, f64),
    ) -> Result<Self> {
        let kind = cmd
            .bytes()
            .next()
            .ok_or("missing device name")?
            .to_ascii_lowercase();
        if kind == b'k' {
            let (p, n, tail) = positional_pair(args);
            if n.is_empty() || tail.is_empty() {
                return Err(format!(
                    "{name}: expected two inductor names and a coupling coefficient"
                )
                .into());
            }
            let (a, b) = (branch(p), branch(n));
            if a.eq_ignore_ascii_case(&b) {
                return Err(format!("{name}: self-coupling of inductor {a} is not allowed").into());
            }
            let requirement = "coupling coefficient must be finite and in [-1, 1]";
            let k = value(tail).map_err(|e| format!("{name}: {requirement} ({tail}: {e})"))?;
            if !k.is_finite() || k.abs() > 1. {
                return Err(format!("{name}: {requirement}, got {k}").into());
            }
            return Ok(Self::Mutual(name.into(), a, b, k));
        }
        let (p, n, tail) = source_pair(name, args, "output")?;
        if kind != b'b' && tail.is_empty() {
            return Err(format!("missing fields on {name}").into());
        }
        let (p, n) = (node(p), node(n));
        if matches!(kind, b'e' | b'g' | b'b') {
            // FREQ is also a legal control node or gain parameter.
            let law = if kind == b'b' {
                tail.split_once('=').map_or(tail, |(_, rhs)| rhs)
            } else {
                eg_value(tail).unwrap_or_else(|| positional_pair(tail).2)
            };
            if freq_table(tail) || freq_table(law) {
                return Err(
                    zams_api::support::binding_error(zams_api::support::Kind::Freq, name).into(),
                );
            }
        }
        let (tail, td) = if matches!(kind, b'e' | b'g') {
            use zams_api::support::{binding_error, Kind};
            let first = positional(tail).0;
            if first.eq_ignore_ascii_case("laplace")
                && tail[first.len()..].trim_start().starts_with('{')
            {
                return Err(binding_error(Kind::Pspice, name).into());
            }
            // Reserve a distinct draw from the gain, POLY/TABLE coefficients and TABLE M.
            let (law, delay) = source_option(name, kind, tail, "TD")?;
            let td = delay
                .map(|s| coefficient(usize::MAX - 1, s))
                .transpose()
                .map_err(|e| format!("{name}: invalid TD: {e}"))?;
            if td.is_some_and(|td| !td.is_finite() || td < 0.) {
                return Err(format!("{name}: TD must be finite and nonnegative").into());
            }
            (law, td)
        } else {
            (tail.into(), None)
        };
        let tail = tail.trim();
        // Validate the assignment before scanning its RHS for options so
        // malformed B laws keep the source-specific syntax diagnostic.
        let (b_voltage, tail) = if kind == b'b' {
            let (voltage, rhs) = b_source(tail).map_err(|e| format!("{name}: B source: {e}"))?;
            (Some(voltage), rhs)
        } else {
            (None, tail)
        };
        let (law, multiplier) =
            if matches!(kind, b'b' | b'f' | b'h') || (kind == b'g' && eg_value(tail).is_some()) {
                source_option(name, kind, tail, "M")?
            } else {
                (tail.into(), None)
            };
        // TABLE reserves the same draw index for its own M option.
        let multiplier_value = |s: &str| -> Result<f64> {
            let m = coefficient(SOURCE_M_INDEX, s)
                .map_err(|e| format!("{name}: invalid multiplier m: {e}"))?;
            if !m.is_finite() || m <= 0. {
                return Err(
                    format!("{name}: multiplier m must be finite and positive, got {m}").into(),
                );
            }
            Ok(m)
        };
        // Of the POLY cards only F and H parse a local M. H copies impose
        // the same voltage, so only inherited copies adjust its probe.
        let m = multiplier
            .map(multiplier_value)
            .transpose()?
            .filter(|_| kind != b'h');
        let tail = law.trim();
        if let Some(args) = poly::arguments(tail).filter(|_| kind != b'b') {
            let mut polynomial = if matches!(kind, b'f' | b'h') {
                poly::current_expression(args, branch, coefficient)
            } else {
                poly::expression(args, node, coefficient)
            }
            .map_err(|err| format!("{name} POLY: {err}"))?;
            let mut expr = polynomial.law();
            if let Some(m) = m {
                polynomial.scale = m;
                expr = Expr::Op("*".into(), Box::new(expr), Box::new(Expr::Number(m)));
            }
            return Ok(Self::Behavior {
                name: name.into(),
                p,
                n,
                kind: BehaviorKind::Poly {
                    voltage: matches!(kind, b'e' | b'h'),
                    polynomial: Box::new(polynomial),
                },
                expr,
                td,
            });
        }
        // A live input may own a draw even when another device already
        // contributed an axis to the mismatch ledger.
        let seed = match adjoint {
            Some(TransientAdjoint::Mismatch(key)) => Some(key),
            _ => None,
        };
        let mut explicit_pins = None;
        let behavior = if matches!(kind, b'e' | b'g') {
            if let Some(card) = laplace::Card::recognize(tail)? {
                if card.input.iter().any(|pin| pin.contains('=')) {
                    return Err(format!("{name}: expected two LAPLACE control nodes").into());
                }
                if td.is_some() {
                    return Err(zams_api::support::binding_error(
                        zams_api::support::Kind::Delay,
                        name,
                    )
                    .into());
                }
                return Ok(Self::Laplace {
                    name: name.into(),
                    p,
                    n,
                    voltage: kind == b'e',
                    input: card.input.map(node),
                    transfer: card
                        .transfer(coefficient)
                        .map_err(|e| laplace::at_element(name, e))?,
                });
            }
            if let Some((mode, rhs)) = eg_assignment(tail) {
                if mode.eq_ignore_ascii_case(if kind == b'e' { "cur" } else { "vol" }) {
                    return Err(format!("{name}: use VOL on E or CUR on G").into());
                }
                Some((kind == b'e', Expr::parse_live_with_seed(rhs, false, seed)?))
            } else {
                table::Card::recognize(tail)
                    .map(|card| {
                        // Validate even a one-point table. It folds to a
                        // constant and no longer contains a voltage probe.
                        if card.has_explicit_pins() {
                            let (a, b, _) = source_pair(name, tail, "control")?;
                            explicit_pins = Some((a, b));
                        }
                        // TABLE reads options before its alternating x,y
                        // fields and applies M to each ordinate before fitting.
                        let scale = std::cell::Cell::new(1.);
                        card.expression(kind == b'g', seed, |i, s| {
                            if i == SOURCE_M_INDEX {
                                let m = multiplier_value(s)?;
                                scale.set(m);
                                return Ok(m);
                            }
                            let v = coefficient(i, s)?;
                            if i % 2 == 1 && v != 0. && v * scale.get() == 0. {
                                return Err("multiplied TABLE ordinate underflow".into());
                            }
                            Ok(v)
                        })
                    })
                    .transpose()
                    .map_err(|err| format!("{name} TABLE: {err}"))?
                    .map(|expr| (kind == b'e', expr))
            }
        } else if let Some(voltage) = b_voltage {
            let expr = Expr::parse_live_with_seed(tail, true, seed)
                .map_err(|e| format!("{name}: B source: {e}"))?;
            Some((voltage, expr))
        } else {
            None
        };
        if let Some((voltage, mut expr)) = behavior {
            if let Some(m) = m {
                if voltage {
                    return Err(format!("{name}: M requires a current output").into());
                }
                expr = Expr::Op("*".into(), Box::new(expr), Box::new(Expr::Number(m)));
            }
            // Primitive transient sens has no axis for an edge parameter.
            // Inspect the predicates before binding names to their values.
            let variable_edge = voltage
                && matches!(adjoint, Some(TransientAdjoint::Sens))
                && step_predicates(&expr)
                    .iter()
                    .any(|guard| !guard.independent(true));
            expr.bind(&mut |e| match (e, explicit_pins) {
                (Expr::Voltage(..), Some((p, n))) => Ok(Expr::Voltage(node(p), node(n))),
                (Expr::Voltage(..) | Expr::Current(_), _) => Ok(probe(e)),
                (Expr::Name(k), _) => Ok(Expr::Number(value(k)?)),
                _ => Err(format!("{name}: unresolved source expression").into()),
            })?;
            if variable_edge && expr.independent(true) {
                return Err(crate::outcome::execution(format!(
                    "{name}: transient adjoint cannot differentiate a parameterized step time"
                )));
            }
            return Ok(Self::Behavior {
                name: name.into(),
                p,
                n,
                kind: if voltage {
                    BehaviorKind::Voltage
                } else {
                    BehaviorKind::Current
                },
                expr,
                td,
            });
        }
        let parse_gain = |s: &str| -> Result<f64> {
            if s.is_empty() {
                return Err(format!("{name}: missing gain").into());
            }
            value(s).map_err(|e| format!("{name}: invalid gain: {e}").into())
        };
        let (control, gain, multiplier) = if matches!(kind, b'e' | b'g') {
            let (a, b, gain) = source_pair(name, tail, "control")?;
            let (gain, multiplier) = if kind == b'g' {
                let (gain, m) = source_option(name, kind, gain, "M")?;
                let multiplier = m.map(multiplier_value).transpose()?.unwrap_or(1.);
                (parse_gain(gain.trim())?, multiplier)
            } else {
                (parse_gain(gain)?, 1.)
            };
            (
                Control::Voltage {
                    p: node(a),
                    n: node(b),
                    td,
                },
                gain,
                multiplier,
            )
        } else {
            let (a, tail) = positional(tail);
            if a.is_empty() || a.contains('=') {
                return Err(format!("{name}: expected a controlling branch").into());
            }
            let gain = parse_gain(tail)?;
            (Control::Current(branch(a)), gain, m.unwrap_or(1.))
        };
        record_gain(gain, multiplier);
        let gain = scaled_gain(name, gain, gain * multiplier)?;
        Ok(Self::Linear {
            name: name.into(),
            p,
            n,
            voltage: matches!(kind, b'e' | b'h'),
            control,
            gain,
        })
    }
}

fn winding_inductance(
    deck: &SpiceDeck,
    name: &str,
    element: Option<&zams_solve::SpiceElement>,
    extra: &[LocatedExtra],
) -> Result<f64> {
    // Some named devices (e.g. controlled sources) are stamped outside SpiceDeck.
    let known_extra = || {
        extra.iter().any(|(device, _)| match device {
            Extra::Mutual(other, ..) | Extra::Mos1(_, _, other, _) => other == name,
            _ => device.branch_name().is_some_and(|other| other == name),
        })
    };
    let winding = match element {
        Some(e) if e.kind == 'l' => e,
        None if !known_extra() => {
            return Err(format!("unknown coupled inductor {}", crate::spice_spelling(name)).into())
        }
        _ => return Err(format!("{name} is not an inductor").into()),
    };
    let l = if let Some(card) = deck.parameterized_storage(winding)? {
        card.effective
    } else {
        let value = winding
            .args
            .first()
            .ok_or_else(|| format!("missing inductance for coupled inductor {name}"))?;
        scalar(value).map_err(|e| format!("invalid inductance for {name}: {e}"))?
    };
    if l <= 0. {
        return Err(format!("coupled inductor {name} must have positive inductance").into());
    }
    Ok(l)
}

/// Resolve K cards once per elaborated deck point, before any analysis builds a circuit.
pub fn coupled_windings(deck: &SpiceDeck, extra: &[LocatedExtra]) -> Result<BTreeMap<String, f64>> {
    // Index only referenced elements. Resolve in card order after expansion so
    // forward references work and a failure points to the K card that used it.
    let mut windings = BTreeMap::new();
    for (card, _) in extra {
        if let Extra::Mutual(_, a, b, _) = card {
            windings.insert(a.as_str(), None);
            windings.insert(b.as_str(), None);
        }
    }
    let mut inductances = BTreeMap::new();
    if windings.is_empty() {
        return Ok(inductances);
    }
    for element in deck.elements() {
        if let Some(slot) = windings.get_mut(element.name.as_str()) {
            *slot = Some(element);
        }
    }

    let mut pairs = BTreeMap::new();
    let mut neighbors = BTreeMap::<&str, Vec<(&str, f64)>>::new();
    for (card, location) in extra {
        let Extra::Mutual(name, a, b, k) = card else {
            continue;
        };
        let at = |message: String| {
            crate::front::located_at(location.as_ref(), format!("{name}: {message}"))
        };
        for winding in [a, b] {
            if let Some(element) = windings.remove(winding.as_str()) {
                let l = winding_inductance(deck, winding, element, extra)
                    .map_err(|e| at(e.to_string()))?;
                inductances.insert(winding.clone(), l);
            }
        }
        let pair = if a < b { (a, b) } else { (b, a) };
        if let Some((first, origin)) = pairs.insert(pair, (name, location.as_ref())) {
            let first = crate::front::located_at(origin, first);
            return Err(at(format!(
                "duplicate K pair {a}, {b} (first defined by {first})"
            ))
            .into());
        }
        // Check the product in the same order used by the mutual flux stamp.
        // A nonzero coefficient must not silently turn into an open coupling.
        let winding = |id: &str| {
            inductances
                .get(id)
                .ok_or_else(|| at(format!("unknown coupled inductor {id}")))
        };
        let mutual = k * winding(a)?.sqrt() * winding(b)?.sqrt();
        if !mutual.is_finite() || (*k != 0. && mutual == 0.) {
            return Err(at(format!("unrepresentable mutual inductance for {a}, {b}")).into());
        }
        neighbors.entry(a).or_default().push((b, *k));
        neighbors.entry(b).or_default().push((a, *k));
    }

    let mut visited = BTreeSet::new();
    for &start in neighbors.keys() {
        if !visited.insert(start) {
            continue;
        }
        let mut group = vec![start];
        let mut i = 0;
        while i < group.len() {
            let name = group[i];
            for &(next, _) in &neighbors[name] {
                if visited.insert(next) {
                    group.push(next);
                }
            }
            i += 1;
        }
        group.sort_unstable();
        let n = group.len();
        // L = diag(sqrt(Li)) K diag(sqrt(Li)). This congruence preserves
        // inertia and avoids a tolerance in henries that loses small windings.
        let mut couplings = Vec::new();
        for (i, name) in group.iter().enumerate() {
            for &(other, k) in &neighbors[name] {
                if *name < other {
                    let j = group.binary_search(&other).map_err(|_| {
                        format!("unknown coupled inductor {other} in group containing {name}")
                    })?;
                    couplings.push((i, j, k));
                }
            }
        }
        let rank = CircuitBuilder::winding_rank(n, couplings).ok_or_else(|| {
            let message = format!(
                "indefinite inductance matrix for K group [{}]",
                group.join(", ")
            );
            // Identify the group by its first card, even for forward references.
            extra
                .iter()
                .find_map(|(card, loc)| match card {
                    Extra::Mutual(name, a, ..) if group.binary_search(&a.as_str()).is_ok() => Some(
                        crate::front::located_at(loc.as_ref(), format!("{name}: {message}")),
                    ),
                    _ => None,
                })
                .unwrap_or(message)
        })?;
        if rank < n {
            let _ = writeln!(
                std::io::stderr(),
                "K group [{}]: positive semidefinite inductance matrix (rank {rank}/{n})",
                group.join(", ")
            );
        }
    }
    Ok(inductances)
}

// At a print time inside a step, a grounded ideal source fixes its node
// exactly. Sample the bound controls, not a polynomial fit to the output.
pub struct VoltageDrive {
    expr: Expr,
    nodes: Vec<Node>,
    sign: f64,
    delay: f64,
}

pub(crate) struct VoltageDrives {
    ordered: Vec<(Node, VoltageDrive)>,
    inputs: Vec<f64>,
    values: BTreeMap<Node, f64>,
}

impl VoltageDrives {
    pub(crate) fn is_empty(&self) -> bool {
        self.ordered.is_empty()
    }

    pub(crate) fn sample(&mut self, step: &zams_solve::DenseStep, u: f64, time: f64) {
        for (output, drive) in &self.ordered {
            // A retained control always precedes its consumer. Delay taps are
            // private history nodes and therefore use the dense solution.
            self.inputs.clear();
            self.inputs.extend(drive.nodes.iter().map(|n| {
                self.values
                    .get(n)
                    .copied()
                    .unwrap_or_else(|| step.node_at(*n, u))
            }));
            let value = drive.sign * drive.expr.value(&self.inputs, (time - drive.delay).max(0.));
            self.values.insert(*output, value);
        }
    }

    pub(crate) fn get(&self, n: Node) -> Option<f64> {
        self.values.get(&n).copied()
    }
}

// Check the fully stamped circuit, including parasitics and other controlled
// sources. The first two slots are ground and the KVL branch. Only resample
// instantaneous laws whose controls are solved strictly before the output.
pub(crate) fn retain_explicit_drives(
    mut drives: BTreeMap<Node, VoltageDrive>,
    circuit: &zams_solve::Circuit,
    probes: impl Iterator<Item = Node>,
) -> VoltageDrives {
    let mut blocks = None;
    let mut ordered = Vec::new();
    if !drives.is_empty() {
        let mut pending: Vec<_> = probes.collect();
        while let Some(output) = pending.pop() {
            let Some(drive) = drives.remove(&output) else {
                continue;
            };
            let controls = &drive.nodes[2..];
            if drive.delay == 0. && !controls.is_empty() {
                let Some(order) =
                    blocks.get_or_insert_with(|| circuit.transient_dependency_blocks().ok())
                else {
                    continue;
                };
                if controls
                    .iter()
                    .any(|input| order[input.0] >= order[output.0])
                {
                    continue;
                }
                pending.extend_from_slice(controls);
            }
            ordered.push((output, drive));
        }
    }
    if let Some(Some(order)) = blocks {
        ordered.sort_by_key(|(node, _)| order[node.0]);
    }
    VoltageDrives {
        ordered,
        inputs: Vec::new(),
        values: BTreeMap::new(),
    }
}

// Retain the last evaluation of each behavioral law only for live
// diagnostics. The solver may consume the circuit or clone it for a sweep.
pub(crate) type BehaviorChecks = Vec<(usize, Arc<AtomicBool>)>;

// A constant mixed-language R= card and a live resistance law are
// assembled in separate index spaces, even when they share the same pins.
#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) enum NoiseStamp {
    Resistor(usize),
    Port(usize),
    Device(usize),
}

impl NoiseStamp {
    pub(crate) fn parse(id: &str) -> Option<Self> {
        if let Some(i) = id.strip_prefix("resistor[") {
            Some(Self::Resistor(i.strip_suffix(']')?.parse().ok()?))
        } else if let Some(i) = id.strip_prefix("port[") {
            Some(Self::Port(i.strip_suffix(']')?.parse().ok()?))
        } else {
            let (i, _) = id.strip_prefix("device[")?.split_once("].")?;
            Some(Self::Device(i.parse().ok()?))
        }
    }
}

pub(crate) enum Observer<'a> {
    Drives(&'a mut BTreeMap<Node, VoltageDrive>),
    Nonfinite(&'a mut BehaviorChecks),
    Assertions,
    SampledClock,
    Sensitivity,
    ResistorNoise(&'a mut BTreeMap<NoiseStamp, String>),
}

pub fn stamp(
    inductances: &BTreeMap<String, f64>,
    (extra, resistor_kelvin): (&[LocatedExtra], &BTreeMap<String, f64>),
    branch_switch: bool,
    periodic_mutual: bool,
    default_roff: f64,
    b: &mut CircuitBuilder,
    (transient, mut observer): (bool, Option<Observer<'_>>),
) -> Result<()> {
    let mut contact_nodes = BTreeMap::new();
    for (e, location) in extra {
        if let Extra::CurrentSwitch { name, pins, .. } = e {
            if branch_switch {
                // The switch allocates a private current row. Register its
                // series sense branch before binding any current controls.
                let p = b.node_at(&pins[0], location.as_ref());
                let contact = b.aux_unknown();
                let row = b.dependent_voltage(name, p, contact)?;
                if let Some(loc) = location {
                    b.record_source_line(row, loc.clone());
                }
                contact_nodes.insert(name, contact);
            }
        }
        if let Extra::FileSource {
            name,
            voltage,
            pins,
            points,
            repeat,
            delay,
            ac,
            polar,
            dc,
            keep_waveform,
            ..
        } = e
        {
            let [p, n] = pins.each_ref().map(|s| b.node_at(s, location.as_ref()));
            let wave = Source::timed_pwl(points.to_vec(), *repeat, *delay)
                .map_err(|e| format!("{name}: {e}"))?;
            // File sources bypass the native reader. Use its separate bias
            // slot when both clauses are needed on the same circuit.
            let wave = match (dc, &observer) {
                (_, Some(Observer::Assertions)) | (None, _) => wave,
                (Some(bias), _) if *keep_waveform => {
                    b.set_next_source_bias(*bias)?;
                    wave
                }
                (Some(bias), _) => Source::Dc(*bias),
            };
            if *voltage {
                let id = b.named_voltage(name, p, n, wave, *ac)?;
                if let Some(loc) = location {
                    b.record_source_line(id, loc.clone())
                }
            } else {
                b.named_current(name, p, n, wave, *ac)?;
            }
            b.record_sens_file_source(name, *polar)?;
        }
        if let Extra::Linear {
            name,
            p,
            n,
            voltage: true,
            ..
        }
        | Extra::Laplace {
            name,
            p,
            n,
            voltage: true,
            ..
        }
        | Extra::Behavior {
            name,
            p,
            n,
            kind:
                BehaviorKind::Voltage
                | BehaviorKind::Poly { voltage: true, .. }
                | BehaviorKind::Inductance
                | BehaviorKind::Flux
                | BehaviorKind::Measurement,
            ..
        } = e
        {
            let (p, n) = (
                b.node_at(p, location.as_ref()),
                b.node_at(n, location.as_ref()),
            );
            // AC PAR outputs only observe the circuit. Even in a mixed
            // analysis deck they must not acquire shunt charge or current.
            if matches!(
                e,
                Extra::Behavior {
                    kind: BehaviorKind::Measurement,
                    ..
                }
            ) {
                b.exclude_from_shunts(p);
            }
            // Preserve a constant law and its origin in the constraint
            // graph. A separate behavioral stamp would hide the KVL row.
            let id = if let Some(l) = e.linear_inductance() {
                b.named_inductor(name, p, n, l)?
            } else {
                b.dependent_voltage_with_offset(name, p, n, e.constant_voltage().unwrap_or(0.))?
            };
            if let Some(loc) = location {
                b.record_source_line(id, loc.clone());
            }
        }
    }
    for (index, (e, location)) in extra.iter().enumerate() {
        let loc = location.as_ref();
        // Primitive terminals are already bound. A voltage control can
        // spell the local component of a qualified probe with literal dots.
        let control_node = |b: &mut CircuitBuilder, name: &str| {
            if name.contains('.') {
                if let Some(node) = b.probe_node(name) {
                    return node;
                }
            }
            b.node_at(name, loc)
        };
        let control_branch = |b: &CircuitBuilder, name: &str, control: &str| {
            b.lookup_branch(control)
                .map_err(|err| crate::front::located_at(loc, format!("{name}: {err}")))
        };
        match e {
            Extra::FileSource { .. } => (),
            Extra::Resistor(name, pins, resistance) => {
                let [p, n] = pins.each_ref().map(|pin| b.node_at(pin, loc));
                if let Some(Observer::ResistorNoise(owners)) = &mut observer {
                    owners.insert(NoiseStamp::Resistor(b.resistor_count()), name.clone());
                }
                match (*resistance, resistor_kelvin.get(name).copied()) {
                    (Resistance::Card(r), kelvin) => {
                        b.named_spice_resistor(name, p, n, r, kelvin)?
                    }
                    // A folded law has a noise temperature but no scalar .sens parameter.
                    (Resistance::Folded(r), Some(kelvin)) => {
                        b.spice_resistor_at(p, n, r, kelvin)?
                    }
                    (Resistance::Folded(r), None) => b.spice_resistor(p, n, r),
                }
            }
            Extra::Mos1(pins, instance, name, _) => {
                let terminals = pins.each_ref().map(|n| b.node_at(n, loc));
                let mut model = instance.model.clone();
                model.terminals = terminals;
                b.named_mos1_with_junctions(name, model, instance.junctions)?;
            }
            Extra::Nodeset(..) => (),
            Extra::CurrentSwitch {
                name,
                pins,
                control,
                multiplier,
                ron,
                roff,
                threshold,
                hysteresis,
                on,
            } => {
                let [p, n] = pins.each_ref().map(|n| b.node_at(n, loc));
                let branch = control_branch(b, name, control)?;
                let mut s = zams_solve::Switch {
                    p,
                    n,
                    control: Some((branch, GROUND)),
                    // Contacts are in parallel and the local control branch
                    // carries the sum of the individual sensing currents.
                    ron: ron / multiplier,
                    roff: roff.unwrap_or(default_roff) / multiplier,
                    threshold: threshold * multiplier,
                    hysteresis: hysteresis * multiplier,
                    on: *on,
                };
                // Only an explicit ideal contact in branch mode can have
                // zero RON. Signed thresholds and hysteresis are legal.
                if !s.ron.is_finite()
                    || s.ron < 0.
                    || (s.ron == 0. && (!branch_switch || *ron != 0.))
                    || !s.roff.is_finite()
                    || s.roff <= 0.
                    || !s.threshold.is_finite()
                    || !s.hysteresis.is_finite()
                    || (s.threshold == 0. && *threshold != 0.)
                    || (s.hysteresis == 0. && *hysteresis != 0.)
                {
                    return Err(crate::front::located_at(
                        loc,
                        format!("{name}: invalid CSW model after multiplier scaling (RON={}, ROFF={}, IT={}, IH={})",
                            s.ron, s.roff, s.threshold, s.hysteresis),
                    ).into());
                }
                // Shooting cannot carry discrete switch state. A finite,
                // zero-hysteresis contact has a conductance determined by
                // the sense current at each shooting stage.
                if periodic_mutual
                    && s.hysteresis == 0.
                    && s.ron > 0.
                    && s.roff.is_finite()
                    && s.roff >= s.ron
                {
                    let p = contact_nodes.get(name).copied().unwrap_or(p);
                    b.device(Box::new(PeriodicContact {
                        nodes: [p, n, branch],
                        switch: s,
                    }));
                    continue;
                }
                let index = if let Some(&contact) = contact_nodes.get(name) {
                    s.p = contact;
                    b.branch_switch(s).0
                } else {
                    b.switch(s)
                };
                b.record_sens_switch(name, index)?;
            }
            Extra::Laplace {
                name,
                p,
                n,
                voltage,
                input,
                transfer,
            } => {
                // A voltage law contributes -H*u to its KVL branch.
                let output = if *voltage {
                    [GROUND, b.lookup_branch(name)?]
                } else {
                    [b.node_at(p, loc), b.node_at(n, loc)]
                };
                let input = input.each_ref().map(|s| control_node(b, s));
                transfer.stamp(b, output, input);
            }
            Extra::Linear {
                name,
                p,
                n,
                voltage,
                control,
                gain,
            } => {
                let (out, ret) = if *voltage {
                    (b.lookup_branch(name)?, GROUND)
                } else {
                    (b.node_at(p, loc), b.node_at(n, loc))
                };
                let (cp, cn) = match control {
                    Control::Voltage { p, n, td } => {
                        let (cp, cn) = (control_node(b, p), control_node(b, n));
                        if let Some(td) = td.filter(|td| *td > 0.) {
                            let tap = b.delay_tap(td)?;
                            b.vccs(tap.a, GROUND, cp, cn, -1.);
                            (tap.y, GROUND)
                        } else {
                            (cp, cn)
                        }
                    }
                    Control::Current(n) => (control_branch(b, name, n)?, GROUND),
                };
                b.record_sens_gain(name, (out, ret), (cp, cn), *gain, *voltage)?;
                if *voltage {
                    b.add_voltage_control(out, cp, cn, *gain)?;
                } else {
                    b.vccs(out, ret, cp, cn, *gain);
                }
            }
            Extra::Mutual(name, a, c, k) => {
                let winding = |id: &str| {
                    inductances.get(id).copied().ok_or_else(|| {
                        crate::front::located_at(
                            loc,
                            format!("{name}: unknown coupled inductor {id}"),
                        )
                    })
                };
                let (la, lb) = (winding(a)?, winding(c)?);
                let (a, b2) = (control_branch(b, name, a)?, control_branch(b, name, c)?);
                b.mutual_inductance(name, (a, b2), (la, lb), *k);
            }
            Extra::Behavior {
                name,
                p,
                n,
                kind,
                expr,
                td,
            } => {
                let mut parameters = match kind {
                    BehaviorKind::Poly { polynomial, .. }
                        if matches!(observer, Some(Observer::Sensitivity)) =>
                    {
                        polynomial.parameters(name)
                    }
                    _ => Vec::new(),
                };
                let folded = e.constant_voltage().is_some();
                if (folded && parameters.is_empty()) || e.linear_inductance().is_some() {
                    continue;
                }
                let voltage_law = matches!(
                    kind,
                    BehaviorKind::Voltage | BehaviorKind::Poly { voltage: true, .. }
                );
                let current_law = matches!(
                    kind,
                    BehaviorKind::Current | BehaviorKind::Poly { voltage: false, .. }
                );
                let voltage = voltage_law
                    || matches!(
                        kind,
                        BehaviorKind::Inductance | BehaviorKind::Flux | BehaviorKind::Measurement
                    );
                let mut dynamic = matches!(kind, BehaviorKind::Charge | BehaviorKind::Flux);
                let mut nodes = if voltage {
                    vec![GROUND, b.lookup_branch(name)?]
                } else {
                    vec![b.node_at(p, loc), b.node_at(n, loc)]
                };
                let delay = td.filter(|td| *td > 0.);
                if transient && delay.is_none() && current_law && expr.uses_time() {
                    if let Some(points) = crate::expr::knots::stepped_current(expr) {
                        b.current(nodes[0], nodes[1], Source::Pwl(points));
                        continue;
                    }
                }
                // A law without electrical inputs still needs its own history.
                if let Some(td) = delay.filter(|_| expr.independent(true)) {
                    let tap = b.delay_tap(td)?;
                    if voltage {
                        b.add_voltage_control(nodes[1], tap.y, GROUND, 1.)?;
                    } else {
                        b.vccs(nodes[0], nodes[1], tap.y, GROUND, 1.);
                    }
                    nodes = vec![GROUND, tap.a];
                }
                let mut expr = match kind {
                    BehaviorKind::Relay(relay)
                        if matches!(observer, Some(Observer::Sensitivity)) =>
                    {
                        relay.sensitivity(name, &mut nodes, b)?
                    }
                    // A folded constant is already on the voltage branch,
                    // but its zero gain can still have a nonzero derivative.
                    _ if folded => Expr::Number(0.),
                    _ => expr.clone(),
                };
                let mut delayed = BTreeMap::new();
                let mut uses_current = false;
                let mut bind = |e: &Expr| -> Result<Expr> {
                    let mut input = |id| {
                        let i = nodes.iter().position(|&n| n == id).unwrap_or_else(|| {
                            nodes.push(id);
                            nodes.len() - 1
                        });
                        Expr::Input(i)
                    };
                    let (p, n) = match e {
                        Expr::Voltage(p, n) => (control_node(b, p), control_node(b, n)),
                        Expr::Current(n) => {
                            uses_current = true;
                            (control_branch(b, name, n)?, GROUND)
                        }
                        _ => return Err("unresolved source expression".into()),
                    };
                    if let Some(td) = delay {
                        // Interpolate the controls at t-TD, then evaluate the
                        // law. Interpolating f(u) instead loses curvature even
                        // when the original waveform u is exactly linear.
                        let y = match delayed.entry((p, n)) {
                            std::collections::btree_map::Entry::Occupied(e) => *e.get(),
                            std::collections::btree_map::Entry::Vacant(e) => {
                                let tap = b.delay_tap(td)?;
                                b.vccs(tap.a, GROUND, p, n, -1.);
                                *e.insert(tap.y)
                            }
                        };
                        Ok(input(y))
                    } else if matches!(e, Expr::Current(_)) {
                        Ok(input(p))
                    } else {
                        Ok(Expr::Op("-".into(), Box::new(input(p)), Box::new(input(n))))
                    }
                };
                expr.bind(&mut bind)?;
                for (_, _, partial) in &mut parameters {
                    partial.bind(&mut bind)?;
                }
                let mut fingerprint =
                    zams_solve::fnv1a(zams_solve::FNV_OFFSET, format!("B:{expr:?}").as_bytes());
                expr.compile_pwl();
                let winding_drive =
                    transient && current_law && delay.is_none() && b.has_inductors();
                if winding_drive && parameters.is_empty() {
                    if let Some(points) = pwl_current(&expr, &nodes, b) {
                        // Sense the total current from p to n on a zero-volt
                        // branch so i(B1) sees the same scaled PWL as the coil.
                        let tap = b.aux_unknown();
                        let branch = b.dependent_voltage(name, nodes[0], tap)?;
                        if let Some(loc) = loc {
                            b.record_source_line(branch, loc.clone());
                        }
                        b.current(tap, nodes[1], Source::Pwl(points));
                        continue;
                    }
                }
                let resistor = if let BehaviorKind::Resistance { kelvin, noise } = kind {
                    fingerprint = zams_solve::fnv1a(fingerprint, b"resistor");
                    fingerprint = zams_solve::fnv1a(fingerprint, &kelvin.to_le_bytes());
                    // The solver's device noise callback receives only the local
                    // bias. Expose an explicitly time-dependent R as an algebraic
                    // unknown so that bias includes R at its own sample time.
                    let resistance_row = expr.uses_time().then(|| {
                        nodes.push(b.aux_unknown());
                        nodes.len() - 1
                    });
                    if let Some(m) = noise {
                        fingerprint = zams_solve::fnv1a(fingerprint, format!("{m:?}").as_bytes());
                    }
                    Some(PhysicalResistor {
                        noise: *noise,
                        resistance_row,
                        kelvin: *kelvin,
                    })
                } else {
                    None
                };
                let mut tones = Vec::new();
                let periodic = expr.forcing_tones(&mut tones);
                if dynamic {
                    fingerprint =
                        zams_solve::fnv1a(fingerprint, if voltage { b"flux" } else { b"charge" });
                }
                // Both I() and V() bind to Input. Classify the original law
                // before a derivative can also be lowered to a plain input.
                let mut ax_static_qr =
                    matches!(kind, BehaviorKind::Charge | BehaviorKind::Resistance { .. })
                        && delay.is_none()
                        && delayed.is_empty()
                        && !uses_current
                        && !expr.uses_time()
                        && resistor.as_ref().is_none_or(|r| r.resistance_row.is_none())
                        && expr.is_ax_static_qr_allowed();
                // For a prescribed voltage, differentiate Q analytically just
                // like ddt(Q). Keep the charge stamp for unknown plate voltages.
                if transient && matches!(kind, BehaviorKind::Charge) {
                    if let Some(rate) = prescribed_derivative(&expr, b, &mut nodes) {
                        expr = rate;
                        dynamic = false;
                        ax_static_qr = false;
                    }
                }
                let mut derivatives = Vec::new();
                let ports = nodes.len();
                let has_ddt = bind_derivatives(
                    &mut expr,
                    b,
                    &mut nodes,
                    &mut derivatives,
                    transient && delay.is_none(),
                    voltage,
                    1.,
                );
                let timed = (voltage_law || current_law || resistor.is_some()) && expr.uses_time();
                // A solved control can switch a current just as abruptly as
                // a time predicate. Compare both limits of the complete
                // law so continuous knees do not trigger impulse handling.
                let switched_load = (current_law || resistor.is_some())
                    && !matches!(observer, Some(Observer::SampledClock))
                    && !expr.independent(true)
                    && !expr.is_continuous_expr();
                if transient
                    && delay.is_none()
                    && (timed || switched_load || !derivatives.is_empty())
                {
                    let law = if resistor.is_some() {
                        DerivativeLaw::Resistance
                    } else if voltage {
                        DerivativeLaw::Voltage
                    } else {
                        DerivativeLaw::Current
                    };
                    discrete_guards(
                        &expr,
                        &nodes,
                        b,
                        law,
                        derivatives.is_empty() && !switched_load,
                    );
                }
                // A prescribed current corner can jump a winding voltage just
                // as a prescribed voltage corner can jump a capacitor current.
                let continuous_voltage =
                    transient && voltage_law && delay.is_none() && expr.is_continuous_expr();
                if continuous_voltage || (winding_drive && expr.is_continuous_expr()) {
                    let mut guards = crate::expr::knots::SlopeGuards::new(&expr);
                    let mut ports = Vec::new();
                    let bound = guards
                        .inputs()
                        .all(|guard| collect_voltage_ports(guard, &nodes, &mut ports).is_some());
                    if bound {
                        b.prescribed_slope_guards(&ports, guards.predicates());
                    }
                }
                if transient && voltage_law && delay.is_none() {
                    if crate::expr::knots::discrete_levels(&expr) {
                        b.stepped_voltage(nodes[1])?;
                    } else if !continuous_voltage && derivatives.is_empty() {
                        // A selected rail may move smoothly between edges.
                        // Test the law on both sides of each predicate, so
                        // only the discontinuity transfers impulse charge.
                        discrete_guards(
                            &expr,
                            &nodes,
                            b,
                            DerivativeLaw::SwitchedVoltage(nodes[1]),
                            false,
                        );
                    }
                }
                // A history polynomial through a steep voltage law can overshoot
                // either rail. Evaluate the law on the dense control voltages,
                // as for delayed drives. Leave implicit outputs to the solver.
                if derivatives.is_empty()
                    && voltage
                    && !dynamic
                    && (!delayed.is_empty()
                        || (delay.is_none() && expr.uses_time() && expr.independent(true))
                        || (continuous_voltage && !uses_current && !has_ddt))
                {
                    if let Some(Observer::Drives(drives)) = &mut observer {
                        let (a, z) = (b.node(p), b.node(n));
                        let output = if a == GROUND { z } else { a };
                        if (a == GROUND || z == GROUND)
                            && (!delayed.is_empty() || !nodes.contains(&output))
                        {
                            drives.insert(
                                output,
                                VoltageDrive {
                                    expr: expr.clone(),
                                    nodes: nodes.clone(),
                                    sign: if a == GROUND { -1. } else { 1. },
                                    delay: delay.unwrap_or(0.),
                                },
                            );
                        }
                    }
                }
                let nonfinite = match &mut observer {
                    Some(Observer::Nonfinite(checks)) if resistor.is_none() => {
                        let bad = Arc::new(AtomicBool::new(false));
                        checks.push((index, bad.clone()));
                        Some(bad)
                    }
                    _ => None,
                };
                let storage = matches!(kind, BehaviorKind::Charge) || (current_law && has_ddt);
                let device = b.device(Box::new(Behavior {
                    ax_static_qr: ax_static_qr
                        && derivatives.is_empty()
                        && (dynamic || resistor.is_some()),
                    dynamic,
                    parameters,
                    nonfinite,
                    derivatives,
                    label: match (resistor.is_none(), loc) {
                        (true, Some(loc)) => format!("{loc}: {name}"),
                        _ => name.clone(),
                    },
                    resistor,
                    time_delay: delay.filter(|_| !delayed.is_empty() && expr.uses_time()),
                    periodic,
                    tones,
                    nodes,
                    expr,
                    fingerprint,
                }));
                if let (Some(Observer::ResistorNoise(owners)), BehaviorKind::Resistance { .. }) =
                    (&mut observer, kind)
                {
                    owners.insert(NoiseStamp::Device(device), name.clone());
                }
                if storage {
                    b.record_charge_device(name, device, ports);
                }
            }
        }
    }
    Ok(())
}

pub(super) fn apply_nodesets(extra: &[LocatedExtra], b: &mut CircuitBuilder) -> Result<()> {
    for (extra, origin) in extra {
        if let Extra::Nodeset(name, value) = extra {
            let id = b.probe_node(name).ok_or_else(|| {
                crate::front::located_at(origin.as_ref(), format!("unknown .nodeset node {name}"))
            })?;
            if id == GROUND {
                return Err(crate::front::located_at(origin.as_ref(), "cannot seed ground").into());
            }
            // Preserve the startup seed and identify it as a cold DC hint.
            b.ic(id, *value);
            b.nodeset(name, *value);
        }
    }
    Ok(())
}

struct PeriodicContact {
    nodes: [Node; 3],
    switch: zams_solve::Switch,
}

impl DeviceEval for PeriodicContact {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
        let s = &self.switch;
        let on = p.x[2] > s.threshold || (p.x[2] == s.threshold && s.on);
        let g = if on { s.ron } else { s.roff }.recip();
        let i = (p.x[0] - p.x[1]) * g;
        stamp.f[..2].copy_from_slice(&[i, -i]);
        stamp.jf[..6].copy_from_slice(&[g, -g, 0., -g, g, 0.]);
        EvalFlags::default()
    }
}

struct PhysicalResistor {
    noise: Option<zams_solve::ResistorNoise>,
    resistance_row: Option<usize>,
    kelvin: f64,
}

fn difference_inputs(expr: &Expr, nodes: &[Node]) -> Option<(Node, Node)> {
    let Expr::Op(op, a, b) = expr else {
        return None;
    };
    match (op.as_str(), &**a, &**b) {
        ("-", Expr::Input(p), Expr::Input(n)) => Some((nodes[*p], nodes[*n])),
        _ => None,
    }
}

// An exactly piecewise-linear current can use the independent source's
// one-sided slopes for flux projection and its known breakpoints for SOA.
// Never infer linearity by sampling a general behavioral expression.
fn pwl_current(expr: &Expr, nodes: &[Node], b: &CircuitBuilder) -> Option<Vec<(f64, f64)>> {
    if let Some((p, n)) = difference_inputs(expr, nodes) {
        return b.prescribed_pwl_voltage(p, n);
    }
    if let Expr::Pwl(points, input) = expr {
        // Expression PWL extrapolates, whereas a source holds its ends.
        if points.len() < 2 {
            return None;
        }
        let last = points.len() - 1;
        return (matches!(**input, Expr::Time)
            && points[0].0 == 0.
            && points[last].1 == points[last - 1].1)
            .then(|| points.to_vec());
    }
    let (op, x, y) = match expr {
        Expr::Op(op, x, y) if op == "*" => (op.as_str(), &**x, &**y),
        Expr::Call(op, args) if matches!(op.as_str(), "min" | "max") => {
            let [x, y] = args.as_slice() else { return None };
            (op.as_str(), x, y)
        }
        _ => return None,
    };
    let (k, inner) = match (x, y) {
        (Expr::Number(k), e) | (e, Expr::Number(k)) => (*k, e),
        _ => return None,
    };
    let points = pwl_current(inner, nodes, b)?;
    let mut out = Vec::with_capacity(points.len());
    for (i, &(t, v)) in points.iter().enumerate() {
        if i > 0 && op != "*" {
            let (start, a) = points[i - 1];
            if a.min(v) < k && k < a.max(v) {
                let crossing = start + (t - start) * ((k - a) / (v - a));
                if !(start < crossing && crossing < t) {
                    return None;
                }
                out.push((crossing, k));
            }
        }
        out.push((
            t,
            match op {
                "min" => v.min(k),
                "max" => v.max(k),
                _ => v * k,
            },
        ));
    }
    Some(out)
}

// Voltage references are bound as pairs of local inputs. Keep each
// pair together so a floating voltage can have a prescribed derivative
// even if neither terminal has a known voltage relative to ground.
fn collect_voltage_ports(
    expr: &mut Expr,
    nodes: &[Node],
    ports: &mut Vec<(Node, Node)>,
) -> Option<()> {
    if let Some(pair) = difference_inputs(expr, nodes) {
        ports.push(pair);
        *expr = Expr::Input(ports.len() - 1);
        return Some(());
    }
    match expr {
        Expr::Op(_, a, b) => {
            collect_voltage_ports(a, nodes, ports)?;
            collect_voltage_ports(b, nodes, ports)?;
        }
        Expr::Neg(arg) | Expr::Table(_, arg) | Expr::Pwl(_, arg) | Expr::Integral(_, arg) => {
            collect_voltage_ports(arg, nodes, ports)?
        }
        Expr::Call(name, args) if name != "ddt" => {
            for arg in args {
                collect_voltage_ports(arg, nodes, ports)?;
            }
        }
        Expr::Time | Expr::Number(_) => (),
        _ => return None,
    }
    Some(())
}

// Temperature, element and subcircuit multipliers may wrap the primitive.
// Keep the endpoint derivative independent of the quadrature work.
fn storage_integral(expr: &Expr) -> Option<(&crate::expr::Integral, &Expr, f64)> {
    match expr {
        Expr::Integral(law, input) => Some((law, input, 1.)),
        Expr::Op(op, a, b) if op == "*" => {
            let (m, inner) = match (&**a, &**b) {
                (Expr::Number(m), e) | (e, Expr::Number(m)) => (m, e),
                _ => return None,
            };
            let (law, input, scale) = storage_integral(inner)?;
            Some((law, input, scale * m))
        }
        _ => None,
    }
}

// A prescribed voltage is an algebraic constraint. Its exact derivative
// is another drive, not a charge history to difference (or difference
// twice). Retain the DAE stamp for live circuit states and for AC.
fn prescribed_derivative(
    mut arg: &Expr,
    b: &mut CircuitBuilder,
    nodes: &mut Vec<Node>,
) -> Option<Expr> {
    let mut order = 1;
    while let Expr::Call(name, args) = arg {
        if name != "ddt" {
            break;
        }
        order += 1;
        arg = &args[0];
    }
    let mut law = arg.clone();
    let mut ports = Vec::new();
    collect_voltage_ports(&mut law, nodes, &mut ports)?;
    let y = if let Expr::Input(i) = law {
        let (p, n) = ports[i];
        b.prescribed_voltage_derivative(p, n, order)?
    } else if order == 1 {
        // The sole voltage port of an integral is now Input(0), exactly
        // the coordinate used by its coefficient and the slope guards.
        let guards = crate::expr::knots::SlopeGuards::new(
            storage_integral(&law).map_or(&law, |(f, _, _)| &f.coefficient),
        );
        b.prescribed_expression_derivative(
            &ports,
            move |t, values, rates| match storage_integral(&law) {
                Some((f, _, scale)) => scale * f.at(values[0]) * rates[0],
                None => law.time_path(values, t, rates).1,
            },
            guards.predicates(),
        )?
    } else {
        return None;
    };
    if y == GROUND {
        return Some(Expr::Number(0.));
    }
    let row = nodes.len();
    nodes.push(y);
    Some(Expr::Input(row))
}

// Keep the live factor in the source law: C(v) * ddt(v) must never
// differentiate C. For a choice of scales budget for the largest gain,
// which uses the smallest nonzero magnitude in a denominator.
fn arm_scale(values: impl Iterator<Item = f64>, divisor: bool) -> f64 {
    values
        .map(f64::abs)
        .filter(|&v| v != 0.)
        .reduce(if divisor { f64::min } else { f64::max })
        .unwrap_or(0.)
}

fn constant_scale(expr: &Expr, divisor: bool) -> f64 {
    if let Ok(value) = expr.constant_value() {
        return value.abs();
    }
    let scale = |x: &Expr| constant_scale(x, divisor);
    match expr {
        Expr::Neg(arg) => scale(arg),
        Expr::Op(op, x, y) if op == "*" => scale(x) * scale(y),
        Expr::Op(op, x, y) if op == "/" => scale(x) / constant_scale(y, !divisor),
        // A positive offset is the floor of eps + abs(x), even
        // when the live term has a much larger nominal scale.
        Expr::Op(op, x, y) if divisor && op == "+" => [(x, y), (y, x)]
            .into_iter()
            .find_map(|(offset, term)| match &**term {
                Expr::Call(name, _) if name == "abs" => {
                    offset.constant_value().ok().filter(|&v| v > 0.)
                }
                _ => None,
            })
            .unwrap_or_else(|| scale(x).max(scale(y))),
        Expr::Op(op, x, y) if matches!(op.as_str(), "+" | "-") => scale(x).max(scale(y)),
        Expr::Call(name, args) if name == "abs" => scale(&args[0]),
        Expr::Call(name, args) if name == "if" => arm_scale(args[1..].iter().map(scale), divisor),
        Expr::Call(name, args) if name == "pwl" => {
            arm_scale(args[2..].iter().step_by(2).map(scale), divisor)
        }
        Expr::Pwl(points, _) => arm_scale(points.iter().map(|p| p.1), divisor),
        Expr::Table(table, _) => arm_scale(table.ordinates(), divisor),
        Expr::Call(name, args) if matches!(name.as_str(), "min" | "max") => {
            // max(v, eps) bounds the denominator from below even when
            // there is no constant scale on the live operand.
            if divisor && name == "max" {
                if let Some(floor) = args
                    .iter()
                    .filter_map(|x| x.constant_value().ok())
                    .filter(|&v| v > 0.)
                    .reduce(f64::max)
                {
                    return floor;
                }
            }
            arm_scale(args.iter().map(scale), divisor)
        }
        _ => 1.,
    }
}

fn discrete_guards(
    law: &Expr,
    nodes: &[Node],
    b: &mut CircuitBuilder,
    quantity: DerivativeLaw,
    time_only: bool,
) {
    fn collect(expr: &Expr, levels: &mut Vec<Expr>) {
        match expr {
            Expr::Neg(x) | Expr::Table(_, x) | Expr::Pwl(_, x) => collect(x, levels),
            Expr::Op(op, x, y) => {
                if crate::expr::is_comparison(op) || matches!(op.as_str(), "&&" | "||") {
                    levels.push(expr.clone());
                }
                collect(x, levels);
                collect(y, levels);
            }
            Expr::Call(name, args) => {
                if zams_solve::expr::is_rounding(name)
                    || matches!(name.as_str(), "u" | "sign" | "sgn" | "not" | "!")
                {
                    levels.push(expr.clone());
                }
                for x in args {
                    collect(x, levels);
                }
            }
            _ => (),
        }
    }
    let mut levels = Vec::new();
    collect(law, &mut levels);
    // An entire window can lie between two samples with identical values.
    // Schedule its bounds separately, then bracket the actual law change
    // with the same short Euler step used for a switched derivative.
    let mut times = Vec::new();
    levels.retain(|level| {
        if let Some(t) = crate::expr::knots::time_step(level) {
            times.push(t);
            true
        } else {
            !time_only
        }
    });
    if !times.is_empty() {
        crate::expr::knots::sort_unique(&mut times);
        b.prescribed_slope_guards(
            &[],
            times
                .into_iter()
                .map(|edge| move |t: f64, _: &[f64], _: &[f64]| t >= edge),
        );
    }
    if !levels.is_empty() {
        let law = law.clone();
        b.derivative_guards(
            nodes,
            quantity,
            levels
                .into_iter()
                .map(|level| move |t, x: &[f64]| level.value(x, t)),
            move |t, x| law.value(x, t),
        );
    }
}

fn voltage_product_rate(arg: &Expr, nodes: &[Node]) -> Option<Expr> {
    let Expr::Op(op, a, b) = arg else {
        return None;
    };
    difference_inputs(a, nodes)?;
    let rate = |x: &Expr| Expr::Call("ddt".into(), vec![x.clone()]);
    let mul = |x, y| Expr::Op("*".into(), Box::new(x), Box::new(y));
    if (op == "*" && a == b) || (op == "^" && **b == Expr::Number(2.)) {
        return Some(mul(mul(Expr::Number(2.), *a.clone()), rate(a)));
    }
    if op != "*" {
        return None;
    }
    difference_inputs(b, nodes)?;
    Some(Expr::Op(
        "+".into(),
        Box::new(mul(*a.clone(), rate(b))),
        Box::new(mul(*b.clone(), rate(a))),
    ))
}

// Give each ddt its own pair of equations, z = arg and y - dz/dt = 0.
// The explicit z keeps the charge Jacobian constant even for time-only
// arguments. The ordinary DAE machinery handles DC, AC and time history.
// Report ddt even if a prescribed drive replaces its equations, so
// captab can identify a missing charge stamp.
fn bind_derivatives(
    expr: &mut Expr,
    b: &mut CircuitBuilder,
    nodes: &mut Vec<Node>,
    derivatives: &mut Vec<(usize, Expr)>,
    transient: bool,
    voltage: bool,
    gain: f64,
) -> bool {
    // Unsupported transformations have unknown scale, but cannot undo
    // an enclosing zero multiplier.
    let fallback = if gain == 0. { 0. } else { 1. };
    match expr {
        Expr::Neg(arg) => bind_derivatives(arg, b, nodes, derivatives, transient, voltage, gain),
        Expr::Table(_, arg) | Expr::Pwl(_, arg) => {
            bind_derivatives(arg, b, nodes, derivatives, transient, voltage, fallback)
        }
        Expr::Op(op, x, y) => {
            let (gx, gy) = match op.as_str() {
                "+" | "-" => (gain, gain),
                _ if gain == 0. => (0., 0.),
                "*" => (
                    gain * constant_scale(y, false),
                    gain * constant_scale(x, false),
                ),
                "/" => (gain / constant_scale(y, true), fallback),
                _ => (fallback, fallback),
            };
            let left = bind_derivatives(x, b, nodes, derivatives, transient, voltage, gx);
            let right = bind_derivatives(y, b, nodes, derivatives, transient, voltage, gy);
            left || right
        }
        Expr::Call(name, args) => {
            if transient && name == "ddt" {
                if let Some(rate) = prescribed_derivative(&args[0], b, nodes) {
                    *expr = rate;
                    return true;
                }
                // Differentiate voltage products before allocating private
                // states. The outer KVL then retains the product rule even
                // at zero bias. Keep charge and winding histories intact.
                if voltage {
                    if let Some(product) = voltage_product_rate(&args[0], nodes) {
                        *expr = product;
                        return bind_derivatives(
                            expr,
                            b,
                            nodes,
                            derivatives,
                            transient,
                            voltage,
                            gain,
                        );
                    }
                }
            }
            let mut found = false;
            for (i, arg) in args.iter_mut().enumerate() {
                let scale = match name.as_str() {
                    "abs" | "min" | "max" => gain,
                    "if" if i != 0 => gain,
                    _ => fallback,
                };
                found |= bind_derivatives(arg, b, nodes, derivatives, transient, voltage, scale);
            }
            if name == "ddt" {
                let row = nodes.len();
                let arg = args.pop().unwrap();
                let pair = b.derivative_pair(
                    [nodes[0], nodes[1]],
                    voltage,
                    gain,
                    difference_inputs(&arg, nodes),
                );
                if transient && gain != 0. && !arg.is_continuous_expr() {
                    discrete_guards(&arg, nodes, b, DerivativeLaw::Argument(pair[1]), false);
                }
                nodes.extend(pair);
                derivatives.push((row, arg));
                *expr = Expr::Input(row + 1);
                found = true;
            }
            found
        }
        _ => false,
    }
}

struct Behavior {
    ax_static_qr: bool,
    dynamic: bool,
    parameters: Vec<(String, f64, Expr)>,
    nonfinite: Option<Arc<AtomicBool>>,
    derivatives: Vec<(usize, Expr)>,
    label: String,
    resistor: Option<PhysicalResistor>,
    time_delay: Option<f64>,
    tones: Vec<f64>,
    periodic: bool,
    nodes: Vec<Node>,
    expr: Expr,
    fingerprint: u64,
}
impl DeviceEval for Behavior {
    fn ax_static_qr_eligible(&self) -> bool {
        self.ax_static_qr
    }

    fn seed_uic(&self, state: &mut [f64]) {
        if self.derivatives.is_empty() {
            return;
        }
        // z holds the argument itself, including offsets and nonlinear terms.
        // Leave y = dz/dt to the charge-constrained startup solve.
        let bias: Vec<_> = self
            .nodes
            .iter()
            .map(|&n| zams_solve::voltage(state, n))
            .collect();
        for (z, arg) in &self.derivatives {
            state[self.nodes[*z].0] = arg.value(&bias, 0.);
        }
    }

    fn has_constant_jacobian(&self) -> bool {
        affine_load(&self.expr, self.resistor.is_some()) && self.has_affine_derivative_arguments()
    }

    fn has_affine_derivative_arguments(&self) -> bool {
        self.derivatives.iter().all(|(_, arg)| affine_law(arg))
    }

    fn shunt_modulation(&self, pinned: &[bool]) -> Option<(Node, bool, String)> {
        if self.resistor.is_some() || self.has_nonlinear_charge() || self.time_delay.is_some() {
            return None;
        }
        let fixed = |v: Node| v == GROUND || pinned[v.0];
        let (p, n) = (self.nodes[0], self.nodes[1]);
        let out = match (fixed(p), fixed(n)) {
            (true, false) => n,
            (false, true) => p,
            _ => return None,
        };
        // Require the complete law I = V(p,n) * (g0 ± f(u)).
        // Rebind voltage pairs before comparing the two controls: local
        // indices differ when one device also has a grounded terminal.
        let Expr::Op(op, drop, slope) = &self.expr else {
            return None;
        };
        if op != "*" || difference_inputs(drop, &self.nodes)? != (p, n) {
            return None;
        }
        let Expr::Op(sign, base, term) = &**slope else {
            return None;
        };
        if !matches!(sign.as_str(), "+" | "-") || base.constant_value().is_err() {
            return None;
        }
        let mut law = term.as_ref().clone();
        let mut ports = Vec::new();
        collect_voltage_ports(&mut law, &self.nodes, &mut ports)?;
        ports
            .iter()
            .all(|&(a, b)| fixed(a) && fixed(b))
            .then(|| (out, sign == "+", format!("{ports:?}:{law:?}")))
    }

    fn has_constant_feedback(&self, fixed: &dyn Fn(Node) -> bool) -> bool {
        // ddt arguments have their own equations. Only the homogeneous
        // stability test can hold a DC control fixed: conversion still
        // needs the derivative with respect to that supply.
        if !self.is_time_invariant() || !self.derivatives.iter().all(|(_, arg)| affine_law(arg)) {
            return false;
        }
        let prescribed = |expr: &Expr| {
            self.nodes
                .iter()
                .enumerate()
                .all(|(i, &node)| !expr.reads_input(i) || fixed(node))
        };
        if self.resistor.is_some() {
            // I = (Vp - Vn) / R requires the entire resistance to be fixed.
            prescribed(&self.expr)
        } else {
            affine_expression(&self.expr, false, &prescribed)
        }
    }

    fn read_only_terminal(&self, row: usize) -> bool {
        row >= 2
            && self.derivatives.is_empty()
            && self
                .resistor
                .as_ref()
                .is_none_or(|r| r.resistance_row != Some(row))
    }

    fn resist_entry(&self, row: usize, col: usize) -> bool {
        if let Some(r) = &self.resistor {
            // I = (Vp - Vn)/R also reads both terminals. A time-dependent
            // resistor has an extra equation for its instantaneous R.
            return row < 2 || r.resistance_row == Some(row);
        }
        if !self.derivatives.is_empty() {
            // Each ddt adds F[z] = z - arg and F[y] = y. The output
            // reads the rate y, with the -z term confined to Q[y].
            if row < 2 {
                return !self.dynamic && self.expr.reads_input(col);
            }
            return self.derivatives.iter().any(|(z, arg)| {
                (row == *z && (col == row || arg.reads_input(col))) || (row == z + 1 && col == row)
            });
        }
        // An output terminal is also a control only if the expression
        // reads it, otherwise a feedforward mixer would appear to pump
        // the pole of its load in the HB Floquet test.
        row < 2 && (col >= 2 || self.expr.reads_input(col))
    }

    fn behavioral_source(&self) -> Option<&str> {
        self.resistor.is_none().then_some(&self.label)
    }

    fn has_dc_discontinuity(&self) -> bool {
        !self.dynamic && self.resistor.is_none() && !self.expr.is_continuous_expr()
    }

    fn behavioral_parameters(
        &self,
        bias: &[f64],
        ac: bool,
        add: &mut zams_solve::BehavioralParameterSink<'_>,
    ) {
        let mut gradient = Vec::new();
        for (name, value, partial) in &self.parameters {
            if ac {
                gradient.clear();
                gradient.extend((0..bias.len()).map(|i| partial.eval(bias, 0., i).1));
            }
            add(name, *value, partial.value(bias, 0.), &gradient);
        }
    }

    fn storage_error(&self, bias: &[f64]) -> Option<String> {
        let (law, input, _) = storage_integral(&self.expr)?;
        let reason = law.integrate(input.value(bias, 0.)).err()?;
        Some(format!("{}: {reason}", self.label))
    }

    fn needs_envelope_trace(&self) -> bool {
        !self.has_constant_jacobian()
    }

    fn crosses_envelope_boundary(&self, time: f64, from: &[f64], to: &[f64], rtol: f64) -> bool {
        use crate::expr::Bounds;

        let time = Bounds::point(time);
        let span = |i| Bounds::hull(from[i], to[i]);
        let crosses = |law: &Expr, dynamic: bool| {
            if affine_law(law) {
                return false;
            }
            // Both sampled cycles can miss a load peak, even for smooth
            // laws. Subdivide if the law can leave its endpoint range or
            // the interval spans a PWL knot or cannot be bounded.
            let Some(range) = law.envelope_bounds(&span, time) else {
                return true;
            };
            if range.lo == range.hi {
                return false;
            }
            let at = |x: &[f64]| law.bounds(&|i| Bounds::point(x[i]), time);
            at(from).zip(at(to)).is_none_or(|(a, b)| {
                let ends = a.union(b);
                // The state atol has no meaning in the law's units. If
                // interval arithmetic loses cancellation, a one-signed
                // directional derivative proves the endpoints are exact.
                let slack = 0.01 * rtol * ends.lo.abs().max(ends.hi.abs());
                if dynamic {
                    // Even monotone Q can hide a capacitance peak. Along
                    // the unit chord the average slope is exactly ΔQ. If
                    // it lies outside the endpoint slopes, subdivide.
                    let slope = |x| law.eval_path(x, time.lo, 0., &|i| to[i] - from[i]).1;
                    let d = Bounds::hull(slope(from), slope(to));
                    let change = b.lo - a.lo;
                    if !d.lo.is_finite()
                        || !d.hi.is_finite()
                        || change < d.lo - slack
                        || change > d.hi + slack
                    {
                        return true;
                    }
                }
                (range.lo < ends.lo - slack || range.hi > ends.hi + slack)
                    && !law
                        .path_slope_bounds(from, to, time)
                        .is_some_and(|d| d.lo >= 0. || d.hi <= 0.)
            })
        };
        crosses(&self.expr, self.dynamic)
            || self.derivatives.iter().any(|(_, law)| crosses(law, true))
    }

    fn ac_jacobian_partial(&self, bias: &[f64], axis: usize, out: &mut LocalStamp) -> bool {
        let n = bias.len();
        out.clear(n);
        if let Some(resistor) = &self.resistor {
            // At zero drop, I = V/R has no V * d²(1/R) term. Only
            // first derivatives of R enter the centered bias derivative,
            // even for an abs() control on a third node. Differencing the
            // zero control column numerically can lose this limit.
            if bias[0] != bias[1]
                || resistor.resistance_row.is_some()
                || !self.expr.is_continuous_expr()
            {
                return false;
            }
            let r = self.expr.value(bias, 0.);
            if !r.is_finite() || r == 0. {
                return false;
            }
            let dv = |i| f64::from(i == 0) - f64::from(i == 1);
            let Some(dr) = self.expr.centered_partial(bias, axis) else {
                return false;
            };
            for j in 0..n {
                let Some(other) = self.expr.centered_partial(bias, j) else {
                    return false;
                };
                let d = -(dv(axis) * other + dv(j) * dr) / r / r;
                if !d.is_finite() {
                    return false;
                }
                out.jf[j] = d;
                out.jf[n + j] = -d;
            }
            return true;
        }
        // Q and flux stamp C, so the adjoint applies jω to their curvature.
        // Each ddt adds z - arg = 0 and y - dz/dt = 0. Only the first
        // equation has curvature, even when the outer law is linear.
        let jac = if self.dynamic {
            &mut out.jq
        } else {
            &mut out.jf
        };
        for j in 0..n {
            let Some(d) = self.expr.mixed_partial(bias, axis, j) else {
                return false;
            };
            jac[j] = d;
            jac[n + j] = -d;
        }
        for (z, arg) in &self.derivatives {
            for j in 0..n {
                let Some(d) = arg.mixed_partial(bias, axis, j) else {
                    return false;
                };
                out.jf[z * n + j] = -d;
            }
        }
        true
    }

    fn allows_dc_prediction(&self) -> bool {
        false
    }

    fn noise_capability(&self) -> zams_solve::NoiseCapability {
        if self
            .resistor
            .as_ref()
            .and_then(|r| r.noise)
            .is_some_and(|m| m.kf != 0.)
        {
            zams_solve::NoiseCapability::Colored
        } else {
            zams_solve::NoiseCapability::WhiteOnly
        }
    }

    fn model_flicker(&self) -> bool {
        self.resistor.is_some()
    }

    fn flicker_noise_sources(
        &self,
        bias: &[f64],
    ) -> zams_solve::Result<Vec<(Node, Node, zams_solve::PowerLaw)>> {
        let Some(r) = &self.resistor else {
            return Ok(Vec::new());
        };
        let Some(model) = r.noise.filter(|m| m.kf != 0.) else {
            return Ok(Vec::new());
        };
        let resistance = r
            .resistance_row
            .map_or_else(|| self.expr.value(bias, 0.), |row| bias[row]);
        Ok(vec![(
            self.nodes[0],
            self.nodes[1],
            model.flicker((bias[0] - bias[1]) / resistance),
        )])
    }

    fn white_noise_sources(&self, bias: &[f64]) -> zams_solve::Result<Vec<(Node, Node, f64)>> {
        let Some(resistor) = &self.resistor else {
            return Ok(Vec::new());
        };
        if resistor.noise.is_some_and(|m| !m.enabled) {
            return Ok(Vec::new());
        }
        let r = match resistor.resistance_row {
            Some(row) => bias[row],
            None => self.expr.value(bias, 0.), // time-invariant law
        };
        Ok(vec![(
            self.nodes[0],
            self.nodes[1],
            resistance::white_density(&self.label, resistor.kelvin, r)?,
        )])
    }

    fn checkpoint_fingerprint(&self) -> Option<u64> {
        Some(self.fingerprint)
    }
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        !self.expr.uses_time() && self.derivatives.iter().all(|(_, arg)| !arg.uses_time())
    }
    fn soa_time_resolved(&self) -> bool {
        self.resistor.is_none() && self.expr.soa_time_resolved()
    }
    fn forcing_tones(&self) -> (&[f64], bool) {
        (&self.tones, self.periodic)
    }
    fn forcing_harmonic_order(&self) -> usize {
        self.expr.forcing_harmonic_order()
    }
    fn has_nonlinear_resist(&self) -> bool {
        !self.dynamic
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.dynamic || !self.derivatives.is_empty()
    }
    fn charge_corners(&self, corners: &mut Vec<(Node, Node, f64)>) {
        let &[p, n] = self.nodes.as_slice() else {
            return;
        };
        if !self.dynamic || !self.is_time_invariant() || !self.expr.is_continuous_expr() {
            return;
        }
        // Locate affine guards even inside a nonlinear charge expression.
        let mut guards = Vec::new();
        crate::expr::knots::thresholds(&self.expr, &mut guards, &mut Vec::new());
        for guard in guards.iter().filter(|g| affine_law(g)) {
            let (offset, gain) = guard.eval(&[0., 0.], 0., 0);
            if gain == 0. {
                continue;
            }
            let knee = -offset / gain;
            if knee.is_finite() {
                let left = self.outgoing_capacitance(knee, false);
                let right = self.outgoing_capacitance(knee, true);
                if left.is_some() && right.is_some() && left != right {
                    corners.push((p, n, knee));
                }
            }
        }
    }

    fn outgoing_capacitance(&self, knee: f64, rising: bool) -> Option<f64> {
        let &[p, n] = self.nodes.as_slice() else {
            return None;
        };
        if !self.dynamic || !self.is_time_invariant() || !self.expr.is_continuous_expr() {
            return None;
        }
        // Only a law of the plate voltage has a scalar capacitance.
        let mut ports = Vec::new();
        if collect_voltage_ports(&mut self.expr.clone(), &self.nodes, &mut ports).is_none()
            || ports.iter().any(|&pair| pair != (p, n) && pair != (n, p))
        {
            return None;
        }
        self.expr.charge_slope(knee, rising)
    }

    fn derivative_input(&self, col: usize) -> bool {
        self.derivatives.iter().any(|(_, arg)| arg.reads_input(col))
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        (self.dynamic && row < 2)
            || self
                .derivatives
                .iter()
                .any(|(i, _)| *i == col && row == col + 1)
    }
    fn charge_plates(&self) -> Option<[Node; 2]> {
        // Q stamps the first two equations only. Private ddt equations
        // have additional storage, and a flux law starts with ground.
        (self.dynamic && self.derivatives.is_empty() && !self.nodes[..2].contains(&GROUND))
            .then(|| [self.nodes[0], self.nodes[1]])
    }
    fn charge_conserving_terminals(&self) -> bool {
        // A floating two-plate Q law stamps +Q and -Q, including for
        // nonlinear Q. Keep its plates in the same charge component.
        // Extra control inputs, flux rows and private ddt equations must
        // not become connections between floating plates.
        self.derivatives.is_empty()
            && (!self.dynamic || (self.nodes.len() == 2 && !self.nodes.contains(&GROUND)))
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let m = self.nodes.len();
        let time = match self.time_delay {
            Some(td) if p.tran => (p.time - td).max(0.),
            _ => p.time,
        };
        // A directional derivative can come from a different branch at a tie.
        // Only the literal law belongs in the residual.
        let integral = self.dynamic.then(|| storage_integral(&self.expr)).flatten();
        let value = self.expr.value(p.x, time);
        let Some(resistor) = &self.resistor else {
            for (row, arg) in &self.derivatives {
                let z = *row;
                let y = z + 1;
                s.f[z] = p.x[z] - arg.value(p.x, time);
                for j in 0..m {
                    s.jf[z * m + j] = f64::from(j == z) - arg.eval(p.x, time, j).1;
                }
                s.f[y] = p.x[y];
                s.jf[y * m + y] = 1.;
                s.q[y] = -p.x[z];
                s.jq[y * m + z] = -1.;
            }
            // A voltage law uses [ground, KVL row], a current law [p, n].
            // Keep domain errors visible in both the residual and tangent.
            // Q contributes dQ/dt to KCL. Flux uses the voltage-source
            // branch ordering so the KVL residual is V - dFlux/dt.
            let (residual, jacobian) = if self.dynamic {
                (&mut s.q, &mut s.jq)
            } else {
                (&mut s.f, &mut s.jf)
            };
            residual[0] = value;
            residual[1] = -value;
            for j in 0..m {
                let d = if let Some((law, input, scale)) = integral {
                    let (u, du) = input.eval(p.x, time, j);
                    scale * law.at(u) * du
                } else {
                    self.expr.eval(p.x, time, j).1
                };
                jacobian[j] = d;
                jacobian[m + j] = -d;
            }
            if let Some(bad) = &self.nonfinite {
                bad.store(
                    !value.is_finite() || jacobian[..m].iter().any(|d| !d.is_finite()),
                    Ordering::Relaxed,
                );
            }
            return EvalFlags::default();
        };

        // Use a finite trial conductance at a pole so an independent
        // control can reach its bias. Check the actual law at acceptance.
        let trial = |r: f64, dr| {
            if r.is_finite() && r != 0. {
                (r, dr)
            } else {
                (1., 0.)
            }
        };
        if let Some(row) = resistor.resistance_row {
            // Zero also marks a nonfinite trial R for the noise validator.
            s.f[row] = p.x[row] - if value.is_finite() { value } else { 0. };
        }
        let voltage = p.x[0] - p.x[1];
        let current = voltage / trial(value, 0.).0;
        s.f[0] = current;
        s.f[1] = -current;
        for j in 0..m {
            let (v, d) = self.expr.eval(p.x, time, j);
            if let Some(row) = resistor.resistance_row {
                s.jf[row * m + j] = f64::from(j == row) - if v.is_finite() { d } else { 0. };
            }
            let (r, dr) = trial(v, d);
            let dv = f64::from(j == 0) - f64::from(j == 1);
            let d = (dv - (voltage / r) * dr) / r;
            s.jf[j] = d;
            s.jf[m + j] = -d;
        }
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::CircuitBuilder;

    #[test]
    fn pwl_current_rejects_a_single_knot() {
        // The parser rejects this law before it reaches the winding drive.
        let law = super::Expr::Pwl([(0., 0.)].into(), Box::new(super::Expr::Time));
        assert!(super::pwl_current(&law, &[], &super::CircuitBuilder::new()).is_none());
    }

    #[test]
    fn issue_2108_derivatives_are_affine_only_for_load_binding() -> crate::Result<()> {
        let rate = super::Expr::parse_live("2p*ddt(v(o))", true)?;
        assert!(!super::affine_law(&rate));
        assert!(super::affine_load(&rate, false));
        let nonlinear = super::Expr::parse_live("ddt(v(o)^2)", true)?;
        assert!(!super::affine_load(&nonlinear, false));
        Ok(())
    }

    #[test]
    fn b_source_prefixes_preserve_voltage_and_current_laws() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("sources.sp");
        std::fs::write(
            &path,
            "behavioral sources
.param gain=2 i=3
Vin in 0 3
Bv1 a 0 V={gain * (v(in) + 1)}
Bv2 b 0 v = i==v(in) ? 8 : 0
Bi1 0 c I=v(a)/2k
Bi2 0 d i = 'if(v(b)>=8, 4m, 0)'
Rc c 0 1k
Rd d 0 1k",
        )?;
        let deck = crate::deck::load_deck(&path, &Default::default())?;
        let circuit = deck.circuit()?;
        let point = circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
        for (node, expected) in [("a", 8.), ("b", 8.), ("c", 4.), ("d", 4.)] {
            let voltage = point[circuit.node(node).unwrap().0];
            assert!((voltage - expected).abs() < 1e-12, "{node}: {voltage}");
        }
        Ok(())
    }

    #[test]
    fn b_source_syntax_errors_are_located() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("sources.sp");
        for (law, reason) in [
            ("", "expected V= or I="),
            ("v(in)", "expected V= or I="),
            ("I 1m", "expected V= or I="),
            ("V==1", "expected V= or I="),
            ("value=1", "expected V= or I="),
            ("V=1 I=2m", "both V= and I="),
            ("i = {v(in) / 1k} v = 1", "both V= and I="),
            ("V=1 v=2", "duplicate V= assignment"),
            ("V={v(in)} tc1=1m", "unexpected expression suffix"),
            ("tc1=1m V={v(in)}", "expected V= or I= assignment"),
            ("V=", "empty expression"),
            ("i =   ", "empty expression"),
            ("v={ }", "empty expression"),
            ("I=()", "empty expression"),
            ("V=' '", "empty expression"),
            ("V={1 + 2", "unbalanced"),
            ("i=1m}", "unbalanced"),
            ("v=sin(time", "unbalanced"),
            ("I=v(in))", "unbalanced"),
            ("V={(1 + 2})", "unbalanced"),
            ("I='v(in'", "unbalanced"),
        ] {
            std::fs::write(&path, format!("bad source\nBbad out 0 {law}\n.end"))?;
            let err = crate::deck::load_deck(&path, &Default::default())
                .err()
                .unwrap_or_else(|| panic!("accepted Bbad out 0 {law}"))
                .to_string();
            assert!(
                err.contains("sources.sp:2: bbad:") && err.contains(reason),
                "{law:?}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn conditional_dc_residual_uses_literal_ties() -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("tie.sp");
        for (input, bias, law, expected) in [
            ("in", 0, "v(in)==0 ? 1 : 2", 1.),
            ("en", 1, "v(en)==1 ? 1 : 0", 1.),
            ("en", 0, "v(en)==0 ? 0 : 1", 0.),
            ("in", 0, "v(in)>=0 ? (v(in)>0 ? 1 : 0) : 0", 0.),
        ] {
            std::fs::write(
                &path,
                format!(
                    "literal guards
V1 {input} 0 {bias}
B1 0 out I=1m*({law})
R1 out 0 1k
.end"
                ),
            )?;
            let deck = crate::deck::load_deck(&path, &Default::default())?;
            let mut circuit = deck.circuit()?;
            let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
            let out = point[circuit.node("out").unwrap().0];
            assert!((out - expected).abs() < 1e-12, "{law}: {out}");
        }
        Ok(())
    }

    #[test]
    fn abs_at_zero_respects_guard_direction_and_literal_bias() -> crate::Result<()> {
        assert_guard_op_and_ac(&[
            ("abs(v(a))", 0., 0.),
            ("abs(-v(a))", 0., 0.),
            ("v(a)<=0 ? abs(-2*v(a)) : 0", 0., -2.),
            ("v(a)==0 ? 7 : abs(-2*v(a))", 7., 2.),
        ])
    }

    #[test]
    fn singular_guard_arms_preserve_op_and_ac() -> crate::Result<()> {
        assert_guard_op_and_ac(&[
            ("v(a)==0 ? 0 : v(b)/v(a)", 0., 0.),
            ("v(x)==0 ? 1 : sin(v(x))/v(x)", 1., 0.),
            ("v(a)!=0 ? v(b)/v(a) : 0", 0., 0.),
            // Finite value but singular slope. Keep the literal derivative.
            ("v(a)==0 ? 2*v(a) : sqrt(v(a))", 0., 2.),
        ])
    }

    #[test]
    fn singular_outer_operators_preserve_op_and_ac() -> crate::Result<()> {
        assert_guard_op_and_ac(&[
            ("v(b)/(v(a)==0 ? 1 : v(a))", 2., 0.),
            ("ln(v(a)==0 ? 1 : v(a))", 0., 0.),
            ("sqrt(v(a)==0 ? 1 : v(a))", 1., 0.),
            ("pow(v(a)==0 ? 1 : v(a), -1)", 1., 0.),
            // The retry must still differentiate the literal arm.
            ("v(b)/(v(a)==0 ? 1+v(a) : v(a))", 2., -2.),
            // Only the a column needs a retry. Keep the directional x slope.
            ("ln(v(a)==0 ? 1 : v(a)) + (v(x)==0 ? 0 : v(x))", 0., 1.),
        ])
    }

    fn assert_guard_op_and_ac(cases: &[(&str, f64, f64)]) -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("guard.sp");
        let backend = zams_solve::linear::Backend::Auto;
        for &(law, bias, slope) in cases {
            std::fs::write(
                &path,
                format!(
                    "singular guard
Va a 0 0 AC 1
Vb b 0 2
Vx x 0 0 AC 1
B1 0 out I=1m*({law})
R1 out 0 1k
.ac lin 1 1k 1k
.end"
                ),
            )?;
            let deck = crate::deck::load_deck(&path, &Default::default())?;
            let mut circuit = deck.circuit()?;
            let out = circuit.node("out").unwrap().0;
            let point = circuit.operating_point(None, None, &backend)?;
            assert!((point[out] - bias).abs() < 1e-12, "{law}: {}", point[out]);
            let ac = circuit.ac_sweep(deck.ac.as_ref().unwrap(), &backend)?;
            let gain = ac[0].x[out];
            assert!(
                (gain.re - slope).abs() < 1e-12 && gain.im.abs() < 1e-12,
                "{law}: {gain:?}"
            );
        }
        Ok(())
    }

    fn assert_unity_ac_gain(law: &str) -> crate::Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("nested.sp");
        std::fs::write(
            &path,
            format!(
                "nested guards
V1 in 0 0 AC 1
B1 0 out I=1m*({law})
R1 out 0 1k
.ac lin 1 1k 1k
.end"
            ),
        )?;
        let deck = crate::deck::load_deck(&path, &Default::default())?;
        let c = deck.circuit()?;
        let points = c.ac_sweep(
            deck.ac.as_ref().unwrap(),
            &zams_solve::linear::Backend::Auto,
        )?;
        let gain = points[0].x[c.node("out").unwrap().0];
        assert!(
            (gain.re - 1.).abs() < 1e-12 && gain.im.abs() < 1e-12,
            "{law}: {gain:?}"
        );
        Ok(())
    }

    #[test]
    fn nested_tied_guards_preserve_unity_ac_gain() -> crate::Result<()> {
        assert_unity_ac_gain("v(in)>=0 ? (v(in)<=0 ? max(v(in),0) : v(in)) : v(in)")
    }

    #[test]
    fn standalone_equal_slope_guards_preserve_unity_ac_gain() -> crate::Result<()> {
        assert_unity_ac_gain("v(in)*v(in)>0 ? v(in) : 0")?;
        assert_unity_ac_gain("(v(in)>=0 || v(in)<=0) ? (v(in)*v(in)>0 ? v(in) : 0) : v(in)")
    }

    #[test]
    fn compound_guards_probe_both_operands_at_the_same_input() -> crate::Result<()> {
        assert_unity_ac_gain("v(in)<=0 ? ((abs(v(in))>0 && v(in)<0) ? v(in) : 0) : v(in)")?;
        assert_unity_ac_gain("v(in)<=0 ? ((abs(v(in))<=0 || v(in)>0) ? 0 : v(in)) : v(in)")
    }

    #[test]
    fn nested_comparison_probes_the_discontinuous_operand() -> crate::Result<()> {
        assert_unity_ac_gain("((v(in)!=0)>0.5 && v(in)<1) ? v(in) : 0")
    }

    #[test]
    fn floor_guard_probes_the_outer_direction() -> crate::Result<()> {
        assert_unity_ac_gain("v(in)<=0 ? ((floor(v(in))==-1 && v(in)<=0) ? v(in) : 0) : v(in)")
    }

    #[test]
    fn singular_quotient_preserves_the_sibling_ac_derivative() -> crate::Result<()> {
        assert_unity_ac_gain("0/(v(in)==0 ? 1 : v(in)) + (v(in)==0 ? 0 : v(in))")
    }

    #[test]
    fn narrow_non_tied_compound_guards_preserve_unity_ac_gain() -> crate::Result<()> {
        assert_unity_ac_gain("(v(in)>-1n && v(in)<1n) ? v(in) : 0")?;
        assert_unity_ac_gain("(v(in)<=-1n || v(in)>=1n) ? 0 : v(in)")
    }

    #[test]
    fn equal_slope_and_compound_guards_preserve_unity_ac_gain() -> crate::Result<()> {
        for law in [
            "v(in)>=0 ? (v(in)*v(in)>0 ? v(in) : 0) : v(in)",
            "((v(in)>=0 && v(in)<=0) ? 0 : v(in))",
            "(v(in)>0 || v(in)<0) ? v(in) : 0",
            "(v(in) && v(in)>=0) ? v(in) : (v(in)<0 ? v(in) : 0)",
            "v(in)<=0 ? ((v(in)>0 || v(in)==0) ? 0 : v(in)) : v(in)",
        ] {
            assert_unity_ac_gain(law)?;
        }
        Ok(())
    }

    #[test]
    fn nested_ties_follow_the_outer_ac_direction() -> crate::Result<()> {
        for law in [
            "v(in)>=0 ? (v(in)<=0 ? 0 : v(in)) : v(in)",
            "v(in)>=0 ? (v(in)<=0 ? min(v(in),0) : v(in)) : v(in)",
            "v(in)>0 ? v(in) : (v(in)<0 ? v(in) : 0)",
            "v(in)>=0 ? (v(in)==0 ? 0 : v(in)) : v(in)",
        ] {
            assert_unity_ac_gain(law)?;
        }
        Ok(())
    }

    #[test]
    fn transient_resistor_noise_matches_a_fixed_resistor_at_the_same_bias() -> crate::Result<()> {
        use zams_solve::{Config, Method, Simulator};
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("noise.sp");
        let trace = |resistance| -> crate::Result<_> {
            std::fs::write(
                &path,
                format!(
                    "RC noise\nR1 out 0 {resistance}\nC1 out 0 1p\nVctrl ctrl 0 2\n.temp 47\n.end"
                ),
            )?;
            let deck = crate::deck::load_deck(&path, &Default::default())?;
            let circuit = deck.circuit()?;
            let out = circuit.node("out").unwrap();
            let step = 1e-10;
            let config = Config {
                method: Method::SpiceTrap,
                white_noise_seed: Some(12345),
                initial_step: step,
                max_step: step,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let mut samples = Vec::new();
            for i in 1..=16 {
                sim.advance(i as f64 * step)?;
                samples.push(sim.voltage(out));
            }
            Ok(samples)
        };
        let reference = trace("3k")?;
        assert!(reference.iter().any(|v| v.abs() > 1e-6));
        for (actual, expected) in trace("r='1k*(1+v(ctrl))'")?.iter().zip(reference) {
            assert!((actual - expected).abs() < 1e-12, "{actual} vs {expected}");
        }
        Ok(())
    }

    #[test]
    fn ax_static_qr_rejects_bound_table() -> crate::Result<()> {
        use super::*;
        let mut table = table::Card::recognize("TABLE {v(n)} = (0,0) (1,1)")
            .unwrap()
            .expression(false, None, |_, value| scalar(value))?;
        table.bind(&mut |_| Ok(Expr::Input(0)))?;
        assert!(!table.is_ax_static_qr_allowed());
        Ok(())
    }

    #[test]
    fn behavioral_and_mutual_laws_declare_white_only_noise() {
        use super::*;
        use zams_solve::NoiseCapability::WhiteOnly;
        let pins = [Node(0), Node(1)];
        assert_eq!(
            zams_solve::device::Mutual(pins, 0.5).noise_capability(),
            WhiteOnly
        );
        let device = Behavior {
            ax_static_qr: false,
            dynamic: false,
            parameters: Vec::new(),
            nonfinite: None,
            derivatives: vec![],
            label: "b1".into(),
            resistor: None,
            time_delay: None,
            tones: vec![],
            periodic: true,
            nodes: pins.to_vec(),
            expr: Expr::Number(1.),
            fingerprint: 0,
        };
        assert_eq!(device.noise_capability(), WhiteOnly);
    }

    #[test]
    fn signed_three_winding_inertia() {
        for (ab, ac, bc, rank) in [
            (0.5, -0.2, 0., Some(3)),
            (-0.5, -0.5, -0.5, Some(2)),
            (1., -1., -1., Some(1)),
            (0.9, 0., 0.9, None),
            // Zero residual diagonals with a nonzero residual cross term.
            (1., 1., -1., None),
        ] {
            let pairs = [(0, 1, ab), (0, 2, ac), (1, 2, bc)];
            assert_eq!(
                CircuitBuilder::winding_rank(3, pairs),
                rank,
                "{ab}, {ac}, {bc}"
            );
        }
    }
}
