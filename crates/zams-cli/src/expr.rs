//! SPICE scalar expressions shared by elaboration and behavioral sources.
mod bounds;
pub(crate) mod knots;
use crate::{front::DrawKey, Result};
pub(crate) use bounds::Bounds;

pub(super) type NumberParser = fn(&str) -> Result<f64>;

pub fn scalar(s: &str) -> Result<f64> {
    let x = if let Ok(x) = s.parse::<f64>() {
        x
    } else {
        engineering_literal(s).ok_or_else(|| format!("invalid scalar {s}"))?
    };
    x.is_finite()
        .then_some(x)
        .ok_or_else(|| "non-finite scalar".into())
}

/// Apply the unit in decimal before rounding, including in parameter expressions.
pub(super) fn scale_decimal(
    number: &str,
    power: i32,
) -> std::result::Result<f64, std::num::ParseFloatError> {
    if power == 0 {
        return number.parse();
    }
    let (mantissa, exponent) = number.split_once(['e', 'E']).unwrap_or((number, "0"));
    match exponent.parse::<i64>() {
        Ok(e) => format!("{mantissa}e{}", e.saturating_add(i64::from(power))).parse(),
        // A valid exponent outside i64 dominates any engineering suffix.
        Err(_) => number.parse(),
    }
}

fn numeric_token_len(s: &str) -> usize {
    s.bytes()
        .enumerate()
        .take_while(|&(i, b)| {
            b.is_ascii_alphanumeric()
                || b == b'.'
                || (i > 0 && matches!(b, b'+' | b'-') && matches!(s.as_bytes()[i - 1], b'e' | b'E'))
        })
        .count()
}

// Normalize only numeric tokens in parameter declarations and sweep axes.
// Names containing digits and the surrounding expression syntax stay intact.
pub(super) fn decimal_bindings(rest: &str) -> String {
    normalize_literals(rest, false)
}

pub(super) fn normalize_literals(mut rest: &str, mil_only: bool) -> String {
    use std::fmt::Write;
    let mut out = String::with_capacity(rest.len());
    while let Some(ch) = rest.chars().next() {
        if ch.is_ascii_digit() || ch == '.' {
            let (token, tail) = rest.split_at(numeric_token_len(rest));
            let value = if !mil_only
                || token
                    .as_bytes()
                    .windows(3)
                    .any(|w| w.eq_ignore_ascii_case(b"mil"))
            {
                engineering_literal(token)
            } else {
                None
            };
            if let Some(value) = value {
                write!(out, "{value:e}").unwrap();
            } else {
                out.push_str(token);
            }
            rest = tail;
        } else {
            let n = if ch.is_ascii_alphabetic() || ch == '_' {
                rest.bytes()
                    .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
                    .count()
            } else {
                ch.len_utf8()
            };
            out.push_str(&rest[..n]);
            rest = &rest[n..];
        }
    }
    out
}

#[cfg(test)]
#[test]
fn engineering_literals_scale_before_rounding_and_reject_nonfinite_results() {
    assert_eq!(
        decimal_bindings("ref3ns={1.8mV+3000ps}+3ns"),
        "ref3ns={1.8e-3+3e-9}+3e-9"
    );
    for literal in ["3n", "3000p", "30E-1ns"] {
        assert_eq!(scalar(literal).unwrap(), 3e-9);
    }
    assert_eq!(scalar("1e310m").unwrap(), 1e307);
    assert_eq!(scalar("1e-325T").unwrap(), 1e-313);
    for literal in ["NaN", "inf", "1e308k", "1e999999999999999999999k"] {
        assert!(scalar(literal).is_err(), "{literal}");
    }
}

fn engineering_literal(s: &str) -> Option<f64> {
    let (number, power, multiplier) = zams_cli::numeric::scale(s)?;
    if power == 0 {
        return None;
    }
    if multiplier == 1 {
        return scale_decimal(number, power as i32).ok();
    }
    let (sign, raw) = s.split_at(usize::from(s.starts_with(['+', '-'])));
    let (digits, exponent) = zams_cli::numeric::decimal(raw)?;
    format!("{sign}{digits}e{exponent}").parse().ok()
}

#[cfg(test)]
#[test]
fn spice_mil_is_a_thousandth_of_an_inch() -> Result<()> {
    for literal in ["1mil", "1MIL", "0.1e1Mil", "1mils"] {
        assert_eq!(scalar(literal)?, 25.4e-6);
    }
    assert_eq!(scalar("1m")?, 1e-3);
    assert_eq!(scalar("1meg")?, 1e6);
    assert_eq!(Expr::parse("2 * 1Mil")?.constant_value()?, 50.8e-6);
    assert_eq!(decimal_bindings("a1mil={1MIL}"), "a1mil={2.54e-5}");
    assert!(crate::spectre::number("1mil").is_err());
    Ok(())
}

#[derive(Clone, Debug)]
pub enum Expr {
    Number(f64),
    Name(String),
    Voltage(String, String),
    Current(String),
    Time,
    Input(usize),
    Neg(Box<Expr>),
    Op(String, Box<Expr>, Box<Expr>),
    Call(String, Vec<Expr>),
    Table(std::sync::Arc<crate::devices::table::Table>, Box<Expr>),
}

#[derive(Clone, Copy)]
enum EvalMode {
    Literal,
    // Zero lets the first tied guard choose the direction.
    Derivative(f64),
    Probe(f64),
}

impl EvalMode {
    fn input(self, value: f64, slope: f64) -> (f64, f64) {
        match self {
            Self::Literal => (value, 0.),
            Self::Derivative(_) => (value, slope),
            Self::Probe(side) => {
                let eps = f64::EPSILON.sqrt() * value.abs().max(1.);
                (value + side * eps * slope, 0.)
            }
        }
    }
}

impl Expr {
    pub fn parse(s: &str) -> Result<Self> {
        Self::parse_with_seed(s, None)
    }
    pub fn parse_with_seed(s: &str, seed: Option<DrawKey>) -> Result<Self> {
        Self::parse_with_numbers(s, seed, scalar)
    }
    pub(super) fn parse_with_numbers(
        s: &str,
        seed: Option<DrawKey>,
        number: NumberParser,
    ) -> Result<Self> {
        let s = s.trim();
        let s = s
            .strip_prefix('\'')
            .and_then(|s| s.strip_suffix('\''))
            .unwrap_or(s);
        let mut p = Parser {
            rest: s.trim(),
            seed,
            number,
            draw: 0,
        };
        let e = p.expression(0)?;
        if !p.rest.trim().is_empty() {
            return Err(format!("unexpected expression suffix {:?}", p.rest).into());
        }
        Ok(e)
    }
    pub fn constant_value(&self) -> Result<f64> {
        if !self.independent(false) {
            return Err("mixed-language .if requires a constant condition".into());
        }
        let value = self.eval(&[], 0., usize::MAX).0;
        value
            .is_finite()
            .then_some(value)
            .ok_or_else(|| "non-finite constant condition".into())
    }

    pub fn independent(&self, allow_time: bool) -> bool {
        match self {
            Self::Number(_) => true,
            Self::Time => allow_time,
            Self::Neg(x) | Self::Table(_, x) => x.independent(allow_time),
            Self::Op(_, x, y) => x.independent(allow_time) && y.independent(allow_time),
            Self::Call(_, args) => args.iter().all(|x| x.independent(allow_time)),
            _ => false,
        }
    }
    pub fn uses_time(&self) -> bool {
        match self {
            Self::Time => true,
            Self::Neg(a) | Self::Table(_, a) => a.uses_time(),
            Self::Op(_, a, b) => a.uses_time() || b.uses_time(),
            Self::Call(_, args) => args.iter().any(Self::uses_time),
            _ => false,
        }
    }
    /// Only linear combinations of known sinusoids have a mesh bound from
    /// their tones. Nonlinear operations can produce arbitrarily sharp peaks.
    pub fn soa_time_resolved(&self) -> bool {
        if self.independent(false) {
            return true;
        }
        match self {
            // A circuit voltage or branch current can inherit time dependence
            // through other sources and dynamics without mentioning time here.
            Self::Input(_) | Self::Voltage(..) | Self::Current(_) => false,
            Self::Neg(x) => x.soa_time_resolved(),
            Self::Op(op, x, y) => match op.as_str() {
                "+" | "-" => x.soa_time_resolved() && y.soa_time_resolved(),
                "*" => {
                    matches!(**x, Self::Number(_)) && y.soa_time_resolved()
                        || matches!(**y, Self::Number(_)) && x.soa_time_resolved()
                }
                "/" => matches!(**y, Self::Number(_)) && x.soa_time_resolved(),
                _ => false,
            },
            Self::Call(f, args) if matches!(f.as_str(), "sin" | "cos") => {
                args[0].affine_time().is_some()
            }
            _ => false,
        }
    }

    // Coefficients of a*t+b, after binding the instance's parameters.
    fn affine_time(&self) -> Option<(f64, f64)> {
        match self {
            Self::Time => Some((1., 0.)),
            Self::Number(v) => Some((0., *v)),
            Self::Neg(x) => x.affine_time().map(|(a, b)| (-a, -b)),
            Self::Op(op, x, y) => {
                let (a, b) = x.affine_time()?;
                let (c, d) = y.affine_time()?;
                match op.as_str() {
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

    /// Independent clock tones in an expression built from periodic operands.
    /// A bare time or an unrecognized phase law has no certified period.
    pub fn forcing_tones(&self, tones: &mut Vec<f64>) -> bool {
        match self {
            Self::Time => false,
            Self::Neg(x) | Self::Table(_, x) => x.forcing_tones(tones),
            // Visit every operand even when one contains an opaque time law.
            Self::Op(_, x, y) => x.forcing_tones(tones) & y.forcing_tones(tones),
            Self::Call(f, args) => {
                if matches!(f.as_str(), "sin" | "cos") {
                    if let Some((rate, _)) = args[0].affine_time() {
                        tones.push(rate.abs() / std::f64::consts::TAU);
                        return true;
                    }
                }
                let mut complete = true;
                for arg in args {
                    complete &= arg.forcing_tones(tones);
                }
                complete
            }
            _ => true,
        }
    }
    /// Polynomial degree in explicit sinusoidal forcing. Products add degrees
    /// and a nonnegative integer power multiplies the degree of its base.
    pub fn forcing_harmonic_order(&self) -> usize {
        match self {
            Self::Call(f, args)
                if matches!(f.as_str(), "sin" | "cos")
                    && args[0].affine_time().is_some_and(|(rate, _)| rate != 0.) =>
            {
                1
            }
            Self::Neg(x) | Self::Table(_, x) => x.forcing_harmonic_order(),
            Self::Op(op, x, y) => {
                let a = x.forcing_harmonic_order();
                let b = y.forcing_harmonic_order();
                match op.as_str() {
                    "*" => a.saturating_add(b),
                    "^" | "**" if a > 0 => match y.constant_value() {
                        Ok(k) if k >= 0. && k.fract() == 0. => a.saturating_mul(k as usize),
                        // A non-polynomial power has no finite harmonic cutoff.
                        _ => usize::MAX,
                    },
                    _ => a.max(b),
                }
            }
            Self::Call(_, args) => args
                .iter()
                .map(Self::forcing_harmonic_order)
                .max()
                .unwrap_or(0),
            _ => 0,
        }
    }
    pub fn bind(&mut self, resolve: &mut impl FnMut(&Expr) -> Result<Expr>) -> Result<()> {
        match self {
            Self::Neg(e) | Self::Table(_, e) => e.bind(resolve)?,
            Self::Op(_, a, b) => {
                a.bind(resolve)?;
                b.bind(resolve)?;
            }
            Self::Call(_, args) => {
                for a in args {
                    a.bind(resolve)?;
                }
            }
            Self::Name(_) | Self::Voltage(_, _) | Self::Current(_) => *self = resolve(self)?,
            _ => (),
        }
        Ok(())
    }
    /// Evaluate comparisons literally, even at a discontinuity.
    pub fn value(&self, x: &[f64], time: f64) -> f64 {
        self.eval_side(x, time, 0., &|_| 0., EvalMode::Literal).0
    }

    // The value accompanying a derivative is local to its selected branch.
    pub fn eval(&self, x: &[f64], time: f64, col: usize) -> (f64, f64) {
        if col == usize::MAX {
            return (self.value(x, time), 0.);
        }
        self.eval_path(x, time, 0., &|i| f64::from(i == col))
    }

    pub fn eval_path(
        &self,
        x: &[f64],
        time: f64,
        dt: f64,
        seed: &impl Fn(usize) -> f64,
    ) -> (f64, f64) {
        self.eval_side(x, time, dt, seed, EvalMode::Derivative(0.))
    }

    // With no enclosing direction, prefer a side that preserves the literal
    // truth value. If neither does (an isolated equality), take the right limit.
    fn guard(
        &self,
        x: &[f64],
        time: f64,
        dt: f64,
        seed: &impl Fn(usize) -> f64,
        side: f64,
    ) -> (bool, f64) {
        let eval = |e: &Self| e.eval_side(x, time, dt, seed, EvalMode::Derivative(side));
        let probe = |direction| {
            self.eval_side(x, time, dt, seed, EvalMode::Probe(direction))
                .0
                != 0.
        };
        // Probe only the predicate. Differentiate the chosen arm at the bias.
        let probe_guard = || {
            if side != 0. {
                return (probe(side), side);
            }
            let literal = self.value(x, time) != 0.;
            let (forward, backward) = (probe(1.), probe(-1.));
            if forward == backward && forward == literal {
                (literal, 0.)
            } else if forward != literal && backward == literal {
                (backward, -1.)
            } else {
                (forward, 1.)
            }
        };
        let numeric = || (eval(self).0 != 0. || (side != 0. && probe(side)), side);
        let Self::Op(op, lhs, rhs) = self else {
            return numeric();
        };
        if matches!(op.as_str(), "&&" | "||") {
            // Evaluate the entire predicate at one perturbed input per side.
            return probe_guard();
        }
        if !matches!(op.as_str(), "<" | "<=" | ">" | ">=" | "==" | "!=") {
            return numeric();
        }
        let (a, da) = eval(lhs);
        let (b, db) = eval(rhs);
        let literal = compare(op, a, b);
        if a != b {
            return (literal, side);
        }
        if da == db {
            // First-order data cannot distinguish x*x from zero at x=0.
            return probe_guard();
        }
        if side != 0. {
            return (compare(op, side * da, side * db), side);
        }
        if matches!(op.as_str(), "==" | "!=") {
            return (!literal, 1.);
        }
        let forward = compare(op, da, db) == literal;
        (literal, if forward { 1. } else { -1. })
    }

    fn eval_side(
        &self,
        x: &[f64],
        time: f64,
        dt: f64,
        seed: &impl Fn(usize) -> f64,
        mode: EvalMode,
    ) -> (f64, f64) {
        let eval = |e: &Self| e.eval_side(x, time, dt, seed, mode);
        match self {
            Self::Number(v) => (*v, 0.),
            Self::Table(table, input) => {
                let (u, du) = eval(input);
                let (y, slope) = table.eval(u);
                (y, slope * du)
            }
            Self::Time => mode.input(time, dt),
            Self::Input(i) => mode.input(x[*i], seed(*i)),
            Self::Neg(a) => {
                let (v, d) = eval(a);
                (-v, -d)
            }
            Self::Op(op, a, b) => {
                let (a, da) = eval(a);
                let (b, db) = eval(b);
                match op.as_str() {
                    "+" => (a + b, da + db),
                    "-" => (a - b, da - db),
                    "*" => (a * b, da * b + a * db),
                    "/" => (a / b, (da - (a / b) * db) / b),
                    "^" | "**" => {
                        let v = a.powf(b);
                        (
                            v,
                            if da == 0. || b == 0. {
                                0.
                            } else {
                                b * a.powf(b - 1.) * da
                            } + if db == 0. || (a == 0. && b > 0.) {
                                // 0^b is constant in b throughout b > 0.
                                0.
                            } else {
                                v * a.ln() * db
                            },
                        )
                    }
                    "&&" => (f64::from(a != 0. && b != 0.), 0.),
                    "||" => (f64::from(a != 0. || b != 0.), 0.),
                    "<" | ">" | "<=" | ">=" | "==" | "!=" => (f64::from(compare(op, a, b)), 0.),
                    _ => unreachable!(),
                }
            }
            Self::Call(name, args) if name == "if" => {
                let (selected, branch) = match mode {
                    EvalMode::Literal | EvalMode::Probe(_) => (eval(&args[0]).0 != 0., mode),
                    EvalMode::Derivative(direction) => {
                        let (selected, side) = args[0].guard(x, time, dt, seed, direction);
                        (selected, EvalMode::Derivative(side))
                    }
                };
                let arm = |test| &args[if test { 1 } else { 2 }];
                let result = arm(selected).eval_side(x, time, dt, seed, branch);
                // A tie can select an arm that is undefined at the bias.
                // Fall back only when the literal predicate chose another arm.
                if matches!(mode, EvalMode::Derivative(_))
                    && (!result.0.is_finite() || !result.1.is_finite())
                    && selected != (args[0].value(x, time) != 0.)
                {
                    return eval(arm(!selected));
                }
                result
            }
            Self::Call(name, args) => {
                let (a, d) = eval(&args[0]);
                match name.as_str() {
                    "gauss" | "agauss" => {
                        let (variation, dv) = eval(&args[1]);
                        let (sigma, ds) = eval(&args[2]);
                        if sigma <= 0. || variation <= 0. {
                            return (a, d);
                        }
                        // The draw is fixed at parse time. Only the relative
                        // spread in gauss scales with the nominal value.
                        let draw = eval(&args[3]).0;
                        let (scale, dscale) = if name == "gauss" { (a, d) } else { (1., 0.) };
                        let spread = scale * variation / sigma;
                        let dspread = (dscale * variation + scale * dv - spread * ds) / sigma;
                        (a + spread * draw, d + dspread * draw)
                    }
                    "max" | "min" => {
                        let b = eval(&args[1]);
                        if let (true, EvalMode::Derivative(side)) = (b.0 == a, mode) {
                            let delta = side * (b.1 - d);
                            if (name == "max" && delta > 0.) || (name == "min" && delta < 0.) {
                                return (a, b.1);
                            }
                        }
                        if b.0.is_nan() || (name == "max" && b.0 > a) || (name == "min" && b.0 < a)
                        {
                            b
                        } else {
                            (a, d)
                        }
                    }
                    "abs" => (a.abs(), d * a.signum()),
                    "int" => (a.trunc(), 0.),
                    "floor" => (a.floor(), 0.),
                    "ceil" => (a.ceil(), 0.),
                    "sqrt" => (a.sqrt(), if d == 0. { 0. } else { d / (2. * a.sqrt()) }),
                    "exp" => (a.exp(), a.exp() * d),
                    "ln" | "log" => (a.ln(), d / a),
                    "sin" => (a.sin(), a.cos() * d),
                    "cos" => (a.cos(), -a.sin() * d),
                    "tanh" => {
                        let v = a.tanh();
                        (v, (1. - v * v) * d)
                    }
                    _ => unreachable!(),
                }
            }
            _ => unreachable!("unbound expression"),
        }
    }
}

fn compare(op: &str, a: f64, b: f64) -> bool {
    match op {
        "<" => a < b,
        ">" => a > b,
        "<=" => a <= b,
        ">=" => a >= b,
        "==" => a == b,
        "!=" => a != b,
        _ => unreachable!(),
    }
}

struct Parser<'a> {
    rest: &'a str,
    seed: Option<DrawKey<'a>>,
    number: NumberParser,
    draw: u64,
}
impl Parser<'_> {
    fn eat(&mut self, token: &str) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(rest) = self.rest.strip_prefix(token) {
            self.rest = rest;
            true
        } else {
            false
        }
    }
    fn expression(&mut self, prec: u8) -> Result<Expr> {
        self.rest = self.rest.trim_start();
        let mut a = if self.eat("-") {
            Expr::Neg(Box::new(self.expression(6)?))
        } else if self.eat("+") {
            self.expression(6)?
        } else if self.eat("(") {
            let a = self.expression(0)?;
            if !self.eat(")") {
                return Err("missing )".into());
            }
            a
        } else if self.eat("{") {
            let a = self.expression(0)?;
            if !self.eat("}") {
                return Err("missing }".into());
            }
            a
        } else {
            self.atom()?
        };
        loop {
            self.rest = self.rest.trim_start();
            let Some((op, p)) = [
                ("**", 7),
                ("^", 7),
                ("*", 5),
                ("/", 5),
                ("+", 4),
                ("-", 4),
                ("==", 3),
                ("!=", 3),
                ("<=", 3),
                (">=", 3),
                ("<", 3),
                (">", 3),
                ("&&", 2),
                ("||", 1),
            ]
            .into_iter()
            .find(|(op, _)| self.rest.starts_with(op)) else {
                break;
            };
            if p < prec {
                break;
            }
            self.rest = &self.rest[op.len()..];
            let b = self.expression(if matches!(op, "^" | "**") { p } else { p + 1 })?;
            a = Expr::Op(op.into(), Box::new(a), Box::new(b));
        }
        if prec == 0 && self.eat("?") {
            let yes = self.expression(0)?;
            if !self.eat(":") {
                return Err("missing : in conditional".into());
            }
            let no = self.expression(0)?;
            return Ok(Expr::Call("if".into(), vec![a, yes, no]));
        }
        Ok(a)
    }
    fn atom(&mut self) -> Result<Expr> {
        let s = self.rest;
        if s.starts_with(|c: char| c.is_ascii_digit() || c == '.') {
            let n = numeric_token_len(s);
            self.rest = &s[n..];
            return Ok(Expr::Number((self.number)(&s[..n])?));
        }
        let n = s
            .bytes()
            .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
            .count();
        if n == 0 {
            return Err(format!("expected expression near {s:?}").into());
        }
        let name = s[..n].to_ascii_lowercase();
        self.rest = &s[n..];
        if !self.eat("(") {
            return Ok(if name == "time" {
                Expr::Time
            } else {
                Expr::Name(name)
            });
        }
        if name == "v" || name == "i" {
            let (raw, rest) = self
                .rest
                .split_once(')')
                .ok_or("unterminated probe expression")?;
            self.rest = rest;
            let names: Vec<_> = raw
                .split(',')
                .map(|s| s.trim().to_ascii_lowercase())
                .collect();
            if names
                .iter()
                .any(|s| s.is_empty() || s.contains(char::is_whitespace))
            {
                return Err("invalid probe".into());
            }
            return match (name.as_str(), names.as_slice()) {
                ("v", [p]) => Ok(Expr::Voltage(p.clone(), "0".into())),
                ("v", [p, n]) => Ok(Expr::Voltage(p.clone(), n.clone())),
                ("i", [i]) => Ok(Expr::Current(i.clone())),
                _ => Err("invalid probe expression".into()),
            };
        }
        let mut args = vec![self.expression(0)?];
        while self.eat(",") {
            args.push(self.expression(0)?);
        }
        if !self.eat(")")
            || !matches!(
                (name.as_str(), args.len()),
                ("if" | "agauss" | "gauss", 3)
                    | ("max" | "min" | "pow", 2)
                    | (
                        "sqrt"
                            | "int"
                            | "floor"
                            | "ceil"
                            | "exp"
                            | "abs"
                            | "ln"
                            | "log"
                            | "sin"
                            | "cos"
                            | "tanh",
                        1
                    )
            )
        {
            return Err(format!("invalid function {name} or argument count").into());
        }
        if matches!(name.as_str(), "gauss" | "agauss") {
            let seed = self
                .seed
                .ok_or("statistical draws require a parameter expression")?;
            args.push(Expr::Number(seed.gaussian(self.draw)));
            self.draw += 1;
        }
        if name == "pow" {
            let exponent = args.pop().unwrap();
            return Ok(Expr::Op(
                "^".into(),
                Box::new(args.pop().unwrap()),
                Box::new(exponent),
            ));
        }
        Ok(Expr::Call(name, args))
    }
}

#[test]
fn gaussian_draws_differentiate_all_three_arguments() {
    for (name, value, gradient) in [
        ("gauss", 4.5, [0.75, -0.75, 0.375]),
        ("agauss", 5.75, [1., -0.125, 0.0625]),
    ] {
        // The parser appends the fixed draw as the fourth argument.
        let expr = Expr::Call(
            name.into(),
            vec![
                Expr::Input(0),
                Expr::Input(1),
                Expr::Input(2),
                Expr::Number(-0.5),
            ],
        );
        for (col, derivative) in gradient.into_iter().enumerate() {
            assert_eq!(expr.eval(&[6., 2., 4.], 0., col), (value, derivative));
        }
        for inputs in [[6., 0., 4.], [6., 2., -1.]] {
            assert_eq!(expr.eval_path(&inputs, 0., 0., &|_| 2.), (6., 2.));
        }
    }
}

#[test]
fn zero_base_has_zero_exponent_derivative_for_positive_exponents() -> Result<()> {
    for formula in ["pow(0,v(in))", "0^v(in)", "0**v(in)"] {
        let mut expr = Expr::parse(formula)?;
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        assert_eq!(expr.eval(&[0.5], 0., 0), (0., 0.));
    }
    // The base contribution still matters if both operands vary.
    let expr = Expr::parse("time^(1+time)")?;
    assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (0., 1.));
    Ok(())
}

#[test]
fn extrema_propagate_domain_errors_in_either_operand() -> Result<()> {
    for func in ["min", "max"] {
        for operands in ["sqrt(-1),2", "2,sqrt(-1)", "1,0/0", "0/0,1"] {
            let expr = Expr::parse(&format!("{func}({operands})"))?;
            assert!(expr.eval(&[], 0., 0).0.is_nan(), "{func}({operands})");
            assert!(expr.constant_value().is_err());
        }
    }
    Ok(())
}

#[test]
fn nested_equal_slope_ties_probe_only_the_guard() -> Result<()> {
    for op in [">", "<=", "<", ">=", "==", "!="] {
        let selected = compare(op, 1., 0.);
        let arms = if selected {
            "time+time*time : 0"
        } else {
            "0 : time+time*time"
        };
        let formula = format!("time<=0 ? (time*time{op}0 ? {arms}) : time");
        let expr = Expr::parse(&formula)?;
        assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (0., 1.), "{formula}");
    }
    Ok(())
}

#[test]
fn equality_fallback_checks_the_value_even_when_the_slope_is_finite() -> Result<()> {
    // sqrt(-1) has a nonfinite value but a zero derivative with respect to time.
    let expr = Expr::parse("time==0 ? 1+2*time : sqrt(-1)")?;
    assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (1., 2.));
    // Away from a tie the invalid arm is genuinely active.
    assert!(expr.eval_path(&[], 1., 1., &|_| 0.).0.is_nan());
    Ok(())
}

#[test]
fn equality_ties_choose_the_branch_away_from_the_boundary() -> Result<()> {
    for formula in [
        "time==0 ? 0 : max(0,time)",
        "time!=0 ? max(0,time) : 0",
        "time<=0 ? (time!=0 ? min(0,time) : 0) : time",
    ] {
        let expr = Expr::parse(formula)?;
        assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (0., 1.), "{formula}");
    }
    Ok(())
}

#[test]
fn comparisons_share_precedence_and_associate_left() -> Result<()> {
    // Each row distinguishes the two groupings for both equality operators.
    for (rel, right, equal, grouped) in [
        (">", "0.5", 0., 1.),
        (">=", "1", 0., 1.),
        ("<", "0.5", 1., 0.),
        ("<=", "0", 1., 0.),
    ] {
        for (op, left, inner) in [("==", equal, grouped), ("!=", 1. - equal, 1. - grouped)] {
            for (expr, expected) in [
                (format!("1{op}2{rel}{right}"), left),
                (format!("(1{op}2){rel}{right}"), left),
                (format!("1{op}(2{rel}{right})"), inner),
            ] {
                assert_eq!(Expr::parse(&expr)?.constant_value()?, expected, "{expr}");
            }
        }
    }
    for (expr, expected) in [
        ("2+3*4==14", 1.),
        ("3>4==0", 1.),
        ("1||0&&0", 1.),
        ("0&&2<3 ? 4 : 5", 5.),
        ("-2^2", -4.),
        ("+2**-2", 0.25),
        ("2^-2^2", 0.0625),
        ("2**3^2", 512.),
    ] {
        assert_eq!(Expr::parse(expr)?.constant_value()?, expected, "{expr}");
    }
    Ok(())
}
