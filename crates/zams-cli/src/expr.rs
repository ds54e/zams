//! SPICE scalar expressions shared by elaboration and behavioral sources.
mod bounds;
pub(crate) mod knots;
use crate::{front::DrawKey, Result};
pub(crate) use bounds::Bounds;

pub fn scalar(s: &str) -> Result<f64> {
    let x = if let Ok(x) = s.parse::<f64>() {
        x
    } else {
        let (number, power) =
            engineering_literal(s).ok_or_else(|| format!("invalid scalar {s}"))?;
        scale_decimal(number, power)?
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
pub(super) fn decimal_bindings(mut rest: &str) -> String {
    use std::fmt::Write;
    let mut out = String::with_capacity(rest.len());
    while let Some(ch) = rest.chars().next() {
        if ch.is_ascii_digit() || ch == '.' {
            let (token, tail) = rest.split_at(numeric_token_len(rest));
            let value = engineering_literal(token)
                .and_then(|(number, power)| scale_decimal(number, power).ok());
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

fn engineering_literal(s: &str) -> Option<(&str, i32)> {
    let i = s.trim_end_matches(|c: char| c.is_ascii_alphabetic()).len();
    let suffix = s[i..].to_ascii_lowercase();
    let power = if suffix.starts_with("meg") {
        6
    } else {
        match suffix.as_bytes().first() {
            Some(b't') => 12,
            Some(b'g') => 9,
            Some(b'k') => 3,
            Some(b'm') => -3,
            Some(b'u') => -6,
            Some(b'n') => -9,
            Some(b'p') => -12,
            Some(b'f') => -15,
            _ => return None,
        }
    };
    Some((&s[..i], power))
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
impl Expr {
    pub fn parse(s: &str) -> Result<Self> {
        Self::parse_with_seed(s, None)
    }
    pub fn parse_with_seed(s: &str, seed: Option<DrawKey>) -> Result<Self> {
        let s = s.trim();
        let s = s
            .strip_prefix('\'')
            .and_then(|s| s.strip_suffix('\''))
            .unwrap_or(s);
        let mut p = Parser {
            rest: s.trim(),
            seed,
            draw: 0,
        };
        let e = p.expression(0)?;
        if !p.rest.trim().is_empty() {
            return Err(format!("unexpected expression suffix {:?}", p.rest).into());
        }
        Ok(e)
    }
    pub fn constant_value(&self) -> Result<f64> {
        if !self.is_constant() {
            return Err("mixed-language .if requires a constant condition".into());
        }
        let value = self.eval(&[], 0., usize::MAX).0;
        value
            .is_finite()
            .then_some(value)
            .ok_or_else(|| "non-finite constant condition".into())
    }

    fn is_constant(&self) -> bool {
        match self {
            Self::Number(_) => true,
            Self::Neg(x) | Self::Table(_, x) => x.is_constant(),
            Self::Op(_, x, y) => x.is_constant() && y.is_constant(),
            Self::Call(_, args) => args.iter().all(Self::is_constant),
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
        if self.is_constant() {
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
    // Evaluate the value and one column of its exact Jacobian (forward mode).
    pub fn eval(&self, x: &[f64], time: f64, col: usize) -> (f64, f64) {
        self.eval_path(x, time, 0., &|i| f64::from(i == col))
    }

    pub fn eval_path(
        &self,
        x: &[f64],
        time: f64,
        dt: f64,
        seed: &impl Fn(usize) -> f64,
    ) -> (f64, f64) {
        match self {
            Self::Number(v) => (*v, 0.),
            Self::Table(table, input) => {
                let (u, du) = input.eval_path(x, time, dt, seed);
                let (y, slope) = table.eval(u);
                (y, slope * du)
            }
            Self::Time => (time, dt),
            Self::Input(i) => (x[*i], seed(*i)),
            Self::Neg(a) => {
                let (v, d) = a.eval_path(x, time, dt, seed);
                (-v, -d)
            }
            Self::Op(op, a, b) => {
                let (a, da) = a.eval_path(x, time, dt, seed);
                let (b, db) = b.eval_path(x, time, dt, seed);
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
                            } + if db == 0. { 0. } else { v * a.ln() * db },
                        )
                    }
                    "&&" => (f64::from(a != 0. && b != 0.), 0.),
                    "||" => (f64::from(a != 0. || b != 0.), 0.),
                    "==" => (f64::from(a == b), 0.),
                    "!=" => (f64::from(a != b), 0.),
                    "<" => (f64::from(a < b), 0.),
                    ">" => (f64::from(a > b), 0.),
                    "<=" => (f64::from(a <= b), 0.),
                    ">=" => (f64::from(a >= b), 0.),
                    _ => unreachable!(),
                }
            }
            Self::Call(name, args) => {
                let (a, d) = args[0].eval_path(x, time, dt, seed);
                match name.as_str() {
                    "if" => args[if a != 0. { 1 } else { 2 }].eval_path(x, time, dt, seed),
                    "gauss" | "agauss" => {
                        let variation = args[1].eval_path(x, time, dt, seed).0;
                        let sigma = args[2].eval_path(x, time, dt, seed).0;
                        let draw = args[3].eval_path(x, time, dt, seed).0;
                        let scale = if name == "gauss" { a } else { 1. };
                        let v = if sigma <= 0. || variation <= 0. {
                            a
                        } else {
                            a + scale * variation / sigma * draw
                        };
                        (v, 0.)
                    }
                    "max" | "min" => {
                        let b = args[1].eval_path(x, time, dt, seed);
                        if (name == "max" && b.0 > a) || (name == "min" && b.0 < a) {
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
struct Parser<'a> {
    rest: &'a str,
    seed: Option<DrawKey<'a>>,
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
            return Ok(Expr::Number(scalar(&s[..n])?));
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
