//! SPICE scalar expressions shared by elaboration and behavioral sources.
mod bounds;
pub(crate) mod knots;
use crate::{front::DrawKey, Result};
pub(crate) use bounds::Bounds;
use zams_cli::numeric::{parse_scale, ParsedScale, UNITS};

pub(super) type NumberParser = fn(&str) -> Result<f64>;

pub fn scalar(s: &str) -> Result<f64> {
    let x = if let Ok(x) = s.parse::<f64>() {
        x
    } else {
        let (number, power, multiplier) = parse_scale(s)
            .and_then(ParsedScale::unambiguous)
            .map_err(|reason| format!("invalid scalar {s}: {reason}"))?;
        engineering_literal(s, number, power, multiplier)
            .ok_or_else(|| format!("invalid scalar {s}"))?
    };
    x.is_finite()
        .then_some(x)
        .ok_or_else(|| format!("non-finite scalar {s}").into())
}

/// Measurement operands may carry an explicit unit with or without a scale.
/// Check the entire suffix here. The general SPICE reader ignores arbitrary
/// letters after a scale, which can silently turn a typo into a different bound.
pub(super) fn measurement_scalar(s: &str) -> Result<f64> {
    let number = match parse_scale(s)
        .map_err(|reason| format!("invalid measurement scalar {s}: {reason}"))?
    {
        ParsedScale::AmbiguousA(number) => return scalar(number),
        ParsedScale::Scaled(number, ..) => number,
    };
    if number.len() == s.len() {
        return scalar(s);
    }
    let suffix = s[number.len()..].to_ascii_lowercase();
    if UNITS.contains(&suffix.as_str()) {
        return scalar(number);
    }
    // A mil is already a length, not a prefix for another unit.
    if matches!(suffix.as_str(), "mil" | "mils") {
        return scalar(s);
    }
    // Delegate scale factors and decimal rounding to the SPICE parser.
    // A lone F means femto, while the F in pF denotes farads.
    let tail = suffix.strip_prefix("meg").unwrap_or(&suffix[1..]);
    if !matches!(tail, "" | "f") && !UNITS.contains(&tail) {
        return Err(format!("invalid measurement suffix in {s}").into());
    }
    scalar(s)
}

#[test]
fn standalone_a_depends_on_the_numeric_context() -> Result<()> {
    for literal in ["1000a", "1A", "1E-3A", ".5a"] {
        for error in [
            scalar(literal).unwrap_err(),
            Expr::parse(literal).unwrap_err(),
            normalize_literals(literal, true).unwrap_err(),
            decimal_bindings(&format!("x={{2+{literal}}}")).unwrap_err(),
        ] {
            let message = error.to_string();
            for hint in [literal, "ambiguous", "1e-18 (atto)", "1amp (ampere)"] {
                assert!(message.contains(hint), "{message}");
            }
        }
    }
    assert_eq!(measurement_scalar("1000a")?, 1000.);
    assert_eq!(measurement_scalar("1E-3A")?, 0.001);
    assert_eq!(crate::spectre::number("1000a")?, 1e-15);
    assert_eq!(crate::spectre::number("1A")?, 1.);
    for (literal, value) in [("1amp", 1.), ("1mA", 0.001), ("1e-18", 1e-18)] {
        assert_eq!(scalar(literal)?, value);
        assert_eq!(measurement_scalar(literal)?, value);
        assert_eq!(Expr::parse(literal)?.constant_value()?, value);
    }
    Ok(())
}

#[test]
fn measurement_mil_is_a_standalone_unit() -> Result<()> {
    for literal in ["1mil", "1MiLs", "0.1e1MIL"] {
        assert_eq!(measurement_scalar(literal)?, 25.4e-6);
    }
    for literal in ["1milV", "1milHz", "1MILF", "1milsec", "1milohms"] {
        assert!(measurement_scalar(literal).is_err(), "{literal}");
    }
    Ok(())
}

#[test]
fn measurement_units_preserve_spice_scale_and_decimal_rounding() -> Result<()> {
    for (s, value) in [
        ("1E-3A", 1e-3),
        ("3nSec", 3e-9),
        ("3000PS", 3e-9),
        ("1MHz", 1e-3),
        ("1MeGHz", 1e6),
        ("1MIL", 25.4e-6),
        ("1F", 1e-15),
        ("1pF", 1e-12),
    ] {
        assert_eq!(measurement_scalar(s)?, value, "{s}");
    }
    for s in ["1e+", "1e999V", "1.2.3ns", "1Megjunk", "1kHz2"] {
        assert!(measurement_scalar(s).is_err(), "{s}");
    }
    Ok(())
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
    // Only a sign directly after the mantissa's exponent marker belongs
    // to this token. A unit ending in E (e.g. ampere) can precede an operator.
    let mantissa = s
        .bytes()
        .take_while(|b| b.is_ascii_digit() || *b == b'.')
        .count();
    let mut end = mantissa;
    if matches!(s.as_bytes().get(end), Some(b'e' | b'E')) {
        end += 1;
        end += usize::from(matches!(s.as_bytes().get(end), Some(b'+' | b'-')));
    }
    end + s[end..]
        .bytes()
        .take_while(|b| b.is_ascii_alphanumeric() || *b == b'.')
        .count()
}

// Normalize only numeric tokens in parameter declarations and sweep axes.
// Names containing digits and the surrounding expression syntax stay intact.
pub(super) fn decimal_bindings(rest: &str) -> Result<String> {
    normalize_literals(rest, false)
}

// Probe arguments are node or branch names, even when they look like quantities.
fn identifier_or_probe_len(s: &str) -> usize {
    let n = s
        .bytes()
        .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
        .count();
    let tail = s[n..].trim_start_matches([' ', '\t']);
    const PROBES: &[&str] = &[
        "v", "i", "vr", "vi", "vm", "vp", "vdb", "vph", "ir", "ii", "im", "ip", "idb", "iph",
    ];
    if !tail.starts_with('(') || !PROBES.iter().any(|name| s[..n].eq_ignore_ascii_case(name)) {
        return n;
    }
    let mut depth = 0;
    for (i, byte) in tail.bytes().enumerate() {
        match byte {
            b'(' => depth += 1,
            b')' if depth == 1 => return s.len() - tail.len() + i + 1,
            b')' => depth -= 1,
            _ => (),
        }
    }
    n
}

// Search expression operands without mistaking units, function names,
// option keys or the nodes in V(...) and I(...) for parameters.
pub(super) fn references_name(mut rest: &str, name: &str) -> bool {
    while let Some(ch) = rest.chars().next() {
        let n = if ch.is_ascii_digit() || ch == '.' {
            numeric_token_len(rest)
        } else if ch.is_ascii_alphabetic() || ch == '_' {
            let n = identifier_or_probe_len(rest);
            let tail = rest[n..].trim_start();
            if rest[..n].eq_ignore_ascii_case(name)
                && !tail.starts_with('(')
                && (!tail.starts_with('=') || tail.starts_with("=="))
            {
                return true;
            }
            n
        } else {
            ch.len_utf8()
        };
        rest = &rest[n..];
    }
    false
}

pub(super) fn normalize_literals(mut rest: &str, preserve_scales: bool) -> Result<String> {
    use std::fmt::Write;
    let mut out = String::with_capacity(rest.len());
    while let Some(ch) = rest.chars().next() {
        if ch.is_ascii_digit() || ch == '.' {
            let (token, tail) = rest.split_at(numeric_token_len(rest));
            // Leave malformed tokens intact for the selected card's located
            // diagnostic. Never normalize a valid prefix of a bad literal.
            if let Ok(parsed) = parse_scale(token) {
                let (number, power, multiplier) = parsed
                    .unambiguous()
                    .map_err(|reason| format!("invalid scalar {token}: {reason}"))?;
                if preserve_scales && multiplier == 1 {
                    // Raw stamps and PWL knots rely on native scale rounding.
                    // Drop only the unit letters following the scale.
                    let prefix = match power {
                        0 => 0,
                        6 => 3, // meg
                        _ => 1,
                    };
                    out.push_str(&token[..number.len() + prefix]);
                    rest = tail;
                    continue;
                }
                if token != number {
                    if let Some(value) = engineering_literal(token, number, power, multiplier) {
                        write!(out, "{value:e}").unwrap();
                        rest = tail;
                        continue;
                    }
                }
            }
            out.push_str(token);
            rest = tail;
        } else {
            let n = if ch.is_ascii_alphabetic() || ch == '_' {
                identifier_or_probe_len(rest)
            } else if ch == '"' {
                rest[1..].find('"').map_or(rest.len(), |i| i + 2)
            } else {
                ch.len_utf8()
            };
            out.push_str(&rest[..n]);
            rest = &rest[n..];
        }
    }
    Ok(out)
}

#[test]
fn normalize_literals_preserves_probe_names_and_scales_surrounding_values() -> Result<()> {
    for (input, expected) in [
        (".ic V(a)=0 V(3V)=1.2V", ".ic V(a)=0 V(3V)=1.2"),
        (".nodeset V (3V)=1V", ".nodeset V (3V)=1"),
        ("V=V(3V)+100mV", "V=V(3V)+100m"),
        ("V=V(3V,1V)", "V=V(3V,1V)"),
        ("R={V(3V)*10kohm}", "R={V(3V)*10k}"),
        ("C={max(V(3V),2V)*1pF}", "C={max(V(3V),2)*1p}"),
        ("I=IdB\t(x(3V).1A)+2mA", "I=IdB\t(x(3V).1A)+2m"),
    ] {
        assert_eq!(normalize_literals(input, true)?, expected, "{input}");
    }
    assert_eq!(decimal_bindings("x=V(3V)+100mV")?, "x=V(3V)+1e-1");
    Ok(())
}

#[test]
fn spice_literals_round_once_for_every_scale() -> Result<()> {
    for (literal, expected) in [
        ("1T", 1e12_f64),
        ("1g", 1e9),
        ("1meg", 1e6),
        ("1MeGOhm", 1e6),
        ("10kohm", 1e4),
        ("3.3V", 3.3),
        ("1M", 1e-3),
        ("1m", 1e-3),
        ("3MIL", 76.2e-6),
        ("1.5uF", 1.5e-6),
        ("20ns", 20e-9),
        ("3000pS", 3e-9),
        ("1F", 1e-15),
        ("2.5E+3mV", 2.5),
        (".3e-2MEG", 3e3),
        ("3.e-3k", 3.),
        ("-3.1e+2MiLs", -0.007874),
        ("+1.0000000000000002e-3k", 1.0000000000000002),
        ("-0e+2m", -0.0),
        ("-0mil", -0.0),
        ("1e-325T", 1e-313),
    ] {
        for text in [
            literal.to_ascii_lowercase(),
            literal.to_ascii_uppercase(),
            literal.to_owned(),
        ] {
            assert_eq!(scalar(&text)?.to_bits(), expected.to_bits(), "{text}");
            assert_eq!(
                Expr::parse(&text)?.constant_value()?.to_bits(),
                expected.to_bits(),
                "{text}"
            );
        }
    }
    assert_eq!(Expr::parse("1ampere+2e-3k-1V")?.constant_value()?, 2.);
    assert_eq!(decimal_bindings("x={1ampere+2e-3k-1V}")?, "x={1e0+2e0-1e0}");
    Ok(())
}

#[test]
fn malformed_literals_are_never_partially_scaled() {
    for literal in [
        "1e", "1E+", ".2e-", "2.e+k", "1eV", "1ee2", "1e+ms", "1e--2",
    ] {
        for error in [
            scalar(literal).unwrap_err(),
            Expr::parse(literal).unwrap_err(),
            measurement_scalar(literal).unwrap_err(),
        ] {
            assert!(error.to_string().contains("exponent"), "{literal}: {error}");
        }
    }
    for literal in [
        ".", ".e2", "1.2.3m", "1e2e3", "2k3", "2m.3", "2xyz", "2µ", "1e-3k2",
    ] {
        assert!(scalar(literal).is_err(), "{literal}");
        assert!(Expr::parse(literal).is_err(), "{literal}");
        assert_eq!(decimal_bindings(literal).unwrap(), literal);
    }
}

#[cfg(test)]
#[test]
fn engineering_literals_scale_before_rounding_and_reject_nonfinite_results() {
    assert_eq!(
        decimal_bindings("ref3ns={1.8mV+3000ps}+3ns").unwrap(),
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

fn engineering_literal(s: &str, number: &str, power: i64, multiplier: u16) -> Option<f64> {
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
    assert_eq!(decimal_bindings("a1mil={1MIL}")?, "a1mil={2.54e-5}");
    assert!(crate::spectre::number("1mil").is_err());
    Ok(())
}

#[derive(Clone, Debug, PartialEq)]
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
    // Select guards at the bias, retaining any supplied derivative seed.
    Literal,
    // Zero lets the first tied guard choose the direction.
    Derivative(f64),
    // Inside a checked, nonliteral arm, only the chosen direction is active.
    // A singularity must fall back at the enclosing tie, not at a nested guard.
    Selected(f64),
    Probe(f64),
}

impl EvalMode {
    fn direction(self) -> Option<f64> {
        match self {
            Self::Derivative(side) | Self::Selected(side) => Some(side),
            Self::Literal | Self::Probe(_) => None,
        }
    }

    fn input(self, value: f64, slope: f64) -> (f64, f64) {
        match self {
            Self::Literal | Self::Derivative(_) | Self::Selected(_) => (value, slope),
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
        let (e, _) = p.complete_expression(MAX_EXPR_DEPTH)?;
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
        self.eval_side(x, time, 0., &|_| 0., EvalMode::Literal)
            .map_or(f64::NAN, |(value, _)| value)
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
            .unwrap_or((f64::NAN, f64::NAN))
    }

    // A discontinuous operand can jump across a comparison threshold even
    // when its value at the bias is well away from that threshold.
    fn is_continuous_expr(&self) -> bool {
        match self {
            Self::Neg(x) | Self::Table(_, x) => x.is_continuous_expr(),
            Self::Op(op, a, b) => {
                !is_comparison(op)
                    && !matches!(op.as_str(), "&&" | "||")
                    && a.is_continuous_expr()
                    && b.is_continuous_expr()
            }
            Self::Call(name, args) => {
                !matches!(name.as_str(), "if" | "floor" | "ceil" | "int")
                    && args.iter().all(Self::is_continuous_expr)
            }
            _ => true,
        }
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
        literal: bool,
    ) -> (bool, f64) {
        let eval = |e: &Self| e.eval_side(x, time, dt, seed, EvalMode::Derivative(side));
        let probe = |direction| {
            self.eval_side(x, time, dt, seed, EvalMode::Probe(direction))
                .map_or(literal, |(v, _)| v != 0.)
        };
        // Probe only the predicate. Differentiate the chosen arm at the bias.
        let probe_guard = || {
            if side != 0. {
                return (probe(side), side);
            }
            let (forward, backward) = (probe(1.), probe(-1.));
            if forward == backward && forward == literal {
                (literal, 0.)
            } else if forward != literal && backward == literal {
                (backward, -1.)
            } else {
                (forward, 1.)
            }
        };
        let numeric = || {
            let active = eval(self).map_or(literal, |(v, _)| v != 0.);
            (active || (side != 0. && probe(side)), side)
        };
        let Self::Op(op, lhs, rhs) = self else {
            return numeric();
        };
        if matches!(op.as_str(), "&&" | "||") {
            // Evaluate the entire predicate at one perturbed input per side.
            return probe_guard();
        }
        if !is_comparison(op) {
            return numeric();
        }
        let (Some((a, da)), Some((b, db))) = (eval(lhs), eval(rhs)) else {
            return (literal, side);
        };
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
    ) -> Option<(f64, f64)> {
        // Reject invalid operands before comparisons, extrema or powers can
        // turn a domain error into a finite result.
        let result = self
            .eval_node(x, time, dt, seed, mode)
            .filter(|(value, _)| value.is_finite());
        // A finite arm can make its enclosing operator singular. Retry at
        // that operator so siblings retain their directional derivatives.
        if matches!(mode, EvalMode::Derivative(_))
            && result.is_none_or(|(_, slope)| !slope.is_finite())
        {
            let literal = self.eval_side(x, time, dt, seed, EvalMode::Literal);
            if literal.is_some_and(|(_, slope)| slope.is_finite()) {
                return literal;
            }
        }
        result
    }

    fn eval_node(
        &self,
        x: &[f64],
        time: f64,
        dt: f64,
        seed: &impl Fn(usize) -> f64,
        mode: EvalMode,
    ) -> Option<(f64, f64)> {
        let eval = |e: &Self| e.eval_side(x, time, dt, seed, mode);
        Some(match self {
            Self::Number(v) => (*v, 0.),
            Self::Table(table, input) => {
                let (u, du) = eval(input)?;
                let (y, slope) = table.eval(u);
                (y, slope * du)
            }
            Self::Time => mode.input(time, dt),
            Self::Input(i) => mode.input(x[*i], seed(*i)),
            Self::Neg(a) => {
                let (v, d) = eval(a)?;
                (-v, -d)
            }
            Self::Op(op, a, b) => {
                // A finite probe can cross a nearby threshold in a compound
                // guard. Freeze non-tied comparisons only for continuous inputs.
                if matches!(mode, EvalMode::Probe(_))
                    && is_comparison(op)
                    && a.is_continuous_expr()
                    && b.is_continuous_expr()
                {
                    let (lhs, rhs) = (a.value(x, time), b.value(x, time));
                    if lhs.is_finite() && rhs.is_finite() && lhs != rhs {
                        return Some((f64::from(compare(op, lhs, rhs)), 0.));
                    }
                }
                let (a, da) = eval(a)?;
                if (op == "&&" && a == 0.) || (op == "||" && a != 0.) {
                    return Some((f64::from(a != 0.), 0.));
                }
                let (b, db) = eval(b)?;
                match op.as_str() {
                    "+" => (a + b, da + db),
                    "-" => (a - b, da - db),
                    "*" => (a * b, da * b + a * db),
                    "/" if b == 0. => return None,
                    "/" => (a / b, (da - (a / b) * db) / b),
                    "^" | "**" => {
                        if (a == 0. && b < 0.) || (a < 0. && b.fract() != 0.) {
                            return None;
                        }
                        let v = a.powf(b);
                        (
                            v,
                            if da == 0. || b == 0. {
                                0.
                            } else if a == 0. && b < 1. {
                                f64::NAN
                            } else {
                                b * a.powf(b - 1.) * da
                            } + if db == 0. || (a == 0. && b > 0.) {
                                // 0^b is constant in b throughout b > 0.
                                0.
                            } else if a <= 0. {
                                f64::NAN
                            } else {
                                v * a.ln() * db
                            },
                        )
                    }
                    "&&" | "||" => (f64::from(b != 0.), 0.),
                    "<" | ">" | "<=" | ">=" | "==" | "!=" => (f64::from(compare(op, a, b)), 0.),
                    _ => unreachable!(),
                }
            }
            Self::Call(name, args) if name == "if" => {
                let arm = |test| &args[if test { 1 } else { 2 }];
                let Some(direction) = mode.direction() else {
                    let condition = eval(&args[0])?.0;
                    return eval(arm(condition != 0.));
                };
                let choose = |test: &Self, direction| {
                    let condition = test.value(x, time);
                    if !condition.is_finite() {
                        return None;
                    }
                    let literal = condition != 0.;
                    let (selected, side) = test.guard(x, time, dt, seed, direction, literal);
                    Some((literal, selected, side))
                };
                let (literal, selected, side) = choose(&args[0], direction)?;
                if matches!(mode, EvalMode::Selected(_)) {
                    return eval(arm(selected));
                }
                if selected == literal {
                    return arm(selected).eval_side(x, time, dt, seed, EvalMode::Derivative(side));
                }
                // Validate the actual bias value before switching arms. The
                // other arm's nested guards must follow the same side as the
                // derivative, even when their literal denominators are zero.
                if !arm(literal).value(x, time).is_finite() {
                    return None;
                }
                let domain = arm(selected).bounds_with_guard(
                    &|i| Bounds::point(x[i]),
                    Bounds::point(time),
                    &|test| {
                        let (_, active, _) = choose(test, side)?;
                        Some(Bounds::point(f64::from(active)))
                    },
                );
                if domain.is_none() {
                    return eval(arm(literal));
                }
                return arm(selected).eval_side(x, time, dt, seed, EvalMode::Selected(side));
            }
            Self::Call(name, args) => {
                let (a, d) = eval(&args[0])?;
                match name.as_str() {
                    "gauss" | "agauss" => {
                        let (variation, dv) = eval(&args[1])?;
                        let (sigma, ds) = eval(&args[2])?;
                        if sigma <= 0. || variation <= 0. {
                            return Some((a, d));
                        }
                        // The draw is fixed at parse time. Only the relative
                        // spread in gauss scales with the nominal value.
                        let draw = eval(&args[3])?.0;
                        let (scale, dscale) = if name == "gauss" { (a, d) } else { (1., 0.) };
                        let spread = scale * variation / sigma;
                        let dspread = (dscale * variation + scale * dv - spread * ds) / sigma;
                        (a + spread * draw, d + dspread * draw)
                    }
                    "max" | "min" => {
                        let b = eval(&args[1])?;
                        if let (true, Some(side)) = (b.0 == a, mode.direction()) {
                            let delta = side * (b.1 - d);
                            if (name == "max" && delta > 0.) || (name == "min" && delta < 0.) {
                                return Some((a, b.1));
                            }
                        }
                        if (name == "max" && b.0 > a) || (name == "min" && b.0 < a) {
                            b
                        } else {
                            (a, d)
                        }
                    }
                    // At either signed zero the symmetric slope is zero. A
                    // tied guard can select a side of the input perturbation.
                    "abs" if a == 0. => (a.abs(), mode.direction().unwrap_or(0.) * d.abs()),
                    "abs" => (a.abs(), d * a.signum()),
                    "int" => (a.trunc(), 0.),
                    "floor" => (a.floor(), 0.),
                    "ceil" => (a.ceil(), 0.),
                    "sqrt" if a < 0. => return None,
                    "sqrt" => {
                        let v = a.sqrt();
                        let slope = if d == 0. {
                            0.
                        } else if v == 0. {
                            f64::NAN
                        } else {
                            d / (2. * v)
                        };
                        (v, slope)
                    }
                    "exp" => (a.exp(), a.exp() * d),
                    "ln" | "log" if a <= 0. => return None,
                    "ln" | "log" => (a.ln(), d / a),
                    "sin" => (a.sin(), a.cos() * d),
                    "cos" => (a.cos(), -a.sin() * d),
                    "tanh" => {
                        // tanh rounds to ±1 while its slope is still representable.
                        // Form the bounded factor before scaling the chain derivative.
                        let q = (-2. * a.abs()).exp();
                        let denom = 1. + q;
                        (a.tanh(), d * (4. * q / (denom * denom)).min(1.))
                    }
                    _ => unreachable!(),
                }
            }
            _ => unreachable!("unbound expression"),
        })
    }
}

fn is_comparison(op: &str) -> bool {
    matches!(op, "<" | "<=" | ">" | ">=" | "==" | "!=")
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

pub(super) const MAX_EXPR_DEPTH: usize = 128;

#[derive(Debug)]
pub(super) struct ExpressionTooDeep;

impl std::fmt::Display for ExpressionTooDeep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "expression depth exceeds limit of {MAX_EXPR_DEPTH}")
    }
}

impl std::error::Error for ExpressionTooDeep {}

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
    fn complete_expression(&mut self, remaining: usize) -> Result<(Expr, usize)> {
        let expr = self.expression(0, remaining)?;
        if !self.rest.trim().is_empty() {
            return Err(format!("unexpected expression suffix {:?}", self.rest).into());
        }
        Ok(expr)
    }
    // Bound parser recursion, including groups that leave no AST node. Return
    // tree height too, since left-associative operators grow it in a loop.
    fn expression(&mut self, prec: u8, remaining: usize) -> Result<(Expr, usize)> {
        let child = remaining.checked_sub(1).ok_or(ExpressionTooDeep)?;
        self.rest = self.rest.trim_start();
        let (mut a, mut height) = if self.eat("-") {
            let (arg, height) = self.expression(6, child)?;
            (Expr::Neg(Box::new(arg)), height + 1)
        } else if self.eat("+") {
            self.expression(6, child)?
        } else if self.eat("(") {
            let a = self.expression(0, child)?;
            if !self.eat(")") {
                return Err("missing )".into());
            }
            a
        } else if self.eat("{") {
            // SKY130 quotes the entire expression inside the braces. Limit
            // the same parser to that body, preserving depth and draw order.
            let a = if self.eat("\"") {
                let (body, suffix) = self.rest.split_once('"').ok_or("missing closing quote")?;
                self.rest = body;
                let expr = self.complete_expression(child)?;
                self.rest = suffix;
                expr
            } else {
                self.expression(0, child)?
            };
            if !self.eat("}") {
                return Err("missing }".into());
            }
            a
        } else {
            self.atom(child)?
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
            if height > child {
                return Err(ExpressionTooDeep.into());
            }
            let rhs_prec = if matches!(op, "^" | "**") { p } else { p + 1 };
            let (b, rhs_height) = self.expression(rhs_prec, child)?;
            height = 1 + height.max(rhs_height);
            a = Expr::Op(op.into(), Box::new(a), Box::new(b));
        }
        if prec == 0 && self.eat("?") {
            if height > child {
                return Err(ExpressionTooDeep.into());
            }
            let (yes, yes_height) = self.expression(0, child)?;
            if !self.eat(":") {
                return Err("missing : in conditional".into());
            }
            let (no, no_height) = self.expression(0, child)?;
            height = 1 + height.max(yes_height).max(no_height);
            a = Expr::Call("if".into(), vec![a, yes, no]);
        }
        Ok((a, height))
    }
    fn atom(&mut self, child: usize) -> Result<(Expr, usize)> {
        let s = self.rest;
        if s.starts_with(|c: char| c.is_ascii_digit() || c == '.') {
            let n = numeric_token_len(s);
            self.rest = &s[n..];
            return Ok((Expr::Number((self.number)(&s[..n])?), 1));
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
            let expr = if name == "time" {
                Expr::Time
            } else {
                Expr::Name(name)
            };
            return Ok((expr, 1));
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
            let probe = match (name.as_str(), names.as_slice()) {
                ("v", [p]) => Expr::Voltage(p.clone(), "0".into()),
                ("v", [p, n]) => Expr::Voltage(p.clone(), n.clone()),
                ("i", [i]) => Expr::Current(i.clone()),
                _ => return Err("invalid probe expression".into()),
            };
            return Ok((probe, 1));
        }
        let (first, mut height) = self.expression(0, child)?;
        let mut args = vec![first];
        while self.eat(",") {
            let (arg, arg_height) = self.expression(0, child)?;
            height = height.max(arg_height);
            args.push(arg);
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
            return Ok((
                Expr::Op(
                    "^".into(),
                    Box::new(args.pop().unwrap()),
                    Box::new(exponent),
                ),
                height + 1,
            ));
        }
        Ok((Expr::Call(name, args), height + 1))
    }
}

#[test]
fn quoted_braced_expression_keeps_precedence_and_draw_order() -> Result<()> {
    let expr = Expr::parse(r#"2 * { "1 + 3" } ^ 2"#)?;
    assert_eq!(expr.constant_value()?, 32.);
    let eval = |s| Expr::parse_with_seed(s, Some(DrawKey::default()))?.constant_value();
    assert_eq!(
        eval(r#"gauss(1,1,1) + {"agauss(2,1,1)"}"#)?,
        eval("gauss(1,1,1) + {agauss(2,1,1)}")?
    );
    Ok(())
}

#[test]
fn quoted_braced_expression_requires_one_complete_expression() {
    for invalid in [
        r#""1+2""#,
        r#"{""}"#,
        r#"{"1+2}"#,
        r#"{1+2"}"#,
        r#"{"1" + 2}"#,
        r#"{"1" "2"}"#,
        r#"{"1 2"}"#,
        r#"{"1 + {"2"}"}"#,
        r#"{"1+2""#,
    ] {
        assert!(Expr::parse(invalid).is_err(), "{invalid}");
    }
}

#[test]
fn expression_depth_covers_recursive_operands_and_tree_height() -> Result<()> {
    for (prefix, suffix) in [
        ("(", ")"),
        ("{", "}"),
        ("+", ""),
        ("-", ""),
        ("1^", ""),
        ("max(1,", ")"),
        ("1?", ":1"),
        ("1?1:", ""),
        ("", "+1"),
    ] {
        let nested = |n| format!("{}1{}", prefix.repeat(n), suffix.repeat(n));
        Expr::parse(&nested(MAX_EXPR_DEPTH - 1))?;
        let err = Expr::parse(&nested(MAX_EXPR_DEPTH)).unwrap_err();
        assert!(err.is::<ExpressionTooDeep>(), "{prefix}...{suffix}: {err}");
    }
    // A wide, balanced tree uses only a few levels of the budget.
    let mut balanced = "1".to_string();
    for _ in 0..9 {
        balanced = format!("({balanced}+{balanced})");
    }
    assert_eq!(Expr::parse(&balanced)?.constant_value()?, 512.);
    Ok(())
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
fn tanh_slope_survives_saturation_and_large_chain_derivatives() -> Result<()> {
    let expr = Expr::parse("tanh(time)")?;
    for a in [0_f64, -0., 1e-9, -1e-9, 0.5, 19., -19., 25., -50., 350.] {
        for d in [1., -3.5, f64::MAX, -0.] {
            let (value, slope) = expr.eval_path(&[], a, d, &|_| 0.);
            assert_eq!(value.to_bits(), a.tanh().to_bits());
            let expected = d / a.cosh() / a.cosh();
            if expected == 0. {
                assert_eq!(slope.to_bits(), expected.to_bits());
            } else {
                assert!((slope / expected - 1.).abs() < 2e-15, "{a} {d}: {slope}");
            }
        }
    }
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
fn nonfinite_outer_value_retries_even_with_a_finite_slope() -> Result<()> {
    let expr = Expr::parse("sqrt(time==0 ? 1+4*time : -1)")?;
    assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (1., 2.));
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

#[test]
fn abs_linearization_is_symmetric_at_both_signed_zeros() -> Result<()> {
    let expr = Expr::parse("abs(time)")?;
    for zero in [0., -0.] {
        for seed in [-2., 3.] {
            let (value, slope) = expr.eval_path(&[], zero, seed, &|_| 0.);
            assert_eq!(value.to_bits(), 0_f64.to_bits());
            assert_eq!(slope.to_bits(), 0_f64.to_bits());
        }
    }
    for x in [f64::MIN_POSITIVE, -f64::MIN_POSITIVE] {
        assert_eq!(expr.eval_path(&[], x, -2., &|_| 0.).1, -2. * x.signum());
    }
    Ok(())
}

#[test]
fn nested_guarded_quotients_follow_the_outer_direction() -> Result<()> {
    for law in [
        "x==0 ? 0 : x/(x==0 ? 0 : 1)",
        "x!=0 ? x/(x!=0 ? 1 : 0) : 0",
        "x==0 ? 0 : x/(x==0 ? 1/0 : 1)",
        "x==0 ? 0 : x/(x*x>0 ? 1 : 0)",
    ] {
        let mut expr = Expr::parse(law)?;
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        for x in [0., -2., 3.] {
            assert_eq!(expr.value(&[x], 0.), x, "{law} at {x}");
            let range = expr
                .bounds(&|_| Bounds::point(x), Bounds::point(0.))
                .unwrap();
            assert_eq!((range.lo, range.hi), (x, x), "{law} at {x}");
            assert_eq!(expr.eval(&[x], 0., 0), (x, 1.), "{law} at {x}");
            assert_eq!(
                expr.eval_path(&[x], 0., 0., &|_| -2.),
                (x, -2.),
                "{law} at {x}"
            );
        }
    }
    // The bias is the same for both paths, but their one-sided slopes differ.
    let expr = Expr::parse("time==0 ? 0 : time/(time>0 ? 2 : (time<0 ? 4 : 0))")?;
    assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (0., 0.5));
    assert_eq!(expr.eval_path(&[], 0., -1., &|_| 0.), (0., -0.25));
    Ok(())
}

#[test]
fn nested_guarded_quotients_reject_active_zero_denominators() -> Result<()> {
    // A singular directional arm at the tie retains the valid literal slope.
    let expr = Expr::parse("time==0 ? 2*time : time/(time==0 ? 1 : 0)")?;
    assert_eq!(expr.eval_path(&[], 0., 1., &|_| 0.), (0., 2.));
    for (law, x) in [
        ("x==0 ? 0 : x/(x==0 ? 1 : 0)", 2.),
        ("x==0 ? x/(x==0 ? 0 : 1) : x", 0.),
    ] {
        let mut expr = Expr::parse(law)?;
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        assert!(expr.value(&[x], 0.).is_nan(), "{law}");
        let (value, slope) = expr.eval(&[x], 0., 0);
        assert!(value.is_nan() && slope.is_nan(), "{law}");
        assert!(
            expr.bounds(&|_| Bounds::point(x), Bounds::point(0.))
                .is_none(),
            "{law}"
        );
    }
    Ok(())
}

#[test]
fn guarded_behavior_skips_singular_arms_at_a_tie() -> Result<()> {
    for law in [
        "x==0 ? 2*x : y/x",
        "x!=0 ? y/x : 2*x",
        "if(x==0, 2*x, y+log(x))",
        "x>=0 ? (x==0 ? 2*x : y*sqrt(-1)) : 1/x",
        "x==0 ? 2*x : y*pow(x,-1)",
    ] {
        let mut expr = Expr::parse(law)?;
        expr.bind(&mut |e| match e {
            Expr::Name(n) if n == "x" => Ok(Expr::Input(0)),
            Expr::Name(n) if n == "y" => Ok(Expr::Input(1)),
            _ => unreachable!(),
        })?;
        // A finite result alone would also pass if the evaluator tried the
        // singular arm and then retried with the literal arm.
        let seed = |i| {
            assert_eq!(i, 0, "read y in the inactive arm of {law}");
            1.
        };
        assert_eq!(expr.eval_path(&[0., 3.], 0., 0., &seed), (0., 2.), "{law}");
    }
    Ok(())
}

#[test]
fn invalid_active_arms_cannot_be_hidden_by_a_guard_or_operator() -> Result<()> {
    for bad in ["1/0", "log(0)", "sqrt(-1)", "pow(-2,0.5)", "pow(0,-1)"] {
        for formula in [
            format!("time==0 ? {bad} : time"),
            format!("time!=0 ? 1 : ({bad} > 0 ? 2 : 3)"),
            format!("if({bad}, 1, 2)"),
            format!("1 ? pow({bad},0) : 4"),
            format!("1 ? min(3,max(-1,{bad})) : 4"),
        ] {
            let expr = Expr::parse(&formula)?;
            assert!(!expr.value(&[], 0.).is_finite(), "{formula}");
            assert!(
                !expr.eval_path(&[], 0., 1., &|_| 0.).0.is_finite(),
                "{formula}"
            );
        }
    }
    Ok(())
}

#[test]
fn compound_guards_skip_invalid_operands_in_values_and_bounds() -> Result<()> {
    for formula in [
        "time!=0 && 1/time>0 ? 3 : 2",
        "time==0 || log(time)>0 ? 2 : 3",
        "time>0 && sqrt(time-1)>0 ? 3 : 2",
        "time==0 || pow(time,-1)>0 ? 2 : 3",
    ] {
        let expr = Expr::parse(formula)?;
        assert_eq!(expr.value(&[], 0.), 2., "{formula}");
        let range = expr.bounds(&|_| unreachable!(), Bounds::point(0.)).unwrap();
        assert_eq!((range.lo, range.hi), (2., 2.), "{formula}");
    }
    for formula in ["1 && 1/0", "0 || log(-1)"] {
        assert!(Expr::parse(formula)?.constant_value().is_err(), "{formula}");
    }
    Ok(())
}
