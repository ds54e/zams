//! SPICE scalar expressions shared by elaboration and behavioral sources.
mod bounds;
mod integral;
pub(crate) use integral::Integral;
pub(crate) mod knots;
use crate::{front::DrawKey, Result};
pub(crate) use bounds::Bounds;
use zams_solve::detmath;
use zams_solve::expr::{
    self as core, engineering_literal, numeric_token_len, parse_scale, ParsedScale,
};
pub(super) use zams_solve::scale_decimal;

pub(super) type NumberParser = fn(&str) -> Result<f64>;

pub fn scalar(s: &str) -> Result<f64> {
    let x = core::scalar(s)?;
    x.is_finite()
        .then_some(x)
        .ok_or_else(|| format!("non-finite scalar {s}").into())
}

// Inspect the primary value before normalizing away physical units. A
// scale alone is arithmetic (1k/2), but a unit on the divisor is ambiguous
// with schematic ratings. Explicit expressions keep ordinary SPICE rules.
pub(super) fn check_passive_rating(operands: &str) -> Result<()> {
    let normalized = zams_solve::SpiceTemplate::normalize_micro_suffixes(operands)?;
    let value = normalized
        .split_once('=')
        .filter(|(key, _)| matches!(key.trim(), "r" | "R" | "c" | "C" | "l" | "L"))
        .map_or(normalized.as_ref(), |(_, rhs)| rhs.trim_start());
    let Some((numerator, rest)) = value.split_once('/') else {
        return Ok(());
    };
    let numerator = numerator.trim_end();
    let Ok(ParsedScale::Scaled(number, power, _)) = parse_scale(numerator) else {
        return Ok(());
    };
    // A rating follows a bare value or a passive unit (e.g. 100nF/50V).
    // Quantities such as 1V/1mA are already explicit unit arithmetic.
    let unit = &numerator[number.len() + core::scale_len(power)..];
    if !matches!(
        unit.to_ascii_lowercase().as_str(),
        "" | "ohm" | "ohms" | "f" | "h"
    ) {
        return Ok(());
    }
    let rest = rest.trim_start();
    let divisor = &rest[..numeric_token_len(rest)];
    let rated = match parse_scale(divisor) {
        Ok(ParsedScale::AmbiguousA(_)) => true,
        Ok(ParsedScale::Scaled(number, power, _)) => {
            divisor.len() > number.len() + core::scale_len(power)
        }
        Err(_) => false,
    };
    if rated {
        return Err(format!(
            "ambiguous component rating /{divisor}. Remove the rating or enclose division in braces"
        )
        .into());
    }
    Ok(())
}

/// Measurements interpret standalone A as amperes and require a known unit
/// after a scale so a typo cannot silently change a measurement bound.
pub(super) fn measurement_scalar(s: &str) -> Result<f64> {
    match parse_scale(s).map_err(|reason| format!("invalid measurement scalar {s}: {reason}"))? {
        ParsedScale::AmbiguousA(number) => scalar(number),
        ParsedScale::Scaled(number, power, multiplier) => {
            let unit = s[number.len() + core::scale_len(power)..].to_ascii_lowercase();
            // A mil is a length in its own right. Only its plural is valid.
            let valid = if multiplier != 1 {
                matches!(unit.as_str(), "" | "s")
            } else {
                matches!(unit.as_str(), "" | "f") || core::UNITS.contains(&unit.as_str())
            };
            if !valid {
                return Err(format!("invalid measurement suffix in {s}").into());
            }
            scalar(s)
        }
    }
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
    for s in [
        "1e+", "1e999V", "1.2.3ns", "1um", "1kk", "1Megjunk", "1kHz2",
    ] {
        assert!(measurement_scalar(s).is_err(), "{s}");
    }
    Ok(())
}

// Normalize only numeric tokens in parameter declarations and sweep axes.
// Names containing digits and the surrounding expression syntax stay intact.
pub(super) fn decimal_bindings(rest: &str) -> Result<String> {
    normalize_literals(rest, false)
}

pub(super) use core::{identifier_or_probe_len, name_offset, references_name};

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
                    let prefix = core::scale_len(power);
                    out.push_str(&token[..number.len() + prefix]);
                    rest = tail;
                    continue;
                }
                if token != number {
                    // Never rewrite an overflowing literal as the identifier
                    // "inf". Leave it for the selected card's numeric parser.
                    if let Some(value) = engineering_literal(token, number, power, multiplier)
                        .filter(|value| value.is_finite())
                    {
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
    assert!(matches!(Expr::parse("V(bus(4))")?, Expr::Voltage(p, n) if p == "bus(4)" && n == "0"));
    assert_eq!(decimal_bindings("x=V(3V)+100mV")?, "x=V(3V)+1e-1");
    Ok(())
}

#[test]
fn spice_literals_round_once_for_every_scale() -> Result<()> {
    for (literal, expected) in [
        ("1T", 1e12_f64),
        ("1g", 1e9),
        ("50gig", 50e9),
        ("1meg", 1e6),
        ("1MeGOhm", 1e6),
        ("1Megjunk", 1e6),
        ("1kk", 1e3),
        ("1um", 1e-6),
        ("130nm", 130e-9),
        ("1mm", 1e-3),
        ("10pFarad", 10e-12),
        ("1uHenry", 1e-6),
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
            let value = Expr::parse(&text)?.constant_value()?;
            assert_eq!(value.to_bits(), expected.to_bits(), "{text}");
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
    for literal in ["1e308k", "1e999mil", "1e999V"] {
        assert_eq!(decimal_bindings(literal).unwrap(), literal);
    }
    assert_eq!(normalize_literals("1e999mil", true).unwrap(), "1e999mil");
}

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
    Pwl(std::sync::Arc<[(f64, f64)]>, Box<Expr>),
    /// Integral from zero to the second argument. Input(0) in the first
    /// argument is the integration variable, independent of circuit ports.
    Integral(std::sync::Arc<Integral>, Box<Expr>),
}

#[derive(Clone, Copy)]
enum EvalMode {
    // Select guards at the bias, retaining any supplied derivative seed.
    Literal,
    // Zero lets the first tied guard choose the direction.
    Derivative(f64),
    ChargeKnee { voltage: f64, side: f64 },
    // Inside a checked, nonliteral arm, only the chosen direction is active.
    // A singularity must fall back at the enclosing tie, not at a nested guard.
    Selected(f64),
    Probe(f64),
}

impl EvalMode {
    fn direction(self) -> Option<f64> {
        match self {
            Self::Derivative(side) | Self::Selected(side) | Self::ChargeKnee { side, .. } => {
                Some(side)
            }
            Self::Literal | Self::Probe(_) => None,
        }
    }

    // Reproduce the affine guard root used by charge_corners. Evaluating
    // the two operands there need not reproduce a tie (49 * (1/49) < 1).
    // Keep ordinary bias and time derivatives at their literal inputs.
    fn at_knee(self, a: &Expr, b: &Expr) -> bool {
        let Self::ChargeKnee { voltage, .. } = self else {
            return false;
        };
        if !crate::devices::affine_law(a) || !crate::devices::affine_law(b) {
            return false;
        }
        let (x, dx) = a.eval(&[0., 0.], 0., 0);
        let (y, dy) = b.eval(&[0., 0.], 0., 0);
        dx != dy && (y - x) / (dx - dy) == voltage
    }

    fn input(self, value: f64, slope: f64) -> (f64, f64) {
        match self {
            Self::Literal | Self::Derivative(_) | Self::Selected(_) | Self::ChargeKnee { .. } => {
                (value, slope)
            }
            Self::Probe(side) => {
                let eps = f64::EPSILON.sqrt() * value.abs().max(1.);
                (value + side * eps * slope, 0.)
            }
        }
    }
}

impl Expr {
    /// Check a discarded operand before substitution. Function declarations
    /// can still be pending, and an unused draw must not reach the trial.
    pub(crate) fn check_syntax(s: &str) -> Result<()> {
        let s = zams_solve::SpiceTemplate::normalize_micro_suffixes(s)?;
        Self::parse_law(&s, None, scalar, Law::Syntax).map(drop)
    }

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
        Self::parse_law(s, seed, number, Law::Scalar)
    }
    pub(super) fn parse_measurement(
        s: &str,
        seed: Option<DrawKey>,
        number: NumberParser,
    ) -> Result<Self> {
        Self::parse_law(s, seed, number, Law::Measurement)
    }
    // PAR uses signed live power without duplicating its base.
    // Parse it directly so nested bases are counted once in the depth budget.
    pub(super) fn parse_par(s: &str, number: NumberParser, ac: bool) -> Result<Self> {
        let s = zams_solve::SpiceTemplate::normalize_micro_suffixes(s)?;
        Self::parse_law(
            &s,
            None,
            number,
            if ac {
                Law::Ac
            } else {
                Law::Live { allow_ddt: false }
            },
        )
    }
    /// Live laws retain the sign of pwr(). Only B sources accept ddt().
    pub(crate) fn parse_live(s: &str, allow_ddt: bool) -> Result<Self> {
        Self::parse_live_with_seed(s, allow_ddt, None)
    }
    pub(crate) fn parse_live_with_seed(
        s: &str,
        allow_ddt: bool,
        seed: Option<DrawKey>,
    ) -> Result<Self> {
        Self::parse_live_with(s, seed, scalar, allow_ddt)
    }
    pub(crate) fn parse_live_with(
        s: &str,
        seed: Option<DrawKey>,
        number: NumberParser,
        allow_ddt: bool,
    ) -> Result<Self> {
        Self::parse_law(
            &crate::front::live_powers(s)?,
            seed,
            number,
            Law::Live { allow_ddt },
        )
    }
    pub(crate) fn per_copy_current(name: String, m: f64) -> Self {
        let current = Self::Current(name);
        if m == 1. {
            current
        } else {
            Self::Op("/".into(), Box::new(current), Box::new(Self::Number(m)))
        }
    }
    fn parse_law(s: &str, seed: Option<DrawKey>, number: NumberParser, law: Law) -> Result<Self> {
        let s = s.trim();
        let s = s
            .strip_prefix('\'')
            .and_then(|s| s.strip_suffix('\''))
            .unwrap_or(s);
        let mut p = Parser {
            rest: s.trim(),
            law,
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
            Self::Neg(x) | Self::Table(_, x) | Self::Pwl(_, x) | Self::Integral(_, x) => {
                x.independent(allow_time)
            }
            Self::Op(_, x, y) => x.independent(allow_time) && y.independent(allow_time),
            Self::Call(name, args) => {
                // In a constant expression without a scope the implicit
                // mismatch switch is absent, so the fixed draw stands.
                let operands = match args.as_slice() {
                    [operands @ .., Self::Name(_)] if name == "agauss" && args.len() == 5 => {
                        operands
                    }
                    _ => args,
                };
                operands.iter().all(|x| x.independent(allow_time))
            }
            _ => false,
        }
    }
    /// Structural dependency after binding, including inactive conditional arms.
    pub fn reads_input(&self, col: usize) -> bool {
        match self {
            Self::Input(i) => *i == col,
            Self::Neg(a) | Self::Table(_, a) | Self::Pwl(_, a) | Self::Integral(_, a) => {
                a.reads_input(col)
            }
            Self::Op(_, a, b) => a.reads_input(col) || b.reads_input(col),
            Self::Call(_, args) => args.iter().any(|a| a.reads_input(col)),
            _ => false,
        }
    }

    pub fn uses_time(&self) -> bool {
        self.time_dependent(false)
    }

    // Before binding, a ddt call can introduce dynamics even when none
    // of its operands explicitly reads the clock.
    pub(crate) fn time_dependent(&self, include_ddt: bool) -> bool {
        let depends = |arg: &Self| arg.time_dependent(include_ddt);
        match self {
            Self::Time => true,
            Self::Neg(a) | Self::Table(_, a) | Self::Pwl(_, a) | Self::Integral(_, a) => depends(a),
            Self::Op(_, a, b) => depends(a) || depends(b),
            Self::Call(name, args) => include_ddt && name == "ddt" || args.iter().any(depends),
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
        .filter(|(rate, offset)| rate.is_finite() && offset.is_finite())
    }

    /// Independent clock tones in an expression built from periodic operands.
    /// A bare time or an unrecognized phase law has no certified period.
    pub fn forcing_tones(&self, tones: &mut Vec<f64>) -> bool {
        match self {
            Self::Time => false,
            Self::Neg(x) | Self::Table(_, x) | Self::Pwl(_, x) | Self::Integral(_, x) => {
                x.forcing_tones(tones)
            }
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
            Self::Neg(x) | Self::Table(_, x) | Self::Pwl(_, x) | Self::Integral(_, x) => {
                x.forcing_harmonic_order()
            }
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
            Self::Neg(e) | Self::Table(_, e) | Self::Pwl(_, e) | Self::Integral(_, e) => {
                e.bind(resolve)?
            }
            Self::Op(_, a, b) => {
                a.bind(resolve)?;
                b.bind(resolve)?;
            }
            Self::Call(name, args) => {
                // Only AGAUSS's implicit switch is optional. Expose it to
                // parameter dependency discovery, including forward references.
                if name == "agauss" && args.len() == 5 && matches!(args[4], Self::Name(_)) {
                    args[4] = resolve(&args[4]).unwrap_or(Self::Number(1.));
                }
                let count = if name == "agauss" { 4 } else { args.len() };
                for a in args.iter_mut().take(count) {
                    a.bind(resolve)?;
                }
            }
            Self::Name(_) | Self::Voltage(_, _) | Self::Current(_) => *self = resolve(self)?,
            _ => (),
        }
        Ok(())
    }
    // Specialize only the bound device law. Keep live or invalid coordinates
    // on the general path, including domain checks in lazy conditional arms.
    pub(crate) fn compile_pwl(&mut self) {
        match self {
            Self::Neg(a) | Self::Table(_, a) => a.compile_pwl(),
            Self::Op(_, a, b) => {
                a.compile_pwl();
                b.compile_pwl();
            }
            Self::Call(name, args) => {
                args.iter_mut().for_each(Self::compile_pwl);
                if name != "pwl" {
                    return;
                }
                let mut points = Vec::with_capacity(args.len() / 2);
                for [x, y] in args[1..].as_chunks::<2>().0 {
                    let (Ok(x), Ok(y)) = (x.constant_value(), y.constant_value()) else {
                        return;
                    };
                    if points.last().is_some_and(|&(prev, _)| x <= prev) {
                        return;
                    }
                    points.push((x, y));
                }
                *self = Self::Pwl(points.into(), Box::new(args.swap_remove(0)));
            }
            _ => (),
        }
    }

    /// Evaluate comparisons literally, even at a discontinuity.
    pub fn value(&self, x: &[f64], time: f64) -> f64 {
        self.eval_side(x, time, 0., &|_| 0., EvalMode::Literal)
            .map_or(f64::NAN, |(value, _)| value)
    }

    // Carry the mixed derivative separately through arithmetic so an
    // affine term never enters the curvature. Leave piecewise and other
    // unsupported laws to the solver's checked numerical stencil.
    pub fn mixed_partial(&self, x: &[f64], i: usize, j: usize) -> Option<f64> {
        fn eval(e: &Expr, x: &[f64], i: usize, j: usize) -> Option<[f64; 4]> {
            let at = |a| eval(a, x, i, j);
            let result = match e {
                Expr::Number(v) => [*v, 0., 0., 0.],
                Expr::Time => [0.; 4],
                Expr::Input(k) => [*x.get(*k)?, f64::from(i == *k), f64::from(j == *k), 0.],
                Expr::Neg(a) => at(a)?.map(|v| -v),
                Expr::Op(op, a, b) => {
                    let [u, ui, uj, uij] = at(a)?;
                    let [v, vi, vj, vij] = at(b)?;
                    match op.as_str() {
                        "+" => [u + v, ui + vi, uj + vj, uij + vij],
                        "-" => [u - v, ui - vi, uj - vj, uij - vij],
                        "*" => [
                            u * v,
                            ui * v + u * vi,
                            uj * v + u * vj,
                            uij * v + ui * vj + uj * vi + u * vij,
                        ],
                        "/" if v != 0. => {
                            let q = u / v;
                            let qi = (ui - q * vi) / v;
                            let qj = (uj - q * vj) / v;
                            [q, qi, qj, (uij - qi * vj - qj * vi - q * vij) / v]
                        }
                        "^" | "**" if matches!(**b, Expr::Number(_)) && v >= 2. => {
                            let d = v * detmath::pow(u, v - 1.);
                            let dd = v * (v - 1.) * detmath::pow(u, v - 2.);
                            [detmath::pow(u, v), d * ui, d * uj, d * uij + dd * ui * uj]
                        }
                        _ => return None,
                    }
                }
                _ => return None,
            };
            // A finite mixed partial alone can hide overflow in the value
            // or either first derivative, even at an intermediate node.
            result.iter().all(|v| v.is_finite()).then_some(result)
        }
        Some(eval(self, x, i, j)?[3])
    }

    // The value accompanying a derivative is local to its selected branch.
    pub fn eval(&self, x: &[f64], time: f64, col: usize) -> (f64, f64) {
        if col == usize::MAX {
            return (self.value(x, time), 0.);
        }
        self.eval_path(x, time, 0., &|i| f64::from(i == col))
    }

    // At a continuous kink the centered stencil uses the mean of the
    // incoming and outgoing slopes. In particular abs(0) contributes zero.
    pub(crate) fn centered_partial(&self, x: &[f64], col: usize) -> Option<f64> {
        let seed = |i| f64::from(i == col);
        let slope = |side| self.eval_side(x, 0., 0., &seed, EvalMode::Derivative(side));
        let d = slope(-1.)?.1.midpoint(slope(1.)?.1);
        d.is_finite().then_some(d)
    }

    pub(crate) fn charge_slope(&self, voltage: f64, rising: bool) -> Option<f64> {
        let side = if rising { 1. } else { -1. };
        let (_, slope) = self.eval_side(
            &[voltage, 0.],
            0.,
            0.,
            &|i| f64::from(i == 0),
            EvalMode::ChargeKnee { voltage, side },
        )?;
        slope.is_finite().then_some(slope)
    }

    /// Forward time selects the outgoing branch at an exact tie.
    pub(crate) fn time_path(&self, x: &[f64], time: f64, rates: &[f64]) -> (f64, f64) {
        self.eval_side(
            x,
            time,
            1.,
            &|i| rates.get(i).copied().unwrap_or(f64::NAN),
            EvalMode::Derivative(1.),
        )
        .unwrap_or((f64::NAN, f64::NAN))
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

    // Called after voltage binding and before lowering derivative operators.
    // The binder separately excludes branch currents, also stored as inputs.
    pub(crate) fn is_ax_static_qr_allowed(&self) -> bool {
        match self {
            Self::Number(v) => v.is_finite(),
            Self::Input(_) => true,
            Self::Neg(a) => a.is_ax_static_qr_allowed(),
            Self::Op(op, a, b) => match op.as_str() {
                "+" | "-" | "*" | "/" => a.is_ax_static_qr_allowed() && b.is_ax_static_qr_allowed(),
                "^" | "**" => {
                    a.is_ax_static_qr_allowed() && matches!(**b, Self::Number(v) if v.is_finite())
                }
                _ => false,
            },
            Self::Call(name, args) => {
                matches!(
                    (name.as_str(), args.len()),
                    (
                        "abs" | "exp" | "ln" | "log" | "log10" | "sqrt" | "cosh" | "tanh" | "atan",
                        1
                    ) | ("min" | "max", 2..)
                ) && args.iter().all(Self::is_ax_static_qr_allowed)
            }
            _ => false,
        }
    }

    // A discontinuous operand can jump across a comparison threshold even
    // when its value at the bias is well away from that threshold.
    pub(crate) fn is_continuous_expr(&self) -> bool {
        match self {
            Self::Neg(x) | Self::Table(_, x) | Self::Pwl(_, x) | Self::Integral(_, x) => {
                x.is_continuous_expr()
            }
            Self::Op(op, a, b) => {
                !is_comparison(op)
                    && !matches!(op.as_str(), "&&" | "||" | "%")
                    && a.is_continuous_expr()
                    && b.is_continuous_expr()
            }
            Self::Call(name, args) => {
                !core::is_rounding(name)
                    && !matches!(
                        name.as_str(),
                        "if" | "sgn" | "sign" | "!" | "not" | "atan2" | "tan" | "u"
                    )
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

    fn logistic_exponent(&self) -> Option<&Self> {
        let Self::Op(op, a, b) = self else {
            return None;
        };
        match (&**a, &**b) {
            (Self::Number(1.), Self::Call(name, args))
            | (Self::Call(name, args), Self::Number(1.))
                if op == "+" && name == "exp" =>
            {
                args.first()
            }
            _ => None,
        }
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
            Self::Integral(coefficient, input) => {
                let (u, du) = eval(input)?;
                // Use the endpoint coefficient itself for the Jacobian,
                // independent of subdivision choices in the integral.
                let slope = coefficient.at(u);
                (coefficient.integrate(u).ok()?, slope * du)
            }
            Self::Table(table, input) => {
                let (u, du) = eval(input)?;
                let (y, slope) = table.eval(u);
                (y, slope * du)
            }
            Self::Pwl(points, input) => {
                let (u, du) = eval(input)?;
                let side = mode.direction().unwrap_or(0.);
                let (left, right) = pwl_segment_by(points, |k| {
                    if u == k || mode.at_knee(input, &Self::Number(k)) {
                        side * du >= 0.
                    } else {
                        u > k
                    }
                });
                interpolate((u, du), left, right)
            }
            Self::Time => mode.input(time, dt),
            Self::Input(i) => mode.input(*x.get(*i)?, seed(*i)),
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
                if op == "/" {
                    if let Some(exponent) = b.logistic_exponent() {
                        let (z, dz) = eval(exponent)?;
                        // a/(1+exp(z)): scale by exp(-z) on the high side.
                        // Split the tail so the derivative can survive even
                        // when the value rounds to zero. Never clamp exp itself.
                        if z > 0. {
                            let h = detmath::exp(-0.5 * z);
                            let den = 1. + h * h;
                            let scaled = a * h / den;
                            return Some((scaled * h, (da * h - scaled * dz) * h / den));
                        }
                        let e = detmath::exp(z);
                        return binary_slope(op, (a, da), (1. + e, e * dz), 0.);
                    }
                }
                let (b, db) = eval(b)?;
                binary_slope(op, (a, da), (b, db), 0.)?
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
                let domain = arm(selected).bounds_with_guard::<false>(
                    &|i| Bounds::point(x.get(i).copied().unwrap_or(f64::NAN)),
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
                    "gauss" | "agauss" | "strict_gauss" | "strict_agauss" => {
                        let (variation, dv) = eval(&args[1])?;
                        let (sigma, ds) = eval(&args[2])?;
                        if matches!(args.get(4), Some(Self::Number(0.))) {
                            return (variation >= 0. && sigma > 0.).then_some((a, d));
                        }
                        if sigma <= 0. || variation <= 0. {
                            if name.starts_with("strict_") {
                                return None;
                            }
                            return Some((a, d));
                        }
                        // The draw is fixed at parse time. Only the relative
                        // spread in gauss scales with the nominal value.
                        let draw = eval(&args[3])?.0;
                        let (scale, dscale) = if matches!(name.as_str(), "gauss" | "strict_gauss") {
                            (a, d)
                        } else {
                            (1., 0.)
                        };
                        let spread = scale * variation / sigma;
                        let dspread = (dscale * variation + scale * dv - spread * ds) / sigma;
                        (a + spread * draw, d + dspread * draw)
                    }
                    "limit" => {
                        let (lo, dl) = eval(&args[1])?;
                        let (hi, dh) = eval(&args[2])?;
                        let side = mode.direction().unwrap_or(0.);
                        let delta = |i: usize, bound: f64, slope: f64| {
                            if a == bound || mode.at_knee(&args[0], &args[i]) {
                                side * (d - slope)
                            } else {
                                a - bound
                            }
                        };
                        let slope = if delta(1, lo, dl) < 0. {
                            dl
                        } else if delta(2, hi, dh) > 0. {
                            dh
                        } else {
                            d
                        };
                        (core::limit(a, lo, hi)?, slope)
                    }
                    "uramp" => (
                        a.max(0.),
                        if a > 0. || (a == 0. && mode.direction().unwrap_or(0.) * d > 0.) {
                            d
                        } else {
                            0.
                        },
                    ),
                    "pwl" => {
                        // Differentiate the interpolation fraction too: both
                        // coordinates of a knot may be live expressions.
                        let mut left = (eval(&args[1])?, eval(&args[2])?);
                        let mut segment = None;
                        for (i, pair) in args[3..].as_chunks::<2>().0.iter().enumerate() {
                            let right = (eval(&pair[0])?, eval(&pair[1])?);
                            let ((x0, dx0), _) = left;
                            let ((x1, _), _) = right;
                            if x1 <= x0 {
                                return None;
                            }
                            let above = if a == x0 || mode.at_knee(&args[0], &args[1 + 2 * i]) {
                                mode.direction().unwrap_or(0.) * (d - dx0) >= 0.
                            } else {
                                a > x0
                            };
                            if above || segment.is_none() {
                                segment = Some((left, right));
                            }
                            left = right;
                        }
                        let (left, right) = segment?;
                        interpolate((a, d), left, right)
                    }
                    "min" | "max" if matches!(mode, EvalMode::ChargeKnee { .. }) => {
                        let mut winner = &args[0];
                        let mut best = (a, d);
                        for arg in &args[1..] {
                            let next = eval(arg)?;
                            let delta = if best.0 == next.0 || mode.at_knee(winner, arg) {
                                mode.direction()? * (next.1 - best.1)
                            } else {
                                next.0 - best.0
                            };
                            if (name == "max" && delta > 0.) || (name == "min" && delta < 0.) {
                                winner = arg;
                                best = next;
                            }
                        }
                        best
                    }
                    _ if args.len() > 1 => {
                        let mut v = (a, d);
                        for arg in &args[1..] {
                            v = binary_slope(name, v, eval(arg)?, mode.direction().unwrap_or(0.))?;
                        }
                        v
                    }
                    "sin" | "cos" => {
                        let (s, c) = detmath::sin_cos(a);
                        if name == "sin" {
                            (s, c * d)
                        } else {
                            (c, -s * d)
                        }
                    }
                    _ => {
                        let v = core::unary(name)?(a);
                        let slope = match name.as_str() {
                            "abs" if a == 0. => mode.direction().unwrap_or(0.) * d.abs(),
                            "abs" => d * a.signum(),
                            "sqrt" if d != 0. && v == 0. => f64::NAN,
                            "sqrt" if d != 0. => d / (2. * v),
                            "exp" => v * d,
                            "ln" | "log" => d / a,
                            "log10" => d / a / std::f64::consts::LN_10,
                            "tan" => (1. + v * v) * d,
                            "atan" => {
                                let r = detmath::hypot(a, 1.);
                                d / r / r
                            }
                            "asin" | "acos" if d != 0. && a.abs() != 1. => {
                                (if name == "asin" { d } else { -d }) / ((1. - a) * (1. + a)).sqrt()
                            }
                            "sinh" => detmath::cosh(a) * d,
                            "cosh" => detmath::sinh(a) * d,
                            "tanh" => {
                                // tanh rounds to ±1 while its slope is still representable.
                                let q = detmath::exp(-2. * a.abs());
                                let denom = 1. + q;
                                d * (4. * q / (denom * denom)).min(1.)
                            }
                            _ => 0.,
                        };
                        (v, slope)
                    }
                }
            }
            Self::Name(_) | Self::Voltage(..) | Self::Current(_) => return None,
        })
    }
}

fn pwl(points: &[(f64, f64)], input: (f64, f64)) -> (f64, f64) {
    let (left, right) = pwl_segment(points, input.0);
    interpolate(input, left, right)
}

type Knot = ((f64, f64), (f64, f64));

// At a knot take the segment on its right. Extrapolate with the first
// and last segments outside the tabulated range.
fn pwl_segment(points: &[(f64, f64)], x: f64) -> (Knot, Knot) {
    pwl_segment_by(points, |k| k <= x)
}

fn pwl_segment_by(points: &[(f64, f64)], above: impl Fn(f64) -> bool) -> (Knot, Knot) {
    let upper = points
        .partition_point(|p| above(p.0))
        .clamp(1, points.len() - 1);
    let knot = |(x, y)| ((x, 0.), (y, 0.));
    (knot(points[upper - 1]), knot(points[upper]))
}

fn interpolate(
    (a, d): (f64, f64),
    ((x0, dx0), (y0, dy0)): Knot,
    ((x1, dx1), (y1, dy1)): Knot,
) -> (f64, f64) {
    // Opposite finite endpoints can have an infinite
    // span, silently pinning interpolation to y0. Scale
    // both differences and their rates by the same power
    // of two only when the ordinary subtraction overflows.
    let wide = !(x1 - x0).is_finite() || !(a - x0).is_finite();
    let diff = |u: f64, v: f64| {
        if wide {
            u * 0.5 - v * 0.5
        } else {
            u - v
        }
    };
    let width = diff(x1, x0);
    let f = diff(a, x0) / width;
    let df = (diff(d, dx0) - f * diff(dx1, dx0)) / width;
    (y0 + f * (y1 - y0), dy0 + f * (dy1 - dy0) + df * (y1 - y0))
}

pub(crate) fn is_comparison(op: &str) -> bool {
    matches!(op, "<" | "<=" | ">" | ">=" | "==" | "!=")
}

fn compare(op: &str, a: f64, b: f64) -> bool {
    core::binary(op).unwrap()(a, b) != 0.
}

fn binary_slope(
    op: &str,
    (a, da): (f64, f64),
    (b, db): (f64, f64),
    side: f64,
) -> Option<(f64, f64)> {
    if b == 0. && matches!(op, "/" | "%") {
        return None;
    }
    let v = core::binary(op)?(a, b);
    let slope = match op {
        "+" => da + db,
        "-" => da - db,
        "*" => da * b + a * db,
        "/" => (da - v * db) / b,
        "%" => {
            // The remainder may be finite even when the quotient overflows.
            // A fixed divisor contributes no slope in that case.
            let q = (a / b).trunc();
            if q.is_infinite() && db == 0. {
                da
            } else {
                da - q * db
            }
        }
        "max" | "min" => {
            let delta = if a == b { side * (db - da) } else { b - a };
            if (op == "max" && delta > 0.) || (op == "min" && delta < 0.) {
                db
            } else {
                da
            }
        }
        "hypot" if v != 0. => (a / v) * da + (b / v) * db,
        "hypot" => side * detmath::hypot(da, db),
        "atan2" if a != 0. || b != 0. => {
            let r = detmath::hypot(a, b);
            ((b / r) * da - (a / r) * db) / r
        }
        "^" | "**" | "pow" | "pwr" | "pwrs" => {
            let x = if matches!(op, "pwr" | "pwrs") {
                a.abs()
            } else {
                a
            };
            if (x == 0. && b < 0.) || (x < 0. && b.fract() != 0.) {
                return None;
            }
            let dx = if op == "pwr" { da * a.signum() } else { da };
            let base = if dx == 0. || b == 0. {
                0.
            } else if x == 0. && b < 1. {
                f64::NAN
            } else {
                b * detmath::pow(x, b - 1.) * dx
            };
            // 0^b is constant in b throughout b > 0.
            base + if db == 0. || (x == 0. && b > 0.) {
                0.
            } else if x <= 0. {
                f64::NAN
            } else {
                v * detmath::log(x) * db
            }
        }
        _ => 0.,
    };
    Some((v, slope))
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

// In live expressions a sign starts a new power chain even in an
// exponent. 2^-x^2 means 2^(-(x^2)). Parameters keep scalar grouping.
pub(crate) fn live_prefix(rest: &mut &str, min: u8) -> Option<(&'static str, u8)> {
    let min = if rest.trim_start().starts_with(['+', '-']) {
        0
    } else {
        min
    };
    core::prefix(rest, min)
}

enum Law {
    Ac,
    Syntax,
    Scalar,
    Measurement,
    Live { allow_ddt: bool },
}

struct Parser<'a> {
    law: Law,
    rest: &'a str,
    seed: Option<DrawKey<'a>>,
    number: NumberParser,
    draw: u64,
}

// Report the offending token in context without echoing the entire unparsed
// tail of a long card. The cut may fall inside a multibyte character.
fn syntax_error(message: &str, rest: &str) -> String {
    let end = rest.floor_char_boundary(96);
    let more = if end < rest.len() { "..." } else { "" };
    format!("{message} {:?}{more}", &rest[..end])
}

impl Parser<'_> {
    fn complete_expression(&mut self, remaining: usize) -> Result<(Expr, usize)> {
        let expr = self.expression(0, remaining)?;
        if !self.rest.trim().is_empty() {
            let message = match self.law {
                Law::Syntax => "expression syntax near",
                _ => "unexpected expression suffix",
            };
            return Err(syntax_error(message, self.rest).into());
        }
        Ok(expr)
    }
    // Bound parser recursion, including groups that leave no AST node. Return
    // tree height too, since left-associative operators grow it in a loop.
    fn expression(&mut self, prec: u8, remaining: usize) -> Result<(Expr, usize)> {
        let child = remaining.checked_sub(1).ok_or(ExpressionTooDeep)?;
        let prefix = match self.law {
            Law::Ac | Law::Live { .. } => live_prefix(&mut self.rest, prec),
            _ => core::prefix(&mut self.rest, prec),
        };
        let (mut a, mut height) = if let Some((op, min)) = prefix {
            let (arg, height) = self.expression(min, child)?;
            match op {
                "+" => (arg, height),
                "-" => (Expr::Neg(Box::new(arg)), height + 1),
                _ => (Expr::Call(op.into(), vec![arg]), height + 1),
            }
        } else if core::take(&mut self.rest, "(") {
            let a = self.expression(0, child)?;
            if !core::take(&mut self.rest, ")") {
                return Err("missing )".into());
            }
            a
        } else if core::take(&mut self.rest, "{") {
            // Allow one complete quoted expression inside the braces, as in
            // SKY130. Reuse this parser to preserve depth and draw order.
            let rest = self.rest.trim_start();
            let a = if let Some(quote @ ('"' | '\'')) = rest.chars().next() {
                let (body, suffix) = rest[1..].split_once(quote).ok_or("missing closing quote")?;
                self.rest = body;
                let expr = self.complete_expression(child)?;
                self.rest = suffix;
                expr
            } else {
                self.expression(0, child)?
            };
            if !core::take(&mut self.rest, "}") {
                return Err("missing }".into());
            }
            a
        } else {
            self.atom(child)?
        };
        while let Some((op, rhs_prec)) = core::infix(&mut self.rest, prec, false) {
            if height > child {
                return Err(ExpressionTooDeep.into());
            }
            let (b, rhs_height) = self.expression(rhs_prec, child)?;
            height = 1 + height.max(rhs_height);
            a = Expr::Op(op.into(), Box::new(a), Box::new(b));
        }
        if prec == 0 && core::take(&mut self.rest, "?") {
            if height > child {
                return Err(ExpressionTooDeep.into());
            }
            let (yes, yes_height) = self.expression(0, child)?;
            if !core::take(&mut self.rest, ":") {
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
        let n = numeric_token_len(s);
        if n > 0 {
            self.rest = &s[n..];
            return Ok((Expr::Number((self.number)(&s[..n])?), 1));
        }
        let mut n = core::identifier_len(s);
        if n == 0 {
            return Err(syntax_error("expected expression near", s).into());
        }
        // A PARAM expression can read a dotted measurement identifier.
        if matches!(self.law, Law::Measurement) {
            while let Some(tail) = s[n..].strip_prefix('.') {
                let part = core::identifier_len(tail);
                if part == 0 {
                    break;
                }
                n += 1 + part;
            }
        }
        let name = s[..n].to_ascii_lowercase();
        self.rest = &s[n..];
        if !core::take(&mut self.rest, "(") {
            let expr = if name == "time" {
                Expr::Time
            } else {
                Expr::Name(name)
            };
            return Ok((expr, 1));
        }
        let projected = matches!(self.law, Law::Ac)
            && name.len() > 1
            && crate::probe_core::Signal::component(&name, "ac").is_some();
        if name == "v" || name == "i" || projected {
            // The first closing parenthesis may belong to a bus index.
            let (probe, rest) = s.split_at(identifier_or_probe_len(s));
            let raw = probe
                .get(s.len() - self.rest.len()..)
                .and_then(|args| args.strip_suffix(')'))
                .ok_or("unterminated probe expression")?;
            self.rest = rest;
            // A third field already proves the probe invalid. Avoid allocating
            // a string per field for an arbitrarily long malformed probe.
            let names: Vec<_> = raw.split(',').take(3).map(str::trim).collect();
            if names
                .iter()
                .any(|s| s.is_empty() || s.contains(char::is_whitespace))
            {
                return Err("invalid probe".into());
            }
            let probe = match (&name[..1], names.as_slice()) {
                ("v", [p]) => Expr::Voltage(p.to_ascii_lowercase(), "0".into()),
                ("v", [p, n]) => Expr::Voltage(p.to_ascii_lowercase(), n.to_ascii_lowercase()),
                ("i", [i]) => Expr::Current(i.to_ascii_lowercase()),
                _ => return Err("invalid probe expression".into()),
            };
            if projected {
                if child == 0 {
                    return Err(ExpressionTooDeep.into());
                }
                return Ok((Expr::Call(name, vec![probe]), 2));
            }
            return Ok((probe, 1));
        }
        // Normalize the unit-step alias before binding live predicates.
        let name = if name == "stp" && matches!(self.law, Law::Live { .. }) {
            "u".into()
        } else {
            name
        };
        // A pending user .func can take any number of arguments, including
        // zero. Built-in arities are known even before binding or drawing.
        let syntax = matches!(self.law, Law::Syntax);
        let allow_ddt = syntax || matches!(self.law, Law::Live { allow_ddt: true });
        let valid_arity = |n: usize| match name.as_str() {
            "if" | "limit" | "agauss" | "gauss" => n == 3,
            "ddt" => allow_ddt && n == 1,
            "pwl" => n >= 5 && n % 2 == 1,
            "min" | "max" => n >= 2,
            _ if core::unary(&name).is_some() => n == 1,
            _ if core::binary(&name).is_some() => n == 2,
            _ => syntax,
        };
        if syntax && core::take(&mut self.rest, ")") {
            if !valid_arity(0) {
                return Err(format!("invalid function {name} or argument count").into());
            }
            return Ok((Expr::Call(name, Vec::new()), 1));
        }
        let (first, first_height) = self.expression(0, child)?;
        let mut height = first_height;
        let mut args = vec![first];
        while core::take(&mut self.rest, ",") {
            // Only these variadic functions can accept a fourth argument.
            if !syntax && args.len() == 3 && !matches!(name.as_str(), "min" | "max" | "pwl") {
                return Err(format!("invalid function {name} or argument count").into());
            }
            let (arg, arg_height) = self.expression(0, child)?;
            height = height.max(arg_height);
            args.push(arg);
        }
        if !core::take(&mut self.rest, ")") || !valid_arity(args.len()) {
            return Err(format!("invalid function {name} or argument count").into());
        }
        if syntax {
            return Ok((Expr::Call(name, args), height + 1));
        }
        if matches!(name.as_str(), "gauss" | "agauss") {
            let seed = self
                .seed
                .ok_or("statistical draws require a parameter expression")?;
            args.push(Expr::Number(seed.gaussian(self.draw)));
            self.draw += 1;
            // Explicit trials own their draw sites even with a nominal
            // switch in the deck. An absent switch keeps ordinary SPICE draws.
            if name == "agauss" && seed.nominal() {
                args.push(Expr::Name("sw_stat_mismatch".into()));
            }
            // Width and sigma can refer to names resolved only after parsing.
            // Ordinary MC retains SPICE's disabled-draw convention.
            if seed.strict_widths() {
                return Ok((Expr::Call(format!("strict_{name}"), args), height + 1));
            }
        }
        if name == "pow" || name == "pwr" {
            let exponent = args.pop().unwrap();
            let mut base = args.pop().unwrap();
            if name == "pwr" {
                // Lowering pwr(x,y) to abs(x)^y adds a node only to x.
                // Enforce the child budget even without a following infix.
                height = height.max(first_height + 1);
                if height > child {
                    return Err(ExpressionTooDeep.into());
                }
                if matches!(self.law, Law::Live { .. } | Law::Ac) {
                    return Ok((
                        Expr::Op("pwrs".into(), Box::new(base), Box::new(exponent)),
                        height + 1,
                    ));
                }
                base = Expr::Call("abs".into(), vec![base]);
            }
            return Ok((
                Expr::Op("^".into(), Box::new(base), Box::new(exponent)),
                height + 1,
            ));
        }
        Ok((Expr::Call(name, args), height + 1))
    }
}

#[test]
fn ax_static_qr_recursive_allowlist() {
    use Expr::*;
    let input = Input(0);
    for name in [
        "abs", "exp", "ln", "log", "log10", "sqrt", "cosh", "tanh", "atan",
    ] {
        assert!(Call(name.into(), vec![input.clone()]).is_ax_static_qr_allowed());
    }
    for name in ["min", "max"] {
        assert!(
            Call(name.into(), vec![input.clone(), Number(2.), Number(-1.)])
                .is_ax_static_qr_allowed()
        );
        assert!(!Call(name.into(), vec![input.clone()]).is_ax_static_qr_allowed());
    }
    for op in ["+", "-", "*", "/", "^", "**"] {
        assert!(Op(
            op.into(),
            Box::new(Neg(Box::new(input.clone()))),
            Box::new(Number(2.))
        )
        .is_ax_static_qr_allowed());
    }
    let mut denied = vec![
        Number(f64::NAN),
        Number(f64::INFINITY),
        Name("x".into()),
        Time,
        Voltage("v".into(), "0".into()),
        Current("vx".into()),
        Pwl([(0., 0.), (1., 1.)].into(), Box::new(input.clone())),
    ];
    for op in ["%", "==", "<", "&&", "^", "**"] {
        denied.push(Op(
            op.into(),
            Box::new(input.clone()),
            Box::new(input.clone()),
        ));
    }
    for exponent in [Number(f64::INFINITY), Neg(Box::new(input.clone()))] {
        denied.push(Op("^".into(), Box::new(input.clone()), Box::new(exponent)));
    }
    for name in [
        "if", "ddt", "idt", "sgn", "sign", "u", "stp", "tan", "asin", "acos", "atan2", "floor",
        "ceil", "round", "gauss", "agauss", "unknown",
    ] {
        denied.push(Call(name.into(), vec![input.clone()]));
    }
    for arg in denied {
        let nested = Call("min".into(), vec![input.clone(), Neg(Box::new(arg))]);
        assert!(!nested.is_ax_static_qr_allowed(), "{nested:?}");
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
    assert_eq!(
        eval("gauss(1,1,1) + {'agauss(2,1,1)'}")?,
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
        "{'1' + 2}",
        "{'1 2'}",
        "{'1+2}",
    ] {
        assert!(Expr::parse(invalid).is_err(), "{invalid}");
    }
}

#[test]
fn incomplete_bindings_fail_only_when_read() -> Result<()> {
    let mut expr = Expr::parse("time ? v(in) : 3")?;
    assert_eq!(expr.value(&[], 0.), 3.);
    assert!(expr.value(&[], 1.).is_nan());
    expr.bind(&mut |_| Ok(Expr::Input(0)))?;
    assert_eq!(expr.value(&[], 0.), 3.);
    assert!(expr.value(&[], 1.).is_nan());
    assert!(expr.time_path(&[1.], 1., &[]).1.is_nan());
    assert!(Expr::Input(0).mixed_partial(&[], 0, 0).is_none());
    Ok(())
}

#[test]
fn derived_quantities_cannot_mask_overflow() -> Result<()> {
    let expr = Expr::parse("1e308*10")?;
    assert!(expr.mixed_partial(&[], 0, 0).is_none());
    let expr = Expr::parse("sin(time*1e308*10)")?;
    let mut tones = Vec::new();
    assert!(!expr.forcing_tones(&mut tones));
    assert!(tones.is_empty());
    Ok(())
}

#[test]
fn extreme_finite_operands_preserve_live_slopes() -> Result<()> {
    let remainder = Expr::parse("time%0.5")?;
    assert_eq!(remainder.eval_path(&[], 1e308, 1., &|_| 0.), (0., 1.));
    let line = Expr::parse("pwl(time,-1e308,2,1e308,4)")?;
    assert_eq!(line.eval_path(&[], 0., 1e308, &|_| 0.), (3., 1.));
    assert_eq!(line.value(&[], 1e308), 4.);
    Ok(())
}

#[test]
fn charge_guards_choose_both_sides_of_a_rounded_knee() -> Result<()> {
    let knee = 1. / 49.;
    assert!(49. * knee < 1.);
    for (law, expected) in [
        ("min(49*v(a),1)", [49., 0.]),
        ("limit(49*v(a),0,1)", [49., 0.]),
        ("limit(49*v(a),1,2)", [0., 49.]),
        ("max(1,49*v(a))", [0., 49.]),
        ("pwl(49*v(a),0,0,1,1,2,1)", [49., 0.]),
        ("pwl(-49*v(a),-2,1,-1,1,0,0)", [49., 0.]),
    ] {
        let mut expr = Expr::parse(law)?;
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        for compiled in [false, true] {
            if compiled {
                expr.compile_pwl();
            }
            assert_eq!(
                [false, true].map(|up| expr.charge_slope(knee, up)),
                expected.map(Some),
                "{law}"
            );
        }
    }
    Ok(())
}

#[test]
fn compiled_pwl_matches_live_values_and_slopes_through_both_end_segments() -> Result<()> {
    let mut line = Expr::parse("pwl(2*time,-2,4,0,1,1,3,2+1,-1)")?;
    let original = line.clone();
    line.compile_pwl();
    assert!(matches!(line, Expr::Pwl(..)));
    for t in [-2., -1., -0.5, 0., 0.125, 0.5, 1., 1.5, 2.] {
        assert_eq!(line.time_path(&[], t, &[]), original.time_path(&[], t, &[]));
    }
    assert_eq!(line.time_path(&[], 0., &[]), (1., 4.));
    assert_eq!(line.time_path(&[], 2., &[]), (-3., -4.));
    let mut wide = Expr::parse("pwl(time,-1e308,2,1e308,4)")?;
    wide.compile_pwl();
    assert_eq!(wide.eval_path(&[], 0., 1e308, &|_| 0.), (3., 1.));
    Ok(())
}

#[test]
fn pwl_keeps_moving_and_invalid_knots_on_the_checked_path() -> Result<()> {
    let mut live = Expr::parse("pwl(1,0,0,time,4,5,time)")?;
    live.compile_pwl();
    assert_eq!(live.time_path(&[], 2., &[]), (2., -1.));
    assert!(live.value(&[], 5.).is_nan());
    for knots in ["0,1,1,2,1,3", "0,1,1,2,-1,3", "0,1,1,2,2,1/0"] {
        let mut law = Expr::parse(&format!("if(time,pwl(0.5,{knots}),7)"))?;
        law.compile_pwl();
        assert_eq!(law.value(&[], 0.), 7.);
        assert!(law.value(&[], 1.).is_nan());
    }
    Ok(())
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
fn atan2_has_zero_slope_at_the_origin() -> Result<()> {
    let mut expr = Expr::parse("atan2(v(z),v(z))")?;
    expr.bind(&mut |_| Ok(Expr::Input(0)))?;
    assert_eq!(expr.eval(&[0.], 0., 0), (0., 0.));
    Ok(())
}

#[test]
fn logistic_tail_preserves_live_numerator_and_exponent_slopes() -> Result<()> {
    for den in ["1+exp(time)", "exp(time)+1"] {
        let expr = Expr::parse(&format!("(time+2)/({den})"))?;
        for t in [705_f64, 710., 746.] {
            let (value, slope) = expr.eval_path(&[], t, 2000., &|_| 0.);
            let h = detmath::exp(-t / 2.);
            assert_eq!(value, (t + 2.) * h * h);
            let expected = -(t + 1.) * 2000. * h * h;
            assert!((slope - expected).abs() <= 2e-15 * expected.abs() + f64::from_bits(1));
        }
    }
    assert!(Expr::parse("exp(time)")?.value(&[], 710.).is_nan());
    Ok(())
}

#[test]
fn tanh_slope_survives_saturation_and_large_chain_derivatives() -> Result<()> {
    let expr = Expr::parse("tanh(time)")?;
    for a in [0_f64, -0., 1e-9, -1e-9, 0.5, 19., -19., 25., -50., 350.] {
        for d in [1., -3.5, f64::MAX, -0.] {
            let (value, slope) = expr.eval_path(&[], a, d, &|_| 0.);
            assert_eq!(value.to_bits(), detmath::tanh(a).to_bits());
            let expected = d / detmath::cosh(a) / detmath::cosh(a);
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
        ("2**3^2", 64.),
        ("2**(3^2)", 512.),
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

#[test]
fn atan2_derivative_is_finite_at_origin() -> Result<()> {
    let f = Expr::parse("atan2(time,0)")?;
    assert_eq!(f.eval_path(&[], 0., 1., &|_| 0.), (0., 0.));
    let f = Expr::parse("atan2(time,2)")?;
    assert_eq!(f.eval_path(&[], 0., 1., &|_| 0.).1, 0.5);
    Ok(())
}

#[test]
fn nint_rounds_halfway_values_and_bounds_to_even() -> Result<()> {
    let expr = Expr::parse("nint(time)")?;
    for (time, expected) in [(0.5, 0.), (2.5, 2.), (-2.5, -2.), (1.5, 2.)] {
        assert_eq!(expr.value(&[], time), expected);
        let range = expr
            .bounds(&|_| unreachable!(), Bounds::point(time))
            .unwrap();
        assert_eq!((range.lo, range.hi), (expected, expected));
    }
    Ok(())
}

#[test]
fn spice_math_derivatives_and_ranges_follow_live_inputs() -> Result<()> {
    for (formula, slope) in [
        ("log10(time)", std::f64::consts::LOG10_E / 2.),
        ("atan(time)", 0.2),
        ("atan2(time,3)", 3. / 13.),
        ("atan2(3,time)", -3. / 13.),
        ("tan(time)", 1. / detmath::cos(2.).powi(2)),
        ("hypot(3,time*2)", 1.6),
        ("limit(10,0,time)", 1.),
        ("pwrs(-time,3)", -12.),
        ("sgn(time)", 0.),
        ("nint(time)", 0.),
    ] {
        let expr = Expr::parse(formula)?;
        let (value, derivative) = expr.eval_path(&[], 2., 1., &|_| 0.);
        assert!(
            (derivative - slope).abs() < 1e-12,
            "{formula}: {derivative}"
        );
        let bounds = expr
            .bounds(&|_| unreachable!(), Bounds::new(1.9, 2.1))
            .unwrap();
        assert!((bounds.lo..=bounds.hi).contains(&value), "{formula}");
    }
    for formula in ["log10(0)", "limit(2,3,1)"] {
        assert!(Expr::parse(formula)?.constant_value().is_err());
    }
    Ok(())
}
