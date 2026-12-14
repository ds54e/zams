//! Numeric expressions and dependency resolution within a SPICE parameter scope.
use super::{error, number, BTreeMap, Result};
use std::collections::BTreeSet;

pub(super) type Values = BTreeMap<String, f64>;
pub(super) type Definitions = BTreeMap<String, String>;

// A bare source sweep binds a DC literal on the element. Only the other
// axes participate in parameter lookup and dependency resolution.
pub(super) fn sweep_bindings(
    coordinates: &Values,
    sources: &[String],
) -> (Definitions, Definitions) {
    coordinates
        .iter()
        .map(|(name, value)| (name.clone(), value.to_string()))
        .partition(|(name, _)| sources.contains(name))
}

fn finite(v: f64) -> Result<f64> {
    if v.is_finite() {
        Ok(v)
    } else {
        Err(error("non-finite parameter expression"))
    }
}

struct Parser<'a, F> {
    rest: &'a str,
    lookup: F,
}

impl<F: FnMut(&str) -> Result<f64>> Parser<'_, F> {
    fn eat(&mut self, token: &str) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(rest) = self.rest.strip_prefix(token) {
            self.rest = rest;
            true
        } else {
            false
        }
    }
    fn sum(&mut self) -> Result<f64> {
        let mut v = self.product()?;
        loop {
            if self.eat("+") {
                v = finite(v + self.product()?)?
            } else if self.eat("-") {
                v = finite(v - self.product()?)?
            } else {
                return Ok(v);
            }
        }
    }
    fn product(&mut self) -> Result<f64> {
        let mut v = self.unary()?;
        loop {
            if self.eat("*") {
                v = finite(v * self.unary()?)?
            } else if self.eat("/") {
                let divisor = self.unary()?;
                if divisor == 0. {
                    return Err(error("division by zero in parameter expression"));
                }
                v = finite(v / divisor)?;
            } else {
                return Ok(v);
            }
        }
    }
    fn unary(&mut self) -> Result<f64> {
        if self.eat("-") {
            return Ok(-self.unary()?);
        }
        if self.eat("+") {
            return self.unary();
        }
        let v = self.atom()?;
        if self.eat("**") || self.eat("^") {
            finite(v.powf(self.unary()?))
        } else {
            Ok(v)
        }
    }
    fn atom(&mut self) -> Result<f64> {
        for (open, close) in [("(", ")"), ("{", "}"), ("'", "'")] {
            if self.eat(open) {
                let v = self.sum()?;
                if !self.eat(close) {
                    return Err(error(format!("expression syntax: expected {close}")));
                }
                return Ok(v);
            }
        }
        let s = self.rest;
        let bytes = s.as_bytes();
        if bytes
            .first()
            .is_some_and(|b| b.is_ascii_alphabetic() || *b == b'_')
        {
            let n = bytes
                .iter()
                .take_while(|b| b.is_ascii_alphanumeric() || **b == b'_')
                .count();
            self.rest = &s[n..];
            let sqrt = s[..n].eq_ignore_ascii_case("sqrt");
            if (sqrt || s[..n].eq_ignore_ascii_case("int")) && self.eat("(") {
                let v = self.sum()?;
                if !self.eat(")") {
                    return Err(error(format!(
                        "expression syntax: expected ) after {} argument",
                        &s[..n]
                    )));
                }
                return finite(if sqrt { v.sqrt() } else { v.trunc() });
            }
            if s[..n].parse::<f64>().is_ok_and(|v| !v.is_finite()) {
                return Err(error("non-finite parameter expression"));
            }
            return (self.lookup)(&s[..n].to_ascii_lowercase());
        }
        let mut n = bytes
            .iter()
            .take_while(|b| b.is_ascii_digit() || **b == b'.')
            .count();
        if n == 0 {
            return Err(error(format!(
                "expression syntax: expected operand near {s:?}"
            )));
        }
        if matches!(bytes.get(n), Some(b'e' | b'E')) {
            n += 1;
            n += usize::from(matches!(bytes.get(n), Some(b'+' | b'-')));
            n += bytes[n..].iter().take_while(|b| b.is_ascii_digit()).count();
        }
        n += bytes[n..]
            .iter()
            .take_while(|b| b.is_ascii_alphabetic())
            .count();
        self.rest = &s[n..];
        finite(
            number(&s[..n])
                .map_err(|_| error(format!("expression syntax: invalid number {}", &s[..n])))?,
        )
    }
}
fn evaluate(s: &str, lookup: impl FnMut(&str) -> Result<f64>) -> Result<f64> {
    let mut parser = Parser { rest: s, lookup };
    let v = parser.sum()?;
    if !parser.rest.is_empty() {
        return Err(error(format!("expression syntax near {:?}", parser.rest)));
    }
    Ok(v)
}
pub(super) fn value(s: &str, values: &Values) -> Result<f64> {
    evaluate(s, |name| {
        values
            .get(name)
            .copied()
            .ok_or_else(|| error(format!("undefined parameter {name}")))
    })
}
struct Resolver<'a> {
    caller: &'a Values,
    defaults: &'a Definitions,
    overrides: &'a Definitions,
    values: Values,
    active: BTreeSet<String>,
    origins: Option<&'a BTreeMap<String, super::SourceLine>>,
}
impl Resolver<'_> {
    fn visit(&mut self, name: &str) -> Result<f64> {
        if let Some(v) = self.values.get(name) {
            return Ok(*v);
        }
        let override_expr = self.overrides.get(name);
        let expr = override_expr
            .or_else(|| self.defaults.get(name))
            .ok_or_else(|| error(format!("undefined parameter {name}")))?;
        if !self.active.insert(name.into()) {
            return Err(error(format!("circular .param dependency at {name}")));
        }
        let v = evaluate(expr, |key| {
            if override_expr.is_some() {
                if let Some(v) = self.caller.get(key) {
                    return Ok(*v);
                }
            }
            self.visit(key)
        })
        .map_err(|e| {
            let origin = self
                .origins
                .and_then(|m| m.get(name))
                .filter(|_| override_expr.is_none());
            super::located(origin, e)
        })?;
        self.active.remove(name);
        self.values.insert(name.into(), v);
        Ok(v)
    }
}
pub(super) fn definition_value(s: &str, defaults: &Definitions) -> Result<f64> {
    let caller = Values::new();
    let overrides = Definitions::new();
    let mut resolver = Resolver {
        caller: &caller,
        defaults,
        overrides: &overrides,
        values: Values::new(),
        origins: None,
        active: BTreeSet::new(),
    };
    evaluate(s, |name| resolver.visit(name))
}

/// Caller names in override expressions refer to the caller's instance. Other
/// references resolve against the effective local definitions, including forward
/// references and overridden defaults.
pub(super) fn resolve(
    lexical: &Values,
    caller: &Values,
    defaults: &Definitions,
    overrides: &Definitions,
    origins: &BTreeMap<String, super::SourceLine>,
) -> Result<Values> {
    let mut resolver = Resolver {
        caller,
        defaults,
        overrides,
        values: lexical.clone(),
        origins: Some(origins),
        active: BTreeSet::new(),
    };
    for key in defaults.keys().chain(overrides.keys()) {
        resolver.values.remove(key);
    }
    for key in defaults.keys().chain(overrides.keys()) {
        resolver.visit(key)?;
    }
    Ok(resolver.values)
}
