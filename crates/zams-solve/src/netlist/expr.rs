//! Numeric expressions and dependency resolution within a SPICE parameter scope.
use super::{error, number, BTreeMap, Result};
use std::{
    collections::BTreeSet,
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};

type Values = BTreeMap<String, f64>;
pub(super) type Definitions = BTreeMap<String, String>;

/// Immutable bindings shared by declarations, instances and primitive cache keys.
#[derive(Clone, Default, PartialEq, Eq)]
pub(super) struct ScopedValues(Option<Arc<Frame>>);

struct Frame {
    parent: ScopedValues,
    local: Values,
    hash: u64,
}

impl ScopedValues {
    fn child(&self, local: Values) -> Self {
        if local.is_empty() {
            return self.clone();
        }
        // Hash only the new bindings. The parent's hash is already cached.
        let mut hasher = DefaultHasher::new();
        self.hash(&mut hasher);
        for (name, value) in &local {
            (name, value.to_bits()).hash(&mut hasher);
        }
        Self(Some(Arc::new(Frame {
            parent: self.clone(),
            local,
            hash: hasher.finish(),
        })))
    }

    fn get(&self, name: &str) -> Option<f64> {
        let mut next = self.0.as_deref();
        while let Some(frame) = next {
            if let Some(&value) = frame.local.get(name) {
                return Some(value);
            }
            next = frame.parent.0.as_deref();
        }
        None
    }

    /// The public deck exposes only the top-level parameters, once per point.
    pub(super) fn root_parameters(&self) -> Values {
        self.0.as_ref().map_or_else(Values::new, |frame| {
            debug_assert!(frame.parent.0.is_none());
            frame.local.clone()
        })
    }
}

impl Hash for ScopedValues {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.0.as_ref().map_or(0, |frame| frame.hash));
    }
}

// Hash collisions must never alias distinct specializations, including +/-0.
// Arc equality stops at the first shared ancestor.
impl PartialEq for Frame {
    fn eq(&self, other: &Self) -> bool {
        self.hash == other.hash
            && self.parent == other.parent
            && self.local.len() == other.local.len()
            && self
                .local
                .iter()
                .zip(&other.local)
                .all(|((k, v), (l, w))| k == l && v.to_bits() == w.to_bits())
    }
}
impl Eq for Frame {}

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

// Count only recursive edges. Flat sums and products use constant stack space.
pub(super) const MAX_EXPRESSION_DEPTH: usize = 128;

// A missing operand defers arithmetic until the resolver has visited all
// dependencies. Keep parsing siblings without substituting a numeric value.
type Operand = Option<f64>;

fn binary(a: Operand, b: Operand, op: impl FnOnce(f64, f64) -> f64) -> Result<Operand> {
    a.zip(b).map(|(x, y)| finite(op(x, y))).transpose()
}

struct Parser<'a, F> {
    rest: &'a str,
    lookup: F,
}

impl<F: FnMut(&str) -> Result<Operand>> Parser<'_, F> {
    fn eat(&mut self, token: &str) -> bool {
        self.rest = self.rest.trim_start();
        if let Some(rest) = self.rest.strip_prefix(token) {
            self.rest = rest;
            true
        } else {
            false
        }
    }
    fn comparison(&mut self, depth: usize) -> Result<Operand> {
        let lhs = self.sum(depth)?;
        if self.eat("==") {
            return binary(lhs, self.sum(depth)?, |a, b| f64::from(a == b));
        }
        Ok(lhs)
    }
    fn sum(&mut self, depth: usize) -> Result<Operand> {
        let mut v = self.product(depth)?;
        loop {
            if self.eat("+") {
                v = binary(v, self.product(depth)?, |a, b| a + b)?;
            } else if self.eat("-") {
                v = binary(v, self.product(depth)?, |a, b| a - b)?;
            } else {
                return Ok(v);
            }
        }
    }
    fn product(&mut self, depth: usize) -> Result<Operand> {
        let mut v = self.unary(depth)?;
        loop {
            if self.eat("*") {
                v = binary(v, self.unary(depth)?, |a, b| a * b)?;
            } else if self.eat("/") {
                let divisor = self.unary(depth)?;
                if divisor == Some(0.) {
                    return Err(error("division by zero in parameter expression"));
                }
                v = binary(v, divisor, |a, b| a / b)?;
            } else {
                return Ok(v);
            }
        }
    }
    fn unary(&mut self, depth: usize) -> Result<Operand> {
        // Every descent, including a grouped sum or function argument, passes here.
        if depth > MAX_EXPRESSION_DEPTH {
            return Err(error(format!(
                "parameter expression nesting exceeds maximum depth {MAX_EXPRESSION_DEPTH}"
            )));
        }
        if self.eat("-") {
            return Ok(self.unary(depth + 1)?.map(|v| -v));
        }
        if self.eat("+") {
            return self.unary(depth + 1);
        }
        let v = self.atom(depth)?;
        if self.eat("**") || self.eat("^") {
            binary(v, self.unary(depth + 1)?, f64::powf)
        } else {
            Ok(v)
        }
    }
    fn atom(&mut self, depth: usize) -> Result<Operand> {
        for (open, close) in [("(", ")"), ("{", "}"), ("'", "'")] {
            if self.eat(open) {
                let v = self.comparison(depth + 1)?;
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
            // The GF180 nominal wrappers declare mismatch draws even when
            // the multiplier is zero. Never sample from a solver worker.
            if s[..n].eq_ignore_ascii_case("agauss") && self.eat("(") {
                let mut mean = self.comparison(depth + 1)?;
                for _ in 0..2 {
                    if !self.eat(",") {
                        return Err(error("expected agauss(mean, deviation, sigma)"));
                    }
                    // Defer all three arguments together so a forward reference
                    // cannot hide errors in the deviation or sigma expression.
                    mean = self.comparison(depth + 1)?.and(mean);
                }
                if !self.eat(")") {
                    return Err(error("expected ) after agauss arguments"));
                }
                return match (self.lookup)("sw_stat_mismatch")? {
                    Some(0.) => Ok(mean),
                    None => Ok(None),
                    _ => Err(error(
                        "agauss requires disabled mismatch in nominal simulation",
                    )),
                };
            }
            let sqrt = s[..n].eq_ignore_ascii_case("sqrt");
            if (sqrt || s[..n].eq_ignore_ascii_case("int")) && self.eat("(") {
                let v = self.comparison(depth + 1)?;
                if !self.eat(")") {
                    return Err(error(format!(
                        "expression syntax: expected ) after {} argument",
                        &s[..n]
                    )));
                }
                return v
                    .map(|x| finite(if sqrt { x.sqrt() } else { x.trunc() }))
                    .transpose();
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
        .map(Some)
    }
}
fn evaluate_partial(s: &str, lookup: impl FnMut(&str) -> Result<Operand>) -> Result<Operand> {
    let mut parser = Parser { rest: s, lookup };
    let v = parser.comparison(0)?;
    if !parser.rest.is_empty() {
        return Err(error(format!("expression syntax near {:?}", parser.rest)));
    }
    Ok(v)
}
fn evaluate(s: &str, mut lookup: impl FnMut(&str) -> Result<f64>) -> Result<f64> {
    // Only the dependency walk can return a deferred operand.
    Ok(evaluate_partial(s, |name| lookup(name).map(Some))?.expect("all operands resolved"))
}

pub(super) fn value(s: &str, values: &ScopedValues) -> Result<f64> {
    evaluate(s, |name| {
        values
            .get(name)
            .ok_or_else(|| error(format!("undefined parameter {name}")))
    })
}
struct Resolver<'a> {
    lexical: &'a ScopedValues,
    caller: &'a ScopedValues,
    defaults: &'a Definitions,
    overrides: &'a Definitions,
    values: Values,
    origins: Option<&'a BTreeMap<String, super::SourceLine>>,
}
impl Resolver<'_> {
    // Evaluate a definition immediately if its operands are available.
    // Otherwise schedule all missing locals and evaluate it once more on
    // Finish. No parser frame survives the walk to a dependency.
    fn visit<'a>(&mut self, mut roots: impl Iterator<Item = &'a str>) -> Result<()> {
        enum Work<'a> {
            Visit(&'a str),
            Finish(&'a str),
        }

        let mut work = Vec::new();
        let mut active = BTreeSet::new();
        while let Some(item) = work.pop().or_else(|| roots.next().map(Work::Visit)) {
            let name = match item {
                Work::Visit(name) => {
                    if self.values.contains_key(name) {
                        continue;
                    }
                    active.insert(name);
                    name
                }
                Work::Finish(name) => name,
            };
            let override_expr = self.overrides.get(name);
            let expr = override_expr
                .or_else(|| self.defaults.get(name))
                .ok_or_else(|| error(format!("undefined parameter {name}")))?;
            let start = work.len();
            let value = evaluate_partial(expr, |key| {
                if override_expr.is_some() {
                    if let Some(v) = self.caller.get(key) {
                        return Ok(Some(v));
                    }
                }
                if let Some(&v) = self.values.get(key) {
                    return Ok(Some(v));
                }
                // Unresolved locals shadow lexical bindings. Only an edge
                // to the current path is a cycle, not a queued sibling.
                if let Some((key, _)) = self
                    .overrides
                    .get_key_value(key)
                    .or_else(|| self.defaults.get_key_value(key))
                {
                    if active.contains(key.as_str()) {
                        return Err(error(format!("circular .param dependency at {key}")));
                    }
                    work.push(Work::Visit(key));
                    return Ok(None);
                }
                self.lexical
                    .get(key)
                    .map(Some)
                    .ok_or_else(|| error(format!("undefined parameter {key}")))
            })
            .map_err(|e| {
                // Finish entries are the enclosing definitions. Rebuild the
                // location chain once, even for a long cycle.
                use std::fmt::Write;
                let Some(origins) = self.origins else {
                    return e;
                };
                let crate::api::AmsError::ProtocolViolation(reason) = e else {
                    return e;
                };
                let parents = work[..start].iter().filter_map(|item| match item {
                    Work::Finish(key) => Some(*key),
                    Work::Visit(_) => None,
                });
                let mut message = String::new();
                for key in parents.chain([name]) {
                    if let Some(loc) = origins
                        .get(key)
                        .filter(|_| !self.overrides.contains_key(key))
                    {
                        write!(message, "{loc}: ").unwrap();
                    }
                }
                message.push_str(&reason);
                error(message)
            })?;
            if let Some(v) = value {
                active.remove(name);
                self.values.insert(name.into(), v);
            } else {
                // Finish after all missing operands, in left-to-right order.
                work.push(Work::Finish(name));
                work[start..].reverse();
            }
        }
        Ok(())
    }
}
pub(super) fn definition_value(s: &str, defaults: &Definitions) -> Result<f64> {
    let empty = ScopedValues::default();
    let overrides = Definitions::new();
    let mut resolver = Resolver {
        lexical: &empty,
        caller: &empty,
        defaults,
        overrides: &overrides,
        values: Values::new(),
        origins: None,
    };
    evaluate(s, |name| {
        resolver.visit(std::iter::once(name))?;
        Ok(resolver.values[name])
    })
}

/// Caller names in override expressions refer to the caller's instance. Other
/// references resolve against the effective local definitions, including forward
/// references and overridden defaults.
pub(super) fn resolve(
    lexical: &ScopedValues,
    caller: &ScopedValues,
    defaults: &Definitions,
    overrides: &Definitions,
    origins: &BTreeMap<String, super::SourceLine>,
) -> Result<ScopedValues> {
    let mut resolver = Resolver {
        lexical,
        caller,
        defaults,
        overrides,
        values: Values::new(),
        origins: Some(origins),
    };
    resolver.visit(defaults.keys().chain(overrides.keys()).map(String::as_str))?;
    Ok(lexical.child(resolver.values))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nominal_mismatch_resolves_arguments_and_rejects_enabled_draws() -> Result<()> {
        let deck = "nominal\n.param sw_stat_mismatch=0 x=agauss(2,1/z,3) z=4";
        assert_eq!(crate::parse_spice_str(deck, None)?.parameters["x"], 2.);
        for (source, reason) in [
            (deck.replace("z=4", "z=0"), "division by zero"),
            (
                deck.replace("mismatch=0", "mismatch=1"),
                "disabled mismatch",
            ),
        ] {
            let err = crate::parse_spice_str(&source, None).unwrap_err();
            assert!(err.to_string().contains(reason), "{err}");
        }
        Ok(())
    }

    #[test]
    fn deep_expressions_report_the_parameter_line() {
        for (open, close) in [
            ("(", ")"),
            ("{", "}"),
            ("sqrt(", ")"),
            ("-", ""),
            ("+", ""),
            ("1^", ""),
            ("1**", ""),
        ] {
            let expr = format!("{}1{}", open.repeat(10_000), close.repeat(10_000));
            let text = format!("depth\n.param x={expr}");
            let err = crate::parse_spice_str(&text, None).unwrap_err().to_string();
            assert!(
                err.contains("<input>:2: parameter expression nesting exceeds maximum depth"),
                "{open}: {err}"
            );
        }
    }

    #[test]
    fn flat_operators_do_not_exhaust_the_nesting_budget() -> Result<()> {
        let group = format!(
            "{}0{}",
            "(".repeat(MAX_EXPRESSION_DEPTH),
            ")".repeat(MAX_EXPRESSION_DEPTH)
        );
        let expr = format!("{group}{}", "+1".repeat(1000));
        assert_eq!(value(&expr, &ScopedValues::default())?, 1000.);
        Ok(())
    }

    #[test]
    fn six_hundred_forward_dependencies_preserve_signed_zero() -> Result<()> {
        let mut defs = Definitions::new();
        for i in 0..600 {
            defs.insert(format!("p{i}"), format!("{{p{}*1}}", i + 1));
        }
        defs.insert("p600".into(), "-0.0".into());
        // A queued sibling can also be a dependency of an earlier operand.
        defs.insert("a".into(), "sqrt(b)/c+p0".into());
        defs.insert("b".into(), "c**2".into());
        defs.insert("c".into(), "3".into());
        let empty = ScopedValues::default();
        let values = resolve(&empty, &empty, &defs, &Definitions::new(), &BTreeMap::new())?;
        assert_eq!(values.get("a"), Some(1.));
        assert_eq!(values.get("p0").unwrap().to_bits(), (-0.0f64).to_bits());
        assert_eq!(
            definition_value("p0", &defs)?.to_bits(),
            (-0.0f64).to_bits()
        );
        Ok(())
    }

    #[test]
    fn cycle_locations_exclude_queued_siblings() {
        let text = "params\n.param a=b+c\n.param b=a\n.param c=1";
        let err = crate::parse_spice_str(text, None).unwrap_err().to_string();
        assert!(
            err.ends_with("<input>:2: <input>:3: circular .param dependency at a"),
            "{err}"
        );
    }

    #[test]
    fn retained_instance_scopes_share_the_parent_table() -> Result<()> {
        let empty = ScopedValues::default();
        let parent = empty.child((0..1000).map(|i| (format!("p{i}"), i as f64)).collect());
        let root = parent.0.as_ref().unwrap();
        let weak = Arc::downgrade(root);
        let mut keys = std::collections::HashSet::new();
        for i in 0..1000 {
            let overrides = Definitions::from([("p0".into(), i.to_string())]);
            let child = resolve(
                &parent,
                &parent,
                &Definitions::new(),
                &overrides,
                &BTreeMap::new(),
            )?;
            let frame = child.0.as_ref().unwrap();
            assert!(Arc::ptr_eq(frame.parent.0.as_ref().unwrap(), root));
            assert_eq!(frame.local.len(), 1);
            assert_eq!(child.get("p0"), Some(i as f64));
            assert_eq!(child.get("p999"), Some(999.));
            assert!(keys.insert(child));
        }
        // One shared table and one local binding per distinct cache key.
        assert_eq!(Arc::strong_count(root), 1001);
        drop(parent);
        drop(keys);
        assert!(weak.upgrade().is_none());
        Ok(())
    }
}
