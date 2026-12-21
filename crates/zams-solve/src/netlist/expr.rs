//! Numeric expressions and dependency resolution within a SPICE parameter scope.
use super::{error, number, BTreeMap, Result};
use std::{
    collections::BTreeSet,
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};

type Values = BTreeMap<String, f64>;

// Headers are collected from the assignment list in card order. Keep that
// order separate from the sorted map used for deterministic dependency walks.
// Body declarations and sweep bindings have no argument precedence.
#[derive(Default)]
pub(super) struct Definitions {
    expressions: BTreeMap<String, String>,
    positions: BTreeMap<String, usize>,
}

impl Definitions {
    pub(super) fn new() -> Self {
        Self::default()
    }

    // An implicit M is an instance argument too. It can use an earlier
    // override, but must not introduce a binding in the callee's body.
    pub(super) fn multiplier(
        &self,
        rhs: &str,
        caller: &ScopedValues,
        child: &ScopedValues,
    ) -> Result<f64> {
        evaluate(rhs, |key| {
            if !self.precedes(key, "m") {
                if let Some(value) = caller.get(key) {
                    return Ok(value);
                }
            }
            self.get(key)
                .and_then(|_| child.get(key))
                .ok_or_else(|| error(format!("undefined parameter {key}")))
        })
    }

    fn precedes(&self, key: &str, formal: &str) -> bool {
        matches!((self.positions.get(key), self.positions.get(formal)),
            (Some(i), Some(j)) if i < j && self.contains_key(key))
    }
}

impl FromIterator<(String, String)> for Definitions {
    fn from_iter<T: IntoIterator<Item = (String, String)>>(iter: T) -> Self {
        let mut defs = Self::new();
        for (i, (key, rhs)) in iter.into_iter().enumerate() {
            defs.positions.insert(key.clone(), i);
            defs.expressions.insert(key, rhs);
        }
        defs
    }
}

impl Extend<(String, String)> for Definitions {
    fn extend<T: IntoIterator<Item = (String, String)>>(&mut self, iter: T) {
        self.expressions.extend(iter);
    }
}

impl std::ops::Deref for Definitions {
    type Target = BTreeMap<String, String>;

    fn deref(&self) -> &Self::Target {
        &self.expressions
    }
}

impl std::ops::DerefMut for Definitions {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.expressions
    }
}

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
    // Inactive branches are parsed for syntax only. In particular, they
    // must not enqueue dependencies on the resolver's active path.
    active: bool,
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
    fn expression(&mut self, depth: usize) -> Result<Operand> {
        let mut v = self.conjunction(depth)?;
        while self.eat("||") {
            let active = self.active;
            self.active = active && v == Some(0.);
            let rhs = self.conjunction(depth)?;
            self.active = active;
            v = match v {
                Some(0.) => rhs.map(|x| f64::from(x != 0.)),
                Some(_) => Some(1.),
                None => None,
            };
        }
        if self.eat("?") {
            return self.branches(v, ":", depth + 1);
        }
        Ok(v)
    }

    fn branches(&mut self, test: Operand, separator: &str, depth: usize) -> Result<Operand> {
        // With a deferred condition, defer both arms until the next visit.
        let active = self.active;
        self.active = active && test.is_some_and(|x| x != 0.);
        let yes = self.expression(depth)?;
        if !self.eat(separator) {
            return Err(error(format!(
                "expression syntax: expected {separator} in conditional"
            )));
        }
        self.active = active && test == Some(0.);
        let no = self.expression(depth)?;
        self.active = active;
        Ok(test.and_then(|x| if x != 0. { yes } else { no }))
    }

    fn conjunction(&mut self, depth: usize) -> Result<Operand> {
        let mut v = self.comparison(depth)?;
        while self.eat("&&") {
            let active = self.active;
            self.active = active && v.is_some_and(|x| x != 0.);
            let rhs = self.comparison(depth)?;
            self.active = active;
            v = match v {
                Some(0.) => Some(0.),
                Some(_) => rhs.map(|x| f64::from(x != 0.)),
                None => None,
            };
        }
        Ok(v)
    }

    fn comparison(&mut self, depth: usize) -> Result<Operand> {
        let mut lhs = self.sum(depth)?;
        loop {
            let op: fn(f64, f64) -> bool = if self.eat("==") {
                |a, b| a == b
            } else if self.eat("!=") {
                |a, b| a != b
            } else if self.eat("<=") {
                |a, b| a <= b
            } else if self.eat(">=") {
                |a, b| a >= b
            } else if self.eat("<") {
                |a, b| a < b
            } else if self.eat(">") {
                |a, b| a > b
            } else {
                return Ok(lhs);
            };
            lhs = binary(lhs, self.sum(depth)?, |a, b| f64::from(op(a, b)))?;
        }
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
    fn function(&mut self, name: &str, depth: usize) -> Result<Operand> {
        let first = self.expression(depth)?;
        let result = match name {
            "if" => {
                if !self.eat(",") {
                    return Err(error("expected if(condition, true, false)"));
                }
                self.branches(first, ",", depth)?
            }
            "agauss" => {
                // The GF180 nominal wrappers declare mismatch draws even when
                // the multiplier is zero. Validate all arguments without sampling.
                let mut mean = first;
                for _ in 0..2 {
                    if !self.eat(",") {
                        return Err(error("expected agauss(mean, deviation, sigma)"));
                    }
                    mean = self.expression(depth)?.and(mean);
                }
                if !self.active {
                    None
                } else {
                    match (self.lookup)("sw_stat_mismatch")? {
                        Some(0.) => mean,
                        None => None,
                        _ => {
                            return Err(error(
                                "agauss requires disabled mismatch in nominal simulation",
                            ))
                        }
                    }
                }
            }
            "limit" => {
                if !self.eat(",") {
                    return Err(error("expected limit(value, lower, upper)"));
                }
                let lo = self.expression(depth)?;
                if !self.eat(",") {
                    return Err(error("expected limit(value, lower, upper)"));
                }
                let hi = self.expression(depth)?;
                match (first, lo, hi) {
                    (Some(x), Some(lo), Some(hi)) if lo <= hi => Some(x.clamp(lo, hi)),
                    (Some(_), Some(_), Some(_)) => return Err(error("invalid limit bounds")),
                    _ => None,
                }
            }
            "pwr" | "pwrs" | "pow" | "atan2" | "hypot" | "min" | "max" => {
                let op: fn(f64, f64) -> f64 = match name {
                    "pwr" => |x, y| x.abs().powf(y),
                    "pwrs" => |x, y| x.abs().powf(y).copysign(x),
                    "pow" => f64::powf,
                    "atan2" => f64::atan2,
                    "hypot" => f64::hypot,
                    "min" => f64::min,
                    _ => f64::max,
                };
                if !self.eat(",") {
                    return Err(error(format!("expected second argument for {name}")));
                }
                let mut v = binary(first, self.expression(depth)?, op)?;
                while matches!(name, "min" | "max") && self.eat(",") {
                    v = binary(v, self.expression(depth)?, op)?;
                }
                v
            }
            _ => {
                let op: fn(f64) -> f64 = match name {
                    "sqrt" => f64::sqrt,
                    "abs" => f64::abs,
                    "sgn" => |x| if x == 0. { 0. } else { x.signum() },
                    "int" => f64::trunc,
                    "nint" => f64::round,
                    "floor" => f64::floor,
                    "ceil" => f64::ceil,
                    "ln" | "log" => f64::ln,
                    "log10" => f64::log10,
                    "exp" => f64::exp,
                    "sin" => f64::sin,
                    "cos" => f64::cos,
                    "tan" => f64::tan,
                    "atan" => f64::atan,
                    "tanh" => f64::tanh,
                    _ => return Err(error(format!("unknown expression function {name}"))),
                };
                first.map(|x| finite(op(x))).transpose()?
            }
        };
        if !self.eat(")") {
            return Err(error(format!(
                "expression syntax: expected ) after {name} arguments"
            )));
        }
        Ok(result)
    }
    fn atom(&mut self, depth: usize) -> Result<Operand> {
        for (open, close) in [("(", ")"), ("{", "}"), ("'", "'")] {
            if self.eat(open) {
                let v = self.expression(depth + 1)?;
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
            if self.eat("(") {
                return self.function(&s[..n].to_ascii_lowercase(), depth + 1);
            }
            if !self.active {
                return Ok(None);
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
        let v = number(&s[..n])
            .map_err(|_| error(format!("expression syntax: invalid number {}", &s[..n])))?;
        self.active.then(|| finite(v)).transpose()
    }
}
fn evaluate_partial(s: &str, lookup: impl FnMut(&str) -> Result<Operand>) -> Result<Operand> {
    let mut parser = Parser {
        rest: s,
        lookup,
        active: true,
    };
    let v = parser.expression(0)?;
    if !parser.rest.is_empty() {
        return Err(error(format!("expression syntax near {:?}", parser.rest)));
    }
    Ok(v)
}
fn evaluate(s: &str, mut lookup: impl FnMut(&str) -> Result<f64>) -> Result<f64> {
    // Only the dependency walk can return a deferred operand.
    evaluate_partial(s, |name| lookup(name).map(Some))?
        .ok_or_else(|| error("unresolved parameter expression"))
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
    // Otherwise schedule missing locals and retry on Finish. A newly
    // resolved condition can expose more dependencies on the next pass.
    // No parser frame survives the walk to a dependency.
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
                if override_expr.is_some() && !self.overrides.precedes(key, name) {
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

/// Earlier arguments shadow the caller in an override expression. Self and
/// forward references still see the caller first, then the local definitions.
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
    fn power_precedence_and_spice_functions() -> Result<()> {
        let values = ScopedValues::default().child([("x".into(), 2.)].into());
        for (expr, expected) in [
            ("-x**2", -4.),
            ("(-x)^2", 4.),
            ("2^-2**2", 0.0625),
            ("2**3^2", 512.),
            ("2^3**2", 512.),
            ("PWRS(-x,2)", -4.),
            ("pwr(-x,3)", 8.),
            ("pwrs(-4,.5)", -2.),
            ("pow(-2,3)", -8.),
            ("sgn(-0)", 0.),
            ("sgn(-x)-SGN(x)", -2.),
            ("limit(12,0,3)", 3.),
            ("limit(-3,0,2)", 0.),
            ("limit(x,1,3)", 2.),
            ("max(1,min(5,x,7),-1)", 2.),
            ("int(-1.9)", -1.),
            ("nint(-1.5)", -2.),
            ("floor(-1.2)", -2.),
            ("ceil(-1.2)", -1.),
            ("atan2(1,0)", std::f64::consts::FRAC_PI_2),
            ("hypot(3,4)", 5.),
            ("log(10)", 10_f64.ln()),
            ("ln(2)", 2_f64.ln()),
            ("log10(100)", 2.),
        ] {
            assert_eq!(value(expr, &values)?, expected, "{expr}");
        }
        Ok(())
    }

    #[test]
    fn guard_dependencies_follow_only_the_selected_branch() -> Result<()> {
        let deck = crate::parse_spice_str(
            "conditional
             .param a={z ? a : y ? b : missing} b={z ? 1/0 : c} c=7 y=1 z=0
             .param d={y ? z ? 3 : 4 : 5} e=if(z,log(-1),max(a,d))
             .param f={0 && missing || a>=b && b!=0 ? 8 : 1/0}",
            None,
        )?;
        for (name, expected) in [("a", 7.), ("d", 4.), ("e", 7.), ("f", 8.)] {
            assert_eq!(deck.parameters[name], expected);
        }
        let cycle = crate::parse_spice_str("cycle\n.param a={z ? b : 0} b=a z=1", None);
        assert!(cycle.unwrap_err().to_string().contains("circular .param"));
        Ok(())
    }

    #[test]
    fn invalid_functions_and_conditionals_are_errors() {
        for expr in [
            "sqrt()",
            "hypot(1)",
            "max(1,)",
            "pwr(2,3,4)",
            "log(-1)",
            "log10(0)",
            "limit(1,3,2)",
            "limit(1,2)",
            "sgn(0/0)",
            "pow(-1,.5)",
            "pwrs(0,-1)",
            "1 ? 2",
            "1 ? 2 : ",
            "0 ? (1+) : 3",
            "if(0, sqrt(,1), 2)",
            "if(1,2,3,4)",
        ] {
            assert!(value(expr, &ScopedValues::default()).is_err(), "{expr}");
        }
    }

    #[test]
    fn long_conditional_cycle_uses_the_dependency_worklist() {
        let mut defs = Definitions::new();
        for i in 0..10_000 {
            defs.insert(format!("p{i}"), format!("1 ? p{} : 0", i + 1));
        }
        defs.insert("p10000".into(), "p0".into());
        let err = definition_value("p0", &defs).unwrap_err();
        assert!(err.to_string().contains("circular .param dependency at p0"));
    }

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
            ("max(1,", ")"),
            ("1?1:", ""),
            ("1?", ":0"),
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
            let overrides = [("p0".into(), i.to_string())].into_iter().collect();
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
