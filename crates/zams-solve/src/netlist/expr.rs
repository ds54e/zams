//! Numeric expressions and dependency resolution within a SPICE parameter scope.
use super::{error, BTreeMap, Result};
use crate::expr as core;
use std::{
    borrow::Cow,
    collections::BTreeSet,
    hash::{DefaultHasher, Hash, Hasher},
    sync::Arc,
};

type Values = BTreeMap<String, f64>;

impl super::SpiceTemplate {
    /// Map numeric micro scales to ASCII u. Preserve physical units for
    /// the caller's dialect or measurement parser to check further.
    pub fn normalize_micro_suffixes(text: &str) -> Result<Cow<'_, str>> {
        micro_suffixes(text, true)
    }
}

// The solver's SPICE parser takes a scale alone. Preserve the decimal
// spelling for raw stamp rounding and skip names, probes and quoted paths.
pub(super) fn micro_suffixes(text: &str, keep_units: bool) -> Result<Cow<'_, str>> {
    if text.is_ascii() {
        return Ok(Cow::Borrowed(text));
    }
    let mut rest = text;
    let mut out = String::new();
    let mut start = 0;
    while let Some(c) = rest.chars().next() {
        if c.is_ascii_digit()
            || (c == '.' && rest.as_bytes().get(1).is_some_and(u8::is_ascii_digit))
        {
            let (literal, tail) = rest.split_at(core::numeric_token_len(rest));
            rest = tail;
            if !tail.starts_with(|c: char| !c.is_ascii() && !c.is_whitespace()) {
                continue;
            }
            let invalid = || {
                let suffix = tail
                    .split(|c: char| c.is_whitespace() || c.is_ascii_punctuation())
                    .next()
                    .unwrap();
                error(format!(
                    "unsupported non-ASCII numeric suffix in {literal}{suffix}"
                ))
            };
            let Some(unit) = tail.strip_prefix(['µ', 'μ']) else {
                return Err(invalid());
            };
            if core::scale(literal).is_none_or(|(n, _, _)| n != literal) {
                return Err(invalid());
            }
            let after = unit.trim_start_matches(|c: char| c.is_ascii_alphabetic());
            let letters = unit[..unit.len() - after.len()].to_ascii_lowercase();
            // In addition to SPICE units, accept farads and metres (µF, µm).
            if !(matches!(letters.as_str(), "" | "f" | "m")
                || core::UNITS.contains(&letters.as_str()))
                || after.starts_with(|c: char| !c.is_ascii() && !c.is_whitespace())
            {
                return Err(invalid());
            }
            out.push_str(&text[start..text.len() - tail.len()]);
            out.push('u');
            start = text.len() - if keep_units { unit.len() } else { after.len() };
            rest = after;
        } else if c.is_alphabetic() || c == '_' {
            // The core lexer recognizes ASCII identifiers and probe calls.
            // Preserve any Unicode name too, including digits within it.
            rest = rest[core::identifier_or_probe_len(rest)..]
                .trim_start_matches(|c: char| c.is_alphanumeric() || c == '_');
        } else if c == '"' {
            rest = rest[1..].split_once('"').map_or("", |(_, tail)| tail);
        } else {
            rest = &rest[c.len_utf8()..];
        }
    }
    if start == 0 {
        return Ok(Cow::Borrowed(text));
    }
    out.push_str(&text[start..]);
    Ok(Cow::Owned(out))
}

// Shared by syntax classification and dependency tracking. A draw can
// appear behind several parameter aliases or in a nominal-only model.
pub(super) fn instance_dependent(name: &str) -> bool {
    matches!(
        name,
        "agauss"
            | "gauss"
            | "aunif"
            | "unif"
            | "limit"
            | "rand"
            | "random"
            | "randn"
            | "urand"
            | "sgauss"
            | "sunif"
            | "white"
            | "time"
            | "temper"
            | "hertz"
    ) || name.starts_with("mc")
}

// Headers are collected from the assignment list in card order. Keep that
// order separate from the sorted map used for deterministic dependency walks.
// Body declarations and sweep bindings have no argument precedence.
#[derive(Clone, Default, PartialEq)]
pub(super) struct Definitions {
    expressions: BTreeMap<String, String>,
    positions: BTreeMap<String, usize>,
    // Part of equality so adjacent mixed-language calls cannot share a
    // resolution when the same argument text has different scoping rules.
    pub(super) spectre_call: bool,
}

impl Definitions {
    pub(super) fn new() -> Self {
        Self::default()
    }

    pub(super) fn append_locals(&mut self, locals: &mut Self) {
        // A body .param replacing a formal is no longer a header default.
        // Its self-references must still trigger the normal cycle check.
        self.positions.retain(|name, _| !locals.contains_key(name));
        self.expressions.append(&mut locals.expressions);
    }

    // An implicit M is an instance argument too. It can use an earlier
    // override, but must not introduce a binding in the callee's body.
    pub(super) fn multiplier(
        &self,
        rhs: &str,
        caller: &ScopedValues,
        child: &ScopedValues,
    ) -> Result<f64> {
        // Implicit M scales elements only. It never binds a parameter in the child.
        if self.spectre_call {
            return value(rhs, caller);
        }
        evaluate(rhs, &mut false, |key, tainted, implicit| {
            if !self.precedes(key, "m") {
                if let Some(value) = caller.lookup(key, tainted) {
                    return Ok(value);
                }
            }
            self.get(key)
                .and_then(|_| child.lookup(key, tainted))
                .or(caller.mismatch_default(implicit))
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
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct ScopedValues {
    frame: Option<Arc<Frame>>,
    nominal_study: bool,
}

#[derive(Debug)]
struct Frame {
    parent: ScopedValues,
    local: Values,
    tainted: BTreeSet<String>,
    hash: u64,
}

impl ScopedValues {
    pub(super) fn nominal_study() -> Self {
        Self {
            frame: None,
            nominal_study: true,
        }
    }

    fn mismatch_default(&self, implicit: bool) -> Option<f64> {
        (implicit && self.nominal_study).then_some(0.)
    }

    fn child(&self, local: Values, tainted: BTreeSet<String>) -> Self {
        if local.is_empty() {
            return self.clone();
        }
        // Hash only the new bindings. The parent's hash is already cached.
        let mut hasher = DefaultHasher::new();
        self.hash(&mut hasher);
        for (name, value) in &local {
            (name, value.to_bits()).hash(&mut hasher);
        }
        tainted.hash(&mut hasher);
        Self {
            frame: Some(Arc::new(Frame {
                parent: self.clone(),
                local,
                tainted,
                hash: hasher.finish(),
            })),
            nominal_study: self.nominal_study,
        }
    }

    pub(super) fn has_tainted_locals(&self, implicit_temp: bool) -> bool {
        self.frame.as_ref().is_some_and(|frame| {
            // Scalar .temp installs temp=temper at the root. Keep the
            // provenance on reads, but don't disqualify an unrelated cell
            // just for inheriting this alias. A tainted temper, any other
            // dependency or a shadowing frame still prevents reuse.
            !frame.tainted.is_empty()
                && !(implicit_temp
                    && frame.parent.frame.is_none()
                    && frame.tainted.len() == 1
                    && frame.tainted.contains("temp"))
        })
    }

    pub(super) fn nominal_mismatch(&self) -> bool {
        let mut tainted = false;
        ["mc_mm_switch", "mc_pr_switch", "sw_stat_mismatch"]
            .iter()
            .all(|key| self.lookup(key, &mut tainted) == Some(0.))
            && self.lookup("sw_stat_global", &mut tainted).unwrap_or(0.) == 0.
            && !tainted
    }

    pub(super) fn contains_key(&self, name: &str) -> bool {
        self.lookup(name, &mut false).is_some()
    }

    fn require(&self, name: &str, tainted: &mut bool, implicit: bool) -> Result<f64> {
        self.lookup(name, tainted)
            .or(self.mismatch_default(implicit))
            .ok_or_else(|| error(format!("undefined parameter {name}")))
    }

    // Follow the same shadowing rules for provenance as for the value.
    fn lookup(&self, name: &str, tainted: &mut bool) -> Option<f64> {
        let mut next = self.frame.as_deref();
        while let Some(frame) = next {
            if let Some(&value) = frame.local.get(name) {
                *tainted |= frame.tainted.contains(name);
                return Some(value);
            }
            next = frame.parent.frame.as_deref();
        }
        // Implicit operands are not user declarations or device overrides.
        match name {
            "pi" => Some(std::f64::consts::PI),
            "temper" => Some(27.),
            _ => None,
        }
    }

    /// The public deck exposes only the top-level parameters, once per point.
    pub(super) fn root_parameters(&self) -> Values {
        self.frame.as_ref().map_or_else(Values::new, |frame| {
            debug_assert!(frame.parent.frame.is_none());
            frame.local.clone()
        })
    }
}

impl Hash for ScopedValues {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.nominal_study.hash(state);
        state.write_u64(self.frame.as_ref().map_or(0, |frame| frame.hash));
    }
}

// Hash collisions must never alias distinct specializations, including +/-0.
// Arc equality stops at the first shared ancestor.
impl PartialEq for Frame {
    fn eq(&self, other: &Self) -> bool {
        self.hash == other.hash
            && self.parent == other.parent
            && self.tainted == other.tainted
            && self.local.len() == other.local.len()
            && self
                .local
                .iter()
                .zip(&other.local)
                .all(|((k, v), (l, w))| k == l && v.to_bits() == w.to_bits())
    }
}
impl Eq for Frame {}

// A bare element sweep binds the literal on the device. Only the other
// axes participate in parameter lookup and dependency resolution.
pub(super) fn sweep_bindings(
    coordinates: &Values,
    elements: &[String],
) -> (Definitions, Definitions) {
    coordinates
        .iter()
        .map(|(name, value)| (name.clone(), value.to_string()))
        .partition(|(name, _)| elements.contains(name))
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
    tainted: &'a mut bool,
    // Inactive branches are parsed for syntax only. In particular, they
    // must not enqueue dependencies on the resolver's active path.
    active: bool,
}

impl<F: FnMut(&str, &mut bool, bool) -> Result<Operand>> Parser<'_, F> {
    fn parse(&mut self, min: u8, depth: usize) -> Result<Operand> {
        if depth > MAX_EXPRESSION_DEPTH {
            return Err(error(format!(
                "parameter expression nesting exceeds maximum depth {MAX_EXPRESSION_DEPTH}"
            )));
        }
        let mut lhs = if let Some((op, prec)) = core::prefix(&mut self.rest, min) {
            self.parse(prec, depth + 1)?.map(core::unary(op).unwrap())
        } else {
            self.atom(depth)?
        };
        // Retain the power-chain budget even though powers now fold in a loop.
        let mut power_depth = depth;
        while let Some((op, rhs_min)) = core::infix(&mut self.rest, min, false) {
            power_depth = if matches!(op, "^" | "**") {
                power_depth + 1
            } else {
                depth
            };
            let active = self.active;
            let skip = match op {
                "&&" => lhs.is_none_or(|v| v == 0.),
                "||" => lhs != Some(0.),
                _ => false,
            };
            self.active &= !skip;
            let rhs = self.parse(rhs_min, power_depth)?;
            self.active = active;
            if skip {
                lhs = lhs.map(|x| f64::from(x != 0.));
            } else {
                if matches!(op, "/" | "%") && rhs == Some(0.) {
                    return Err(error("division by zero in parameter expression"));
                }
                lhs = binary(lhs, rhs, core::binary(op).unwrap())?;
            }
        }
        if min == 0 && core::take(&mut self.rest, "?") {
            return self.branches(lhs, ":", depth + 1);
        }
        Ok(lhs)
    }

    fn branches(&mut self, test: Operand, separator: &str, depth: usize) -> Result<Operand> {
        // With a deferred condition, defer both arms until the next visit.
        let active = self.active;
        self.active = active && test.is_some_and(|x| x != 0.);
        let yes = self.parse(0, depth)?;
        if !core::take(&mut self.rest, separator) {
            return Err(error(format!(
                "expression syntax: expected {separator} in conditional"
            )));
        }
        self.active = active && test == Some(0.);
        let no = self.parse(0, depth)?;
        self.active = active;
        Ok(test.and_then(|x| if x != 0. { yes } else { no }))
    }

    fn function(&mut self, name: &str, depth: usize) -> Result<Operand> {
        let first = self.parse(0, depth)?;
        let result = match name {
            "if" => {
                if !core::take(&mut self.rest, ",") {
                    return Err(error("expected if(condition, true, false)"));
                }
                self.branches(first, ",", depth)?
            }
            "limit" | "agauss" => {
                let mut next = || {
                    if !core::take(&mut self.rest, ",") {
                        return Err(error(format!("expected three arguments for {name}")));
                    }
                    self.parse(0, depth)
                };
                let (b, c) = (next()?, next()?);
                if name == "limit" {
                    match (first, b, c) {
                        (Some(x), Some(lo), Some(hi)) => Some(
                            core::limit(x, lo, hi).ok_or_else(|| error("invalid limit bounds"))?,
                        ),
                        _ => None,
                    }
                } else if self.active {
                    // Only symbolic studies may default this implicit read.
                    // An unbound draw in a sampled deck must fail closed.
                    match (self.lookup)("sw_stat_mismatch", self.tainted, true)? {
                        Some(0.) if b.is_some_and(|abs_var| abs_var < 0.) => {
                            return Err(error("agauss requires nonnegative abs_var"))
                        }
                        Some(0.) if c.is_some_and(|nsigma| nsigma <= 0.) => {
                            return Err(error("agauss requires positive nsigma"))
                        }
                        Some(0.) => b.and(c).and(first),
                        None => None,
                        _ => {
                            return Err(error(
                                "agauss requires disabled mismatch in nominal simulation",
                            ))
                        }
                    }
                } else {
                    None
                }
            }
            _ if core::take(&mut self.rest, ",") => {
                let op = core::binary(name)
                    .ok_or_else(|| error(format!("unknown binary function {name}")))?;
                let mut v = binary(first, self.parse(0, depth)?, op)?;
                while matches!(name, "min" | "max") && core::take(&mut self.rest, ",") {
                    v = binary(v, self.parse(0, depth)?, op)?;
                }
                v
            }
            _ => {
                let op = core::unary(name)
                    .ok_or_else(|| error(format!("unknown expression function {name}")))?;
                if matches!(name, "ln" | "log" | "log10") && first.is_some_and(|x| x <= 0.) {
                    return Err(error(format!(
                        "non-finite parameter expression: {name} requires a positive argument"
                    )));
                }
                first.map(|x| finite(op(x))).transpose()?
            }
        };
        if !core::take(&mut self.rest, ")") {
            return Err(error(format!(
                "expression syntax: expected ) after {name} arguments"
            )));
        }
        Ok(result)
    }
    fn atom(&mut self, depth: usize) -> Result<Operand> {
        for (open, close) in [("(", ")"), ("{", "}"), ("'", "'")] {
            if core::take(&mut self.rest, open) {
                let v = self.parse(0, depth + 1)?;
                if !core::take(&mut self.rest, close) {
                    return Err(error(format!("expression syntax: expected {close}")));
                }
                return Ok(v);
            }
        }
        let s = self.rest;
        if s.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
            let n = core::identifier_len(s);
            self.rest = &s[n..];
            let lower;
            let mut key = &s[..n];
            if key.bytes().any(|b| b.is_ascii_uppercase()) {
                lower = key.to_ascii_lowercase();
                key = &lower;
            }
            // Even nominal draws and deferred operands can coincide bitwise
            // with a constant. Mark the token before evaluating its arguments.
            *self.tainted |= instance_dependent(key);
            if core::take(&mut self.rest, "(") {
                return self.function(key, depth + 1);
            }
            if !self.active {
                return Ok(None);
            }
            if s[..n].parse::<f64>().is_ok_and(|v| !v.is_finite()) {
                return Err(error("non-finite parameter expression"));
            }
            return (self.lookup)(key, self.tainted, false);
        }
        let n = core::numeric_token_len(s);
        if n == 0 {
            return Err(error(format!(
                "expression syntax: expected operand near {s:?}"
            )));
        }
        self.rest = &s[n..];
        let v = core::number(&s[..n])
            .map_err(|_| error(format!("expression syntax: invalid number {}", &s[..n])))?;
        self.active.then(|| finite(v)).transpose()
    }
}
fn parse_partial(
    s: &str,
    active: bool,
    tainted: &mut bool,
    lookup: impl FnMut(&str, &mut bool, bool) -> Result<Operand>,
) -> Result<Operand> {
    // Decimal overrides and model constants need no operator scan. Keep
    // signs, engineering units and diagnostics in the expression parser.
    if matches!(s.as_bytes().first(), Some(b'0'..=b'9' | b'.')) {
        if let Ok(value) = s.parse::<f64>() {
            return active.then(|| finite(value)).transpose();
        }
    }
    let normalized = micro_suffixes(s, false)?;
    let mut parser = Parser {
        rest: &normalized,
        lookup,
        tainted,
        active,
    };
    let v = parser.parse(0, 0)?;
    if !parser.rest.is_empty() {
        return Err(error(format!("expression syntax near {:?}", parser.rest)));
    }
    Ok(v)
}

// An override discards the value just like an inactive conditional arm.
// Consume the entire expression without resolving names or doing arithmetic.
pub(super) fn check_syntax(s: &str) -> Result<()> {
    parse_partial(s, false, &mut false, |_, _, _| Ok(None)).map(|_| ())
}

fn evaluate(
    s: &str,
    tainted: &mut bool,
    mut lookup: impl FnMut(&str, &mut bool, bool) -> Result<f64>,
) -> Result<f64> {
    // Only the dependency walk can return a deferred operand.
    parse_partial(s, true, tainted, |name, flag, implicit| {
        lookup(name, flag, implicit).map(Some)
    })?
    .ok_or_else(|| error("unresolved parameter expression"))
}

pub(super) fn value(s: &str, values: &ScopedValues) -> Result<f64> {
    model_value(s, values, &mut false)
}

pub(super) fn model_value(s: &str, values: &ScopedValues, tainted: &mut bool) -> Result<f64> {
    evaluate(s, tainted, |name, tainted, implicit| {
        values.require(name, tainted, implicit)
    })
}

#[derive(Default)]
pub(super) struct TemperatureReads {
    pub temp: bool,
    pub temper: bool,
}

impl TemperatureReads {
    fn record(&mut self, key: &str) {
        self.temp |= key == "temp";
        self.temper |= key == "temper";
    }
}

struct Resolver<'a> {
    caller: &'a ScopedValues,
    defaults: &'a Definitions,
    overrides: &'a Definitions,
    temperature_name: &'static str,
    reads: &'a mut TemperatureReads,
    values: Values,
    tainted: BTreeSet<String>,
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
            let mut tainted = false;
            let value = parse_partial(expr, true, &mut tainted, |key, tainted, implicit| {
                self.reads.record(key);
                // On an instance, W=W reads the caller even when the
                // caller has no W. A body .param still shadows its parent.
                if override_expr.is_some() && (self.overrides.spectre_call || key == name) {
                    return self.caller.require(key, tainted, implicit).map(Some);
                }
                if (override_expr.is_some() && !self.overrides.precedes(key, name))
                    || (key == name && self.defaults.positions.contains_key(name))
                {
                    if let Some(v) = self.caller.lookup(key, tainted) {
                        return Ok(Some(v));
                    }
                }
                if let Some(&v) = self.values.get(key) {
                    *tainted |= self.tainted.contains(key);
                    return Ok(Some(v));
                }
                // Unresolved locals shadow inherited bindings. Only an edge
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
                self.caller.require(key, tainted, implicit).map(Some)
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
                    // A hoisted .temp or .options temp expression can fail
                    // before the original card is evaluated.
                    if key == self.temperature_name && self.caller.frame.is_none() {
                        message.push_str("operating temperature: ");
                    }
                }
                message.push_str(&reason);
                error(message)
            })?;
            if let Some(v) = value {
                active.remove(name);
                if tainted {
                    self.tainted.insert(name.into());
                }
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
pub(super) fn definition_value(
    empty: &ScopedValues,
    s: &str,
    defaults: &Definitions,
    tainted: &mut bool,
    reads: &mut TemperatureReads,
) -> Result<f64> {
    let overrides = Definitions::new();
    let mut resolver = Resolver {
        caller: empty,
        defaults,
        overrides: &overrides,
        temperature_name: "temper",
        reads,
        values: Values::new(),
        tainted: BTreeSet::new(),
        origins: None,
    };
    evaluate(s, tainted, |name, tainted, implicit| {
        resolver.reads.record(name);
        if !defaults.contains_key(name) {
            if let Some(value) = empty
                .lookup(name, tainted)
                .or(empty.mismatch_default(implicit))
            {
                return Ok(value);
            }
        }
        resolver.visit(std::iter::once(name))?;
        *tainted |= resolver.tainted.contains(name);
        Ok(resolver.values[name])
    })
}

/// Spectre call arguments read only the caller. On SPICE X cards earlier
/// arguments shadow the caller, while self and forward references try it first.
pub(super) fn resolve(
    caller: &ScopedValues,
    defaults: &Definitions,
    overrides: &Definitions,
    origins: &BTreeMap<String, super::SourceLine>,
) -> Result<ScopedValues> {
    resolve_with_taint(
        caller,
        defaults,
        overrides,
        origins,
        BTreeSet::new(),
        "temper",
    )
}

pub(super) fn resolve_with_taint(
    caller: &ScopedValues,
    defaults: &Definitions,
    overrides: &Definitions,
    origins: &BTreeMap<String, super::SourceLine>,
    tainted: BTreeSet<String>,
    temperature_name: &'static str,
) -> Result<ScopedValues> {
    for name in overrides.keys() {
        if let Some(rhs) = defaults.get(name) {
            check_syntax(rhs).map_err(|e| super::located(origins.get(name), e))?;
        }
    }
    let mut resolver = Resolver {
        caller,
        defaults,
        overrides,
        temperature_name,
        reads: &mut TemperatureReads::default(),
        values: Values::new(),
        tainted,
        origins: Some(origins),
    };
    resolver.visit(defaults.keys().chain(overrides.keys()).map(String::as_str))?;
    Ok(caller.child(resolver.values, resolver.tainted))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mil_literals_preserve_netlist_rounding() -> Result<()> {
        let bits = |s: &str| value(s, &ScopedValues::default()).map(f64::to_bits);
        assert_eq!(bits("3.0mil")?, ((3.0_f64 * 1e-5) * 2.54).to_bits());
        for i in 1..=1000 {
            let text = format!("{}.{}mil", i / 10, i % 10);
            let scaled = format!("{i}e-6").parse::<f64>().unwrap();
            assert_eq!(bits(&text)?, (scaled * 2.54).to_bits(), "{text}");
        }
        Ok(())
    }

    #[test]
    fn power_precedence_and_spice_functions() -> Result<()> {
        let values = ScopedValues::default().child([("x".into(), 2.)].into(), BTreeSet::new());
        for (expr, expected) in [
            ("-x**2", -4.),
            ("(-x)^2", 4.),
            ("2^-2**2", 0.0625),
            ("2**3^2", 64.),
            ("2^3**2", 64.),
            ("2^(3**2)", 512.),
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
            ("nint(-2.5)", -2.),
            ("round(-2.5)", -3.),
            ("2^-3^2", 0.015625),
            ("nint(2.5)", 2.),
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
        let err = definition_value(
            &ScopedValues::default(),
            "p0",
            &defs,
            &mut false,
            &mut TemperatureReads::default(),
        )
        .unwrap_err();
        assert!(err.to_string().contains("circular .param dependency at p0"));
    }

    #[test]
    fn unsupported_draws_keep_their_parser_errors_and_taint() {
        for (name, args) in [("gauss", "1,2,3"), ("aunif", "1,2"), ("unif", "1,2")] {
            for switch in ["", "sw_stat_mismatch=0 ", "sw_stat_mismatch=1 "] {
                let text = format!("draw\n.param {switch}x={name}({args})");
                let err = crate::parse_spice_str(&text, None).unwrap_err();
                assert!(
                    err.to_string()
                        .ends_with(&format!("unknown binary function {name}")),
                    "{err}"
                );
            }
            let mut tainted = false;
            let expr = format!("{name}({args})");
            assert!(model_value(&expr, &ScopedValues::default(), &mut tainted).is_err());
            assert!(tainted, "{expr}");
        }
    }

    #[test]
    fn issue_1537_implicit_nominal_switch_is_local_to_study_templates() -> Result<()> {
        let deck = ".param x=agauss(p,1,1) p=2";
        let study = |src: &str| {
            crate::SpiceTemplate::from_nominal_stream(src.lines().map(|line| (line, None)))?
                .point(0)
        };
        let ordinary = crate::SpiceTemplate::from_stream([(deck, None)].into_iter())?;
        assert!(ordinary
            .point(0)
            .unwrap_err()
            .to_string()
            .contains("sw_stat_mismatch"));
        assert_eq!(study(deck)?.parameters["x"], 2.);
        for (extra, message) in [
            ("y=sw_stat_mismatch", "undefined parameter sw_stat_mismatch"),
            ("sw_stat_mismatch=1", "disabled mismatch"),
        ] {
            let err = study(&format!("{deck} {extra}")).unwrap_err();
            assert!(err.to_string().contains(message), "{err}");
        }
        let local =
            ".subckt cell p\n.param sw_stat_mismatch=1\nR1 p 0 {agauss(2,1,1)}\n.ends\nX1 out cell";
        let err = study(local).unwrap_err();
        assert!(err.to_string().contains("disabled mismatch"), "{err}");
        Ok(())
    }

    #[test]
    fn nominal_mismatch_resolves_arguments_and_rejects_enabled_draws() -> Result<()> {
        let deck = "nominal\n.param sw_stat_mismatch=0 x=agauss(2,1/z,3) z=4";
        assert_eq!(crate::parse_spice_str(deck, None)?.parameters["x"], 2.);
        let zero = deck.replace("1/z", "0");
        assert_eq!(crate::parse_spice_str(&zero, None)?.parameters["x"], 2.);
        for (source, reason) in [
            (deck.replace("z=4", "z=0"), "division by zero"),
            (deck.replace("z=4", "z=-4"), "nonnegative abs_var"),
            (deck.replace(",3)", ",0)"), "positive nsigma"),
            (deck.replace(",3)", ",-1)"), "positive nsigma"),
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
        let values = resolve(&empty, &defs, &Definitions::new(), &BTreeMap::new())?;
        assert_eq!(value("a", &values)?, 1.);
        assert_eq!(value("p0", &values)?.to_bits(), (-0.0f64).to_bits());
        assert_eq!(
            definition_value(
                &ScopedValues::default(),
                "p0",
                &defs,
                &mut false,
                &mut TemperatureReads::default()
            )?
            .to_bits(),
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
        let parent = empty.child(
            (0..1000).map(|i| (format!("p{i}"), i as f64)).collect(),
            BTreeSet::new(),
        );
        let root = parent.frame.as_ref().unwrap();
        let weak = Arc::downgrade(root);
        let mut keys = std::collections::HashSet::new();
        for i in 0..1000 {
            let overrides = [("p0".into(), i.to_string())].into_iter().collect();
            let child = resolve(&parent, &Definitions::new(), &overrides, &BTreeMap::new())?;
            let frame = child.frame.as_ref().unwrap();
            assert!(Arc::ptr_eq(frame.parent.frame.as_ref().unwrap(), root));
            assert_eq!(frame.local.len(), 1);
            assert_eq!(value("p0", &child)?, i as f64);
            assert_eq!(value("p999", &child)?, 999.);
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
