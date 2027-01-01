//! Scalar SPICE expressions. Callers own name binding, lazy branches, and
//! domain policy (finite parameters, behavioral slopes, or complex vectors).
use crate::detmath;
mod numbers;
pub use numbers::*;

pub fn identifier_len(s: &str) -> usize {
    s.bytes()
        .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
        .count()
}

// Probe arguments are node or branch names, even when they look like quantities.
pub fn identifier_or_probe_len(s: &str) -> usize {
    let n = identifier_len(s);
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
pub fn references_name(rest: &str, name: &str) -> bool {
    name_offset(rest, name).is_some()
}

pub fn name_offset(text: &str, name: &str) -> Option<usize> {
    operand_names(text).find_map(|(offset, key)| key.eq_ignore_ascii_case(name).then_some(offset))
}

fn operand_names(text: &str) -> impl Iterator<Item = (usize, &str)> {
    let mut rest = text;
    std::iter::from_fn(move || {
        while let Some(ch) = rest.chars().next() {
            if ch.is_ascii_digit() || ch == '.' {
                rest = &rest[numeric_token_len(rest)..];
            } else if ch.is_ascii_alphabetic() || ch == '_' {
                let offset = text.len() - rest.len();
                let (key, tail) = rest.split_at(identifier_or_probe_len(rest));
                rest = tail.trim_start();
                if !rest.starts_with('(') && (!rest.starts_with('=') || rest.starts_with("==")) {
                    return Some((offset, key));
                }
            } else {
                rest = &rest[ch.len_utf8()..];
            }
        }
        None
    })
}

/// Follow operands through case-folded SPICE parameter definitions.
/// Step binding precedes evaluation, so consider both arms of conditionals
/// and visit each definition at most once, even in a cycle.
pub fn references_parameter(
    expression: &str,
    name: &str,
    definitions: &std::collections::BTreeMap<String, String>,
) -> bool {
    let mut pending = vec![expression];
    let mut seen = std::collections::BTreeSet::new();
    while let Some(rhs) = pending.pop() {
        for (_, operand) in operand_names(rhs) {
            if operand.eq_ignore_ascii_case(name) {
                return true;
            }
            if let Some((key, definition)) =
                definitions.get_key_value(&operand.to_ascii_lowercase())
            {
                if seen.insert(key) {
                    pending.push(definition);
                }
            }
        }
    }
    false
}

pub fn take(rest: &mut &str, token: &str) -> bool {
    *rest = rest.trim_start();
    let Some(tail) = rest.strip_prefix(token) else {
        return false;
    };
    *rest = tail;
    true
}

/// Unary signs bind below powers, except on the right of a power.
pub fn prefix(rest: &mut &str, min: u8) -> Option<(&'static str, u8)> {
    let op = ["+", "-", "!"].into_iter().find(|t| take(rest, t))?;
    Some((op, min.max(6)))
}

pub fn is_rounding(name: &str) -> bool {
    matches!(name, "floor" | "ceil" | "int" | "round" | "nint")
}

/// Consume an infix operator and return the minimum precedence for its RHS.
/// All binary operators associate left. The conditional is handled at level 0.
pub fn infix(rest: &mut &str, min: u8, control: bool) -> Option<(&'static str, u8)> {
    *rest = rest.trim_start();
    const STANDARD: &[&str] = &[
        "**", "==", "!=", "<=", ">=", "&&", "||", "^", "*", "/", "%", "+", "-", "<", ">",
    ];
    const CONTROL: &[&str] = &[
        "=", "&", "|", "gt", "lt", "ge", "le", "ne", "eq", "and", "or",
    ];
    let token = if control && rest.starts_with("<>") {
        "<>"
    } else {
        let extra = if control { CONTROL } else { &[] };
        *STANDARD.iter().chain(extra).find(|&&t| {
            rest.strip_prefix(t).is_some_and(|tail| {
                !t.starts_with(char::is_alphabetic)
                    || !tail.starts_with(|c: char| c.is_alphanumeric() || c == '_')
            })
        })?
    };
    let (op, prec) = match token {
        "||" | "|" | "or" => ("||", 1),
        "&&" | "&" | "and" => ("&&", 2),
        "==" | "=" | "eq" => ("==", 3),
        "!=" | "<>" | "ne" => ("!=", 3),
        ">" | "gt" => (">", 3),
        "<" | "lt" => ("<", 3),
        ">=" | "ge" => (">=", 3),
        "<=" | "le" => ("<=", 3),
        "+" | "-" => (token, 4),
        "*" | "/" | "%" => (token, 5),
        "^" | "**" => (token, 7),
        _ => unreachable!(),
    };
    if prec < min {
        return None;
    }
    *rest = &rest[token.len()..];
    Some((op, prec + 1))
}

/// Make Spectre binding explicit before handing normalized literals to SPICE.
/// Unary signs bind above power, powers associate right, and comparisons
/// bind above equality. Keep ordinary sums and products flat.
pub fn spectre_grouping(input: String) -> String {
    if !input.contains("**") && !input.contains("==") && !input.contains("!=") {
        return input;
    }
    let mut out = String::with_capacity(input.len());
    // Each pending group ends at a weaker operator in the same scope.
    let mut groups = Vec::new();
    let mut depth = 0usize;
    let mut operand = true;
    let mut rest = input.as_str();
    while !rest.is_empty() {
        let start = rest;
        let ch = rest.as_bytes()[0];
        if ch.is_ascii_whitespace() {
            rest = &rest[1..];
        } else if operand && matches!(ch, b'+' | b'-' | b'!') {
            out.push('(');
            groups.push((depth, 8));
            rest = &rest[1..];
        } else if ch == b'(' || ch == b'{' {
            depth += 1;
            operand = true;
            rest = &rest[1..];
        } else if ch.is_ascii_alphanumeric() || ch == b'_' || ch == b'.' {
            let numeric = ch.is_ascii_digit() || ch == b'.';
            let n = rest
                .bytes()
                .take_while(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'.'))
                .count();
            rest = &rest[n..];
            if numeric && start[..n].ends_with(['e', 'E']) && rest.starts_with(['+', '-']) {
                rest = &rest[1..];
            }
            operand = false;
        } else {
            let (op, prec) = match crate::expr::infix(&mut rest, 0, false) {
                Some((op @ ("==" | "!="), _)) => (op, 3),
                Some((op @ ("<" | ">" | "<=" | ">="), _)) => (op, 4),
                Some((op, rhs)) => (op, rhs - 1),
                None => {
                    let end = rest.chars().next().unwrap().len_utf8();
                    rest = &rest[end..];
                    (&start[..end], 0)
                }
            };
            while groups
                .last()
                .is_some_and(|&(level, min)| level == depth && prec < min)
            {
                out.push(')');
                groups.pop();
            }
            out.push_str(op);
            if matches!(op, "**" | "==" | "!=") {
                out.push('(');
                groups.push((depth, if op == "**" { 7 } else { 4 }));
            }
            operand = !matches!(op, ")" | "}");
            if !operand {
                depth = depth.saturating_sub(1);
            }
            continue;
        }
        out.push_str(&start[..start.len() - rest.len()]);
    }
    out.extend(std::iter::repeat_n(')', groups.len()));
    out
}

pub fn unary(name: &str) -> Option<fn(f64) -> f64> {
    Some(match name {
        "+" => |x| x,
        "-" => |x| -x,
        "!" | "not" => |x| f64::from(x == 0.),
        "sqrt" => detmath::sqrt,
        "abs" => f64::abs,
        "sgn" | "sign" => |x| if x == 0. { 0. } else { x.signum() },
        "int" => f64::trunc,
        "nint" => f64::round_ties_even,
        "round" => f64::round,
        "floor" => detmath::floor,
        "ceil" => f64::ceil,
        "ln" | "log" => detmath::log,
        "log10" => detmath::log10,
        "exp" => detmath::exp,
        "sin" => detmath::sin,
        "cos" => detmath::cos,
        "tan" => detmath::tan,
        "asin" => detmath::asin,
        "acos" => detmath::acos,
        "atan" => detmath::atan,
        "sinh" => detmath::sinh,
        "cosh" => detmath::cosh,
        "tanh" => detmath::tanh,
        "u" => |x| f64::from(x > 0.),
        "uramp" => |x| x.max(0.),
        _ => return None,
    })
}

pub fn binary(op: &str) -> Option<fn(f64, f64) -> f64> {
    Some(match op {
        "+" => |a, b| a + b,
        "-" => |a, b| a - b,
        "*" => |a, b| a * b,
        "/" => |a, b| a / b,
        "%" => |a, b| a % b,
        "^" | "**" | "pow" => detmath::pow,
        "pwr" => |x, y| detmath::pow(x.abs(), y),
        "pwrs" => |x, y| detmath::pow(x.abs(), y).copysign(x),
        "atan2" => detmath::atan2,
        "hypot" => detmath::hypot,
        "min" => f64::min,
        "max" => f64::max,
        "&&" => |a, b| f64::from(a != 0. && b != 0.),
        "||" => |a, b| f64::from(a != 0. || b != 0.),
        "<" => |a, b| f64::from(a < b),
        ">" => |a, b| f64::from(a > b),
        "<=" => |a, b| f64::from(a <= b),
        ">=" => |a, b| f64::from(a >= b),
        "==" => |a, b| f64::from(a == b),
        "!=" => |a, b| f64::from(a != b),
        _ => return None,
    })
}

pub fn limit(x: f64, lo: f64, hi: f64) -> Option<f64> {
    (lo <= hi).then(|| x.clamp(lo, hi))
}
