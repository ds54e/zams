//! Scalar SPICE expressions. Callers own name binding, lazy branches, and
//! domain policy (finite parameters, behavioral slopes, or complex vectors).
mod numbers;
pub use numbers::*;

pub fn identifier_len(s: &str) -> usize {
    s.bytes()
        .take_while(|b| b.is_ascii_alphanumeric() || *b == b'_')
        .count()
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

pub fn unary(name: &str) -> Option<fn(f64) -> f64> {
    Some(match name {
        "+" => |x| x,
        "-" => |x| -x,
        "!" | "not" => |x| f64::from(x == 0.),
        "sqrt" => f64::sqrt,
        "abs" => f64::abs,
        "sgn" | "sign" => |x| if x == 0. { 0. } else { x.signum() },
        "int" => f64::trunc,
        "nint" => f64::round_ties_even,
        "round" => f64::round,
        "floor" => f64::floor,
        "ceil" => f64::ceil,
        "ln" | "log" => f64::ln,
        "log10" => f64::log10,
        "exp" => f64::exp,
        "sin" => f64::sin,
        "cos" => f64::cos,
        "tan" => f64::tan,
        "asin" => f64::asin,
        "acos" => f64::acos,
        "atan" => f64::atan,
        "sinh" => f64::sinh,
        "cosh" => f64::cosh,
        "tanh" => f64::tanh,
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
        "^" | "**" | "pow" => f64::powf,
        "pwr" => |x, y| x.abs().powf(y),
        "pwrs" => |x, y| x.abs().powf(y).copysign(x),
        "atan2" => f64::atan2,
        "hypot" => f64::hypot,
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
