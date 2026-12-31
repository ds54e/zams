//! Decimal literals and SPICE scale factors.

use crate::detmath;
pub const UNITS: &[&str] = &[
    "s", "sec", "secs", "second", "seconds", "v", "volt", "volts", "a", "amp", "amps", "ampere",
    "amperes", "hz", "ohm", "ohms", "w", "h", "db", "deg",
];

/// Return the number, decimal shift, and integer multiplier for an unambiguous
/// SPICE literal. SPICE M means milli. One mil is exactly 254 * 10^-7 metres.
pub fn scale(s: &str) -> Option<(&str, i64, u16)> {
    parse_scale(s).and_then(ParsedScale::unambiguous).ok()
}

#[derive(Debug, PartialEq)]
pub enum ParsedScale<'a> {
    Scaled(&'a str, i64, u16),
    /// A standalone a/A can mean atto or ampere. Only measurements assume amperes.
    AmbiguousA(&'a str),
}

impl<'a> ParsedScale<'a> {
    pub fn unambiguous(self) -> Result<(&'a str, i64, u16), &'static str> {
        match self {
            Self::Scaled(number, power, multiplier) => Ok((number, power, multiplier)),
            Self::AmbiguousA(_) => {
                Err("ambiguous standalone a/A suffix in SPICE. Use 1e-18 (atto) or 1amp (ampere)")
            }
        }
    }
}

/// Scan the decimal first. An E immediately after the mantissa always
/// introduces an exponent, even if a unit or the end of input follows it.
pub fn parse_scale(s: &str) -> Result<ParsedScale<'_>, &'static str> {
    let bytes = s.as_bytes();
    let mut i = usize::from(s.starts_with(['+', '-']));
    let digits = |i: usize| bytes[i..].iter().take_while(|b| b.is_ascii_digit()).count();
    let whole = digits(i);
    i += whole;
    if bytes.get(i) == Some(&b'.') {
        i += 1;
        let fraction = digits(i);
        if whole + fraction == 0 {
            return Err("expected a digit in the mantissa");
        }
        i += fraction;
    } else if whole == 0 {
        return Err("expected a decimal number");
    }
    if matches!(bytes.get(i), Some(b'e' | b'E')) {
        i += 1;
        i += usize::from(matches!(bytes.get(i), Some(b'+' | b'-')));
        let n = digits(i);
        if n == 0 {
            return Err("expected digits in the exponent");
        }
        i += n;
    }
    let (number, suffix) = s.split_at(i);
    if !suffix.bytes().all(|b| b.is_ascii_alphabetic()) {
        return Err("unexpected characters after the number");
    }
    let suffix = suffix.to_ascii_lowercase();
    // SPICE ignores trailing letters after a scale. Bare units must match in full.
    let power = match suffix.as_bytes() {
        b"a" => return Ok(ParsedScale::AmbiguousA(number)),
        [b'm', b'i', b'l', ..] => return Ok(ParsedScale::Scaled(number, -7, 254)),
        [b'm', b'e', b'g', ..] => 6,
        [b't', ..] => 12,
        [b'g', ..] => 9,
        [b'k', ..] => 3,
        [b'm', ..] => -3,
        [b'u', ..] => -6,
        [b'n', ..] => -9,
        [b'p', ..] => -12,
        [b'f', ..] => -15,
        b"" => 0,
        _ if UNITS.contains(&suffix.as_str()) => 0,
        _ => return Err("unknown SPICE suffix"),
    };
    Ok(ParsedScale::Scaled(number, power, 1))
}

// Unsigned decimal significand, without leading or trailing zeros, and its
// exponent. Never expand an input exponent into an unbounded string.
pub fn decimal(s: &str) -> Option<(String, i64)> {
    let (number, power, multiplier) = scale(s)?;
    // Counts and implicit-ps options accept scales, not bare physical units.
    if power == 0 && number.len() != s.len() {
        return None;
    }
    let (mantissa, exponent) = number.split_once(['e', 'E']).unwrap_or((number, "0"));
    let (whole, frac) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let mut digits = format!("{whole}{frac}");
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let mut power = exponent
        .parse::<i64>()
        .ok()?
        .saturating_add(power)
        .saturating_sub(frac.len() as i64);
    if multiplier != 1 {
        let mut carry = 0;
        let mut product = Vec::new();
        for digit in digits.bytes().rev() {
            carry += u16::from(digit - b'0') * multiplier;
            product.push(b'0' + (carry % 10) as u8);
            carry /= 10;
        }
        product.reverse();
        digits = format!("{carry}{}", String::from_utf8(product).ok()?);
    }
    let digits = digits.trim_start_matches('0');
    if digits.is_empty() {
        return Some(("0".into(), 0));
    }
    let significant = digits.trim_end_matches('0');
    power = power.saturating_add((digits.len() - significant.len()) as i64);
    Some((significant.into(), power))
}

pub fn numeric_token_len(s: &str) -> usize {
    // Only a sign directly after the mantissa's exponent marker belongs
    // to this token. A unit ending in E (e.g. ampere) can precede an operator.
    let mut end = s
        .bytes()
        .take_while(|b| b.is_ascii_digit() || *b == b'.')
        .count();
    if end == 0 {
        return 0;
    }
    if matches!(s.as_bytes().get(end), Some(b'e' | b'E')) {
        end += 1;
        end += usize::from(matches!(s.as_bytes().get(end), Some(b'+' | b'-')));
    }
    end + s[end..]
        .bytes()
        .take_while(|b| b.is_ascii_alphanumeric() || *b == b'.')
        .count()
}

/// Apply a power-of-ten unit to a decimal literal before rounding to f64.
/// As with `str::parse`, callers must check finiteness for their domain.
pub fn scale_decimal(
    number: &str,
    power: i32,
) -> std::result::Result<f64, std::num::ParseFloatError> {
    if power == 0 {
        return number.parse();
    }
    let (mantissa, exponent) = number.split_once(['e', 'E']).unwrap_or((number, "0"));
    // An exponent outside i64 dominates any engineering suffix.
    let Ok(e) = exponent.parse::<i64>() else {
        return number.parse();
    };
    // Ordinary geometry literals fit on the stack.
    use std::io::Write;
    let exponent = e.saturating_add(i64::from(power));
    let mut buf = [0; 64];
    let capacity = buf.len();
    let mut out = &mut buf[..];
    if write!(out, "{mantissa}e{exponent}").is_err() {
        return format!("{mantissa}e{exponent}").parse();
    }
    let len = capacity - out.len();
    std::str::from_utf8(&buf[..len]).unwrap().parse()
}

/// Width of the scale prefix alone, excluding any trailing physical unit.
pub fn scale_len(power: i64) -> usize {
    match power {
        0 => 0,
        6 | -7 => 3,
        _ => 1,
    }
}

pub fn engineering_literal(s: &str, number: &str, power: i64, multiplier: u16) -> Option<f64> {
    if multiplier == 1 {
        return scale_decimal(number, power as i32).ok();
    }
    let (sign, raw) = s.split_at(usize::from(s.starts_with(['+', '-'])));
    let (digits, exponent) = decimal(raw)?;
    format!("{sign}{digits}e{exponent}").parse().ok()
}

pub fn scalar(s: &str) -> Result<f64, String> {
    if let Ok(x) = s.parse::<f64>() {
        Ok(x)
    } else {
        let (number, power, multiplier) = parse_scale(s)
            .and_then(ParsedScale::unambiguous)
            .map_err(|reason| format!("invalid scalar {s}: {reason}"))?;
        engineering_literal(s, number, power, multiplier)
            .ok_or_else(|| format!("invalid scalar {s}"))
    }
}

pub(crate) fn number(s: &str) -> crate::Result<f64> {
    parse_number(s, scale_decimal)
}

// Raw linear stamps and PWL knots are part of the bit-exact checkpoint and
// replay contract. Preserve their historical coefficient rounding. Parameter
// expressions and analysis coordinates use decimal scaling throughout.
pub(crate) fn stamp_number(s: &str) -> crate::Result<f64> {
    parse_number(s, |n, power| {
        let value = n.parse::<f64>()? * detmath::powi(10_f64, power);
        if value.is_normal() {
            Ok(value)
        } else {
            scale_decimal(n, power)
        }
    })
}

fn parse_number(
    s: &str,
    shift: impl Fn(&str, i32) -> std::result::Result<f64, std::num::ParseFloatError>,
) -> crate::Result<f64> {
    if let Ok(v) = s.parse::<f64>() {
        return Ok(v);
    }
    let invalid = || crate::error(format!("invalid scalar {}", s.to_ascii_lowercase()));
    let (n, power, multiplier) = scale(s).ok_or_else(invalid)?;
    // Solver cards and parameters accept a scale alone, without a physical unit.
    if s.len() - n.len() != scale_len(power) {
        return Err(invalid());
    }
    if multiplier != 1 {
        let scaled = scale_decimal(n, -5).map_err(|_| invalid())?;
        // Preserve normal stamp rounding. Near underflow, postpone the
        // final power of ten so a representable mil cannot round to zero.
        return if scaled.abs() < f64::MIN_POSITIVE {
            scale_decimal(n, 15)
                .map(|v| v * 2.54e-20)
                .map_err(|_| invalid())
        } else {
            Ok(scaled * 2.54)
        };
    }
    shift(n, power as i32).map_err(|_| invalid())
}
