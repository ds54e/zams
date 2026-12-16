//! Decimal SPICE scales shared by the CLI binaries.
use std::str::FromStr;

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
    // Test the entire suffix before accepting physical units. A tolerance
    // like 1a is ambiguous, while the A following a scale in 1mA is a unit.
    if suffix.eq_ignore_ascii_case("a") {
        return Ok(ParsedScale::AmbiguousA(number));
    }
    let suffix = suffix.to_ascii_lowercase();
    let power = if suffix.starts_with("mil") {
        return Ok(ParsedScale::Scaled(number, -7, 254));
    } else if suffix.starts_with("meg") {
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
            None => 0,
            _ if UNITS.contains(&suffix.as_str()) => 0,
            _ => return Err("unknown SPICE suffix"),
        }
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

/// Parse a count, index or seed without passing through binary64.
pub fn integer<T: FromStr<Err = std::num::ParseIntError>>(
    s: &str,
) -> Result<T, std::num::ParseIntError> {
    s.parse().or_else(|error| {
        let (sign, raw) = s.split_at(usize::from(s.starts_with(['+', '-'])));
        decimal(raw)
            .and_then(|(digits, power)| whole(sign, digits, power))
            .ok_or(error)
    })
}

/// Options expressed in ps also accept explicit durations such as 1ns.
pub fn picoseconds(s: &str) -> Option<(String, i64)> {
    let (digits, power) = decimal(s.strip_prefix('+').unwrap_or(s))?;
    let unit = &s[s.trim_end_matches(|c: char| c.is_ascii_alphabetic()).len()..];
    let explicit = unit.get(1..).is_some_and(|suffix| {
        ["s", "sec", "second", "seconds"]
            .iter()
            .any(|name| suffix.eq_ignore_ascii_case(name))
    });
    Some((digits, power.saturating_add(if explicit { 12 } else { 0 })))
}

pub fn whole_ps(s: &str) -> Result<u64, &'static str> {
    let (digits, power) = picoseconds(s).ok_or("expected a duration in ps")?;
    whole("", digits, power).ok_or("expected an in-range whole number of ps")
}

fn whole<T: FromStr>(sign: &str, digits: String, power: i64) -> Option<T> {
    // No primitive integer holds a nonzero multiple of 10^39.
    if !(0..=38).contains(&power) {
        return None;
    }
    format!("{sign}{digits}{}", "0".repeat(power as usize))
        .parse()
        .ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_standalone_a_is_ambiguous() {
        for (s, number) in [
            ("1a", "1"),
            ("1000a", "1000"),
            ("-1E-3A", "-1E-3"),
            (".5A", ".5"),
        ] {
            let parsed = parse_scale(s).unwrap();
            assert_eq!(parsed, ParsedScale::AmbiguousA(number));
            assert!(parsed.unambiguous().unwrap_err().contains("1e-18"));
            assert_eq!(scale(s), None);
        }
        assert_eq!(scale("1amp"), Some(("1", 0, 1)));
        assert_eq!(scale("1mA"), Some(("1", -3, 1)));
    }

    #[test]
    fn whole_picoseconds_accept_explicit_time_units() {
        for s in [
            "1000",
            "1000ps",
            "1k",
            "1ns",
            "1e6fs",
            "1000psec",
            "1NSEC",
            "1e6fseconds",
        ] {
            assert_eq!(whole_ps(s), Ok(1000));
        }
        assert!(whole_ps("999fs").is_err());
        assert!(whole_ps("18446744073709551.616k").is_err());
    }

    #[test]
    fn exact_scaled_integers() {
        for (s, expected) in [
            (".002k", 2),
            ("2E-3MEG", 2000),
            ("5e6mil", 127),
            ("18446744073709551.615k", u64::MAX),
            ("9007199254740993", 9007199254740993),
        ] {
            assert_eq!(integer::<u64>(s), Ok(expected));
        }
        assert_eq!(integer::<i32>("-1000M"), Ok(-1));
        for s in [
            "18446744073709551.616k",
            "1.00000000000000000001k",
            "1e-500",
            "1m",
            "-1k",
            "1e9999999",
            "1.2.3k",
            "NaN",
            "1e+k",
        ] {
            assert!(integer::<u64>(s).is_err(), "{s}");
        }
    }
}
