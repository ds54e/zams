//! Decimal SPICE scales shared by the CLI binaries.
use std::str::FromStr;

// Return the number, decimal shift, and integer multiplier. In particular,
// SPICE M means milli. One mil is exactly 254 * 10^-7 metres.
pub fn scale(s: &str) -> Option<(&str, i64, u16)> {
    let number = s.trim_end_matches(|c: char| c.is_ascii_alphabetic());
    let suffix = s[number.len()..].to_ascii_lowercase();
    let power = if suffix.starts_with("mil") {
        return Some((number, -7, 254));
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
            _ => return None,
        }
    };
    Some((number, power, 1))
}

// Unsigned decimal significand, without leading or trailing zeros, and its
// exponent. Never expand an input exponent into an unbounded string.
pub fn decimal(s: &str) -> Option<(String, i64)> {
    let (number, power, multiplier) = scale(s)?;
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
