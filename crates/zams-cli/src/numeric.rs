//! Decimal SPICE scales shared by the CLI binaries.
use std::str::FromStr;

pub use zams_solve::expr::{decimal, parse_scale, scale, ParsedScale, UNITS};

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
    // Short SPICE durations use seconds as their base. Keep the existing
    // milli- and kilo-picosecond scales (1000m = 1 ps, 1k = 1000 ps).
    let explicit = ["f", "p", "n", "u"]
        .iter()
        .any(|scale| unit.eq_ignore_ascii_case(scale))
        || unit.get(1..).is_some_and(|suffix| {
            ["s", "sec", "secs", "second", "seconds"]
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

/// A checkpoint time is always an explicitly scaled duration.
pub(crate) fn checkpoint_time(text: &str) -> crate::Result<f64> {
    let n = text
        .trim_end_matches(|c: char| c.is_ascii_alphabetic())
        .len();
    let unit = text[n..].to_ascii_lowercase();
    if !matches!(
        unit.as_str(),
        "s" | "ms" | "us" | "ns" | "ps" | "fs" | "m" | "u" | "n" | "p" | "f"
    ) {
        return Err(crate::Exit::Usage.error("--save-at requires a time with units, e.g. 2ns"));
    }
    let time = crate::number("--save-at", text).map_err(crate::usage_error)?;
    if time < 0. || !time.is_finite() {
        return Err(crate::Exit::Usage.error("--save-at requires a finite nonnegative duration"));
    }
    Ok(time)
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
    fn short_spice_durations_use_the_same_decimal_picoseconds() {
        for s in [
            "50", "50ps", "0.05ns", "50p", "5E1P", "0.05N", "5e4f", ".00005u",
        ] {
            assert_eq!(picoseconds(s), picoseconds("50"), "{s}");
            assert_eq!(whole_ps(s), Ok(50), "{s}");
        }
        assert_eq!(picoseconds(".125p"), picoseconds("125fs"));
        assert!(whole_ps("999f").is_err());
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
