//! Preload this cdylib before libm to supply PSP103's five C math imports.
//! All kernels assume binary64 round-to-nearest, ties-to-even and gradual underflow.

mod kernels;

#[cfg(feature = "call-counts")]
use std::sync::atomic::{AtomicU64, Ordering};

#[cfg(feature = "call-counts")]
static CALLS: [AtomicU64; 5] = [const { AtomicU64::new(0) }; 5];

/// Returns calls since load in exp, exp2, floor, log, pow order (zero for other indices).
#[cfg(feature = "call-counts")]
#[unsafe(no_mangle)]
pub extern "C" fn zams_detmath_calls(index: u32) -> u64 {
    CALLS
        .get(index as usize)
        .map_or(0, |c| c.load(Ordering::Relaxed))
}

macro_rules! export {
    ($index:literal, $name:ident($($arg:ident),+)) => {
        // Keep Rust symbol names in unit tests so LLVM cannot substitute a
        // platform libm builtin for a direct call to the kernel wrapper.
        #[cfg_attr(not(test), unsafe(no_mangle))]
        pub extern "C" fn $name($($arg: f64),+) -> f64 {
            #[cfg(feature = "call-counts")]
            CALLS[$index].fetch_add(1, Ordering::Relaxed);
            let value = kernels::$name($($arg),+);
            if value.is_nan() {
                f64::from_bits(0x7ff8_0000_0000_0000)
            } else {
                value
            }
        }
    };
}

export!(0, exp(x));
export!(1, exp2(x));
export!(2, floor(x));
export!(3, log(x));
export!(4, pow(x, y));

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exponential_range_and_log_inverse_at_powers_of_two() {
        for e in -1074..=1023 {
            let bits = if e < -1022 {
                1 << (e + 1074)
            } else {
                ((e + 1023) as u64) << 52
            };
            assert_eq!(exp2(f64::from(e)).to_bits(), bits);
            assert_eq!(pow(2.0, f64::from(e)).to_bits(), bits);
            let expected = f64::from(e) * std::f64::consts::LN_2;
            assert!(
                log(f64::from_bits(bits))
                    .to_bits()
                    .abs_diff(expected.to_bits())
                    <= 1
            );
        }
        assert_eq!(exp2(-1075.0).to_bits(), 0);
        assert_eq!(exp2((-1075.0_f64).next_up()).to_bits(), 1);
        assert_eq!(exp2(1024.0), f64::INFINITY);
        assert!(exp2(1024.0_f64.next_down()).is_finite());
        assert_eq!(exp(-745.0).to_bits(), 1);
        assert_eq!(exp(-746.0).to_bits(), 0);
        assert_eq!(exp(710.0), f64::INFINITY);
    }

    #[test]
    fn high_precision_reference_values() {
        // Binary64 inputs evaluated at 120 decimal digits and then rounded to nearest.
        let references = [
            (exp(1.0), 0x4005_bf0a_8b14_5769),
            (exp(709.782712893384), 0x7fef_ffff_ffff_ff2a),
            (exp(-708.3964185322641), 0x0010_0000_0000_007c),
            (exp2(-0.49), 0x3fe6_c8e8_db9f_3aae),
            (exp2(1023.5), 0x7fe6_a09e_667f_3bcd),
            (log(1.0_f64.next_up()), 0x3caf_ffff_ffff_ffff),
            (log(1.0_f64.next_down()), 0xbca0_0000_0000_0000),
            (log(f64::from_bits(1)), 0xc087_4385_446d_71c3),
            (
                pow(1.0_f64.next_up(), (1_u64 << 52) as f64),
                0x4005_bf0a_8b14_5769,
            ),
            (
                pow(1.0_f64.next_down(), -((1_u64 << 53) as f64)),
                0x4005_bf0a_8b14_576a,
            ),
            (pow(0.12345, 12.345), 0x3d9a_c635_8008_500e),
            (pow(1.5, 1750.0), 0x7fe9_b64d_0768_f358),
        ];
        for (actual, expected) in references {
            assert!(
                actual.to_bits().abs_diff(expected) <= 1,
                "{:#x} vs {expected:#x}",
                actual.to_bits()
            );
        }
    }

    #[test]
    fn zeros_infinities_and_nan_payloads() {
        for zero in [0.0, -0.0] {
            assert_eq!(exp(zero), 1.0);
            assert_eq!(exp2(zero), 1.0);
            assert_eq!(log(zero), f64::NEG_INFINITY);
            assert_eq!(floor(zero).to_bits(), zero.to_bits());
        }
        for infinity in [f64::NEG_INFINITY, f64::INFINITY] {
            assert_eq!(floor(infinity), infinity);
            let expected = if infinity.is_sign_negative() {
                0.0
            } else {
                infinity
            };
            assert_eq!(exp(infinity).to_bits(), expected.to_bits());
            assert_eq!(exp2(infinity).to_bits(), expected.to_bits());
        }
        let nan = f64::from_bits(0xfff0_0000_0000_0007);
        for v in [
            exp(nan),
            exp2(nan),
            floor(nan),
            log(nan),
            log(-1.0),
            pow(-2.0, 0.25),
            pow(nan, 2.0),
        ] {
            assert_eq!(v.to_bits(), 0x7ff8_0000_0000_0000);
        }
        assert_eq!(log(f64::INFINITY), f64::INFINITY);
        assert_eq!(pow(nan, -0.0), 1.0);
        assert_eq!(pow(1.0, nan), 1.0);
        assert_eq!(pow(-1.0, f64::INFINITY), 1.0);
        assert_eq!(pow(-0.0, 3.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(pow(-0.0, -3.0), f64::NEG_INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, -2.0).to_bits(), 0);
        assert_eq!(pow(-2.0, -3.0), -0.125);
    }

    #[test]
    fn floor_at_integer_and_fraction_boundaries() {
        for (x, expected) in [
            (f64::from_bits(1), 0.0),
            (-f64::from_bits(1), -1.0),
            (1.0_f64.next_down(), 0.0),
            ((-1.0_f64).next_down(), -2.0),
            ((-1.0_f64).next_up(), -1.0),
            (4503599627370495.5, 4503599627370495.0),
            (-4503599627370495.5, -4503599627370496.0),
            (f64::MAX, f64::MAX),
        ] {
            assert_eq!(floor(x).to_bits(), expected.to_bits());
        }
    }
}

#[cfg(test)]
mod verification;
