//! Binary64 math for first-party devices and OpenVAF OSDI imports.
//! Only this cdylib defines C symbols. The solver shares the safe kernels.
//! Assume round-to-nearest, ties-to-even and gradual underflow.

// Some kernels are only used by the solver.
#[allow(dead_code, unused_imports)]
mod kernels;

#[cfg(feature = "call-counts")]
use std::sync::atomic::{AtomicU64, Ordering};

#[cfg(feature = "call-counts")]
static CALLS: [AtomicU64; 14] = [const { AtomicU64::new(0) }; 14];

/// Returns calls since load in exp, exp2, floor, log, pow, atan, log1p,
/// asinh, cosh, sinh, tanh, fmax, fmin, lround order
/// (zero for other indices).
#[cfg(feature = "call-counts")]
#[unsafe(no_mangle)]
pub extern "C" fn zams_detmath_calls(index: u32) -> u64 {
    CALLS
        .get(index as usize)
        .map_or(0, |c| c.load(Ordering::Relaxed))
}

macro_rules! export {
    ($index:literal, $name:ident($($arg:ident),+)) => {
        export!($index, $name($($arg),+) -> f64, canonical);
    };
    ($index:literal, $name:ident($($arg:ident),+) -> $ret:ty, $finish:expr) => {
        // Keep Rust symbol names in unit tests so LLVM cannot substitute a
        // platform libm builtin for a direct call to the kernel wrapper.
        #[cfg_attr(not(test), unsafe(no_mangle))]
        pub extern "C" fn $name($($arg: f64),+) -> $ret {
            #[cfg(feature = "call-counts")]
            CALLS[$index].fetch_add(1, Ordering::Relaxed);
            $finish(kernels::$name($($arg),+))
        }
    };
}

fn canonical(value: f64) -> f64 {
    if value.is_nan() {
        f64::from_bits(0x7ff8_0000_0000_0000)
    } else {
        value
    }
}

export!(0, exp(x));
export!(1, exp2(x));
export!(2, floor(x));
export!(3, log(x));
export!(4, pow(x, y));
export!(5, atan(x));
export!(6, log1p(x));
export!(7, asinh(x));
export!(8, cosh(x));
export!(9, sinh(x));
export!(10, tanh(x));
export!(11, fmax(x, y));
export!(12, fmin(x, y));
export!(13, lround(x) -> std::ffi::c_long, std::convert::identity);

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
            // atan at the four reduction boundaries used by the fdlibm kernel.
            (atan(0.5), 0x3fdd_ac67_0561_bb4f),
            (atan(1.0), 0x3fe9_21fb_5444_2d18),
            (atan(1.5), 0x3fef_730b_d281_f69b),
            (atan(f64::INFINITY), 0x3ff9_21fb_5444_2d18),
            (atan(0.12345), 0x3fbf_71b1_2037_afe4),
            (atan(12.345), 0x3ff7_d6e9_0e64_c944),
            // log1p at values that trigger the compensated-low-part path.
            (
                log1p(f64::from_bits(0x3cb0_0000_0000_0000)),
                0x3caf_ffff_ffff_ffff,
            ),
            (log1p(0.5), 0x3fd9_f323_ecbf_984c),
            (log1p(-0.5), 0xbfe6_2e42_fefa_39ef),
            (log1p(f64::from_bits(1)), 0x0000_0000_0000_0001),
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
            // Signed zero preserved bit-for-bit through atan and log1p.
            assert_eq!(atan(zero).to_bits(), zero.to_bits());
            assert_eq!(log1p(zero).to_bits(), zero.to_bits());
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
            let half_pi = if infinity.is_sign_negative() {
                -std::f64::consts::FRAC_PI_2
            } else {
                std::f64::consts::FRAC_PI_2
            };
            assert_eq!(atan(infinity).to_bits(), half_pi.to_bits());
        }
        assert_eq!(log1p(f64::INFINITY), f64::INFINITY);
        assert_eq!(log1p(-1.0), f64::NEG_INFINITY);
        let nan = f64::from_bits(0xfff0_0000_0000_0007);
        for v in [
            exp(nan),
            exp2(nan),
            floor(nan),
            log(nan),
            log(-1.0),
            atan(nan),
            log1p(nan),
            log1p((-1.0_f64).next_down()),
            log1p(-2.0),
            log1p(f64::NEG_INFINITY),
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
    fn atan_odd_symmetry_and_tiny_arguments() {
        // Bit-exact odd symmetry across reduction boundaries.
        for raw in [
            0.0_f64,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            f64::from_bits(0x3e40_0000_0000_0000), // 2^-27, tiny cutoff
            f64::from_bits(0x3e40_0000_0000_0000 - 1), // just below cutoff
            0.4375,
            0.5,
            0.6875,
            1.0,
            1.1875,
            1.5,
            2.4375,
            3.0,
            12.345,
            1e16,
            f64::MAX,
        ] {
            let p = atan(raw);
            let n = atan(-raw);
            assert_eq!(p.to_bits() ^ (1 << 63), n.to_bits(), "atan({raw})");
        }
        // Subnormals and tiny inputs are returned unchanged bit-for-bit.
        for bit in 0..26 {
            let x = f64::from_bits(1_u64 << bit);
            assert_eq!(atan(x).to_bits(), x.to_bits());
            assert_eq!(atan(-x).to_bits(), (-x).to_bits());
        }
    }

    #[test]
    fn log1p_catastrophic_cancellation_and_huge_inputs() {
        // Tiny |x| < 2^-53 returns x bit-for-bit, including every subnormal leading bit.
        for bit in 0..52 {
            for mantissa in [1_u64 << bit, (2_u64 << bit) - 1] {
                let x = f64::from_bits(mantissa);
                assert_eq!(log1p(x).to_bits(), x.to_bits());
                assert_eq!(log1p(-x).to_bits(), (-x).to_bits());
            }
        }
        // log1p(f64::MAX) must not overflow 1.0 + x; the result matches log(MAX).
        let huge = log1p(f64::MAX);
        let via_log = log(f64::MAX);
        assert!(huge.to_bits().abs_diff(via_log.to_bits()) <= 1);
        // log1p(x) for x in (-1, 0) negative works smoothly across reduction.
        for x in [
            -0.9,
            -0.5,
            -0.25,
            -0.1,
            0.1,
            0.25,
            0.5,
            0.9,
            1.0,
            std::f64::consts::SQRT_2 - 1.0,
        ] {
            let got = log1p(x);
            let expected = x.ln_1p();
            assert!(
                got.to_bits().abs_diff(expected.to_bits()) <= 1,
                "log1p({x}): {got:e} vs {expected:e}"
            );
        }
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
