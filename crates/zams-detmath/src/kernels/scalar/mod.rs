//! Solver-only binary64 kernels. The trigonometric, log10 and hypot routines
//! are adapted from rust-lang/libm 0.2.16 (see LICENSE-libm.txt). Keep the
//! original coefficients and use checked indexing for Payne-Hanek reduction.
use super::{atan, floor, get_high_word, scalbn, sqrt, with_set_low_word};
fn fabs(x: f64) -> f64 {
    x.abs()
}
mod acos;
mod asin;
mod atan2;
mod fused;
#[cfg(test)]
pub(crate) use fused::mul_add_slow;
mod hypot;
mod k_cos;
mod k_sin;
mod k_tan;
mod log10;
mod rem_pio2;
mod rem_pio2_large;

pub use {acos::acos, asin::asin, atan2::atan2, hypot::hypot};
pub(crate) use {fused::mul_add, log10::log10};
use {
    k_cos::k_cos, k_sin::k_sin, k_tan::k_tan, rem_pio2::rem_pio2, rem_pio2_large::rem_pio2_large,
};

fn get_low_word(x: f64) -> u32 {
    x.to_bits() as u32
}

// Dekker split for the rounded square and its residual. Callers scale or
// range-reduce the input first to keep the products in range.
fn sq(x: f64) -> (f64, f64) {
    const SPLIT: f64 = 134217729.; // 2^27 + 1
    let xc = x * SPLIT;
    let xh = x - xc + xc;
    let xl = x - xh;
    let hi = x * x;
    let lo = xh * xh - hi + 2. * xh * xl + xl * xl;
    (hi, lo)
}

pub fn sin_cos(x: f64) -> (f64, f64) {
    if x.abs() < 3.725290298461914e-9 {
        return (x, 1.);
    }
    if x.abs() <= std::f64::consts::FRAC_PI_4 {
        return (k_sin(x, 0., 0), k_cos(x, 0.));
    }
    let (n, hi, lo) = rem_pio2(x);
    let s = k_sin(hi, lo, 1);
    let c = k_cos(hi, lo);
    match n & 3 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

pub fn sin(x: f64) -> f64 {
    if x.abs() < 3.725290298461914e-9 {
        return x;
    }
    if x.abs() <= std::f64::consts::FRAC_PI_4 {
        return k_sin(x, 0., 0);
    }
    let (n, hi, lo) = rem_pio2(x);
    match n & 3 {
        0 => k_sin(hi, lo, 1),
        1 => k_cos(hi, lo),
        2 => -k_sin(hi, lo, 1),
        _ => -k_cos(hi, lo),
    }
}

pub fn cos(x: f64) -> f64 {
    if x.abs() < 3.725290298461914e-9 {
        return 1.;
    }
    if x.abs() <= std::f64::consts::FRAC_PI_4 {
        return k_cos(x, 0.);
    }
    let (n, hi, lo) = rem_pio2(x);
    match n & 3 {
        0 => k_cos(hi, lo),
        1 => -k_sin(hi, lo, 1),
        2 => -k_cos(hi, lo),
        _ => k_sin(hi, lo, 1),
    }
}

pub fn tan(x: f64) -> f64 {
    if x.abs() < 3.725290298461914e-9 {
        return x;
    }
    if x.abs() <= std::f64::consts::FRAC_PI_4 {
        return k_tan(x, 0., 0);
    }
    let (n, hi, lo) = rem_pio2(x);
    k_tan(hi, lo, n & 1)
}

pub(crate) fn powi(mut x: f64, exponent: i32) -> f64 {
    let base = x;
    let mut n = exponent.unsigned_abs();
    let mut result = 1.;
    while n != 0 {
        if n & 1 != 0 {
            result *= x;
        }
        n >>= 1;
        x *= x;
    }
    if exponent >= 0 {
        result
    } else if result.is_infinite() {
        // A reciprocal can be a representable subnormal even if the
        // corresponding positive power overflowed.
        super::pow(base, f64::from(exponent))
    } else {
        result.recip()
    }
}

// Normalize before cubing so neither extreme exponents nor subnormals
// lose the correction. The rounded square and its tail recover y^3 - m.
pub(crate) fn cbrt(x: f64) -> f64 {
    if !x.is_finite() || x == 0. {
        return x;
    }
    let (a, shift) = if x.is_subnormal() {
        (x.abs() * (1_u64 << 54) as f64, 54)
    } else {
        (x.abs(), 0)
    };
    let e = (a.to_bits() >> 52) as i32 - 1023;
    let k = e.div_euclid(3);
    let m = scalbn(a, -3 * k);
    let y = super::pow(m, 1. / 3.);
    let (sq_hi, sq_lo) = sq(y);
    let residual = mul_add(y, sq_hi, -m) + y * sq_lo;
    scalbn(y - residual / (3. * sq_hi), k - shift / 3).copysign(x)
}

#[test]
fn cube_root_matches_integer_fma_correction_across_exponents() {
    for e in 0..2047_u64 {
        for fraction in [1, 0x5_5555_5555_5555, 0xf_ffff_ffff_ffff] {
            let x = f64::from_bits((e << 52) | fraction);
            let shift = if e == 0 { 54 } else { 0 };
            let a = scalbn(x, shift);
            let k = ((a.to_bits() >> 52) as i32 - 1023).div_euclid(3);
            let m = scalbn(a, -3 * k);
            let y = super::pow(m, 1. / 3.);
            let square = y * y;
            let residual = mul_add_slow(y, square, -m) + y * mul_add_slow(y, y, -square);
            let expected = scalbn(y - residual / (3. * square), k - shift / 3);
            assert_eq!(cbrt(x).to_bits(), expected.to_bits());
            assert_eq!(cbrt(-x).to_bits(), (-expected).to_bits());
        }
    }
}
