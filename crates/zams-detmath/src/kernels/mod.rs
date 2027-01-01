// The fdlibm kernels retain upstream polynomial coefficients and evaluation order.
#![allow(
    clippy::approx_constant,
    clippy::excessive_precision,
    clippy::needless_late_init
)]

mod atan;
mod bits;
mod exp;
mod exp2;
mod hyperbolic;
mod log;
mod log1p;
mod pow;

pub(crate) use bits::{floor, sqrt};
use bits::{get_high_word, scalbn, with_set_high_word, with_set_low_word};
pub(crate) use exp::{exp, expm1};
pub(crate) use exp2::exp2;
pub(crate) use hyperbolic::{asinh, atanh, cosh, sinh, tanh};
pub(crate) use {atan::atan, log::log, log1p::log1p, pow::pow};

pub(super) fn fmax(x: f64, y: f64) -> f64 {
    if y.is_nan() || x > y || (x == y && x.is_sign_positive()) {
        x
    } else {
        y
    }
}

pub(super) fn fmin(x: f64, y: f64) -> f64 {
    -fmax(-x, -y)
}

pub(super) fn lround(x: f64) -> std::ffi::c_long {
    use std::ffi::c_long;
    // Match Linux libm's integer-indefinite result for domain errors.
    if !x.is_finite() {
        return c_long::MIN;
    }
    let a = x.abs();
    let integer = floor(a);
    let rounded = integer + f64::from(a - integer >= 0.5);
    if rounded >= -(c_long::MIN as f64) {
        c_long::MIN
    } else {
        rounded.copysign(x) as c_long
    }
}

pub(crate) mod scalar;

#[test]
fn internal_kernels_propagate_quiet_and_signaling_nans() {
    // These functions have no C export. Only the export wrapper fixes the payload.
    for bits in [0x7ff8_1234_5678_9abc, 0xfff0_1234_5678_9abc] {
        let x = f64::from_bits(std::hint::black_box(bits));
        for (name, value) in [
            ("expm1", expm1(x)),
            ("log10", scalar::log10(x)),
            ("sin", scalar::sin(x)),
            ("cos", scalar::cos(x)),
            ("tan", scalar::tan(x)),
            ("cbrt", scalar::cbrt(x)),
            ("scalbn", scalbn(x, -1023)),
        ] {
            assert!(value.is_nan(), "{name} input {bits:#018x} returned {value}");
        }
    }
}
