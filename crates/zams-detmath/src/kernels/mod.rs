// The fdlibm kernels retain upstream polynomial coefficients and evaluation order.
#![allow(
    clippy::approx_constant,
    clippy::excessive_precision,
    clippy::needless_late_init
)]

mod atan;
mod exp;
mod exp2;
mod log;
mod log1p;
mod pow;

pub(super) use {atan::atan, exp2::exp2, log::log, log1p::log1p, pow::pow};

pub(super) fn exp(x: f64) -> f64 {
    exp::exp::<false>(x)
}

fn get_high_word(x: f64) -> u32 {
    (x.to_bits() >> 32) as u32
}

fn with_set_high_word(x: f64, high: u32) -> f64 {
    f64::from_bits((u64::from(high) << 32) | (x.to_bits() & 0xffff_ffff))
}

fn with_set_low_word(x: f64, low: u32) -> f64 {
    f64::from_bits((x.to_bits() & 0xffff_ffff_0000_0000) | u64::from(low))
}

mod scale;
use scale::scalbn;

pub(super) fn floor(x: f64) -> f64 {
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1023;
    if exponent >= 52 || x == 0.0 {
        return x;
    }
    if exponent < 0 {
        return if x.is_sign_negative() { -1.0 } else { 0.0 };
    }
    let fractional = (1_u64 << (52 - exponent)) - 1;
    let truncated = f64::from_bits(bits & !fractional);
    if x.is_sign_negative() && bits & fractional != 0 {
        truncated - 1.0
    } else {
        truncated
    }
}
