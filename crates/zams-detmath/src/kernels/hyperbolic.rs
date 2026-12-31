// Adapted from rust-lang/libm 0.2.16 (see LICENSE-libm.txt). Use expm1
// near zero and keep exp(x)/2 representable beyond the overflow of exp.
use super::{exp, expm1, log, log1p, sqrt};

fn half_exp(a: f64) -> f64 {
    // 2043*ln(2) is exceptionally close to its binary64 representation.
    let scale = f64::from_bits((1023 + 1021) << 52);
    exp(a - f64::from_bits(0x4096_2066_151a_dd8b)) * scale * scale
}

pub(crate) fn sinh(x: f64) -> f64 {
    let a = x.abs();
    let value = if a >= 709. {
        half_exp(a)
    } else {
        let t = expm1(a);
        if a < 1. {
            0.5 * (2. * t - t * t / (1. + t))
        } else {
            0.5 * (t + t / (1. + t))
        }
    };
    value.copysign(x)
}

pub(crate) fn cosh(x: f64) -> f64 {
    let a = x.abs();
    if a < std::f64::consts::LN_2 {
        let t = expm1(a);
        1. + t * t / (2. * (1. + t))
    } else if a < 709. {
        let t = exp(a);
        0.5 * (t + t.recip())
    } else {
        half_exp(a)
    }
}

pub(crate) fn tanh(x: f64) -> f64 {
    let a = x.abs();
    let value = if a > 20. {
        1.
    } else if a > 0.5493061443340549 {
        1. - 2. / (expm1(2. * a) + 2.)
    } else if a > 0.25541281188299536 {
        let t = expm1(2. * a);
        t / (t + 2.)
    } else {
        let t = expm1(-2. * a);
        -t / (t + 2.)
    };
    value.copysign(x)
}

pub(crate) fn asinh(x: f64) -> f64 {
    let a = x.abs();
    let value = if a >= 67108864. {
        log(a) + std::f64::consts::LN_2
    } else if a >= 2. {
        log(2. * a + 1. / (sqrt(a * a + 1.) + a))
    } else {
        log1p(a + a * a / (sqrt(a * a + 1.) + 1.))
    };
    value.copysign(x)
}

pub(crate) fn atanh(x: f64) -> f64 {
    let a = x.abs();
    if a < 0.5 {
        return (0.5 * log1p(2. * a + 2. * a * a / (1. - a))).copysign(x);
    }
    (0.5 * log1p(2. * a / (1. - a))).copysign(x)
}
