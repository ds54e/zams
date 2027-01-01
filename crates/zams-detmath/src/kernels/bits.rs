// All three exponential kernels pass a reduced significand near one and
// an exponent in [-1075, 1024]. Keep the first multiplication normal so a
// subnormal result rounds only once, in the final multiplication.
pub(super) fn scalbn(mut x: f64, mut n: i32) -> f64 {
    if n > 1023 {
        x *= 2.0;
        n -= 1;
    } else if n < -1022 {
        x *= f64::from_bits((1023 - 54) << 52);
        n += 54;
    }
    x * f64::from_bits(((n + 1023) as u64) << 52)
}

pub(super) fn get_high_word(x: f64) -> u32 {
    (x.to_bits() >> 32) as u32
}

pub(super) fn with_set_high_word(x: f64, high: u32) -> f64 {
    f64::from_bits((u64::from(high) << 32) | (x.to_bits() & 0xffff_ffff))
}

pub(super) fn with_set_low_word(x: f64, low: u32) -> f64 {
    f64::from_bits((x.to_bits() & 0xffff_ffff_0000_0000) | u64::from(low))
}

#[inline]
pub(crate) fn floor(x: f64) -> f64 {
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1023;
    if (exponent as u32) < 52 {
        let shift = (52 - exponent) as u32;
        let fractional = (1_u64 << shift) - 1;
        let borrow = (((bits as i64) >> 63) as u64) & u64::from((bits & fractional) != 0);
        return f64::from_bits((bits & !fractional) + (borrow << shift));
    }
    if exponent >= 52 || (bits << 1) == 0 {
        return x;
    }
    f64::from_bits((((bits as i64) >> 63) as u64) & (-1.0_f64).to_bits())
}

// IEEE square root is a correctly rounded Rust primitive.
pub(crate) fn sqrt(x: f64) -> f64 {
    x.sqrt()
}
