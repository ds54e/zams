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
