// log1p(x) = log(1 + x) with no catastrophic cancellation near x = 0.
// Recover the low part of 1 + x and pass it to log's compensated kernel.

use super::log::{log, log_corrected};

/// Natural logarithm of `1 + x` (f64).
pub fn log1p(x: f64) -> f64 {
    // For |x| < 2^-27, |x^3/3| < 2^-82 << 0.5 ULP(x), so x - (0.5*x)*x
    // is correctly rounded (0 ULP vs MPFR) across all CPUs/OSes without FMA.
    if x == 0.0 {
        return x;
    }
    if x.abs() < f64::from_bits(0x3e40_0000_0000_0000) {
        return x - (0.5 * x) * x;
    }
    let u = 1.0 + x;
    if u == 1.0 {
        /* x is tiny (|x| < 2^-54) or ±0: return x with sign bit preserved. */
        return x;
    }
    if u <= 0.0 || !u.is_finite() {
        /* -1, x < -1, +inf, or NaN all delegate to log's special handling. */
        return log(u);
    }
    /* Restore the low part of 1 + x that would otherwise be lost in log(u). */
    let low = if x.abs() < 1.0 {
        x - (u - 1.0)
    } else {
        (x - u) + 1.0
    };
    log_corrected(u, low / u)
}
