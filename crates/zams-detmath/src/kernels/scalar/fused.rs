//! Single-rounding binary64 multiply-add without a call to the platform fma.
const SIGN: u64 = 1 << 63;

// Value = mantissa * 2^exponent. Inputs are finite and nonzero.
fn parts(x: f64) -> (u128, i32) {
    let bits = x.abs().to_bits();
    let e = (bits >> 52) as i32;
    let fraction = bits & ((1 << 52) - 1);
    let m = if e == 0 {
        fraction
    } else {
        fraction | (1 << 52)
    };
    (u128::from(m), e.max(1) - 1075)
}

// Align the leading bit at 126, leaving one bit for a carry. Both
// significands (at most 106 and 53 bits) fit exactly before alignment.
fn normalize(m: u128, e: i32, sign: u64) -> (i32, u128, u64) {
    let shift = m.leading_zeros() - 1;
    (e - shift as i32, m << shift, sign)
}

pub(crate) fn mul_add(x: f64, y: f64, z: f64) -> f64 {
    if !x.is_finite() || !y.is_finite() || x == 0. || y == 0. {
        return x * y + z;
    }
    if z == 0. {
        return x * y;
    }
    if !z.is_finite() {
        return z;
    }
    let (a, ea) = parts(x);
    let (b, eb) = parts(y);
    let (c, ec) = parts(z);
    let p = normalize(a * b, ea + eb, (x.to_bits() ^ y.to_bits()) & SIGN);
    let q = normalize(c, ec, z.to_bits() & SIGN);
    let ((e, hi, sign), (f, lo, other)) = if p >= q { (p, q) } else { (q, p) };
    // A discarded tail is possible only when cancellation cannot expose
    // it. Jam it into the low bit to distinguish both sides of a tie.
    let shift = (e - f).min(127);
    let aligned = (lo >> shift) | u128::from(lo.trailing_zeros() < shift as u32);
    let sum = if sign == other {
        hi + aligned
    } else {
        hi - aligned
    };
    if sum == 0 {
        return 0.;
    }
    let top = 127 - sum.leading_zeros() as i32;
    let exponent = e + top;
    if exponent > 1023 {
        return f64::from_bits(sign | f64::INFINITY.to_bits());
    }
    if exponent < -1075 {
        return f64::from_bits(sign);
    }
    let shift = (top - 52).max(-1074 - e);
    let significand = if shift <= 0 {
        (sum << -shift) as u64
    } else if shift == 128 {
        u64::from(sum > (1 << 127))
    } else {
        let truncated = (sum >> shift) as u64;
        let half = 1_u128 << (shift - 1);
        let tail = sum & ((half - 1) | half);
        truncated + u64::from(tail > half || (tail == half && truncated & 1 != 0))
    };
    // Add the implicit bit into the biased exponent. A rounding carry
    // also handles the subnormal/normal and finite/infinite boundaries.
    let bias = (exponent + 1022).max(0) as u64;
    f64::from_bits(sign | ((bias << 52) + significand))
}
