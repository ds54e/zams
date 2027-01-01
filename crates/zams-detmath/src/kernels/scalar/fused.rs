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

#[inline]
fn two_prod(x: f64, y: f64) -> (f64, f64) {
    const SPLIT: f64 = 134217729.; // 2^27 + 1
    let xc = x * SPLIT;
    let xh = x - xc + xc;
    let xl = x - xh;
    let yc = y * SPLIT;
    let yh = y - yc + yc;
    let yl = y - yh;
    let hi = x * y;
    let lo = ((xh * yh - hi) + xh * yl + xl * yh) + xl * yl;
    (hi, lo)
}

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    let e = (a - (s - v)) + (b - v);
    (s, e)
}

// Round the inexact residual to odd before adding it to the high part.
// This is the sticky-bit adjustment in FreeBSD lib/msun/src/s_fma.c
// (add_adjusted). An opposite-sign tail steps toward zero even when
// the spacing halves at a power of two.
#[inline]
fn round_to_odd(t_hi: f64, t_lo: f64) -> f64 {
    let tb = t_hi.to_bits();
    if t_lo == 0. || tb & 1 != 0 {
        return t_hi;
    }
    let same_sign = (tb ^ t_lo.to_bits()) & SIGN == 0;
    f64::from_bits(if same_sign { tb + 1 } else { tb - 1 })
}

#[inline]
pub(crate) fn mul_add(x: f64, y: f64, z: f64) -> f64 {
    let ex = ((x.to_bits() >> 52) & 0x7ff) as u32;
    let ey = ((y.to_bits() >> 52) & 0x7ff) as u32;
    let ez = ((z.to_bits() >> 52) & 0x7ff) as u32;
    // With unbiased exponents bounded by 450 for the factors and 900
    // for the addend, Dekker splitting cannot overflow and the smallest
    // product bit (2^-1004) is still normal. Use integer arithmetic
    // outside these bounds and for severe cancellation.
    if ex.wrapping_sub(573) <= 900 && ey.wrapping_sub(573) <= 900 && ez.wrapping_sub(123) <= 1800 {
        let (p_hi, p_lo) = two_prod(x, y);
        let (s_hi, s_lo) = two_sum(z, p_hi);
        let (t_hi, t_lo) = two_sum(s_lo, p_lo);
        let es = ((s_hi.to_bits() >> 52) & 0x7ff) as u32;
        if es.wrapping_sub(55) <= 1989 {
            let res = s_hi + round_to_odd(t_hi, t_lo);
            let er = ((res.to_bits() >> 52) & 0x7ff) as u32;
            if er.wrapping_sub(55) <= 1989 {
                return res;
            }
        }
    }
    mul_add_slow(x, y, z)
}

#[cold]
#[inline(never)]
pub(crate) fn mul_add_slow(x: f64, y: f64, z: f64) -> f64 {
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

#[test]
fn boldo_melquiond_power_of_two_residual_crosses_exponent_boundary() {
    // The cross product is exactly half an ulp. A much smaller addend
    // moves it to either side of the tie without changing t_hi.
    let pow2 = |e: i32| f64::from_bits(((1023 + e) as u64) << 52);
    for scale in [-400, 0, 400] {
        for sign in [-1., 1.] {
            let x = sign * (1. + pow2(-26)) * pow2(scale);
            let y = 1. + pow2(-27);
            let (p_hi, p_lo) = two_prod(x, y);
            assert_eq!(p_lo, sign * pow2(scale - 53));
            for side in [-1., 1.] {
                let z = sign * side * pow2(scale - 109);
                let (s_hi, s_lo) = two_sum(z, p_hi);
                let (t_hi, t_lo) = two_sum(s_lo, p_lo);
                assert_eq!(t_hi, p_lo);
                assert_eq!(t_lo, z);
                let tb = t_hi.to_bits();
                let odd = round_to_odd(t_hi, t_lo).to_bits();
                if side < 0. {
                    assert_eq!(odd, tb - 1);
                    assert_eq!(odd >> 52, (tb >> 52) - 1);
                } else {
                    assert_eq!(odd, tb + 1);
                }
                let expected = mul_add_slow(x, y, z);
                assert_eq!(expected == s_hi, side < 0.);
                assert_eq!(mul_add(x, y, z).to_bits(), expected.to_bits());
            }
        }
    }
}
