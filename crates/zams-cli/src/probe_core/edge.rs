//! Numerical primitives for linear crossing and waveform interpolation.
use crate::scaled::Scaled;

// The two endpoints can be finite even when their difference overflows.
pub fn fraction(start: f64, end: f64, at: f64) -> f64 {
    let span = end - start;
    if span.is_finite() {
        (at - start) / span
    } else {
        (0.5 * at - 0.5 * start) / (0.5 * end - 0.5 * start)
    }
}

// Error-free subtraction (TwoDiff). Both parts matter when the threshold is
// close to the signal at coordinate zero.
pub fn difference(a: f64, b: f64) -> (f64, f64) {
    let hi = a - b;
    let b_virtual = a - hi;
    (hi, (a - (hi + b_virtual)) + (b_virtual - b))
}

pub fn crossing_coordinate(t0: f64, t: f64, x: f64, y: f64, level: f64) -> f64 {
    if t0 == t || y == level {
        return t;
    }
    let straddles_zero = |a: f64, b: f64| (a < 0. && b > 0.) || (b < 0. && a > 0.);
    let left = fraction(y, x, level);
    let right = fraction(x, y, level);
    if !straddles_zero(t0, t) {
        // A weight can round to zero even when its product with the
        // coordinate span is normal. Form the offset with its own exponent.
        if !left.is_normal() || !right.is_normal() {
            let (base, end, signal, other) = if right < left {
                (t0, t, x, y)
            } else {
                (t, t0, y, x)
            };
            let mut denominator = Scaled::new(other - signal);
            if !denominator.mantissa.is_finite() {
                denominator = Scaled::new(0.5 * other - 0.5 * signal);
                denominator.exponent += 1;
            }
            let offset = Scaled::new(end - base)
                .mul(Scaled::new(level - signal))
                .div(denominator);
            return (base + offset.value()).clamp(t0.min(t), t0.max(t));
        }
        return weighted_interpolation(t0, t, left, right);
    }
    // Away from cancellation, the ordinary weights preserve the distance to
    // either endpoint without scaling a small signal difference down further.
    let (u, v) = (t0 * left, t * right);
    if left.is_normal() && right.is_normal() && (u.abs() * 0.5 > v.abs() || v.abs() * 0.5 > u.abs())
    {
        return u + v;
    }

    // Solve t0*(y-level) - t*(x-level) over y-x. Scale the coordinates
    // by a power of two to keep products finite. Compute both distances to
    // the threshold before the determinant so a rounded intercept cannot
    // turn a small, nonzero crossing into zero.
    let exponent = t0.abs().max(t.abs()).to_bits() & f64::INFINITY.to_bits();
    let scale = f64::from_bits(exponent).max(f64::MIN_POSITIVE);
    let a = (t0 / scale) * 0.25;
    let b = (t / scale) * 0.25;
    if a.is_normal() && b.is_normal() {
        let magnitude = x.abs().max(y.abs());
        // Leave headroom for differences and lift small residuals before
        // multiplying by the scaled coordinates. Even unit-sized signals
        // can have a subnormal threshold at a resolvable crossing time.
        let exponent = (magnitude.to_bits() >> 52) as i32 - 1023;
        let factor = 2_f64.powi((1020 - exponent).min(1022));
        let (x, y, level) = (x * factor, y * factor, level * factor);
        let (dx, ex) = difference(x, level);
        let (dy, ey) = difference(y, level);
        let product = b * dx;
        let numerator =
            (a.mul_add(dy, -product) - b.mul_add(dx, -product)) + a.mul_add(ey, -b * ex);
        let denominator = ((y - x) * 0.25) / scale;
        let hit = if denominator.is_normal() {
            numerator / denominator
        } else {
            (numerator / (y - x) * 4.) * scale
        };
        return hit.clamp(t0.min(t), t0.max(t));
    }
    if !straddles_zero(x, y) {
        // A weight may underflow before multiplying its large coordinate.
        // For like-signed signals all three differences are representable.
        let span = Scaled::new(y - x);
        let from_left = Scaled::new(t0).mul(Scaled::new(y - level)).div(span);
        let from_right = Scaled::new(t).mul(Scaled::new(level - x)).div(span);
        return from_left
            .add(from_right)
            .value()
            .clamp(t0.min(t), t0.max(t));
    }
    // At extreme scale ratios one normalized coordinate can vanish.
    // Anchor at the nearer endpoint to preserve its contribution.
    let (near_t, near_y, far_t, far_y) = if t0.abs() < t.abs() {
        (t0, x, t, y)
    } else {
        (t, y, t0, x)
    };
    let slope = far_y / far_t - near_y / far_t;
    let intercept = if slope.is_finite() {
        slope.mul_add(-near_t, near_y)
    } else {
        weighted_interpolation(x, y, fraction(t, t0, 0.), fraction(t0, t, 0.))
    }
    .clamp(x.min(y), x.max(y));
    if level == intercept {
        return 0.;
    }
    let (end, signal) = if (level > intercept) == (x > intercept) {
        (t0, x)
    } else {
        (t, y)
    };
    let slope = end / (signal - intercept);
    let offset = level - intercept;
    if slope.is_normal() && offset.is_finite() {
        (slope * offset).clamp(0_f64.min(end), 0_f64.max(end))
    } else {
        end * fraction(intercept, signal, level)
    }
}

/// Linear interpolation with exact sampled endpoints, even at very different scales.
pub fn interpolate(x: f64, y: f64, t: f64) -> f64 {
    if t <= 0. {
        x
    } else if t >= 1. {
        y
    } else {
        weighted_interpolation(x, y, 1. - t, t)
    }
}

pub fn weighted_interpolation(x: f64, y: f64, left: f64, right: f64) -> f64 {
    if x == y {
        return x;
    }
    // Anchor at the smaller magnitude for like signs. The difference is
    // finite and a single rounded multiply-add is monotone in the weight.
    let value = if x.is_sign_positive() != y.is_sign_positive() {
        x * left + y * right
    } else if x.abs() <= y.abs() {
        (y - x).mul_add(right, x)
    } else {
        (x - y).mul_add(left, y)
    };
    if value.is_nan() {
        value
    } else {
        value.clamp(x.min(y), x.max(y))
    }
}
