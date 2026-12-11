//! Invert the lower tail so rounding near 1 cannot create an infinite sample.
use std::f64::consts::PI;

// Integral of the standard normal density from 0 to x, for |x| <= 2.
// Accumulating the centered probability preserves very narrow truncations.
fn centered_cdf(x: f64) -> f64 {
    let mut term = x;
    let mut sum = x;
    for k in 1..=24 {
        term *= -0.5 * x * x / f64::from(k);
        sum += term / f64::from(2 * k + 1);
    }
    sum / (2. * PI).sqrt()
}

// Laplace continued fraction for the normal survival function at x >= 2.
// A fixed depth gives double precision at the transition and in the tail.
fn tail(x: f64) -> f64 {
    let fraction = (1..=96).rev().fold(0., |f, k| f64::from(k) / (x + f));
    (-0.5 * x * x).exp() / ((2. * PI).sqrt() * (x + fraction))
}

pub(crate) fn survival(x: f64) -> f64 {
    if x >= 2. {
        tail(x)
    } else if x <= -2. {
        1. - tail(-x)
    } else {
        0.5 - centered_cdf(x)
    }
}

fn poly(coeff: &[f64], x: f64) -> f64 {
    coeff.iter().fold(0.0_f64, |v, &c| v.mul_add(x, c))
}

// Acklam's rational probit followed by one Halley correction.
fn probit(p: f64, centered: f64) -> f64 {
    let x = if p < 0.02425 {
        let q = (-2. * p.ln()).sqrt();
        poly(
            &[
                -0.007784894002430293,
                -0.3223964580411365,
                -2.400758277161838,
                -2.549732539343734,
                4.374664141464968,
                2.938163982698783,
            ],
            q,
        ) / poly(
            &[
                0.007784695709041462,
                0.3224671290700398,
                2.445134137142996,
                3.754408661907416,
                1.,
            ],
            q,
        )
    } else {
        let q = centered;
        let r = q * q;
        q * poly(
            &[
                -39.69683028665376,
                220.9460984245205,
                -275.9285104469687,
                138.357751867269,
                -30.66479806614716,
                2.506628277459239,
            ],
            r,
        ) / poly(
            &[
                -54.47609879822406,
                161.5858368580409,
                -155.6989798598866,
                66.80131188771972,
                -13.28068155288572,
                1.,
            ],
            r,
        )
    };
    let residual = if x > -2. {
        centered_cdf(x) - centered
    } else {
        tail(-x) - p
    };
    let e = residual * (2. * PI).sqrt() * (0.5 * x * x).exp();
    x - e / (1. + 0.5 * x * e)
}

pub(super) fn truncated(u: f64, limit: f64) -> f64 {
    let magnitude = (2. * u - 1.).abs();
    let (p, centered) = if limit < 2. {
        let centered = -magnitude * centered_cdf(limit);
        (0.5 + centered, centered)
    } else {
        let lo = tail(limit);
        let p = (1. - 2. * lo).mul_add(u.min(1. - u), lo);
        (p, -magnitude * (0.5 - lo))
    };
    (-probit(p, centered)).clamp(0., limit).copysign(u - 0.5)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn central_and_tail_quantiles_and_tiny_cutoffs() {
        for (p, x) in [
            (0.5, 0.),
            (0.025, -1.959963984540054),
            (1e-12, -7.034483825301132),
        ] {
            assert!((truncated(p, 40.) - x).abs() < 3e-14);
        }
        // Phi^-1(Phi(-1)+0.25*(Phi(1)-Phi(-1))).
        assert!((truncated(0.25, 1.) + 0.441770546686581).abs() < 2e-15);
        assert!((truncated(0.75, 1e-20) / 1e-20 - 0.5).abs() < 2e-15);
        for limit in [1e-20, 0.001, 1., 2., 10., 1e200] {
            for u in [f64::EPSILON / 2., 0.5, 1. - f64::EPSILON / 2.] {
                assert!(truncated(u, limit).abs() <= limit);
            }
        }
    }
}
