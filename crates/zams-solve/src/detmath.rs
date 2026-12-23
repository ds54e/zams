//! Compile only the numerical kernels into the solver rlib. The optional
//! preload library owns the C exports and is never linked into the solver.
#![allow(
    clippy::approx_constant,
    clippy::excessive_precision,
    clippy::needless_late_init
)]
#[path = "../../zams-detmath/src/kernels/scale.rs"]
mod scale;
use scale::scalbn;
#[path = "../../zams-detmath/src/kernels/exp.rs"]
mod exponential;
#[path = "../../zams-detmath/src/kernels/log.rs"]
mod logarithm;
pub(crate) use logarithm::log;

pub(crate) fn exp(x: f64) -> f64 {
    exponential::exp::<true>(x)
}

pub(crate) fn log1p(x: f64) -> f64 {
    let u = 1. + x;
    if u == 1. {
        return x;
    }
    if u <= 0. || !u.is_finite() {
        return log(u);
    }
    // Restore the low part of 1+x before it is lost in log(u).
    let low = if x.abs() < 1. {
        x - (u - 1.)
    } else {
        (x - u) + 1.
    };
    logarithm::log_corrected(u, low / u)
}

pub(crate) fn expm1(x: f64) -> f64 {
    if x.abs() > 0.5 || !x.is_finite() {
        return exponential::kernel::<true, true>(x);
    }
    // Sum x + x²/2! + ... directly around zero. The first omitted term
    // is bounded by 0.5^18/18!, well below one ulp throughout this interval.
    if x == 0. {
        return x;
    }
    const RECIP: [f64; 15] = {
        let mut r = [0.; 15];
        let mut i = 0;
        while i < r.len() {
            r[i] = 1. / (17 - i) as f64;
            i += 1;
        }
        r
    };
    let mut p = 1.;
    for r in RECIP {
        p = 1. + x * (p * r);
    }
    x + (0.5 * x * x) * p
}

#[test]
fn cancellation_and_range_reduction() {
    // Decimal, 100 digits, evaluated at the exact binary64 inputs.
    // Split each reference into its nearest f64 and a signed ulp tail.
    for (value, nearest, tail) in [
        (
            exp(-43.971291315274854),
            8.007755780489915e-20_f64,
            0.32980521,
        ),
        (log(0.6989502412766088), -0.35817572486639143, -0.18340919),
        (
            log1p(-1.6678432946350554e-16),
            -1.6678432946350556e-16,
            0.43580396,
        ),
        (log1p(0.4009866211022597), 0.3371767177748401, -0.17503667),
        (expm1(0.38654351601728565), 0.47188444622179787, -0.08056297),
        (expm1(0.5), 0.6487212707001282, -0.42618180),
        (expm1(0.5_f64.next_up()), 0.6487212707001283, 0.22253947),
        (expm1(1.0629020097608086), 1.8947594318361836, 0.23003049),
        (expm1(37.08428936822575), 1.2749766698944998e16, -0.21145287),
    ] {
        let ulp = nearest.next_up() - nearest;
        let error = ((value - nearest) / ulp - tail).abs();
        assert!(error <= 1.1, "{value} differs by {error} ulp");
    }
}
