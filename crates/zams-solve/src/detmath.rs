//! Compile only the numerical kernels into the solver rlib. The optional
//! preload library owns the C exports and is never linked into the solver.
// The standalone dormancy benchmark uses only a subset of this module.
// Format this module once in its owning crate (Rust 2024).
#[rustfmt::skip]
#[allow(dead_code, unused_imports)]
#[path = "../../zams-detmath/src/kernels/scale.rs"]
mod kernels;
// Share the solver's exact scalar operations with CLI behavioral laws.
#[allow(unused_imports)]
pub use kernels::{
    asinh, atan, compensated_exp as exp, cosh, expm1, log, log1p, pow,
    scalar::{acos, asin, atan2, cos, hypot, sin, sin_cos, tan},
    sinh, tanh,
};
#[allow(unused_imports)]
pub(crate) use kernels::{
    atanh, floor,
    scalar::{cbrt, log10, mul_add, powi},
    sqrt,
};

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
