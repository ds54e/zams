//! Native solver entry point. Share the binary64 implementations with the
//! preload library, but omit the C exports and the OSDI-only exp2 table.
// The fdlibm kernels retain upstream polynomial coefficients and evaluation order.
#![allow(
    clippy::approx_constant,
    clippy::excessive_precision,
    clippy::needless_late_init
)]

mod atan;
mod bits;
mod exp;
mod hyperbolic;
mod log;
mod log1p;
mod pow;

pub(crate) use bits::{floor, sqrt};
use bits::{get_high_word, scalbn, with_set_high_word, with_set_low_word};
pub(crate) use exp::exp;
pub use exp::expm1;
pub(crate) use hyperbolic::atanh;
pub use hyperbolic::{asinh, cosh, sinh, tanh};
pub use {atan::atan, log::log, log1p::log1p, pow::pow};

// The C wrappers retain their published exponential evaluation order.
// Device models use compensated range reduction.
pub fn compensated_exp(x: f64) -> f64 {
    exp::kernel::<true, false>(x)
}

pub(crate) mod scalar;
