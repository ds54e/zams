//! In-process C SDK. All foreign memory access lives in ffi/.
#![deny(unsafe_op_in_unsafe_fn)]

#[cfg(not(panic = "unwind"))]
compile_error!("zams-capi requires panic=unwind");

#[path = "../ffi/lib.rs"]
mod ffi;
mod plot;
mod reports;
mod session;
mod transient;

use session::Error;
use zams_api::AmsError;

type Result<T> = std::result::Result<T, Error>;

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn solve(error: AmsError) -> Error {
    Error::Solve(error.to_string())
}
