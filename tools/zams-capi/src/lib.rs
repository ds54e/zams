//! In-process C SDK. Foreign memory access is confined to the ABI wrappers.
#![deny(unsafe_op_in_unsafe_fn)]

#[cfg(not(panic = "unwind"))]
compile_error!("zams-capi requires panic=unwind");

#[path = "../ffi/lib.rs"]
mod ffi;
mod plot;
mod reports;
mod sensitivity;
mod session;
mod transient;

#[cfg(test)]
#[path = "../tests/rust/op_sens.rs"]
mod op_sens_tests;

use session::Error;
use std::ffi::c_char;
use zams_api::AmsError;

type Result<T> = std::result::Result<T, Error>;

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn solve(error: AmsError) -> Error {
    Error::Solve(error.to_string())
}

// The same guarded result transfer as the other session analyses. The empty
// selection has a single representation so a lost count cannot select all.
ffi::run!(
    zams_session_op_sens,
    |s, probe: *const c_char, params: *const *const c_char, count: usize| {
        let probe = ffi::string(probe)?;
        if count == 0 && !params.is_null() {
            return Err(invalid("expected NULL for all parameters"));
        }
        let names = ffi::array(params, count, 1024)?
            .iter()
            .map(|&name| ffi::string(name))
            .collect::<Result<Vec<_>>>()?;
        ffi::ZamsResult::from_columns(s.op_sens(probe, &names)?, None)
    }
);
