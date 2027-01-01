//! Rust-only regression fixtures for the CLI unit test harness.
#![forbid(unsafe_code)]

#[path = "../ffi/lib.rs"]
mod errors;
mod plot;
mod reports;
mod sensitivity;
mod session;
mod transient;

#[cfg(test)]
#[path = "../tests/rust/op_sens.rs"]
mod op_sens_tests;

use session::Error;
use zams_api::AmsError;

type Result<T> = std::result::Result<T, Error>;

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn solve(error: AmsError) -> Error {
    Error::Solve(error.to_string())
}

fn builtin_builder(deck: &zams_solve::SpiceDeck) -> Result<zams_solve::CircuitBuilder> {
    deck.builtin_builder()
        .map_err(|e| Error::Parse(e.to_string()))
}
