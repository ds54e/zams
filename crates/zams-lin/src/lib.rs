//! Deterministic sparse linear algebra on real and complex stamps.
#![forbid(unsafe_code)]

pub mod complex;
pub mod linear;
pub mod policy;
pub mod sparse_lu;

pub use complex::Complex64;

pub type Result<T> = std::result::Result<T, zams_api::AmsError>;

fn error(s: impl Into<String>) -> zams_api::AmsError {
    zams_api::AmsError::ProtocolViolation(s.into())
}
