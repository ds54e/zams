//! The solver's unit tests and private kernel harness also need process helpers.
//! Keep those imports out of the C fixture builder shared by integration tests.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod fixture;

#[allow(unused_imports)]
pub use fixture::{build_dir, compile};
#[allow(unused_imports)]
pub use std::env::{consts::EXE_SUFFIX, current_exe, temp_dir};
