//! Time, boundary protocol and deterministic test support for zams.
mod canonical;
#[doc(hidden)]
pub use canonical::{clean_canonicalize, plain_drive_path, verbatim_drive};
pub mod env;
pub use env::{AdapterMode, GearLte, SolverPolicy, ZamsEnv};
pub mod manifest;
#[cfg(test)]
pub mod mock;
pub mod noise;
pub mod result_v3;
pub mod solvpol2;
pub use solvpol2::{decode_solvpol2, encode_solvpol2, ResolvedSolverPolicy};
mod spectre_comments;
#[doc(hidden)]
pub use spectre_comments::spectre_line;
pub mod time;
pub mod types;

pub use manifest::*;
#[cfg(test)]
pub use mock::*;
pub use time::*;
pub use types::*;

#[cfg(test)]
mod tests;

pub mod support;
