//! Same-binary comparison harness for the in-tree Device/DAE IR.
#![forbid(unsafe_code)]

pub mod fixture;
mod legacy;

pub use legacy::LegacyMatchAssembler;
pub use zams_solve::dae_ir::{DeviceIr as DaeDevice, *};
