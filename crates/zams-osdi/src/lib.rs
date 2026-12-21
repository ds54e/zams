//! Native compact models for the AMS solver. Open a trusted library, configure an
//! instance, then use its local scatter map to assemble raw residuals and Jacobians.
//! An arena owns its instance and shares an immutable configured model. Share it behind a mutex and give each
//! solver trajectory its own value snapshot.
//!
//! For SKY130 or BSIM4, build the Berkeley ECL-2.0 descriptor from the
//! pinned bundle at the repository root.
//!
//! ```sh
//! python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py "$ZAMS_OSDI_DIR" target/bsim4_ecl.osdi
//! ```
//!
//! Load the resulting file with [OsdiLibrary::load].
//! [OsdiArena::noise_tape] records all sources on a frequency grid.
//! [OsdiArena::white_noise] also returns the intrinsic [Bsim4ChannelNoise]
//! at the same bias for periodic and clocked noise evaluation.
pub mod abi;
mod arena;
pub mod binning;
mod error;
mod library;
mod limiter;
#[cfg(test)]
#[path = "../tests/support/mock.rs"]
mod mock;
pub mod mos;
mod noise;
pub use noise::{
    Bsim4ChannelNoise, DrainGate, NoiseCapability, NoiseTape, WhiteNoiseSample, WhiteNoiseSource,
};
mod purity;
mod scatter;
pub use arena::{
    InstanceBuilder, InstanceEvalOutput, InstanceTemplate, MappedStamp, OsdiArena,
    OsdiBypassSnapshot, OsdiModel, OsdiStateSnapshot, ParamProbe, ParamScope, QualificationCache,
};
pub use error::{OsdiError, OsdiInitErrorReport, Result};
pub use library::{AbiVersion, ModelInfo, OpvarInfo, OsdiLibrary};
pub use purity::{Purity, PurityReport};
pub use scatter::{ScatterMap, SlotClass};
