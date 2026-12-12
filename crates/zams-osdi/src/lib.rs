//! Native compact models for the AMS solver. Open a trusted library, configure an
//! instance, then use its local scatter map to assemble raw residuals and Jacobians.
//! An arena owns its instance and shares an immutable configured model. Share it behind a mutex and give each
//! solver trajectory its own value snapshot.
pub mod abi;
mod arena;
pub mod binning;
mod error;
mod library;
mod limiter;
mod noise;
pub use noise::{NoiseCapability, NoiseTape, WhiteNoiseSample, WhiteNoiseSource};
mod purity;
mod scatter;
pub use arena::{
    InstanceBuilder, InstanceEvalOutput, InstanceTemplate, OsdiArena, OsdiModel, OsdiStateSnapshot,
    ParamProbe, ParamScope, QualificationCache,
};
pub use error::{OsdiError, OsdiInitErrorReport, Result};
pub use library::{AbiVersion, OsdiLibrary};
pub use purity::{Purity, PurityReport};
pub use scatter::{ScatterMap, SlotClass};
