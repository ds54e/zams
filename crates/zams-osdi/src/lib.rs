#![deny(clippy::undocumented_unsafe_blocks)]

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
pub use arena::opvars::PinStamp;
pub mod binning;
mod error;
mod library;
mod lifecycle;
pub use lifecycle::Lifecycle;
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
    EvalBias, InstanceBuilder, InstanceEvalOutput, InstanceSlab, InstanceTemplate, MappedStamp,
    OsdiArena, OsdiBypassSnapshot, OsdiModel, OsdiStateSnapshot, ParamProbe, ParamScope,
    QualificationCache, SIMULATOR_VERSION,
};
pub use error::{OsdiError, OsdiInitErrorReport, Result};
pub use library::{AbiVersion, ModelInfo, OpvarInfo, OsdiLibrary};
pub use purity::{Purity, PurityReport};
pub use scatter::{ScatterMap, SlotClass};

/// Check source even for targets and optional fixtures excluded by this build.
/// Clippy separately checks the compiled syntax including multiline blocks.
#[test]
fn all_native_blocks_document_their_invariants() {
    fn check(dir: &std::path::Path) {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                check(&path);
            } else if path.extension().is_some_and(|ext| ext == "rs") {
                let source = std::fs::read_to_string(&path).unwrap();
                let mut documented = false;
                for (i, line) in source.lines().enumerate() {
                    let line = line.trim();
                    if line.starts_with("//") {
                        documented |= line.starts_with("// SAFETY:");
                        continue;
                    }
                    if line
                        .split_whitespace()
                        .collect::<String>()
                        .contains(&["unsafe", "{"].concat())
                        || line.starts_with("unsafe impl ")
                    {
                        assert!(documented, "{}:{} missing invariant", path.display(), i + 1);
                    }
                    documented = false;
                }
            }
        }
    }
    check(&std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src"));
}
