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
/// Scalar model input types. Version identifiers retain their spelling until
/// a descriptor explicitly requests conversion at the ABI boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParamType {
    Real,
    Int,
    Str,
    Version,
}

impl ParamType {
    /// Allow a few ulps of scale-factor roundoff without rounding a value
    /// outside the ABI range back onto an i32 endpoint.
    pub fn numeric(self, value: f64) -> Option<f64> {
        match self {
            Self::Real => Some(value),
            Self::Int => {
                let nearest = value.round();
                ((f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&value)
                    && (value - nearest).abs() <= 4. * f64::EPSILON * nearest.abs())
                .then_some(nearest)
            }
            Self::Str | Self::Version => None,
        }
    }
}

pub mod abi;
mod arena;
pub use arena::opvars::PinStamp;
pub mod binning;
#[path = "../../zams-api/src/canonical.rs"]
mod canonical;
mod error;
mod library;
#[cfg(not(target_os = "linux"))]
pub use library::set_staging_directory;
mod lifecycle;
pub use lifecycle::Lifecycle;
mod limiter;
#[cfg(all(test, not(target_os = "linux")))]
extern crate self as zams_osdi;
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
    BatchPolicy, EvalBias, InstanceBuilder, InstanceEvalOutput, InstanceSlab, InstanceTemplate,
    MappedStamp, OsdiArena, OsdiArenaConfig, OsdiBypassSnapshot, OsdiModel, OsdiStateSnapshot,
    ParamProbe, ParamScope, QualificationCache, SIMULATOR_VERSION, SavedBias,
};
pub use error::{OsdiError, OsdiInitErrorReport, Result};
pub use library::{AbiVersion, ModelInfo, OpvarInfo, OsdiLibrary};
pub use purity::{Purity, PurityReport};
pub use scatter::{ScatterMap, SlotClass};

/// Keep receipts and load errors on one line, preserving ordinary paths.
#[doc(hidden)]
pub fn diagnostic_path(path: &std::path::Path) -> std::borrow::Cow<'_, str> {
    let text = path.to_string_lossy();
    if text.contains(|c: char| c.is_control() || matches!(c, '\u{2028}' | '\u{2029}')) {
        format!("{path:?}").into()
    } else {
        text
    }
}

pub const VBIC_GENERIC: &str = "vbic";
pub const VBIC_4T: &str = "vbic13_4t";
pub const VBIC_5T: &str = "vbic13_5t";

/// Canonical spelling of a supported VBIC module. A name prefix alone
/// does not establish compatibility with the IHP descriptor layout.
pub fn vbic_module(name: &str) -> Option<&'static str> {
    [VBIC_GENERIC, VBIC_4T, VBIC_5T]
        .into_iter()
        .find(|module| name.eq_ignore_ascii_case(module))
}

/// Resolve the generic VBIC spelling and routed SPICE level 9 against
/// loaded descriptors. Both IHP builds expose dt at node 4. Prefer an
/// exact match and never substitute for an explicitly named revision.
pub fn vbic_descriptor(
    kind: &str,
    params: &[(String, f64)],
    available: impl Fn(&str) -> bool,
) -> Option<&'static str> {
    let module = vbic_module(kind)?;
    if module == VBIC_GENERIC {
        if available(module) {
            return Some(module);
        }
    } else if module != VBIC_4T
        || !params
            .iter()
            .any(|(k, v)| k.eq_ignore_ascii_case("level") && *v == 9.)
    {
        return None;
    }
    [VBIC_4T, VBIC_5T].into_iter().find(|name| available(name))
}

/// Resolve SPICE shorthand only against available modules. A literal
/// PSP103 provider wins over PSP103VA regardless of load order. Neither
/// the thermal nor the NQS variant is a substitute for the ordinary model.
pub fn spice_descriptor_alias(
    kind: &str,
    params: &[(String, f64)],
    available: impl Fn(&str) -> bool,
) -> Option<&'static str> {
    if kind.eq_ignore_ascii_case("psp103") {
        return (!available("psp103") && available("psp103va")).then_some("psp103va");
    }
    vbic_descriptor(kind, params, available)
}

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
