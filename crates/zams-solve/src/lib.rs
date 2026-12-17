//! Charge-based DC, AC and mixed-signal transient solver. Times are seconds,
//! potentials volts and terminal currents positive into the device.
pub mod adjoint;
#[doc(hidden)]
pub mod benchmarks;
mod branch_pool;
pub mod dbeta;
pub use branch_pool::BranchPool;
mod bridge;
mod circuit;
mod complex;
mod waveform;
pub use complex::Complex64;
pub use waveform::AnalyticWaveform;
pub mod device;
mod disk_io;
mod driver_breaks;
mod fingerprint;
pub mod floquet;
mod guard;
mod integrate;
mod interface;
pub mod linear;
mod lumped;
mod netlist;
mod noise;
mod norton_ramp;
use norton_ramp::NortonRamp;
pub mod passive;
mod postmortem;
pub use postmortem::{FailureHistory, FAILURE_CAPACITY};
pub mod profiling;
pub mod prove;
pub mod sar_zoom;
mod soa;
pub use soa::SoaPeak;
pub mod sparse_lu;
pub mod ticer;
pub mod tral;
pub mod vams;

#[cfg(test)]
#[path = "../tests/support/archived_deck.rs"]
mod archived_deck;
#[cfg(test)]
#[path = "../tests/support/mock_mos.rs"]
mod mock_fixture;
#[cfg(test)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[cfg(test)]
#[path = "../tests/support/osdi_dir.rs"]
mod osdi_dir;
pub use bridge::*;
pub use circuit::*;
pub use device::*;
pub use guard::*;
pub use integrate::*;
pub use interface::*;
pub use netlist::{
    escape_spice_name, parse_netlist, parse_spice_file, parse_spice_lines, parse_spice_str,
    scale_decimal, DcSweep, ModelCard, NoiseSweep, SensAnalysis, SensOutput, SpiceConditions,
    SpiceDeck, SpiceElement, SpiceLine, SpiceTemplate, StbSweep, SweepGrid, TfAnalysis,
};
pub use sparse_lu::SparseLuMode;
pub use zams_api as api;

pub type Result<T> = std::result::Result<T, api::AmsError>;
pub(crate) fn error(s: impl Into<String>) -> api::AmsError {
    api::AmsError::ProtocolViolation(s.into())
}

pub const FNV_OFFSET: u64 = 0xcbf29ce484222325;
pub fn fnv1a(mut hash: u64, bytes: &[u8]) -> u64 {
    for &byte in bytes {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x100000001b3);
    }
    hash
}
