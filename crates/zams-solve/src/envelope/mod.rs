//! Fixed-clock transient envelopes and measurements on aligned complex waveforms.
pub mod fixed_clock;
pub mod metrics;
mod pmic;
pub use fixed_clock::{run_fixed_clock, Envelope, EnvelopeError, FixedClock, StepKind, Strobe};
pub use pmic::{certify_pmic_load_step, PmicLoadStepReport, PmicSignoffSpec};
