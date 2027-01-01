//! F1. Frozen sparse DAE bindings, deterministic trials and two dispatch policies.
#![forbid(unsafe_code)]

// Use the production gather and the solver's Rust entry point. The detmath
// package builds only a C preload library. Neither path adds a Cargo edge.
#[rustfmt::skip]
#[path = "../../../crates/zams-pattern/src/slot_map.rs"]
mod slot_map;
#[rustfmt::skip]
#[allow(dead_code, unused_imports)]
#[path = "../../../crates/zams-detmath/src/kernels/scale.rs"]
mod kernels;

mod assembly;
mod devices;
pub mod fixture;
mod legacy;
mod stamp;

pub use assembly::{Assembler, Assembly, Builder, Circuit, GenericAssembler, Register, Snapshot};
pub use devices::{Capacitor, Diode, Mosfet, Resistor};
pub use legacy::LegacyMatchAssembler;
pub use stamp::{Binder, Branch, Entry, Law, Stamp};

pub const GROUND: usize = usize::MAX;
pub const PERMANENT_SHUNT_S: f64 = 0.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EvalMode {
    Dc,
    Ac,
    Tran,
    CleanAudit,
}

/// A physical evaluation has no continuation controls. Only dc_step can
/// introduce temporary conductance or scale the external drive.
#[derive(Clone, Copy)]
pub struct DaeEvalContract<'a> {
    mode: EvalMode,
    pub x: &'a [f64],
    pub p: &'a [f64],
    alpha: f64,
    g: f64,
}

impl<'a> DaeEvalContract<'a> {
    pub fn new(mode: EvalMode, x: &'a [f64], p: &'a [f64]) -> Self {
        Self {
            mode,
            x,
            p,
            alpha: 1.0,
            g: PERMANENT_SHUNT_S,
        }
    }

    pub fn dc_step(x: &'a [f64], p: &'a [f64], alpha: f64, g: f64) -> Self {
        assert!((0.0..=1.0).contains(&alpha) && g.is_finite() && g >= 0.0);
        Self {
            mode: EvalMode::Dc,
            x,
            p,
            alpha,
            g,
        }
    }

    pub fn mode(self) -> EvalMode {
        self.mode
    }

    pub fn enable_lim(self) -> bool {
        matches!(self.mode, EvalMode::Dc | EvalMode::Tran)
    }

    pub fn voltage(self, pin: usize) -> f64 {
        if pin == GROUND { 0.0 } else { self.x[pin] }
    }

    /// The solve layer adds these terms outside the physical sparse pattern.
    pub fn kcl(self, row: usize, flow: f64, drive: f64) -> f64 {
        flow + self.g * self.x[row] - self.alpha * drive
    }

    pub fn tangent(self, row: usize, col: usize, derivative: f64) -> f64 {
        if row == col {
            derivative + self.g
        } else {
            derivative
        }
    }

    pub fn shunt_s(self) -> f64 {
        self.g
    }
}

/// Declare structure once. Each evaluation must overwrite every declared
/// branch, including zeros (e.g. a transistor entering cutoff).
pub trait DaeDevice: Send + Sync + 'static {
    type Slots: Send + Sync;
    fn bind(&self, binder: &mut Binder<'_>) -> Self::Slots;
    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>);
}
