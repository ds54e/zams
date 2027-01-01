//! Sparse device contributions to the differential-algebraic system F + dQ/dt.
//!
//! [`Builder`] binds devices in path order. [`GenericAssembler`] evaluates each
//! worker's homogeneous batches into private slots, then [`Circuit::assemble`]
//! reduces by stable stamp key. The physical residuals, state and parameter
//! derivatives, and independent noise spectra share these bindings.
//!
//! [`lower`] binds frozen laws from [`crate::Circuit`]. Covered DC sensitivity
//! tables reuse the settled primal factor and project named branch columns.
#![forbid(unsafe_code)]

pub mod adjoint;
mod assembly;
mod compact;
mod devices;
mod stamp;

pub use crate::circuit::lower;
pub use assembly::{
    Assembler, Assembly, Bound, Builder, Circuit, GenericAssembler, Register, Snapshot, Work,
};
pub(crate) use compact::Projection;
pub use compact::{Bsim4, LevelOne};
pub use devices::{
    Capacitor, Cccs, Ccvs, Diode, Inductor, Mosfet, MutualInductance, Resistor, Vccs, Vcvs,
    VoltageSource,
};
pub use stamp::{Binder, Branch, Entry, Law, Slot, Stamp};

pub const GROUND: usize = usize::MAX;
pub const PERMANENT_SHUNT_S: f64 = 0.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EvalMode {
    Dc,
    Ac,
    Noise,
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
    hz: f64,
    alpha: f64,
    g: f64,
}

impl<'a> DaeEvalContract<'a> {
    pub fn new(mode: EvalMode, x: &'a [f64], p: &'a [f64]) -> Self {
        assert_ne!(
            mode,
            EvalMode::Noise,
            "use noise() for a positive frequency"
        );
        Self {
            mode,
            x,
            p,
            hz: 0.0,
            alpha: 1.0,
            g: PERMANENT_SHUNT_S,
        }
    }

    /// Stationary spectra at an unlimited AC operating point.
    pub fn noise(x: &'a [f64], p: &'a [f64], hz: f64) -> Self {
        assert!(hz.is_finite() && hz > 0.0);
        Self {
            mode: EvalMode::Noise,
            hz,
            ..Self::new(EvalMode::Ac, x, p)
        }
    }

    pub fn frequency_hz(self) -> f64 {
        self.hz
    }

    pub fn dc_step(x: &'a [f64], p: &'a [f64], alpha: f64, g: f64) -> Self {
        assert!((0.0..=1.0).contains(&alpha) && g.is_finite() && g >= 0.0);
        Self {
            mode: EvalMode::Dc,
            x,
            p,
            hz: 0.0,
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
        if pin == GROUND {
            0.0
        } else {
            self.x[pin]
        }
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

/// A column in the shared parameter vector or a parameter stored directly
/// on a compact instance. Paths are zero-based Builder insertion ranks.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ParamId {
    Shared(usize),
    Mos1 { path: usize, parameter: Mos1Param },
}

/// Effective device values at the operating temperature. Vto is the signed
/// SPICE threshold (negative for an enhancement-mode p-channel transistor).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Mos1Param {
    W,
    L,
    Kp,
    Vto,
}

/// Declare structure once. Each evaluation must overwrite every declared
/// branch, including zeros (e.g. a transistor entering cutoff).
pub trait DeviceIr: Send + Sync + 'static {
    type Slots: Send + Sync;
    fn bind(&self, binder: &mut Binder<'_>) -> Self::Slots;
    fn eval(&self, slots: &Self::Slots, at: DaeEvalContract<'_>, out: &mut Stamp<'_>);

    /// True only when both F and Q are affine in x at every parameter
    /// value. The fixed-bias linear AC driver checks this at binding time.
    fn is_affine(&self) -> bool {
        false
    }

    /// Unlimited fixed-state derivative. Branch devices already emit analytic
    /// Fp/Qp slots in eval. An instance-local parameter instead uses the
    /// instance's F/Q slots as scratch and returns false if unsupported.
    fn eval_dp(
        &self,
        slots: &Self::Slots,
        at: DaeEvalContract<'_>,
        id: ParamId,
        out: &mut Stamp<'_>,
    ) -> bool {
        if let ParamId::Shared(_) = id {
            self.eval(slots, at, out);
            true
        } else {
            false
        }
    }

    /// Emit exact derivatives of J and C at an unlimited DC bias. Opaque
    /// devices must opt in even if their first-order DAE stamps are available.
    fn ac_partials(&self, _: DaeEvalContract<'_>, _: &mut adjoint::AcStamp) -> crate::Result<()> {
        Err(crate::error(format!(
            "unsupported AC derivatives for {}",
            std::any::type_name::<Self>()
        )))
    }

    /// Overwrite each bound independent source with its one-sided PSD.
    /// Ideal storage and other noiseless devices bind no sources.
    fn eval_noise(&self, _: &Self::Slots, _: DaeEvalContract<'_>, _: &mut Stamp<'_>) {}
}

#[cfg(test)]
mod tests;
