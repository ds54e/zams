//! Electrical parameters of an elaborated logic connectmodule.
//!
//! | Resolved bit | Pull-up Gp | Pull-down Gn |
//! |---|---:|---:|
//! | 1 | s1 / (6 Rhi) | 0 |
//! | 0 | 0 | s0 / (6 Rlo) |
//! | X with drive | s1 / (6 Rhi) | s0 / (6 Rlo) |
//! | Z or undriven X | 0 | 1 / Rz |
use std::collections::BTreeMap;
use zams_api::AmsValue;

/// Resistances in ohms and Schmitt thresholds as fractions of the live rail span.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LogicConnectModule {
    pub rhi: f64,
    pub rlo: f64,
    pub rz: f64,
    pub low_ratio: f64,
    pub high_ratio: f64,
}

impl Default for LogicConnectModule {
    fn default() -> Self {
        Self {
            rhi: 50.,
            rlo: 50.,
            rz: 1e9,
            low_ratio: 1. / 3.,
            high_ratio: 2. / 3.,
        }
    }
}

impl LogicConnectModule {
    /// Source thresholds are absolute voltages at nominal supply, including VSS.
    pub(crate) fn from_params(params: &BTreeMap<String, f64>) -> Option<Self> {
        let get = |name: &str, default| params.get(name).copied().unwrap_or(default);
        let model = LogicConnectModule::default();
        let rout = get("rout", model.rhi);
        let vss = get("vss", 0.);
        let span = get("vsup", get("vdd", 1.8)) - vss;
        let ratio = |name: &str, default| params.get(name).map_or(default, |v| (v - vss) / span);
        let model = LogicConnectModule {
            rhi: get("rhi", rout),
            rlo: get("rlo", rout),
            rz: get("rz", model.rz),
            low_ratio: ratio("vtlo", model.low_ratio),
            high_ratio: ratio("vthi", model.high_ratio),
        };
        if !span.is_finite()
            || span <= 0.
            || ![model.rhi, model.rlo, model.rz]
                .into_iter()
                .all(|r| r.is_finite() && r > 0. && r.recip().is_finite())
            || !model.low_ratio.is_finite()
            || !model.high_ratio.is_finite()
            || model.low_ratio >= model.high_ratio
        {
            return None;
        }
        Some(model)
    }
}

/// Drive strengths for the two Norton branches. An undriven pin starts released.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RailDrive {
    Released,
    Driven { up: u8, down: u8 },
}

impl RailDrive {
    /// Decode a resolved bit from the ABI's val/xz planes. Signed strength
    /// intervals preserve both ends of contention. Positive legacy (s0,s1)
    /// pairs and omitted strengths follow the scalar solver convention.
    pub fn from_bit(val: bool, xz: bool, strength: (i8, i8)) -> Self {
        if xz && (val || strength == (0, 0)) {
            return Self::Released;
        }
        let (lo, hi) = strength;
        let down = if lo < 0 || hi < 0 {
            lo.min(0).unsigned_abs()
        } else {
            lo as u8
        };
        Self::Driven {
            up: if val || xz { hi.clamp(0, 7) as u8 } else { 0 },
            down: if !val { down.min(7) } else { 0 },
        }
    }

    /// [Gp, Gn] in siemens. With known rails the pad Norton equivalent is
    /// g = Gp + Gn, j = Gp*VDD + Gn*VSS. Finite rails require both branches.
    pub fn conductances(self, model: &LogicConnectModule) -> [f64; 2] {
        match self {
            Self::Released => [0., model.rz.recip()],
            Self::Driven { up, down } => [
                f64::from(up) / (6. * model.rhi),
                f64::from(down) / (6. * model.rlo),
            ],
        }
    }

    /// One-port equivalent when the rail voltages are supplied by the caller.
    pub fn norton(self, model: &LogicConnectModule, vdd: f64, vss: f64) -> AmsValue {
        let [gp, gn] = self.conductances(model);
        AmsValue::norton(gp + gn, gp * vdd + gn * vss)
    }
}
