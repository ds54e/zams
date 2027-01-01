//! Immutable process inputs to simulation. Keep diagnostics out of solver identity.
use std::sync::LazyLock;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GearLte {
    Spice,
    Strict,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZamsEnv {
    pub max_step: f64,
    pub radius_uv: f64,
    pub gear_lte: GearLte,
    pub history_free: bool,
    pub osdi_bypass: bool,
    pub experimental_anchor: bool,
    pub tral_local_wake: bool,
    pub frozen_gate: bool,
}

impl Default for ZamsEnv {
    fn default() -> Self {
        Self {
            max_step: 6.,
            radius_uv: 100.,
            gear_lte: GearLte::Spice,
            history_free: true,
            osdi_bypass: false,
            experimental_anchor: false,
            tral_local_wake: false,
            frozen_gate: true,
        }
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum AdapterMode {
    #[default]
    Off,
    Ax,
    Mx,
    /// Solver-managed transient dormancy with split current and charge stamps.
    Vx,
}

/// Bind the process inputs and the policies actually negotiated with OSDI.
/// Standalone OSDI owns the batch selection even without a solver.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct SolverPolicy {
    pub env: ZamsEnv,
    /// None selects automatic batching of Berkeley adapters.
    pub osdi_batch: Option<bool>,
    pub adapter: AdapterMode,
}

impl ZamsEnv {
    /// Source-compatible access to the invariant library defaults.
    pub fn from_env() -> Result<&'static Self, String> {
        static DEFAULTS: LazyLock<ZamsEnv> = LazyLock::new(ZamsEnv::default);
        Ok(&DEFAULTS)
    }

    /// Reject old override lists supplied by library clients, without reading the process.
    pub fn parse<K: AsRef<std::ffi::OsStr>, V: AsRef<std::ffi::OsStr>>(
        vars: impl IntoIterator<Item = (K, V)>,
    ) -> Result<Self, String> {
        if let Some((key, _)) = vars.into_iter().next() {
            return Err(format!(
                "unsupported solver setting {}",
                key.as_ref().to_string_lossy()
            ));
        }
        Ok(Self::default())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mx_environment_is_closed() {
        for suffix in [
            "AFFINE_SCHUR",
            "AFFINE_UV",
            "CAL_GEAR",
            "GEAR_FAST_PI",
            "GEAR_FUSED",
            "CCC_EXACT_CAPS",
            "DORMANT_UV",
            "FAST_PI",
            "FLOW_DC_PATTERN",
            "GMIN_MEMORY",
            "LADDER_HYST",
            "PRED_GEAR",
            "PROACTIVE_DAMP",
            "SOFT_CROSSING",
            "ADAPTIVE_CHORD",
            "RING",
            "DAMP_STEPS",
            "CHARGE_TRTOL_MULT",
            "UNKNOWN",
        ] {
            let name = format!("ZAMS_MX_{suffix}");
            assert!(ZamsEnv::parse([(&name, "0")]).unwrap_err().contains(&name));
        }
        for bad in [
            ("ZAMS_MX_RADIUS_UV", "NaN"),
            ("ZAMS_MX_RADIUS_UV", "-1"),
            ("ZAMS_MX_MAX_STEP", "0"),
            ("ZAMS_MX_GEAR_LTE", "fast"),
        ] {
            assert!(ZamsEnv::parse([bad]).is_err());
        }
    }
}
