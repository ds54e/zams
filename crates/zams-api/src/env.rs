//! Immutable process inputs to simulation. Keep diagnostics out of solver identity.
use std::{collections::BTreeMap, ffi::OsStr, sync::OnceLock};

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

impl SolverPolicy {
    /// The default has an empty representation to preserve analog disk v2.
    /// All other policies use the same tagged sequence in both key formats.
    pub fn encode(&self, mut word: impl FnMut(u64)) {
        let SolverPolicy {
            adapter,
            osdi_batch,
            env:
                ZamsEnv {
                    max_step,
                    radius_uv,
                    gear_lte,
                    history_free,
                    osdi_bypass,
                    experimental_anchor,
                    tral_local_wake,
                    frozen_gate,
                },
        } = self;
        if self == &Self::default() {
            return;
        }
        for bits in [
            u64::from_le_bytes(*b"SOLVPOL1"),
            max_step.to_bits(),
            radius_uv.to_bits(),
            match gear_lte {
                GearLte::Spice => 0,
                GearLte::Strict => 1,
            },
            *history_free as u64,
            *osdi_bypass as u64,
            *experimental_anchor as u64,
            *tral_local_wake as u64,
            *frozen_gate as u64,
            osdi_batch.map_or(0, |on| 1 + on as u64),
            match adapter {
                AdapterMode::Off => 0,
                AdapterMode::Ax => 1,
                AdapterMode::Mx => 2,
                AdapterMode::Vx => 3,
            },
        ] {
            word(bits);
        }
    }
}

type Overrides = BTreeMap<String, String>;

impl ZamsEnv {
    /// Latch validation errors too, so all workers see the same outcome.
    pub fn from_env() -> Result<&'static Self, String> {
        Self::from_env_with_overrides().map(|(env, _)| env)
    }

    /// Retain the exact keys and values accepted by the policy parser for
    /// callers that need to identify an explicitly configured simulation.
    pub fn from_env_with_overrides() -> Result<&'static (Self, Overrides), String> {
        static ENV: OnceLock<Result<(ZamsEnv, Overrides), String>> = OnceLock::new();
        ENV.get_or_init(|| Self::parse_overrides(std::env::vars_os()))
            .as_ref()
            .map_err(Clone::clone)
    }

    pub fn parse<K: AsRef<OsStr>, V: AsRef<OsStr>>(
        vars: impl IntoIterator<Item = (K, V)>,
    ) -> Result<Self, String> {
        Self::parse_overrides(vars).map(|(env, _)| env)
    }

    fn parse_overrides<K: AsRef<OsStr>, V: AsRef<OsStr>>(
        vars: impl IntoIterator<Item = (K, V)>,
    ) -> Result<(Self, Overrides), String> {
        let mut policy = Self::default();
        let mut overrides = Overrides::new();
        for (key, value) in vars {
            let key = key.as_ref().to_string_lossy();
            let value = value.as_ref();
            let v = value.to_str().unwrap_or_default();
            let invalid = || format!("invalid solver environment override {key}={value:?}");
            let flag = || match v {
                "0" => Ok(false),
                "1" => Ok(true),
                _ => Err(invalid()),
            };
            match key.as_ref() {
                "ZAMS_MX_MAX_STEP" => {
                    policy.max_step = v
                        .parse::<f64>()
                        .ok()
                        .filter(|x| x.is_finite() && *x > 0.)
                        .ok_or_else(invalid)?
                }
                "ZAMS_MX_RADIUS_UV" => {
                    policy.radius_uv = v
                        .parse::<f64>()
                        .ok()
                        .filter(|x| x.is_finite() && *x >= 0.)
                        .ok_or_else(invalid)?
                }
                "ZAMS_MX_GEAR_LTE" => {
                    policy.gear_lte = match v {
                        "strict" => GearLte::Strict,
                        "spice" => GearLte::Spice,
                        _ => return Err(invalid()),
                    }
                }
                "ZAMS_AX_HISTORY_FREE" => policy.history_free = flag()?,
                "ZAMS_OSDI_BYPASS" => policy.osdi_bypass = flag()?,
                "ZAMS_EXPERIMENTAL_ANCHOR" => policy.experimental_anchor = flag()?,
                "ZAMS_TRAL_LOCAL_WAKE" => policy.tral_local_wake = flag()?,
                "ZAMS_AX_FROZEN_GATE" => policy.frozen_gate = flag()?,
                _ if key.starts_with("ZAMS_MX_") => {
                    return Err(format!(
                        "unknown or removed solver environment override {key}"
                    ))
                }
                _ => continue,
            }
            overrides.insert(key.into_owned(), v.to_owned());
        }
        Ok((policy, overrides))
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
        let env = ZamsEnv::parse([
            ("ZAMS_MX_RADIUS_UV", "50"),
            ("ZAMS_MX_MAX_STEP", "4"),
            ("ZAMS_MX_GEAR_LTE", "strict"),
        ])
        .unwrap();
        assert_eq!(env.radius_uv, 50.);
        assert_eq!(env.max_step, 4.);
        assert_eq!(env.gear_lte, GearLte::Strict);
    }
}
