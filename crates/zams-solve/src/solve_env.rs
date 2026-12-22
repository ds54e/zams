//! Latch crate-specific inputs alongside the shared solver policy.
//! Only ZamsEnv interprets AX and MX overrides, including rejected experiments.
use std::{path::PathBuf, sync::LazyLock, time::Duration};
use zams_api::env::ZamsEnv;

pub(crate) const PROBE_RADIUS: &str = "ZAMS_PROBE_RADIUS";
pub(crate) const PROBE_THETA: &str = "ZAMS_PROBE_THETA";

#[derive(Default)]
pub(crate) struct SolveInputs {
    pub fast_solve: bool,
    pub probe_radius: Option<String>,
    pub probe_theta: Option<String>,
    pub helper_spin: Option<Duration>,
    pub osdi_dir: Option<PathBuf>,
    #[cfg(test)]
    test_inputs: std::collections::HashMap<String, std::ffi::OsString>,
}

pub(crate) static INPUTS: LazyLock<SolveInputs> = LazyLock::new(|| {
    let mut inputs = SolveInputs::default();
    for (key, value) in std::env::vars_os() {
        match key.to_str() {
            Some("ZAMS_FAST_SOLVE") => inputs.fast_solve = value == "1",
            Some(PROBE_RADIUS) => inputs.probe_radius = value.into_string().ok(),
            Some(PROBE_THETA) => inputs.probe_theta = value.into_string().ok(),
            Some("ZAMS_HELPER_SPIN_US") => {
                inputs.helper_spin = value
                    .to_str()
                    .and_then(|v| v.parse().ok())
                    .map(Duration::from_micros);
            }
            Some("ZAMS_OSDI_DIR") => inputs.osdi_dir = Some(value.into()),
            #[cfg(test)]
            Some(name) if name.starts_with("ZAMS_TEST_") || name == "ZAMS_B01_PEX" => {
                inputs.test_inputs.insert(name.to_owned(), value);
            }
            _ => {}
        }
    }
    inputs
});

pub(crate) fn from_env() -> crate::Result<(&'static ZamsEnv, &'static SolveInputs)> {
    Ok((ZamsEnv::from_env().map_err(crate::error)?, &INPUTS))
}

#[cfg(test)]
pub(crate) fn test_input(name: &str) -> Option<std::ffi::OsString> {
    INPUTS.test_inputs.get(name).cloned()
}
