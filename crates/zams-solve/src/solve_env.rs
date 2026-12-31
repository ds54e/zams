//! Library defaults. Only the CLI supplies the trusted toolchain location.
use std::{
    path::PathBuf,
    sync::{LazyLock, OnceLock},
    time::Duration,
};
use zams_api::env::ZamsEnv;

static OSDI_DIR: OnceLock<PathBuf> = OnceLock::new();
pub fn set_toolchain_directory(dir: PathBuf) {
    let _ = OSDI_DIR.set(dir);
}

#[derive(Default)]
pub(crate) struct SolveInputs {
    pub fast_solve: bool,
    pub probe_radius: Option<String>,
    pub probe_theta: Option<String>,
    pub helper_spin: Option<Duration>,
    pub osdi_dir: Option<PathBuf>,
}

pub(crate) static INPUTS: LazyLock<SolveInputs> = LazyLock::new(|| {
    // Unit tests load the configured fixtures without going through CLI startup.
    #[cfg(test)]
    if let Some(dir) = crate::osdi_dir::configured_dir() {
        set_toolchain_directory(dir);
    }
    SolveInputs {
        osdi_dir: OSDI_DIR.get().cloned(),
        ..Default::default()
    }
});

pub(crate) fn from_env() -> crate::Result<(&'static ZamsEnv, &'static SolveInputs)> {
    Ok((ZamsEnv::from_env().map_err(crate::error)?, &INPUTS))
}
