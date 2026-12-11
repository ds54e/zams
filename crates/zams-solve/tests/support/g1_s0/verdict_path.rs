use std::path::PathBuf;

pub fn verdict_path(default: impl Into<PathBuf>) -> PathBuf {
    std::env::var_os("G1_S0_VERDICT")
        .map(PathBuf::from)
        .unwrap_or_else(|| default.into())
}
