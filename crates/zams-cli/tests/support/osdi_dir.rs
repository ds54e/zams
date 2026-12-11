pub fn osdi_dir() -> std::path::PathBuf {
    zams_cli::env_compat::osdi_dir(None).unwrap()
}
