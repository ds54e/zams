//! Centralized detection of optional external tools for integration tests.
//!
//! Each probe returns `Some(path)` when the tool is available. When absent:
//! - `ZAMS_REQUIRE_<TOOL> == "1"` → panic (fail closed)
//! - otherwise → return `None` so the caller can skip cleanly
//!
//! Results are cached per process via `OnceLock`.

#![allow(dead_code)]

use std::path::PathBuf;
use std::process::Command;
use std::sync::OnceLock;

fn probe_command(name: &str, flag: &str) -> bool {
    Command::new(name)
        .arg(flag)
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .is_ok()
}

fn probe(name: &str, flag: &str, env_require: &str) -> Option<PathBuf> {
    if probe_command(name, flag) {
        return Some(PathBuf::from(name));
    }
    assert!(
        std::env::var(env_require).as_deref() != Ok("1"),
        "{env_require}=1 but `{name}` not found on PATH",
    );
    eprintln!("oracle: `{name}` not found — skipping (set {env_require}=1 to fail)");
    None
}

pub fn ngspice() -> Option<PathBuf> {
    static V: OnceLock<Option<PathBuf>> = OnceLock::new();
    V.get_or_init(|| probe("ngspice", "--version", "ZAMS_REQUIRE_NGSPICE"))
        .clone()
}

pub fn sta() -> Option<PathBuf> {
    static V: OnceLock<Option<PathBuf>> = OnceLock::new();
    V.get_or_init(|| {
        probe("sta", "-version", "ZAMS_REQUIRE_STA")
            .or_else(|| probe("opensta", "-version", "ZAMS_REQUIRE_STA"))
    })
    .clone()
}

pub fn verilator() -> Option<PathBuf> {
    static V: OnceLock<Option<PathBuf>> = OnceLock::new();
    V.get_or_init(|| probe("verilator", "--version", "ZAMS_REQUIRE_VERILATOR"))
        .clone()
}

pub fn osdi_dir() -> Option<PathBuf> {
    static V: OnceLock<Option<PathBuf>> = OnceLock::new();
    V.get_or_init(|| {
        if let Ok(dir) = zams_cli::env_compat::osdi_dir(None) {
            if dir.is_dir() {
                return Some(dir);
            }
        }
        assert!(
            std::env::var("ZAMS_REQUIRE_OSDI").as_deref() != Ok("1"),
            "ZAMS_REQUIRE_OSDI=1 but third_party/osdi not found",
        );
        eprintln!("oracle: osdi dir not found — skipping (set ZAMS_REQUIRE_OSDI=1 to fail)");
        None
    })
    .clone()
}
