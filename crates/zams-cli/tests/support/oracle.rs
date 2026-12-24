//! Detection of optional external tools for integration tests.
//!
//! Each probe returns the executable to run. When the tool is absent it
//! returns `None` so the caller can skip, unless `ZAMS_REQUIRE_<TOOL>=1`.
//! A tool that is present but broken always panics.
//!
//! Results are cached per process.

use std::path::PathBuf;
use std::process::Command;
use std::sync::OnceLock;

type Cached = OnceLock<Option<PathBuf>>;

/// Try every candidate before applying the `ZAMS_REQUIRE_*` policy.
fn probe(
    candidates: impl IntoIterator<Item = PathBuf>,
    flag: &str,
    require: &[&str],
) -> Option<PathBuf> {
    let mut tried = Vec::new();
    let mut broken = Vec::new();
    for program in candidates {
        match Command::new(&program).arg(flag).output() {
            Ok(out) if out.status.success() => return Some(program),
            Ok(out) => broken.push(format!("{}: {out:?}", program.display())),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => broken.push(format!("{}: {e}", program.display())),
        }
        tried.push(program);
    }
    assert!(broken.is_empty(), "cannot run external tool: {broken:?}");
    missing(&format!("{tried:?}"), require);
    None
}

fn missing(what: &str, require: &[&str]) {
    for name in require {
        assert!(
            std::env::var(name).as_deref() != Ok("1"),
            "{name}=1 but {what} not found"
        );
    }
    eprintln!(
        "oracle: {what} not found, skipping (set {}=1 to fail)",
        require[0]
    );
}

/// ngspice on PATH, or the one shipped in the OSDI bundle.
pub fn ngspice() -> Option<PathBuf> {
    static V: Cached = OnceLock::new();
    V.get_or_init(|| {
        let bundled = zams_cli::env_compat::osdi_dir(None)
            .ok()
            .map(|dir| zams_cli::env_compat::bundled_ngspice(&dir));
        probe(
            [PathBuf::from("ngspice")].into_iter().chain(bundled),
            "--version",
            &["ZAMS_REQUIRE_NGSPICE"],
        )
    })
    .clone()
}

/// OpenSTA, installed as either `sta` or `opensta`.
pub fn sta() -> Option<PathBuf> {
    static V: Cached = OnceLock::new();
    V.get_or_init(|| {
        probe(
            ["sta", "opensta"].map(PathBuf::from),
            "-version",
            &["ZAMS_REQUIRE_STA", "ZAMS_REQUIRE_OPENSTA"],
        )
    })
    .clone()
}

pub fn verilator() -> Option<PathBuf> {
    static V: Cached = OnceLock::new();
    V.get_or_init(|| {
        probe(
            [PathBuf::from("verilator")],
            "--version",
            &["ZAMS_REQUIRE_VERILATOR"],
        )
    })
    .clone()
}

pub fn osdi_dir() -> Option<PathBuf> {
    static V: Cached = OnceLock::new();
    V.get_or_init(|| {
        let dir = zams_cli::env_compat::osdi_dir(None)
            .ok()
            .filter(|dir| dir.is_dir());
        if dir.is_none() {
            missing("OSDI directory", &["ZAMS_REQUIRE_OSDI"]);
        }
        dir
    })
    .clone()
}
