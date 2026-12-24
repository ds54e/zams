// SPDX-License-Identifier: Apache-2.0 OR MIT
//! Build once per test process from the pinned offline bundle.
use super::osdi_dir;
use std::{path::PathBuf, process::Command, sync::OnceLock};

pub fn python() -> Command {
    Command::new(if cfg!(windows) { "python" } else { "python3" })
}

pub fn library() -> Option<PathBuf> {
    static LIBRARY: OnceLock<PathBuf> = OnceLock::new();
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists().unwrap() {
        eprintln!("BSIM4 test skipped: OSDI bundle unavailable");
        return None;
    }
    let path = LIBRARY.get_or_init(|| {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
            "{}-bsim4-{}",
            env!("CARGO_PKG_NAME"),
            std::process::id()
        ));
        let output = dir.join("bsim4_ecl.osdi");
        let script =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/pdk/prepare_bsim4_ecl.py");
        let build = python()
            .arg(script)
            .arg(root)
            .arg(&output)
            .output()
            .expect("start offline Berkeley BSIM4 build");
        assert!(build.status.success(), "{build:?}");
        output
    });
    Some(path.clone())
}
