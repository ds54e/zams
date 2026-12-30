//! Shared by the CLI and solver release qualification tests only.
use std::{collections::HashSet, fs, path::Path};

pub fn required() -> bool {
    std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() == Ok("1")
}

/// Check the selected installation before any optional lookup or PATH fallback.
pub fn check_bundle(root: &Path, inputs: &[&str]) {
    if !required() {
        return;
    }
    assert!(
        root.is_dir(),
        "ZAMS_REQUIRE_PDK_BUNDLES=1 requires an OSDI bundle at {} (set ZAMS_OSDI_DIR)",
        root.display()
    );
    for input in inputs {
        let path = root.join(input);
        #[cfg(windows)]
        let path = if path.parent().is_some_and(|dir| dir.ends_with("bin"))
            && path.extension().is_none()
        {
            path.with_extension(std::env::consts::EXE_EXTENSION)
        } else {
            path
        };
        assert!(
            path.metadata().is_ok_and(|m| m.is_file() && m.len() > 0),
            "ZAMS_REQUIRE_PDK_BUNDLES=1 missing bundle input or empty file {}",
            path.display()
        );
    }
    // Include linked model directories, visiting each physical directory once.
    let mut seen = HashSet::new();
    let mut pending = vec![root.to_path_buf()];
    while let Some(dir) = pending.pop() {
        if !seen.insert(zams_api::clean_canonicalize(&dir).unwrap()) {
            continue;
        }
        for entry in fs::read_dir(dir).unwrap() {
            let entry = entry.unwrap();
            let path = entry.path();
            reject_legacy(&path);
            if entry.file_type().unwrap().is_symlink() {
                reject_legacy(&zams_api::clean_canonicalize(&path).unwrap());
            }
            if path.metadata().unwrap().is_dir() {
                pending.push(path);
            }
        }
    }
    println!("TIER2 check=bundle legacy_bsim4=0 va_models=0");
}

fn reject_legacy(path: &Path) {
    let name = path
        .file_name()
        .unwrap()
        .to_string_lossy()
        .to_ascii_lowercase()
        .replace('-', "_");
    assert!(
        name != "bsim4.osdi" && !name.contains("va_models"),
        "ZAMS_REQUIRE_PDK_BUNDLES=1 found legacy artifact {}",
        path.display()
    );
}

// A child process exercises the actual libtest filter and environment lookup
// without changing environment variables underneath other tests.
pub fn assert_rejected(test: &str, bundle: &Path, reason: &str) {
    let out = std::process::Command::new(std::env::current_exe().unwrap())
        .env("ZAMS_REQUIRE_PDK_BUNDLES", "1")
        .env("ZAMS_OSDI_DIR", bundle)
        .args(["--exact", test, "--nocapture"])
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && error.contains(&format!("ZAMS_REQUIRE_PDK_BUNDLES=1 {reason}")),
        "{test} did not reject {} as expected: {out:?}",
        bundle.display()
    );
}

pub fn assert_missing_bundle_fails(test: &str) {
    let missing =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("missing-osdi-{}", std::process::id()));
    assert_rejected(test, &missing, "requires an OSDI bundle");
}
