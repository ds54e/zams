use std::{io, path::Path, path::PathBuf, process::Command};

/// Prepare the archived BSIM4 with the repository's zero-bias junction tangent correction.
pub fn prepare(bundle: &Path) -> io::Result<PathBuf> {
    let dest =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("bsim4-{}.osdi", std::process::id()));
    let output = Command::new("python3")
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-cli/pdk/prepare_bsim4.py"))
        .args([bundle, &dest])
        .env("TMPDIR", env!("CARGO_TARGET_TMPDIR"))
        .output()?;
    if !output.status.success() {
        return Err(io::Error::other(String::from_utf8_lossy(&output.stderr)));
    }
    Ok(dest)
}
