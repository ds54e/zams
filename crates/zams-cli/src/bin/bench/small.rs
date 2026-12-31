//! Keep small-deck qualification independent of the sealed corpus.
use super::{Path, Result, Work};

pub(super) fn benchmark(out: &Path, repeats: usize) -> Result<()> {
    let work = Work::new(false)?;
    let status = zams_cli::env_compat::child_command("python3")
        .args([
            "-c",
            include_str!("../../../../../scripts/m58.py"),
            "--zams",
        ])
        .arg(work.zams.as_os_str())
        .arg("--out")
        .arg(out.join("small"))
        .arg("--repeats")
        .arg(repeats.to_string())
        .status()?;
    if !status.success() {
        return Err(format!("small-deck qualification returned {status}").into());
    }
    Ok(())
}
