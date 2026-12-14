use std::{fs, io, os::unix::fs::PermissionsExt, path::Path, process::Command};

pub fn write(path: &Path, script: &str) -> io::Result<()> {
    // Only the child opens the script for writing. A concurrent fork in the
    // test harness could otherwise inherit that fd and cause ETXTBSY at exec.
    let tmp = path.with_added_extension("tmp");
    let status = Command::new("/bin/sh")
        .args([
            "-c",
            r#"umask 077; printf '%s' "$2" > "$1""#,
            "write-script",
        ])
        .arg(&tmp)
        .arg(script)
        .status()?;
    if !status.success() {
        return Err(io::Error::other(format!("writing {tmp:?}: {status}")));
    }
    fs::set_permissions(&tmp, fs::Permissions::from_mode(0o700))?;
    fs::rename(tmp, path)
}
