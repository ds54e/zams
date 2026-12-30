//! Shared by the workspace and the standalone runners. Keep this module std-only.
use std::io;
use std::path::{Path, PathBuf};

/// Resolve links before choosing a spelling for display, comparison and reuse.
/// Preserve verbatim names whenever ordinary Win32 parsing could change the
/// target. In particular, never turn a UNC share into a relative path.
#[allow(clippy::disallowed_methods)]
pub fn clean_canonicalize(path: &Path) -> io::Result<PathBuf> {
    let resolved = std::fs::canonicalize(path)?;
    if !cfg!(windows) {
        return Ok(resolved);
    }
    match resolved.to_str().and_then(plain_drive_path) {
        Some(plain) => Ok(plain.into()),
        None => Ok(resolved),
    }
}

/// The drive spelling is also useful for comparison keys when a short
/// resolved parent plus a filename crosses MAX_PATH. Never open this key.
pub fn verbatim_drive(path: &str) -> Option<&str> {
    let drive = path.strip_prefix(r"\\?\")?;
    matches!(
        drive.as_bytes(),
        [b'a'..=b'z' | b'A'..=b'Z', b':', b'\\', ..]
    )
    .then_some(drive)
}

/// Only a fully qualified drive path can lose the prefix without changing
/// its root. MAX_PATH includes the terminating NUL and counts UTF-16 units.
pub fn plain_drive_path(path: &str) -> Option<&str> {
    let drive = verbatim_drive(path)?;
    if drive.encode_utf16().count() >= 260 {
        return None;
    }
    // Win32 trims dots and spaces and interprets even e.g. NUL.txt as a
    // device. A verbatim path can instead name a real file with that name.
    for part in drive[3..].split('\\') {
        if part.ends_with(['.', ' ']) || part.contains(['/', ':']) || dos_device(part) {
            return None;
        }
    }
    Some(drive)
}

fn dos_device(part: &str) -> bool {
    let stem = part
        .split('.')
        .next()
        .unwrap_or_default()
        .trim_end_matches(' ');
    if ["CON", "PRN", "AUX", "NUL", "CONIN$", "CONOUT$"]
        .iter()
        .any(|name| stem.eq_ignore_ascii_case(name))
    {
        return true;
    }
    let Some((kind, number)) = stem.split_at_checked(3) else {
        return false;
    };
    (kind.eq_ignore_ascii_case("COM") || kind.eq_ignore_ascii_case("LPT"))
        && (matches!(number.as_bytes(), [b'1'..=b'9']) || matches!(number, "¹" | "²" | "³"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clean_canonicalize_resolves_existing_paths_and_propagates_errors() -> io::Result<()> {
        let dir = clean_canonicalize(Path::new("."))?;
        assert!(dir.is_absolute());
        assert_eq!(clean_canonicalize(&dir.join("."))?, dir);
        let missing = dir.join("nonexistent-path-fixture");
        assert_eq!(
            clean_canonicalize(&missing).unwrap_err().kind(),
            io::ErrorKind::NotFound
        );
        Ok(())
    }

    #[test]
    fn only_ordinary_verbatim_drive_paths_lose_the_prefix() {
        for (input, plain) in [
            (r"\\?\C:\models\part.sp", r"C:\models\part.sp"),
            (r"\\?\d:\Model Kits\部品", r"d:\Model Kits\部品"),
            (r"\\?\Z:\", r"Z:\"),
        ] {
            assert_eq!(plain_drive_path(input), Some(plain));
        }
        for path in [
            r"\\?\UNC\host\share\part.sp",
            r"\\host\share\part.sp",
            r"\\?\Volume{abc}\part.sp",
            r"\\.\COM1",
            r"C:\models\part.sp",
            r"\\?\C:relative",
            r"\\?\C:\models.\part.sp",
            r"\\?\C:\part.sp ",
            r"\\?\C:\nuL.sp",
            r"\\?\C:\com¹",
            r"\\?\C:\a\..\b",
        ] {
            assert_eq!(plain_drive_path(path), None, "{path}");
        }
    }

    #[test]
    fn long_paths_keep_the_prefix_at_the_utf16_limit() {
        let short = format!(r"\\?\C:\a\{}", "𐐀".repeat(127));
        assert_eq!(
            plain_drive_path(&short).unwrap().encode_utf16().count(),
            259
        );
        let long = format!("{short}x");
        assert!(plain_drive_path(&long).is_none());
        assert_eq!(verbatim_drive(&long), Some(&long[4..]));
    }
}
