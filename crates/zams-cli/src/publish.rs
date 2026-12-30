//! Publication primitives shared by CLI installers and output writers.
#![forbid(unsafe_code)]

use std::{
    fs::{self, File},
    io::{self, ErrorKind, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

fn cannot_link(error: &io::Error) -> bool {
    // std maps EPERM, EXDEV and EOPNOTSUPP to these kinds. Some mounts
    // instead return ENOSYS, which has no portable ErrorKind.
    matches!(
        error.kind(),
        ErrorKind::Unsupported | ErrorKind::PermissionDenied | ErrorKind::CrossesDevices
    ) || cfg!(any(target_os = "linux", target_os = "android"))
        && matches!(error.raw_os_error(), Some(1 | 18 | 38 | 95))
        // ERROR_INVALID_FUNCTION, NOT_SAME_DEVICE, NOT_SUPPORTED, CALL_NOT_IMPLEMENTED
        || cfg!(windows) && matches!(error.raw_os_error(), Some(1 | 17 | 50 | 120))
        || cfg!(any(target_os = "macos", target_os = "freebsd"))
            && matches!(error.raw_os_error(), Some(1 | 18 | 45 | 78 | 102))
}

fn copy_new(staged: &Path, dest: &Path) -> io::Result<()> {
    let mut source = File::open(staged)?;
    let mut file = File::create_new(dest)?;
    let result = io::copy(&mut source, &mut file).and_then(|_| file.sync_all());
    drop(file);
    if result.is_err() {
        let _ = fs::remove_file(dest);
    }
    result
}

/// Claim a fresh name without ever truncating an existing destination.
pub fn create_no_clobber(staged: &Path, dest: &Path) -> io::Result<()> {
    match fs::hard_link(staged, dest) {
        Err(e) if cannot_link(&e) => copy_new(staged, dest),
        result => result,
    }
}

fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}

/// Return whether a regular file exists, rejecting links and special files.
pub(crate) fn check_pointer(current: &Path) -> io::Result<bool> {
    match fs::symlink_metadata(current) {
        Ok(meta) if meta.is_file() => Ok(true),
        Ok(_) => Err(io::Error::new(
            ErrorKind::InvalidInput,
            format!(
                "expected a regular file, no symlinks: {}",
                current.display()
            ),
        )),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e),
    }
}

/// Use the on-disk spelling for existing files and resolve the parent for new ones.
pub fn regular_output_path(path: &Path) -> io::Result<PathBuf> {
    if check_pointer(path)? {
        return zams_api::clean_canonicalize(path);
    }
    let name = path
        .file_name()
        .ok_or_else(|| io::Error::new(ErrorKind::InvalidInput, "missing output filename"))?;
    Ok(zams_api::clean_canonicalize(parent(path))?.join(name))
}

/// Recheck at publication, since a simulation may run long after preflight.
pub fn replace_regular(staged: &Path, dest: &Path) -> io::Result<()> {
    check_pointer(dest)?;
    fs::rename(staged, dest)
}

/// The old pointer may be unreadable or name a retired generation.
pub(crate) fn repair_pointer(next: &Path, current: &Path) -> io::Result<()> {
    replace_regular(next, current)?;
    #[cfg(unix)]
    File::open(parent(current))?.sync_all()?;
    Ok(())
}

pub fn write_atomic_synced(dest: &Path, bytes: &[u8]) -> io::Result<()> {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    loop {
        let seq = NEXT.fetch_add(1, Ordering::Relaxed);
        let tmp = parent(dest).join(format!(".zams-write-{}-{seq}", std::process::id()));
        let mut file = match File::create_new(&tmp) {
            Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
            result => result?,
        };
        let written = file.write_all(bytes).and_then(|_| file.sync_all());
        drop(file);
        let result = written.and_then(|_| repair_pointer(&tmp, dest));
        if result.is_err() {
            let _ = fs::remove_file(tmp);
        }
        return result;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_dir;

    #[test]
    fn regular_output_resolves_existing_and_new_names() {
        let dir = test_dir::create("publish");
        let dest = dir.join("report");
        assert_eq!(
            regular_output_path(&dest).unwrap(),
            zams_api::clean_canonicalize(&dir).unwrap().join("report")
        );
        fs::write(&dest, b"old").unwrap();
        assert_eq!(
            regular_output_path(&dest).unwrap(),
            zams_api::clean_canonicalize(&dest).unwrap()
        );
        let alias = dir.join("REPORT");
        if alias.is_file() {
            assert_eq!(
                regular_output_path(&alias).unwrap(),
                zams_api::clean_canonicalize(&alias).unwrap()
            );
        }
        assert!(regular_output_path(&dir).is_err());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn link_and_copy_never_clobber() {
        let dir = test_dir::create("publish");
        let staged = dir.join("source");
        fs::write(&staged, b"payload").unwrap();
        for publish in [create_no_clobber, copy_new] {
            let dest = dir.join("dest");
            fs::write(&dest, b"existing").unwrap();
            assert_eq!(
                publish(&staged, &dest).unwrap_err().kind(),
                ErrorKind::AlreadyExists
            );
            assert_eq!(fs::read(&dest).unwrap(), b"existing");
            fs::remove_file(&dest).unwrap();
            publish(&staged, &dest).unwrap();
            assert_eq!(fs::read(&dest).unwrap(), b"payload");
            fs::remove_file(dest).unwrap();
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn failed_copy_releases_only_its_own_claim() {
        let dir = test_dir::create("publish");
        let dest = dir.join("output");
        // Opening a directory succeeds on Unix, but reading it fails.
        assert!(copy_new(&dir, &dest).is_err());
        assert!(!dest.exists());
        fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn synced_publication_replaces_invalid_bytes_and_cleans_up() {
        let dir = test_dir::create("publish");
        let current = dir.join("current");
        fs::write(&current, [0xff]).unwrap();
        write_atomic_synced(&current, b"new").unwrap();
        assert_eq!(fs::read(&current).unwrap(), b"new");
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
        fs::remove_dir_all(dir).unwrap();
    }
}
