//! AHDL path policy is deliberately local to this reader. Ordinary model
//! libraries can still use the Spectre reader's symlink and search paths.
use crate::{cards::CampaignSources, source_text::open_input_file, Result};
use std::{
    collections::BTreeMap,
    fs,
    io::{self, Read},
    path::{Component, Path, PathBuf},
    sync::Arc,
};

pub(super) const MAX_BYTES: usize = 64 * 1024 * 1024;
const MAX_FILES: usize = 256;

// Use one path spelling for lookup and hashing on all targets. Reject drive
// prefixes, UNC shares and alternate data streams even on a Unix host.
pub(super) fn relative(name: &str) -> Result<String> {
    if name.contains('\0') {
        return Err("NUL in AHDL path".into());
    }
    let name = name.replace('\\', "/");
    if name.starts_with('/') || name.contains(':') {
        return Err("absolute AHDL path is forbidden".into());
    }
    let mut parts = Vec::new();
    for part in name.split('/') {
        match part {
            ".." => return Err("parent component '..' in AHDL path".into()),
            "" | "." => (),
            _ => parts.push(part),
        }
    }
    if parts.is_empty() || name.ends_with('/') {
        return Err("expected an AHDL file path".into());
    }
    Ok(parts.join("/"))
}

// Check every component, including links whose targets are still inside the
// root. Canonicalizing first would erase precisely those links.
pub(super) fn checked_path(root: &Path, relative: &Path) -> io::Result<(PathBuf, fs::Metadata)> {
    let invalid = |why| io::Error::new(io::ErrorKind::InvalidInput, why);
    let mut path = root.to_owned();
    let mut parts = relative.components().peekable();
    while let Some(part) = parts.next() {
        let Component::Normal(name) = part else {
            return Err(invalid("expected a relative AHDL path"));
        };
        path.push(name);
        let meta = path.symlink_metadata()?;
        if meta.is_symlink() {
            return Err(invalid("symlink in AHDL path"));
        }
        #[cfg(windows)]
        {
            use std::os::windows::fs::MetadataExt;
            if meta.file_attributes() & 0x400 != 0 {
                return Err(invalid("reparse point in AHDL path"));
            }
        }
        if parts.peek().is_none() {
            if !meta.is_file() {
                return Err(invalid("expected a regular AHDL file"));
            }
            if crate::canonical_relative(&zams_api::clean_canonicalize(&path)?, root).is_none() {
                return Err(invalid("AHDL path escapes pinned root"));
            }
            return Ok((path, meta));
        }
        if !meta.is_dir() {
            return Err(invalid("expected an AHDL directory"));
        }
    }
    Err(invalid("empty AHDL path"))
}

#[cfg(target_os = "linux")]
fn verify_opened_path(file: &fs::File, expected: &Path) -> io::Result<()> {
    use std::os::unix::{ffi::OsStrExt, io::AsRawFd};

    // Missing procfs must not look like an absent optional header.
    let actual = fs::read_link(format!("/proc/self/fd/{}", file.as_raw_fd()))
        .map_err(|e| io::Error::other(format!("cannot verify opened AHDL path: {e}")))?;
    if actual != expected || actual.as_os_str().as_bytes().ends_with(b" (deleted)") {
        return Err(io::Error::other("AHDL path changed while opening"));
    }
    Ok(())
}

fn read_source(root: &Path, name: &str, remaining: usize) -> io::Result<Vec<u8>> {
    let too_large = || {
        io::Error::new(
            io::ErrorKind::FileTooLarge,
            "AHDL files exceed 64 MiB cumulative limit",
        )
    };
    let (path, before) = checked_path(root, Path::new(name))?;
    if before.len() > remaining as u64 {
        return Err(too_large());
    }
    // Reuse the nonblocking regular-file gate only after the link checks.
    let file = open_input_file(&path)?;
    // Compare with the pinned root plus the original components. Resolving
    // the pathname again could follow a swapped directory symlink.
    #[cfg(target_os = "linux")]
    verify_opened_path(&file, &path)?;
    // Elsewhere the walk and metadata checks can miss a transient symlink swap.
    let (_, after) = checked_path(root, Path::new(name))?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let opened = file.metadata()?;
        if [before, after]
            .iter()
            .any(|m| (m.dev(), m.ino()) != (opened.dev(), opened.ino()))
        {
            return Err(io::Error::other("AHDL file changed while opening"));
        }
    }
    #[cfg(not(unix))]
    if before.len() != after.len() || before.len() != file.metadata()?.len() {
        return Err(io::Error::other("AHDL file changed while opening"));
    }
    let mut bytes = Vec::new();
    file.take(remaining as u64 + 1).read_to_end(&mut bytes)?;
    if bytes.len() > remaining {
        return Err(too_large());
    }
    Ok(bytes)
}

#[cfg(all(test, target_os = "linux"))]
#[test]
fn opened_path_rejects_another_name_for_the_same_inode_and_deleted_files() -> crate::Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("load.va");
    let file = fs::File::create(&path)?;
    verify_opened_path(&file, &path)?;
    let alias = dir.0.join("alias.va");
    fs::hard_link(&path, &alias)?;
    assert!(verify_opened_path(&file, &alias).is_err());
    fs::remove_file(&path)?;
    assert!(verify_opened_path(&file, &dir.0.join("load.va (deleted)")).is_err());
    Ok(())
}

#[derive(Default)]
pub(super) struct Files {
    pub(super) root: PathBuf,
    pub(super) snapshots: BTreeMap<String, Arc<[u8]>>,
    bytes: usize,
}

impl Files {
    pub(super) fn read(
        &mut self,
        name: &str,
        optional: bool,
        campaign: Option<&CampaignSources>,
    ) -> Result<Option<Arc<[u8]>>> {
        if let Some(text) = self.snapshots.get(name) {
            return Ok(Some(text.clone()));
        }
        // A missing virtual-header shadow consumes no slot. Never open a
        // 257th physical file, even if it is empty.
        if self.snapshots.len() == MAX_FILES {
            if optional
                && checked_path(&self.root, Path::new(name))
                    .is_err_and(|e| e.kind() == io::ErrorKind::NotFound)
            {
                return Ok(None);
            }
            return Err("AHDL file count exceeds 256".into());
        }
        let bytes = match read_source(&self.root, name, MAX_BYTES - self.bytes) {
            Err(e) if optional && e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(format!("{name}: {e}").into()),
            Ok(bytes) => bytes,
        };
        if let Some(campaign) = campaign {
            campaign.record(&self.root.join(name), &bytes)?;
        }
        self.bytes += bytes.len();
        let bytes: Arc<[u8]> = bytes.into();
        self.snapshots.insert(name.to_owned(), bytes.clone());
        Ok(Some(bytes))
    }
}
