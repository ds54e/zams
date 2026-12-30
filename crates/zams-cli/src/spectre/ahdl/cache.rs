//! Offline cache format. Each field is a little-endian u64 length followed
//! by that many bytes. Pin the toolchain recipe used by setup_osdi_toolchain.sh
//! without discovering, inspecting or invoking a compiler at simulation time.
use super::{sandbox::checked_path, Unit, HEADERS};
use crate::{compile, deck::LibraryRequest, Result};
use std::{collections::BTreeMap, path::Path, sync::Arc};

pub(super) const RECIPE: [&str; 3] = [
    "openvaf-r v24.0.2mob",
    "--target_cpu generic",
    env!("AHDL_TARGET"),
];

pub(super) fn key(
    root: &str,
    files: &BTreeMap<String, Arc<[u8]>>,
    recipe: [&str; 3],
) -> Result<String> {
    let mut bytes = Vec::new();
    let mut field = |data: &[u8]| {
        bytes.extend_from_slice(&(data.len() as u64).to_le_bytes());
        bytes.extend_from_slice(data);
    };
    field(b"spectre-ahdl-v1");
    for value in recipe {
        field(value.as_bytes());
    }
    for (name, _, sha) in HEADERS {
        field(name.as_bytes());
        field(sha.as_bytes());
    }
    // Distinguish the entry point even when two roots reach the same set.
    field(root.as_bytes());
    for (name, source) in files {
        field(name.as_bytes());
        field(source);
    }
    Ok(compile::digest(bytes.as_slice())?)
}

pub(super) fn prebuilt(cache: &Path, deck_root: &Path, unit: &Unit) -> Result<LibraryRequest> {
    let relative = Path::new("ahdl").join(&unit.key).join("model.osdi");
    let failure = |file: &Path, err: std::io::Error| {
        if err.kind() == std::io::ErrorKind::NotFound {
            format!("offline AHDL cache miss: {}", file.display())
        } else {
            format!(
                "cannot verify AHDL cache artifact {}: {err}",
                file.display()
            )
        }
    };
    let cache = zams_api::clean_canonicalize(cache).map_err(|e| failure(&relative, e))?;
    let check = |file: &Path| checked_path(&cache, file).map_err(|e| failure(file, e));
    let (path, _) = check(&relative)?;
    if crate::canonical_relative(&path, deck_root).is_some() {
        return Err(format!(
            "untrusted AHDL cache inside deck root: {}",
            relative.display()
        )
        .into());
    }
    check(&relative.with_added_extension("sha256"))?;
    let request = LibraryRequest::from_sidecar(&path, true)?;
    if request.expected.as_deref() != Some(&compile::osdi_sha256(&path)?) {
        return Err(format!("AHDL cache SHA-256 mismatch: {}", relative.display()).into());
    }
    Ok(request)
}
