use std::io::Write as _;
mod sha256;
use crate::{
    deck::LibraryRequest,
    env_compat::{self, ZamsPaths},
    source_text::{open_input_file, read_input_text, MAX_CONFIG_BYTES, MAX_DATA_BYTES},
    Result, Scratch,
};
pub(crate) use sha256::digest;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::fs;
use std::io::{self, BufReader};
use std::path::{Path, PathBuf};
use zams_solve::{fnv1a, FNV_OFFSET};
use zams_vams::{compile_vams_for_osdi, ElaborateOptions};

pub(crate) fn file_digest(path: &Path) -> io::Result<String> {
    digest(BufReader::new(open_input_file(path)?))
        .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))
}

const HELP: &str = "Usage: zams pdk compile FILE.vams [--cache-dir DIR] [--top MODULE]
  --vams FILE   Alternative to the positional input
  --cache-dir DIR      Overrides ZAMS_CACHE_DIR (default: zams/osdi under XDG_CACHE_HOME, Windows LOCALAPPDATA or ~/.cache)
  --openvaf-bin FILE   Select the compiler (overrides ZAMS_OPENVAF_BIN)
  --osdi-dir DIR       Select the bundle (overrides ZAMS_OSDI_DIR)
Print the OSDI path. Its directory also contains model.va, ams.toml, model.osdi.sha256 and model.osdi.lifecycle.";

// Keep canonical paths for filesystem operations. External programs may
// reject Windows verbatim paths, including those naming network shares.
pub(super) fn tool_path(path: &Path) -> Cow<'_, Path> {
    if cfg!(windows) {
        if let Some(text) = path.to_str() {
            return windows_tool_path(text);
        }
    }
    Cow::Borrowed(path)
}

// Short network paths need a conventional UNC root at this boundary only.
pub(crate) fn windows_tool_path(path: &str) -> Cow<'_, Path> {
    if let Some(share) = path.strip_prefix(r"\\?\UNC\") {
        if 2 + share.encode_utf16().count() < 260 {
            return Cow::Owned(PathBuf::from(format!(r"\\{share}")));
        }
    }
    Cow::Borrowed(Path::new(zams_api::plain_drive_path(path).unwrap_or(path)))
}

fn compiler(flags: &BTreeMap<String, String>) -> Result<PathBuf> {
    let dir = flags.get("--osdi-dir").map(Path::new);
    let path = match flags.get("--openvaf-bin") {
        Some(bin) => env_compat::executable_path(bin),
        None => zams_cli::pdk_install::ModelStore::open(dir)?.compiler(),
    };
    zams_api::clean_canonicalize(&path)
        .map_err(|e| format!("compiler {}: {e}", path.display()).into())
}

pub(super) fn cache_dir(flags: &BTreeMap<String, String>) -> Result<PathBuf> {
    Ok(ZamsPaths::from_env()?.cache_dir(flags.get("--cache-dir").map(Path::new))?)
}

pub(super) struct Artifact {
    pub path: PathBuf,
    pub model: String,
}

pub(super) fn build(flags: &BTreeMap<String, String>) -> Result<Artifact> {
    build_cached(flags, false)
}

// Only an explicit compile may replace a corrupt artifact. Simulation must
// still report a failed integrity check before loading any native code.
fn build_cached(flags: &BTreeMap<String, String>, repair: bool) -> Result<Artifact> {
    let src = flags.get("--vams").ok_or("missing .vams input")?;
    let text = crate::source_text::SourceKind::VerilogA
        .read_input(Path::new(src))
        .map_err(crate::outcome::input)?;
    let opts = ElaborateOptions {
        top_module: flags.get("--top").cloned(),
        ..Default::default()
    };
    let out = compile_vams_for_osdi(&text, &opts)
        .map_err(|ds| crate::outcome::input(crate::deck::vams_diagnostics(Path::new(src), ds)))?;
    for diagnostic in &out.diagnostics {
        let _ = writeln!(std::io::stderr(), "{src}: {diagnostic}");
    }
    let va = out.analog_ir.emit_openvaf_va();
    let lifecycle = zams_osdi::Lifecycle::checked_ir(&va);
    // A cached artifact has the same lifecycle restrictions as a fresh
    // build. An empty crossing still requests breakpoint scheduling.
    if lifecycle.event {
        return Err(format!(
            "{src}: OSDI cannot load a stateful event (cross or above). For a continuous law use a single contribution with a ?: expression [VAMS-OSDI002]"
        ).into());
    }
    let bin = compiler(flags)?;
    let metadata = bin.metadata()?;
    let compiler_id = format!(
        "{}:{}:{:?}:--target_cpu generic",
        bin.display(),
        metadata.len(),
        metadata.modified()?
    );
    let hash = [
        b"zams-va-v1".as_slice(),
        compiler_id.as_bytes(),
        va.as_bytes(),
        out.ams_toml.as_bytes(),
    ]
    .into_iter()
    .fold(FNV_OFFSET, fnv1a);
    let cache = cache_dir(flags)?;
    fs::create_dir_all(&cache)?;
    let dir = zams_api::clean_canonicalize(&cache)?.join(format!("{hash:016x}"));
    let artifact = Artifact {
        path: dir.join("model.osdi"),
        model: out.analog_ir.module_name,
    };
    let exists = || -> Result<bool> {
        match dir.symlink_metadata() {
            Ok(_) => Ok(true),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(false),
            Err(e) => Err(e.into()),
        }
    };
    let validate = |dir: &Path| -> Result<()> {
        if !dir.symlink_metadata()?.is_dir() {
            return Err(format!("invalid compile cache directory {}", dir.display()).into());
        }
        for name in [
            "model.osdi",
            "model.osdi.sha256",
            "model.va",
            "ams.toml",
            "model.osdi.lifecycle",
        ] {
            let path = dir.join(name);
            if !path
                .symlink_metadata()
                .map_err(|e| format!("cannot verify {}: {e}", path.display()))?
                .is_file()
            {
                return Err(format!("invalid compile cache file {}", path.display()).into());
            }
        }
        verify_osdi_digest(&dir.join("model.osdi"), true)?;
        let digest = read_input_text(&dir.join("model.osdi.sha256"), MAX_CONFIG_BYTES)?;
        if read_input_text(&dir.join("model.osdi.lifecycle"), MAX_CONFIG_BYTES)?
            != lifecycle.receipt(digest.trim())
            || read_input_text(&dir.join("model.va"), MAX_DATA_BYTES)? != va
            || read_input_text(&dir.join("ams.toml"), MAX_DATA_BYTES)? != out.ams_toml
        {
            return Err(format!("inconsistent compile cache entry {}", dir.display()).into());
        }
        Ok(())
    };
    let hit = || -> Result<bool> {
        if !exists()? {
            return Ok(false);
        }
        match validate(&dir) {
            Ok(()) => Ok(true),
            Err(_) if repair => Ok(false),
            Err(e) => Err(e),
        }
    };
    if hit()? {
        return Ok(artifact);
    }
    // Serialize publishers for this key, then recheck in case a concurrent
    // compile has already installed a good entry.
    let lock = fs::File::options()
        .create(true)
        .write(true)
        .truncate(false)
        .open(dir.with_extension("lock"))?;
    lock.lock()?;
    if hit()? {
        return Ok(artifact);
    }
    let stage = Scratch::in_dir(&cache)?;
    fs::write(stage.0.join("model.va"), &va)?;
    fs::write(stage.0.join("ams.toml"), &out.ams_toml)?;
    let run = crate::env_compat::child_command(tool_path(&bin).as_os_str())
        .current_dir(tool_path(&stage.0))
        .args(["--target_cpu", "generic", "model.va", "-o", "model.osdi"])
        .output()
        .map_err(|e| format!("running {}: {e}", bin.display()))?;
    if !run.status.success() {
        return Err(format!(
            "openvaf-r failed ({}): {}",
            run.status,
            String::from_utf8_lossy(&run.stderr)
        )
        .into());
    }
    let digest = osdi_sha256(&stage.0.join("model.osdi"))?;
    fs::write(
        stage.0.join("model.osdi.lifecycle"),
        lifecycle.receipt(&digest),
    )?;
    fs::write(stage.0.join("model.osdi.sha256"), digest)?;
    // A successful compiler exit alone does not guarantee an intact
    // generation. Check the staged sources and output before retiring anything.
    validate(&stage.0)?;
    if exists()? {
        let retired = Scratch::in_dir(&cache)?;
        let old = retired.0.join("old");
        fs::rename(&dir, &old)?;
        if let Err(e) = fs::rename(&stage.0, &dir) {
            fs::rename(old, &dir)?;
            return Err(e.into());
        }
    } else {
        fs::rename(&stage.0, &dir)?;
    }
    Ok(artifact)
}

// The synchronous op inspector passes only paths between preflight and
// loading. Keep the verified requests (including absent sidecars) together
// for that invocation, and discard them even if preflight exits early.
thread_local! {
    static INSPECTION: std::cell::RefCell<Option<Vec<LibraryRequest>>> = const { std::cell::RefCell::new(None) };
}

pub(super) fn with_inspection_receipts(inspect: impl FnOnce() -> Result<()>) -> Result<()> {
    struct Restore(Option<Vec<LibraryRequest>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            INSPECTION.set(self.0.take());
        }
    }
    let _restore = Restore(INSPECTION.replace(Some(Vec::new())));
    inspect()
}

pub(super) fn take_inspection_requests(paths: &[PathBuf]) -> Result<Vec<LibraryRequest>> {
    let requests = INSPECTION
        .take()
        .ok_or("missing OSDI inspection receipts")?;
    if !requests.iter().map(|r| &r.path).eq(paths) {
        return Err("OSDI inspection paths changed after verification".into());
    }
    Ok(requests)
}

pub(super) fn verify_osdi_digest(path: &Path, required: bool) -> Result<()> {
    let request = LibraryRequest::from_sidecar(path, required)?;
    if let Some(expected) = &request.expected {
        if osdi_sha256(path)? != *expected {
            return Err(format!(
                "OSDI SHA-256 mismatch for {}; rebuild the artifact",
                path.display()
            )
            .into());
        }
    }
    if !required {
        INSPECTION.with_borrow_mut(|requests| {
            if let Some(requests) = requests {
                requests.push(request);
            }
        });
    }
    Ok(())
}

pub(super) fn osdi_sha256(path: &Path) -> Result<String> {
    let meta = fs::metadata(path).map_err(|e| format!("OSDI {}: {e}", path.display()))?;
    if !meta.is_file() || meta.len() == 0 {
        return Err(format!("invalid OSDI artifact {}", path.display()).into());
    }
    Ok(zams_osdi::OsdiLibrary::file_sha256(path)?)
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    // Consume each flag with its value, even when the value ends in .vams.
    // Normalize every positional input so duplicates use the --vams diagnostic.
    let mut normalized = Vec::with_capacity(args.len() + 1);
    let mut args = args.into_iter();
    while let Some(arg) = args.next() {
        if arg.starts_with('-') {
            normalized.push(arg);
            normalized.extend(args.next());
        } else {
            normalized.extend(["--vams".into(), arg]);
        }
    }
    let Some(flags) = crate::parse_flags(
        normalized,
        &[
            "--vams",
            "--top",
            "--cache-dir",
            "--openvaf-bin",
            "--osdi-dir",
        ],
    )?
    else {
        writeln!(crate::outcome::stdout(), "{HELP}")?;
        return Ok(());
    };
    writeln!(
        crate::outcome::stdout(),
        "{}",
        tool_path(&build_cached(&flags, true)?.path).display()
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inspection_keeps_verified_digest_when_sidecar_disappears() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("model.osdi");
        let sidecar = path.with_added_extension("sha256");
        fs::write(&path, b"original")?;
        fs::write(&sidecar, osdi_sha256(&path)?)?;
        #[cfg(not(target_os = "linux"))]
        zams_osdi::set_staging_directory(std::env::temp_dir());
        with_inspection_receipts(|| {
            verify_osdi_digest(&path, false)?;
            fs::remove_file(sidecar)?;
            fs::write(&path, b"replacement")?;
            let error = crate::front::ModelRouter::libraries(std::slice::from_ref(&path), false)
                .err()
                .unwrap();
            assert!(error.to_string().contains("SHA-256 mismatch"), "{error}");
            Ok(())
        })
    }

    #[test]
    fn external_tools_get_drive_and_network_paths() {
        for (input, expected) in [
            (r"\\?\C:\Model Kits\部品", r"C:\Model Kits\部品"),
            (r"\\?\UNC\host\Shared Models", r"\\host\Shared Models"),
            (r"\\host\share", r"\\host\share"),
            (r".\local", r".\local"),
            (r"\\?\Volume{abc}\a", r"\\?\Volume{abc}\a"),
            (r"\\?\C:\a.", r"\\?\C:\a."),
        ] {
            assert_eq!(windows_tool_path(input).as_os_str(), expected);
        }
        for root in [r"\\?\C:\", r"\\?\UNC\host\share\"] {
            let path = format!("{root}{}part.sp", r"dir\".repeat(65));
            assert_eq!(windows_tool_path(&path).as_os_str(), path.as_str());
        }
    }
}
