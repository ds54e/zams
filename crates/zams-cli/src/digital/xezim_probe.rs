//! Stock and patched Xezim can report the same version. Exercise the RTL
//! before giving a candidate any user design, including preprocessing.
use crate::{compile, env_compat, outcome, publish, Result, Scratch};
use std::{
    fs,
    path::{Path, PathBuf},
};

const SOURCE: &[u8] = include_bytes!("xezim_probe.sv");
const CASES: [(&str, u8); 4] = [
    ("logical shift width", 0xfc),
    ("function array query scope", 0x08),
    ("packed member dimensions", 0x04),
    ("nonblocking packed lane write", 0xf0),
];

pub(super) fn check(bin: &Path) -> Result<()> {
    let reject = |reason: &str| {
        outcome::input(format!(
            "COSIM-XEZIM-RTL: {} failed the RTL capability probe: {reason}. \
             Use Zams's patched companion (tools/zams-cosim-xezim/build.sh) \
             or a fixed upstream Xezim release",
            bin.display()
        ))
    };
    let bytes = probe(bin).map_err(|e| reject(&e.to_string()))?;
    let failures = CASES
        .into_iter()
        .zip(bytes)
        .filter(|((_, expected), got)| expected != got)
        .map(|((name, expected), got)| format!("{name} (got {got:02x}, expected {expected:02x})"))
        .collect::<Vec<_>>();
    if failures.is_empty() {
        Ok(())
    } else {
        Err(reject(&failures.join(", ")))
    }
}

fn cache_dir() -> Option<PathBuf> {
    let root = env_compat::setting("XEZIM_CACHE_DIR").or_else(|| {
        env_compat::setting("XDG_CACHE_HOME")
            .or_else(|| std::env::home_dir().map(|home| home.join(".cache")))
            .map(|cache| cache.join("xezim"))
    })?;
    let dir = root.join("zams-rtl").join(compile::digest(SOURCE).ok()?);
    fs::create_dir_all(&dir).ok()?;
    Some(dir)
}

// Avoid hashing a large simulator on each invocation. Only reuse the digest
// for the same inode and change time, including in-place, same-size rewrites.
// On filesystems with coarse timestamps, hash the contents each time.
#[cfg(unix)]
fn fingerprint(bin: &Path) -> Option<String> {
    use std::os::unix::fs::MetadataExt;
    let m = bin.metadata().ok()?;
    (m.ctime_nsec() != 0).then(|| {
        format!(
            "sha256-{}-{}-{}-{}-{}-{}-{}",
            m.dev(),
            m.ino(),
            m.len(),
            m.ctime(),
            m.ctime_nsec(),
            m.mtime(),
            m.mtime_nsec()
        )
    })
}

#[cfg(not(unix))]
fn fingerprint(_: &Path) -> Option<String> {
    None
}

fn probe(bin: &Path) -> Result<[u8; 4]> {
    let Some(cache) = cache_dir() else {
        return run(bin);
    };
    let stamp = fingerprint(bin);
    let index = stamp.as_ref().map(|name| cache.join(name));
    let sha = match index
        .as_ref()
        .and_then(|path| fs::read_to_string(path).ok())
    {
        Some(sha) if sha.len() == 64 && sha.bytes().all(|b| b.is_ascii_hexdigit()) => sha,
        _ => compile::file_digest(bin)?,
    };
    // Lock per binary across CLI processes. Store the observed bytes (including
    // wrong answers), never an exit status or a marker for an incomplete run.
    let entry = cache.join(&sha);
    let lock = fs::File::options()
        .create(true)
        .write(true)
        .truncate(false)
        .open(entry.with_extension("lock"));
    let Ok(lock) = lock else { return run(bin) };
    if lock.lock().is_err() {
        return run(bin);
    }
    let bytes = match fs::read(&entry)
        .ok()
        .and_then(|record| record.strip_prefix(sha.as_bytes())?.try_into().ok())
    {
        Some(bytes) => bytes,
        None => {
            let bytes = run(bin)?;
            if compile::file_digest(bin)? != sha {
                return Err("executable changed during the probe".into());
            }
            let mut record = sha.as_bytes().to_vec();
            record.extend_from_slice(&bytes);
            let _ = publish::write_atomic_synced(&entry, &record);
            bytes
        }
    };
    if fingerprint(bin) != stamp {
        return Err("executable changed during the probe".into());
    }
    if let Some(path) = index.filter(|path| !path.exists()) {
        let _ = publish::write_atomic_synced(&path, sha.as_bytes());
    }
    Ok(bytes)
}

fn run(bin: &Path) -> Result<[u8; 4]> {
    let dir = Scratch::new()?;
    fs::write(dir.0.join("probe.sv"), SOURCE)?;
    let output = env_compat::child_command(bin)
        .current_dir(&dir.0)
        .args(["--no-cache", "-s", "zams_rtl_probe", "probe.sv"])
        .env("XEZIM_CACHE_DIR", dir.0.join("cache"))
        .env("XEZIM_COV_DB", dir.0.join("coverage.json"))
        .output()?;
    if !output.status.success() {
        return Err(format!(
            "{}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    parse(std::str::from_utf8(&output.stdout)?)
        .ok_or_else(|| "missing or malformed RTL bytes".into())
}

fn parse(stdout: &str) -> Option<[u8; 4]> {
    let mut lines = stdout
        .lines()
        .filter_map(|line| line.strip_prefix("zams-rtl "));
    let mut fields = lines.next()?.split_whitespace();
    let mut bytes = [0; 4];
    for byte in &mut bytes {
        let field = fields.next()?;
        if field.len() != 2 || !field.bytes().all(|b| b.is_ascii_hexdigit()) {
            return None;
        }
        *byte = u8::from_str_radix(field, 16).ok()?;
    }
    (fields.next().is_none() && lines.next().is_none()).then_some(bytes)
}
