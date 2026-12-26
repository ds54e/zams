use crate::{
    plan::{Adapter, Ngspice, Plan},
    sha256, MeasurementOrigin, PatchProvenance, Provenance, Result,
};
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::Command,
};

#[derive(Clone)]
pub(crate) struct Binary {
    pub sha256: String,
    pub provenance: Provenance,
}

impl Binary {
    pub fn inspect(path: &Path, adapter: &Adapter, plan: &Plan) -> Result<Self> {
        let bytes = fs::read(path).map_err(|e| format!("reading {}: {e}", path.display()))?;
        let (engine_commit, applied_patches) = match adapter {
            Adapter::Zams(_) => (plan.zams_commit.clone(), Vec::new()),
            Adapter::Ngspice(Ngspice::Pre48, _) => (
                plan.pre48_commit.clone(),
                plan.pre48_patches
                    .iter()
                    .map(|path| PatchProvenance::from_file(Path::new(path)))
                    .collect::<Result<Vec<_>>>()?,
            ),
            _ => (None, Vec::new()),
        };
        let provenance = Provenance {
            engine_version: version(path, adapter)?,
            engine_commit,
            applied_patches,
            origin: MeasurementOrigin::MeasuredLocal,
        };
        provenance.validate()?;
        Ok(Self {
            sha256: sha256::digest(&bytes),
            provenance,
        })
    }
}

// Query each native executable once, outside the timed interval. A wrapper
// has no version protocol. Never pass it extra invocations.
fn version(path: &Path, adapter: &Adapter) -> Result<Option<String>> {
    if !adapter.native() {
        return Ok(None);
    }
    let mut cmd = Command::new(path);
    if matches!(adapter, Adapter::Ngspice(..)) {
        cmd.arg("-n");
    }
    let output = cmd.env("LC_ALL", "C").arg("--version").output()?;
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    let name = if matches!(adapter, Adapter::Zams(_)) {
        "zams "
    } else {
        "ngspice"
    };
    let version = stdout
        .lines()
        .chain(stderr.lines())
        .map(|s| {
            s.trim_start_matches(['*', ' '])
                .split(':')
                .next()
                .unwrap_or("")
                .trim()
        })
        .find(|s| output.status.success() && s.starts_with(name));
    let pre48 = version.is_some_and(|s| s.contains("pre-master-48"));
    match adapter {
        Adapter::Ngspice(Ngspice::Generic, _) if pre48 => {
            return Err("use --ngspice-pre48 and --ngspice-pre48-commit for pre-master-48".into())
        }
        Adapter::Ngspice(Ngspice::Legacy47, _)
            if !version.is_some_and(|s| s == "ngspice-47" || s.starts_with("ngspice-47.")) =>
        {
            return Err(format!("expected ngspice-47 version, got {version:?}").into())
        }
        Adapter::Ngspice(Ngspice::Pre48, _) if !pre48 => {
            return Err(format!("expected ngspice pre-master-48 version, got {version:?}").into())
        }
        _ => {}
    }
    Ok(version.map(str::to_owned))
}

// Resolve once, so the hash and all invocations (including ngspice after chdir)
// refer to the same executable.
pub(crate) fn executable(name: &str) -> Result<PathBuf> {
    let path = env::var_os("PATH").unwrap_or_default();
    let extensions = cfg!(windows).then(|| env::var("PATHEXT").unwrap_or_default());
    resolve(
        name,
        &env::current_dir()?,
        env::split_paths(&path),
        extensions.as_deref(),
    )
}

fn resolve(
    name: &str,
    cwd: &Path,
    path: impl Iterator<Item = PathBuf>,
    pathext: Option<&str>,
) -> Result<PathBuf> {
    let file = Path::new(name);
    let candidates = match pathext {
        Some(list) if file.extension().is_none() => {
            let mut names = Vec::new();
            for ext in list.split(';').map(str::trim) {
                let ext = ext.trim_start_matches('.');
                if !ext.is_empty() && ext.bytes().all(|c| c.is_ascii_alphanumeric()) {
                    names.push(file.with_extension(ext.to_ascii_lowercase()));
                }
            }
            if names.is_empty() {
                names.extend(["com", "exe", "bat", "cmd"].map(|ext| file.with_extension(ext)));
            }
            names
        }
        _ => vec![file.to_owned()],
    };
    // Directory precedence comes before extension precedence. Explicit paths
    // only search the named location, even when it is relative to the caller.
    let dirs = if file.components().count() > 1 {
        vec![PathBuf::new()]
    } else {
        path.collect()
    };
    for dir in dirs {
        let dir = cwd.join(dir);
        for candidate in &candidates {
            let file = dir.join(candidate);
            if !file.is_file() {
                continue;
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                if file.metadata()?.permissions().mode() & 0o111 == 0 {
                    continue;
                }
            }
            return Ok(file);
        }
    }
    Err(format!("starting {name}: executable not found").into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adapter::Scratch;
    use std::fs;

    #[test]
    fn windows_pathext_respects_directory_order_relative_paths_and_explicit_names() {
        let scratch = Scratch::new().unwrap();
        let dir = &scratch.0;
        fs::create_dir(dir.join("bin")).unwrap();
        for file in ["bin/tool.cmd", "bin/tool.bat", "tool.exe"] {
            let file = dir.join(file);
            fs::write(&file, "").unwrap();
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                fs::set_permissions(file, fs::Permissions::from_mode(0o700)).unwrap();
            }
        }
        let find = |name, exts| {
            let path = ["bin", "."].map(PathBuf::from);
            resolve(name, dir, path.into_iter(), Some(exts)).unwrap()
        };
        assert_eq!(find("tool", ".EXE;.CmD;.BAT"), dir.join("bin/tool.cmd"));
        assert_eq!(find("bin/tool", " ; .BAT ;.cmd"), dir.join("bin/tool.bat"));
        assert_eq!(find("./tool", ""), dir.join("tool.exe"));
        assert_eq!(find("tool.bat", ".EXE"), dir.join("bin/tool.bat"));
        assert_eq!(find("tool", ".EXE"), dir.join("tool.exe"));
    }
}
