use crate::Result;
use std::{
    env,
    path::{Path, PathBuf},
};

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
