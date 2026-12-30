use std::{
    env,
    ffi::OsStr,
    path::{Path, PathBuf},
};

/// Resolve before the test changes the simulator's working directory.
pub fn binary() -> Option<PathBuf> {
    let configured = env::var_os("XEZIM_BIN").map(PathBuf::from);
    if let Some(path) = locate(
        configured.as_deref(),
        &env::var_os("PATH").unwrap_or_default(),
        Path::new(env!("CARGO_MANIFEST_DIR")),
    ) {
        let path = zams_api::clean_canonicalize(&path).expect("resolve Xezim executable");
        // Older Xezim builds only accept -V and print full usage for --version.
        for flag in ["--version", "-V"] {
            match std::process::Command::new(&path).arg(flag).output() {
                Ok(out) if out.status.success() => {
                    let stdout = String::from_utf8_lossy(&out.stdout);
                    let stderr = String::from_utf8_lossy(&out.stderr);
                    eprintln!(
                        "{} {flag}: {}{}",
                        path.display(),
                        stdout.trim_end(),
                        stderr.trim_end()
                    );
                    break;
                }
                Ok(out) => eprintln!("{} {flag}: {}", path.display(), out.status),
                Err(e) => {
                    eprintln!("{} {flag}: {e}", path.display());
                    break;
                }
            }
        }
        return Some(path);
    }
    assert!(
        configured.is_none() && env::var("ZAMS_REQUIRE_XEZIM").as_deref() != Ok("1"),
        "Required Xezim executable {:?} could not be located. Set XEZIM_BIN or install xezim on PATH.",
        configured.as_deref().unwrap_or(Path::new("xezim"))
    );
    eprintln!("Skipping Xezim checks. Set XEZIM_BIN or install xezim on PATH.");
    None
}

pub(super) fn locate(
    configured: Option<&Path>,
    path: &OsStr,
    manifest_dir: &Path,
) -> Option<PathBuf> {
    let name = zams_cli::env_compat::executable_path(configured.unwrap_or(Path::new("xezim")));
    let executable = |path: &PathBuf| {
        let Ok(metadata) = path.metadata() else {
            return false;
        };
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            if metadata.permissions().mode() & 0o111 == 0 {
                return false;
            }
        }
        metadata.is_file()
    };
    let found = if name.components().count() == 1 {
        env::split_paths(path)
            .map(|dir| dir.join(&name))
            .find(executable)
    } else {
        Some(name).filter(executable)
    };
    if configured.is_some() {
        return found;
    }
    found.or_else(|| {
        // A checkout may be nested under worktrees/<name>. Never search the filesystem root.
        const MAX_PARENTS: usize = 4;
        manifest_dir
            .parent()?
            .ancestors()
            .take(MAX_PARENTS)
            .take_while(|dir| dir.parent().is_some())
            .map(|dir| {
                zams_cli::env_compat::executable_path(dir.join("xezim/target/release/xezim"))
            })
            .find(executable)
    })
}
