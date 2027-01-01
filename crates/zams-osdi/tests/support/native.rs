//! Shared C fixture builder for the OSDI and solver tests.
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

#[allow(unused_imports)]
pub use std::env::{consts::EXE_SUFFIX, current_exe, temp_dir};

pub fn build_dir() -> PathBuf {
    #[cfg(not(target_os = "linux"))]
    zams_osdi::set_staging_directory(std::env::temp_dir());
    static NEXT: AtomicU64 = AtomicU64::new(0);
    // Unit tests do not always have CARGO_TARGET_TMPDIR. Honor the worker's
    // isolated scratch directory in both unit and integration test processes.
    let root = std::env::temp_dir().join("osdi-mock-build");
    std::fs::create_dir_all(&root).unwrap();
    // Reserve a fresh directory even across concurrent threads, recycled PIDs,
    // or Windows NTFS delete-pending collisions (ERROR_ACCESS_DENIED).
    let mut denied = 0_u32;
    loop {
        let suffix = NEXT.fetch_add(1, Ordering::Relaxed);
        let dir = root.join(format!("zams-osdi-{}-{suffix}", std::process::id()));
        match std::fs::create_dir(&dir) {
            Ok(()) => return dir,
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e)
                if cfg!(windows)
                    && e.kind() == std::io::ErrorKind::PermissionDenied
                    && denied < 1024 =>
            {
                denied += 1;
                continue;
            }
            Err(e) => panic!("fixture directory {}: {e}", dir.display()),
        }
    }
}

pub fn compile(source: &Path, output: &Path, flags: &[&str]) {
    #[cfg(not(target_os = "linux"))]
    zams_osdi::set_staging_directory(std::env::temp_dir());
    let shared = output.extension().is_some_and(|ext| ext == "osdi");
    let include = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
    let dir = output.parent().unwrap();
    #[cfg(target_env = "msvc")]
    let mut cmd = {
        // Use the x64 Native Tools environment. Match Rust's dynamic CRT so
        // setup errors can be freed by the host.
        let mut cmd = Command::new("cl.exe");
        cmd.env("TMP", dir)
            .env("TEMP", dir)
            .args([
                "/nologo",
                "/std:c11",
                "/utf-8",
                "/O2",
                "/fp:precise",
                "/MD",
                "/I",
            ])
            .arg(include);
        if shared {
            cmd.arg("/LD");
        }
        if flags.contains(&"-DGEOMETRY_BATCH") {
            cmd.arg("/experimental:c11atomics");
        }
        for flag in flags {
            if let Some(define) = flag.strip_prefix("-D") {
                cmd.arg("/D").arg(define);
            } else {
                cmd.arg(flag);
            }
        }
        // Link in the fixture directory. Keep names short, give concurrent
        // variants distinct objects and preserve the exact .osdi suffix.
        let name = Path::new(output.file_name().unwrap());
        let mut object = std::ffi::OsString::from("/Fo");
        object.push(name.with_extension("obj"));
        let mut dest = std::ffi::OsString::from("/OUT:");
        dest.push(name);
        cmd.arg(object).arg(source).arg("/link").arg(dest);
        cmd
    };
    #[cfg(not(target_env = "msvc"))]
    let mut cmd = {
        let mut cmd = Command::new("cc");
        cmd.args(["-std=c11", "-O2", "-I"]).arg(include);
        if env!("CARGO_PKG_NAME") == "zams-osdi" {
            cmd.args(["-Wall", "-Wextra", "-Werror"]);
        }
        if shared {
            cmd.args(["-shared", "-fPIC"]);
        }
        cmd.args(flags).arg(source).args(["-lm", "-o"]).arg(output);
        cmd
    };
    let result = cmd
        .current_dir(dir)
        .env("TMPDIR", dir)
        .output()
        .unwrap_or_else(|e| {
            #[cfg(target_env = "msvc")]
            if e.kind() == std::io::ErrorKind::NotFound {
                panic!("Cannot start cl.exe. Run tests from an x64 Native Tools prompt. {e}");
            }
            panic!("{cmd:?}: {e}")
        });
    assert!(result.status.success(), "{cmd:?}: {result:?}");
}
