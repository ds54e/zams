//! Shared C fixture builder for the OSDI and solver tests.
use std::path::{Path, PathBuf};
use std::process::Command;

#[allow(
    clippy::duplicate_mod,
    reason = "Each standalone fixture needs its own scratch allocator"
)]
#[path = "../../../zams-cli/tests/support/test_dir.rs"]
mod test_dir;

// Staging must outlive the individual build directories, which tests may remove.
#[cfg(not(target_os = "linux"))]
fn init_staging() {
    static INIT: std::sync::Once = std::sync::Once::new();
    INIT.call_once(|| zams_osdi::set_staging_directory(test_dir::create("osdi-staging")));
}

pub fn build_dir() -> PathBuf {
    #[cfg(not(target_os = "linux"))]
    init_staging();
    test_dir::create("osdi-mock-build")
}

pub fn compile(source: &Path, output: &Path, flags: &[&str]) {
    #[cfg(not(target_os = "linux"))]
    init_staging();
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
