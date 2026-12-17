#![cfg(all(windows, target_arch = "x86_64", target_env = "msvc"))]

use std::{env, fs, path::Path, process::Command};

#[test]
fn msvc_cdylib_exports() {
    // Unit tests mangle the math wrappers. Build the actual DLL, as the
    // Linux preload test does, without invoking Cargo inside Cargo.
    let dir =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("detmath {}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let dll = dir.join("zams_detmath.dll");
    for counts in [false, true] {
        let mut rustc = Command::new(env::var_os("RUSTC").unwrap_or_else(|| "rustc".into()));
        rustc.args([
            "--edition=2024",
            "--target=x86_64-pc-windows-msvc",
            "--crate-name=zams_detmath",
            "--crate-type=cdylib",
            "-O",
        ]);
        if let Some(linker) = env::var_os("CARGO_TARGET_X86_64_PC_WINDOWS_MSVC_LINKER") {
            let mut arg = std::ffi::OsString::from("linker=");
            arg.push(linker);
            rustc.arg("-C").arg(arg);
        }
        if counts {
            rustc.args(["--cfg", r#"feature="call-counts""#]);
        }
        let build = rustc
            .arg("src/lib.rs")
            .arg("-o")
            .arg(&dll)
            .output()
            .unwrap();
        assert!(build.status.success(), "{build:?}");

        // The child exits before the linker replaces the mapped DLL.
        let probe = Command::new(if cfg!(windows) { "python" } else { "python3" })
            .args(["-I", "tests/exports.py"])
            .arg(&dll)
            .arg(counts.to_string())
            .output()
            .unwrap();
        assert!(probe.status.success(), "{probe:?}");
    }
    fs::remove_dir_all(dir).unwrap();
}
