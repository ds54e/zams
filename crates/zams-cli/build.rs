use std::path::Path;
use std::process::Command;

fn valid_sha(sha: &str) -> bool {
    sha.len() == 40 && sha.bytes().all(|b| b.is_ascii_hexdigit()) && sha.bytes().any(|b| b != b'0')
}

fn checkout() -> Option<(String, Option<bool>)> {
    // Don't borrow an enclosing repository's identity for an unpacked archive.
    let cwd = std::env::current_dir().ok()?;
    let root = cwd.parent()?.parent()?;
    if !root.join(".git").exists() {
        return None;
    }
    // A container may see a checkout owned by the host. Trust only this root.
    let safe = format!("safe.directory={}", root.display());
    let git = |args: &[&str]| {
        let out = Command::new("git")
            .current_dir(root)
            .args(["--no-optional-locks", "-c", &safe])
            .args(args)
            .output()
            .ok()?;
        out.status
            .success()
            .then(|| String::from_utf8_lossy(&out.stdout).trim_end().to_owned())
    };
    let head = git(&["rev-parse", "HEAD"]).filter(|sha| valid_sha(sha))?;

    // HEAD and index are worktree-local. Branch refs may be shared or packed.
    for name in [
        Some("HEAD".to_owned()),
        Some("index".to_owned()),
        git(&["symbolic-ref", "-q", "HEAD"]),
        Some("packed-refs".to_owned()),
    ]
    .into_iter()
    .flatten()
    {
        if let Some(path) = git(&["rev-parse", "--path-format=absolute", "--git-path", &name]) {
            if name != "packed-refs" || Path::new(&path).is_file() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
    }

    // Unstaged edits need not touch the index. Watch tracked paths across the
    // workspace without recursively watching target/ or other untracked output.
    if let Some(files) = git(&["ls-files", "-z"]) {
        for file in files.split_terminator('\0') {
            if !file.contains(['\n', '\r']) {
                println!("cargo:rerun-if-changed=../../{file}");
            }
        }
    }
    let dirty =
        git(&["status", "--porcelain", "--untracked-files=no"]).map(|status| !status.is_empty());
    Some((head, dirty))
}

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    // Shared targets can also move between checkouts with older ref mtimes.
    println!("cargo:rerun-if-env-changed=PWD");
    println!("cargo:rerun-if-env-changed=ZAMS_BUILD_SHA");
    println!("cargo:rerun-if-env-changed=RELEASE_REQUIRE_GIT_SHA");

    let (head, dirty) = match checkout() {
        Some((head, dirty)) => (Some(head), dirty),
        None => (
            std::env::var("ZAMS_BUILD_SHA")
                .ok()
                .map(|sha| sha.trim().to_owned())
                .filter(|sha| valid_sha(sha)),
            None,
        ),
    };
    let (state, json) = match dirty {
        Some(true) => ("true", "true"),
        Some(false) => ("false", "false"),
        None => ("unknown", "null"),
    };
    println!("cargo:rustc-env=ZAMS_GIT_DIRTY={state}");
    println!("cargo:rustc-env=BUILD_GIT_DIRTY_JSON={json}");
    if let Some(head) = head {
        println!("cargo:rustc-env=BUILD_GIT_SHA={head}");
    } else if std::env::var("RELEASE_REQUIRE_GIT_SHA").as_deref() == Ok("1") {
        panic!("release build requires a valid 40-digit Git commit SHA from git or ZAMS_BUILD_SHA");
    }

    // Include the actual Cargo target in offline Verilog-A cache identities.
    println!(
        "cargo:rustc-env=AHDL_TARGET={}",
        std::env::var("TARGET").unwrap()
    );

    // Check target env (not host cfg!) so cross-compilation respects target_env.
    // Reserve 8 MiB stack for Windows x64 MSVC targets.
    if std::env::var("CARGO_CFG_TARGET_ENV").as_deref() == Ok("msvc")
        && std::env::var("TARGET").as_deref() == Ok("x86_64-pc-windows-msvc")
    {
        println!("cargo:rustc-link-arg=/STACK:8388608");
    }
}
