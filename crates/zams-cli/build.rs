fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    // Shared targets can also move between checkouts with older ref mtimes.
    println!("cargo:rerun-if-env-changed=PWD");
    println!("cargo:rerun-if-env-changed=ZAMS_BUILD_SHA");
    println!("cargo:rerun-if-env-changed=RELEASE_REQUIRE_GIT_SHA");

    // A linked worktree may keep HEAD and the branch in different directories.
    let git = |args: &[&str]| {
        let out = std::process::Command::new("git").args(args).output().ok()?;
        out.status
            .success()
            .then(|| String::from_utf8_lossy(&out.stdout).trim().to_owned())
    };
    let valid_sha = |sha: &String| {
        sha.len() == 40
            && sha.bytes().all(|b| b.is_ascii_hexdigit())
            && sha.bytes().any(|b| b != b'0')
    };
    // A container may see a checkout owned by the host user, or have no Git.
    let head = git(&["rev-parse", "HEAD"])
        .filter(valid_sha)
        .or_else(|| git(&["-c", "safe.directory=*", "rev-parse", "HEAD"]).filter(valid_sha))
        .or_else(|| {
            std::env::var("ZAMS_BUILD_SHA")
                .ok()
                .map(|sha| sha.trim().to_owned())
                .filter(valid_sha)
        });
    if let Some(head) = head {
        println!("cargo:rustc-env=BUILD_GIT_SHA={head}");
        // Packing can remove a loose ref without modifying HEAD. Track the
        // common packed file when present and the loose path even if packed.
        for name in [
            Some("HEAD".to_owned()),
            git(&["symbolic-ref", "-q", "HEAD"]),
        ]
        .into_iter()
        .flatten()
        {
            if let Some(path) = git(&["rev-parse", "--path-format=absolute", "--git-path", &name]) {
                println!("cargo:rerun-if-changed={path}");
            }
        }
        if let Some(path) = git(&[
            "rev-parse",
            "--path-format=absolute",
            "--git-path",
            "packed-refs",
        ]) {
            if std::path::Path::new(&path).is_file() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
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
