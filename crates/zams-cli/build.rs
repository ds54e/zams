fn main() {
    println!("cargo:rerun-if-changed=build.rs");

    // A linked worktree may keep HEAD and the branch in different directories.
    let git = |args: &[&str]| {
        let out = std::process::Command::new("git").args(args).output().ok()?;
        out.status
            .success()
            .then(|| String::from_utf8_lossy(&out.stdout).trim().to_owned())
    };
    if let Some(head) = git(&["rev-parse", "HEAD"]) {
        println!("cargo:rustc-env=BUILD_GIT_SHA={head}");
        for name in [
            Some("HEAD".to_owned()),
            git(&["symbolic-ref", "-q", "HEAD"]),
        ]
        .into_iter()
        .flatten()
        {
            if let Some(path) = git(&["rev-parse", "--git-path", &name]) {
                println!("cargo:rerun-if-changed={path}");
            }
        }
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
