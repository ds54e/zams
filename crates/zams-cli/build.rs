fn main() {
    println!("cargo:rerun-if-changed=build.rs");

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
