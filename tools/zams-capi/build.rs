fn main() {
    println!("cargo:rerun-if-changed=zams.map");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("linux") {
        println!(
            "cargo:rustc-cdylib-link-arg=-Wl,--version-script={}/zams.map",
            env!("CARGO_MANIFEST_DIR")
        );
    }
}
