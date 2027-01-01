pub fn available() -> bool {
    match std::process::Command::new("verilator")
        .arg("--version")
        .output()
    {
        Ok(out) => {
            assert!(out.status.success(), "verilator --version failed: {out:?}");
            true
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            assert!(
                std::env::var("ZAMS_REQUIRE_VERILATOR").as_deref() != Ok("1"),
                "ZAMS_REQUIRE_VERILATOR=1 but verilator is missing from PATH"
            );
            eprintln!(
                "Skipping optional Verilator checks. Set ZAMS_REQUIRE_VERILATOR=1 to require them."
            );
            false
        }
        Err(e) => panic!("cannot run verilator: {e}"),
    }
}

// Every CLI invocation uses a fresh --Mdir. Share only identical C++
// translation units across test builds. Verilator still elaborates each DUT,
// and each save and restore launches a newly linked simulator.
pub fn configure(cmd: &mut std::process::Command) {
    if cfg!(unix) && std::env::var_os("OBJCACHE").is_none() {
        // Unit and integration tests share Cargo's per-build object cache.
        // objcache.py publishes each content-addressed object atomically.
        let objects = std::path::Path::new(env!("OUT_DIR")).join("cosim-objects");
        cmd.env("OBJCACHE", r#"python3 "$$ZAMS_TEST_OBJCACHE""#)
            .env(
                "ZAMS_TEST_OBJCACHE",
                concat!(env!("CARGO_MANIFEST_DIR"), "/tests/cosim/objcache.py"),
            )
            .env("ZAMS_TEST_OBJECTS", objects);
    }
}
