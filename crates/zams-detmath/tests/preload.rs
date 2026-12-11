#![cfg(all(target_os = "linux", target_env = "gnu"))]

fn preload(args: &[&str]) {
    let status = std::process::Command::new("sh")
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("tests/preload.sh")
        .args(args)
        .status()
        .unwrap();
    assert!(status.success(), "preload test exited with {status}");
}

#[test]
fn captures_model_imports() {
    preload(&[]);
}

#[test]
#[ignore = "requires Valgrind and the PSP103 OSDI bundle"]
fn preload_memcheck() {
    preload(&["memcheck"]);
}

#[test]
fn explicit_bundle_uses_first_nonempty_directory() {
    let run = std::process::Command::new("sh")
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("tests/preload.sh")
        .env("ZAMS_OSDI_DIR", "missing-primary-bundle")
        .env("XEZIM_AMS_OSDI_DIR", "missing-legacy-bundle")
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert_eq!(
        String::from_utf8(run.stderr).unwrap().trim(),
        "Missing PSP103 model: missing-primary-bundle/osdi/psp103.osdi"
    );
}
