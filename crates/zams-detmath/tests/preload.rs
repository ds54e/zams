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
        .env_remove("ZAMS_AUDIT_PRELOAD")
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

#[test]
fn strict_audit_requires_both_models_before_loading() {
    use std::{fs, process};
    let root = std::env::temp_dir().join(format!("preload-audit-{}", process::id()));
    let models = root.join("osdi");
    fs::create_dir(&root).unwrap();
    fs::create_dir(&models).unwrap();
    for (present, missing, flag) in [
        ("bsim4_ecl.osdi", "psp103.osdi", true),
        ("psp103.osdi", "bsim4_ecl.osdi", false),
    ] {
        fs::write(models.join(present), []).unwrap();
        let mut cmd = process::Command::new("sh");
        cmd.current_dir(env!("CARGO_MANIFEST_DIR"))
            .arg("tests/preload.sh")
            .env("ZAMS_OSDI_DIR", &root)
            .env_remove("ZAMS_AUDIT_PRELOAD");
        if flag {
            cmd.arg("--strict");
        } else {
            cmd.env("ZAMS_AUDIT_PRELOAD", "1");
        }
        let run = cmd.output().unwrap();
        fs::remove_file(models.join(present)).unwrap();
        assert_eq!(run.status.code(), Some(1));
        assert_eq!(
            String::from_utf8(run.stderr).unwrap().trim(),
            format!("Missing required model: {}", models.join(missing).display())
        );
    }
    fs::remove_dir(models).unwrap();
    fs::remove_dir(root).unwrap();
}
