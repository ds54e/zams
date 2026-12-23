//! Exercise the full archive CLI with locally compiled engines and isolated XDG homes.
#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[path = "support/engine_bundle.rs"]
mod engine_bundle;
#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

use cold_cli::Bench;
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};
use zams_cli::pdk_install::{sha256_file, Engine};

const ARCHIVE: &str = "models.tar.gz";
const DOCTOR: &[&str] = &["pdk", "doctor", "--format", "json"];
const PYTHON: &str = if cfg!(windows) { "python" } else { "python3" };

fn corrupt(path: &Path) {
    let mut bytes = fs::read(path).unwrap();
    bytes[0] ^= 1;
    fs::write(path, bytes).unwrap();
}

fn manifest(root: &Path, version: &str, target: &str) {
    let entries = [Engine::Bsim4, Engine::Psp103, Engine::Bsim3].map(|engine| {
        let name = engine.filename();
        let digest = sha256_file(&root.join(name)).unwrap();
        let license = engine_bundle::license(name);
        format!(r#"{{"name":"{name}","sha256":"{digest}","license":"{license}"}}"#)
    });
    fs::write(root.join("manifest.json"), format!(
        r#"{{"schema":"zams.osdi-bundle/1","version":"{version}","target":"{target}","entries":[{}]}}"#,
        entries.join(",")
    )).unwrap();
}

struct Bundle {
    cli: Bench,
    src: PathBuf,
    dest: PathBuf,
}

impl Bundle {
    fn new() -> Self {
        let cli = Bench::new();
        let src = cli.0.join("src");
        let dest = cli.0.join("data/zams/osdi");
        fs::create_dir(&src).unwrap();
        engine_bundle::populate(&src);
        manifest(&src, "1", &engine_bundle::host());
        Self { cli, src, dest }
    }

    fn pack(&self) -> String {
        let archive = self.cli.0.join(ARCHIVE);
        let result = Command::new("tar")
            .current_dir(&self.src)
            .env_remove("TAR_OPTIONS")
            .arg("-czf")
            .arg(&archive)
            .arg(".")
            .output()
            .unwrap();
        assert!(result.status.success(), "{result:?}");
        sha256_file(&archive).unwrap()
    }

    fn pointer(&self, name: &str) -> String {
        fs::read_to_string(self.dest.join(name)).unwrap()
    }

    fn install(&self) -> String {
        let digest = self.pack();
        self.cli.ok(&[
            "pdk",
            "install",
            "--from-archive",
            ARCHIVE,
            "--sha256",
            &digest,
        ]);
        assert_eq!(self.pointer("current"), digest);
        digest
    }

    fn reject(&self, digest: &str, expected: &str) {
        let old = self.pointer("current");
        let err = self.cli.error(&[
            "pdk",
            "install",
            "--from-archive",
            ARCHIVE,
            "--sha256",
            digest,
        ]);
        assert!(err.contains(expected), "{err}");
        assert_eq!(self.pointer("current"), old);
        assert!(!self.dest.join("previous").exists());
    }

    fn doctor(&self, pass: bool) -> String {
        check_report(self.cli.run(DOCTOR, pass), pass)
    }
}

fn check_report(out: std::process::Output, pass: bool) -> String {
    assert_eq!(out.status.success(), pass, "{out:?}");
    let report = String::from_utf8(out.stdout).unwrap();
    // Parse the entire stdout independently, including escaped loader diagnostics.
    let result = Command::new(PYTHON)
        .args([
            "-I",
            "-c",
            r#"
import json, sys
r = json.loads(sys.argv[1])
assert r["schema_version"] == 1
assert r["ok"] is (sys.argv[2] == "true")
if r["ok"]:
    for name in ("bsim4_ecl", "psp103", "bsim3v3"):
        m = r["models"][name + ".osdi"]
        assert m["ok"] and m["abi"] == "0.3" and len(m["sha256"]) == 64
else:
    assert r["error"] and "zams pdk" in r["hint"]
"#,
            &report,
            &pass.to_string(),
        ])
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?} {report}");
    report
}

#[test]
fn local_archive_passes_integrity_and_native_probes() {
    let b = Bundle::new();
    let digest = b.install();
    assert!(b.doctor(true).contains(&digest));
    let text = b.cli.ok(&["pdk", "doctor", "--format", "text"]);
    assert!(
        text.contains("bsim3v3.osdi SHA-256 ok, OSDI ABI 0.3"),
        "{text}"
    );
}

#[test]
fn tarball_and_member_digests_are_independent_and_doctor_checks_both_layouts() {
    let b = Bundle::new();
    let digest = b.install();
    corrupt(&b.cli.0.join(ARCHIVE));
    b.reject(&digest, "archive SHA-256 mismatch");
    // A matching checksum on an unreadable tar stream must also leave current alone.
    b.reject(&sha256_file(&b.cli.0.join(ARCHIVE)).unwrap(), "tar failed");
    corrupt(&b.src.join("psp103.osdi"));
    b.reject(&b.pack(), "SHA-256 mismatch");
    let installed = b.dest.join(&digest);
    // Break the hard link so corruption of just the manifest original is visible.
    let flat = installed.join("bsim3v3.osdi");
    fs::remove_file(&flat).unwrap();
    fs::copy(b.src.join("bsim3v3.osdi"), &flat).unwrap();
    corrupt(&flat);
    corrupt(&installed.join("osdi/psp103.osdi"));
    fs::remove_file(installed.join("osdi/bsim4_ecl.osdi")).unwrap();
    let report = b.doctor(false);
    for msg in [
        "SHA-256 mismatch",
        "bsim3v3.osdi",
        "psp103.osdi",
        "missing bundle file",
        "bsim4_ecl.osdi",
    ] {
        assert!(report.contains(msg), "{report}");
    }
}

#[test]
fn traversal_is_rejected_with_a_valid_archive_digest() {
    let b = Bundle::new();
    b.install();
    let result = Command::new(PYTHON)
        .current_dir(&b.cli.0)
        .args([
            "-I",
            "-c",
            r#"
import tarfile
with tarfile.open("models.tar.gz", "w:gz") as t:
    t.add("src", arcname=".")
    t.add("src/manifest.json", arcname="../escape")
"#,
        ])
        .output()
        .unwrap();
    assert!(result.status.success(), "{result:?}");
    b.reject(
        &sha256_file(&b.cli.0.join(ARCHIVE)).unwrap(),
        "relative bundle path",
    );
    assert!(!b.dest.join("escape").exists());
}

#[test]
fn offline_reinstall_from_cache_never_invokes_curl_and_rehashes_hits() {
    let b = Bundle::new();
    let digest = b.install();
    fs::remove_file(b.cli.0.join(ARCHIVE)).unwrap();
    fs::remove_dir_all(&b.dest).unwrap();
    let cache = b.cli.0.join("cache/zams/osdi");
    let custom = b.cli.0.join("custom");
    fs::rename(&cache, &custom).unwrap();
    #[cfg(unix)]
    executable::write(
        &b.cli.0.join("curl"),
        "#!/bin/sh\ntouch network-attempt\nexit 1\n",
    )
    .unwrap();
    let mut paths = vec![b.cli.0.clone()];
    paths.extend(std::env::split_paths(&std::env::var_os("PATH").unwrap()));
    let mut cmd = b.cli.command(&[
        "pdk",
        "install",
        "--offline",
        "--url",
        "https://invalid.invalid/models",
        "--cache-dir",
        "custom",
        "--sha256",
        &digest.to_uppercase(),
    ]);
    cmd.env("PATH", std::env::join_paths(paths).unwrap());
    let out = cmd.output().unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(b.pointer("current"), digest);
    b.doctor(true);
    corrupt(&custom.join("archives").join(&digest));
    let out = cmd.output().unwrap();
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("archive SHA-256 mismatch"),
        "{out:?}"
    );
    fs::remove_dir_all(custom).unwrap();
    assert!(!cmd.output().unwrap().status.success());
    assert!(!b.cli.0.join("network-attempt").exists());
    assert_eq!(b.pointer("current"), digest);
}

#[test]
fn atomic_switch_idempotent_reinstall_and_checked_rollback() {
    let b = Bundle::new();
    let first = b.install();
    assert!(b.cli.error(&["pdk", "rollback"]).contains("previous"));
    manifest(&b.src, "2", &engine_bundle::host());
    let second = b.install();
    assert_ne!(first, second);
    b.cli
        .ok(&["pdk", "install", "--offline", "--sha256", &second]);
    assert_eq!(b.pointer("previous"), first);
    fs::remove_dir_all(b.cli.0.join("cache")).unwrap();
    b.cli.ok(&["pdk", "rollback"]);
    assert_eq!(b.pointer("current"), first);
    assert_eq!(b.pointer("previous"), second);
    corrupt(&b.dest.join(&second).join("osdi/psp103.osdi"));
    assert!(b
        .cli
        .error(&["pdk", "rollback"])
        .contains("SHA-256 mismatch"));
    assert_eq!(b.pointer("current"), first);
    b.doctor(true);
}

#[test]
fn invalid_pointer_always_produces_a_json_diagnostic() {
    let b = Bundle::new();
    let digest = b.install();
    let current = b.dest.join("current");
    for value in ["", "../escape", &"f".repeat(64), &format!("{digest}\n")] {
        fs::write(&current, value).unwrap();
        assert!(b.doctor(false).contains("current"));
    }
    fs::write(&current, [0xff; 64]).unwrap();
    assert!(b.doctor(false).contains("current"));
    fs::remove_file(&current).unwrap();
    assert!(b.doctor(false).contains("current"));
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("gone", current).unwrap();
        assert!(b.doctor(false).contains("symlink"));
    }
}

#[test]
fn wrong_host_unloadable_file_and_unsupported_abi_fail_before_activation() {
    let b = Bundle::new();
    let first = b.install();
    for target in [
        "linux-aarch64",
        "linux-x86_64",
        "windows-x86_64",
        "aarch64-apple-darwin",
    ] {
        if target != engine_bundle::host() {
            manifest(&b.src, "2", target);
            b.reject(&b.pack(), "target");
        }
    }
    let file = b.src.join("bsim3v3.osdi");
    fs::copy(b.src.join("psp103.osdi"), &file).unwrap();
    manifest(&b.src, "2", &engine_bundle::host());
    b.reject(&b.pack(), "expected OSDI descriptor bsim3v3");
    fs::write(&file, b"not a library").unwrap();
    manifest(&b.src, "2", &engine_bundle::host());
    b.reject(&b.pack(), "cannot load");
    let build = native::build_dir();
    let source = build.join("wrong.c");
    fs::write(&source, "#include \"exports.h\"\nMOCK_EXPORT unsigned OSDI_VERSION_MAJOR=7, OSDI_VERSION_MINOR=42;\n").unwrap();
    let wrong = build.join("wrong.osdi");
    native::compile(&source, &wrong, &[]);
    fs::copy(&wrong, &file).unwrap();
    manifest(&b.src, "2", &engine_bundle::host());
    b.reject(&b.pack(), "unsupported OSDI version 7.42");
    // Make the installed hashes consistent to isolate doctor's ABI check.
    let root = b.dest.join(first);
    fs::copy(&file, root.join("bsim3v3.osdi")).unwrap();
    fs::copy(&file, root.join("osdi/bsim3v3.osdi")).unwrap();
    manifest(&root, "1", &engine_bundle::host());
    assert!(b.doctor(false).contains("unsupported OSDI version 7.42"));
}

#[test]
fn concurrent_installs_serialize_pointer_updates_in_an_explicit_destination() {
    use std::process::Stdio;
    let b = Bundle::new();
    let dest = "separate store";
    let mut digests = Vec::new();
    let mut children = Vec::new();
    for version in ["1", "2"] {
        manifest(&b.src, version, &engine_bundle::host());
        let digest = b.pack();
        fs::rename(b.cli.0.join(ARCHIVE), b.cli.0.join(version)).unwrap();
        children.push(
            b.cli
                .command(&[
                    "pdk",
                    "install",
                    "--dest",
                    dest,
                    "--from-archive",
                    version,
                    "--sha256",
                    &digest,
                ])
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap(),
        );
        digests.push(digest);
    }
    for child in children {
        let out = child.wait_with_output().unwrap();
        assert!(out.status.success(), "{out:?}");
    }
    let pointer = |name| fs::read_to_string(b.cli.0.join(dest).join(name)).unwrap();
    let current = pointer("current");
    let previous = pointer("previous");
    assert_ne!(current, previous);
    assert!(digests.contains(&current) && digests.contains(&previous));
    b.cli.ok(&["pdk", "rollback", "--dest", dest]);
    assert_eq!(pointer("current"), previous);
    assert!(b
        .cli
        .ok(&["pdk", "doctor", "--dest", dest, "--format", "json"])
        .contains(&previous));
    assert!(!b.dest.exists());
}

#[cfg(unix)]
#[test]
fn url_install_populates_the_explicit_cache_for_a_source_free_reinstall() {
    let b = Bundle::new();
    let digest = b.pack();
    let archive = b.cli.0.join(ARCHIVE);
    let url = format!("file://{}", archive.display()).replace(' ', "%20");
    b.cli.ok(&[
        "pdk",
        "install",
        "--url",
        &url,
        "--cache-dir",
        "saved",
        "--sha256",
        &digest,
    ]);
    assert!(!b.cli.0.join("cache/zams/osdi/archives").exists());
    fs::remove_dir_all(&b.dest).unwrap();
    fs::remove_file(archive).unwrap();
    b.cli.ok(&[
        "pdk",
        "install",
        "--cache-dir",
        "saved",
        "--offline",
        "--sha256",
        &digest,
    ]);
    assert_eq!(b.pointer("current"), digest);
    b.doctor(true);
}

#[test]
fn doctor_reports_invalid_path_overrides_as_json_before_dispatch() {
    let b = Bench::new();
    for name in [
        "ZAMS_OSDI_DIR",
        "ZAMS_CACHE_DIR",
        "ZAMS_SKY130_MODELS",
        "ZAMS_OPENVAF_BIN",
    ] {
        let out = b.command(DOCTOR).env(name, "relative").output().unwrap();
        let report = check_report(out, false);
        assert!(
            report.contains(&format!("{name} must be an absolute path")),
            "{report}"
        );
    }
    assert!(!b.0.join("relative").exists());
}

#[test]
fn reinstall_quarantines_corrupt_bytes_and_manifests_and_keeps_rollback() {
    let b = Bundle::new();
    let first = b.install();
    manifest(&b.src, "2", &engine_bundle::host());
    let digest = b.install();
    let root = b.dest.join(&digest);
    for file in ["osdi/psp103.osdi", "manifest.json"] {
        corrupt(&root.join(file));
        assert!(b.doctor(false).contains("--from-archive"));
        b.cli.ok(&[
            "pdk",
            "install",
            "--from-archive",
            ARCHIVE,
            "--sha256",
            &digest,
        ]);
        assert_eq!(b.pointer("current"), digest);
        assert_eq!(b.pointer("previous"), first);
        assert!(!fs::read_dir(&b.dest).unwrap().any(|entry| {
            entry
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with(".zams-quarantine-")
        }));
        b.doctor(true);
    }
    // A parseable but different manifest must also be replaced.
    manifest(&root, "changed", &engine_bundle::host());
    b.cli
        .ok(&["pdk", "install", "--offline", "--sha256", &digest]);
    assert_eq!(
        fs::read(root.join("manifest.json")).unwrap(),
        fs::read(b.src.join("manifest.json")).unwrap()
    );
    b.cli.ok(&["pdk", "rollback"]);
    assert_eq!(b.pointer("current"), first);
}

#[test]
fn hanging_constructor_times_out_in_install_doctor_and_rollback() {
    use std::time::{Duration, Instant};
    let b = Bundle::new();
    let previous = b.install();
    manifest(&b.src, "2", &engine_bundle::host());
    let current = b.install();
    let build = native::build_dir();
    let source = build.join("slow.c");
    // Finite sleep so a regression also fails in a bounded time.
    fs::write(
        &source,
        r#"
#ifdef _WIN32
#include <windows.h>
BOOL WINAPI DllMain(HINSTANCE dll, DWORD reason, LPVOID reserved) {
    if (reason == DLL_PROCESS_ATTACH) Sleep(20000);
    return TRUE;
}
#else
#include <stdio.h>
#include <unistd.h>
__attribute__((constructor)) static void slow(void) {
    FILE *pids = fopen("probe.pids", "a");
    if (pids) {
        fprintf(pids, "%ld\n", (long)getpid());
        fclose(pids);
    }
    sleep(20);
}
#endif
"#,
    )
    .unwrap();
    let slow = build.join("slow.osdi");
    native::compile(&source, &slow, &[]);
    let name = Engine::Bsim4.filename();
    for root in [&b.src, &b.dest.join(&current), &b.dest.join(&previous)] {
        fs::copy(&slow, root.join(name)).unwrap();
        if root != &b.src {
            fs::copy(&slow, root.join("osdi").join(name)).unwrap();
        }
        manifest(root, "slow", &engine_bundle::host());
    }
    let digest = b.pack();
    let start = Instant::now();
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let err = b.cli.error(&[
                "pdk",
                "install",
                "--from-archive",
                ARCHIVE,
                "--sha256",
                &digest,
            ]);
            assert!(err.contains("timed out"), "{err}");
        });
        scope.spawn(|| {
            let report = b.doctor(false);
            assert!(report.contains("timed out"), "{report}");
        });
        let err = b.cli.error(&["pdk", "rollback"]);
        assert!(err.contains("timed out"), "{err}");
    });
    assert!(start.elapsed() < Duration::from_secs(15));
    #[cfg(target_os = "linux")]
    {
        let pids = b.cli.text("probe.pids");
        assert_eq!(pids.lines().count(), 3);
        for pid in pids.lines() {
            assert!(
                !Path::new("/proc").join(pid).exists(),
                "probe {pid} still present"
            );
        }
    }
    assert_eq!(b.pointer("current"), current);
    assert_eq!(b.pointer("previous"), previous);
    // The writer lock must be available again after the failed rollback.
    b.cli
        .ok(&["pdk", "install", "--offline", "--sha256", &current]);
    b.doctor(true);
}

#[test]
fn explicit_destination_works_without_a_writable_or_resolvable_cache() {
    let b = Bundle::new();
    let digest = b.pack();
    let install = |root| {
        b.cli.command(&[
            "pdk",
            "install",
            "--dest",
            root,
            "--from-archive",
            ARCHIVE,
            "--sha256",
            &digest,
        ])
    };
    // A file in place of a directory also fails when the test runs as root.
    let blocked = b.cli.0.join("blocked");
    fs::write(&blocked, "untouched").unwrap();
    let out = install("one")
        .env("XDG_CACHE_HOME", &blocked)
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(b.cli.text("blocked"), "untouched");
    assert_eq!(b.cli.text("one/current"), digest);
    let out = install("two")
        .env("HOME", "relative")
        .env_remove("XDG_CACHE_HOME")
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(b.cli.text("two/current"), digest);
    let out = b
        .cli
        .command(&[
            "pdk",
            "install",
            "--dest",
            "three",
            "--offline",
            "--sha256",
            &digest,
        ])
        .env("HOME", "relative")
        .env_remove("XDG_CACHE_HOME")
        .output()
        .unwrap();
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("offline cache"),
        "{out:?}"
    );
}

#[test]
fn rollback_requires_a_distinct_previous_generation() {
    let b = Bundle::new();
    let rollback = ["pdk", "rollback"];
    assert!(b.cli.error(&rollback).contains("install root"));
    assert!(!b.dest.exists());
    let first = b.install();
    fs::write(b.dest.join("previous"), &first).unwrap();
    assert!(b.cli.error(&rollback).contains("already current"));
    manifest(&b.src, "2", &engine_bundle::host());
    let second = b.install();
    corrupt(&b.dest.join(second).join("osdi/psp103.osdi"));
    b.cli.ok(&rollback);
    assert_eq!(b.pointer("current"), first);
    assert!(!b.dest.join("previous").exists());
    assert!(b.cli.error(&rollback).contains("no previous"));
}

#[test]
fn explicit_doctor_destination_cannot_pass_from_an_unrelated_kit() {
    let b = Bundle::new();
    let name = Engine::Psp103.filename();
    let file = b.src.join(name);
    fs::write(
        file.with_added_extension("sha256"),
        sha256_file(&file).unwrap(),
    )
    .unwrap();
    b.cli.ok(&["pdk", "install", "sg13g2", "--from", "src"]);
    assert!(b.cli.ok(DOCTOR).contains(r#""ok":true"#));
    let out = b.cli.run(
        &["pdk", "doctor", "--dest", "typo", "--format", "json"],
        false,
    );
    assert!(check_report(out, false).contains("typo"));
}
