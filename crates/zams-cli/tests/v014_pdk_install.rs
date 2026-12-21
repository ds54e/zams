//! Offline end-to-end tests. The fixtures are inert bytes, never loaded as code.
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::{Command, ExitCode},
};
use zams_cli::pdk_install::{
    current_bundle_dir, hex, install_bundle_from_archive, resolve_install_root, run_install,
    sha256_bytes, sha256_file, OsdiBundleManifest,
};

#[path = "support/test_dir.rs"]
mod test_dir;

const MODELS: [&str; 3] = ["bsim4_ecl.osdi", "psp103.osdi", "bsim3v3.osdi"];

struct Fixture {
    root: PathBuf,
    src: PathBuf,
    archive: PathBuf,
    dest: PathBuf,
}

impl Fixture {
    fn new() -> Self {
        let root = test_dir::create("zams-pdk-install");
        let src = root.join("src");
        fs::create_dir_all(src.join("osdi")).unwrap();
        for model in MODELS {
            fs::write(src.join("osdi").join(model), format!("\0fixture {model}")).unwrap();
        }
        let fixture = Self {
            src,
            archive: root.join("bundle.tar.gz"),
            dest: root.join("install dir"),
            root,
        };
        fixture.write_manifest();
        fixture
    }

    fn write_manifest(&self) {
        let entries = MODELS.map(|model| {
            let digest = sha256_file(&self.src.join("osdi").join(model)).unwrap();
            format!(r#"{{"name":"{model}","path":"osdi/{model}","sha256":"{digest}"}}"#)
        });
        fs::write(
            self.src.join("manifest.json"),
            format!(
                r#"{{"schema":"zams.osdi-bundle/1", "target":"linux-x86_64", "entries":[{}]}}"#,
                entries.join(",")
            ),
        )
        .unwrap();
    }

    fn pack(&self) -> String {
        let output = Command::new("tar")
            .current_dir(&self.src)
            .env_remove("TAR_OPTIONS")
            .args(["-czf", "../bundle.tar.gz", "."])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        sha256_file(&self.archive).unwrap()
    }

    fn install_args<'a>(&'a self, digest: &'a str) -> [&'a str; 6] {
        [
            "--from-archive",
            self.archive.to_str().unwrap(),
            "--sha256",
            digest,
            "--dest",
            self.dest.to_str().unwrap(),
        ]
    }

    fn failure(&self, digest: &str) -> String {
        install_bundle_from_archive(&self.archive, digest, &self.dest)
            .unwrap_err()
            .to_string()
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.root).unwrap();
    }
}

#[test]
fn nist_vectors_and_streaming_file() {
    let f = Fixture::new();
    let file = f.root.join("input");
    for (data, expected) in [
        (
            &b""[..],
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        ),
        (
            b"abc",
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        ),
        (
            b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
        ),
        (
            &vec![b'a'; 1_000_000],
            "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0",
        ),
    ] {
        assert_eq!(hex(&sha256_bytes(data)), expected);
        fs::write(&file, data).unwrap();
        assert_eq!(sha256_file(&file).unwrap(), expected);
    }
}

#[test]
fn strict_schema_models_digests_and_portable_paths() {
    let f = Fixture::new();
    let src = fs::read_to_string(f.src.join("manifest.json")).unwrap();
    for target in ["linux-x86_64", "linux-aarch64", "windows-x86_64"] {
        let parsed = OsdiBundleManifest::parse(&src.replace("linux-x86_64", target)).unwrap();
        assert_eq!(parsed.target, target);
        assert_eq!(parsed.entries.len(), 3);
    }
    let digest = sha256_file(&f.src.join("osdi/psp103.osdi")).unwrap();
    let license = format!(r#"{{"name":"LICENSE","sha256":"{digest}"}}"#);
    for bad in [
        src.replace(r#""target":"#, r#""version":"","target":"#),
        src.replace(r#""target":"#, r#""version":14,"target":"#),
        src.replacen(r#""name":"#, r#""license":" ","name":"#, 1),
        src.replacen(r#""name":"#, r#""upstream_source":"","name":"#, 1),
        src.replacen(r#""name":"#, r#""size_bytes":-1,"name":"#, 1),
        src.replacen(r#""name":"#, r#""size_bytes":1.5,"name":"#, 1),
        src.replacen(
            r#""name":"#,
            r#""size_bytes":18446744073709551616,"name":"#,
            1,
        ),
        src.replace("bsim3v3.osdi", "NOTICE"),
        src.replace("]}", &format!(",{license},{license}]}}")),
        src.replace("bundle/1", "bundle/2"),
        src.replace("linux-x86_64", "linux-x86"),
        src.replace("bsim3v3.osdi", "bsim4_ecl.osdi"),
        src.replacen("psp103.osdi", "other.osdi", 1),
        src.replace(&digest, &digest[..63]),
        src.replace(&digest, &"0".repeat(65)),
        src.replace(&digest, &"g".repeat(64)),
        src.replacen("sha256", "digest", 1),
        src.replace(r#""target":"#, r#""target":"linux-x86_64","target":"#),
        src.replace(r#""entries":"#, r#""extra":"x","entries":"#),
        format!("{src}{{}}"),
        src.replace("osdi/", "../"),
        src.replace("osdi/", r"osdi/\u002e\u002e/"),
        src.replace("osdi/", "/usr/lib/"),
        src.replace("osdi/", "C:/"),
        src.replace("osdi/", r"..\\"),
        src.replace("osdi/", "osdi//"),
    ] {
        assert!(OsdiBundleManifest::parse(&bad).is_err(), "{bad}");
    }
}

#[test]
fn python_packager_round_trip_through_cli() {
    let mut f = Fixture::new();
    for name in MODELS {
        fs::rename(f.src.join("osdi").join(name), f.src.join(name)).unwrap();
    }
    fs::write(f.src.join("LICENSE"), "Fixture license").unwrap();
    fs::write(f.src.join("NOTICE"), "Fixture notice").unwrap();
    let dist = f.root.join("dist");
    let python = if cfg!(windows) { "python" } else { "python3" };
    let build = Command::new(python)
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/build_osdi_archive.py"))
        .arg("--input-dir")
        .arg(&f.src)
        .arg("--output-dir")
        .arg(&dist)
        .args([
            "--version",
            "v0.14.0",
            "--target",
            "linux-x86_64",
            "--verify-reproducible",
        ])
        .output()
        .unwrap();
    assert!(build.status.success(), "{build:?}");
    f.archive = dist.join("zams-osdi-bundle-v0.14.0-linux-x86_64.tar.gz");
    let receipt = fs::read_to_string(f.archive.with_extension("gz.sha256")).unwrap();
    let digest = receipt.split_whitespace().next().unwrap();
    assert_eq!(digest, sha256_file(&f.archive).unwrap());
    let install = || {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["pdk", "install"])
            .args(f.install_args(digest))
            .output()
            .unwrap()
    };
    let result = install();
    assert!(result.status.success(), "{result:?}");
    let root = current_bundle_dir(&f.dest).unwrap();
    assert_eq!(root, f.dest.join(digest));
    let json = fs::read_to_string(dist.join("manifest.json")).unwrap();
    assert_eq!(
        fs::read_to_string(root.join("manifest.json")).unwrap(),
        json
    );
    let manifest = OsdiBundleManifest::parse(&json).unwrap();
    assert_eq!(manifest.version.as_deref(), Some("v0.14.0"));
    assert_eq!(manifest.entries.len(), 5);
    for name in MODELS.into_iter().chain(["LICENSE", "NOTICE"]) {
        let entry = manifest.entries.iter().find(|e| e.name == name).unwrap();
        assert_eq!(entry.path, Path::new(name));
        assert_eq!(entry.sha256, sha256_file(&f.src.join(name)).unwrap());
        assert_eq!(sha256_file(&root.join(name)).unwrap(), entry.sha256);
        if MODELS.contains(&name) {
            assert_eq!(
                sha256_file(&root.join("osdi").join(name)).unwrap(),
                entry.sha256
            );
        }
    }
    assert!(install().status.success());
    let alias = root.join("osdi/psp103.osdi");
    fs::remove_file(&alias).unwrap();
    fs::write(&alias, b"\0fixture PSP103.osdi").unwrap();
    let result = install();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("SHA-256 mismatch"));

    // A fresh archive checksum must not mask bad member hashes or lengths.
    f.archive = f.root.join("bundle.tar.gz");
    let path = f.src.join("manifest.json");
    fs::write(&path, &json).unwrap();
    // Even a byte-identical alias must not be accepted from the archive.
    let extra = f.src.join("osdi/psp103.osdi");
    fs::copy(f.src.join("psp103.osdi"), &extra).unwrap();
    assert!(f.failure(&f.pack()).contains("unexpected file"));
    fs::remove_file(extra).unwrap();
    for name in MODELS.into_iter().chain(["LICENSE", "NOTICE"]) {
        let file = f.src.join(name);
        let mut bytes = fs::read(&file).unwrap();
        bytes[0] ^= 1;
        fs::write(&file, &bytes).unwrap();
        let error = f.failure(&f.pack());
        assert!(
            error.contains("SHA-256 mismatch") && error.contains(name),
            "{error}"
        );
        bytes[0] ^= 1;
        fs::write(file, bytes).unwrap();
    }
    let size = manifest.entries[0].size_bytes.unwrap();
    let bad_size = json.replacen(&format!(r#""size_bytes": {size}"#), r#""size_bytes": 0"#, 1);
    fs::write(path, bad_size).unwrap();
    assert!(f.failure(&f.pack()).contains("size_bytes mismatch"));
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), root);
}

#[test]
fn archive_round_trip_failed_updates_and_atomic_switch() {
    let f = Fixture::new();
    let digest = f.pack();
    let first = install_bundle_from_archive(&f.archive, &digest.to_uppercase(), &f.dest).unwrap();
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), first);
    assert_eq!(
        install_bundle_from_archive(&f.archive, &digest, &f.dest).unwrap(),
        first
    );
    for name in MODELS {
        let path = PathBuf::from("osdi").join(name);
        assert_eq!(
            fs::read(first.join(&path)).unwrap(),
            fs::read(f.src.join(path)).unwrap()
        );
    }
    let psp = "osdi/psp103.osdi";
    fs::write(f.src.join(psp), b"updated").unwrap();
    let bad_digest = f.pack();
    let err = f.failure(&bad_digest);
    assert!(
        err.contains("SHA-256 mismatch") && err.contains(psp),
        "{err}"
    );
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), first);
    assert_eq!(fs::read(first.join(psp)).unwrap(), b"\0fixture psp103.osdi");
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 2);

    f.write_manifest();
    let second = install_bundle_from_archive(&f.archive, &f.pack(), &f.dest).unwrap();
    assert_ne!(first, second);
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), second);
    assert_eq!(fs::read(second.join(psp)).unwrap(), b"updated");
    assert_eq!(fs::read(first.join(psp)).unwrap(), b"\0fixture psp103.osdi");
}

#[test]
fn rechecks_existing_bundle_before_reactivating_it() {
    let f = Fixture::new();
    let digest = f.pack();
    let original = install_bundle_from_archive(&f.archive, &digest, &f.dest).unwrap();
    let saved = f.root.join("original.tar.gz");
    fs::rename(&f.archive, &saved).unwrap();

    let model = "osdi/bsim3v3.osdi";
    fs::write(f.src.join(model), b"new version").unwrap();
    f.write_manifest();
    let updated = install_bundle_from_archive(&f.archive, &f.pack(), &f.dest).unwrap();
    fs::write(original.join(model), b"changed on disk").unwrap();
    let error = install_bundle_from_archive(&saved, &digest, &f.dest).unwrap_err();
    assert!(error.to_string().contains("SHA-256 mismatch"), "{error}");
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), updated);
    assert_eq!(fs::read(updated.join(model)).unwrap(), b"new version");
}

#[cfg(any(windows, target_os = "macos"))]
#[test]
fn native_bsd_tar_zip_round_trip() {
    let f = Fixture::new();
    let archive = f.root.join("bundle.zip");
    let status = Command::new("tar")
        .current_dir(&f.src)
        .env_remove("TAR_OPTIONS")
        .args(["-acf", "../bundle.zip", "."])
        .status()
        .unwrap();
    assert!(status.success());
    assert!(fs::read(&archive).unwrap().starts_with(b"PK"));
    let digest = sha256_file(&archive).unwrap();
    let installed = install_bundle_from_archive(&archive, &digest, &f.dest).unwrap();
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), installed);
}

#[test]
fn corrupt_archive_is_rejected_before_even_listing_with_tar() {
    let f = Fixture::new();
    let digest = f.pack();
    fs::write(&f.archive, b"corrupt").unwrap();
    // These bytes cannot be listed by tar. The digest error must win.
    let error = f.failure(&digest);
    assert!(error.contains("archive SHA-256 mismatch"), "{error}");
    assert_eq!(run_install(&f.install_args(&digest)), ExitCode::from(2));
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 0);
}

#[test]
fn rejects_traversal_and_unlisted_or_missing_models() {
    let f = Fixture::new();
    let path = f.src.join("manifest.json");
    let good = fs::read_to_string(&path).unwrap();
    fs::write(
        &path,
        good.replace("osdi/psp103.osdi", "../escape/psp103.osdi"),
    )
    .unwrap();
    assert!(f.failure(&f.pack()).contains("relative bundle path"));
    assert!(!f.dest.join("escape").exists());
    fs::write(path, good).unwrap();
    let extra = f.src.join("extra.osdi");
    fs::write(&extra, b"unlisted").unwrap();
    assert!(f.failure(&f.pack()).contains("extra.osdi"));
    fs::remove_file(extra).unwrap();
    fs::remove_file(f.src.join("osdi/bsim3v3.osdi")).unwrap();
    assert!(f.failure(&f.pack()).contains("missing bundle file"));
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 0);
}

#[cfg(unix)]
#[test]
fn rejects_parent_component_in_tar_member_before_extraction() {
    let f = Fixture::new();
    fs::write(f.root.join("escape"), "outside").unwrap();
    let status = Command::new("tar")
        .current_dir(&f.src)
        .env_remove("TAR_OPTIONS")
        .args(["-czPf", "../bundle.tar.gz", ".", "../escape"])
        .status()
        .unwrap();
    assert!(status.success());
    let error = f.failure(&sha256_file(&f.archive).unwrap());
    assert!(
        error.contains("relative bundle path") && error.contains("../escape"),
        "{error}"
    );
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 0);
}

#[cfg(unix)]
#[test]
fn refuses_dangling_current_symlink() {
    let f = Fixture::new();
    fs::create_dir(&f.dest).unwrap();
    let link = f.dest.join("current");
    std::os::unix::fs::symlink(f.root.join("absent"), &link).unwrap();
    assert!(f.failure(&f.pack()).contains("symlink"));
    assert!(link.is_symlink());
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 1);
}

#[cfg(unix)]
#[test]
fn refuses_archive_symlinks_and_linked_models() {
    use std::os::unix::fs::symlink;
    let f = Fixture::new();
    let file = f.src.join("osdi/bsim4_ecl.osdi");
    let outside = f.root.join("outside");
    fs::rename(&file, &outside).unwrap();
    symlink(&outside, &file).unwrap();
    let digest = f.pack();
    assert!(f.failure(&digest).contains("symlink"));
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 0);
    let link = f.root.join("link");
    symlink(&f.archive, &link).unwrap();
    assert!(install_bundle_from_archive(&link, &digest, &f.dest).is_err());
}

#[test]
fn install_options_require_one_source_and_a_digest() {
    let f = Fixture::new();
    let digest = f.pack();
    let args = f.install_args(&digest);
    for bad in [
        &args[..2],
        &args[2..],
        &args[..5],
        &f.install_args("invalid"),
    ] {
        assert_eq!(run_install(bad), ExitCode::from(2));
    }
    for extra in [
        ["--url", "file:///unused"],
        ["--sha256", &digest],
        ["--bad", "flag"],
    ] {
        assert_eq!(
            run_install(&[&args[..], &extra].concat()),
            ExitCode::from(2)
        );
    }
    assert!(!f.dest.exists());
    assert_eq!(run_install(&args), ExitCode::SUCCESS);
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), f.dest.join(digest));
}

#[test]
fn destination_precedence() {
    // Give each scenario its own environment without mutating other tests.
    if let Some(expected) = env::var_os("ZAMS_TEST_EXPECTED_INSTALL_ROOT") {
        let explicit = Path::new("explicit");
        assert_eq!(resolve_install_root(Some(explicit)), explicit);
        assert_eq!(resolve_install_root(None), PathBuf::from(expected));
        return;
    }
    let f = Fixture::new();
    let xdg = f.root.join("data");
    let osdi = f.root.join("env");
    for (bundle, data, expected) in [
        (osdi.as_path(), xdg.as_path(), osdi.clone()),
        (Path::new(""), xdg.as_path(), xdg.join("zams/osdi")),
        #[cfg(unix)]
        (
            Path::new(""),
            Path::new("relative"),
            f.root.join(".local/share/zams/osdi"),
        ),
    ] {
        let output = Command::new(env::current_exe().unwrap())
            .args(["--exact", "destination_precedence"])
            .env("ZAMS_TEST_EXPECTED_INSTALL_ROOT", expected)
            .env("ZAMS_OSDI_DIR", bundle)
            .env("XDG_DATA_HOME", data)
            .env("HOME", &f.root)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stdout)
        );
    }
}

#[cfg(unix)]
#[test]
fn offline_curl_fetch_has_the_same_verification() {
    use zams_cli::pdk_install::fetch_and_install_bundle;
    let f = Fixture::new();
    let digest = f.pack();
    let url = format!("file://{}", f.archive.display()).replace(' ', "%20");
    let installed = fetch_and_install_bundle(&url, &digest, &f.dest).unwrap();
    assert!(fetch_and_install_bundle(&url, &"0".repeat(64), &f.dest).is_err());
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), installed);
}
