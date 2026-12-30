//! Offline installation tests. Only locally compiled mock engines are loaded.
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::{Command, ExitCode},
};
use zams_cli::pdk_install::{
    current_bundle_dir, hex, install_bundle_from_archive, resolve_install_root, run_install,
    sha256_bytes, sha256_file, OsdiBundleManifest,
};

#[path = "support/engine_bundle.rs"]
mod engine_bundle;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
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

    fn native() -> Self {
        let f = Self::new();
        engine_bundle::populate(&f.src.join("osdi"));
        f.write_manifest();
        f
    }

    fn write_manifest(&self) {
        let entries = MODELS.map(|model| {
            let digest = sha256_file(&self.src.join("osdi").join(model)).unwrap();
            let license = engine_bundle::license(model);
            format!(r#"{{"name":"{model}","path":"osdi/{model}","sha256":"{digest}","license":"{license}"}}"#)
        });
        fs::write(
            self.src.join("manifest.json"),
            format!(
                r#"{{"schema":"zams.osdi-bundle/1", "target":"{}", "entries":[{}]}}"#,
                engine_bundle::host(),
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
        let parsed =
            OsdiBundleManifest::parse(&src.replace(&engine_bundle::host(), target)).unwrap();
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
        src.replace(&engine_bundle::host(), "linux-x86"),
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
    let mut f = Fixture::native();
    for name in MODELS {
        fs::rename(f.src.join("osdi").join(name), f.src.join(name)).unwrap();
    }
    let target = engine_bundle::host();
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
            &target,
            "--verify-reproducible",
        ])
        .output()
        .unwrap();
    assert!(build.status.success(), "{build:?}");
    f.archive = dist.join(format!("zams-osdi-bundle-v0.14.0-{target}.tar.gz"));
    let receipt = fs::read_to_string(f.archive.with_extension("gz.sha256")).unwrap();
    let digest = receipt.split_whitespace().next().unwrap();
    assert_eq!(digest, sha256_file(&f.archive).unwrap());
    let install = || {
        f.cli(&["pdk", "install"])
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
    let mut bytes = fs::read(f.src.join("psp103.osdi")).unwrap();
    bytes[0] ^= 1;
    fs::write(&alias, bytes).unwrap();
    let result = install();
    assert!(result.status.success(), "{result:?}");
    assert_eq!(current_bundle_dir(&f.dest).unwrap(), root);
    assert_eq!(
        sha256_file(&alias).unwrap(),
        sha256_file(&f.src.join("psp103.osdi")).unwrap()
    );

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
    assert!(f.dest.join(".install.lock").is_file());
    assert_eq!(fs::read_dir(&f.dest).unwrap().count(), 3);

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
    assert_eq!(run_install(&f.install_args(&digest)), ExitCode::from(3));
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
    let f = Fixture::native();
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
    success(f.cli(&["pdk", "install"]).args(args));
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

impl Fixture {
    fn cli(&self, args: &[&str]) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.root)
            .env("HOME", &self.root)
            .env_remove("ZAMS_OSDI_DIR")
            .env_remove("ZAMS_CACHE_DIR")
            .env_remove("ZAMS_OPENVAF_BIN")
            .env_remove("ZAMS_SKY130_MODELS")
            .env_remove("XDG_DATA_HOME")
            .env_remove("XDG_CACHE_HOME")
            .env_remove("XDG_CONFIG_HOME")
            .args(args);
        cmd
    }

    fn archive_command(&self, digest: &str) -> Command {
        self.cli(&[
            "pdk",
            "install",
            "--from-archive",
            self.archive.to_str().unwrap(),
            "--sha256",
            digest,
        ])
    }

    #[cfg(unix)]
    fn mock_bsim(&self) -> PathBuf {
        let file = self.src.join("osdi/bsim4_ecl.osdi");
        success(
            Command::new("cc")
                .current_dir(env!("CARGO_MANIFEST_DIR"))
                .args([
                    "-shared",
                    "-fPIC",
                    "-I../zams-osdi/tests/osdi_mock",
                    "-DMODEL_NAME=\"bsim4_ecl\"",
                    "tests/pdk/router_model.c",
                    "-o",
                ])
                .arg(&file),
        );
        self.write_manifest();
        file
    }
}

fn success(command: &mut Command) -> String {
    let result = command.output().unwrap();
    assert!(result.status.success(), "{command:?}: {result:?}");
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn cold_home_discovers_archive_and_ignores_relative_xdg_homes() {
    let f = Fixture::native();
    let digest = f.pack();
    let root = f.root.join(".local/share").join("zams/osdi");
    let bundle = root.join(&digest);
    success(f.archive_command(&digest).env("XDG_DATA_HOME", "relative"));
    assert_eq!(current_bundle_dir(&root).unwrap(), bundle);
    let doctor = ["pdk", "doctor", "--format", "json"];
    for selected in [None, Some(root), Some(bundle.join("osdi"))] {
        let mut cmd = f.cli(&doctor);
        if let Some(path) = selected {
            cmd.env("ZAMS_OSDI_DIR", path);
        }
        let report = success(
            cmd.env("XDG_CACHE_HOME", "relative")
                .env("XDG_DATA_HOME", "relative"),
        );
        assert!(
            report.contains(r#""bsim4-ecl":{"descriptor":"bsim4_ecl","installed":true"#),
            "{report}"
        );
        assert!(report.contains(r#""sg13g2":{"descriptor":"PSP103VA","installed":false,"status":"engine installed, model cards missing"#), "{report}");
        for path in [
            f.root.join(".cache").join("zams/osdi").join("pdk"),
            bundle.join("osdi").join("bsim4_ecl.osdi"),
            bundle.join("osdi").join("psp103.osdi"),
        ] {
            assert!(
                report.contains(&zams_cli::quote_json(&path.to_string_lossy())),
                "{report}"
            );
        }
    }
    assert!(!f.root.join("relative").exists());
}

#[test]
fn relative_zams_overrides_fail_before_publication() {
    let f = Fixture::new();
    let digest = f.pack();
    for name in ["ZAMS_OSDI_DIR", "ZAMS_CACHE_DIR", "ZAMS_OPENVAF_BIN"] {
        for mut command in [
            f.archive_command(&digest),
            f.cli(&["pdk", "doctor"]),
            f.cli(&["pdk", "compile", "load.vams"]),
            f.cli(&["op", "--netlist", "dut.sp"]),
            f.cli(&["pdk", "install", "gf180mcu", "--from", "."]),
        ] {
            let result = command.env(name, "relative").output().unwrap();
            assert!(!result.status.success(), "{result:?}");
            assert!(
                String::from_utf8_lossy(&result.stderr)
                    .contains(&format!("{name} must be an absolute path")),
                "{result:?}"
            );
        }
    }
    assert!(!f.root.join("relative").exists());
    assert!(!f.root.join(".local").exists());
}

#[test]
fn reinstall_repairs_empty_malformed_and_dangling_pointers() {
    let f = Fixture::native();
    let digest = f.pack();
    let root = f.root.join(".local/share").join("zams/osdi");
    fs::create_dir_all(&root).unwrap();
    for old in [&b""[..], b"invalid", &[0xff], &[b'a'; 64]] {
        fs::write(root.join("current"), old).unwrap();
        assert!(current_bundle_dir(&root).is_err());
        success(&mut f.archive_command(&digest));
        assert_eq!(current_bundle_dir(&root).unwrap(), root.join(&digest));
    }
}

#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;

#[cfg(unix)]
#[test]
fn cold_archive_binds_native_engine_and_selects_generation_compiler() {
    let f = Fixture::native();
    let file = f.mock_bsim();
    let digest = f.pack();
    success(&mut f.archive_command(&digest));
    let bundle = f.root.join(".local/share/zams/osdi").join(digest);
    fs::write(
        f.root.join("dut.sp"),
        "test\n.model foo nmos level=54\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.op\n.end\n",
    )
    .unwrap();
    let dc = ["dc", "--netlist", "dut.sp", "--probe", "v(out)"];
    let reference = success(f.cli(&dc).arg("--osdi").arg(&file));
    assert_eq!(success(&mut f.cli(&dc)), reference);
    assert_eq!(
        success(f.cli(&dc).env("ZAMS_OSDI_DIR", file.parent().unwrap())),
        reference
    );
    // Release model archives contain no compiler. Supply a stand-in at the
    // resolved tool location and verify both discovery and XDG fallback.
    fs::create_dir(bundle.join("bin")).unwrap();
    executable::write(
        &bundle.join("bin/openvaf-r"),
        "#!/bin/sh\necho compiled > model.osdi\n",
    )
    .unwrap();
    fs::write(f.root.join("load.vams"), "module load(inout electrical a, inout electrical b); analog begin I(a,b) <+ 1e-3 * V(a,b); end endmodule").unwrap();
    let result = success(
        f.cli(&["pdk", "compile", "load.vams"])
            .env("XDG_CACHE_HOME", "rel"),
    );
    assert!(Path::new(result.trim()).starts_with(
        zams_api::clean_canonicalize(&f.root)
            .unwrap()
            .join(".cache/zams/osdi")
    ));
    fs::write(bundle.join("osdi/bsim4_ecl.osdi"), b"changed").unwrap();
    let bad = f.cli(&dc).output().unwrap();
    assert!(
        !bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("SHA-256"),
        "{bad:?}"
    );
}

#[cfg(unix)]
#[test]
fn installing_cards_does_not_pin_an_obsolete_archive_engine() {
    let f = Fixture::native();
    f.mock_bsim();
    let first = f.pack();
    success(&mut f.archive_command(&first));
    let cards = f.root.join("cards");
    fs::create_dir(&cards).unwrap();
    fs::write(
        cards.join("sm141064.ngspice"),
        ".lib typical\n.endl typical\n",
    )
    .unwrap();
    success(f.cli(&["pdk", "install", "gf180mcu", "--from"]).arg(cards));
    // Switch to the batch-enabled fixture with the same descriptor. Editing
    // an already signed Mach-O image would invalidate its signature.
    engine_bundle::populate(&f.src.join("osdi"));
    let engine = f.src.join("osdi/bsim4_ecl.osdi");
    f.write_manifest();
    let second = f.pack();
    success(&mut f.archive_command(&second));
    let report = success(&mut f.cli(&["pdk", "doctor", "--format", "json"]));
    assert!(
        report.contains(r#""gf180mcu":{"descriptor":"bsim4_ecl","installed":true"#),
        "{report}"
    );
    assert!(report.contains(&sha256_file(&engine).unwrap()), "{report}");
    assert!(!report.contains(&first), "{report}");
}

#[cfg(unix)]
#[test]
fn gf180_engine_reinstall_keeps_cards_and_reports_composite_readiness() {
    let f = Fixture::new();
    let engine = f.mock_bsim();
    fs::write(
        engine.with_added_extension("sha256"),
        sha256_file(&engine).unwrap(),
    )
    .unwrap();
    let install = |from: &Path| success(f.cli(&["pdk", "install", "gf180mcu", "--from"]).arg(from));
    let doctor = || success(&mut f.cli(&["pdk", "doctor"]));
    install(&f.src);
    assert!(doctor().contains("gf180mcu (bsim4_ecl) engine installed, model cards missing"));
    let cards = f.root.join("cards");
    fs::create_dir(&cards).unwrap();
    fs::write(
        cards.join("sm141064.ngspice"),
        ".lib typical\n.model foo nmos level=54\n.endl typical\n",
    )
    .unwrap();
    install(&cards);
    let receipt = f.root.join(".cache/zams/osdi/pdk/gf180mcu");
    let complete = fs::read_to_string(&receipt).unwrap();
    assert!(!complete.contains(" -"));
    install(&f.src);
    assert_eq!(fs::read_to_string(receipt).unwrap(), complete);
    assert!(doctor().contains("gf180mcu (bsim4_ecl) installed"));
}

#[test]
fn sky130_stages_foundry_globals_and_only_available_cells() {
    let f = Fixture::new();
    let models = f.src.join("models");
    let stage = f.root.join("stage");
    fs::create_dir_all(models.join("parameters")).unwrap();
    fs::write(models.join("parameters/lod.spice"), "* LOD\n").unwrap();
    let globals = ".option scale=1.0u\n.param\n+ offset=1e-9\n";
    fs::write(
        models.join("all.spice"),
        format!("{globals}.include \"parameters/lod.spice\"\n"),
    )
    .unwrap();
    let mut lines = String::new();
    for cell in [
        "nfet_01v8",
        "pfet_01v8",
        "nfet_01v8_lvt",
        "pfet_01v8_hvt",
        "nfet_g5v0d10v5",
        "npn_05v5",
        "pnp_05v5",
        "res_high_po",
        "cap_mim_m3",
    ] {
        let dir = f.src.join("cells").join(cell);
        fs::create_dir_all(&dir).unwrap();
        let prefix = format!("sky130_fd_pr__{cell}__");
        for suffix in ["tt.corner", "tt.pm3", "mismatch.corner"] {
            fs::write(dir.join(format!("{prefix}{suffix}.spice")), "* model\n").unwrap();
        }
        lines += &format!(".include \"../cells/{cell}/{prefix}tt.corner.spice\"\n");
    }
    fs::write(
        models.join("sky130.lib.spice"),
        format!(".lib tt\n{lines}.INCLUDE 'all.spice' ; globals\n.endl tt\n"),
    )
    .unwrap();
    let object = stage.join("object/bsim4_ecl.osdi");
    fs::create_dir_all(object.parent().unwrap()).unwrap();
    fs::write(&object, b"offline").unwrap();
    fs::write(
        object.with_added_extension("sha256"),
        sha256_file(&object).unwrap(),
    )
    .unwrap();
    let python = if cfg!(windows) { "python" } else { "python3" };
    success(
        Command::new(python)
            .args(["-I", "-c", include_str!("../pdk/stage.py")])
            .arg(&f.src)
            .arg(f.root.join("cache"))
            .arg(&stage)
            .args(["sky130", "bsim4_ecl.osdi", "."]),
    );
    assert!(stage.join("cards/models/parameters/lod.spice").is_file());
    assert_eq!(
        fs::read(stage.join("cards/models/all.spice")).unwrap(),
        fs::read(models.join("all.spice")).unwrap()
    );
    let index = fs::read_to_string(stage.join("cards/models/sky130.lib.spice"))
        .unwrap()
        .replace("\r\n", "\n");
    assert_eq!(
        index,
        format!(".lib tt\n{lines}.INCLUDE 'all.spice' ; globals\n.endl tt\n")
    );
}

#[test]
fn unsigned_v1_with_optional_vbic_and_no_license_passes_doctor() {
    let f = Fixture::native();
    let vbic = zams_cli::pdk_install::Engine::Vbic;
    let built = f.root.join(vbic.filename());
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/pdk/router_model.c"),
        &built,
        &[&format!(r#"-DMODEL_NAME="{}""#, vbic.descriptor())],
    );
    fs::copy(&built, f.src.join("osdi").join(vbic.filename())).unwrap();
    let entries = MODELS
        .into_iter()
        .chain([vbic.filename()])
        .map(|model| {
            let digest = sha256_file(&f.src.join("osdi").join(model)).unwrap();
            format!(r#"{{"path":"osdi/{model}","sha256":"{digest}"}}"#)
        })
        .collect::<Vec<_>>();
    fs::write(
        f.src.join("manifest.json"),
        format!(
            r#"{{"schema":"zams.osdi-bundle/1","target":"{}","entries":[{}]}}"#,
            engine_bundle::host(),
            entries.join(",")
        ),
    )
    .unwrap();
    let digest = f.pack();
    success(f.archive_command(&digest).arg("--dest").arg(&f.dest));
    let report = success(
        f.cli(&["pdk", "doctor", "--format", "json", "--dest"])
            .arg(&f.dest),
    );
    assert!(report.contains(vbic.filename()), "{report}");
}

#[test]
fn signed_metadata_policy_rejects_spice_in_text() {
    let f = Fixture::new();
    let src = fs::read_to_string(f.src.join("manifest.json")).unwrap();
    for (name, text) in [
        ("NOTICE", "text\n  .MoDel secret nmos"),
        ("LICENSE", "\u{feff}.LIB foundry"),
        ("NOTICE", "text\x1c.model x"),
        ("LICENSE", "text\x1f.lib tt"),
        ("NOTICE", "text\u{200b}.model x"),
        ("LICENSE", "text\u{200b}.lib tt"),
    ] {
        let path = f.src.join(name);
        fs::write(&path, text).unwrap();
        let digest = sha256_file(&path).unwrap();
        let entry =
            format!(r#"{{"name":"{name}","license":"LicenseRef-Bundle","sha256":"{digest}"}}"#);
        fs::write(
            f.src.join("manifest.json"),
            src.replace("]}", &format!(",{entry}]}}")),
        )
        .unwrap();
        let err = f.failure(&f.pack());
        assert!(err.contains("OSDI_LICENSE") && err.contains(name), "{err}");
        fs::remove_file(path).unwrap();
    }
}

#[test]
#[cfg(unix)]
fn signed_install_reverifies_offline_cache() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::native();
    let version = concat!("v", include_str!("../../../VERSION"));
    let filename = format!(
        "zams-osdi-bundle-{version}-{}.tar.gz",
        engine_bundle::host()
    );
    let json = fs::read_to_string(f.src.join("manifest.json")).unwrap();
    let mut json = json.replacen('{', &format!(r#"{{"version":"{version}","#), 1);
    for name in ["NOTICE", "LICENSE"] {
        let path = f.src.join(name);
        fs::write(&path, "fixture terms").unwrap();
        let digest = sha256_file(&path).unwrap();
        let entry =
            format!(r#"{{"name":"{name}","license":"LicenseRef-Bundle","sha256":"{digest}"}}"#);
        json = json.replace("]}", &format!(",{entry}]}}"));
    }
    fs::write(f.root.join("sig"), "detached").unwrap();
    // Model only the status protocol here. The substitution suite separately
    // exercises real detached signatures through the system gpgv.
    let verifier = f.root.join("gpgv");
    let pin = include_str!("../../../scripts/osdi-release.fingerprint").trim();
    fs::write(&verifier,format!("#!/bin/sh\ntest -s release.gpg && test \"$(cat sig)\" = detached || exit 1\necho '[GNUPG:] VALIDSIG {pin} 2026-01-01'\n")).unwrap();
    fs::set_permissions(&verifier, fs::Permissions::from_mode(0o755)).unwrap();
    let mut paths = vec![f.root.clone()];
    paths.extend(env::split_paths(&env::var_os("PATH").unwrap()));
    let run = |args: &[&str]| {
        f.cli(&[
            "pdk",
            "install",
            "--cache-dir",
            "cache",
            "--dest",
            "install",
        ])
        .env("PATH", env::join_paths(&paths).unwrap())
        .args(args)
        .output()
        .unwrap()
    };
    let install = |manifest: &str| {
        fs::write(f.src.join("manifest.json"), manifest).unwrap();
        let digest = f.pack();
        fs::rename(&f.archive, f.root.join(&filename)).unwrap();
        fs::write(f.root.join("sums"), format!("{digest}  {filename}\n")).unwrap();
        (
            digest,
            run(&[
                "--from-archive",
                &filename,
                "--sums",
                "sums",
                "--sig",
                "sig",
            ]),
        )
    };
    for bad in [
        json.replacen(r#","license":"ECL-2.0""#, "", 1),
        json.replace("ECL-2.0", "GPL-3.0-only"),
        json.replace("ECL-2.0", "LicenseRef-Unknown"),
        json.replace("LicenseRef-Si2-CMC", "LicenseRef-BSIM3v3"),
    ] {
        let (_, out) = install(&bad);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("OSDI_LICENSE"),
            "{out:?}"
        );
        assert!(!f.root.join("install/current").exists());
    }
    let (digest, out) = install(&json);
    assert!(out.status.success(), "{out:?}");
    for file in [filename.as_str(), "sums", "sig"] {
        fs::remove_file(f.root.join(file)).unwrap();
    }
    let out = run(&["--offline"]);
    assert!(out.status.success(), "{out:?}");
    fs::write(
        f.root.join(format!("cache/archives/{filename}.sig")),
        "damaged",
    )
    .unwrap();
    let out = run(&["--offline"]);
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("gpgv failed"),
        "{out:?}"
    );
    assert_eq!(
        current_bundle_dir(&f.root.join("install")).unwrap(),
        f.root.join("install").join(digest)
    );
}
