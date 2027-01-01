//! Host-independent path contracts and native, compiler-free archive consumption.
#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[path = "support/engine_bundle.rs"]
mod engine_bundle;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

use cold_cli::Bench;
use std::{fs, path::Path, process::Command};
use zams_cli::{
    env_compat::executable_path,
    pdk_install::{
        current_bundle_dir, install_bundle_from_archive, sha256_file, OsdiBundleManifest,
    },
    quote_json,
};

const PYTHON: &str = if cfg!(windows) { "python" } else { "python3" };
const MAC: &str = "aarch64-apple-darwin";
const STORE: &str = "PDK store";

fn manifest(path: &str) -> String {
    let digest = "0".repeat(64);
    let license = engine_bundle::license("bsim4_ecl.osdi");
    format!(
        r#"{{"schema":"zams.osdi-bundle/1","target":"{MAC}","entries":[
        {{"path":{},"license":"{license}","sha256":"{digest}"}},
        {{"name":"psp103.osdi","license":"LicenseRef-Si2-CMC","sha256":"{digest}"}},
        {{"name":"bsim3v3.osdi","license":"LicenseRef-BSIM3v3","sha256":"{digest}"}}]}}"#,
        quote_json(path)
    )
}

#[test]
fn traversal_is_rejected_in_manifest_and_real_tar_listings_on_every_host() {
    let good = manifest("models/bsim4_ecl.osdi");
    assert_eq!(OsdiBundleManifest::parse(&good).unwrap().target, MAC);
    assert!(OsdiBundleManifest::parse(&manifest("dir\0/bsim4_ecl.osdi")).is_err());
    let b = Bench::new();
    let names = [
        "../escape",
        "a/../escape",
        r"..\escape",
        r"a\..\escape",
        r"a/..\escape",
        r"C:\escape",
        "C:/escape",
        "D:escape",
        r"\\server\share\escape",
        "//server/share/escape",
        r"\escape",
        "/escape",
    ];
    // TarInfo preserves the supplied spelling even when the host filesystem cannot.
    let output = Command::new(PYTHON)
        .current_dir(&b.0)
        .args([
            "-I",
            "-c",
            r#"
import sys, tarfile
for i, name in enumerate(sys.argv[1:]):
    with tarfile.open(str(i), 'w:gz') as archive:
        archive.addfile(tarfile.TarInfo('manifest.json'))
        archive.addfile(tarfile.TarInfo(name))
"#,
        ])
        .args(names)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let dest = b.0.join(STORE);
    for (i, name) in names.iter().enumerate() {
        let json = manifest(&format!("{name}/bsim4_ecl.osdi"));
        assert!(OsdiBundleManifest::parse(&json).is_err(), "{name}");
        let archive = b.0.join(i.to_string());
        let err = install_bundle_from_archive(&archive, &sha256_file(&archive).unwrap(), &dest)
            .unwrap_err()
            .to_string();
        assert!(err.contains("relative bundle path"), "{name}: {err}");
        assert_eq!(fs::read_dir(&dest).unwrap().count(), 0);
    }
}

#[test]
fn install_errors_identify_the_unwritable_path() {
    let b = Bench::new();
    let blocked = b.0.join("not a directory");
    fs::write(&blocked, "untouched").unwrap();
    let dest = blocked.join(STORE);
    let error = b.error(&[
        "pdk",
        "install",
        "--from-archive",
        "missing",
        "--sha256",
        &"0".repeat(64),
        "--dest",
        dest.to_str().unwrap(),
    ]);
    assert!(error.contains(dest.to_str().unwrap()), "{error}");
    assert_eq!(fs::read_to_string(&blocked).unwrap(), "untouched");

    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&blocked, fs::Permissions::from_mode(0o000)).unwrap();
        // Privileged test processes can still read mode 000.
        if fs::File::open(&blocked).is_err() {
            let error = sha256_file(&blocked).unwrap_err().to_string();
            assert!(error.contains(blocked.to_str().unwrap()), "{error}");
        }
    }
}

fn install(b: &Bench, version: &str) -> String {
    let target = engine_bundle::host();
    let packager =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../scripts/build_osdi_archive.py");
    let output = Command::new(PYTHON)
        .current_dir(&b.0)
        .arg(packager)
        .args([
            "--input-dir",
            "model files",
            "--target",
            &target,
            "--version",
            version,
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let receipt = String::from_utf8(output.stdout).unwrap();
    let (digest, name) = receipt.trim().split_once("  ").unwrap();
    b.ok(&[
        "pdk",
        "install",
        "--from-archive",
        &format!("dist/{name}"),
        "--sha256",
        digest,
        "--dest",
        STORE,
    ]);
    digest.into()
}

#[test]
fn regular_pointers_switch_repair_and_roll_back_without_links() {
    let b = Bench::new();
    let models = b.0.join("model files");
    fs::create_dir(&models).unwrap();
    engine_bundle::populate(&models);
    for name in ["NOTICE", "LICENSE"] {
        fs::write(models.join(name), "fixture").unwrap();
    }
    let root = b.0.join(STORE);
    let first = install(&b, "v1.0.0");
    let pinned = current_bundle_dir(&root).unwrap();
    let second = install(&b, "v2.0.0");
    let check = |current: &str, previous: &str| {
        for (name, value) in [("current", current), ("previous", previous)] {
            let path = root.join(name);
            assert!(fs::symlink_metadata(&path).unwrap().is_file());
            assert_eq!(fs::read_to_string(path).unwrap(), value);
        }
        assert_eq!(current_bundle_dir(&root).unwrap(), root.join(current));
        let report = b.ok(&["pdk", "doctor", "--dest", STORE, "--json"]);
        assert!(
            report.contains(current) && report.contains("bsim4_ecl.osdi"),
            "{report}"
        );
    };
    check(&second, &first);
    assert_eq!(pinned, root.join(&first));
    assert!(pinned.join("osdi/psp103.osdi").is_file());
    let damaged = root.join(&second).join("osdi/psp103.osdi");
    fs::write(&damaged, "corrupt").unwrap();
    b.ok(&[
        "pdk",
        "install",
        "--offline",
        "--sha256",
        &second,
        "--dest",
        STORE,
    ]);
    assert_eq!(
        fs::read(damaged).unwrap(),
        fs::read(models.join("psp103.osdi")).unwrap()
    );
    check(&second, &first);
    assert!(!fs::read_dir(&root).unwrap().any(|entry| {
        entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with(".zams-")
    }));
    b.ok(&["pdk", "rollback", "--dest", STORE]);
    check(&first, &second);
    assert_eq!(
        executable_path("openvaf-r"),
        Path::new(if cfg!(windows) {
            "openvaf-r.exe"
        } else {
            "openvaf-r"
        })
    );
    assert_eq!(executable_path("psp103.osdi"), Path::new("psp103.osdi"));
}

#[test]
fn quoted_nested_deck_inputs_and_rc_operands_preserve_spaces() {
    let b = Bench::new();
    let dir = b.0.join("model kit");
    for sub in ["lib dir", "data dir"] {
        fs::create_dir_all(dir.join(sub)).unwrap();
    }
    b.deck(
        r#".include "model kit\main file.inc"
.op"#,
    );
    fs::write(
        dir.join("main file.inc"),
        r#".lib 'lib dir\corner fast.lib' TT
V1 in 0 PWL(FILE="data dir\my wave.txt")
"#,
    )
    .unwrap();
    fs::write(
        dir.join("lib dir/corner fast.lib"),
        ".lib tt\nR1 in out 1k\nR2 out 0 1k\n.endl tt\n",
    )
    .unwrap();
    fs::write(dir.join("data dir/my wave.txt"), "0 2\r\n1 2\r\n").unwrap();
    let dc = ["dc", "--netlist", "case.sp", "--probe", "v(out)"];
    assert_eq!(b.ok(&dc).lines().last(), Some("1"));
    for (ext, data) in [
        (
            "dspf",
            "*|DSPF 1.0\n.SUBCKT mesh out 0\nR3 out 0 1k\n.ENDS\n",
        ),
        (
            "spef",
            "*SPEF \"IEEE 1481-1998\"\n*R_UNIT 1 OHM\n*D_NET out 0\n*RES\n1 out 0 1000\n*END\n",
        ),
    ] {
        fs::write(dir.join(format!("my file.{ext}")), data).unwrap();
        let name = format!(r"model kit\my file.{ext}");
        let report = b.ok(&["rc", "--netlist", &name]);
        assert!(report.contains("resistors=1"), "{report}");
        let result = b.ok(&[&dc[..], &["--parasitics", &name]].concat());
        let volts: f64 = result.lines().last().unwrap().parse().unwrap();
        assert!((volts - 2.0 / 3.0).abs() < 1e-12);
    }
    #[cfg(unix)]
    {
        // With both spellings present the literal POSIX filename must win.
        fs::write(b.0.join(r"model kit\main file.inc"), "V1 out 0 3\n").unwrap();
        assert_eq!(b.ok(&dc).lines().last(), Some("3"));
    }
}

#[test]
fn workflows_gate_native_tests_and_checksum_the_four_release_targets() {
    let workflows = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.github/workflows");
    for (file, job) in [("ci.yml", "tier1-macos"), ("public-ci.yml", "test-macos")] {
        let path = workflows.join(file);
        // The public export omits the private dispatch workflow.
        if file == "ci.yml" && !path.exists() {
            continue;
        }
        let ci = fs::read_to_string(path).unwrap();
        let (jobs, gate) = ci.split_once("\n  ci-gate:").unwrap();
        let mac = jobs
            .split_once(&format!("\n  {job}:\n"))
            .unwrap()
            .1
            .split("\n\n")
            .next()
            .unwrap();
        for marker in [
            "runs-on: macos-15",
            MAC,
            "cargo build",
            "cargo test",
            "--test v020_cross_os_paths",
            "shasum -a 256",
        ] {
            assert!(mac.contains(marker), "{file}: {marker}");
        }
        if file == "public-ci.yml" {
            assert!(mac.contains("scripts/archive_smoke.py --zams target/debug/zams"));
        } else {
            for marker in ["--version", "zams demo", "pdk doctor --json"] {
                assert!(mac.contains(marker), "{file}: {marker}");
            }
        }
        assert!(gate.contains(&format!("needs.{job}.result")));
    }
    let release = fs::read_to_string(workflows.join("release.yml")).unwrap();
    let (build, rest) = release.split_once("\n  verify:\n").unwrap();
    let (verify, publish) = rest.split_once("\n  publish:\n").unwrap();
    let (_, checks) = verify.split_once("      - &verify-archives\n").unwrap();
    for target in [
        "linux-x86_64.tar.gz",
        "linux-aarch64.tar.gz",
        "windows-x86_64.zip",
        "macos-aarch64.tar.gz",
    ] {
        assert!(
            checks.contains(&format!(r#""zams-$RELEASE_TAG-{target}""#)),
            "{target}"
        );
        assert_eq!(
            checks.contains(&format!(r#""zams-cosim-runners-$RELEASE_TAG-{target}""#)),
            target != "macos-aarch64.tar.gz",
            "{target}"
        );
    }
    for marker in [
        MAC,
        "runner: macos-15",
        "shasum -a 256",
        "scripts/archive_smoke.py --zams",
        "--expected-sha \"$GITHUB_SHA\"",
        "--digest-target \"$TARGET_OS-$ARCH\"",
        "name: cross-os-digest-${{ matrix.platform.os }}-${{ matrix.platform.arch }}",
    ] {
        assert!(build.contains(marker), "{marker}");
    }
    assert!(verify.contains("pattern: cross-os-digest-*"));
    assert!(checks.contains("sha256sum --check --strict SHA256SUMS"));
    let windows = fs::read_to_string(workflows.join("windows-full.yml")).unwrap();
    let (_, gate) = windows.split_once("\n  windows-full-gate:\n").unwrap();
    assert!(gate.contains("needs: [prior-run, test-windows]"));
    assert!(gate.contains("if: always()"));
    for job in ["prior-run", "test-windows"] {
        assert!(gate.contains(&format!("needs.{job}.result")));
    }
    assert!(verify.contains("- *require-ci"));
    assert!(build.contains("python3 scripts/verify_release_ci.py"));
    let ci = fs::read_to_string(workflows.join("../../scripts/verify_release_ci.py")).unwrap();
    assert!(ci.contains("\"windows-full-gate\""));
    let (before_upload, _) = publish.split_once("gh release create").unwrap();
    assert!(before_upload.contains("      - *download-archives\n      - *verify-archives\n"));
    let archive = fs::read_to_string(workflows.join("osdi-archive.yml")).unwrap();
    let (_, mac) = archive.split_once("\n  archive-macos:").unwrap();
    for marker in [
        "inputs.run_macos",
        "macos-15",
        MAC,
        "lipo -archs",
        "*package",
        "*verify-archive",
    ] {
        assert!(mac.contains(marker), "{marker}");
    }

    // Parse the actual YAML and expanded anchors when PyYAML is installed.
    let validate = r#"
import pathlib
try:
    import yaml
except ModuleNotFoundError:
    raise SystemExit(0)
jobs = {p.stem: yaml.safe_load(p.read_text(encoding="utf-8"))["jobs"] for p in pathlib.Path(".").glob("*.yml")}
windows = jobs["windows-full"]
assert set(windows["windows-full-gate"]["needs"]) == set(windows) - {"windows-full-gate"}
release = jobs["release"]
matrix = release["build"]["strategy"]["matrix"]
platforms = release["package-cosim-runners"]["strategy"]["matrix"]["platform"]
mac = {"os": "macos", "arch": "aarch64", "runner": "macos-15"}
assert matrix["package"] == ["cli", "cosim-veryl", "cosim-celox", "cosim-xezim"]
assert matrix["exclude"] == [{"package": "cosim-xezim", "platform": platforms[2]}]
assert matrix["include"] == [{"package": "cli", "platform": mac}]
assert platforms == [
    {"os": "linux", "arch": "x86_64", "runner": "ubuntu-24.04"},
    {"os": "linux", "arch": "aarch64", "runner": "ubuntu-24.04-arm"},
    {"os": "windows", "arch": "x86_64", "runner": "windows-latest"},
]
assert platforms == [{k: p[k] for k in ("os", "arch", "runner")} for p in matrix["platform"]]
assert release["package-cosim-runners"]["steps"][-2]["run"] == next(
    s["run"] for s in release["build"]["steps"] if s.get("name") == "Checksum the tested archive"
)
archive = jobs["osdi-archive"]
assert {x["arch"] for x in archive["archive"]["strategy"]["matrix"]["include"]} == {"x86_64", "aarch64"}
mac = archive["archive-macos"]
assert "inputs.run_macos" in mac["if"] and mac["runs-on"] == "macos-15"
assert mac["env"]["TARGET"] == "aarch64-apple-darwin"
steps = "\n".join(step.get("run", "") for step in mac["steps"])
for check in ("lipo -archs", "--verify-reproducible", "shasum -a 256", "--check-bundle", "manifest.json"):
    assert check in steps, check
"#;
    let out = Command::new(PYTHON)
        .current_dir(workflows)
        .args(["-c", validate])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
}
