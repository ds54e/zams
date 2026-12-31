//! Exercise PDK discovery and publication in private XDG roots.
#![forbid(unsafe_code)]

#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "support/engine_bundle.rs"]
mod engine_bundle;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;

use cold_cli::Bench;
use std::{fs, path::Path, process::Command};
use zams_cli::{
    cosim_config::reader::Json,
    pdk_install::{sha256_file, Engine, Kit, OsdiBundleManifest},
    quote_json,
};

const CACHE: &str = "cache/zams/osdi/pdk";
const STORE: &str = "PDK 回路";
const DOCTOR: &[&str] = &["pdk", "doctor", "--json"];
const FLAT: &[&str] = &["pdk", "install", "bsim4-ecl", "--from", "flat"];

fn flat(b: &Bench) -> String {
    let dir = b.0.join("flat");
    fs::create_dir(&dir).unwrap();
    engine_bundle::populate(&dir);
    for engine in [Engine::Psp103, Engine::Bsim4] {
        let path = dir.join(engine.filename());
        let hash = sha256_file(&path).unwrap();
        fs::write(path.with_added_extension("sha256"), format!("{hash}\r\n")).unwrap();
    }
    sha256_file(&dir.join(Engine::Bsim4.filename())).unwrap()
}

fn pack(dir: &Path, manifest: &str) -> String {
    fs::write(dir.join("manifest.json"), manifest).unwrap();
    let tar = dir.parent().unwrap().join("kit.tar.gz");
    let out = Command::new("tar")
        .current_dir(dir)
        .env_remove("TAR_OPTIONS")
        .env("COPYFILE_DISABLE", "1")
        .arg("-czf")
        .arg(&tar)
        .arg(".")
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    sha256_file(&tar).unwrap()
}

fn host_archive(b: &Bench) -> String {
    let dir = b.0.join("host");
    fs::create_dir(&dir).unwrap();
    engine_bundle::populate(&dir);
    let entries = [Engine::Psp103, Engine::Bsim3, Engine::Bsim4]
        .map(|engine| {
            let name = engine.filename();
            let hash = sha256_file(&dir.join(name)).unwrap();
            format!(r#"{{"name":"{name}","sha256":"{hash}"}}"#)
        })
        .join(",");
    pack(
        &dir,
        &format!(
            r#"{{"schema":"zams.osdi-bundle/1","target":"{}","entries":[{entries}]}}"#,
            engine_bundle::host()
        ),
    )
}

fn archive_args(digest: &str) -> [&str; 8] {
    [
        "pdk",
        "install",
        "--from-archive",
        "kit.tar.gz",
        "--sha256",
        digest,
        "--dest",
        STORE,
    ]
}

fn card_manifest(entries: &str) -> String {
    format!(
        r#"{{"schema":"zams.osdi-bundle/2","target":"any","kit":"gf180mcu","index":"sm141064.ngspice","engines":["bsim4_ecl"],"entries":[{entries}]}}"#
    )
}

fn entry(path: &str, hash: &str) -> String {
    format!(r#"{{"path":{},"sha256":"{hash}"}}"#, quote_json(path))
}

// Preserve the wire order. Parsing directly into a map would sort it for us.
fn keys_in(report: &str, field: &str) -> Vec<String> {
    let mut keys = Vec::new();
    let mut reader = Json::new(report, "report");
    reader
        .object(|key, j| {
            if key == "summary" && field != key {
                j.object(|key, j| {
                    if key == field {
                        j.object(|key, j| {
                            keys.push(key.to_owned());
                            j.skip_value(8)
                        })
                    } else {
                        j.skip_value(16)
                    }
                })
            } else if key == field {
                j.object(|key, j| {
                    keys.push(key.to_owned());
                    j.skip_value(8)
                })
            } else {
                j.skip_value(16)
            }
        })
        .unwrap();
    assert!(reader.rest().is_empty() && !keys.is_empty());
    keys
}

#[test]
fn portable_manifest_requires_unambiguous_names_on_every_host() {
    let hash = "a".repeat(64);
    let index = entry(Kit::GF_INDEX, &hash);
    let manifest = card_manifest(&index);
    OsdiBundleManifest::parse(&manifest).unwrap();
    for bad in [
        format!("{manifest} null"),
        manifest.replace(r#""any""#, r#""any","target":"any""#),
        manifest.replace(r#""bsim4_ecl""#, r#""bsim4_ecl","bsim4_ecl.osdi""#),
        manifest.replace(&hash, "bad"),
        manifest.replacen(Kit::GF_INDEX, "../outside.lib", 1),
        card_manifest(&entry("wrong.lib", &hash)),
    ] {
        assert!(OsdiBundleManifest::parse(&bad).is_err(), "{bad}");
    }
    for file in [
        "SM141064.NGSPICE",
        "../out.lib",
        "/out.lib",
        "d/../out.lib",
        r"..\out.lib",
        r"\\server\out.lib",
        "C:/out.lib",
        "a:stream.lib",
        "x./out.lib",
        "part /out.lib",
        "dir//out.lib",
        "x\0.lib",
        "a?.lib",
        "Aux.lib",
        "cOn.txt/out.lib",
        "LPT9.lib",
        "com1 .sp",
        "NUL/out.lib",
    ] {
        let text = card_manifest(&format!("{index},{}", entry(file, &hash)));
        assert!(OsdiBundleManifest::parse(&text).is_err(), "{file}");
    }
    let valid = entry("models/COM10/level 1.lib", &hash);
    OsdiBundleManifest::parse(&card_manifest(&format!("{index},{valid}"))).unwrap();
}

#[test]
fn flat_manifest_checks_every_pin_even_with_a_good_sidecar() {
    let b = Bench::new();
    let hash = flat(&b);
    let path = b.0.join("flat/pdk_manifest.json");
    let pin = format!(r#"{{"file":"bsim4_ecl.osdi","sha256":"{hash}","descriptors":[]}}"#);
    let manifest = |rows: &str| format!(r#"{{"metadata":true,"osdi_libraries":[{rows}]}}"#);
    for bad in [
        "{".into(),
        format!("{} garbage", manifest(&pin)),
        manifest(&format!("{pin},{pin}")),
        manifest(&format!("{pin},{}", pin.replace("bsim4", "BSIM4"))),
        manifest(&format!("{pin},{}", pin.replace("bsim4", "../other"))),
        manifest(&format!("{pin},{}", pin.replace("bsim4", "C:other"))),
        manifest(&format!(r#"{pin},{{"file":"other.osdi"}}"#)),
        manifest(&format!(r#"{pin},{{"sha256":"{hash}"}}"#)),
        manifest(&format!(r#"{pin},{{"file":"foo","sha256":"x"}}"#)),
        manifest(&pin.replace(&hash, &"0".repeat(64))),
    ] {
        fs::write(&path, &bad).unwrap();
        let out = b.run(FLAT, false);
        assert_eq!(out.status.code(), Some(3), "{bad}: {out:?}");
        assert!(out.stdout.is_empty() && !b.0.join(CACHE).join("bsim4-ecl").exists());
    }
    fs::write(
        path,
        manifest(&pin.replace(&hash, &hash.to_ascii_uppercase())),
    )
    .unwrap();
    let result = b.ok(FLAT);
    assert_eq!(result, b.ok(FLAT));
    let osdi = b.0.join("flat/osdi");
    fs::create_dir(&osdi).unwrap();
    fs::write(osdi.join("bsim4_ecl.osdi"), "other").unwrap();
    assert!(b.error(FLAT).contains("ambiguous"));
    assert_eq!(sha256_file(Path::new(result.trim())).unwrap(), hash);
}

#[test]
fn bsim3_versions_fail_before_binding_and_default_only_once() {
    let b = Bench::new();
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_bsim.c");
    native::compile(&source, &b.0.join("bsim3v3.osdi"), &[]);
    let run = |assignment: &str, ok| {
        b.deck(&format!("Vd d 0 1\nM1 d d 0 0 nch\nM2 d d 0 0 pch\n\
                         .model nch nmos level=49 {assignment}\n.model pch pmos level=8 {assignment}\n.op"));
        b.run(&["op", "case.sp", "--osdi", "bsim3v3.osdi", "--json"], ok)
    };
    for version in [
        "3.0",
        "3.1",
        "3.4",
        "4.0",
        "abc",
        "3.2.4a",
        "3.2.1",
        "3.200",
        "3.3v",
        "3.3e0",
        "3.3.1",
        "\"3.30x\"",
        "\"3.3.0 \"",
        "vers",
        "'vers+0.1'",
        "{vers+0.1}",
    ] {
        let explicit = run(&format!("version={version}"), false);
        let discovery = b.run(&["op", "case.sp", "--json"], false);
        for out in [explicit, discovery] {
            assert_eq!(out.status.code(), Some(3), "{version}: {out:?}");
            let text = String::from_utf8(out.stdout).unwrap();
            let doc = json::parse(&text);
            let diagnostic = &doc["diagnostics"].array()[0];
            assert_eq!(diagnostic["code"].string(), "MODEL_UNAVAILABLE", "{text}");
            assert!(
                diagnostic["message"].string().contains("BSIM3 version"),
                "{text}"
            );
            if version.contains("vers") {
                assert!(
                    diagnostic["message"]
                        .string()
                        .contains("undefined parameter vers"),
                    "{text}"
                );
            }
        }
    }
    let missing = run("", true);
    let warnings = String::from_utf8(missing.stderr).unwrap();
    assert_eq!(
        warnings.matches("missing BSIM3 version").count(),
        1,
        "{warnings}"
    );
    let explicit = run("version=3.3.0", true);
    assert!(!String::from_utf8_lossy(&explicit.stderr).contains("missing BSIM3 version"));
    native::compile(
        &source,
        &b.0.join("bsim3v32.osdi"),
        &[r#"-DMODEL_NAME="bsim3v32""#],
    );
    b.deck("Vd d 0 1\nM1 d d 0 0 nch\n.model nch nmos level=49 version='3.2.4'\n.op");
    b.run(
        &["op", "case.sp", "--osdi", "bsim3v32.osdi", "--json"],
        true,
    );
}

#[test]
fn corner_declarations_are_distinct_from_references_and_preserve_good_receipts() {
    let b = Bench::new();
    flat(&b);
    for kit in [Kit::Sky130, Kit::Sg13, Kit::Gf180] {
        let install = ["pdk", "install", kit.name(), "--from", "flat"];
        let index = b.0.join("flat").join(kit.index().unwrap());
        fs::create_dir_all(index.parent().unwrap()).unwrap();
        fs::write(index.with_file_name("other.lib"), ".lib slow\n.endl").unwrap();
        let good =
            ".LIB 'Tt' $ comment\r\n.lib other.lib slow\r\n.param r=2k\r\n.ENDL different\r\n";
        fs::write(&index, good).unwrap();
        b.ok(&install);
        let receipt = b.0.join(CACHE).join(kit.name());
        let saved = fs::read(&receipt).unwrap();
        for (src, why) in [
            ("* .lib tt\n", "no supported"),
            (".lib other.lib slow\n", "no supported"),
            (".lib tt\n.endl\n.Lib \"TT\" ; second\n.endl", "duplicate"),
            (".lib tt//typical\n.endl;end\n.lib TT\n.endl", "duplicate"),
            (".lib tt\n.lib ss\n.endl\n.endl", "nested"),
            (".lib tt\n* missing end", "unclosed"),
            (".lib ''\n.endl", "invalid"),
            (".endl\n.lib tt\n.endl", "invalid"),
            (".lib tt\n.endl tt extra", "invalid"),
        ] {
            fs::write(&index, src).unwrap();
            let error = b.error(&install);
            assert!(error.contains(why), "{kit} {src:?}: {error}");
            assert_eq!(fs::read(&receipt).unwrap(), saved);
        }
    }
    b.deck(".lib sky130 TT\nV1 in 0 3\nR1 in out {r}\nR2 out 0 1k\n.dc V1 0 3 1");
    let run = |n| {
        b.ok(&[
            "dc",
            "--netlist",
            "case.sp",
            "--probe",
            "v(out)",
            "--threads",
            n,
        ])
    };
    let csv = run("1");
    assert_eq!(csv.lines().count(), 5);
    assert_eq!(csv.lines().last(), Some("3,1"));
    assert_eq!(csv, run("4"));
    b.deck(".lib sky130 missing\nV1 in 0 1\nR1 in 0 1k\n.op");
    assert!(b
        .error(&["case.sp"])
        .contains("missing .lib section missing"));
}

#[test]
fn pdk_cards_reject_nested_variable_references_before_publication() {
    let b = Bench::new();
    flat(&b);
    let root = b.0.join("flat");
    let nested = root.join("nested.inc");
    fs::write(
        root.join(Kit::GF_INDEX),
        ".lib tt\n.include nested.inc\n.endl",
    )
    .unwrap();
    fs::write(&nested, ".param value=1").unwrap();
    let install = ["pdk", "install", "gf180mcu", "--from", "flat"];
    b.ok(&install);
    let receipt = b.0.join(CACHE).join("gf180mcu");
    let saved = fs::read(&receipt).unwrap();
    for (card, path) in [
        (".lib $PDK_ROOT/x.lib tt", "$PDK_ROOT/x.lib"),
        (".lib\n+ ${PDK_ROOT}/x.lib tt", "${PDK_ROOT}/x.lib"),
        (".include $PDK/x.inc", "$PDK/x.inc"),
    ] {
        fs::write(&nested, format!("* nested\n{card}")).unwrap();
        let err = b.error(&install);
        assert!(
            err.contains(&format!("nested.inc:2: invalid PDK include {path}")),
            "{err}"
        );
        assert_eq!(fs::read(&receipt).unwrap(), saved);
    }
}

#[test]
fn card_archives_check_corners_and_contain_includes_before_publication() {
    let b = Bench::new();
    let host = host_archive(&b);
    b.ok(&archive_args(&host));
    let payload = b.0.join("cards");
    fs::create_dir(&payload).unwrap();
    let outside = b.0.join("outside.inc");
    fs::write(&outside, "unchanged").unwrap();
    let index = payload.join(Kit::GF_INDEX);
    let store = b.0.join(STORE);
    for (src, why) in [
        ("* empty", "no supported"),
        (".lib ss\n.endl\n.lib SS\n.endl", "duplicate"),
        (".lib tt\n.include ../outside.inc\n.endl", "escapes root"),
        (
            ".lib tt\n.include C:\\outside.inc\n.endl",
            "invalid PDK include",
        ),
        (
            ".lib tt\n.include missing.inc\n.endl",
            "missing PDK include",
        ),
        (".lib typical\n.endl", ""),
        (
            ".lib typical // process corner\r\n.param w=2u// width\r\n.endl\r\n",
            "",
        ),
    ] {
        fs::write(&index, src).unwrap();
        let hash = sha256_file(&index).unwrap();
        let archive = pack(&payload, &card_manifest(&entry(Kit::GF_INDEX, &hash)));
        let install = archive_args(&archive);
        let receipt = store.join("pdk/gf180mcu");
        if why.is_empty() {
            let cards = b.ok(&install);
            let installed = b.0.join(cards.trim()).join(Kit::GF_INDEX);
            assert_eq!(sha256_file(&installed).unwrap(), hash);
            assert_eq!(fs::read_to_string(installed).unwrap(), src);
            assert!(receipt.is_file());
            let mut profile = install.to_vec();
            profile.insert(2, "WaferSpace");
            let out = b.run(&profile, true);
            let notice = String::from_utf8_lossy(&out.stderr);
            assert!(
                notice.contains("generic gf180mcu archive for WaferSpace"),
                "{notice}"
            );
        } else {
            let error = b.error(&install);
            assert!(error.contains(why), "{error}");
            assert!(!receipt.exists());
            assert!(!b.0.join("cache/zams/osdi/archives").join(&archive).exists());
        }
        assert_eq!(fs::read_to_string(store.join("current")).unwrap(), host);
        assert_eq!(b.text("outside.inc"), "unchanged");
    }
}

#[test]
fn doctor_lists_unexpected_members_in_sorted_order_and_repair_keeps_them() {
    let b = Bench::new();
    let digest = host_archive(&b);
    let args = archive_args(&digest);
    b.ok(&args);
    let root = b.0.join(STORE).join(&digest);
    let doctor = [DOCTOR, &["--dest", STORE]].concat();
    let good = b.ok(&doctor);
    assert_eq!(good, b.ok(&doctor));
    assert_eq!(json::parse(&good)["status"].string(), "COMPLETED");
    assert_eq!(keys_in(&good, "pdks"), Kit::ALL.map(Kit::name));
    assert_eq!(
        keys_in(&good, "models"),
        ["bsim4_ecl.osdi", "psp103.osdi", "bsim3v3.osdi"]
    );
    let mut reports = Vec::new();
    for names in [["z.extra", "a.extra"], ["a.extra", "z.extra"]] {
        for name in names {
            fs::write(root.join(name), "keep").unwrap();
        }
        let out = b.run(&doctor, false);
        assert_eq!(out.status.code(), Some(3));
        let report = String::from_utf8(out.stdout).unwrap();
        let parsed = json::parse(&report);
        let error = parsed["summary"]["error"].string();
        assert!(error.find("a.extra").unwrap() < error.find("z.extra").unwrap());
        reports.push(report);
        assert!(b.error(&args).contains("unexpected file"));
        for name in names {
            let file = root.join(name);
            assert_eq!(fs::read_to_string(&file).unwrap(), "keep");
            fs::remove_file(file).unwrap();
        }
    }
    assert_eq!(reports[0], reports[1]);
    assert_eq!(good, b.ok(&doctor));
    assert!(!b.0.join(STORE).join("previous").exists());
}

#[test]
fn cold_home_discovery_is_read_only_and_explicit_roots_work_without_home() {
    let b = Bench::new();
    let blocked = b.0.join("blocked");
    fs::write(&blocked, "untouched").unwrap();
    for home in [Path::new(""), &blocked] {
        let run = |cmd: &[&str]| b.command(cmd).env("HOME", home).output().unwrap();
        let out = run(DOCTOR);
        assert!(out.status.success(), "{out:?}");
        assert_eq!(out.stdout, run(DOCTOR).stdout);
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(
            report["summary"]["error"].string(),
            "no OSDI engines installed"
        );
        assert_eq!(
            Path::new(report["summary"]["cache_dir"].string()),
            b.0.join(CACHE)
        );
        for cmd in [
            &["pdk", "rollback"][..],
            &["pdk", "install", "sky130", "--offline"],
            &["pdk", "inspect", "--osdi", "missing.osdi"],
        ] {
            let out = run(cmd);
            assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        }
        for dir in ["home", "data", "cache"] {
            assert_eq!(fs::read_dir(b.0.join(dir)).unwrap().count(), 0, "{dir}");
        }
    }
    let digest = host_archive(&b);
    let isolated = |cmd: &[&str], home: &Path| {
        let out = b
            .command(cmd)
            .env("HOME", home)
            .env_remove("XDG_DATA_HOME")
            .env_remove("XDG_CACHE_HOME")
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    for home in [Path::new("relative"), &blocked] {
        isolated(&archive_args(&digest), home);
        let report = isolated(&[DOCTOR, &["--dest", STORE]].concat(), home);
        assert_eq!(json::parse(&report)["status"].string(), "COMPLETED");
    }
    assert!(!b.0.join("relative").exists());
    assert_eq!(b.text("blocked"), "untouched");
}

#[test]
fn malformed_cache_records_fail_before_loading_and_reinstall_repairs_regular_files() {
    let b = Bench::new();
    let hash = flat(&b);
    let installed = b.ok(FLAT);
    let sidecar = Path::new(installed.trim()).with_added_extension("sha256");
    let receipt = b.0.join(CACHE).join("bsim4-ecl");
    for bad in [
        format!("{hash} ../cards"),
        format!("{hash} -{}", " ".repeat(4096)),
    ] {
        fs::write(&receipt, bad).unwrap();
        let report = json::parse(&b.ok(DOCTOR));
        assert!(report["summary"]["error"].string().contains("bsim4-ecl"));
        assert_eq!(b.ok(FLAT), installed);
        assert_eq!(fs::read_to_string(&receipt).unwrap(), format!("{hash} -\n"));
    }
    for excess in ["\r", "\ntrailer"] {
        fs::write(&sidecar, format!("{hash}{excess}")).unwrap();
        assert!(json::parse(&b.ok(DOCTOR))["summary"]["error"]
            .string()
            .contains("SHA-256"));
        assert_eq!(b.ok(FLAT), installed);
    }
    fs::remove_file(sidecar).unwrap();
    assert!(json::parse(&b.ok(DOCTOR))["summary"]["error"]
        .string()
        .contains("SHA-256"));
}

#[test]
fn conflicting_destination_types_leave_contents_and_pointers_untouched() {
    let b = Bench::new();
    let digest = host_archive(&b);
    let store = b.0.join(STORE);
    fs::create_dir(&store).unwrap();
    fs::write(store.join(&digest), "keep").unwrap();
    assert!(b.error(&archive_args(&digest)).contains("directory"));
    assert_eq!(fs::read_to_string(store.join(digest)).unwrap(), "keep");
    assert!(!store.join("current").exists());
    let hash = flat(&b);
    let receipt = b.0.join(CACHE).join("bsim4-ecl");
    fs::create_dir_all(&receipt).unwrap();
    fs::write(receipt.join("sentinel"), "keep").unwrap();
    assert!(b.error(FLAT).contains("regular file"));
    assert_eq!(
        fs::read_to_string(receipt.join("sentinel")).unwrap(),
        "keep"
    );
    assert!(!b.0.join(CACHE).join(hash).exists());
}

#[cfg(unix)]
#[test]
fn links_in_sources_cache_records_locks_and_hits_are_never_followed() {
    use std::os::unix::fs::symlink;
    let b = Bench::new();
    let hash = flat(&b);
    let manifest = b.0.join("flat/pdk_manifest.json");
    fs::write(
        &manifest,
        format!(r#"{{"osdi_libraries":[{{"file":"bsim4_ecl.osdi","sha256":"{hash}"}}]}}"#),
    )
    .unwrap();
    let installed = b.ok(FLAT);
    let engine = Path::new(installed.trim());
    let base = b.0.join(CACHE);
    let receipt = base.join("bsim4-ecl");
    let backup = b.0.join("real");
    for path in [
        b.0.join("flat/bsim4_ecl.osdi"),
        b.0.join("flat/bsim4_ecl.osdi.sha256"),
        manifest,
        engine.to_owned(),
        engine.with_added_extension("sha256"),
        base.join(&hash),
        base.join("bsim4-ecl.lock"),
        receipt.clone(),
        base.clone(),
    ] {
        fs::rename(&path, &backup).unwrap();
        symlink(&backup, &path).unwrap();
        assert!(b.error(FLAT).contains("symlink"), "{path:?}");
        assert!(path.is_symlink());
        if path == receipt {
            let doctor = json::parse(&b.ok(DOCTOR));
            assert!(doctor["summary"]["error"].string().contains("symlink"));
        }
        fs::remove_file(&path).unwrap();
        fs::rename(&backup, path).unwrap();
    }
    assert_eq!(b.ok(FLAT), installed);
    assert_eq!(sha256_file(engine).unwrap(), hash);
}

#[cfg(unix)]
#[test]
fn linked_user_roots_allow_installs_and_reject_interior_links() {
    use std::os::unix::fs::symlink;
    let b = Bench::new();
    let hash = flat(&b);
    symlink(b.0.join("cache"), b.0.join("home/.cache")).unwrap();
    let kits = b.0.join("kits");
    fs::create_dir(&kits).unwrap();
    symlink(&kits, b.0.join("pdks")).unwrap();
    symlink(b.0.join("flat"), kits.join("active")).unwrap();
    let models = b.0.join("flat/pdk_models");
    let index = models.join("sky130-models").join(Kit::SKY_INDEX);
    fs::create_dir_all(index.parent().unwrap()).unwrap();
    fs::write(index, ".lib tt\n.endl").unwrap();
    let install = ["pdk", "install", "sky130", "--from", "pdks/active"];
    let run = |args: &[&str]| {
        b.command(args)
            .env_remove("XDG_CACHE_HOME")
            .output()
            .unwrap()
    };
    let out = run(&install);
    assert!(out.status.success(), "{out:?}");
    let receipt = b.0.join(CACHE).join("sky130");
    let saved = fs::read_to_string(&receipt).unwrap();
    assert!(saved.starts_with(&hash));
    let report = run(DOCTOR);
    assert!(report.status.success(), "{report:?}");
    let report = json::parse(std::str::from_utf8(&report.stdout).unwrap());
    assert_eq!(
        report["summary"]["pdks"]["sky130"]["status"].string(),
        "installed"
    );

    for path in [models, b.0.join("cache/zams/osdi")] {
        let backup = b.0.join("real");
        fs::rename(&path, &backup).unwrap();
        symlink(&backup, &path).unwrap();
        let out = run(&install);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("symlink"));
        assert_eq!(fs::read_to_string(&receipt).unwrap(), saved);
        fs::remove_file(&path).unwrap();
        fs::rename(&backup, path).unwrap();
    }

    let digest = host_archive(&b);
    let mut args = archive_args(&digest);
    fs::rename(b.0.join("kit.tar.gz"), kits.join("kit.tar.gz")).unwrap();
    args[3] = "pdks/kit.tar.gz";
    args[7] = "pdks/nested";
    b.ok(&args);
    assert_eq!(b.text("kits/nested/current"), digest);
    symlink(kits.join("nested"), b.0.join(STORE)).unwrap();
    let offline = [
        "pdk",
        "install",
        "--offline",
        "--sha256",
        &digest,
        "--dest",
        STORE,
    ];
    b.ok(&offline);
    let report = b.ok(&[DOCTOR, &["--dest", STORE]].concat());
    assert_eq!(json::parse(&report)["status"].string(), "COMPLETED");
    let archives = b.0.join("cache/zams/osdi/archives");
    let backup = b.0.join("real");
    fs::rename(&archives, &backup).unwrap();
    symlink(backup, archives).unwrap();
    assert!(b.error(&offline).contains("symlink"));
    assert_eq!(b.text("kits/nested/current"), digest);
}

#[cfg(unix)]
#[test]
fn linked_parents_dangling_pointers_and_card_indices_fail_closed() {
    use std::os::unix::fs::symlink;
    let b = Bench::new();
    let digest = host_archive(&b);
    let store = b.0.join(STORE);
    let external = b.0.join("external");
    fs::create_dir(&external).unwrap();
    fs::create_dir(&store).unwrap();
    for name in ["current", "previous", ".install.lock"] {
        let pointer = store.join(name);
        symlink(external.join("missing"), &pointer).unwrap();
        assert!(b.error(&archive_args(&digest)).contains("symlink"));
        assert!(pointer.is_symlink() && !store.join(&digest).exists());
        assert!(!external.join("missing").exists());
        fs::remove_file(pointer).unwrap();
    }
    let generation = store.join(&digest);
    symlink(&external, &generation).unwrap();
    assert!(b.error(&archive_args(&digest)).contains("symlink"));
    assert!(generation.is_symlink() && fs::read_dir(&external).unwrap().next().is_none());

    flat(&b);
    let index = b.0.join("flat").join(Kit::GF_INDEX);
    symlink(external.join("missing"), &index).unwrap();
    let install = ["pdk", "install", "gf180mcu", "--from", "flat"];
    assert!(b.error(&install).contains("symlink"));
    fs::remove_file(&index).unwrap();
    fs::write(&index, ".lib tt\n.inc part.inc\n.endl").unwrap();
    fs::write(external.join("part.inc"), "keep").unwrap();
    symlink(external.join("part.inc"), index.with_file_name("part.inc")).unwrap();
    assert!(b.error(&install).contains("symlink"));
    assert!(!b.0.join(CACHE).join("gf180mcu").exists());
}

#[test]
fn rc_certificate_has_sorted_summary_and_identical_bytes_at_one_and_four_threads() {
    let b = Bench::new();
    fs::write(
        b.0.join("wire.sp"),
        "* wire\nR1 a m 1k\nR2 m b 1k\nC1 m 0 1p\n.end\n",
    )
    .unwrap();
    let export = |threads| {
        // The certificate includes artifact paths. Vary only the thread count.
        let subckt = "wire.subckt";
        let s2p = "wire.s2p";
        let report = b.ok(&[
            "pdk",
            "rc",
            "--netlist",
            "wire.sp",
            "--ports",
            "a,b",
            "--subckt-out",
            subckt,
            "--touchstone-out",
            s2p,
            "--threads",
            threads,
            "--json",
        ]);
        assert!(keys_in(&report, "summary").is_sorted());
        let certificate = json::parse(&report);
        assert_eq!(certificate["schema"].string(), "zams.result/3");
        assert_eq!(certificate["status"].string(), "PASS");
        let result = (report, b.text(subckt), b.text(s2p));
        fs::remove_file(b.0.join(subckt)).unwrap();
        fs::remove_file(b.0.join(s2p)).unwrap();
        result
    };
    assert_eq!(export("1"), export("4"));
}

#[test]
fn pdk_layout_profiles_share_receipts_and_check_supplied_licenses() {
    let b = Bench::new();
    flat(&b);
    fs::write(b.0.join("flat/bsim3v32.osdi"), "uninstalled").unwrap();
    for (profile, kit, name) in [
        ("sky130B", Kit::Sky130, "sky130B.lib.spice"),
        ("GF180MCU-D", Kit::Gf180, "sm141064.ngspice"),
        ("WaferSpace", Kit::Gf180, "waferspace.lib"),
    ] {
        let variant = b.0.join("flat").join(profile);
        let dir = variant.join("libs.tech/ngspice");
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join(name), ".lib tt\n.include tt.inc\n.endl tt").unwrap();
        fs::write(dir.join("tt.inc"), ".param r=2k").unwrap();
        let install = ["pdk", "install", profile, "--from", "flat"];
        let out = b.run(&install, true);
        let stderr = String::from_utf8(out.stderr).unwrap();
        if kit == Kit::Sky130 {
            assert!(
                stderr.contains("does not install optional bsim3v32.osdi"),
                "{stderr}"
            );
        }
        let source = stderr
            .lines()
            .find_map(|line| line.strip_prefix(&format!("Installed {profile} model cards from ")))
            .unwrap();
        assert!(Path::new(source).ends_with(dir.join(name).strip_prefix(&b.0).unwrap()));
        let cache = b.0.join(CACHE);
        assert!(!cache.join(profile).exists());
        let receipt = cache.join(kit.name());
        let saved = fs::read(&receipt).unwrap();
        for alias in [kit.name(), profile, name] {
            b.deck(&format!(
                ".lib {alias} tt\nV1 in 0 3\nR1 in out {{r}}\nR2 out 0 1k\n.dc V1 0 3 1"
            ));
            let csv = b.ok(&["dc", "case.sp", "--probe", "v(out)"]);
            assert_eq!(csv.lines().last(), Some("3,1"));
        }
        fs::write(variant.join("LICENSE"), "changed").unwrap();
        let error = b.error(&install);
        let license = Path::new("flat").join(profile).join("LICENSE");
        assert!(
            error.contains(&format!("{}: SHA-256 mismatch", license.display())),
            "{error}"
        );
        assert_eq!(fs::read(&receipt).unwrap(), saved);
    }
}

#[test]
fn sg13cmos5l_rejects_bad_pins_without_using_sg13g2_cards() {
    let b = Bench::new();
    flat(&b);
    let root = b.0.join("flat");
    let models = |kit: &str| root.join(kit).join("libs.tech/ngspice/models");
    let g2 = models("ihp-sg13g2");
    let cmos = models("ihp-sg13cmos5l");
    fs::create_dir_all(&g2).unwrap();
    fs::create_dir_all(&cmos).unwrap();
    fs::write(
        g2.join("cornerMOSlv.lib"),
        ".lib mos_tt\n.param r=2k\n.endl",
    )
    .unwrap();
    fs::write(
        cmos.join("cornerMOSlv.lib"),
        ".lib mos_tt\n.param r=4k\n.endl",
    )
    .unwrap();
    b.ok(&["pdk", "install", "sg13g2", "--from", "flat"]);
    let receipt = b.0.join(CACHE).join("sg13g2");
    let saved = fs::read(&receipt).unwrap();
    b.deck(".lib ihp-sg13g2 mos_tt\nV1 in 0 3\nR1 in out {r}\nR2 out 0 1k\n.dc V1 0 3 1");
    let dc = ["dc", "case.sp", "--probe", "v(out)"];
    assert_eq!(b.ok(&dc).lines().last(), Some("3,1"));

    let report = json::parse(&b.ok(DOCTOR));
    let kit = &report["summary"]["pdks"]["sg13cmos5l"];
    assert!(matches!(kit["engine_ready"], json::Json::True));
    assert!(matches!(kit["cards_ready"], json::Json::False));
    assert!(matches!(kit["installed"], json::Json::False));
    assert_eq!(kit["provenance"].string(), "shuttle-unverified");
    assert_eq!(kit["required"].array()[0].string(), "psp103.osdi");
    assert!(kit["optional"].array().is_empty());
    let license = root.join("LICENSE");
    let install = ["pdk", "install", "ihp-sg13cmos5l", "--from", "flat"];
    assert!(b.error(&install).contains("LICENSE"));
    fs::write(&license, "changed").unwrap();
    assert!(b.error(&install).contains("LICENSE: SHA-256 mismatch"));
    // Restore the Apache-2.0 template used by IHP.
    let text = include_str!("../../../LICENSE")
        .replace("2026 zams contributors", "[yyyy] [name of copyright owner]")
        .replace("\r\n", "\n");
    fs::write(license, text).unwrap();
    fs::write(g2.join("cap_cmomf.lib"), "sibling").unwrap();
    assert!(b.error(&install).contains("cap_cmomf.lib"));
    fs::write(cmos.join("cap_cmomf.lib"), "changed").unwrap();
    assert!(b
        .error(&install)
        .contains("cap_cmomf.lib: SHA-256 mismatch"));
    assert_eq!(fs::read(receipt).unwrap(), saved);
    for name in ["sg13cmos5l", "ihp-sg13cmos5l"] {
        assert!(!b.0.join(CACHE).join(name).exists());
        for line in [format!(".lib {name} mos_tt"), format!(".include {name}")] {
            b.deck(&line);
            assert!(b.error(&dc).contains("pdk install sg13cmos5l"));
        }
    }
}

#[test]
#[ignore = "set PDK_ROOT to the pinned IHP-Open-PDK checkout"]
fn sg13cmos5l_and_sg13g2_install_separately_from_one_ihp_checkout() {
    let b = Bench::new();
    flat(&b);
    b.ok(&["pdk", "install", "sg13g2", "--from", "flat"]);
    let root = std::env::var("PDK_ROOT").unwrap();
    for kit in ["sg13cmos5l", "ihp-sg13g2"] {
        b.ok(&["pdk", "install", kit, "--from", &root]);
    }
    let report = json::parse(&b.ok(DOCTOR));
    let installed = |name: &str| {
        let kit = &report["summary"]["pdks"][name];
        assert!(matches!(kit["installed"], json::Json::True));
        assert_eq!(kit["provenance"].string(), "shuttle-unverified");
        Path::new(kit["library"].string()).parent().unwrap()
    };
    let cards = installed("sg13cmos5l");
    let g2 = installed("sg13g2");
    let model = "sg13cmos5l_pnpMPA_mod.lib";
    assert!(cards.join(model).is_file());
    assert!(!g2.join(model).exists());
    assert_eq!(fs::read_dir(cards).unwrap().count(), 34);
    let receipt = b.0.join(CACHE).join("sg13cmos5l");
    let saved = fs::read(&receipt).unwrap();
    let direct = b.0.join("models");
    fs::create_dir(&direct).unwrap();
    for pin in Kit::Sg13Cmos5l.spec().pins() {
        fs::copy(cards.join(pin.path), direct.join(pin.path)).unwrap();
    }
    let install = ["pdk", "install", "ihp-sg13cmos5l", "--from", "models"];
    b.ok(&install);
    assert_eq!(fs::read(&receipt).unwrap(), saved);
    for file in [model, "LICENSE"] {
        fs::write(direct.join(file), "changed").unwrap();
        assert!(b
            .error(&install)
            .contains(&format!("{file}: SHA-256 mismatch")));
        assert_eq!(fs::read(&receipt).unwrap(), saved);
        fs::copy(cards.join(file), direct.join(file)).unwrap();
    }
    for name in ["sg13cmos5l", "ihp-sg13cmos5l"] {
        for line in [format!(".lib {name} mos_tt"), format!(".include {name}")] {
            b.deck(&format!("{line}\nV1 in 0 2\nR1 in out {{1k*sg13g2_lv_nmos_vfbo}}\nR2 out 0 1k\n.dc V1 0 2 1"));
            let csv = b.ok(&["dc", "case.sp", "--probe", "v(out)"]);
            assert_eq!(csv.lines().last(), Some("2,1"));
        }
    }
    fs::write(cards.join(model), "changed").unwrap();
    assert!(b.error(&["dc", "case.sp"]).contains("SHA-256 mismatch"));
    let report = json::parse(&b.ok(DOCTOR));
    assert!(matches!(
        report["summary"]["pdks"]["sg13cmos5l"]["installed"],
        json::Json::False
    ));
    assert!(matches!(
        report["summary"]["pdks"]["sg13g2"]["installed"],
        json::Json::True
    ));
}

#[test]
fn tr1um_never_trusts_checkout_manifests_or_a_changed_license() {
    let b = Bench::new();
    let src = b.0.join("checkout");
    fs::create_dir(&src).unwrap();
    let args = ["pdk", "install", "tr1um", "--from", "checkout"];
    let receipt = b.0.join(CACHE).join("tr1um");
    let license = src.join("LICENSE");
    fs::write(&license, "replacement license").unwrap();
    let digest = sha256_file(&license).unwrap();
    fs::write(src.join("SHA256SUMS.txt"), format!("{digest}  LICENSE\n")).unwrap();
    fs::write(src.join("pdk_manifest.json"), "invalid manifest").unwrap();
    let error = b.error(&args);
    assert!(
        error.contains(&format!(
            "{}: SHA-256 mismatch",
            Path::new("checkout").join("LICENSE").display()
        )),
        "{error}"
    );
    assert!(!receipt.exists());
    fs::remove_file(license).unwrap();
    assert!(b.error(&args).contains("LICENSE"));
    assert!(!receipt.exists());
    for flag in ["--sha256", "--url", "--manifest", "--from-archive"] {
        let out = b.run(&["pdk", "install", "tr1um", flag, &digest], false);
        assert_eq!(out.status.code(), Some(2), "{out:?}");
    }
}

#[test]
fn tr1um_diode_dialect_warns_on_limits_but_still_checks_parameters() {
    let b = Bench::new();
    let args = ["dc", "case.sp", "--probe", "i(v1)", "--threads", "1"];
    b.deck(".model ordinary Diode \\\n* is=5e-6\n.model junction D imax=2 imelt=4 is=1e-17\nD1 a 0 ordinary\nD2 a 0 junction\nV1 a 0 0.5");
    let output = b.run(&args, true);
    let diagnostics = String::from_utf8_lossy(&output.stderr);
    assert!(
        diagnostics.contains("placeholder diode ordinary uses default D parameters"),
        "{diagnostics}"
    );
    for name in ["imax", "imelt"] {
        assert!(
            diagnostics.contains(&format!("unsupported diode limit {name}")),
            "{diagnostics}"
        );
    }
    let text = String::from_utf8(output.stdout).unwrap();
    let i = text
        .lines()
        .last()
        .unwrap()
        .rsplit(',')
        .next()
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((-2.5e-6..-2.4e-6).contains(&i), "{text}");
    b.deck(".model bad D imax=2 imelt=4 other=9\nD1 a 0 bad\nV1 a 0 0.5");
    assert!(b
        .error(&args)
        .contains("unknown diode model parameter other"));
}

#[cfg(unix)]
#[test]
fn pdk_build_is_explicit_and_passes_literal_arguments_and_failures() {
    let b = Bench::new();
    let builder = b.0.join("tools/osdi-bsim3/build.sh");
    fs::create_dir_all(builder.parent().unwrap()).unwrap();
    fs::write(&builder, "printf '%s\\n' \"$@\" > args\n").unwrap();
    b.ok(&["pdk", "build", "--help"]);
    b.error(&["pdk", "install", "tr1um", "--from", "missing"]);
    b.error(&["pdk", "build", "unknown"]);
    assert!(!b.0.join("args").exists());
    b.ok(&["pdk", "build", "bsim3", "--", "a b", "$(false)", "--output"]);
    assert_eq!(b.text("args"), "a b\n$(false)\n--output\n");
    fs::write(b.0.join("other script.sh"), "exit 7\n").unwrap();
    let out = b.run(&["pdk", "build", "--builder", "other script.sh"], false);
    assert_eq!(out.status.code(), Some(4), "{out:?}");
}
