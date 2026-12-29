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
const DOCTOR: &[&str] = &["pdk", "doctor", "--format", "json"];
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
            if key == field {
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
    assert_eq!(json::parse(&good)["status"].string(), "pass");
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
        let error = parsed["error"].string();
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
        assert_eq!(report["error"].string(), "no OSDI engines installed");
        assert_eq!(Path::new(report["cache_dir"].string()), b.0.join(CACHE));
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
        assert_eq!(json::parse(&report)["status"].string(), "pass");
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
        assert!(report["error"].string().contains("bsim4-ecl"));
        assert_eq!(b.ok(FLAT), installed);
        assert_eq!(fs::read_to_string(&receipt).unwrap(), format!("{hash} -\n"));
    }
    for excess in ["\r", "\ntrailer"] {
        fs::write(&sidecar, format!("{hash}{excess}")).unwrap();
        assert!(json::parse(&b.ok(DOCTOR))["error"]
            .string()
            .contains("SHA-256"));
        assert_eq!(b.ok(FLAT), installed);
    }
    fs::remove_file(sidecar).unwrap();
    assert!(json::parse(&b.ok(DOCTOR))["error"]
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
            assert!(doctor["error"].string().contains("symlink"));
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
    assert_eq!(report["pdks"]["sky130"]["status"].string(), "installed");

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
    assert_eq!(json::parse(&report)["status"].string(), "pass");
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
        assert_eq!(json::parse(&report)["status"].string(), "PASS");
        let result = (report, b.text(subckt), b.text(s2p));
        fs::remove_file(b.0.join(subckt)).unwrap();
        fs::remove_file(b.0.join(s2p)).unwrap();
        result
    };
    assert_eq!(export("1"), export("4"));
}
