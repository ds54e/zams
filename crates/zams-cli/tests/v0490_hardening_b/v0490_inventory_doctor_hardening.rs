//! Black-box checks for installation inventory and convergence diagnostics.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use crate::{
    cold_cli::Bench,
    json::{self, Json},
};
use std::{fs, path::Path, process::Command};
use zams_cli::env_compat::OSDI_DIR;

fn repeated(cmd: &mut Command, exit: i32) -> String {
    let mut run = || {
        let out = cmd.output().unwrap();
        assert_eq!(out.status.code(), Some(exit), "{cmd:?}: {out:?}");
        assert!(
            !String::from_utf8_lossy(&out.stderr).contains("panicked"),
            "{out:?}"
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let text = run();
    assert_eq!(text, run(), "{cmd:?}");
    let doc = json::parse(&text);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["exit_code"].number(), f64::from(exit));
    for d in doc["diagnostics"].array() {
        assert_ne!(d["code"].string(), "INTERNAL", "{text}");
    }
    text
}

fn convergence(b: &Bench, args: &[&str], exit: i32) -> Json {
    let run = |threads| {
        let mut cmd = b.command(&["why", "convergence", "case.sp", "--json"]);
        cmd.env(OSDI_DIR.primary_name(), b.0.join("engines"))
            .args(args)
            .args(["--threads", threads]);
        let text = repeated(&mut cmd, exit);
        assert_eq!(
            json::parse(&text)["provenance"]["threads"].number(),
            threads.parse::<f64>().unwrap()
        );
        text
    };
    let one = run("1");
    let four = run("4");
    // The result contract records the worker count. Compare all other bytes.
    assert_eq!(one, crate::wave_a::result::serial_provenance(&four));
    let doc = json::parse(&one);
    assert!(matches!(
        (&doc["summary"]["converged"], exit),
        (Json::True, 0) | (Json::False, 3 | 4)
    ));
    doc
}

#[test]
fn empty_home_reports_missing_engines_without_creating_a_store() {
    let b = Bench::new();
    let home = b.0.join("home");
    // In this release doctor is a pdk subcommand. The bare spelling must
    // still give callers a single machine-readable usage diagnostic.
    let bare = json::parse(&repeated(&mut b.command(&["doctor", "--json"]), 2));
    assert_eq!(bare["diagnostics"].array()[0]["code"].string(), "USAGE");

    let mut cmd = b.command(&["pdk", "doctor", "--json"]);
    cmd.env("PATH", &home)
        .env_remove("XDG_CACHE_HOME")
        .env_remove("XDG_CONFIG_HOME")
        .env_remove("XDG_DATA_HOME");
    let doc = json::parse(&repeated(&mut cmd, 0));
    let inventory = &doc["summary"];
    assert!(matches!(inventory["ok"], Json::False));
    assert_eq!(inventory["status"].string(), "fail");
    assert_eq!(inventory["error"].string(), "no OSDI engines installed");
    assert!(matches!(&inventory["models"], Json::Object(m) if m.is_empty()));
    let kit = &inventory["pdks"]["bsim4-ecl"];
    assert_eq!(kit["descriptor"].string(), "bsim4_ecl");
    assert!(matches!(kit["installed"], Json::False));
    assert!(matches!(kit["engine_ready"], Json::False));
    assert_eq!(fs::read_dir(home).unwrap().count(), 0);
}

const MOS: &str = ".model mn nmos level=54
Vd d 0 1
R1 d out 10
M1 out 0 0 0 mn";

fn input_error(b: &Bench, file: &str) {
    let doc = convergence(b, &["--osdi", file], 3);
    assert!(doc["runs"].array().is_empty());
    let d = &doc["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), "INPUT");
    assert!(d["message"].string().contains(file), "{d:?}");
}

fn inventory(b: &Bench) -> Json {
    let mut cmd = b.command(&["pdk", "doctor", "--json"]);
    cmd.env(OSDI_DIR.primary_name(), b.0.join("engines"));
    json::parse(&repeated(&mut cmd, 0))
}

#[test]
fn explicit_broken_libraries_never_fall_back_to_builtin_bsim4() {
    let b = Bench::new();
    b.deck(&format!("{MOS}\n.op"));
    convergence(&b, &[], 0);
    input_error(&b, "absent.osdi");
    fs::create_dir(b.0.join("directory.osdi")).unwrap();
    input_error(&b, "directory.osdi");
    // A filename can look like a solver's private row identifier.
    fs::write(b.0.join("osdi[0].osdi"), b"broken library").unwrap();
    input_error(&b, "osdi[0].osdi");
}

#[test]
fn corrupt_installed_engine_is_reported_by_inventory_and_rejected_by_replay() {
    let b = Bench::new();
    let dir = b.0.join("engines");
    fs::create_dir(&dir).unwrap();
    fs::write(dir.join("bsim4_ecl.osdi"), b"broken library").unwrap();
    let doc = inventory(&b);
    let summary = &doc["summary"];
    assert!(matches!(summary["ok"], Json::False));
    let model = &summary["models"]["bsim4_ecl.osdi"];
    assert!(matches!(model["ok"], Json::False));
    assert!(model["error"].string().contains("bsim4_ecl.osdi"));
    let kit = &summary["pdks"]["bsim4-ecl"];
    assert!(matches!(kit["engine_ready"], Json::False));
    assert!(kit["status"].string().starts_with("invalid"));

    b.deck(&format!("{MOS}\n.op"));
    let doc = convergence(&b, &[], 3);
    let d = &doc["diagnostics"].array()[0];
    assert!(d["message"].string().contains("bsim4_ecl.osdi"));
    assert!(d["message"].string().contains("osdi_probe_failed"));

    fs::write(dir.join("bsim4_ecl.osdi.sha256"), [0xff]).unwrap();
    let doc = convergence(&b, &[], 3);
    let message = doc["diagnostics"].array()[0]["message"].string();
    assert!(message.contains("cannot verify SHA-256 for") && message.contains("bsim4_ecl.osdi"));
}

#[cfg(unix)]
#[test]
fn library_list_rejects_a_fifo_without_waiting_for_a_writer() {
    use std::{
        process::Stdio,
        time::{Duration, Instant},
    };
    let b = Bench::new();
    b.deck(&format!("{MOS}\n.op"));
    fs::write(b.0.join("regular.osdi"), b"fixture").unwrap();
    assert!(Command::new("mkfifo")
        .arg(b.0.join("pipe.osdi"))
        .status()
        .unwrap()
        .success());
    let mut child = b
        .command(&["why", "convergence", "case.sp", "--json"])
        .args(["--osdi", "regular.osdi,pipe.osdi"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let start = Instant::now();
    while child.try_wait().unwrap().is_none() {
        if start.elapsed() > Duration::from_secs(5) {
            let _ = child.kill();
            let _ = child.wait();
            panic!("blocked opening an OSDI pipe");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    let out = child.wait_with_output().unwrap();
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let message = doc["diagnostics"].array()[0]["message"].string();
    assert!(message.contains("pipe.osdi") && message.contains("regular file"));
}

#[cfg(unix)]
#[test]
fn unreadable_and_non_utf8_library_paths_fail_cleanly() {
    use std::{ffi::OsStr, os::unix::ffi::OsStrExt, os::unix::fs::PermissionsExt};
    let b = Bench::new();
    b.deck(&format!("{MOS}\n.op"));
    let file = b.0.join("unreadable.osdi");
    fs::write(&file, b"broken library").unwrap();
    fs::set_permissions(&file, fs::Permissions::from_mode(0o000)).unwrap();
    // A privileged process can still open this file and must reject its bytes.
    input_error(&b, "unreadable.osdi");
    let dir = b.0.join("engines");
    fs::create_dir(&dir).unwrap();
    fs::rename(&file, dir.join("bsim4_ecl.osdi")).unwrap();
    let doc = convergence(&b, &[], 3);
    let d = &doc["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), "INPUT");
    assert!(d["message"].string().contains("bsim4_ecl.osdi"));

    let mut cmd = b.command(&["why", "convergence", "case.sp", "--json", "--osdi"]);
    cmd.arg(OsStr::from_bytes(b"bad-\xff.osdi"));
    let doc = json::parse(&repeated(&mut cmd, 2));
    let d = &doc["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), "USAGE");
    assert!(d["message"].string().contains("UTF-8"));
}

#[cfg(unix)]
#[test]
fn non_utf8_source_location_remains_valid_json() {
    use std::{
        ffi::OsStr,
        os::unix::{ffi::OsStrExt, fs::symlink},
    };
    let b = Bench::new();
    b.deck("Bfault out 0 v=if(v(out)>0.5,0,1)\n.op");
    // Root diagnostics name the entry symlink, so exercise lossy JSON
    // conversion in the entry directory itself.
    let entry = Bench(b.0.join(OsStr::from_bytes(b"entry-\xff")));
    fs::create_dir(&entry.0).unwrap();
    symlink(b.0.join("case.sp"), entry.0.join("case.sp")).unwrap();
    let doc = convergence(&entry, &[], 4);
    let cause = &doc["summary"]["causes"].array()[0];
    assert!(cause["file"].string().ends_with("entry-\u{fffd}/case.sp"));
    assert_eq!(
        cause["file"].string(),
        doc["diagnostics"].array()[0]["file"].string()
    );
    assert_eq!(cause["line"].number(), 2.);
}

fn output_devices(doc: &Json) -> &[Json] {
    let row = doc["summary"]["residuals"]
        .array()
        .iter()
        .find(|row| row["node"].string() == "out")
        .unwrap();
    assert_eq!(row["kind"].string(), "kcl");
    let devices = row["devices"].array();
    let sum = devices.iter().map(|d| d["current"].number()).sum::<f64>();
    assert!((sum - row["residual"].number()).abs() < 1e-12, "{row:?}");
    devices
}

#[test]
fn tied_terminals_cancel_and_equal_currents_keep_deck_order() {
    let b = Bench::new();
    b.deck(
        "Iloop out out 10
Iz out 0 1m
Ia 0 out 1m
R1 out 0 1k
Bfault out 0 i=if(v(out)>0.5,1,-1)
.op",
    );
    let doc = convergence(&b, &[], 4);
    let parts = output_devices(&doc);
    let names: Vec<_> = parts.iter().map(|d| d["name"].string()).collect();
    assert_eq!(names, ["bfault", "iz", "ia", "r1", "iloop"]);
    assert_eq!(parts.last().unwrap()["current"].number(), 0.);
}

#[test]
fn bsim4_inventory_follows_the_selected_provider() {
    let b = Bench::new();
    let dir = b.0.join("engines");
    fs::create_dir(&dir).unwrap();
    let fault = "Bfault out 0 i=if(v(out)>0.5,50,-50)\n.op";
    let current = |doc: &Json| {
        let parts = output_devices(doc);
        let mos = parts.iter().find(|p| p["name"].string() == "m1").unwrap();
        assert_eq!(mos["line"].number(), 5.);
        mos["current"].number()
    };
    for level in ["14", "54"] {
        b.deck(&format!("{}\n{fault}", MOS.replace("54", level)));
        assert!(current(&convergence(&b, &[], 4)).abs() < 1e-6);
    }

    // This trusted fixture stamps 20 S from drain to source, even at Vgs=0.
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/pdk/router_model.c"),
        &dir.join("bsim4_ecl.osdi"),
        &[r#"-DMODEL_NAME="bsim4_ecl""#],
    );
    let report = inventory(&b);
    let model = &report["summary"]["models"]["bsim4_ecl.osdi"];
    let kit = &report["summary"]["pdks"]["bsim4-ecl"];
    assert!(matches!(model["ok"], Json::True));
    assert!(matches!(kit["engine_ready"], Json::True));
    assert_eq!(kit["path"].string(), model["path"].string());
    assert_eq!(kit["sha256"].string(), model["sha256"].string());
    let installed = current(&convergence(&b, &[], 4));
    assert!(installed > 1.);
    let explicit = ["--osdi", "engines/bsim4_ecl.osdi"];
    assert_eq!(current(&convergence(&b, &explicit, 4)), installed);

    // At the shared gate and source the zero gate current cannot explain
    // the KCL residual. The external source current has the opposite sign.
    b.deck(&format!(
        "{}\n{fault}",
        MOS.replace("out 0 0 0", "d out out 0")
    ));
    let source = current(&convergence(&b, &explicit, 4));
    assert!(source < -1.);

    // Aliases of one provider collapse to a single inventory row.
    fs::copy(dir.join("bsim4_ecl.osdi"), b.0.join("alternate.osdi")).unwrap();
    for file in ["engines/bsim4_ecl.osdi", "alternate.osdi"] {
        let mut inspect = b.command(&["pdk", "inspect", "--json", "--osdi", file]);
        inspect.arg("--osdi").arg(format!("./{file}"));
        let doc = json::parse(&repeated(&mut inspect, 0));
        let rows = doc["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows.len(), 1);
        assert!(Path::new(rows[0].array()[0].string()).ends_with(file));
        assert_eq!(rows[0].array()[1].string(), "bsim4_ecl");
    }

    // Distinct libraries cannot both supply the same descriptor.
    let mut inspect = b.command(&["pdk", "inspect", "--json"]);
    inspect
        .args(explicit)
        .args(["--osdi", "./engines/bsim4_ecl.osdi,alternate.osdi"]);
    let rejected = json::parse(&repeated(&mut inspect, 3));
    assert!(rejected["runs"].array().is_empty());
    let diagnostic = &rejected["diagnostics"].array()[0];
    assert_eq!(diagnostic["code"].string(), "INPUT");
    let message = diagnostic["message"].string();
    let (descriptor, paths) = message.split_once(" in ").unwrap();
    assert!(descriptor.contains("duplicate OSDI descriptor") && descriptor.contains("bsim4_ecl"));
    assert!(paths.contains("bsim4_ecl.osdi") && paths.contains("alternate.osdi"));

    fs::write(dir.join("bsim4_ecl.osdi.sha256"), "0".repeat(64)).unwrap();
    let rejected = convergence(&b, &[], 3);
    let d = &rejected["diagnostics"].array()[0];
    assert!(d["message"].string().contains("SHA-256 mismatch"));
    let override_args = ["--osdi", "alternate.osdi"];
    assert_eq!(current(&convergence(&b, &override_args, 4)), source);
}

#[test]
fn duplicate_model_names_are_scoped_and_do_not_shift_osdi_currents() {
    let b = Bench::new();
    b.deck(&format!(".model MN pmos level=14\n{MOS}\n.op"));
    let doc = convergence(&b, &[], 3);
    let d = &doc["diagnostics"].array()[0];
    assert_eq!(d["code"].string(), "INPUT");
    let message = d["message"].string();
    assert!(message.contains("case.sp:3: duplicate .model mn"));
    assert!(message.contains("first defined at") && message.contains("case.sp:2"));

    // The local MOS1 and the top-level built-in model both use mn. Only
    // the final device consumes an OSDI slot.
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c"),
        &b.0.join("other.osdi"),
        &[],
    );
    b.deck(
        ".model mn nmos level=54
.subckt fixture d
.model mn nmos level=1
M1 d d 0 0 mn
.ends
X1 out fixture
Vd d 0 1
R1 d out 10
M1 out 0 0 0 mn
.model mm mos4
M2 out d 0 0 mm
Bfault out 0 i=if(v(out)>0.5,50,-50)
.op",
    );
    let doc = convergence(&b, &["--osdi", "other.osdi"], 4);
    let devices = output_devices(&doc);
    let current =
        |name| devices.iter().find(|p| p["name"].string() == name).unwrap()["current"].number();
    assert!(current("m1").abs() < 1e-6);
    assert!((1e-6..1e-5).contains(&current("x1.m1")));
    assert!((1e-3..2e-3).contains(&current("m2")));
}
