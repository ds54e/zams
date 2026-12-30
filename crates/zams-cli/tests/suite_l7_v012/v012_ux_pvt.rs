#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

const DECK: &str = "corner\nV1 out 0 1\nR1 out 0 1k\n.tran 1n 4n\n.end\n";
const BOTH: &[&str] = &["--corner", "TT=TT.sp", "--corner", "SS=SS.sp"];

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let dir = test_dir::create("pvt-outputs");
        fs::write(dir.join("TT.sp"), DECK).unwrap();
        fs::write(dir.join("SS.sp"), DECK.replace("1k", "2k")).unwrap();
        Self(dir)
    }

    fn run(&self, corners: &[&str], flags: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(["study", "sim"])
            .args(corners)
            .args(flags)
            .output()
            .unwrap()
    }

    fn reject(&self, corners: &[&str], flags: &[&str]) {
        let run = self.run(corners, flags);
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(2), "{run:?}");
        assert!(run.stdout.is_empty(), "{run:?}");
        assert!(
            !log.contains("sim tstop=") && !log.contains("failed corners"),
            "{log}"
        );
        assert!(
            log.contains("duplicate PVT output") || log.contains("overwrite input"),
            "{log}"
        );
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn shared_raw_output_is_rejected_before_any_corner_runs() {
    let f = Fixture::new();
    let raw = f.0.join("results.raw");
    fs::write(&raw, b"previous results").unwrap();
    for jobs in ["1", "2"] {
        f.reject(
            BOTH,
            &[
                "--jobs",
                jobs,
                "--raw-out",
                "results.raw",
                "--json-out",
                "{corner}.json",
            ],
        );
        assert_eq!(fs::read(&raw).unwrap(), b"previous results");
        assert!(!f.0.join("TT.json").exists() && !f.0.join("SS.json").exists());
    }
}

#[test]
fn single_corner_cannot_overwrite_its_deck() {
    let f = Fixture::new();
    f.reject(&["--corner", "TT=TT.sp"], &["--raw-out", "./{corner}.sp"]);
    assert_eq!(fs::read_to_string(f.0.join("TT.sp")).unwrap(), DECK);
}

#[test]
fn distinct_raw_outputs_are_written_for_both_corners() {
    let f = Fixture::new();
    let run = f.run(
        &["--corner", "TT={corner}.sp", "--corner", "SS={corner}.sp"],
        &["--jobs", "2", "--raw-out", "{corner}.raw"],
    );
    assert!(run.status.success(), "{run:?}");
    for name in ["TT.raw", "SS.raw"] {
        let raw = fs::read(f.0.join(name)).unwrap();
        assert!(raw.starts_with(b"Title:") && raw.windows(7).any(|w| w == b"Binary:"));
    }
}

#[cfg(unix)]
#[test]
fn symlinked_parents_cannot_share_a_new_output() {
    let f = Fixture::new();
    fs::create_dir(f.0.join("TT")).unwrap();
    std::os::unix::fs::symlink("TT", f.0.join("SS")).unwrap();
    f.reject(BOTH, &["--raw-out", "{corner}/new.raw"]);
    assert!(!f.0.join("TT/new.raw").exists());
}

#[test]
fn all_output_options_and_cross_option_collisions_are_checked() {
    let f = Fixture::new();
    for flag in [
        "--wave-out",
        "--csv-out",
        "--json-out",
        "-o",
        "--out",
        "--save-state",
    ] {
        f.reject(
            BOTH,
            &[flag, if flag == "-o" { "shared.raw" } else { "shared" }],
        );
    }
    f.reject(
        &["--corner", "a=TT.sp", "--corner", "b=SS.sp"],
        &[
            "--jobs",
            "1",
            "--raw-out",
            "b{corner}",
            "--wave-out",
            "{corner}a",
        ],
    );
    assert!(!f.0.join("ba").exists());
}

#[test]
fn active_control_outputs_are_checked_even_without_cli_output_flags() {
    let f = Fixture::new();
    for cmd in ["write", "wrdata"] {
        let deck = DECK.replace(
            ".end",
            &format!(".control\nrun\n{cmd} common.dat v(out)\n.endc\n.end"),
        );
        fs::write(f.0.join("TT.sp"), deck).unwrap();
        let corners = ["--corner", "a=TT.sp", "--corner", "b=TT.sp"];
        f.reject(&corners, &[]);
        assert!(!f.0.join("common.dat").exists());
        // Explicit waveforms suppress the deck writer.
        let run = f.run(&corners, &["--raw-out", "{corner}.raw"]);
        assert!(run.status.success(), "{run:?}");
        assert!(!f.0.join("common.dat").exists());
    }
}

#[test]
fn deck_write_cannot_overwrite_a_later_corners_input() {
    let f = Fixture::new();
    let original = fs::read(f.0.join("SS.sp")).unwrap();
    fs::write(
        f.0.join("TT.sp"),
        DECK.replace(".end", ".control\nrun\nwrite SS.sp v(out)\n.endc\n.end"),
    )
    .unwrap();
    f.reject(BOTH, &["--jobs", "1"]);
    assert_eq!(fs::read(f.0.join("SS.sp")).unwrap(), original);
}

#[cfg(unix)]
#[test]
fn aliases_of_another_corners_include_are_rejected_before_the_first_job() {
    let f = Fixture::new();
    let model = f.0.join("load.inc");
    fs::write(&model, "R1 out 0 1k\n").unwrap();
    fs::write(
        f.0.join("SS.sp"),
        DECK.replace("R1 out 0 1k", ".include load.inc"),
    )
    .unwrap();
    std::os::unix::fs::symlink("load.inc", f.0.join("TT.link")).unwrap();
    fs::hard_link(&model, f.0.join("TT.hard")).unwrap();
    for template in ["{corner}.link", "{corner}.hard"] {
        f.reject(BOTH, &["--jobs", "1", "--raw-out", template]);
        assert_eq!(fs::read_to_string(&model).unwrap(), "R1 out 0 1k\n");
    }
}

#[test]
fn json_collections_are_ordered_arrays_for_single_and_multiple_corners() {
    let f = Fixture::new();
    fs::write(
        f.0.join("SS.sp"),
        DECK.replace(".tran", ".param r=1\n.step param r list 1 2\n.tran"),
    )
    .unwrap();
    for corners in [&BOTH[..2], BOTH] {
        let run = f.run(corners, &["--probe", "v(out)", "--json-out", "-"]);
        assert!(run.status.success(), "{run:?}");
        let report = json::parse(std::str::from_utf8(&run.stdout).unwrap());
        let results = report["corners"].array();
        assert_eq!(results.len(), corners.len() / 2);
        for (i, corner) in results.iter().enumerate() {
            assert_eq!(corner["name"].string(), ["TT", "SS"][i]);
            let runs = corner["runs"].array();
            assert_eq!(runs.len(), i + 1);
            assert_eq!(runs[0]["t_last"].number(), 4e-9);
        }
    }
}

#[test]
fn study_soa_forwards_limits_and_groups_deck_checks_by_corner() {
    let f = Fixture::new();
    for (name, value) in [("TT", 1), ("SS", 2)] {
        let deck = DECK
            .replace("out 0 1\n", &format!("out 0 {value}\n"))
            .replace(".end", ".soa v(out) 1.5\n.end");
        fs::write(f.0.join(format!("{name}.sp")), deck).unwrap();
    }
    let plain = f.run(BOTH, &["--probe", "v(out)", "--limit", "1.5", "--soa"]);
    assert_eq!(plain.status.code(), Some(1), "{plain:?}");
    let text = std::str::from_utf8(&plain.stdout).unwrap();
    assert!(text.contains(r#""violated":false"#) && text.contains(r#""violated":true"#));
    let out = f.run(&["--soa"], &[BOTH, &["--json"]].concat());
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    for (i, (name, verdict)) in [("TT", "PASS"), ("SS", "FAIL")].into_iter().enumerate() {
        assert_eq!(doc["runs"].array()[i]["corner"].string(), name);
        let check = &doc["checks"].array()[i];
        assert_eq!(check["point"].number(), i as f64);
        assert_eq!(check["status"].string(), verdict);
        assert_eq!(check["value"].number(), (i + 1) as f64);
    }
}

#[test]
fn study_json_keeps_corner_diagnostics_and_written_artifacts() {
    let f = Fixture::new();
    fs::write(f.0.join("SS.sp"), DECK.replace("1k", "1q2")).unwrap();
    let run = f.run(
        BOTH,
        &[
            "--jobs",
            "2",
            "--probe",
            "v(out)",
            "--raw-out",
            "{corner}.raw",
            "--wave-out",
            "{corner}.zwf",
            "--json",
            "-o",
            "all.json",
        ],
    );
    assert_eq!(run.status.code(), Some(3), "{run:?}");
    for data in [run.stdout, fs::read(f.0.join("all.json")).unwrap()] {
        let doc = json::parse(std::str::from_utf8(&data).unwrap());
        assert_eq!(doc["runs"].array().len(), 1);
        assert_eq!(doc["runs"].array()[0]["corner"].string(), "TT");
        let diagnostic = &doc["diagnostics"].array()[0];
        assert_eq!(diagnostic["corner"].string(), "SS");
        assert_eq!(diagnostic["code"].string(), "INPUT");
        assert!(diagnostic["message"]
            .string()
            .contains("invalid number 1q2"));
        let artifacts = doc["artifacts"].array();
        assert_eq!(artifacts.len(), 2);
        for ext in ["raw", "zwf"] {
            let item = artifacts
                .iter()
                .find(|a| a["format"].string() == ext)
                .unwrap();
            let file = f.0.join(format!("TT.{ext}"));
            assert_eq!(item["corner"].string(), "TT");
            assert_eq!(
                zams_api::clean_canonicalize(&f.0.join(item["path"].string())).unwrap(),
                zams_api::clean_canonicalize(&file).unwrap()
            );
            assert_eq!(
                item["bytes"].number(),
                file.metadata().unwrap().len() as f64
            );
            assert_eq!(
                item["sha256"].string(),
                zams_cli::pdk_install::sha256_file(&file).unwrap()
            );
            assert!(matches!(item["complete"], json::Json::True));
        }
    }
}
