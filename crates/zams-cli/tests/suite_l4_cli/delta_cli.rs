//! End-to-end transient ECO checks against the public cold simulator.
use crate::{
    json::{self, Json},
    test_dir,
};
use std::{fs, path::PathBuf, process::Command};
use zams_solve::delta_netlist::cold_spice_netlist;

// A ramped divider gives a nonconstant reference on both the adaptive sim
// mesh and the prescribed delta mesh, including the reconstructed rail current.
const BASE: &str = "Two islands with a shared drive
.subckt divider rail out top=1k
Rupper rail out {top}
Rlower out 0 1k
.ends
Vrail rail 0 pwl(0 0 4n 1 8n 0.4)
Xchanged rail out divider top=1k
Xquiet rail quiet divider top=3k
.tran 1n 8n
.print tran v(out) v(quiet) i(Vrail)
.end
";

struct Case(PathBuf);

impl Case {
    fn new(base: &str) -> Self {
        let dir = test_dir::create("zams delta");
        fs::write(dir.join("base.sp"), base).unwrap();
        Self(dir)
    }

    fn run(&self, args: &[&str], exit: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(exit), "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }

    fn delta(&self, edited: &str) -> Json {
        fs::write(self.0.join("edited.sp"), edited).unwrap();
        let solve = |n| {
            self.run(
                &["delta", "base.sp", "edited.sp", "--threads", n, "--json"],
                0,
            )
        };
        let serial = solve("1");
        assert_eq!(serial, solve("4"));
        assert_eq!(serial, solve("auto"));
        let doc = json::parse(&serial);
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["command"].string(), "delta");
        assert_eq!(doc["exit_code"].number(), 0.);
        assert_eq!(doc["status"].string(), "COMPLETED");
        assert!(doc["diagnostics"].array().is_empty());
        let hash = doc["summary"]["trajectory_sha256"].string();
        assert_eq!(hash.len(), 64);
        assert!(hash.bytes().all(|c| c.is_ascii_hexdigit()));
        doc
    }

    fn compare_sim(&self, doc: &Json) {
        let cold = self.run(&["sim", "edited.sp"], 0);
        let mut csv = cold.lines();
        let table = &doc["runs"].array()[0]["table"];
        let names: Vec<_> = table["columns"]
            .array()
            .iter()
            .map(|c| c["name"].string())
            .collect();
        assert_eq!(names, ["time_s", "v(out)", "v(quiet)", "i(vrail)"]);
        assert_eq!(csv.next().unwrap(), names.join(","));
        let rows = table["rows"].array();
        assert_eq!(rows.len(), 9);
        assert_eq!(
            doc["summary"]["tstop_s"].number(),
            rows.last().unwrap().at(0)
        );
        // Delta also includes the initial bias. sim CSV starts at TSTEP.
        assert_eq!(rows[0].at(0), 0.);
        for row in &rows[1..] {
            let line = csv.next().unwrap();
            let reference: Vec<_> = line.split(',').map(|s| s.parse::<f64>().unwrap()).collect();
            assert_eq!(reference.len(), names.len());
            assert_eq!(row.array().len(), names.len());
            assert_eq!(row.at(0), reference[0]);
            for i in 1..names.len() {
                let error = (row.at(i) - reference[i]).abs();
                assert!(
                    error <= 1e-12,
                    "{} error {error:e} at {} s",
                    names[i],
                    row.at(0)
                );
            }
        }
        assert!(csv.next().is_none());
        for (i, label) in names.iter().enumerate().skip(1) {
            assert_eq!(
                doc["summary"]["endpoints"][label].number(),
                rows.last().unwrap().at(i)
            );
        }
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn localized_resistor_edit_reuses_the_other_island() {
    let case = Case::new(BASE);
    let doc = case.delta(&BASE.replace("out divider top=1k", "out divider top=2k"));
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "incremental");
    assert_eq!(s["dirty_partitions"].number(), 1.);
    assert_eq!(s["reused_partitions"].number(), 2.);
    assert_eq!(s["changed_blocks"].array()[0].string(), "xchanged");
    assert!(s["reused_blocks"]
        .array()
        .iter()
        .any(|id| id.string() == "xquiet"));
    assert!(s["block_steps"].number() < s["cold_block_steps"].number());
    assert!(matches!(s["certified"], Json::True));
    assert_eq!(s["max_diff"].number(), 0.);
    assert!(s["max_kcl_a"].number() <= 1e-12);
    assert!(s["max_kvl_v"].number() <= 1e-12);
    assert!((s["endpoints"]["v(out)"].number() - 0.4 / 3.).abs() <= 1e-12);
    case.compare_sim(&doc);
}

#[test]
fn changing_only_output_cards_reuses_the_entire_trajectory() {
    let case = Case::new(BASE);
    let edited = BASE.replace(
        ".print tran v(out) v(quiet) i(Vrail)",
        ".save v(out,quiet)\n.probe tran v(rail,0)\n.meas tran final FIND v(out) AT=8n",
    );
    let doc = case.delta(&edited);
    let s = &doc["summary"];
    assert_eq!(s["dirty_partitions"].number(), 0.);
    assert_eq!(s["reused_partitions"].number(), 3.);
    assert_eq!(s["block_steps"].number(), 0.);
    assert!((s["endpoints"]["v(out,quiet)"].number() - 0.1).abs() <= 1e-12);
    assert_eq!(s["endpoints"]["v(rail,0)"].number(), 0.4);
    let cold = cold_spice_netlist(BASE.split_once(".print").unwrap().0).unwrap();
    assert_eq!(s["trajectory_sha256"].string(), cold.trajectory_sha256());
}

#[test]
fn shared_rail_and_topology_changes_return_the_cold_waveform() {
    let case = Case::new(BASE);
    for (edit, reason) in [
        (BASE.replace("4n 1", "4n 2"), "global_drive_changed"),
        (
            BASE.replace(".tran", "Rbridge out quiet 1k\n.tran"),
            "topology_incompatible",
        ),
    ] {
        let doc = case.delta(&edit);
        let s = &doc["summary"];
        assert_eq!(s["mode"].string(), "cold_fallback");
        assert_eq!(s["fallback_reason"].string(), reason);
        assert_eq!(s["reused_partitions"].number(), 0.);
        assert!(matches!(s["certified"], Json::False));
        assert!(matches!(s["max_kcl_a"], Json::Null));
        assert_eq!(s["block_steps"].number(), s["cold_block_steps"].number());
        let cold = cold_spice_netlist(edit.split_once(".print").unwrap().0).unwrap();
        assert_eq!(s["trajectory_sha256"].string(), cold.trajectory_sha256());
        case.compare_sim(&doc);
    }
}

#[test]
fn rc_endpoints_survive_preview_truncation_and_startup_changes() {
    let base = "RC islands
Vdrive rail 0 pwl(0 0 4n 1 8n 0.4)
R1 rail out 1k
C1 out 0 1p
R2 rail quiet 1k
C2 quiet 0 3p
.tran 200p 8n
.end";
    let case = Case::new(base);
    // With no output cards, look up the elaborated nodes. Use the same
    // backward Euler mesh as delta for this charge-storage comparison.
    for (edit, mode) in [
        (base.replace("out 1k", "out 2k"), "incremental"),
        (
            base.replace(".tran", ".ic V(out)=0.4\n.tran"),
            "cold_fallback",
        ),
    ] {
        let doc = case.delta(&edit);
        let s = &doc["summary"];
        assert_eq!(s["mode"].string(), mode);
        let table = &doc["runs"].array()[0]["table"];
        assert_eq!(table["total_rows"].number(), 41.);
        assert_eq!(table["rows"].array().len(), 20);
        assert!(matches!(table["truncated"], Json::True));
        let cold = cold_spice_netlist(&edit).unwrap();
        for node in ["out", "quiet"] {
            let expected = cold.voltage(node).unwrap().last().unwrap();
            let actual = s["endpoints"][&format!("v({node})")].number();
            assert!((actual - expected).abs() <= 1e-12);
        }
        if mode == "cold_fallback" {
            assert_eq!(s["fallback_reason"].string(), "analysis_changed");
            assert_eq!(s["dirty_partitions"].number(), 3.);
            assert_eq!(s["trajectory_sha256"].string(), cold.trajectory_sha256());
        }
        let text = case.run(&["delta", "base.sp", "edited.sp"], 0);
        assert!(text.contains(&format!("mode={mode}")));
        assert!(text.contains(s["trajectory_sha256"].string()));
    }
}

#[test]
fn invalid_arguments_use_the_json_usage_contract() {
    let case = Case::new(BASE);
    for args in [
        &["--no-such-option"][..],
        &[],
        &["base.sp"],
        &["base.sp", "missing.sp"],
        &["base.sp", "base.sp", "extra.sp"],
        &["base.sp", "base.sp", "--threads"],
        &["base.sp", "base.sp", "--threads", "0"],
        &["base.sp", "base.sp", "--threads", "257"],
        &["base.sp", "base.sp", "--threads", "x"],
        &["base.sp", "base.sp", "--threads", "4", "--threads", "1"],
    ] {
        let out = case.run(&[&["delta"], args, &["--json"]].concat(), 2);
        let doc = json::parse(&out);
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["command"].string(), "delta");
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), 2.);
        assert!(doc["runs"].array().is_empty());
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "USAGE");
    }
}
