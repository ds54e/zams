//! End-to-end transient ECO checks against the public cold simulator.
use super::{
    json::{self, Json},
    scratch,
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
        let dir = scratch("zams delta");
        fs::write(dir.join("base.sp"), base).unwrap();
        Self(dir)
    }

    fn run(&self, args: &[&str], exit: i32) -> String {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        if let [.., "--threads", n @ ("1" | "4"), "--json"] = args {
            command.env("RAYON_NUM_THREADS", n);
        }
        let out = command.current_dir(&self.0).args(args).output().unwrap();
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
        assert_eq!(serial, solve("8"));
        assert_eq!(serial, solve("auto"));
        let doc = json::parse(&serial);
        assert_eq!(doc["schema"].string(), "zams.result/3");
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

    // The preview stops at 20 rows. Keep the thread comparisons above and
    // read every sample from the same trajectory for comparisons with sim.
    fn full_delta(&self, edit: &str) -> Json {
        let doc = self.delta(edit);
        self.run(&["delta", "base.sp", "edited.sp", "-o", "wave.json"], 0);
        let full = json::parse(&fs::read_to_string(self.0.join("wave.json")).unwrap());
        assert_eq!(
            doc["summary"]["trajectory_sha256"].string(),
            full["summary"]["trajectory_sha256"].string()
        );
        full
    }

    fn adaptive_voltage(&self, edit: &str, probe: &str) -> f64 {
        self.adaptive_voltage_with_slew(edit, probe, 0.)
    }

    fn adaptive_voltage_with_slew(&self, edit: &str, probe: &str, max_slew: f64) -> f64 {
        let doc = self.full_delta(edit);
        let s = &doc["summary"];
        assert!(matches!(s["certified"], Json::False), "{edit}");
        assert_eq!(s["mode"].string(), "cold_fallback");
        assert_eq!(s["reused_partitions"].number(), 0.);
        let rows = doc["runs"].array()[0]["table"]["rows"].array();
        let output = self.run(&["sim", "edited.sp"], 0);
        let mut csv = output.lines();
        assert_eq!(csv.next().unwrap(), format!("time_s,{probe}"));
        let mut last = None;
        // Delta also samples the bias and may include off-clock corners.
        for line in csv {
            let (time, value) = line.split_once(',').unwrap();
            let t: f64 = time.parse().unwrap();
            let reference: f64 = value.parse().unwrap();
            let row = rows
                .iter()
                .find(|r| (r.at(0) - t).abs() <= 8. * f64::EPSILON * t)
                .unwrap();
            let actual = row.at(1);
            if row.at(0).to_bits() == t.to_bits() {
                assert_eq!(actual.to_bits(), reference.to_bits(), "{edit} at {t:e}");
            } else {
                // 90 × 100 ps and 9 × 1 ns round to adjacent times.
                // A fast oscillation can move by more than one voltage ULP
                // over that time difference, especially late in a long run.
                assert_eq!(row.at(0).to_bits().abs_diff(t.to_bits()), 1);
                assert!(
                    actual.to_bits().abs_diff(reference.to_bits()) <= 1
                        || (actual - reference).abs() <= max_slew * (row.at(0) - t).abs(),
                    "{edit} at {t:e}"
                );
            }
            last = Some(reference);
        }
        let endpoint = s["endpoints"][probe].number();
        assert_eq!(endpoint, rows.last().unwrap().at(1));
        assert_eq!(endpoint.to_bits(), last.unwrap().to_bits());
        endpoint
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn delta_and_fork_resolve_subcircuit_includes_beside_the_library() {
    let deck = "* nested include
.param top=2k
.include models/flat.inc
V1 in 0 1.2
R2 in out {top}
X1 out 0 rx
C1 out 0 1p
.tran 100p 5n
.end";
    let case = Case::new(deck);
    let models = case.0.join("models");
    fs::create_dir(&models).unwrap();
    fs::write(
        models.join("flat.inc"),
        ".subckt rx a b\n.include 'parm.lib'\nR1 a b {rr}\n.ends\n",
    )
    .unwrap();
    fs::write(models.join("parm.lib"), ".param rr=1kohm\n").unwrap();
    for stale_copy in [false, true] {
        if stale_copy {
            fs::write(case.0.join("parm.lib"), ".param rr=3k\n").unwrap();
        }
        let delta = case.delta(&deck.replace("1p", "2p"));
        let cmd =
            "fork campaign base.sp --at 1n --branch top=2k --probe v(out) --verify-cold --json";
        let fork = case.run(&cmd.split_whitespace().collect::<Vec<_>>(), 0);
        // A stale 3k copy would give 0.72 V even with successful cold parity.
        for voltage in [
            delta["summary"]["endpoints"]["v(out)"].number(),
            json::parse(&fork)["runs"].array()[0]["final_v"].number(),
        ] {
            assert!((voltage - 0.4).abs() < 1e-12, "{voltage}");
        }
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
fn duplicate_model_keys_in_either_deck_cannot_trigger_a_cold_fallback() {
    let case = Case::new(BASE);
    let bad = BASE.replace(".tran", ".model dm d is=1p IS=2p\n.tran");
    fs::write(case.0.join("bad.sp"), bad).unwrap();
    for (base, edit) in [("bad.sp", "base.sp"), ("base.sp", "bad.sp")] {
        let report = case.run(&["delta", base, edit, "--json"], 3);
        assert!(
            report.contains(".model dm: duplicate model parameter is"),
            "{report}"
        );
        assert!(json::parse(&report)["runs"].array().is_empty());
    }
}

#[test]
fn sim_and_delta_default_empty_dc_before_ac_and_pulse_to_zero() {
    let deck = "* pulse
V1 in 0 DC AC 1 PULSE(0 1 0 1n 1n 5n 10n)
R1 in 0 1k
.tran 1n 8n
.print tran v(in)
.end";
    let omitted = Case::new(deck);
    let zero = Case::new(&deck.replace("DC AC", "DC 0 AC"));
    for cmd in ["sim base.sp", "delta base.sp base.sp --json"] {
        let args: Vec<_> = cmd.split_whitespace().collect();
        assert_eq!(omitted.run(&args, 0), zero.run(&args, 0), "{cmd}");
    }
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
fn control_options_and_window_reach_both_delta_inputs() {
    let base = "divider
V1 in 0 1
R1 in out 1k tc1=5m
R2 out 0 1k
C1 out 0 1p
.tran 10p 0.5n
.print tran v(out)
.end
";
    let case = Case::new(base);
    let control =
        |command: &str| base.replace(".end", &format!(".control\n{command}\n.endc\n.end"));
    for (setting, expected) in [("temp=125", 1. / 2.49), ("rshunt=1k", 1. / 3.)] {
        let edited = control(&format!("option {setting}\nrun"));
        let result = case.delta(&edited);
        let summary = &result["summary"];
        assert_eq!(summary["mode"].string(), "cold_fallback");
        assert!(matches!(summary["certified"], Json::False));
        assert!((summary["endpoints"]["v(out)"].number() - expected).abs() < 1e-12);
        let card = case.delta(&base.replace(".end", &format!(".options {setting}\n.end")));
        assert_eq!(
            summary["trajectory_sha256"].string(),
            card["summary"]["trajectory_sha256"].string()
        );
        let reverse = Case::new(&edited).delta(base);
        assert!(matches!(reverse["summary"]["certified"], Json::False));
    }
    let window = control("tran 10p 5n");
    for edited in [
        window.clone(),
        window.replace(".tran 10p 0.5n\n", ""),
        window.to_ascii_uppercase(),
    ] {
        let result = case.delta(&edited);
        assert_eq!(result["summary"]["tstop_s"].number(), 5e-9);
    }
    fs::write(case.0.join("edited.sp"), control("run\ntran 10p 5n")).unwrap();
    assert!(case
        .run(&["delta", "base.sp", "edited.sp", "--json"], 3)
        .contains(".control"));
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
.tran 200p 8n 0 2p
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
        assert_eq!(table["total_rows"].number(), 4001.);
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
fn narrow_current_pulse_and_ringing_step_use_adaptive_endpoints() {
    let pulse = "Current pulse between output samples
V1 a 0 1
R1 a c 1k
R2 c 0 1k
C1 c 0 2p
Ip 0 c PULSE(0 2m 9.4273n 10p 10p 500p 20n)
.tran 1n 10n
.print tran v(c)
.end";
    let rlc = "Underdamped step
V1 a 0 PWL(0 0 75p 1)
R1 a b 8
L1 b c 10n
C1 c 0 10p
.tran 1.4n 5n
.print tran v(c)
.end";
    for (deck, expected) in [(pulse, 0.8777), (rlc, 1.1340)] {
        let value = Case::new(deck).adaptive_voltage(deck, "v(c)");
        assert!((value - expected).abs() < 1e-4);
    }
}

#[test]
fn resolved_ramps_with_underresolved_responses_match_adaptive_sim() {
    let rc = "Triangular drive, 2 ns time constant
V1 rail 0 PWL(0 0 2.5n 1 5n 0)
R1 rail out 2k
C1 out 0 1p
.tran 1n 6n
.print tran v(out)
.end";
    // Both rings have y'' + 0.02 y' + y = a in ns. A 3-step ramp
    // passes the source-width gate, and only the second deck has L.
    let gyrator = "Gyrator-C ring
V1 a 0 PWL(0 0 3n 1)
G1 0 x a y 1m
G2 0 y x 0 1m
C1 x 0 1p
C2 y 0 1p
R1 x 0 50k
.tran 1n 10n
.print tran v(y)
.end";
    let rlc = "RLC ring
V1 a 0 PWL(0 0 3n 1)
R1 a x 20
L1 x y 1u
C1 y 0 1p
.tran 1n 10n
.print tran v(y)
.end";
    for (deck, probe, exact) in [
        (rc, "v(out)", 0.247016),
        (gyrator, "v(y)", 1.358259),
        (rlc, "v(y)", 1.358259),
    ] {
        let base = deck.replace("out 2k", "out 1k");
        Case::new(&base).adaptive_voltage(deck, probe);
        // Tighten both inputs for an independent check against the
        // analytic ramp responses, keeping the coarse display interval.
        let tight = |sp: &str| sp.replace(".tran", ".options reltol=1e-8 vntol=1e-11\n.tran");
        let endpoint = Case::new(&tight(&base)).adaptive_voltage(&tight(deck), probe);
        assert!((endpoint - exact).abs() < 1e-5, "{deck}: {endpoint}");
    }
}

// The 5 mA sink biases x at 5 V and y at 4.9 V. Scaling the local
// estimates by the biased voltage admits all 100 steps at RELTOL=1e-3
// even though BE damps y to 6.126 V at 10 ns.
const BIASED_GYRATOR: &str = "Biased gyrator-C ring
V1 a 0 PWL(0 5 3n 6)
I1 y 0 5m
G1 0 x a y 1m
G2 0 y x 0 1m
C1 x 0 1p
C2 y 0 1p
R1 x 0 50k
.options reltol=1e-3
.tran 1n 10n 0 100p
.print tran v(y)
.end";

fn check_biased_gyrator(deck: &str) {
    let endpoint = Case::new(deck).adaptive_voltage(deck, "v(y)");
    assert!((endpoint - 6.258259).abs() < 0.005, "{endpoint}");
}

#[test]
fn biased_gyrator_accumulates_damping_despite_small_local_errors() {
    check_biased_gyrator(BIASED_GYRATOR);
}

#[test]
fn biased_gyrator_with_a_clock_corner_at_every_sample_matches_sim() {
    check_biased_gyrator(&BIASED_GYRATOR.replace(
        ".options",
        "V3 clk 0 PULSE(0 1 0 100p 100p 100p 400p)\nR3 clk 0 1k\n.options",
    ));
}

// Both 100 ps and 50 ps backward Euler suppress the growing mode,
// leaving y near 1.018 V. Only the unrelated quiet island is edited.
const NEGATIVE_DAMPING_GYRATOR: &str = "Negative-damping gyrator ring
V1 a 0 PWL(0 0 500n 1)
I1 y 0 PWL(0 0 500n 1m)
G1 0 x a y 1m
G2 0 y x 0 1m
G3 0 x x 0 20u
C1 x 0 1p
C2 y 0 1p
V2 r 0 1
R2 r quiet 1k
C3 quiet 0 1p
.options reltol=1e-3 vntol=1u
.tran 1n 500n 0 100p
.print tran v(y)
.end";

fn check_negative_damping_gyrator(base: &str) {
    let edited = base.replace("R2 r quiet 1k", "R2 r quiet 2k");
    // Allow at most 1 V/ns of slew only at adjacent floating-point times.
    let endpoint = Case::new(base).adaptive_voltage_with_slew(&edited, "v(y)", 1e9);
    assert!((endpoint - 1.018).abs() > 0.1, "{endpoint}");
}

#[test]
fn negative_damping_gyrator_rejects_reuse_after_a_quiet_edit() {
    check_negative_damping_gyrator(NEGATIVE_DAMPING_GYRATOR);
}

#[test]
fn negative_damping_gyrator_with_an_unrelated_clock_matches_sim() {
    check_negative_damping_gyrator(&NEGATIVE_DAMPING_GYRATOR.replace(
        ".options",
        "V3 clk 0 PULSE(0 1 0 100p 100p 400p 1n)\nR3 clk 0 1k\n.options",
    ));
}

#[test]
fn resolved_clock_edges_still_expose_accumulated_gyrator_damping() {
    // The 100 ps edges above already fail the two-interval source check.
    // With 200 ps edges the replay runs, restarting four times per ns.
    check_negative_damping_gyrator(&NEGATIVE_DAMPING_GYRATOR.replace(
        ".options",
        "V3 clk 0 PULSE(0 1 0 200p 200p 300p 1n)\nR3 clk 0 1k\n.options",
    ));
    // Stagger two resolved clocks so every 100 ps tick is a corner.
    // Allow enough local error for the biased ring to reach the replay.
    check_biased_gyrator(&BIASED_GYRATOR.replace(
        ".options reltol=1e-3",
        "V3 clk 0 PULSE(0 1 0 200p 200p 200p 800p)
R3 clk 0 1k
V4 clk2 0 PULSE(0 1 100p 200p 200p 200p 800p)
R4 clk2 0 1k
.options reltol=3e-3",
    ));
}

#[test]
fn certified_rc_edit_matches_adaptive_sim_at_every_print_time() {
    let base = "Two RC islands
V1 rail 0 PWL(0 0 4n 1 8n 0.4)
R1 rail out 1k
C1 out 0 1p
R2 rail quiet 1k
C2 quiet 0 3p
.options reltol=1e-3 vntol=1u
.tran 1n 8n 0 1p
.print tran v(out) v(quiet)
.end";
    let case = Case::new(base);
    let doc = case.full_delta(&base.replace("out 1k", "out 2k"));
    let s = &doc["summary"];
    assert!(matches!(s["certified"], Json::True), "{s:?}");
    assert_eq!(s["dirty_partitions"].number(), 1.);
    assert_eq!(s["reused_partitions"].number(), 2.);
    let rows = doc["runs"].array()[0]["table"]["rows"].array();
    let output = case.run(&["sim", "edited.sp"], 0);
    let mut csv = output.lines();
    assert_eq!(csv.next(), Some("time_s,v(out),v(quiet)"));
    let mut peak: f64 = 0.;
    for k in 1..=8 {
        let row = &rows[k * 1000];
        let mut fields = csv
            .next()
            .unwrap()
            .split(',')
            .map(|s| s.parse::<f64>().unwrap());
        let t = fields.next().unwrap();
        assert!((row.at(0) - t).abs() <= 8. * f64::EPSILON * t);
        for i in [1, 2] {
            let v = fields.next().unwrap();
            let error = (row.at(i) - v).abs();
            peak = peak.max(error);
            assert!(
                error <= 1e-6 + 1e-3 * v.abs(),
                "column {i} at {t:e}: {error:e}"
            );
        }
    }
    assert!(csv.next().is_none());
    assert!(peak <= 55e-6, "peak RC error {peak:e} V");
}

#[test]
fn invalid_arguments_use_the_json_usage_contract() {
    let case = Case::new(BASE);
    let check = |args: &[&str], exit, code: &str| {
        let out = case.run(&[&["delta"], args, &["--json"]].concat(), exit);
        let doc = json::parse(&out);
        assert_eq!(doc["schema"].string(), "zams.result/3");
        assert_eq!(doc["command"].string(), "delta");
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), f64::from(exit));
        assert!(doc["runs"].array().is_empty());
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), code);
    };
    check(&["base.sp", "missing.sp"], 3, "INPUT");
    for args in [
        &["--no-such-option"][..],
        &[],
        &["base.sp"],
        &["base.sp", "base.sp", "extra.sp"],
        &["base.sp", "base.sp", "--threads"],
        &["base.sp", "base.sp", "--threads", "0"],
        &["base.sp", "base.sp", "--threads", "257"],
        &["base.sp", "base.sp", "--threads", "x"],
        &["base.sp", "base.sp", "--threads", "4", "--threads", "1"],
    ] {
        check(args, 2, "USAGE");
    }
}
