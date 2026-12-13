// Reuse the solver's numeric JSON fixture reader for the unverified report.
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use std::{fs, path::PathBuf, process::Command};
use zams_solve::{parse_spice_str, Simulator};

struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("kt8b-test-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        fs::create_dir(dir.join("parts")).unwrap();
        fs::write(
            dir.join("parts/r.inc"),
            "R1 rail p 1k\nC1 p 0 10f\nR2 0 n 1k\nC2 n 0 25f\n",
        )
        .unwrap();
        fs::write(
            dir.join("rc.inc"),
            ".subckt pair rail p n\n.include parts/r.inc\n.ends pair\n",
        )
        .unwrap();
        fs::write(
            dir.join("src.sp"),
            "RC threshold\nVrail rail 0 0.3\n.include rc.inc\nXrc rail p n pair\n.end\n",
        )
        .unwrap();
        Self(dir)
    }
    fn cmd(&self) -> Command {
        self.cmd_with_vdiff("p,n")
    }
    fn cmd_with_vdiff(&self, vdiff: &str) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .env("ZAMS_OSDI_DIR", self.0.join("no-pdk"))
            .args([
                "upset",
                "--netlist",
                "src.sp",
                "--strobe",
                "100e-12",
                "--tstop",
                "220e-12",
                "--vdiff",
                vdiff,
                "--threshold",
                "0.35",
                "--out-witness",
                "w.sp",
                "--json-out",
                "r.json",
            ]);
        cmd
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn rc_table_and_runnable_witness_at_decision_strobe() {
    let f = Fixture::new();
    let run = f.cmd().output().unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
    assert_eq!(report["schema_version"].number(), 1.);
    assert!((report["clean_vdiff"].number() - 0.3).abs() < 1e-7);
    let rows = report["top_k"].array();
    assert_eq!(rows.len(), 2);
    for (i, node) in ["p", "n"].iter().enumerate() {
        assert_eq!(rows[i]["node"].string(), *node);
        assert_eq!(rows[i]["rank"].number(), (i + 1) as f64);
        assert!(rows[i]["predicted_q_est_fc"].number() > 0.);
    }
    assert!(rows[0]["lambda_v_per_c"].number() > -rows[1]["lambda_v_per_c"].number());
    assert!(rows[1]["lambda_v_per_c"].number() < 0.);
    let w = &report["winner"];
    assert_eq!(w["node"].string(), "p");
    let (lo, hi, q) = (
        w["q_miss_fc"].number(),
        w["q_hit_fc"].number(),
        w["q_witness_fc"].number(),
    );
    assert!(lo > 0. && hi > lo && hi - lo < hi * 1e-5);
    assert_eq!(1.05 * hi, q);

    fs::remove_dir_all(f.0.join("parts")).unwrap();
    fs::remove_file(f.0.join("rc.inc")).unwrap();
    let text = fs::read_to_string(f.0.join("w.sp")).unwrap();
    let line = text.lines().find(|l| l.starts_with("I_upset ")).unwrap();
    let points: Vec<f64> = line
        .strip_prefix("I_upset p 0 PWL(")
        .unwrap()
        .strip_suffix(')')
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(points[4], w["t_peak_s"].number());
    assert!((-0.5 * (points[6] - points[2]) * points[5] / 1e-15 - q).abs() < 1e-12);
    let replay = |scale: f64| {
        let deck_text = text.replace(
            line,
            &line.replace(
                &format!("{:.17e}", points[5]),
                &format!("{:.17e}", points[5] * scale),
            ),
        );
        let deck = parse_spice_str(&deck_text, None).unwrap();
        let mut sim = Simulator::new(
            unsafe { deck.build_circuit() }.unwrap(),
            deck.transient_config().unwrap(),
            vec![],
            true,
        )
        .unwrap();
        let v = |s: &Simulator| {
            s.voltage(s.circuit.node("p").unwrap()) - s.voltage(s.circuit.node("n").unwrap())
        };
        sim.advance(100e-12).unwrap();
        let readout = v(&sim);
        sim.advance(220e-12).unwrap();
        (readout, v(&sim))
    };
    assert!(replay(lo / q).0 <= 0.35);
    assert!(replay(hi / q).0 > 0.35);
    let (at_decision, at_stop) = replay(1.);
    assert!(at_decision > 0.35 && at_stop < 0.35);
}

#[test]
fn internal_winner_witness_injects_only_the_selected_instance() {
    let f = Fixture::new();
    for (terminal, winner, sibling, ng_probe) in [
        ("qn", "xcmp.qn", "xother.qn", "v(xcmp.qn)"),
        ("q.n", "xcmp.q%2en", "xother.q%2en", r#"v("xcmp.q.n")"#),
        ("q%2e", "xcmp.q%252e", "xother.q%252e", r#"v("xcmp.q%2e")"#),
    ] {
        let source = format!(
            "Internal RC threshold
Vrail rail 0 0.3
.subckt cell rail
R1 rail {terminal} 1k
C1 {terminal} 0 10f
.ends cell
Xcmp rail cell
Xother rail cell
.end
"
        );
        fs::write(f.0.join("src.sp"), source).unwrap();
        let request = format!("xcmp.{terminal}");
        if request != winner {
            let aliases = f
                .cmd_with_vdiff(&format!("{request},{winner}"))
                .output()
                .unwrap();
            assert!(!aliases.status.success());
            assert!(String::from_utf8_lossy(&aliases.stderr).contains("two distinct nodes"));
        }
        let run = f.cmd_with_vdiff(&format!("{request},0")).output().unwrap();
        assert!(run.status.success(), "{run:?}");
        let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
        assert_eq!(report["winner"]["node"].string(), winner);

        let witness = fs::read_to_string(f.0.join("w.sp")).unwrap();
        assert!(witness.contains(&format!("let upset_diff = {ng_probe} - 0")));
        let deck = parse_spice_str(&witness, None).unwrap();
        let injections: Vec<_> = deck.elements().iter().filter(|e| e.kind == 'i').collect();
        assert_eq!(injections.len(), 1);
        assert_eq!(injections[0].nodes, [winner, "0"]);
        let mut sim = Simulator::new(
            unsafe { deck.build_circuit() }.unwrap(),
            deck.transient_config().unwrap(),
            vec![],
            true,
        )
        .unwrap();
        sim.advance(100e-12).unwrap();
        assert!(sim.voltage(sim.circuit.node(winner).unwrap()) > 0.35);
        assert!((sim.voltage(sim.circuit.node(sibling).unwrap()) - 0.3).abs() < 1e-7);
    }
}

#[cfg(unix)]
#[test]
fn ngspice_mismatches_fail_even_when_process_succeeds() {
    use std::os::unix::fs::PermissionsExt;
    let f = Fixture::new();
    let bin = f.0.join("no-pdk/local/bin");
    fs::create_dir_all(&bin).unwrap();
    let ng = bin.join("ngspice");
    // This test double deliberately reports the same bit on both decks.
    fs::write(
        &ng,
        "#!/bin/sh\necho \"$2\" >> \"$ZAMS_OSDI_DIR/calls\"\necho 'upset_sample = 0.3'\n",
    )
    .unwrap();
    fs::set_permissions(&ng, fs::Permissions::from_mode(0o700)).unwrap();
    let run = f.cmd().arg("--verify-ngspice").output().unwrap();
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("polarity disagrees"));
    let calls = fs::read_to_string(f.0.join("no-pdk/calls")).unwrap();
    assert_eq!(calls.lines().count(), 2);
    assert!(calls.lines().last().unwrap().ends_with("/w.sp"));
    assert!(fs::read_to_string(f.0.join("r.json"))
        .unwrap()
        .contains("\"ngspice_verified\": false"));
}

#[test]
fn full_window_pulse_lands_on_its_only_legal_center() {
    let f = Fixture::new();
    fs::write(f.0.join("src.sp"), "RC with a corner off the nominal mesh\nVrail rail 0 PWL(0 0.3 3.33p 0.3 6.66p 0.2)\nR1 rail p 1k\nC1 p 0 10f\nR2 0 n 1k\n.end\n").unwrap();
    let run = f
        .cmd()
        .args([
            "--adjoint-strobe",
            "100e-12",
            "--pulse-width",
            "100e-12",
            "--top-k",
            "1",
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
    assert_eq!(report["winner"]["t_peak_s"].number(), 50e-12);
    assert_eq!(report["top_k"].array().len(), 1);
}

#[test]
fn pvt_upset_writes_per_corner_reports() {
    let f = Fixture::new();
    let deck = fs::read_to_string(f.0.join("src.sp")).unwrap();
    fs::write(f.0.join("low.sp"), deck.replace("0.3", "0.29")).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args([
            "pvt",
            "upset",
            "--jobs",
            "2",
            "--corner",
            "nominal=src.sp",
            "--corner",
            "low=low.sp",
            "--strobe",
            "100e-12",
            "--vdiff",
            "p,n",
            "--threshold",
            "0.35",
            "--json-out",
            "{corner}.json",
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    for (name, expected) in [("low", 0.29), ("nominal", 0.3)] {
        let report = json::parse(&fs::read_to_string(f.0.join(format!("{name}.json"))).unwrap());
        assert_eq!(report["schema_version"].number(), 1.);
        assert!((report["clean_vdiff"].number() - expected).abs() < 1e-7);
    }
}

#[test]
fn shortened_upset_preserves_sine_frequency_in_clean_and_witness_decks() {
    let f = Fixture::new();
    for args in ["0 1", "0,1,0,0,0,0", "0 1 {freq}", "0 1 2.5G"] {
        fs::write(
            f.0.join("src.sp"),
            format!(
                "quarter cycle\n.param freq=0\nVrail rail 0 SIN({args})\n\
            R1 rail p 1k\nC1 p 0 10f\n.tran 1p 400p\n.end"
            ),
        )
        .unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "upset",
                "--netlist",
                "src.sp",
                "--strobe",
                "100e-12",
                "--vdiff",
                "p,0",
                "--threshold",
                "0.5",
                "--out-witness",
                "w.sp",
                "--json-out",
                "r.json",
            ])
            .output()
            .unwrap();
        assert!(run.status.success(), "{run:?}");
        let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
        assert!(
            (report["clean_vdiff"].number() - 0.976).abs() < 0.002,
            "{args}"
        );
        let witness = fs::read_to_string(f.0.join("w.sp")).unwrap();
        let deck = parse_spice_str(&witness, None).unwrap();
        let mut sim = Simulator::new(
            unsafe { deck.build_circuit() }.unwrap(),
            deck.transient_config().unwrap(),
            vec![],
            true,
        )
        .unwrap();
        sim.advance(100e-12).unwrap();
        assert!((sim.voltage(sim.circuit.node("rail").unwrap()) - 1.).abs() < 1e-12);
        assert!(sim.voltage(sim.circuit.node("p").unwrap()) < 0.5);
    }
}
