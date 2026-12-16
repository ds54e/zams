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
    assert!(String::from_utf8_lossy(&run.stdout)
        .lines()
        .any(|line| line.starts_with("Zams bit 0 -> 1 ")));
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
fn linear_controlled_sources_carry_the_upset_through_to_the_decision() {
    let f = Fixture::new();
    // E and G convert the stored voltage to a sense current. H drives
    // p at half that voltage and F mirrors H's load current to drive n.
    fs::write(
        f.0.join("src.sp"),
        "Controlled RC threshold
Vrail rail 0 0.3
R1 rail stored 1k
C1 stored 0 10f
Ecopy copy 0 stored 0 1
Gdrive 0 sense copy 0 1m
Fmirror 0 n Hhalf 1
Hhalf p 0 Vsense 500
Vsense sense 0 0
Rp p 0 1k
Rn n 0 1k
.end
",
    )
    .unwrap();
    let run = f.cmd().output().unwrap();
    assert!(run.status.success(), "{run:?}");
    let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
    assert!((report["clean_vdiff"].number() - 0.3).abs() < 1e-7);
    assert_eq!(report["winner"]["node"].string(), "stored");
    assert!(String::from_utf8_lossy(&run.stdout).contains("Zams bit 0 -> 1"));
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
    assert_eq!(run.status.code(), Some(1));
    assert_eq!(
        run.stderr,
        b"zams: ngspice clean/witness polarity disagrees with Zams\n"
    );
    let calls = fs::read_to_string(f.0.join("no-pdk/calls")).unwrap();
    assert_eq!(calls.lines().count(), 2);
    assert!(calls.lines().last().unwrap().ends_with("/w.sp"));
    assert!(fs::read_to_string(f.0.join("r.json"))
        .unwrap()
        .contains("\"ngspice_verified\": false"));
}

#[test]
fn unrelated_pwl_corner_does_not_create_an_adjoint_peak() {
    let f = Fixture::new();
    for extra in ["", "V2 other 0 PWL(0 0 51p 1 150p 0)"] {
        fs::write(
            f.0.join("src.sp"),
            format!("RC threshold\nV1 rail 0 .3\nR1 rail p 1meg\nC1 p 0 100f\n{extra}\n.end\n"),
        )
        .unwrap();
        let run = f.cmd_with_vdiff("p,0").output().unwrap();
        assert!(run.status.success(), "{run:?}");
        let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
        let peak = &report["top_k"].array()[0];
        // The latest legal center is 90 ps, within one nominal 2 ps step.
        let time = peak["t_peak_s"].number();
        assert!((87.99e-12..=90e-12).contains(&time), "{time}");
        // RC = 100 ns >> 100 ps. Moving 100 fF by 50 mV takes ~5 fC.
        let charge = peak["predicted_q_est_fc"].number();
        assert!((charge - 5.).abs() < 0.005, "{charge}");
    }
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

#[test]
fn settled_output_keeps_late_injections_and_uses_decision_margin() {
    let f = Fixture::new();
    fs::write(f.0.join("src.sp"), "settled RC\nVrail rail 0 PWL(0 0 25p 0 26p .3)\nR1 rail p 1k\nC1 p 0 10f\n.tran 1p 220p\n.end\n").unwrap();
    for adjoint in [None, Some("35p")] {
        let mut cmd = f.cmd_with_vdiff("p,0");
        if let Some(at) = adjoint {
            cmd.args(["--adjoint-strobe", at]);
        }
        let run = cmd.output().unwrap();
        assert!(run.status.success(), "{run:?}");
        let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
        let row = &report["top_k"].array()[0];
        let peak = row["t_peak_s"].number();
        if adjoint.is_none() {
            assert!((88e-12..=90e-12).contains(&peak), "{peak}");
            assert!(report["winner"]["q_hit_fc"].number() < 2.);
        } else {
            assert!(peak <= 25e-12, "{peak}");
        }
        let estimated =
            row["predicted_q_est_fc"].number() * 1e-15 * row["lambda_v_per_c"].number().abs();
        assert!((estimated - (report["clean_vdiff"].number() - 0.35).abs()).abs() < 1e-12);
    }
}

#[test]
fn selected_library_section_is_inlined_in_upset_witness() {
    let f = Fixture::new();
    fs::write(f.0.join("parts/corners.lib"), ".lib slow\nVrail rail 0 .2\n.endl slow\n.lib typ\nVrail rail 0 .3\n.include r.inc\n.endl typ\n").unwrap();
    fs::write(
        f.0.join("src.sp"),
        "library RC\n.lib 'parts/corners.lib' typ\n.end\n",
    )
    .unwrap();
    let run = f.cmd().output().unwrap();
    assert!(run.status.success(), "{run:?}");
    let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
    assert!((report["clean_vdiff"].number() - 0.3).abs() < 1e-7);
    let witness = fs::read_to_string(f.0.join("w.sp")).unwrap();
    assert!(!witness.contains(".lib") && !witness.contains(".include"));
    parse_spice_str(&witness, None).unwrap();
}

#[test]
fn dotted_instance_in_library_preserves_sibling_and_rejects_ambiguous_path() {
    let f = Fixture::new();
    fs::write(
        f.0.join("pair.lib"),
        ".lib tt\n.subckt cell rail\nR1 rail q.n 1k\nC1 q.n 0 10f\n.ends\n.endl tt",
    )
    .unwrap();
    let src = "RC\n.lib pair.lib tt\nVrail rail 0 0.3\nX.1 rail cell\nX.2 rail cell\n";
    fs::write(f.0.join("src.sp"), src).unwrap();
    let run = f.cmd_with_vdiff("x.1.q.n,0").output().unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let witness = fs::read_to_string(f.0.join("w.sp")).unwrap();
    assert!(!witness.contains(".lib") && !witness.contains("%2e"));
    let deck = parse_spice_str(&witness, None).unwrap();
    let hits: Vec<_> = deck.elements().iter().filter(|e| e.kind == 'i').collect();
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].nodes, ["x%2e1.q%2en", "0"]);
    fs::write(
        f.0.join("src.sp"),
        format!("{src}Rother x.1.q.n 0 100\n.end"),
    )
    .unwrap();
    let bad = f.cmd_with_vdiff("x.1.q.n,0").output().unwrap();
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("ambiguous SPICE name"));
    assert_eq!(fs::read_to_string(f.0.join("w.sp")).unwrap(), witness);
}

#[test]
fn twenty_ps_upset_keeps_the_last_legal_center() {
    let f = Fixture::new();
    for (strobe, end) in [("100p", 100e-12), ("97p", 97e-12)] {
        let run = f
            .cmd()
            .args(["--pulse-width", "20p", "--adjoint-strobe", strobe])
            .output()
            .unwrap();
        assert!(run.status.success(), "{run:?}");
        let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
        let peak = report["winner"]["t_peak_s"].number();
        assert!((peak - (end - 10e-12)).abs() < 1e-24);
    }
}

#[test]
fn upset_binds_only_the_single_transient_row_in_clean_and_witness_decks() {
    let f = Fixture::new();
    let deck = "Row-driven RC
.param supply=0.1
Vrail rail 0 {supply}
R1 rail p 1k
C1 p 0 10f
R2 0 n 1k
C2 n 0 25f
.dc data=other
.data other supply
0.6
0.7
.enddata
.tran 1p 220p sweep data=timing
.data timing supply
0.3
.enddata
.end";
    fs::write(f.0.join("src.sp"), deck).unwrap();
    let run = f.cmd().output().unwrap();
    assert!(run.status.success(), "{run:?}");
    let report = json::parse(&fs::read_to_string(f.0.join("r.json")).unwrap());
    assert!((report["clean_vdiff"].number() - 0.3).abs() < 1e-7);
    let witness = fs::read_to_string(f.0.join("w.sp")).unwrap();
    assert!(!witness.contains(".data"));
    let parsed = parse_spice_str(&witness, None).unwrap();
    let rail = parsed
        .elements()
        .iter()
        .find(|e| e.name == "vrail")
        .unwrap();
    assert_eq!(rail.args[0].parse::<f64>().unwrap(), 0.3);
    fs::write(f.0.join("src.sp"), deck.replace("0.3\n", "0.3\n0.4\n")).unwrap();
    let error = f.cmd().output().unwrap();
    assert!(!error.status.success());
    assert!(String::from_utf8_lossy(&error.stderr).contains("single deck point"));
}
