//! Exercise the real CLI deck loader, transient driver and binding checks.
use std::{env, fs, path::Path, process::Command};
use zams_cli::{
    quote_json as quoted,
    test_support::{outcome, sim, Exit, Result, Scratch},
};

mod frozen_stb {
    use super::*;
    use std::f64::consts::TAU;
    use zams_cli::cosim_config::reader::Json;

    // Ypp = Ynn = 1 mS, Ynp = 0, Ypn = 8 mS / (1 + s us)^3.
    const LOOP: &str = "Buffered three-pole regulator
Iref 0 p PWL(0 0 1u 0 2u 1m)
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
Gx 0 x n 0 1m
Rx x 0 1k
Cx x 0 1n
Gy 0 y x 0 1m
Ry y 0 1k
Cy y 0 1n
Gz 0 z y 0 1m
Rz z 0 1k
Cz z 0 1n
Greturn p 0 z 0 8m
.tran 100n 300u
.stb Vprobe dec 17 100 10meg
";

    // The invocation report belongs to one process. Keep it isolated from
    // the binary's other tests, including their environment and output mode.
    fn isolated(test: impl FnOnce() -> Result<()>) -> Result<()> {
        let thread = std::thread::current();
        let name = thread.name().unwrap();
        if env::var("CLI_TEST_CHILD").as_deref() == Ok(name) {
            outcome::start(true, None);
            return test();
        }
        let dir = Scratch::new()?;
        let child = Command::new(env::current_exe()?)
            .args(["--exact", name])
            .current_dir(&dir.0)
            .env("CLI_TEST_CHILD", name)
            .output()?;
        assert!(
            child.status.success() && String::from_utf8_lossy(&child.stdout).contains("1 passed"),
            "{}\n{}",
            String::from_utf8_lossy(&child.stdout),
            String::from_utf8_lossy(&child.stderr)
        );
        Ok(())
    }

    fn measure(deck: &str, times: &str, workers: usize) -> Result<outcome::Outcome> {
        outcome::start(true, None);
        fs::write("loop.sp", format!("{deck}.end\n"))?;
        let args = vec![
            "--netlist".into(),
            "loop.sp".into(),
            "--stbtimes".into(),
            times.into(),
            "--threads".into(),
            workers.to_string(),
        ];
        if let Err(e) = sim::run(args) {
            outcome::report().record_error(e.as_ref());
        }
        let report = std::mem::take(&mut *outcome::report());
        if let Some(text) = report.fields.get("stbtimes") {
            let mut j = Json::new(text, "stbtimes");
            j.skip_value(12)?;
            assert!(j.rest().is_empty());
        }
        Ok(report)
    }

    fn values(text: &str, name: &str) -> Result<Vec<f64>> {
        text.split(&format!(r#""{name}":"#))
            .skip(1)
            .map(|tail| Json::new(tail, "STB metric").finite())
            .collect()
    }

    #[test]
    fn settled_regulator_reports_exact_margins_and_worker_identical_json() -> Result<()> {
        isolated(|| {
            let one = measure(LOOP, "250u,300u", 1)?;
            let four = measure(LOOP, "250u,300u", 4)?;
            assert_eq!(one.exit, Exit::Ok, "{:?}", one.diagnostics);
            assert_eq!(one.fields, four.fields);
            assert_eq!(one.checks, four.checks);
            assert_eq!(one.checks.len(), 2);
            let text = &one.fields["stbtimes"];
            assert_eq!(text.matches(r#""settled":true"#).count(), 2);
            assert_eq!(text.matches(r#""stable":true,"rhp_poles":0"#).count(), 2);
            assert_eq!(
                text.to_lowercase().matches(r#""probe":"vprobe""#).count(),
                2
            );
            let w = (4_f64.powf(2. / 3.) - 1.).sqrt();
            for (key, expected) in [
                ("unity_gain_hz", w / (TAU * 1e-6)),
                ("phase_margin_deg", 180. - 3. * w.atan().to_degrees()),
                ("phase_crossing_hz", 3_f64.sqrt() / (TAU * 1e-6)),
                ("gain_margin_db", 20. * 2_f64.log10()),
            ] {
                let values = values(text, key)?;
                assert_eq!(values.len(), 2);
                for value in values {
                    assert!((value / expected - 1.).abs() < 1e-8, "{key}: {value}");
                }
            }
            let tables: Vec<_> = text.split(r#""rows":"#).skip(1).collect();
            assert_eq!(tables.len(), 2);
            for table in tables {
                let rows = Json::new(table, "STB rows").array(|j| {
                    j.array(|j| {
                        if j.rest().starts_with("null") {
                            j.skip_value(1)?;
                            Ok(None)
                        } else {
                            j.finite().map(Some)
                        }
                    })
                })?;
                assert_eq!(rows.len(), 86);
                assert!(rows.iter().all(|row| row.len() == 9));
                for row in rows {
                    let hz = row[0].unwrap();
                    let pole = zams_solve::Complex64::new(1., TAU * hz * 1e-6);
                    let exact = zams_solve::Complex64::new(4., 0.) / (pole * pole * pole);
                    assert!((row[1].unwrap() - exact.re).abs() < 1e-10);
                    assert!((row[2].unwrap() - exact.im).abs() < 1e-10);
                    assert!((row[4].unwrap() + 3. * pole.im.atan().to_degrees()).abs() < 1e-4);
                }
            }
            Ok(())
        })
    }

    #[test]
    fn stbtimes_pairs_the_lowest_ldo_margin_with_its_crossing() -> Result<()> {
        isolated(|| {
            let deck = "LDO with bulk and ceramic output capacitors
Vref ref 0 0.6
Gea 0 g ref fb 1m
Rg g 0 1k
Cg g 0 31.8p
Gp 0 out g 0 30
Rl out 0 10
Lb out b1 1n
Rb b1 b2 5m
Cb b2 0 10u
Cc out c1 100n
Rc c1 0 5m
Vprobe out fb 0
.tran 100n 300u
.stb Vprobe dec 100 1k 1g
";
            let one = measure(deck, "250u", 1)?;
            let four = measure(deck, "250u", 4)?;
            assert_eq!(one.exit, Exit::Ok, "{:?}", one.diagnostics);
            assert_eq!(one.fields, four.fields);
            assert_eq!(one.checks, four.checks);
            let text = &one.fields["stbtimes"];
            assert!(text.contains(r#""stable":true,"rhp_poles":0"#));
            // |30 Zout / (1 + s Rg Cg)| = 1 at 0.44, 7.87 and 22.02 MHz.
            assert!((values(text, "unity_gain_hz")?[0] - 22_023_123.58).abs() < 1.);
            assert!((values(text, "phase_margin_deg")?[0] - 24.22353).abs() < 1e-4);
            Ok(())
        })
    }

    #[test]
    fn stbtimes_accepts_stabilizing_feedback_with_negative_gain_margin() -> Result<()> {
        isolated(|| {
            // Three poles followed by two zeros. The phase returns above
            // -180 degrees before unity at high gain, but not at gain 100.
            let conditional = "Conditional stability
E1 a 0 0 fb 2700
R1 a b 1meg
C1 b 0 100p
E2 c 0 b 0 1
R2 c d 1meg
R3 d d1 111.1k
C2 d1 0 90p
E3 e 0 d 0 1
R4 e out 1meg
R5 out out1 111.1k
C3 out1 0 90p";
            let plant = "Feedback stabilizes a pole at +1000 rad/s
G1 0 x x 0 1m
C1 x 0 1u
G2 x 0 fb 0 20m
E1 y 0 x 0 1
R1 y z 1.5k
R2 z z1 500
C2 z1 0 1u
E2 w 0 z 0 1
R3 w out 1k
C3 out 0 10n";
            let run = |body: &str| {
                measure(
                    &format!("{body}\nVp out fb 0\n.stb Vp dec 20 10 10meg\n.tran 1u 5m\n"),
                    "0",
                    1,
                )
            };
            for (body, pm) in [(conditional, 58.8104), (plant, 60.7035)] {
                let report = run(body)?;
                let text = &report.fields["stbtimes"];
                assert_eq!(report.exit, Exit::Ok, "{:?}", report.diagnostics);
                assert!(text.contains(r#""stable":true,"rhp_poles":0"#));
                assert!(values(text, "gain_margin_db")?[0] < 0.);
                assert!((values(text, "phase_margin_deg")?[0] - pm).abs() < 1e-3);
            }
            let report = run(&conditional.replace("2700", "100"))?;
            assert_eq!(report.exit, Exit::Fail);
            let text = &report.fields["stbtimes"];
            assert!(text.contains(r#""stable":false,"rhp_poles":2"#));
            assert!(values(text, "phase_margin_deg")?[0] < 0.);
            Ok(())
        })
    }

    #[test]
    fn frozen_stb_shared_floating_plates_preserve_pole_counts() -> Result<()> {
        isolated(|| {
            let buck = "Averaged buck converter with type-II compensation, at rest
Vref ref 0 1
Ea comp 0 ref fb 10000
R2 fb z 6k
C2 z comp 4.7n
C4 fb comp 220p
Emod sw 0 comp 0 10
Rl sw l 50m
L1 l out 10u
C1 out e 220u
Re e 0 50m
Rload out 0 1
Vp out s 0
R1 s fb 10k
R0 fb 0 10k
.tran 1u 200u
.stb Vp dec 20 10 10meg
";
            let separate = "One-pole loop and a separate branch with two floating capacitors
Vref ref 0 1
E1 a 0 ref fb 1000
R1 a out 1k
C1 out 0 1u
Vp out fb 0
V2 p 0 1
Ra p q 1k
C2 q r 1n
C3 r s 1n
Rr r 0 1k
Rs s 0 3k
.tran 1u 200u
.stb Vp dec 20 10 100meg
";
            for (deck, poles) in [
                (buck.to_owned(), 0),
                (
                    buck.replace("220p", "470p")
                        .replace("Re e 0 50m", "Re e 0 20m"),
                    2,
                ),
                (separate.to_owned(), 0),
            ] {
                let one = measure(&deck, "200u", 1)?;
                assert_eq!(one.exit, if poles == 0 { Exit::Ok } else { Exit::Fail });
                let fields = &one.fields["stbtimes"];
                assert!(fields.contains(r#""settled":true"#));
                assert!(fields.contains(&format!(r#""stable":{},"rhp_poles":{poles}"#, poles == 0)));
                for workers in [4, 8] {
                    let other = measure(&deck, "200u", workers)?;
                    assert_eq!(one.exit, other.exit);
                    assert_eq!(one.fields, other.fields);
                    assert_eq!(one.checks, other.checks);
                }
            }
            Ok(())
        })
    }

    #[test]
    fn probe_caps_share_one_voltage_state_in_the_pole_count() -> Result<()> {
        isolated(|| {
            for caps in [
                "Cp p 0 2p",
                "Cp p 0 1p\nCn n 0 1p",
                "Cp p 0 7p\nCn n 0 0.1p",
            ] {
                let deck = LOOP.replace(".tran", &format!("{caps}\n.tran"));
                let report = measure(&deck, "250u,300u", 1)?;
                assert_eq!(report.exit, Exit::Ok, "{caps}: {:?}", report.diagnostics);
                assert_eq!(
                    report.fields["stbtimes"]
                        .matches(r#""stable":true,"rhp_poles":0"#)
                        .count(),
                    2
                );
                let unstable = deck.replace("Greturn p 0 z 0 8m", "Greturn p 0 z 0 20m");
                let report = measure(&unstable, "0", 1)?;
                assert_eq!(report.exit, Exit::Fail);
                assert!(report.fields["stbtimes"].contains(r#""stable":false,"rhp_poles":2"#));
            }
            let mos = "Common source with a capacitive probe
Vdd vdd 0 3
M1 out g 0 0 nm w=20u l=1u ad=10p
Rd vdd out 10k
Cl out 0 1p
Vprobe out g 0
.model nm nmos(level=1 vto=0.7 kp=100u tox=10n cj=1e-3)
.tran 1n 10u
.stb Vprobe dec 10 1k 1g
";
            let report = measure(mos, "9u", 1)?;
            assert_eq!(report.exit, Exit::Ok, "{:?}", report.diagnostics);
            assert!(report.fields["stbtimes"].contains(r#""stable":true,"rhp_poles":0"#));
            Ok(())
        })
    }

    #[test]
    fn resonant_loop_passes_on_a_rising_crossing_and_growing_pair_fails() -> Result<()> {
        isolated(|| {
            let deck = "Resonant feedback
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a b 250
L1 b x 1m
C1 x 0 1n
Greturn p 0 x 0 1m
.tran 100n 1u
.stb Vprobe dec 20 10k 1meg
";
            // Swapping the reactances reverses the order of the two margins.
            // The critical crossing is falling for low-pass and rising for high-pass.
            let high_pass = deck.replace("L1 b x 1m\nC1 x 0 1n", "C1 b x 1n\nL1 x 0 1m");
            for (circuit, hz) in [(deck, 188_508.86), (high_pass.as_str(), 134_371.91)] {
                let report = measure(circuit, "1u", 4)?;
                assert_eq!(report.exit, Exit::Ok, "{:?}", report.diagnostics);
                assert_eq!(report.checks[0].reason.as_deref(), Some("PASS"));
                let text = &report.fields["stbtimes"];
                assert!(text.contains(r#""stable":true,"rhp_poles":0"#));
                assert!((values(text, "unity_gain_hz")?[0] - hz).abs() < 0.01);
                assert!((values(text, "phase_margin_deg")?[0] - 36.31457).abs() < 1e-4);
            }

            let unstable = LOOP.replace("Greturn p 0 z 0 8m", "Greturn p 0 z 0 20m");
            let report = measure(&unstable, "0", 1)?;
            assert_eq!(report.exit, Exit::Fail, "{:?}", report.diagnostics);
            assert_eq!(
                report.checks[0].reason.as_deref(),
                Some("STBTIMES_UNSTABLE")
            );
            let text = &report.fields["stbtimes"];
            assert!(text.contains(r#""stable":false,"rhp_poles":2"#));
            assert!(values(text, "phase_margin_deg")?[0] < 0.);
            Ok(())
        })
    }

    #[test]
    fn slewing_state_is_inconclusive_and_does_not_hide_later_settlement() -> Result<()> {
        isolated(|| {
            let report = measure(LOOP, "1.5u,300u", 4)?;
            assert_eq!(report.exit, Exit::Inconclusive, "{:?}", report.diagnostics);
            assert_eq!(report.checks[0].exit, Exit::Inconclusive);
            assert_eq!(report.checks[1].exit, Exit::Ok);
            let text = &report.fields["stbtimes"];
            let (early, late) = text.split_once(r#""time_s":3e-4"#).unwrap();
            assert!(early.contains(r#""settled":false,"status":"INCONCLUSIVE""#));
            assert!(early.contains(r#""reason_code":"ACTIMES_UNSETTLED""#));
            assert!(early.contains(r#""stb":null"#));
            assert!(!early.contains("unity_gain_hz"));
            assert!(late.contains(r#""settled":true,"status":"PASS""#));
            assert!(late.contains("gain_margin_db"));
            Ok(())
        })
    }

    #[test]
    fn both_deck_assertion_spellings_bind_before_the_stability_check() -> Result<()> {
        isolated(|| {
            for card in [".assert", ".biaschk"] {
                let deck = format!("{LOOP}{card} v(p) max=0.05\n");
                let report = measure(&deck, "300u", 1)?;
                assert_eq!(report.exit, Exit::Fail, "{:?}", report.diagnostics);
                let check = &report.checks[0];
                assert_eq!(check.kind, "assert");
                assert!(check.binding);
                assert_eq!(check.point, Some(0));
                assert_eq!(check.exit, Exit::Fail);
                assert_eq!(report.checks[1].exit, Exit::Ok);
            }
            Ok(())
        })
    }

    #[test]
    fn hidden_rhp_mode_fails_despite_positive_probe_margins() -> Result<()> {
        isolated(|| {
            let deck = format!("{LOOP}Gneg h 0 0 h 1m\nCh h 0 1n\n");
            let report = measure(&deck, "0", 1)?;
            assert_eq!(report.exit, Exit::Fail, "{:?}", report.diagnostics);
            let text = &report.fields["stbtimes"];
            assert!(text.contains(r#""settled":true,"status":"FAIL""#));
            assert_eq!(values(text, "rhp_poles")?, [1.]);
            assert!(values(text, "phase_margin_deg")?[0] > 0.);
            Ok(())
        })
    }

    #[test]
    fn ac_and_stb_share_kcl_roundoff_and_slew_diagnostics() -> Result<()> {
        isolated(|| {
            let deck = format!("{LOOP}Vrail rail 0 DC 12 AC 1\nRrail rail a 10m\nLrail a load 1n\nCrail load 0 100u\nRL load 0 100\n.ac lin 1 1k 1k\n");
            let times = "1.5u,300u";
            let stb = measure(&deck, times, 1)?;
            let args = [
                "--netlist",
                "loop.sp",
                "--actimes",
                times,
                "--probe",
                "v(load)",
            ];
            let error = sim::run(args.into_iter().map(String::from).collect()).unwrap_err();
            assert_eq!(outcome::classify(error.as_ref()), Exit::Inconclusive);
            let ac = outcome::report();
            for key in ["dv", "di", "equilibrium_distance", "g2_growth"] {
                let read = |s: &str| {
                    s.split(&format!(r#""{key}":"#))
                        .skip(1)
                        .map(|v| v.split([',', '}']).next().unwrap().to_string())
                        .collect::<Vec<_>>()
                };
                let actual = read(&stb.fields["stbtimes"]);
                assert_eq!(actual.len(), 2);
                assert_eq!(actual, read(&ac.fields["actimes"]));
            }
            assert_eq!(stb.checks[1].exit, Exit::Ok);
            Ok(())
        })
    }

    #[cfg(unix)]
    #[test]
    fn native_time_dependent_load_uses_the_snapshot_time() -> Result<()> {
        isolated(|| {
            // The fixture doubles its conductance at 1 s. The state is
            // identically zero, so a DC restamp cannot distinguish the loads.
            let source = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../zams-osdi/tests/osdi_mock/mock_time_resistor.c");
            assert!(Command::new("cc")
                .args(["-shared", "-fPIC"])
                .arg(source)
                .args(["-lm", "-o", "load.osdi"])
                .status()?
                .success());
            let deck = LOOP
                .replace("Iref 0 p PWL(0 0 1u 0 2u 1m)", "pre_osdi ./load.osdi")
                .replace("Rp p 0 1k", ".model load resistor\nNload p 0 load")
                .replace(".tran 100n 300u", ".tran 10m 2");
            let report = measure(&deck, "0.5,1.5", 4)?;
            assert_eq!(report.exit, Exit::Ok, "{:?}", report.diagnostics);
            let gm = values(&report.fields["stbtimes"], "gain_margin_db")?;
            assert_eq!(gm.len(), 2);
            for (actual, ratio) in gm.into_iter().zip([2_f64, 3.]) {
                assert!((actual - 20. * ratio.log10()).abs() < 1e-6);
            }
            Ok(())
        })
    }

    #[test]
    fn invalid_probe_and_invalid_times_cannot_pass() -> Result<()> {
        isolated(|| {
            let bad = measure(&LOOP.replace(".stb Vprobe", ".stb Vmissing"), "300u", 1)?;
            assert_eq!(bad.exit, Exit::Inconclusive, "{:?}", bad.diagnostics);
            let text = &bad.fields["stbtimes"];
            assert!(text.contains("STBTIMES_INVALID_PROBE"));
            assert!(text.contains(r#""stb":null"#));
            assert!(!text.contains("phase_margin_deg"));
            for times in ["300u,250u", "300u,300u", "301u"] {
                let report = measure(LOOP, times, 1)?;
                assert_eq!(report.exit, Exit::Input);
                assert_eq!(
                    report.fields["reason_code"],
                    quoted("ACTIMES_INVALID_RANGE")
                );
                assert!(!report.fields.contains_key("stbtimes"));
            }
            Ok(())
        })
    }
}
