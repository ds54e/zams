//! Consolidated integration test suite `suite_l4_cli` (CI Stage 2).

#[cfg(unix)]
#[allow(dead_code)]
#[path = "support/executable.rs"]
mod executable;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;
#[allow(dead_code)]
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[allow(dead_code)]
#[path = "support/test_dir.rs"]
mod test_dir;

#[path = "support/result.rs"]
mod result;

#[path = "suite_l4_cli/analyses.rs"]
mod analyses;
#[path = "suite_l4_cli/autonomous_pnoise.rs"]
mod autonomous_pnoise;
#[path = "suite_l4_cli/autonomous_pss.rs"]
mod autonomous_pss;
#[path = "suite_l4_cli/comparator.rs"]
mod comparator;
#[path = "suite_l4_cli/delta_cli.rs"]
mod delta_cli;
#[path = "suite_l4_cli/four.rs"]
mod four;
#[path = "suite_l4_cli/help.rs"]
mod help;
#[path = "suite_l4_cli/k14_sens.rs"]
mod k14_sens;
#[path = "suite_l4_cli/large_signal.rs"]
mod large_signal;
#[path = "suite_l4_cli/mc_noise.rs"]
mod mc_noise;
#[path = "suite_l4_cli/measure.rs"]
mod measure;
#[path = "suite_l4_cli/opt_cli.rs"]
mod opt_cli;
#[path = "suite_l4_cli/osc.rs"]
mod osc;
#[path = "suite_l4_cli/periodic.rs"]
mod periodic;
#[path = "suite_l4_cli/rpc_stdio.rs"]
mod rpc_stdio;
#[path = "suite_l4_cli/v041_smoke.rs"]
mod v041_smoke;
#[path = "suite_l4_cli/why.rs"]
mod why;

mod examples {
    //! Run the public examples with only their shipped inputs in the working directory.
    use std::f64::consts::TAU;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::process::Command;

    use crate::json;

    struct Example(PathBuf);

    impl Example {
        fn new(files: &[&str]) -> Self {
            let example = Self(crate::test_dir::create("zams-example"));
            let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
            for file in files {
                fs::copy(source.join(file), example.0.join(file)).unwrap();
            }
            example
        }

        fn run(&self, args: &[&str]) -> String {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .args(args)
                .current_dir(&self.0)
                .env_remove("ZAMS_OSDI_DIR")
                .env_remove("ZAMS_SV_BACKEND")
                .env_remove("ZAMS_SV_BIN")
                .env_remove("XEZIM_BIN")
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{args:?}: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            String::from_utf8(out.stdout).unwrap()
        }
    }

    impl Drop for Example {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    fn numeric_rows(csv: &str) -> Vec<Vec<f64>> {
        csv.lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .map(|field| field.parse().unwrap())
                    .collect()
            })
            .collect()
    }

    #[test]
    fn divider_retraces_the_dc_sweep() {
        let e = Example::new(&["divider.sp"]);
        let csv = e.run(&["dc", "--netlist", "divider.sp", "--probe", "v(out)"]);
        assert_eq!(csv, "source_value,v(out)\n0,0\n2,1\n2,1\n1,0.5\n0,0\n");
    }

    #[test]
    fn hb_resolves_mixer_sidebands() {
        let e = Example::new(&["rf_mixer.sp"]);
        let csv = e.run(&[
            "hb",
            "--netlist",
            "rf_mixer.sp",
            "--probe",
            "v(out)",
            "--pac",
            "100k",
        ]);
        let rows = numeric_rows(&csv);
        assert_eq!(rows.len(), 5);
        for (row, sideband) in rows.iter().zip(-2_i32..=2) {
            assert_eq!(row[1], f64::from(sideband));
            assert_eq!(row[2], 1e5 + 1e6 * f64::from(sideband));
            let expected = if sideband.abs() == 1 { 0.5 } else { 0. };
            assert!((row[5] - expected).abs() < 1e-9);
        }
    }

    #[test]
    fn laplace_filter_matches_its_single_pole() {
        let e = Example::new(&["laplace_filter.sp"]);
        let csv = e.run(&["ac", "--netlist", "laplace_filter.sp", "--probe", "v(out)"]);
        let rows = numeric_rows(&csv);
        assert_eq!(rows.len(), 5);
        for row in rows {
            let wt = TAU * row[0] * 1e-6;
            assert!((row[3] - 1. / wt.hypot(1.)).abs() < 1e-9);
            assert!((row[4] + wt.atan().to_degrees()).abs() < 1e-6);
        }
    }

    #[test]
    fn lossless_pair_couples_into_the_victim_and_recovers_the_data_eye() {
        let e = Example::new(&["mtline_crosstalk.sp"]);
        e.run(&[
            "sim",
            "--netlist",
            "mtline_crosstalk.sp",
            "--probe",
            "v(rx),v(victim)",
            "--wave-out",
            "link.xwf2",
        ]);
        let victim = json::parse(&e.run(&[
            "wave",
            "soa",
            "link.xwf2",
            "--probe",
            "v(victim)",
            "--limit",
            "0.1",
        ]));
        assert!((0.07..0.08).contains(&victim["peak_abs"].number()));
        let eye = json::parse(&e.run(&[
            "wave",
            "eye",
            "link.xwf2",
            "--probe",
            "v(rx)",
            "--ui",
            "1e-9",
            "--cdr",
            "pll",
        ]));
        assert_eq!(eye["cdr"].string(), "pll");
        assert!(eye["locked_transitions"].number() >= 64.);
        assert_eq!(eye["lock_losses"].number(), 0.);
        assert!((eye["ui_hat"].number() / 1e-9 - 1.).abs() < 0.001);
        assert!((0.95e-9..=1.01e-9).contains(&eye["eye_width"].number()));
        assert!((0.49..0.51).contains(&eye["eye_height"].number()));
    }

    #[test]
    fn sar_converts_the_analog_input() {
        let e = Example::new(&["sar_cosim.sp", "sar_cosim.sv", "sar_cosim.json"]);
        let out = e.run(&[
            "cosim",
            "--netlist",
            "sar_cosim.sp",
            "--sv",
            "sar_cosim.sv",
            "--top",
            "sar",
            "--connect",
            "sar_cosim.json",
        ]);
        assert!(out.lines().any(|line| line == "SAR code 101"), "{out}");
    }

    #[test]
    fn simultaneous_copies_of_an_example_are_independent() {
        let first = Example::new(&["divider.sp"]);
        let second = Example::new(&["divider.sp"]);
        assert_ne!(first.0, second.0);
        drop(first);
        assert!(second.0.join("divider.sp").is_file());
    }
}

mod rf_periodic {
    //! End-to-end deck checks for RF, periodic shooting and stability.
    use crate::json;
    use crate::test_dir;

    use std::{
        f64::consts::TAU,
        fs,
        path::PathBuf,
        process::{Command, Output},
    };

    struct Bench(PathBuf);

    impl Drop for Bench {
        fn drop(&mut self) {
            fs::remove_dir_all(&self.0).unwrap();
        }
    }

    impl Bench {
        fn new() -> Self {
            Self(test_dir::create("rf-periodic"))
        }

        fn write(&self, file: &str, text: &str) {
            fs::write(self.0.join(file), text).unwrap();
        }

        fn run(&self, args: &[&str], workers: &str) -> Output {
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.0)
                .args(args)
                .args(["--threads", workers])
                .output()
                .unwrap()
        }

        fn compare(&self, args: &[&str], success: bool) -> Output {
            let serial = self.run(args, "1");
            let parallel = self.run(args, "20");
            for out in [&serial, &parallel] {
                if success {
                    assert_eq!(out.status.code(), Some(0), "{args:?} {out:?}");
                } else {
                    assert!(matches!(out.status.code(), Some(2..=4)), "{args:?} {out:?}");
                }
                assert_eq!(serial.status.code(), parallel.status.code());
                assert!(
                    !String::from_utf8_lossy(&out.stderr).contains("panicked"),
                    "{out:?}"
                );
            }
            assert_eq!(serial.stdout, parallel.stdout, "{args:?}");
            assert_eq!(serial.stderr, parallel.stderr, "{args:?}");
            serial
        }

        fn report(&self, args: &[&str]) -> String {
            String::from_utf8(self.compare(args, true).stdout).unwrap()
        }

        fn rejects(&self, args: &[&str], reason: &str) {
            let out = self.compare(args, false);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                out.stdout.is_empty() && err.contains("zams: ") && err.contains(reason),
                "{args:?} {out:?}"
            );
        }
    }

    fn numbers(line: &str) -> Vec<f64> {
        line.split(',').map(|s| s.parse().unwrap()).collect()
    }

    fn rf<'a>(engine: &'a str, f2: &'a str) -> [&'a str; 17] {
        [
            "rf",
            "--netlist",
            "test.sp",
            "--engine",
            engine,
            "--f1",
            "1meg",
            "--ip3",
            f2,
            "--rs",
            "40",
            "--rl",
            "80",
            "--start-dbm",
            "-36",
            "--stop-dbm",
            "-33",
        ]
    }

    #[test]
    fn ip3_with_a_dc_block_is_independent_of_supply() {
        let b = Bench::new();
        let deck = include_str!("sp/cubic.sp")
            .replace("P2 out ref", "P2 out 0")
            .replace(
                "Rout internal out 80",
                "Rout internal mid 80\nCblock mid out 1n",
            );
        // The divider 80 / (160 + 1/jwC) attenuates the IM3 and carrier
        // differently. The available input intercept shifts by half the dB difference.
        let transfer = |hz: f64| 20. * (160. / 160_f64.hypot(1. / (TAU * hz * 1e-9))).log10();
        let gain = 10. * 2_f64.log10() + transfer(1e6);
        let intercept = 10. * (1000_f64 * 4. / (9. * 80.)).log10();
        let lower = intercept + (transfer(1e6) - transfer(975e3)) / 2.;
        let upper = intercept + (transfer(1.025e6) - transfer(1.05e6)) / 2.;
        for engine in ["shooting", "qphb"] {
            let measure = |supply: &str| {
                b.write("test.sp", &deck.replace("0.7", supply));
                let csv = b.report(&rf(engine, "1.025meg"));
                let mut lines = csv.lines();
                let header: Vec<_> = lines.next().unwrap().split(',').collect();
                let row: Vec<_> = lines.next_back().unwrap().split(',').collect();
                let read = |key| {
                    row[header.iter().position(|&s| s == key).unwrap()]
                        .parse::<f64>()
                        .unwrap()
                };
                assert!((read("gain_db") - gain).abs() < 1e-9);
                assert!((read("iip3_dbm") - lower).abs() < 0.01);
                assert!((read("oip3_dbm") - (lower + gain)).abs() < 0.01);
                if engine == "qphb" {
                    assert!((read("iip3_upper_dbm") - upper).abs() < 0.01);
                }
                row.iter()
                    .filter(|v| !v.is_empty())
                    .map(|s| s.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            };
            let ground = measure("0");
            let biased = measure("5");
            assert_eq!(ground.len(), biased.len());
            for (a, b) in ground.into_iter().zip(biased) {
                assert!((a - b).abs() < 1e-7, "{engine} {a} vs {b}");
            }
        }
    }

    #[test]
    fn aliases_and_invalid_rf_cards_fail_before_output() {
        let b = Bench::new();
        let deck = include_str!("sp/cubic.sp");
        for engine in ["shooting", "qphb"] {
            b.write("test.sp", deck);
            for f2 in ["500k", "1.4999999999999998meg", "2.5meg", "3meg", "4meg"] {
                b.rejects(
                    &rf(engine, f2),
                    if engine == "shooting" {
                        "alias"
                    } else {
                        "overlap"
                    },
                );
            }
            for f2 in ["1meg", "2meg"] {
                b.rejects(&rf(engine, f2), "distinct");
            }
            for (card, reason) in [
                ("P2 out ref z0=-1", "invalid RF reference"),
                ("P2 out ref port=2 z0=", "missing RF port"),
                ("P2 out ref port=1", "unique"),
                ("P2 out ref 80\n.hb 1meg 0", "positive integer"),
                ("P2 out ref 80\nVx x 0 DC 0 SIN(0 1 1meg)", "DC bias"),
            ] {
                b.write("test.sp", &deck.replace("P2 out ref port=2 z0=19", card));
                b.rejects(&rf(engine, "1.025meg"), reason);
            }
            b.write("test.sp", deck);
            let mut bad = rf(engine, "1.025meg");
            bad[14] = "-10000";
            b.rejects(&bad, "unrepresentable RF drive");
        }
    }

    #[cfg(unix)]
    #[test]
    fn native_resistor_and_extracted_rc_set_the_orbit_and_noise() {
        let b = Bench::new();
        let mock = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
        assert!(Command::new("cc")
            .args([
                "-std=c11",
                "-shared",
                "-fPIC",
                "-DVERSION_04",
                "-DZERO_COLORED_PSD"
            ])
            .arg(mock)
            .args(["-lm", "-o"])
            .arg(b.0.join("model.osdi"))
            .status()
            .unwrap()
            .success());
        b.write(
            "test.sp",
            "Forced RC
.model dut resistor
N1 out 0 dut
Iin 0 out SIN(0 1m 1meg)
.tran 5n 1u
.pnoise v(out) LIN 3 100k 300k
.end",
        );
        b.write("load.dspf", "Rpex out 0 1k\nCpex out 0 100p\n");
        let common = [
            "--netlist",
            "test.sp",
            "--osdi",
            "model.osdi",
            "--parasitics",
            "load.dspf",
        ];
        let pss =
            b.report(&[&["pss", "--period", "1u", "--probe", "v(out)"][..], &common].concat());
        let samples: Vec<_> = pss.lines().skip(1).map(numbers).collect();
        // A uniform mesh under a hard 5 ns cap needs 201 intervals after rounding.
        assert_eq!(samples.len(), 202);
        assert!(samples.windows(2).all(|w| w[1][0] - w[0][0] <= 5e-9));
        let tau = 500. * 100e-12;
        let w = TAU * 1e6;
        let x = w * tau;
        for row in &samples {
            let (s, c) = (w * row[0]).sin_cos();
            assert!((row[1] - 0.5 * (s - x * c) / (1. + x * x)).abs() < 1e-5);
        }
        let noise = b.report(&[&["pss", "--pnoise", "--period", "1u"][..], &common].concat());
        // The mock's white PSD is 1e-18*(1+v²). Sum its period average
        // with the extracted resistor's Johnson noise before the RC filter.
        let density = 1e-18 * (1. + 0.125 / (1. + x * x)) + 4. * 1.380649e-23 * 300.15 / 1e3;
        assert_eq!(noise.lines().count(), 4);
        for (i, row) in noise.lines().skip(1).map(numbers).enumerate() {
            assert_eq!(row[0], (i + 1) as f64 * 1e5);
            let expected = density * 500_f64.powi(2) / (1. + (TAU * row[0] * tau).powi(2));
            assert!((row[1] / expected - 1.).abs() < 1e-5);
        }
    }

    #[test]
    fn pvt_expands_the_entire_tuning_curve_before_shooting_each_corner() {
        let b = Bench::new();
        // The restoring currents vanish at radius 0.7*sqrt(Vctrl), without
        // changing the phase velocity. Give each corner its own probe and grid.
        for corner in ["81", "64"] {
            let deck = include_str!("analysis/leeson_rlc.sp")
                .replace("tank", &format!("tank{corner}"))
                .replace(
                    "Rloss tank",
                    &format!("Vctrl{corner} ctrl 0 DC 1\nRloss tank"),
                )
                .replace("/0.49-1", "/0.49-v(ctrl)");
            b.write(&format!("{corner}.sp"), &deck);
            b.write(&format!("{corner}.dspf"), "Cextra quiet 0 1p\n");
        }
        let args = [
            "study",
            "pss",
            "--corner",
            "81={corner}.sp",
            "--corner",
            "64={corner}.sp",
            "--source",
            "Vctrl{corner}",
            "--probe",
            "v(tank{corner})",
            "--vctrl",
            "0.{corner},1.21",
            "--parasitics",
            "{corner}.dspf",
        ];
        let curve = |jobs| b.report(&[&args[..], &["--jobs", jobs]].concat());
        let csv = curve("1");
        assert_eq!(csv, curve("20"));
        let rows: Vec<_> = csv.lines().skip(1).map(numbers).collect();
        assert_eq!(rows.len(), 4);
        for (r, (name, v)) in rows
            .iter()
            .zip([(81., 0.81), (81., 1.21), (64., 0.64), (64., 1.21)])
        {
            assert_eq!((r[0], r[1]), (name, v));
            assert!((r[2] * TAU * (50e-9_f64 * 200e-12).sqrt() - 1.).abs() < 1e-3);
            assert!((r[3] - 1.4 * r[1].sqrt()).abs() < 1e-5);
            assert!((r[4] - r[3] / 2.).abs() < 1e-14);
            assert!(r[5].abs() < 0.01);
        }
        // A failing second corner must not leak the successful first curve.
        b.write(
            "64.sp",
            "Bad control\nVctrl64 ctrl 0 SIN(0 1 1k)\n.tran 1n 1u\n.end",
        );
        b.rejects(&args, "corner 64: expected an independent voltage source");
    }

    #[test]
    fn malformed_cards_and_late_readout_failures_leave_stdout_empty() {
        let b = Bench::new();
        let deck = "RC cell\nR1 a 0 1k\nR2 b 0 1k\nC1 a 0 1p\nC2 b 0 1p\nR3 a b 2k\n.tran 10p 1n\n";
        let pss = [
            "pss",
            "--netlist",
            "test.sp",
            "--period",
            "1n",
            "--probe",
            "v(a)",
        ];
        let noise = ["pss", "--pnoise", "--netlist", "test.sp", "--period", "1n"];
        let stb = ["stb", "--netlist", "test.sp", "--diff-probes", "Vp,Vn"];
        for (args, card, reason) in [
            (&pss[..], "I1 a 0 PWL(0 0 1)", "independent source"),
            (&pss, ".tran 0 1n", "invalid transient"),
            (&pss, ".hb auto probe=V()", "expected V("),
            (&noise, ".pnoise", "expected V("),
            (&noise, ".pnoise v(a) LIN 0 1 1", "positive integer"),
            (&noise, ".pnoise v(a) LIN 2 2 1", "frequency sweep"),
            (&noise, ".pnoise v(a) LIN 1 1 1 flicker=maybe", "flicker"),
            (&pss, "I1 a 0 PULSE(0)", "PULSE"),
            (&stb, ".stb Vp lin", "count"),
            (&stb, "Vp a p SIN(\nVn b n 0\n.stb Vp lin 1 1 1", "unclosed"),
        ] {
            b.write("test.sp", &format!("{deck}{card}\n.end"));
            b.rejects(args, reason);
        }
        b.write("test.sp", deck);
        for args in [&pss[..], &noise] {
            for option in ["--osdi", "--parasitics"] {
                b.rejects(&[args, &[option, "absent.file"]].concat(), "absent.file");
            }
        }
        b.rejects(
            &[&noise[..], &["--probe", "v(a)", "--frequency", "1k,-1"]].concat(),
            "PNoise frequency",
        );
    }

    fn close(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() <= tol, "{a} != {b}");
    }

    #[test]
    fn hb_envelope_iq_rotates_each_diode_detector_harmonic() {
        let bench = Bench::new();
        bench.write(
            "iq_rotation.sp",
            "* Bandlimited diode detector with carrier reference amplitude 10 V
.model dmod D(IS=1e-14 N=1 RS=100)
V1 in 0 SIN(0 10 10MEG)
Rs in n1 100
C1 n1 0 1n
D1 n1 out dmod
Cj n1 out 1n
Cload out 0 5n
Rload out 0 2k
.end",
        );
        let run = |iq: &str| {
            let report = json::parse(&bench.report(&[
                "hb",
                "--netlist",
                "iq_rotation.sp",
                "--fund",
                "1e7",
                "--harmonics",
                "31",
                "--envelope",
                "--dtau",
                "2e-7",
                "--iq",
                iq,
                "--probe",
                "v(out)",
                "--format",
                "json",
            ]));
            assert_eq!(report["rows"].array().len(), 3 * 32);
            report
        };
        // The rounded diagonal step is slightly below unity. Compare the full
        // spectrum against a real step of exactly the same magnitude.
        for (real, iq, degrees) in [
            ("0,0;1,0;1,0", "0,0;0,1;0,1", 90_f64),
            (
                "0,0;0.9999904099540154,0;0.9999904099540154,0",
                "0,0;0.7071,0.7071;0.7071,0.7071",
                45.,
            ),
        ] {
            let reference = run(real);
            let rotated = run(iq);
            let rows = rotated["rows"].array();
            let fundamental = &rows[2 * 32 + 1];
            close(fundamental.at(0), 4e-7, 1e-18);
            close(fundamental.at(8), 0.147745148, 2e-6);
            close(fundamental.at(9), -176.795702 + degrees, 1e-5);
            for (base, row) in reference["rows"].array().iter().zip(rows) {
                let (sin, cos) = (base.at(4) * degrees).to_radians().sin_cos();
                close(row.at(6), base.at(6) * cos - base.at(7) * sin, 1e-12);
                close(row.at(7), base.at(6) * sin + base.at(7) * cos, 1e-12);
                close(row.at(8), base.at(8), 1e-12);
            }
        }
    }

    #[test]
    fn pss_tank_ripple_is_independent_of_dc_inductor_current() {
        let run = |bias: f64| {
            let b = Bench::new();
            b.write(
                "test.sp",
                &format!(
                    "High Q parallel tank
Idc 0 out {bias}
Iac 0 out SIN(0 1n 159154943.09189534)
R1 out 0 100meg
L1 out 0 1u
C1 out 0 1p
.tran 1.227184630308513e-11 6.283185307179587e-9
.end"
                ),
            );
            let csv = b.report(&[
                "pss",
                "--netlist",
                "test.sp",
                "--period",
                "6.283185307179587e-9",
                "--probe",
                "i(l1)",
            ]);
            csv.lines()
                .skip(1)
                .map(|row| row.split_once(',').unwrap().1.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let reference = run(0.);
        // Rounded endpoints require an extra interval to stay under the step cap.
        assert_eq!(reference.len(), 514);
        assert!(reference[0].abs() > 1e-5);
        for dc in [0.5, 1.] {
            let biased = run(dc);
            assert_eq!(biased.len(), reference.len());
            close(biased[0], *biased.last().unwrap(), 1e-9);
            for (&actual, &ripple) in biased.iter().zip(&reference) {
                close(actual - dc, ripple, 1e-9);
            }
        }
    }

    #[test]
    fn sp_qphb_ip3_is_invariant_to_dc_supply_across_blocking_capacitor() {
        let sweep = |supply, gain, start, stop| {
            let b = Bench::new();
            b.write(
                "test.sp",
                &format!(
                    "AC coupled cubic amplifier
P1 in 0
Rin in 0 40
P2 out 0
Vdd ref 0 {supply}
Bamp internal ref V={gain}*v(in)-12*v(in)*v(in)*v(in)
Cblock internal cap 1u
Rout cap out 80
.end"
                ),
            );
            let csv = b.report(&[
                "sp",
                "--netlist",
                "test.sp",
                "--engine",
                "qphb",
                "--f1",
                "1meg",
                "--ip3",
                "1.025meg",
                "--rs",
                "40",
                "--rl",
                "80",
                "--start-dbm",
                start,
                "--stop-dbm",
                stop,
            ]);
            let row: Vec<_> = csv.lines().next_back().unwrap().split(',').collect();
            [4, 5, 6, 7, 10, 11, 12, 13].map(|i| row[i].parse::<f64>().unwrap())
        };
        let reference = sweep(0, "4", "-80", "-77");
        // Both input intercepts approach x_peak^2 = 4/9 at the matched input.
        for i in [4, 6] {
            close(
                reference[i],
                10. * (1000_f64 * 4. / (9. * 80.)).log10(),
                0.001,
            );
        }
        for (biased, grounded) in sweep(12, "4", "-80", "-77").into_iter().zip(reference) {
            close(biased, grounded, 1e-5);
        }
        // A control that reads the rail makes the same supply observable.
        let controlled = sweep(4, "(4+v(ref))", "-50", "-47");
        close(controlled[4] - reference[4], 10. * 2_f64.log10(), 0.001);
    }

    #[test]
    fn pnoise_hb_reports_thermal_rc_sweep_in_csv_and_json() {
        let bench = Bench::new();
        bench.write(
            "rc.sp",
            "Thermal RC
Vin in 0 SIN(0 0.01 1meg)
R1 in out 1k
C1 out 0 1n
.hb 1meg 2
.pnoise v(out) lin 3 100k 300k
.end",
        );
        let run = |fmt| {
            bench.report(&[
                "pss",
                "--pnoise",
                "--netlist",
                "rc.sp",
                "--engine",
                "hb",
                "--format",
                fmt,
            ])
        };
        let csv = run("csv");
        let mut lines = csv.lines();
        let report = json::parse(&run("json"));
        let columns = ["frequency_hz", "output_psd", "units", "half_band_psd"];
        assert_eq!(lines.next().unwrap(), columns.join(","));
        assert_eq!(report["schema_version"].number(), 1.);
        assert_eq!(
            report["columns"]
                .array()
                .iter()
                .map(json::Json::string)
                .collect::<Vec<_>>(),
            columns
        );
        let rows = report["rows"].array();
        assert_eq!(rows.len(), 3);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row.array().len(), columns.len());
            let hz = (i + 1) as f64 * 1e5;
            let expected = 4. * 1.380649e-23 * 300.15 * 1e3 / (1. + (TAU * hz * 1e-6).powi(2));
            assert_eq!(row.at(0), hz);
            assert_eq!(row.array()[2].string(), "V^2/Hz");
            // With no mixing the half-band truncation loses no power.
            for j in [1, 3] {
                close(row.at(j) / expected, 1., 2e-12);
            }
            assert_eq!(
                lines.next().unwrap(),
                format!("{hz},{},\"V^2/Hz\",{}", row.at(1), row.at(3))
            );
        }
        assert!(lines.next().is_none());
    }

    #[test]
    fn hbsp_reports_signed_one_port_rc_reflections() {
        let bench = Bench::new();
        bench.write(
            "rc.sp",
            "Matched shunt RC
Idrive out 0 SIN(0 1u 1meg)
Pin out 0 port=1 z0=50
R1 out 0 50
C1 out 0 1n
.hb 1meg 2
.end",
        );
        let csv = bench.report(&[
            "hb",
            "--netlist",
            "rc.sp",
            "--sp",
            "--sidebands",
            "-1,0,1",
            "--offsets",
            "100k",
        ]);
        let mut lines = csv.lines();
        let header: Vec<_> = lines.next().unwrap().split(',').collect();
        let frequencies = [-900_000_f64, 100_000., 1_100_000.];
        for output in frequencies {
            for input in frequencies {
                let row: Vec<_> = lines.next().unwrap().split(',').collect();
                assert_eq!(row.len(), header.len());
                let field = |name| row[header.iter().position(|&s| s == name).unwrap()];
                let value = |name| field(name).parse::<f64>().unwrap();
                assert_eq!(value("output_signed_hz"), output);
                assert_eq!(value("input_signed_hz"), input);
                assert_eq!(value("output_hz"), output.abs());
                assert_eq!(value("input_hz"), input.abs());
                let conjugated = |name| field(name).parse::<bool>().unwrap();
                assert_eq!(conjugated("output_conjugated"), output < 0.);
                assert_eq!(conjugated("input_conjugated"), input < 0.);
                // Gamma = (1 - Z0 Y)/(1 + Z0 Y) for Y = 1/Z0 + jwC.
                // The linear shunt cannot convert between sidebands.
                let x = if output == input {
                    TAU * output * 50. * 1e-9
                } else {
                    0.
                };
                close(value("real"), -x * x / (4. + x * x), 2e-12);
                close(value("imag"), -2. * x / (4. + x * x), 2e-12);
            }
        }
        assert!(lines.next().is_none());
    }
}

#[path = "suite_l4_cli/m49.rs"]
mod m49;
