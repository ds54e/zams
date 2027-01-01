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

fn scratch(label: &str) -> std::path::PathBuf {
    test_dir::create(label)
}

// Numerical tests need all samples, including those outside the stdout preview.
fn full_report(command: &mut std::process::Command) -> std::process::Output {
    let dir = scratch("full report");
    let path = dir.join("results.json");
    let mut output = command.arg("-o").arg(&path).output().unwrap();
    if output.status.success() {
        let body = std::fs::read_to_string(path).unwrap();
        assert_eq!(json::parse(&body)["schema"].string(), "zams.result/3");
        output.stdout = body.into_bytes();
    }
    std::fs::remove_dir_all(dir).unwrap();
    output
}

fn table(text: &str) -> json::Json {
    let doc = json::parse(text);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    let json::Json::Object(mut doc) = doc else {
        panic!("expected a report")
    };
    let json::Json::Array(mut runs) = doc.remove("runs").unwrap() else {
        panic!("expected runs")
    };
    assert_eq!(runs.len(), 1, "{text}");
    let json::Json::Object(mut point) = runs.remove(0) else {
        panic!("expected a point")
    };
    let table = point.remove("table").unwrap();
    assert!(matches!(table["truncated"], json::Json::False));
    table
}

#[path = "suite_l4_cli/analyses.rs"]
mod analyses;
#[path = "suite_l4_cli/autonomous_pnoise.rs"]
mod autonomous_pnoise;
#[path = "suite_l4_cli/autonomous_pss.rs"]
mod autonomous_pss;
#[path = "suite_l4_cli/characterization.rs"]
mod characterization;
#[path = "suite_l4_cli/comparator.rs"]
mod comparator;
#[path = "suite_l4_cli/delta_cli.rs"]
mod delta_cli;
#[path = "suite_l4_cli/flight_record.rs"]
mod flight_record;
#[path = "suite_l4_cli/four.rs"]
mod four;
#[path = "suite_l4_cli/frontend_dispatch.rs"]
mod frontend_dispatch;
#[path = "suite_l4_cli/hb_policy.rs"]
mod hb_policy;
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

    use super::json;

    struct Example(PathBuf);

    impl Example {
        fn new(files: &[&str]) -> Self {
            let example = Self(super::scratch("zams-example"));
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
            "link.zwf",
        ]);
        let victim = json::parse(&e.run(&[
            "wave",
            "soa",
            "link.zwf",
            "--probe",
            "v(victim)",
            "--limit",
            "0.1",
        ]));
        assert!((0.07..0.08).contains(&victim["peak_abs"].number()));
        let eye = json::parse(&e.run(&[
            "wave", "eye", "link.zwf", "--probe", "v(rx)", "--ui", "1e-9", "--cdr", "pll",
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
    use super::{json, scratch};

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
            Self(scratch("rf-periodic"))
        }

        fn write(&self, file: &str, text: &str) {
            fs::write(self.0.join(file), text).unwrap();
        }

        fn run(&self, args: &[&str], workers: &str) -> Output {
            let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
            if matches!(workers, "1" | "4") {
                command.env("RAYON_NUM_THREADS", workers);
            }
            command
                .current_dir(&self.0)
                .args(args)
                .args(["--threads", workers]);
            if args.contains(&"--json") {
                let mut out = super::full_report(&mut command);
                let text = String::from_utf8(out.stdout).unwrap();
                out.stdout = text
                    .replace(
                        &format!(r#""thread_count":{workers}"#),
                        r#""thread_count":1"#,
                    )
                    .replace(&format!(r#""threads":{workers}"#), r#""threads":1"#)
                    .into_bytes();
                out
            } else {
                command.output().unwrap()
            }
        }

        fn one_and_four(&self, args: &[&str], code: i32) -> Output {
            let one = self.run(args, "1");
            let four = self.run(args, "4");
            assert_eq!(one.status.code(), Some(code), "{args:?} {one:?}");
            assert_eq!(one.status, four.status);
            assert_eq!(one.stdout, four.stdout);
            assert_eq!(one.stderr, four.stderr);
            assert!(code == 0 || one.stdout.is_empty());
            one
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

    // Compare the entire CSV, including signed zeros and all retained harmonics.
    fn periodic_csv(deck: &str, probe: &str, args: &[&str]) -> String {
        let bench = Bench::new();
        bench.write("stage.sp", deck);
        let args = [args, &["--netlist", "stage.sp", "--probe", probe]].concat();
        String::from_utf8(bench.one_and_four(&args, 0).stdout).unwrap()
    }

    fn fundamental(csv: &str) -> (f64, f64) {
        let fields = numbers(csv.lines().nth(2).unwrap().split_once(',').unwrap().1);
        assert_eq!(fields[1], 1.);
        (fields[0], fields[3])
    }

    #[test]
    fn hb_constant_rail_and_steered_pair_keep_the_signal() {
        let stage = "PMOS stage
.model pm pmos level=1 vto=-0.5 kp=100u rs=0.1
Vref ref 0 0.9
E1 vdd 0 ref 0 2
Vin g 0 dc 1 sin(1 0.05 200meg)
M1 o g vdd vdd pm w=10u l=0.5u
RL o 0 3k
CL o 0 200f
.end";
        let args = ["hb", "--fund", "200meg", "--harmonics", "9"];
        let (_, peak) = fundamental(&periodic_csv(stage, "v(o)", &args));
        // Last-period .four from a 100 ns transient with a 5 ps step.
        assert!((peak - 0.071855876).abs() < 1e-7);
        // The same constraint must transmit an actual sub-ulp AC drive.
        let bench = Bench::new();
        bench.write(
            "weak.sp",
            &stage.replace("0 0.9", "0 sin(0.9 1e-20 200meg)"),
        );
        let args = [&args[..], &["--netlist", "weak.sp", "--probe", "v(o)"]].concat();
        let err = bench.one_and_four(&args, 4).stderr;
        assert!(String::from_utf8_lossy(&err).contains("retained AC rounds"));

        // A tiny explicit-time current at a resistor-biased base is
        // still a drive, even when it rounds away on both grids.
        bench.write(
            "weak.sp",
            "Explicit-time bias current
Vcc vcc 0 SIN(2 0.05 200meg)
Vb ref 0 0.8
Rb ref b 1k
B1 0 b I='1e-20*sin(2*pi*200meg*time)'
Q1 vcc b o q
Re o 0 1k
.model q npn(is=1e-16 bf=100 vaf=50)
.end",
        );
        let err = bench.one_and_four(&args, 3).stderr;
        assert!(String::from_utf8_lossy(&err).contains("time-invariant device laws"));

        let pair = "Steered pair
V1 b1 0 SIN(2.3 0.05 1meg) AC 0.05
Vcc vcc 0 5
V2 b2 0 1.3
Q1 out b1 t qn
Q2 o2 b2 t qn
R1 vcc out 2k
R2 vcc o2 2k
I1 t 0 0.8m
R3 out m 1k
C3 m 0 100p
.model qn NPN(is=1e-16 bf=100 vaf=50)
.end";
        let args = ["hb", "--fund", "1meg", "--harmonics", "9"];
        for deck in [
            pair.to_owned(),
            pair.replace("Vcc vcc 0 5", "Vref ref 0 2.5\nE1 vcc 0 ref 0 2"),
            pair.replace("R2 vcc o2 2k", "R2 vcc o2 2k\nR4 o2 m2 1k\nC4 m2 0 100p"),
            pair.replace("R2 vcc o2 2k", "L2 vcc o2 1u"),
        ] {
            for bias in ["1.1", "1.3", "1.4"] {
                let csv = periodic_csv(&deck.replace("1.3", bias), "v(out)", &args);
                assert!((fundamental(&csv).1 - 8.309e-6).abs() < 1e-9);
            }
        }

        // Vcc is fixed, but F1 feeds its AC load current back into o2.
        bench.write("weak.sp", &pair.replace(".end", "F1 0 o2 Vcc 1e-14\n.end"));
        let args = [&args[..], &["--netlist", "weak.sp", "--probe", "v(out)"]].concat();
        let err = bench.one_and_four(&args, 4).stderr;
        assert!(String::from_utf8_lossy(&err).contains("retained AC rounds"));
    }

    #[test]
    fn hb_zero_current_branches_preserve_driven_and_free_orbits() {
        let follower = "Emitter follower
Vcc vcc 0 2
Vin in 0 sin(.8 .1 1g)
Rs in b 50
Q1 vcc b o q
Re o 0 1k
Ce o 0 .1p
@branch
.model q npn(is=1e-16 bf=100 vaf=50 cje=50f cjc=20f tf=5p)
.end";
        let gate = "Unloaded gate
Vg in 0 sin(0.7 10m 100meg)
@branch
M1 d g 0 0 nm w=10u l=1u
Rd vdd d 5k
Vdd vdd 0 1.8
.model nm nmos level=1 vto=0.5 kp=300u lambda=0.1
.end";
        let tank = "LC oscillator
Vdd vdd 0 1.2
L1 op vdd 100n
C1 op 0 25p
R1 op vdd 1k
B1 op vdd i='-2m*v(op,vdd)+1m*pow(v(op,vdd),3)'
@branch
.end";
        // The two supply networks see no AC. At an insulated gate the
        // series inductor and a 1 ohm link both have zero voltage drop.
        for (deck, branch, replacement, probe, freq, order, peak) in [
            (
                follower,
                "Resr vcc d 0.1\nCdec d 0 1n",
                "",
                "v(o)",
                "1g",
                "9",
                0.07315156,
            ),
            (
                gate,
                "Lg in g 8n",
                "Rg in g 1",
                "v(d)",
                "100meg",
                "7",
                0.03336446,
            ),
            (
                tank,
                "Rz vdd z1 10\nLz z1 z2 1n\nCz z2 0 10p",
                "",
                "v(op)",
                "100meg",
                "9",
                1.15473662,
            ),
        ] {
            let mut args = vec!["hb", "--fund", freq, "--harmonics", order];
            if deck == tank {
                args.push("--autonomous");
            }
            let control = deck.replace("@branch", replacement);
            let deck = deck.replace("@branch", branch);
            let (hz, amp) = fundamental(&periodic_csv(&deck, probe, &args));
            let (ref_hz, ref_amp) = fundamental(&periodic_csv(&control, probe, &args));
            assert!((amp - peak).abs() < 1e-7 && (amp - ref_amp).abs() < 1e-9);
            assert!((hz - ref_hz).abs() < 1e-8 * ref_hz);
        }
    }

    #[test]
    fn hb_and_pss_certify_constant_charge_blocks_in_mixed_decks() {
        let stage = "Common source
Vd vdd 0 5
V1 in 0 SIN(1.3 0.2 1meg)
R1 in g 1k
M1 out g 0 0 nm w=20u l=2u
Rd vdd out 5k
.model nm nmos(level=1 vto=0.7 kp=100u tox=20n)
.tran 1n 1u
.end";
        let pss = ["pss", "--period", "1u"];
        let hb = ["hb", "--fund", "1meg", "--harmonics", "9"];
        for extra in [
            "Vy y 0 1\nB1 ref 0 V=v(y)*v(y)",
            "J1 vdd 0 s nj\nRs s 0 1k\n.model nj njf vto=-2 beta=1m",
        ] {
            let deck = stage.replace(".tran", &format!("{extra}\n.tran"));
            let csv = periodic_csv(&deck, "v(out)", &hb);
            assert!((fundamental(&csv).1 - 0.6).abs() < 1e-7);
            periodic_csv(&deck, "v(out)", &pss);
        }
        // A flat sample of an arbitrary feedback law still cannot
        // establish decay, even in a deck with an intrinsic gate pole.
        let bench = Bench::new();
        bench.write(
            "load.sp",
            &stage.replace(
                ".tran",
                "Cz z 0 1p\nBz z 0 I=if(v(in)>2,-v(z),v(z)/1k)\n.tran",
            ),
        );
        let args = [&hb[..], &["--netlist", "load.sp", "--probe", "v(out)"]].concat();
        let err = bench.one_and_four(&args, 5).stderr;
        assert!(String::from_utf8_lossy(&err).contains("StabilityUndecidable"));

        // The shunts cancel at out, but F1 can feed the individual
        // supply current back into that same charge equation.
        let shunts = "Balanced conductances
V1 in 0 1
Vclk clk 0 SIN(0 0.1 1meg)
G1 in out value={v(in,out)*(1m+if(v(clk)>2,2m,0))}
G2 out 0 value={v(out)*(1m-if(v(clk)>2,2m,0))}
C1 out 0 1n
.end";
        periodic_csv(shunts, "v(out)", &hb);
        bench.write("load.sp", &shunts.replace(".end", "F1 out 0 V1 1\n.end"));
        let err = bench.one_and_four(&args, 5).stderr;
        assert!(String::from_utf8_lossy(&err).contains("StabilityUndecidable"));

        for load in ["J1 out 0 0 nj", "R1 out 0 r='5k*(1+0.1*v(out))'"] {
            let deck = format!(
                "Quiet bias
Vck ck 0 sin(0 0.5 1meg)
Rck ck 0 1k
I1 0 out 0.1m
C1 out 0 100p
{load}
.model nj njf vto=-2 beta=1m lambda=0.01
.tran 5n 1u
.end"
            );
            let csv = periodic_csv(&deck, "v(out)", &pss);
            let bias = numbers(csv.lines().nth(1).unwrap())[1];
            assert!(
                bias > 0.
                    && csv
                        .lines()
                        .skip(1)
                        .all(|s| (numbers(s)[1] - bias).abs() < 1e-8)
            );
        }
        let buck = "Complementary switched conductances
Vin in 0 5
Vclk clk 0 pulse(0 1 100n 20n 20n .4u 1u)
G1 in sw value={v(in,sw)*(1e-6+(20-1e-6)*min(max((v(clk)-0.3)/0.4,0),1))}
G2 sw 0 value={v(sw)*(20-(20-1e-6)*min(max((v(clk)-0.3)/0.4,0),1))}
L1 sw out 10u
C1 out 0 10u
R1 out 0 2
.tran 5n 200u
.end";
        let csv = periodic_csv(buck, "v(out)", &pss);
        assert!(csv
            .lines()
            .skip(1)
            .all(|s| (1.9..2.2).contains(&numbers(s)[1])));
    }

    #[test]
    fn hb_and_pss_keep_the_drain_pole_across_a_series_ammeter() {
        let lna = "Common source LNA
Vin in 0 SIN(0 0.02 1g)
Rs1 in p1 50
Vdd vdd 0 1.8
Vb vb 0 0.8
Rb vb g 5k
C1 p1 g 100p
M1 d g s 0 nm w=100u l=0.5u
Rs s 0 5
RL vdd d 100
C2 d p2 100p
Rl2 p2 0 50
Vx d x 0
Cx x 0 0.2p
.model nm nmos level=1 vto=0.5 kp=200u lambda=0.05 cbd=20f cbs=20f
.tran 5p 1n
.end";
        for branch in ["Vx d x 0\nCx x 0", "Cx d 0", "Vx x d 0\nCx x 0"] {
            let deck = lna.replace("Vx d x 0\nCx x 0", branch);
            let hb = ["hb", "--fund", "1g", "--harmonics", "5"];
            let csv = periodic_csv(&deck, "v(p2)", &hb);
            assert!((fundamental(&csv).1 - 0.00776641).abs() < 1e-8);
            periodic_csv(&deck, "v(p2)", &["pss", "--period", "1n"]);
            periodic_csv(&deck, "v(p2)", &["pss", "--poincare", "--period", "1n"]);
        }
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

    fn first_value(csv: &str) -> f64 {
        let row = csv.lines().nth(1).unwrap();
        row.split(',').nth(1).unwrap().parse().unwrap()
    }

    #[cfg(unix)]
    impl Bench {
        fn compile_resistor(&self, defines: &[&str]) {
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
                .args(defines)
                .arg(mock)
                .args(["-lm", "-o"])
                .arg(self.0.join("model.osdi"))
                .status()
                .unwrap()
                .success());
        }
    }

    #[cfg(unix)]
    #[test]
    fn periodic_noise_uses_assembled_tnom_1878() {
        let bench = Bench::new();
        bench.compile_resistor(&["-DTNOM_NOISE"]);
        for (global, local, card, nominal) in [
            ("", "", "", 77.),
            (".options tnom=50", "", "", 50.),
            (".options tnom=50", ".options tnom=0", "", 0.),
            (".options tnom=50", ".options tnom=0", "tnom=77", 77.),
        ] {
            bench.write(
                "divider.sp",
                &format!(
                    "OSDI divider at 77 C
.subckt load p
{local}
.model dut resistor {card}
N1 p 0 dut
.ends
{global}
Vin in 0 sin(1 0.1 1meg)
R1 in out 1k
X1 out load
C1 out 0 1p
.temp 77
.tran 5n 2u
.end"
                ),
            );
            let g = 1e-3 + 1e-3 / (1. + 0.01 * (77. - nominal));
            let expected =
                4. * 1.380649e-23 * 350.15 * g / (g * g + (TAU * 1000001. * 1e-12).powi(2));
            for engine in [
                &["pss", "--period", "1u"][..],
                &["hb", "--fund", "1meg", "--harmonics", "4"],
            ] {
                let args = [
                    engine,
                    &[
                        "--pnoise",
                        "--frequency",
                        "1000001",
                        "--netlist",
                        "divider.sp",
                        "--osdi",
                        "model.osdi",
                        "--probe",
                        "v(out)",
                    ],
                ]
                .concat();
                let out = bench.one_and_four(&args, 0);
                let csv = std::str::from_utf8(&out.stdout).unwrap();
                let psd = first_value(csv);
                assert!(
                    (psd / expected - 1.).abs() < 1e-5,
                    "{args:?} {nominal} {csv}"
                );
            }
        }
    }

    #[test]
    fn two_tone_peak_limiter_is_unresolved_at_either_phase_1920() {
        let bench = Bench::new();
        for (a, b) in [(30, 45), (0, 0)] {
            let source = |law: &str| {
                format!(
                    "Two-tone peak test
V1 a 0 sin(0 0.5 1meg 0 0 {a})
V2 in a sin(0 0.5 1.01meg 0 0 {b})
R1 in 0 1k
B1 0 o I='{law}'
R2 o 0 1k
.end"
                )
            };
            let args = [
                "hb",
                "clip.sp",
                "--tones",
                "1meg,1.01meg",
                "--probe",
                "v(o)",
            ];
            // The clipped patch has radius 0.063 radians. The Newton grid
            // hits it zero or one times. Neither resolves the 1.59 mV IM3.
            bench.write("clip.sp", &source("1m*v(in)-5m*max(0,v(in)-0.999)/0.001"));
            for extra in [&[][..], &["--harmonics", "7"]] {
                let out = bench.one_and_four(&[&args[..], extra].concat(), 4);
                assert!(
                    String::from_utf8_lossy(&out.stderr).contains("QP HB truncation defect"),
                    "{out:?}"
                );
            }
            // Quadratic DC = A² and cubic IM3 = 3 A³/4 at either phase.
            bench.write("clip.sp", &source("1m*(v(in)+v(in)^2+v(in)^3)"));
            let out = bench.one_and_four(&args, 0);
            let csv = std::str::from_utf8(&out.stdout).unwrap();
            for (bin, expected) in [("\"v(o)\",0,0,", 0.25), ("\"v(o)\",2,-1,", 0.09375)] {
                let row = csv.lines().find(|line| line.starts_with(bin)).unwrap();
                close(
                    row.split(',').nth(6).unwrap().parse().unwrap(),
                    expected,
                    1e-12,
                );
            }
        }
    }

    #[test]
    fn bsim4_noise_selection_preserves_the_autonomous_tank_orbit() {
        let lib = super::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        if !lib.is_file() {
            return;
        }
        let lib = zams_api::clean_canonicalize(&lib).unwrap();
        let bench = Bench::new();
        let deck = "Cross-coupled BSIM4 tank
Vdd vdd 0 1.2
L1 vdd a 1n
L2 vdd b 1n
R1 vdd a 104
R2 vdd b 104
C1 a 0 0.8p
C2 b 0 0.8p
M1 a b t 0 nm w=20u l=0.13u nf=4
M2 b a t 0 nm w=20u l=0.13u nf=4
Rt t 0 100
Ik a b PWL(0 0 0.01n 0 0.02n 2m 0.05n 2m 0.06n 0)
.model nm nmos level=14 version=4.8 toxe=2.4n vth0=0.35 u0=0.04 rdsw=150 cgso=2e-10 cgdo=2e-10 tnoimod=1
.tran 0.5p 40n
.end";
        let common = [
            "--autonomous",
            "tank.sp",
            "--probe",
            "v(a,b)",
            "--fund",
            "5.4g",
            "--harmonics",
            "31",
            "--osdi",
            lib.to_str().unwrap(),
        ];
        let orbit = |deck: &str| {
            bench.write("tank.sp", deck);
            let args = [&["hb"][..], &common, &["--report", "summary"]].concat();
            let out = bench.one_and_four(&args, 0);
            let csv = std::str::from_utf8(&out.stdout).unwrap();
            let data = numbers(csv.lines().nth(1).unwrap().split_once("\",").unwrap().1);
            (data[0], data[2])
        };
        let (f0, a0) = orbit(&deck.replace("tnoimod=1", "tnoimod=0"));
        let (f1, a1) = orbit(deck);
        // Shooting gives 5.38960 GHz and 0.19430 V on one side of the tank.
        assert!((f1 - 5.38960e9).abs() < 1e5 && (a1 - 0.38860).abs() < 5e-4);
        assert!((f0 - f1).abs() < 2e3 && (a0 - a1).abs() < 1e-4);
        let args = [&["mc"][..], &common, &["--runs", "2", "--seed", "1"]].concat();
        let out = bench.one_and_four(&args, 0);
        let csv = std::str::from_utf8(&out.stdout).unwrap();
        assert_eq!(csv.lines().filter(|line| line.contains(",ok,")).count(), 2);
    }

    #[test]
    fn autonomous_phase_noise_requires_resolved_conversion_1922() {
        let bench = Bench::new();
        bench.write(
            "osc.sp",
            "LC with a quiet mixing input
L1 a 0 1u
C1 a 0 1n
B1 a 0 I=-200u*v(a)+200u*v(a)*v(a)*v(a)
Rn x 0 1k
B2 a 0 I=1m*v(x)*sin(20*v(a))
I0 a 0 PWL(0 0 1n 100u 50n 100u 51n 0)
.tran 0.1n 60u
.end",
        );
        let args = [
            "hb",
            "--autonomous",
            "osc.sp",
            "--probe",
            "v(a)",
            "--fund",
            "5.03meg",
            "--pnoise",
            "1k",
        ];
        let out = bench.one_and_four(&[&args[..], &["--ppv-out", "phase.csv"]].concat(), 5);
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("K=9") && error.contains("conversion energy outside band"),
            "{error}"
        );
        assert!(!bench.0.join("phase.csv").exists());
        let out = bench.one_and_four(
            &[
                &args[..],
                &["--harmonics", "31", "--noise-truncation-tol", "0.01"],
            ]
            .concat(),
            0,
        );
        let csv = std::str::from_utf8(&out.stdout).unwrap();
        let db = first_value(csv);
        // Mean of sin²(theta) sin²(20 A cos(theta)) for A=2/sqrt(3).
        assert!((db + 134.071).abs() < 0.01, "{csv}");
    }

    #[test]
    fn switch_settling_preserves_then_releases_nodesets_1971() {
        let bench = Bench::new();
        let latch = "Clocked latch in hold
Vdd vdd 0 1.8
Vck ck 0 1.8
Vckb ckb 0 0
Vd d 0 1.8
S1 d a ckb 0 sw
S2 fb a ck 0 sw
M1 qb a 0 0 nm w=1u l=0.2u
M2 qb a vdd vdd pm w=2u l=0.2u
M3 fb qb 0 0 nm w=1u l=0.2u
M4 fb qb vdd vdd pm w=2u l=0.2u
.model nm nmos(level=1 vto=0.5 kp=200u lambda=0.05)
.model pm pmos(level=1 vto=-0.5 kp=80u lambda=0.05)
.model sw sw(vt=0.9 vh=0.1 ron=100 roff=1g)
.nodeset v(a)=0
.tran 1n 20n
.end";
        let high = latch
            .replace("Vd d 0 1.8", "Vd d 0 0")
            .replace("v(a)=0", "v(a)=1.8 v(fb)=1.8 v(qb)=0");
        for (deck, a) in [(latch, 0.), (high.as_str(), 1.8)] {
            bench.write("hold.sp", deck);
            for mode in ["dc", "sim"] {
                let out =
                    bench.one_and_four(&[mode, "--netlist", "hold.sp", "--probe", "v(a),v(qb)"], 0);
                let csv = std::str::from_utf8(&out.stdout).unwrap();
                assert!(csv.lines().count() > 1);
                for row in csv.lines().skip(1) {
                    let values = numbers(row);
                    let [va, vb] = values[values.len() - 2..] else {
                        panic!("{row}")
                    };
                    assert!(
                        (va - a).abs() < 2e-6 && (vb - (1.8 - a)).abs() < 2e-6,
                        "{row}"
                    );
                }
            }
        }
    }

    #[test]
    fn hybrid_noise_requires_resolved_diffusion_1972() {
        let bench = Bench::new();
        let deck = "Filtered switch control
Vdd vdd 0 5
R1 vdd x 10k
C1 x 0 100n
Rf x xf 100
Cf xf 0 100p
S1 x 0 xf 0 sw
.model sw sw(ron=1k roff=1g vt=2.5 vh=1)
.tran 1u 20m uic
.end";
        bench.write("relax.sp", deck);
        let pss = [
            "pss",
            "--autonomous",
            "--poincare",
            "--netlist",
            "relax.sp",
            "--period",
            "1m",
            "--start",
            "10m",
        ];
        let noise = [&pss[..], &["--pnoise", "--frequency", "1"]].concat();
        // Both meshes resolve the period, but neither resolves the 10 ns pole.
        bench.one_and_four(&pss, 0);
        // At 1 us both meshes miss similar amounts of noise. At 100 ns
        // the two integrated diffusion coefficients disagree directly.
        for step in ["1u", "100n"] {
            bench.write("relax.sp", &deck.replace("1u", step));
            let out = bench.one_and_four(&noise, 4);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains("diffusion") && err.contains("step") && !err.contains("STABLE"),
                "{err}"
            );
        }
        // Increasing R preserves kT/C and brings the pole within the mesh.
        bench.write("relax.sp", &deck.replace("xf 100\n", "xf 10k\n"));
        let out = bench.one_and_four(&noise, 0);
        let row = numbers(
            std::str::from_utf8(&out.stdout)
                .unwrap()
                .lines()
                .nth(1)
                .unwrap(),
        );
        assert!((row[3] / 2.74e-14 - 1.).abs() < 0.02, "{row:?}");
    }

    #[test]
    fn adaptive_envelope_checks_between_carrier_samples_1973() {
        let bench = Bench::new();
        for (phase, threshold, k) in [(30, "0.997", "3"), (10, "0.997", "3"), (26, "0.9998", "7")] {
            let deck = format!(
                "Peak limiter
V1 in 0 SIN(0 1 1meg 0 0 {phase})
R1 in 0 1k
B1 0 o I='1m*v(in)-5m*max(0,v(in)-{threshold})/(1-{threshold})'
R2 o 0 1k
C2 o 0 1p
.tran 0.2n 10u 0 0.2n
.end"
            );
            bench.write("clip.sp", &deck);
            let args = [
                "rf",
                "--engine",
                "envlp",
                "--netlist",
                "clip.sp",
                "--probe",
                "v(o)",
                "--fund",
                "1meg",
                "--harmonics",
                k,
                "--pwl",
                "0,0.4;10u,1;40u,1",
                "--adaptive",
                "--stop",
                "40u",
            ];
            let out = bench.one_and_four(&args, 3);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(err.contains("harmonic truncation"), "{err}");
        }
    }

    #[test]
    fn autonomous_shooting_cannot_damp_a_growing_resonance_1974() {
        let bench = Bench::new();
        let deck = "10 MHz oscillator coupled to a 600 MHz tank
L1 x 0 0.253303u
C1 x 0 1n
B1 x 0 I='-1m*v(x)+0.33333m*v(x)**3'
Cc x z 1p
Lz z 0 0.7036n
Cz z 0 100p
Bz z 0 I='-2m*v(z)+2m*v(z)**3'
Ik 0 x PWL(0 0 1n 10m 2n 0)
.tran 1n 20u
.end";
        let args = [
            "pss",
            "--autonomous",
            "--netlist",
            "tank.sp",
            "--period",
            "100n",
            "--probe",
            "v(x)",
        ];
        bench.write("tank.sp", deck);
        for extra in [&[][..], &["--pnoise", "--frequency", "1k"]] {
            let out = bench.one_and_four(&[&args[..], extra].concat(), 4);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains("transverse Floquet") && err.contains("step"),
                "{err}"
            );
        }
        // Same resonance and step, but the parasitic conductance now dissipates energy.
        bench.write(
            "tank.sp",
            &deck.replace("Bz z 0 I='-2m*v(z)+2m*v(z)**3'", "Rz z 0 500"),
        );
        bench.one_and_four(&args, 0);
    }

    #[test]
    fn oscillator_mesh_checks_gain_and_diffusion_1923() {
        let bench = Bench::new();
        let verify = |axis, probe, period, quantity: &str| {
            let args = [
                "osc", "osc.sp", "--sens", axis, "--probe", probe, "--period", period,
            ];
            let failed = bench.one_and_four(&[&args[..], &["--intervals", "128"]].concat(), 4);
            let err = String::from_utf8_lossy(&failed.stderr);
            assert!(err.contains("N/2N") && err.contains(quantity), "{err}");
            let out = bench.one_and_four(&[&args[..], &["--json"]].concat(), 0);
            let json::Json::Object(mut doc) =
                json::parse(std::str::from_utf8(&out.stdout).unwrap())
            else {
                panic!("expected report")
            };
            let result = doc.remove("summary").unwrap();
            let cert = &result["certificate"];
            assert!(cert["ppv_samples"].number() > 256.);
            assert!(cert["mesh_relative_error"].number() <= 1e-3);
            result
        };
        // At unit radius the pulling term vanishes and df/dV = 1 MHz * 50 ppm/V.
        bench.write("osc.sp", "Quadrature oscillator with weak amplitude restoration
Vctrl c 0 1
Cx x 0 1n
Cy y 0 1n
Bx 0 x I=1u*(1-v(x)*v(x)-v(y)*v(y))*v(x)-.006283185307179586*v(y)*(1+50u*v(c)+.3*v(c)*(v(x)*v(x)+v(y)*v(y)-1))
By 0 y I=1u*(1-v(x)*v(x)-v(y)*v(y))*v(y)+.006283185307179586*v(x)*(1+50u*v(c)+.3*v(c)*(v(x)*v(x)+v(y)*v(y)-1))
.ic v(x)=1 v(y)=0
.tran 5n 20u uic
.end");
        let quad = verify("vctrl", "v(x)", "1u", "df0_dp");
        let gain = quad["sensitivities"].array()[0]["df0_dp"].number();
        assert!((gain / 50. - 1.).abs() < 1e-3, "{gain}");
        // L sensitivity is already resolved. The narrow noise gate alone
        // requires refinement to match the sinusoidal phase integral.
        bench.write(
            "osc.sp",
            "LC with gated noise
L1 a 0 1u
C1 a 0 1n
B1 a 0 I=-200u*v(a)+200u*v(a)*v(a)*v(a)
Rn x 0 1k
B2 a 0 I=1m*v(x)*exp(-(v(a)/0.05)^2)
I0 a 0 PWL(0 0 1n 100u 50n 100u 51n 0)
.tran 0.5n 60u
.end",
        );
        let gate = verify("l1", "v(a)", "198.7n", "diffusion_s");
        let c = gate["diffusion_s"].number();
        assert!((c / 1.0736e-22 - 1.).abs() < 1e-3, "{c}");
    }

    #[cfg(unix)]
    #[test]
    fn native_resistor_and_extracted_rc_set_the_orbit_and_noise() {
        let b = Bench::new();
        b.compile_resistor(&[]);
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
            let report = super::table(&bench.report(&[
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
                "--json",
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
    fn pss_poincare_pac_and_periodic_stb_accept_short_ramp_landings() {
        let b = Bench::new();
        // S2 lands on a distinct, simultaneous guard. The ramp crosses
        // 1.32 ns after a mesh point, just 6.73 uV above the prior sample.
        b.write(
            "ramp.sp",
            "Sense ramp
Vin in 0 dc 5 ac 1
Vramp r 0 pulse(0 50m 0 9.8u 0.1u 0.05u 10u)
Vcopy copy 0 pulse(0 50m 0 9.8u 0.1u 0.05u 10u)
Vp in x 0
S1 x out r 0 SW
S2 copy 0 copy 0 SW
R1 out 0 100
C1 out 0 1u
.model SW SW(vt=23.17m vh=0 ron=1 roff=1meg)
.stb Vp dec 5 1k 100k
.tran 10n 10u
.end",
        );
        let run = |args: &[&str]| {
            b.one_and_four(
                &[args, &["--netlist", "ramp.sp", "--period", "10u"]].concat(),
                0,
            )
        };
        let shot = run(&["pss", "--poincare", "--probe", "v(out)"]);
        let log = String::from_utf8(shot.stderr).unwrap();
        let lambda = log
            .split_once("STABLE lambda=")
            .unwrap()
            .1
            .split_once('+')
            .unwrap()
            .0;
        // Exact RC decay, with the switch closed from 4.54132 to 9.90366 us.
        let expected = (-5.36234_f64 * 1.01 - 4.63766 * 0.010001).exp();
        close(lambda.parse().unwrap(), expected, 2e-7);
        let pac = run(&[
            "pss",
            "--pac",
            "--source",
            "Vin",
            "--probe",
            "v(out)",
            "--frequency",
            "1k",
        ]);
        let csv = String::from_utf8(pac.stdout).unwrap();
        close(numbers(csv.lines().nth(1).unwrap())[3], 0.974864, 1e-5);
        let stb = run(&["stb", "--periodic"]);
        assert!(String::from_utf8_lossy(&stb.stdout).contains("tian_sideband_0"));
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
            let args = ["pss", "--pnoise", "--netlist", "rc.sp", "--engine", "hb"];
            if fmt == "json" {
                bench.report(&[&args[..], &["--json"]].concat())
            } else {
                bench.report(&args)
            }
        };
        let csv = run("csv");
        let mut lines = csv.lines();
        let report = super::table(&run("json"));
        let columns = ["frequency_hz", "output_psd", "units", "half_band_psd"];
        assert_eq!(lines.next().unwrap(), columns.join(","));
        assert_eq!(
            report["columns"]
                .array()
                .iter()
                .map(|column| column["name"].string())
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

#[path = "suite_l4_cli/thread_parity.rs"]
mod thread_parity;
