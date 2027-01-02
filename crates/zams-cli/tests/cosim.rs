use std::{
    fs::{self, File},
    path::PathBuf,
    process::{Command, Output},
};
use zams_cli::zwf::Reader;

#[cfg(unix)]
#[path = "support/executable.rs"]
mod executable;

#[path = "support/ckp5.rs"]
mod ckp5;

#[path = "support/test_dir.rs"]
mod test_dir;

#[path = "cosim/retired.rs"]
mod retired;

#[path = "support/xezim.rs"]
mod xezim;

#[path = "cosim/xezim_rtl.rs"]
mod xezim_rtl;

#[path = "cosim/hdl_project.rs"]
mod hdl_project;

struct Bench(PathBuf);
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams cosim"))
    }
    // Satisfy discovery for tests that stop before compilation.
    fn version_only_xezim(&self) -> &'static str {
        #[cfg(unix)]
        {
            executable::write(
                &self.0.join("version-only"),
                include_str!("support/xezim_discovery.sh"),
            )
            .unwrap();
            "./version-only"
        }
        #[cfg(windows)]
        {
            self.put(
                "version-only.cmd",
                "@if %1==--no-cache (echo zams-rtl fc 08 04 f0& exit /b 0)\r\n@if not %1==-V exit /b 42\r\n@echo xezim version 0.12.0\r\n",
            );
            "./version-only.cmd"
        }
    }
    fn put(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap()
    }
    fn run(&self, args: &[&str]) -> Output {
        self.command(args).output().unwrap()
    }
    fn command(&self, args: &[&str]) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).args(args);
        for key in [
            "ZAMS_DIGITAL_BIN",
            "ZAMS_VERYL_RUNNER",
            "SV_BIN",
            "ZAMS_SV_BACKEND",
            "XEZIM_SV_BACKEND",
            "ZAMS_SV_BIN",
            "XEZIM_SV_BIN",
            "XEZIM_BIN",
        ] {
            cmd.env_remove(key);
        }
        cmd
    }
    fn cosim(&self, circuit: &str, extra: &[&str]) -> Output {
        self.cosim_top(circuit, "sar", extra)
    }
    fn cosim_top(&self, circuit: &str, top: &str, extra: &[&str]) -> Output {
        self.run(
            &[
                &[
                    "cosim",
                    "--netlist",
                    circuit,
                    "--sv",
                    "dut.sv",
                    "--top",
                    top,
                    "--connect",
                    "map.json",
                ][..],
                extra,
            ]
            .concat(),
        )
    }
    fn trajectory_hash(&self, backend: &str, exe: &str) -> String {
        let text = success(self.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                exe,
                "--threads",
                "1",
                "--no-wave",
            ],
        ));
        text.lines()
            .find_map(|line| line.strip_prefix("committed_trajectory_hash="))
            .expect("missing committed trajectory hash")
            .to_owned()
    }
    fn recording(&self, deck: &str, top: &str, id: &str, options: &[&str]) -> String {
        success(self.recording_output(deck, top, id, options))
    }
    fn recording_output(&self, deck: &str, top: &str, id: &str, options: &[&str]) -> Output {
        let wave = format!("{id}.zwf");
        let events = format!("{id}.events");
        let paths = ["--wave-out", &wave, "--event-log", &events];
        self.cosim_top(deck, top, &[options, &paths].concat())
    }
    fn deterministic_recording(&self, args: &[&str]) -> String {
        self.compare_recordings(
            &["--sv", "dut.sv", "--digital-backend", "icarus"],
            args,
            &["4"],
        )
    }

    fn compare_recordings(&self, sources: &[&str], args: &[&str], workers: &[&str]) -> String {
        self.compare_runs("dut.sp", &[sources, args].concat(), 0, workers)
    }

    // Compare every recorded float at 0 ULP, plus the events, trajectory
    // hash and scalar probes. Keep the final recording for the assertions.
    fn compare_runs(&self, deck: &str, args: &[&str], exit: i32, workers: &[&str]) -> String {
        let run = |n: &str| {
            let args = [
                &["cosim", deck, "--top", "sar", "--connect", "map.json"][..],
                args,
                &["--threads", n],
            ]
            .concat();
            let out = self
                .command(&args)
                .env("RAYON_NUM_THREADS", n)
                .output()
                .unwrap();
            (
                expect_code(out, exit),
                self.bytes("cosim.events"),
                self.bytes("cosim.zwf"),
            )
        };
        let reference = run("1");
        for n in workers {
            assert!(
                reference == run(n),
                "recording mismatch with {n} threads: {args:?}"
            );
        }
        reference.0
    }

    fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    fn wave(&self, file: &str) -> Reader<File> {
        Reader::open(File::open(self.0.join(file)).unwrap()).unwrap()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn success(out: Output) -> String {
    // A requested scalar without a value must still preserve the numeric
    // output of the other channels. Timing metrics can be nonbinding.
    let unresolved = String::from_utf8_lossy(&out.stdout).contains(" = unresolved")
        && String::from_utf8_lossy(&out.stderr).contains(": INCONCLUSIVE");
    expect_code(out, if unresolved { 5 } else { 0 })
}
fn expect_code(out: Output, code: i32) -> String {
    assert_eq!(
        out.status.code(),
        Some(code),
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}
fn column(wave: &mut Reader<File>, label: &str) -> Vec<f64> {
    let i = wave.labels().iter().position(|l| l == label).unwrap();
    wave.samples(i, 0..wave.rows()).unwrap()
}
fn code(wave: &mut Reader<File>, labels: [&str; 3]) -> u8 {
    labels
        .iter()
        .enumerate()
        .map(|(i, label)| {
            let v = *column(wave, label).last().unwrap();
            assert!(v == 0. || v == 1.);
            (v as u8) << i
        })
        .sum()
}
fn event_time_ps(stamp: &str) -> f64 {
    let (ps, frac) = stamp.split_once('.').unwrap();
    ps.parse::<f64>().unwrap() + u64::from_str_radix(frac, 16).unwrap() as f64 * 2f64.powi(-64)
}
fn edges(log: &[u8], port: &str) -> Vec<(f64, u8)> {
    std::str::from_utf8(log)
        .unwrap()
        .lines()
        .filter_map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            let t = event_time_ps(fields[0]);
            (t > 0. && fields[1] == "a2d" && fields[2] == port)
                .then(|| (t, fields[3].parse().unwrap()))
        })
        .collect()
}

mod boundary {
    use super::*;

    fn celox_available() -> bool {
        Command::new("zams-celox-cosim")
            .arg("--protocol")
            .output()
            .is_ok_and(|out| out.status.success())
    }

    fn repeat(b: &Bench, args: &[&str]) -> String {
        repeat_project(b, &["--sv", "dut.sv"], args)
    }

    fn repeat_project(b: &Bench, sources: &[&str], args: &[&str]) -> String {
        b.compare_recordings(sources, args, &["4", "8"])
    }

    fn icarus_1t_4t(b: &Bench, args: &[&str], exit: i32) -> String {
        let flags = ["dut.sv", "--digital-backend", "icarus"];
        b.compare_runs("s.sp", &[&flags[..], args].concat(), exit, &["4"])
    }

    pub(super) fn scalar(stdout: &str, name: &str) -> f64 {
        stdout
            .lines()
            .find_map(|s| s.strip_prefix(&format!("{name} = ")))
            .unwrap_or_else(|| panic!("missing {name} in {stdout}"))
            .parse()
            .unwrap()
    }

    fn reject(b: &Bench, args: &[&str], reason: &str) {
        for n in ["1", "4", "8"] {
            let mut options = [args, &["--threads", n]].concat();
            if args == ["--digital-backend", "xezim"] {
                options.extend(["--digital-bin", b.version_only_xezim()]);
            }
            let out = b.cosim("dut.sp", &options);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                out.status.code() == Some(3) && err.contains(reason),
                "{args:?}: {out:?}"
            );
        }
    }

    #[test]
    fn behavioral_jump_stays_inside_solved_levels_at_receiver_and_probes() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(input a, output reg q); initial q=0; always @(negedge a) q=1; endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}],
            "a2d":[{"port":"a","node":"o","vdiff_low":0.95,"vdiff_high":0.98,"ref_node":"0"}]}},
            "observe":{"probes":["o"]}}"#,
        );
        b.put(
            "dut.sp",
            "level source\nVdd vdd 0 3.3\nRq q 0 1meg\nV1 c 0 PULSE(0 1 1u 1u 1u 4u 20u)\n\
             B1 o 0 V={v(c)>0.681?3.3:1.0}\nR1 o 0 1k\n.tran 10n 20u\n\
             .meas tran hi max v(o)\n.meas tran lo min v(o)\n.end\n",
        );
        let out = repeat(&b, &["--digital-backend", "icarus", "--probe", "d(a),d(q)"]);
        assert!(edges(&b.bytes("cosim.events"), "a").is_empty(), "{out}");
        assert_eq!(scalar(&out, "d(a)"), 1.);
        assert_eq!(scalar(&out, "d(q)"), 0.);
        assert_eq!(scalar(&out, "hi"), 3.3);
        assert_eq!(scalar(&out, "lo"), 1.);
    }

    #[test]
    fn behavioral_jump_preserves_divider_receiver_levels() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(input a); endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"tap",
            "vdiff_low":0.475,"vdiff_high":0.49,"ref_node":"0"}]}},"observe":{"probes":["o","tap"]}}"#,
        );
        b.put(
            "dut.sp",
            "divider\nVdd vdd 0 3.3\nV1 c 0 PULSE(0 1 1u 1u 1u 4u 20u)\n\
             B1 o 0 V={v(c)>0.681?3.3:1.0}\nR1 o tap 1k\nR2 tap 0 1k\n.tran 10n 20u\n\
             .meas tran hi max v(tap)\n.meas tran lo min v(tap)\n.end\n",
        );
        let out = repeat(&b, &["--digital-backend", "icarus", "--probe", "d(a)"]);
        assert!(edges(&b.bytes("cosim.events"), "a").is_empty(), "{out}");
        assert_eq!(scalar(&out, "d(a)"), 1.);
        assert!((scalar(&out, "hi") - 1.65).abs() < 1e-12, "{out}");
        assert!((scalar(&out, "lo") - 0.5).abs() < 1e-12, "{out}");
    }

    #[test]
    fn gated_sine_keeps_the_interior_peak() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(input a); endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"o",
            "vdiff_low":0.95,"vdiff_high":0.99,"ref_node":"0"}]}}}"#,
        );
        b.put(
            "dut.sp",
            "gate\nVdd vdd 0 1\nVen en 0 PULSE(0 1 20n 1n 1n 900n 2u)\n\
             B1 o 0 V={v(en)>0.5?sin(6.283185307179586e6*time):0}\nR1 o 0 1k\n\
             .tran 17n 600n 0 17n\n.meas tran hi max v(o)\n.end\n",
        );
        let out = repeat(&b, &["--digital-backend", "icarus"]);
        assert_eq!(edges(&b.bytes("cosim.events"), "a").len(), 2, "{out}");
        assert!((scalar(&out, "hi") - 1.).abs() < 1e-5, "{out}");
    }

    fn with_unrelated_output() -> Bench {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(output reg q); initial begin q=0; #1000 q=1; end endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
        );
        b
    }

    #[test]
    fn projected_windows_keep_the_negative_turn_between_print_samples() {
        let b = with_unrelated_output();
        // The inverted sine reaches -1 V at 250 ns, between 17 ns samples.
        // Its peak-to-peak window ends before it crosses back through zero.
        b.put(
            "dut.sp",
            "gate\nVdd vdd 0 1\nRq q 0 1meg\nVen en 0 PULSE(0 1 20n 1n 1n 900n 2u)\n\
             B1 o 0 V={v(en)>0.5?sin(6.283185307179586e6*time):0}\nR1 o 0 1k\n\
             .tran 17n 600n 0 17n\n.meas tran lo min v(0,o) from=200n to=300n\n\
             .meas tran swing pp v(0,o) from=0 to=450n\n\
             .meas tran sample find v(0,o) at=251.5n\n.end\n",
        );
        let out = repeat(&b, &["--digital-backend", "icarus"]);
        assert!((scalar(&out, "lo") + 1.).abs() < 1e-5, "{out}");
        assert!((scalar(&out, "swing") - 1.).abs() < 1e-5, "{out}");
        let expected = -(std::f64::consts::TAU * 0.2515).sin();
        assert!((scalar(&out, "sample") - expected).abs() < 1e-12, "{out}");
    }

    #[test]
    fn unrelated_output_preserves_analog_transient_corrections() {
        let b = with_unrelated_output();
        for (circuit, expected) in [
            (
                "I1 0 o PULSE(-999.7u 1000.3u 0 10n 890n 50n 1u)\nR1 o 0 1meg\nC1 o 0 5n\n\
                 .ic v(o)=0\n.options method=be reltol=1e-8 vntol=1e-7 abstol=1e-12 trtol=1\n\
                 .tran 1u 11u 0 500p\n.meas tran final FIND v(o) AT=10u",
                &[("final", 527.9e-6)][..],
            ),
            (
                "V1 out 0 1\nR1 out 0 100k\nC1 out 0 100m\n\
                 .options method=trap reltol=1e-8 abstol=1e-15 vntol=1e-10 trtol=1\n\
                 .tran 10n 100u\n.meas tran imax max i(v1) from=10u\n.meas tran imin min i(v1) from=10u",
                &[("imax", -10e-6), ("imin", -10e-6)],
            ),
            (
                "V1 a 0 PULSE(0 1 1u .1u .2u 2u 5u)\nR1 b a 100\nC1 a 0 2n\n\
                 .tran 50n 10u 0 2n\n.meas tran c1 when v(a)=1 cross=1\n.meas tran c2 when v(a)=1 cross=2",
                &[("c1", 1.1e-6), ("c2", 6.1e-6)],
            ),
            (
                "V1 a 0 PULSE(0 1 10n 10n 10n 40n 100n)\nB1 o 0 V={v(a)>0.6?1:0}\nC1 o 0 10p\n\
                 .tran 1n 200n\n.meas tran x INTEG v(o) FROM=0 TO=100n",
                &[("x", 48e-9)],
            ),
        ] {
            b.put(
                "dut.sp",
                &format!("independent output\nVdd vdd 0 1\nRq q 0 1meg\n{circuit}\n.end\n"),
            );
            let out = repeat(&b, &["--digital-backend", "icarus"]);
            for &(name, value) in expected {
                assert!((scalar(&out, name) / value - 1.).abs() < 1e-3, "{out}");
            }
        }
    }

    #[test]
    fn loaded_output_keeps_euler_correction_on_independent_capacitor() {
        let b = with_unrelated_output();
        // A 1 mA linear ramp over 10 ns delivers exactly 5 pC. The live
        // bridge load belongs to a different component on the same mesh.
        b.put(
            "dut.sp",
            "independent ramp\nVdd vdd 0 1\nCq q 0 1p\nRq q 0 1meg\n\
             I1 0 o PWL(0 0 10n 1m)\nC1 o 0 10p\nR1 o 0 1e12\n\
             .options method=be\n.tran 1n 12n 0 1n\n.meas tran ramp find v(o) at=10n\n.end\n",
        );
        let out = repeat(&b, &["--digital-backend", "icarus", "--probe", "v(q)"]);
        assert!(scalar(&out, "v(q)") > 0.99, "{out}");
        assert!((scalar(&out, "ramp") - 0.5).abs() < 1e-8, "{out}");
    }

    fn check_physical_replay(b: &Bench, args: &[&str], cold: &str, threads: &str, cut: &str) {
        // Checkpoint runs add branch metadata and replay counters.
        // Compare all physical digests and scalars plus both files.
        fn results(out: &str) -> Vec<&str> {
            out.lines()
                .filter(|line| {
                    line.starts_with("committed_")
                        || line.starts_with("event_log_hash=")
                        || line.contains(" = ")
                })
                .collect()
        }
        let wave = b.bytes("cosim.zwf");
        let events = b.bytes("cosim.events");
        let file = format!("cut-{threads}-{cut}.ckp");
        for flags in [
            &["--save-at", &format!("{}ps", cut), "--save-state", &file][..],
            &["--restart", &file],
        ] {
            let result = b.cosim("dut.sp", &[args, &["--threads", threads], flags].concat());
            if flags[0] == "--save-at" {
                assert!(
                    String::from_utf8_lossy(&result.stderr)
                        .contains(&format!("saved cosim checkpoint at {cut} ps")),
                    "{result:?}"
                );
            }
            assert_eq!(results(&success(result)), results(cold), "{flags:?}");
            assert!(wave == b.bytes("cosim.zwf"), "{flags:?}");
            assert!(events == b.bytes("cosim.events"), "{flags:?}");
        }
    }

    #[test]
    fn adaptive_pad_and_sampling_switch_replay_bit_exactly() {
        for load in [
            "",
            "Ss hold vdd q 0 sw\n.model sw sw(ron=100 roff=1e12 vt=0.5 vh=0.05)\nCh hold 0 2p\nRh hold 0 10k",
        ] {
            let b = Bench::new();
            let hold = if load.is_empty() { "" } else { " v(hold)" };
            // The first checkpoint lands on an input crossing with no DUT
            // edit, so the adaptive controller still has its error history.
            b.put(
                "map.json",
                r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}],
                "a2d":[{"port":"sense","node":"a","ref_node":"0","vdiff_low":0.4,"vdiff_high":0.5}]}}}"#,
            );
            b.put(
                "dut.sv",
                "`timescale 1ps/1ps\nmodule sar(input sense, output reg q); initial begin q=0; #733 q=1; #1366 q=0; #809 q=1; end endmodule",
            );
            b.put(
                "dut.sp",
                &format!("adaptive RC\nVdd vdd 0 1\nRq q 0 1meg\n{load}\n\
                    Vin a 0 PWL(0 0 370p 1 2200p 0 4n 1)\nR1 a o 1k\nC1 o 0 1p\n\
                    .save v(o) v(q){hold}\n.tran 200p 5n\n.meas tran peak max v(o)\n.end\n"),
            );
            let probe = if load.is_empty() { "v(o)" } else { "v(o),v(hold)" };
            let args = ["--digital-backend", "icarus", "--wave-grid", "adaptive", "--probe", probe];
            let cold = repeat(&b, &args);
            assert!(scalar(&cold, "peak") > 0.5, "{cold}");
            if !load.is_empty() {
                assert!(scalar(&cold, "v(hold)") > 0.98, "{cold}");
            }
            for n in ["1", "4", "8"] {
                for cut in ["185", "733"] {
                    check_physical_replay(&b, &args, &cold, n, cut);
                }
            }
        }
    }

    #[test]
    fn forced_winding_starts_at_outgoing_voltage_before_receiver_sampling() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(input a); endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"b",
            "vdiff_low":0.64,"vdiff_high":0.65,"ref_node":"0"}]}}}"#,
        );
        // The zero coefficient folds to a scalar winding. Keep a live L(i)
        // too. At 1 mA its variation is at most 1 ppm (< 1 uV at the peak).
        for law in [
            "L='100u*(1+0.001*i(L1))'",
            "L='100u*(1+0*i(L1))'",
            "100u",
            "flux='100u*x'",
        ] {
            b.put(
                "dut.sp",
                &format!(
                    "choke\nVdd vdd 0 1\nI1 0 b SIN(0 1m 1meg)\nL1 b x {law}\nR1 x 0 50\n\
                          .tran 1n 2u\n.meas tran mx max v(b)\n.end\n"
                ),
            );
            let out = repeat(&b, &["--digital-backend", "icarus"]);
            let peak = 0.05_f64.hypot(std::f64::consts::TAU * 0.1);
            let edges = edges(&b.bytes("cosim.events"), "a");
            assert!(
                edges.is_empty() && (scalar(&out, "mx") - peak).abs() < 1e-5,
                "{law}: {edges:?} {out}"
            );
        }
    }

    #[test]
    fn nonlinear_winding_uses_the_biased_inductance_at_startup() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(input a); endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"b",
            "vdiff_low":0.86,"vdiff_high":0.87,"ref_node":"0"}]}}}"#,
        );
        // I runs from 0 to 2 mA, L from 100 to 140 uH. At the outgoing
        // limit itself L is already 20% above the zero-bias value.
        b.put(
            "dut.sp",
            "choke\nVdd vdd 0 1\nI1 0 b SIN(1m 1m 1meg)\n\
             L1 b x L='100u*(1+200*i(L1))'\nR1 x 0 50\n.tran 1n 2u\n\
             .meas tran early find v(b) at=1n\n.end\n",
        );
        let out = repeat(&b, &["--digital-backend", "icarus"]);
        let phase = std::f64::consts::TAU * 1e-3;
        let current = 1. + phase.sin();
        let voltage =
            0.05 * current + std::f64::consts::TAU * 0.1 * (1. + 0.2 * current) * phase.cos();
        assert!((scalar(&out, "early") - voltage).abs() < 1e-5, "{out}");
        assert!(edges(&b.bytes("cosim.events"), "a").is_empty(), "{out}");
    }

    #[test]
    fn ramp_derivative_at_modulation_delay_uses_incoming_slope() {
        let b = with_unrelated_output();
        for (source, delay) in [
            ("SFFM(0 1 1 0 1 1.3u 0 90)", "1.3"),
            ("AM(1 0 1k 1meg 0 0.7u)", "0.7"),
        ] {
            b.put(
                "dut.sp",
                &format!("ramp\nVdd vdd 0 1\nRq q 0 1meg\nV2 b 0 PWL(0 0 10u 10)\nR2 b 0 1k\n\
                          V1 a 0 {source}\nR1 a 0 1k\n.tran 100n 10u\n\
                          .meas tran da deriv v(b) at={delay}u\n.meas tran dw deriv v(b) when v(b)={delay}\n\
                          .meas tran early deriv v(b) at=1.2u\n.end\n"),
            );
            let out = repeat(&b, &["--digital-backend", "icarus"]);
            for name in ["da", "dw", "early"] {
                assert!((scalar(&out, name) - 1e6).abs() < 1., "{source}: {out}");
            }
        }
    }

    #[test]
    fn modulation_delay_rejects_derivative_of_a_real_jump() {
        let b = with_unrelated_output();
        b.put(
            "dut.sp",
            "jump\nVdd vdd 0 1\nRq q 0 1meg\nV1 a 0 SFFM(0 1 1 0 1 1.3u 0 90)\n\
             R1 a 0 1k\n.tran 100n 10u\n.meas tran da deriv v(a) at=1.3u\n.end\n",
        );
        let out = b.compare_runs(
            "dut.sp",
            &["dut.sv", "--digital-backend", "icarus"],
            5,
            &["4", "8"],
        );
        assert!(out.contains("da = unresolved"), "{out}");
    }

    #[test]
    fn modulation_delays_are_local_to_each_island() {
        let b = with_unrelated_output();
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"islands":{"x":"dut.sp","y":"other.sp"},
            "ports":{"d2a":[{"port":"q","node":"x.q"}]}}}"#,
        );
        for (file, source, delay, name, end) in [
            ("dut.sp", "SFFM(0 1 1 0 1 1.3u 0 90)", "1.3u", "dx", 10),
            ("other.sp", "AM(1 0 1k 1meg 0 0.7u)", "0.7u", "dy", 20),
        ] {
            b.put(file, &format!("ramp\nVdd vdd 0 1\nRq q 0 1meg\nV2 b 0 PWL(0 0 10u {end})\nR2 b 0 1k\n\
                V1 a 0 {source}\nR1 a 0 1k\n.tran 100n 10u\n.meas tran {name} deriv v(b) at={delay}\n.end\n"));
        }
        let out = repeat(&b, &["--digital-backend", "icarus"]);
        assert!((scalar(&out, "x.dx") - 1e6).abs() < 1., "{out}");
        assert!((scalar(&out, "y.dy") - 2e6).abs() < 1., "{out}");
    }

    const LOAD_SWITCH: &str =
        "PMOS load switch\nVdd vdd 0 1.8\nMp out gp vdd vdd pm w=100u l=0.5u\n\
        .model pm pmos level=1 vto=-0.5 kp=80u\nCout out 0 1n\nRl out 0 1meg\n";

    #[test]
    fn released_dc_logic_pin_reports_load_switch_startup() {
        let b = Bench::new();
        // An analog input precludes assuming the initial word is independent
        // of the released solution. A second pad has no storage of its own.
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps\nmodule sar(input a, output wire gp, output wire q); assign gp=a; assign q=1; endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"gp","node":"gp"},{"port":"q","node":"q"}],
                "a2d":[{"port":"a","node":"out"}]}}}"#,
        );
        b.put(
            "dut.sp",
            &format!("{LOAD_SWITCH}Rq q aux 1meg\nRaux aux 0 1meg\n.tran 1n 1u\n.end\n"),
        );
        let out = b.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                "icarus",
                "--no-wave",
                "--probe",
                "v(out)",
            ],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(err.matches("COSIM-DC-RELEASED").count(), 1, "{out:?}");
        assert!(err.contains("logic pins gp were released"), "{out:?}");
        assert!(scalar(&success(out), "v(out)") > 1.79);
    }

    #[test]
    fn open_loop_logic_sets_the_load_switch_operating_point() {
        let b = Bench::new();
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"gp","node":"gp"}]}}}"#,
        );
        b.put(
            "dut.sp",
            &format!("{LOAD_SWITCH}.tran 1n 1u\n.meas tran first find v(out) at=0\n.end\n"),
        );
        for bit in [0, 1] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1ps\nmodule sar(output wire gp); assign gp=1'b{bit}; endmodule"
                ),
            );
            let args = ["--digital-backend", "icarus", "--probe", "v(out),v(gp)"];
            let out = b.cosim("dut.sp", &args);
            assert!(
                !String::from_utf8_lossy(&out.stderr).contains("COSIM-DC-RELEASED"),
                "{out:?}"
            );
            let cold = success(out);
            assert_eq!(repeat(&b, &args), cold);
            if bit == 1 {
                check_physical_replay(&b, &args, &cold, "1", "0");
            }
            for name in ["first", "v(out)"] {
                let v = scalar(&cold, name);
                if bit == 0 {
                    assert!((1.79..=1.8).contains(&v), "{cold}");
                } else {
                    assert!(v.abs() < 5e-6, "{cold}");
                }
            }
        }
    }

    #[test]
    fn explicit_or_matching_dc_and_isolated_pads_are_silent() {
        let b = Bench::new();
        for (drive, load, bias) in [
            ("1", r#","pull_up_ohm":10000"#, ""),
            ("1", r#","pull_down_ohm":10000"#, ""),
            ("1", "", "Rbias gp vdd 10k"),
            ("1", "", ".ic v(gp)=1.8"),
            ("1", "", ".ic v(out)=0.4"),
            ("0", "", ""),
            ("z", "", ""),
        ] {
            b.put("dut.sv", &format!("`timescale 1ps/1ps\nmodule sar(input a, output wire gp, output wire q); assign gp=1'b{drive}; assign q=1; endmodule"));
            b.put("map.json", &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"d2a":[{{"port":"gp","node":"gp"{load}}},{{"port":"q","node":"q"}}],
                "a2d":[{{"port":"a","node":"out"}}]}}}}}}"#));
            b.put(
                "dut.sp",
                &format!(
                    "{LOAD_SWITCH}Rq q aux 1meg\nRaux aux 0 1meg\n{bias}\n.tran 1n 10n\n.end\n"
                ),
            );
            let out = b.cosim(
                "dut.sp",
                &[
                    "--digital-backend",
                    "icarus",
                    "--no-wave",
                    "--probe",
                    "v(out)",
                ],
            );
            assert!(
                !String::from_utf8_lossy(&out.stderr).contains("COSIM-DC-RELEASED"),
                "{drive} {load} {bias}: {out:?}"
            );
            success(out);
        }
    }

    #[test]
    fn auto_connect_binds_named_return_supply() {
        let b = Bench::new();
        for (name, supply, load) in [
            ("vss", "Vdd vdd 0 1\nVss vss 0 0", "Rq q 0 1k"),
            ("gnd", "Vdd vdd gnd 1", "Rq q 0 1k"),
            ("gnd", "Vdd vdd 0 1", "Rq q GND 1k"),
        ] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1ps\nmodule sar(input vdd, input {name}, input a, output q);\n\
                    assign q=(vdd & ~{name}) ? a : 1'bx; endmodule"
                ),
            );
            b.put(
                "dut.sp",
                &format!("buffer\n{supply}\nVa a 0 1\n{load}\n.tran 10p 1n\n.end\n"),
            );
            b.put(
                "map.json",
                r#"{"schema_version":3,"structure":{"auto_connect":true}}"#,
            );
            let out = repeat(&b, &["--digital-backend", "icarus", "--probe", "v(q),d(q)"]);
            assert_eq!(scalar(&out, "d(q)"), 1., "{out}");
            assert!((scalar(&out, "v(q)") - 1000. / 1050.).abs() < 1e-5, "{out}");
        }
        b.put(
            "dut.sp",
            "gnd in title only\nVdd vdd 0 1\nVa a 0 1\nRq q 0 1k\n.tran 10p 1n\n.end\n",
        );
        reject(
            &b,
            &["--digital-backend", "icarus"],
            r#""unmatched","port":"gnd""#,
        );
    }

    #[test]
    fn bare_defines_have_numeric_values_in_cli_and_filelists() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "macros\nVdd vdd 0 1\nR0 q0 0 1k\nR1 q1 0 1k\nR2 q2 0 1k\n.tran 1p 5p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","nodes":["q0","q1","q2"]}]}}}"#,
        );
        b.put("project.f", "+define+EXTRA dut.sv\n");
        b.put(
            "dut.sv",
            "module sar(output logic [2:0] q);
             `ifdef EMPTY
             assign q = (`LANES + 3'd0) + (`EXTRA + 3'd0) + `OFFSET `EMPTY;
             `endif
             endmodule",
        );
        let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
        peers.extend(xezim::binary().map(|bin| ("xezim", bin)));
        if celox_available() {
            peers.push(("celox", "zams-celox-cosim".into()));
        }
        for (backend, bin) in peers {
            b.compare_recordings(
                &[
                    "-f",
                    "project.f",
                    "-D",
                    "LANES",
                    "--define",
                    "OFFSET=2",
                    "-D",
                    "EMPTY=",
                ],
                &[
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                ],
                &["4"],
            );
            let mut wave = b.wave("cosim.zwf");
            assert_eq!(
                code(&mut wave, ["d(q[0])", "d(q[1])", "d(q[2])"]),
                4,
                "{backend}"
            );
        }
    }

    #[test]
    fn verilator_package_delay_and_clocking_skew_across_files() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "clock\nVdd vdd 0 1\nRclk clk 0 1k\n.tran 1p 50p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"clk","node":"clk"}]}}}"#,
        );
        b.put("project.f", "params.sv dut.sv\n");
        b.put(
            "params.sv",
            "timeprecision 1ps;
             `default_nettype none
             `define FOO
             package my_pkg;
               timeunit 1ps;
               localparam real T_HALF = 20.5;
             endpackage
             `default_nettype wire\n",
        );
        for (backend, bin) in sv_compilers() {
            // Icarus has no clocking blocks and needs parentheses around a
            // package-scoped delay.
            let (clocking, half) = if backend == "icarus" {
                ("", "(my_pkg::T_HALF)")
            } else {
                (
                    "default clocking cb @(posedge clk);
                   default input #1step output #0;
                 endclocking
                 clocking cb2 @(posedge clk);
                   default input #1ns output #T_SKEW;
                   input #0.5 clk;
                 endclocking",
                    "my_pkg::T_HALF",
                )
            };
            b.put(
                "dut.sv",
                &format!(
                    "module sar(output logic clk);
                       timeunit 1ps; timeprecision 1ps;
                       parameter T_SKEW = 1;
                       assign implicit_net = clk;
                       {clocking}
                       initial begin clk = 0; forever #{half} clk = ~clk; end
                     endmodule"
                ),
            );
            b.compare_recordings(
                &["-f", "project.f", "-D", "FOO"],
                &native(backend, &bin, &["--tick", "100fs"]),
                &["4"],
            );
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            let changes: Vec<_> = log
                .lines()
                .filter(|line| line.contains("\td2a\tclk\t"))
                .collect();
            // Xezim 0.12 keeps the 0.5 ps of a package-scoped delay instead of
            // rounding it to the 1 ps precision of the module.
            let half = if backend == "xezim" { 205 } else { 210 };
            let expected = [(0, 0), (half, 1), (2 * half, 0)]
                .map(|(tick, bit)| format!("{tick}.0000000000000000\td2a\tclk\t{bit}"));
            assert_eq!(changes, expected, "{backend}");
        }
    }

    #[test]
    fn verilator_preserves_header_parameters_and_rounds_absolute_delays() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "delays\nVdd vdd 0 1\nRq q 0 1k\nRr r 0 1k\n.tran 10p 2n\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"},
            {"port":"r","node":"r"}]}}}"#,
        );
        b.put(
            "dut.sv",
            "`timescale 1ns/1ps
             package p; endpackage
             module dut import p::*; #(parameter real D = 1.5) (output logic q); initial begin q = 0; #(D) q = 1; end endmodule
             module sar(output wire q, output logic r);
               dut u(q);
               initial begin r = 0; #20.5ps r = 1; end
             endmodule",
        );
        for (backend, bin) in sv_compilers() {
            b.compare_recordings(
                &["dut.sv"],
                &native(backend, &bin, &["--tick", "100fs", "--probe", "d(q),d(r)"]),
                &["4"],
            );
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            for (port, tick) in [("q", 15000), ("r", 210)] {
                let key = format!("\td2a\t{port}\t");
                let changes = log.lines().filter(|line| line.contains(&key));
                let expected =
                    [(0, 0), (tick, 1)].map(|(t, bit)| format!("{t}.0000000000000000{key}{bit}"));
                assert!(changes.eq(expected), "{port}: {log}");
            }
        }
    }

    #[test]
    fn verilator_rounds_each_delay_at_its_own_precision() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "clocks\nVdd vdd 0 1\nRa a 0 1k\nRb b 0 1k\nRc c 0 1k\n.tran 1p 700p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"a","node":"a"},
            {"port":"b","node":"b"},{"port":"c","node":"c"}]}}}"#,
        );
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps
             module sar(output logic a, output wire b, c);
                initial begin
                  a = 0;
                  #(19.5:20.5:21.5) a = ~a;
                  forever #20.5 a = ~a;
                end
                ns_clock #(.D(0.03125)) u(b);
                fine_clock v(c);
             endmodule
             module ns_clock #(parameter real D = 1.0)(output logic q);
                timeunit 1ns; timeprecision 1ps;
                initial begin q = 0; forever #(D) q = ~q; end
             endmodule
             `timescale 1ps/1fs
             module fine_clock(output logic q);
                initial begin q = 0; forever #20.5 q = ~q; end
             endmodule",
        );
        for (backend, bin) in sv_compilers() {
            b.compare_recordings(
                &["dut.sv"],
                &native(backend, &bin, &["--tick", "100fs"]),
                &["4"],
            );
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            // Check every edge through the eleventh rise, in 100 fs ticks.
            for (port, half) in [("a", 210), ("b", 310), ("c", 205)] {
                let key = format!("\td2a\t{port}\t");
                let changes = log.lines().filter(|line| line.contains(&key));
                let expected = (0..=21)
                    .map(|i| format!("{}.0000000000000000\td2a\t{port}\t{}", i * half, i % 2));
                assert!(changes.take(22).eq(expected), "{port}: {log}");
            }
        }
    }

    #[test]
    fn verilator_rounds_intra_assignment_continuous_and_net_delays() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "delays\nVdd vdd 0 1\nRq q 0 1k\nRy y 0 1k\nRn n 0 1k\nRyf yf 0 1k\nRnf nf 0 1k\n.tran 10p 9n\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"d2a":[
            {"port":"q","node":"q"},{"port":"y","node":"y"},{"port":"z","node":"n"},
            {"port":"yf","node":"yf"},{"port":"zf","node":"nf"}]}}}"#,
        );
        for (backend, bin) in sv_compilers() {
            // Icarus 12 accepts the delay only on the assignment.
            let nets = if backend == "icarus" {
                "wire n, nf; assign #1.5 n = y; assign #0.0625 nf = yf;"
            } else {
                "wire #1.5 n; assign n = y; wire #0.0625 nf; assign nf = yf;"
            };
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ns/1ps
                     module sar(output logic q, output wire y, z, yf, zf);
                       localparam real TCQ = 0.0625;
                       logic x = 0;
                       wire d = x;
                       initial begin #1 x = 1; #4 x = 0; end
                       always @(d) q <= #TCQ d;
                       assign #1.5 y = x;
                       assign #0.03125 yf = x;
                       {nets}
                       assign z = n;
                       assign zf = nf;
                     endmodule"
                ),
            );
            b.compare_recordings(
                &["dut.sv"],
                &native(backend, &bin, &["--tick", "100fs"]),
                &["4"],
            );
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            // The 1.5 ns stages are exact. The fractional stages must round
            // separately to 31 ps and 63 ps, observable on the finer 100 fs grid.
            for (port, delay_ps) in [("q", 63), ("y", 1500), ("z", 3000), ("yf", 31), ("zf", 94)] {
                let key = format!("\td2a\t{port}\t");
                // Delayed nets can start at X. Compare from the first edge of x.
                let changes = log.lines().filter(|line| {
                    let time = line.split('.').next().unwrap();
                    line.contains(&key) && time.parse::<u64>().unwrap() >= 10_000
                });
                let expected = [(1000 + delay_ps, 1), (5000 + delay_ps, 0)]
                    .map(|(ps, bit)| format!("{}.0000000000000000{key}{bit}", ps * 10));
                assert!(changes.eq(expected), "{port}: {log}");
            }
        }
    }

    #[test]
    fn verilator_arms_derived_resets_but_not_register_driven_child_clocks() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "reset and ripple divider
Vdd vdd 0 1
Vck ck 0 PULSE(0 1 100p 1p 1p 99p 200p)
Vr rn 0 PWL(0 0 50p 0 51p 1)
R0 q 0 1k
R1 div 0 1k
.tran 1p 450p
.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[
            {"port":"clk","node":"ck"},{"port":"rst_n","node":"rn"},{"port":"por_n","node":"vdd"}],
            "d2a":[{"port":"q","node":"q"},{"port":"div","node":"div"}]}}}"#,
        );
        b.put(
            "dut.sv",
            r#"`timescale 1ps/1ps
            module stage(input logic clk, output logic q = 0);
              always_ff @(negedge clk) q <= ~q;
            endmodule
            module sar(input logic clk, rst_n, por_n, output logic q, output wire div);
              wire rst_int_n = rst_n & por_n;
              wire [1:0] c;
              assign c[0] = clk;
              stage first(c[0], c[1]);
              stage second(c[1], div);
              logic en_q = 0;
              always_ff @(posedge clk) en_q <= 1;
              wire gclk = clk & en_q;
              wire gated_q, rst_d;
              stage gated(.clk(gclk), .q(gated_q));
              assign #1 rst_d = rst_n;
              // The net leaves X after its delay.
              always @(negedge rst_d) if ($time > 1) $fatal(1, "spurious delayed reset");
              logic high_reset_seen = 0, local_clk = 0, other_clk = 0;
              function automatic logic f(input logic local_clk); return local_clk; endfunction
              task automatic t(input logic other_clk); endtask
              always @(negedge local_clk or negedge other_clk) $fatal(1, "spurious local edge");
              always_ff @(posedge clk or negedge rst_int_n)
                if (!rst_int_n) q <= 1; else q <= 0;
              always_ff @(posedge clk or posedge por_n)
                if (por_n) high_reset_seen <= 1;
              initial begin
                #25 if (!q || !high_reset_seen || !c[1] || div || gated_q) $fatal(1, "bad startup");
                #200 if (c[1] || !div || !gated_q || !rst_d) $fatal(1, "missed first fall");
                #200 if (q || !c[1] || !div || gated_q) $fatal(1, "missed second fall");
              end
            endmodule"#,
        );
        // Xezim 0.12 also sees X to 0 edges on nets driven by initialized
        // registers. Only Icarus starts the ripple stages quietly.
        b.compare_recordings(
            &["dut.sv"],
            &["--digital-backend", "icarus", "--probe", "d(q),d(div)"],
            &["4"],
        );
        let mut wave = b.wave("cosim.zwf");
        let q = column(&mut wave, "d(q)");
        let div = column(&mut wave, "d(div)");
        assert_eq!((q[0], div[0]), (1., 0.));
        assert_eq!((q.last(), div.last()), (Some(&0.), Some(&1.)));
    }

    #[test]
    fn verilator_startup_skips_generated_reset_instances() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "generated resets
Vdd vdd 0 1
Vr rn 0 PWL(0 0 10p 0 11p 1 20p 1 21p 0)
R0 q0 0 1k
R1 q1 0 1k
R2 q2 0 1k
.tran 1p 30p
.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"rst_n","node":"rn"}],
            "d2a":[{"port":"q","nodes":["q0","q1","q2"]}]}}}"#,
        );
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps
             module child(input rst_n, output logic q = 0);
               always @(negedge rst_n) q <= 1;
             endmodule
             module sar(input rst_n, output wire [2:0] q);
               generate
                 for (genvar i = 0; i < 2; i++) begin : g
                   child u(rst_n, q[i]);
                 end
               endgenerate
               child direct(rst_n, q[2]);
             endmodule",
        );
        for (backend, bin) in sv_compilers() {
            b.compare_recordings(&["dut.sv"], &native(backend, &bin, &[]), &["4"]);
            let mut wave = b.wave("cosim.zwf");
            // The first OPEN is an edge for every receiver, generated or direct.
            for i in 0..3 {
                let q = column(&mut wave, &format!("d(q[{i}])"));
                assert!(q.iter().all(|&bit| bit == 1.), "{backend} q[{i}]: {q:?}");
            }
        }
    }

    #[test]
    fn verilator_initial_async_reset_precedes_the_first_clock() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "reset before first rising clock
Vdd vdd 0 1
Vck ck 0 PULSE(0 1 100p 1p 1p 99p 200p)
Vr rn 0 PWL(0 0 50p 0 51p 1)
R0 q0 0 1k
R1 q1 0 1k
R2 q2 0 1k
R3 q3 0 1k
.tran 1p 550p
.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"clk","node":"ck"},
            {"port":"rst_n","node":"rn"},{"port":"idle_n","node":"vdd"}],
            "d2a":[{"port":"q","nodes":["q0","q1","q2","q3"]}]}}}"#,
        );
        b.put(
            "dut.sv",
            "`timescale 1ps/1ps
             module sar(input logic clk, rst_n, idle_n, output logic [3:0] q);
                logic seen = 0, internal_clk = 0;
                always_ff @(posedge clk) seen <= 1;
                always @(negedge idle_n or negedge internal_clk) $fatal(1, \"spurious falling edge\");
                always_ff @(posedge clk or negedge rst_n)
                    if (!rst_n) q <= 4'd11; else q <= q + 4'd1;
                initial begin
                    #25 if (seen || q != 11) $fatal(1, \"bad initial edges\");
                    internal_clk = 1;
                end
             endmodule",
        );
        for (backend, bin) in sv_compilers() {
            b.compare_recordings(&["dut.sv"], &native(backend, &bin, &[]), &["4"]);
            let mut wave = b.wave("cosim.zwf");
            for (i, bit) in [0., 1., 1., 1.].into_iter().enumerate() {
                assert_eq!(column(&mut wave, &format!("d(q[{i}])")).last(), Some(&bit));
            }
        }
    }

    #[test]
    fn supply_ramp_does_not_clock_or_latch_grounded_inputs() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "module sar(input ck, en, output reg [2:0] cnt=0, output reg q=0);
            always @(posedge ck) cnt <= cnt+1;
            always @(posedge en) q <= 1;
            endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"settings":{"tr_ps":0},"ports":{
            "a2d":[{"port":"ck","node":"clk"},{"port":"en","node":"en"}],
            "d2a":[{"port":"cnt","nodes":["c0","c1","c2"]},{"port":"q","node":"q0"}]}}}"#,
        );
        for supply in ["PWL(0 0 1n 1)", "PWL(0 1u 1n 1)", "1"] {
            b.put(
                "dut.sp",
                &format!(
                    "power up
Vdd vdd 0 {supply}
Vclk clk 0 PULSE(0 1 2n 10p 10p 500p 2n)
Ven en 0 0
R0 c0 0 1k
R1 c1 0 1k
R2 c2 0 1k
Rq q0 0 1k
.tran 10p 7n
.end\n"
                ),
            );
            let out = repeat(&b, &["--digital-backend", "icarus", "--probe", "v(q0)"]);
            assert_eq!(scalar(&out, "v(q0)"), 0.);
            let mut wave = b.wave("cosim.zwf");
            assert_eq!(code(&mut wave, ["d(cnt[0])", "d(cnt[1])", "d(cnt[2])"]), 3);
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            assert!(log.starts_with("0.0000000000000000\ta2d\tck\t0\n"), "{log}");
            assert!(!log.contains("\ta2d\ten\t1"));
            let clocks = edges(log.as_bytes(), "ck");
            assert_eq!(clocks.len(), 6);
            assert!(clocks[0].0 >= 2000.);
        }
    }

    const SETUP: &str = r#""setup_hold":[{"name":"cap","data":"a","clock":"b","setup_ps":10}]"#;
    const PHASES: &str = r#""non_overlap":[{"name":"ph","a":"a","b":"b","non_overlap_ps":50}]"#;
    const RAMP: &str = "PWL(0 0 100p 1)";
    const STEP: &str = "PWL(0 0 100p 0 100p 1)";
    const CLOCK: &str = "PULSE(0 1 299.4p 1p 1p 99p 200p)";
    const MISSED_STARTUP: &str = "PWL(0 0 20p 0.2 21p 0 299.4p 0 300.4p 1)";
    const BETWEEN_DRIVES: &str = "PWL(0 0 100p 0 100p 1 110p 1 111p 0 117p 0 118p 1)";
    const PHASE_A: &str = "Va a 0 PULSE(0 1 0.5n 2p 2p 0.398n 1n)";
    const PHASE_B: &str = "PULSE(0 1 1.0n 2p 2p 0.398n 1n)";
    const PULL_UP: &str = "Rpu a vdd 100k\nIleak 0 a 1p";
    const PULL_UP_SINK: &str = "Rpu a vdd 100k\nIleak a 0 1p";
    const PULL_UP_LIMIT: &str = "Rpu a vdd 100k\nIleak a 0 10p";
    // At -1 µV the rising pad clears +1 µV between VIL and VIH.
    const TRACKING_PADS: [(&str, &str, &str); 5] = [
        (RAMP, PULL_UP, RAMP),
        (RAMP, PULL_UP_SINK, "PWL(0 -100n 100p 1)"),
        (RAMP, PULL_UP_LIMIT, "PWL(0 -1u 100p 1)"),
        (STEP, PULL_UP_SINK, "PWL(0 -100n 100p -100n 100p 1)"),
        (STEP, PULL_UP_LIMIT, "PWL(0 -1u 100p -1u 100p 1)"),
    ];

    fn timing_run(
        supply: &str,
        a: &str,
        clock: &str,
        settings: &str,
        check: &str,
        exit: i32,
    ) -> String {
        let b = timing_bench(supply, a, clock, settings, check);
        icarus_1t_4t(&b, &[], exit)
    }

    fn timing_bench(supply: &str, a: &str, clock: &str, settings: &str, check: &str) -> Bench {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "module sar(input a,b,output reg q=0); always @(posedge b) q<=a; endmodule",
        );
        b.put(
            "s.sp",
            &format!(
                "Timing
Vdd vdd 0 {supply}
{a}
Vb b 0 {clock}
Rq q 0 1k
.tran 10p 3n
.end\n"
            ),
        );
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"settings":{settings},"ports":{{
                "a2d":[{{"port":"a","node":"a"}},{{"port":"b","node":"b"}}],
                "d2a":[{{"port":"q","node":"q"}}]}}}},"checks":{{{check}}}}}"#
            ),
        );
        b
    }

    #[test]
    fn physical_timing_includes_the_first_rise_after_power_up() {
        for supply in [RAMP, "PWL(0 1m 100p 1)"] {
            // 9.8 ps of physical setup rounds to 10 ps on the wire.
            let setup = timing_run(
                supply,
                "Va a 0 PWL(0 0 489.6p 0 490.6p 1)",
                CLOCK,
                "{}",
                SETUP,
                1,
            );
            assert!((scalar(&setup, "timing_cap_physical_setup_slack_s") + 0.2e-12).abs() < 1e-18);
            assert_eq!(scalar(&setup, "timing_cap_wire_setup_slack_s"), 0.);
            let phases = timing_run(supply, PHASE_A, PHASE_B, "{}", PHASES, 0);
            for direction in ["ab", "ba"] {
                let name = format!("timing_ph_physical_non_overlap_{direction}_slack_s");
                assert!((scalar(&phases, &name) - 148e-12 / 3.).abs() < 1e-18);
            }
        }
    }

    #[test]
    fn physical_timing_counts_the_first_fall_after_tracking_vdd() {
        let setup = timing_run(
            RAMP,
            "Va a 0 PWL(0 0 100p 1 489.6p 1 490.6p 0)",
            CLOCK,
            "{}",
            SETUP,
            1,
        );
        assert!((scalar(&setup, "timing_cap_physical_setup_slack_s") + 0.2e-12).abs() < 1e-18);
        assert_eq!(scalar(&setup, "timing_cap_wire_setup_slack_s"), 0.);
    }

    #[test]
    fn physical_timing_dates_the_startup_rise_on_the_analog_ramp() {
        let quiet = timing_run(RAMP, "Rpd a 0 100k\nIleak 0 a 1p", CLOCK, "{}", SETUP, 0);
        assert!(quiet.contains("timing_cap_physical_setup_slack_s = unresolved"));

        let setup = timing_run(RAMP, PULL_UP, CLOCK, "{}", SETUP, 0);
        // The pad starts 0.1 µV above VSS. It reaches 1 µV after 0.00009 ps.
        let capture_ps = 299.4 + 2. / 3.;
        let slack = scalar(&setup, "timing_cap_physical_setup_slack_s");
        assert!(
            (slack * 1e12 - (capture_ps - 0.00009 - 10.)).abs() < 1e-6,
            "{slack}"
        );
    }

    #[test]
    fn physical_timing_counts_a_rise_that_clears_leakage_and_vih_together() {
        // A 5 pA sink puts the pad 0.5 µV below VDD. At 1.5 µV of
        // supply the pad crosses both +1 µV and VIH (2/3 VDD).
        let setup = timing_run(RAMP, "Rpu a vdd 100k\nIleak a 0 5p", CLOCK, "{}", SETUP, 0);
        let slack = scalar(&setup, "timing_cap_physical_setup_slack_s");
        assert!((slack * 1e12 - (299.4 + 2. / 3. - 0.00015 - 10.)).abs() < 1e-6);
    }

    #[test]
    fn a_clock_following_vdd_does_not_capture_a_pulled_up_input() {
        for (supply, _, clock) in TRACKING_PADS {
            let b = timing_bench(supply, PULL_UP, clock, "{}", SETUP);
            let quiet = icarus_1t_4t(&b, &[], 5);
            for domain in ["physical", "wire"] {
                assert!(quiet.contains(&format!("timing_cap_{domain}_setup_slack_s = unresolved")));
            }
            // A capture with steady data would also have unresolved slack.
            let report = expect_code(
                b.cosim("s.sp", &["--digital-backend", "icarus", "--json"]),
                5,
            );
            assert_eq!(report.matches(r#""captures":0"#).count(), 2, "{report}");
        }

        let setup = timing_run(
            RAMP,
            PULL_UP,
            "PWL(0 0 100p 1 200p 1 201p 0 299.4p 0 300.4p 1)",
            "{}",
            SETUP,
            0,
        );
        let slack = scalar(&setup, "timing_cap_physical_setup_slack_s");
        assert!((slack * 1e12 - (299.4 + 2. / 3. - 0.00009 - 10.)).abs() < 1e-6);
    }

    #[test]
    fn first_clock_fall_counts_after_negative_startup_leakage() {
        let falling = SETUP.replace(r#""setup_ps""#, r#""clock_edge":"falling","setup_ps""#);
        for offset in ["-1e-19", "-100n", "-1u"] {
            let setup = timing_run(
                RAMP,
                PULL_UP,
                &format!("PWL(0 {offset} 100p 1 200p 1 201p 0)"),
                r#"{"tx_ps":20}"#,
                &falling,
                0,
            );
            let ps = scalar(&setup, "timing_cap_physical_setup_slack_s") * 1e12;
            assert!((ps - (200. + 2. / 3. - 0.00009 - 10.)).abs() < 1e-6);
            assert!((scalar(&setup, "timing_cap_wire_setup_slack_s") - 190e-12).abs() < 1e-18);
        }
    }

    #[test]
    fn wire_clock_counts_the_first_rise_after_min_span_hides_the_startup_high() {
        let setup = timing_run(
            RAMP,
            "Va a 0 PWL(0 0 200p 0 201p 1)",
            MISSED_STARTUP,
            r#"{"min_span_v":0.5}"#,
            SETUP,
            0,
        );
        assert!((scalar(&setup, "timing_cap_physical_setup_slack_s") - 89.4e-12).abs() < 1e-18);
        assert!((scalar(&setup, "timing_cap_wire_setup_slack_s") - 90e-12).abs() < 1e-18);
    }

    fn filtered_startup_clock(data: &str) -> String {
        let b = timing_bench(
            STEP,
            data,
            "PWL(0 0 100p 0 100p 1 110p 1 111p 0 299.4p 0 300.4p 1)",
            r#"{"tx_ps":20}"#,
            SETUP,
        );
        let setup = icarus_1t_4t(&b, &[], 0);
        let ck = edges(&b.bytes("cosim.events"), "b");
        assert_eq!(ck.len(), 1);
        assert!(ck[0].1 == 1 && (320.0..321.0).contains(&ck[0].0), "{ck:?}");
        setup
    }

    #[test]
    fn wire_clock_counts_the_first_rise_after_tx_filters_the_startup_high() {
        let setup = filtered_startup_clock("Va a 0 PWL(0 0 200p 0 201p 1)");
        assert!((scalar(&setup, "timing_cap_wire_setup_slack_s") - 90e-12).abs() < 1e-18);
    }

    #[test]
    fn wire_clock_counts_a_filtered_startup_with_no_data_exchange() {
        filtered_startup_clock("Va a 0 0");
    }

    #[test]
    fn wire_clock_counts_a_fall_and_rise_between_drives() {
        // With steady data a single capture passes as quiet. No capture gives exit 5.
        timing_run(
            STEP,
            "Va a 0 0",
            BETWEEN_DRIVES,
            r#"{"tx_ps":20}"#,
            SETUP,
            0,
        );
        // Lockout instead of a provisional low leaves no known bit to rise from.
        timing_run(
            STEP,
            "Va a 0 0",
            BETWEEN_DRIVES,
            r#"{"min_span_v":0.5,"tx_ps":20}"#,
            SETUP,
            5,
        );
        // A slightly longer low reaches the wire at 131 ps. At that
        // exchange the pad has already risen again at 130.87 ps.
        timing_run(
            STEP,
            "Va a 0 0",
            "PWL(0 0 100p 0 100p 1 110p 1 111p 0 130.2p 0 131.2p 1)",
            r#"{"min_span_v":0.5,"tx_ps":20}"#,
            SETUP,
            0,
        );
    }

    #[test]
    fn wire_clock_remembers_a_fall_between_drives_across_a_checkpoint() {
        // Data forces a DRIVE at 125 ps, after the second pad rise at 117.67 ps
        // but before the receiver's only high at 137.67 ps.
        let b = timing_bench(
            STEP,
            "Va a 0 PWL(0 0 104p 0 105p 1)",
            BETWEEN_DRIVES,
            r#"{"tx_ps":20}"#,
            SETUP,
        );
        let out = check_clock_across_checkpoints(&b, "event", 137. + 2. / 3., &["125"], 1);
        assert!((scalar(&out, "timing_cap_wire_setup_slack_s") - 3e-12).abs() < 1e-18);
    }

    fn check_clock_across_checkpoints(
        b: &Bench,
        mode: &str,
        rise_ps: f64,
        cuts: &[&str],
        captures: usize,
    ) -> String {
        let exit = if captures == 0 { 5 } else { 0 };
        let expected = format!(r#""captures":{captures},"#);
        let cold = icarus_1t_4t(b, &["--mode", mode], exit);
        let ck = edges(&b.bytes("cosim.events"), "b");
        assert_eq!(ck.len(), 1);
        assert!(ck[0].1 == 1 && (ck[0].0 - rise_ps).abs() < 1e-6, "{ck:?}");
        check_icarus_checkpoints(b, &["--mode", mode, "--json"], cuts, exit, |out| {
            assert_eq!(out.matches(&expected).count(), 2, "{out}");
        });
        cold
    }

    fn check_icarus_checkpoints(
        b: &Bench,
        args: &[&str],
        cuts: &[&str],
        exit: i32,
        check: impl Fn(&str),
    ) {
        let events = b.bytes("cosim.events");
        let wave = b.bytes("cosim.zwf");
        for &cut in cuts {
            for flags in [
                &["--save-at", &format!("{}ps", cut), "--save-state", cut][..],
                &["--restart", cut],
            ] {
                let options = [args, &["--digital-backend", "icarus"], flags].concat();
                let result = b.cosim("s.sp", &options);
                if flags[0] == "--save-at" {
                    let err = String::from_utf8_lossy(&result.stderr);
                    assert!(
                        err.contains(&format!("saved cosim checkpoint at {cut} ps")),
                        "{err}"
                    );
                }
                check(&expect_code(result, exit));
                assert!(b.bytes("cosim.events") == events);
                assert!(b.bytes("cosim.zwf") == wave);
            }
        }
    }

    #[test]
    fn delayed_startup_clock_survives_checkpoints_before_and_after_rail_rise() {
        // Land exactly at VIH or above it. Sample the old low before delivery.
        for high in ["0.5", "1"] {
            let clock = format!("PWL(0 -100n 100p -100n 100p {high})");
            let b = timing_bench(
                STEP,
                PULL_UP_SINK,
                &clock,
                r#"{"high_ratio":0.5,"tx_ps":20}"#,
                SETUP,
            );
            check_clock_across_checkpoints(&b, "sampled", 120., &["50", "110"], 0);
        }
    }

    #[test]
    fn startup_clock_survives_a_checkpoint_between_vil_and_vih() {
        // At the cut the pad is at VDD/2. Reaching VIH at 300 ps initializes the clock.
        let clock = "PWL(0 0 100p 0 100p 0.5 299p 0.5 302p 1)";
        let b = timing_bench(STEP, PULL_UP, clock, "{}", SETUP);
        check_clock_across_checkpoints(&b, "sampled", 300., &["200"], 0);
    }

    #[test]
    fn physical_setup_waits_for_data_that_powers_up_between_thresholds() {
        for (supply, data) in [
            (RAMP, "Va a 0 PWL(0 0 100p 0.5 490.6p 0.5 491.6p 0)"),
            (STEP, "Va a 0 PWL(0 0 100p 0 100p 0.5 490.6p 0.5 491.6p 0)"),
        ] {
            let setup = timing_run(supply, data, CLOCK, "{}", SETUP, 1);
            // The first capture at VIH waits for data to fall through VIL.
            let expected_ps = (299.4 + 2. / 3.) - (490.6 + 1. / 3.) - 10.;
            let slack = scalar(&setup, "timing_cap_physical_setup_slack_s");
            assert!((slack * 1e12 - expected_ps).abs() < 1e-6, "{slack}");
        }
    }

    #[test]
    fn physical_setup_is_inconclusive_when_power_up_ends_between_thresholds() {
        for (supply, data) in [
            (RAMP, "Va a 0 PWL(0 0 100p 0.5)"),
            (STEP, "Va a 0 PWL(0 0 100p 0 100p 0.5)"),
        ] {
            let setup = timing_run(supply, data, CLOCK, "{}", SETUP, 5);
            assert!(setup.contains("timing_cap_physical_setup_slack_s = unresolved"));
        }
    }

    #[test]
    fn physical_timing_does_not_carry_leakage_through_a_plateau_at_vih() {
        let setup = timing_run(
            "PWL(0 0 1p 0 101p 1)",
            "Va a 0 PWL(0 100n 1p 0 101p 0.5)",
            CLOCK,
            r#"{"high_ratio":0.5}"#,
            SETUP,
            0,
        );
        assert!(setup.contains("timing_cap_physical_setup_slack_s = unresolved"));
    }

    #[test]
    fn non_overlap_counts_a_pulled_up_enable_through_each_pulse() {
        let phases = timing_run(RAMP, PULL_UP, PHASE_B, "{}", PHASES, 1);
        // B is active from its rising VIL to its falling VIL, plus the 50 ps limit.
        let physical = scalar(&phases, "timing_ph_physical_non_overlap_ba_slack_s");
        assert!(
            (physical + (450. + 2. / 3.) * 1e-12).abs() < 1e-18,
            "{physical}"
        );
        assert!((scalar(&phases, "timing_ph_wire_non_overlap_ba_slack_s") + 450e-12).abs() < 1e-18);
    }

    fn phase_bench(settings: &str, dut: &str, ports: &str) -> Bench {
        let b = Bench::new();
        b.put("dut.sv", dut);
        b.put(
            "inv.vams",
            "connectmodule inv(input electrical x, output logic y);
             analog begin if (V(x) <= 0.3) y = 1; if (V(x) >= 0.7) y = 0; end
             endconnectmodule",
        );
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"settings":{settings},"connectmodules":["inv.vams"],
                "ports":{{{ports}}}}},"checks":{{{PHASES}}}}}"#
            ),
        );
        b
    }

    const ACTIVE_LOW_PORTS: &str = r#""a2d":[{"port":"a","node":"a","connectmodule":"inv"},
                                              {"port":"b","node":"b","connectmodule":"inv"}]"#;

    fn active_low_bench(settings: &str) -> Bench {
        phase_bench(
            settings,
            "module sar(input a,b); endmodule",
            ACTIVE_LOW_PORTS,
        )
    }

    fn phase_deck(bench: &Bench, supply: &str, a: &str, b: &str) {
        bench.put(
            "s.sp",
            &format!("Enables\nVdd vdd 0 {supply}\nVa a 0 {a}\nVb b 0 {b}\n.tran 10p 3n\n.end\n"),
        );
    }

    #[test]
    fn non_overlap_counts_active_low_enables_held_low_through_power_up() {
        let b = active_low_bench("{}");
        for supply in [RAMP, STEP] {
            phase_deck(
                &b,
                supply,
                "PWL(0 0 300p 0 301p 1)",
                "PWL(0 0 400p 0 401p 1)",
            );
            for mode in ["event", "sampled"] {
                let out = icarus_1t_4t(&b, &["--mode", mode], 1);
                let slack = scalar(&out, "timing_ph_wire_non_overlap_ab_slack_s");
                assert!((slack * 1e12 + 351.).abs() < 1e-6, "{mode}: {slack}");
            }
        }
    }

    #[test]
    fn non_overlap_keeps_a_peer_pulse_that_ends_before_power_up() {
        for (pad, exit) in [("PWL(0 0 300p 0 301p 1)", 1), (STEP, 5)] {
            let b = phase_bench(
                "{}",
                "`timescale 1ps/1fs
                 module sar(output reg a=0, input b);
                 initial begin #20 a=1; #40 a=0; end
                 endmodule",
                r#""d2a":[{"port":"a","node":"a"}],
                   "a2d":[{"port":"b","node":"b","connectmodule":"inv"}]"#,
            );
            b.put(
                "s.sp",
                &format!(
                    "Enables\nVdd vdd 0 {STEP}\nRa a 0 1k\nVb b 0 {pad}\n.tran 10p 3n\n.end\n"
                ),
            );
            // A closes at 60 ps. Only at 100 ps can we tell whether B
            // was active from tick zero or just followed its supply.
            let check = |out: &str| {
                let name = "timing_ph_wire_non_overlap_ab_slack_s";
                if exit == 1 {
                    assert!((scalar(out, name) * 1e12 + 90.).abs() < 1e-6, "{out}");
                } else {
                    assert!(out.contains(&format!("{name} = unresolved")), "{out}");
                }
            };
            check(&icarus_1t_4t(&b, &[], exit));
            check_icarus_checkpoints(&b, &[], &["60"], exit, check);
        }
    }

    #[test]
    fn non_overlap_ignores_startup_x_on_an_active_high_enable() {
        for (level, exit) in [(0, 5), (1, 1)] {
            let b = timing_bench(
                STEP,
                &format!("Va a 0 PWL(0 0 100p 0 100p 0.5 300p 0.5 301p {level})"),
                "PWL(0 0 150p 0 151p 1 260p 1 261p 0)",
                r#"{"x_policy":"x"}"#,
                PHASES,
            );
            let check = |out: &str| {
                let name = "timing_ph_wire_non_overlap_ba_slack_s";
                if level == 0 {
                    assert!(out.contains(&format!("{name} = unresolved")), "{out}");
                } else {
                    // The real high at tick 301 is only 40 ps after B falls.
                    assert!((scalar(out, name) * 1e12 + 10.).abs() < 1e-6, "{out}");
                }
            };
            check(&icarus_1t_4t(&b, &[], exit));
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            assert!(log.contains("\ta2d\ta\tx\n"), "{log}");
            check_icarus_checkpoints(&b, &[], &["261"], exit, check);
        }
    }

    fn in_band_phase_bench(settings: &str, a: &str) -> Bench {
        let b = phase_bench(
            settings,
            "module sar(input a,b); endmodule",
            r#""a2d":[{"port":"a","node":"a","connectmodule":"inv"},{"port":"b","node":"b"}]"#,
        );
        phase_deck(
            &b,
            STEP,
            a,
            "PWL(0 0 150p 0 151p 1 260p 1 261p 0 460p 0 461p 1 560p 1 561p 0)",
        );
        b
    }

    #[test]
    fn non_overlap_counts_the_gap_before_the_first_active_low_phase_from_the_band() {
        let b = in_band_phase_bench(
            "{}",
            "PWL(0 0 100p 0 100p 0.5 300p 0.5 301p 0 400p 0 401p 1 620p 1 621p 0)",
        );
        // B falls at 260 2/3 ps (wire tick 261). A reaches VIL at 300.4 ps.
        // Both later handovers meet the 50 ps minimum.
        let check = |out: &str| {
            let physical = 300.4 - (260. + 2. / 3.) - 50.;
            for (domain, ps) in [("physical", physical), ("wire", -10.6)] {
                let name = format!("timing_ph_{domain}_non_overlap_ba_slack_s");
                let slack = scalar(out, &name);
                assert!((slack * 1e12 - ps).abs() < 1e-6, "{name} = {slack}");
            }
        };
        check(&icarus_1t_4t(&b, &[], 1));
        check_icarus_checkpoints(&b, &[], &["261"], 1, check);
    }

    #[test]
    fn non_overlap_keeps_the_wire_gap_after_a_filtered_rise_from_the_band() {
        let b = in_band_phase_bench(
            r#"{"tx_ps":20}"#,
            "PWL(0 0 100p 0 100p 0.5 310p 0.5 311p 1 320p 1 321p 0 400p 0 401p 1 620p 1 621p 0)",
        );
        // The pad meets the limit, but B's delayed fall at tick 281 leaves
        // only 39.7 ps before A reaches VIL with its wire still asserted.
        let out = icarus_1t_4t(&b, &[], 1);
        assert!(scalar(&out, "timing_ph_physical_non_overlap_ba_slack_s") > 0.);
        let slack = scalar(&out, "timing_ph_wire_non_overlap_ba_slack_s");
        assert!((slack * 1e12 + 10.3).abs() < 1e-6, "{slack}");
    }

    #[test]
    fn non_overlap_counts_both_gaps_for_opposite_polarities_at_power_up() {
        let b = phase_bench(
            "{}",
            "module sar(input a,b); endmodule",
            r#""a2d":[{"port":"a","node":"a"},{"port":"b","node":"b","connectmodule":"inv"}]"#,
        );
        for supply in [RAMP, STEP] {
            phase_deck(
                &b,
                supply,
                "PWL(0 0 460p 0 461p 1 900p 1 901p 0)",
                "PWL(0 0 400p 0 401p 1 960p 1 961p 0)",
            );
            let out = icarus_1t_4t(&b, &["--mode", "event"], 0);
            for direction in ["ab", "ba"] {
                let name = format!("timing_ph_wire_non_overlap_{direction}_slack_s");
                let slack = scalar(&out, &name);
                assert!((slack * 1e12 - 10.).abs() < 1e-6, "{name} = {slack}");
            }
        }
    }

    #[test]
    fn non_overlap_excludes_time_in_band_before_the_first_active_low_phase() {
        let b = active_low_bench("{}");
        // A starts at VDD/2 and reaches VIL at 200 ps. It releases at tick 301.
        phase_deck(
            &b,
            STEP,
            "PWL(0 0 100p 0 100p 0.5 198p 0.5 203p 0 300p 0 301p 1)",
            "PWL(0 0 400p 0 401p 1)",
        );
        let out = icarus_1t_4t(&b, &[], 1);
        let slack = scalar(&out, "timing_ph_wire_non_overlap_ab_slack_s");
        assert!((slack * 1e12 + 151.).abs() < 1e-6, "{slack}");
    }

    #[test]
    fn non_overlap_starts_at_vil_after_a_filtered_rise_from_the_band() {
        let b = active_low_bench(r#"{"tx_ps":20}"#);
        // A crosses VIH at 132 ps, falls to VIL at 147 ps before delivery,
        // then rises again. Its wire deasserts at tick 178.
        phase_deck(
            &b,
            STEP,
            "PWL(0 0 100p 0 100p 0.5 130p 0.5 135p 1 140p 1 150p 0 157p 0 158p 1)",
            "PWL(0 0 400p 0 401p 1)",
        );
        let check = |out: &str| {
            let slack = scalar(out, "timing_ph_wire_non_overlap_ab_slack_s");
            assert!((slack * 1e12 + 81.).abs() < 1e-6, "{slack}");
        };
        check(&icarus_1t_4t(&b, &[], 1));
        let args = ["--mode", "sampled"];
        check(&icarus_1t_4t(&b, &args, 1));
        check_icarus_checkpoints(&b, &args, &["140", "155"], 1, check);
    }

    #[test]
    fn non_overlap_with_an_oe_counts_the_active_low_wire_during_power_up() {
        let b = phase_bench(
            "{}",
            "module sar(output reg o=0, a=1, input i,b); endmodule",
            r#""io":[{"out":"o","oe":"a","in":"i","node":"pad"}],
               "a2d":[{"port":"b","node":"b","connectmodule":"inv"}]"#,
        );
        // OE makes the pair wire-only. B follows VDD but its wire is high until 100 ps.
        b.put(
            "s.sp",
            &format!("Enables\nVdd vdd 0 {STEP}\nVb b 0 {STEP}\nRp pad 0 1k\n.tran 10p 3n\n.end\n"),
        );
        let out = icarus_1t_4t(&b, &[], 1);
        let slack = scalar(&out, "timing_ph_wire_non_overlap_ba_slack_s");
        assert!((slack * 1e12 + 150.).abs() < 1e-6, "{slack}");
    }

    #[test]
    fn non_overlap_counts_the_first_active_low_phase_after_min_span_lockout() {
        let b = active_low_bench(r#"{"min_span_v":0.5}"#);
        b.put(
            "s.sp",
            &format!(
                "Enables
Vdd vdd 0 {RAMP}
Va a 0 PWL(0 0 100p 1 150p 1 151p 0 200p 0 201p 1)
Vb b 0 {MISSED_STARTUP}
.tran 10p 3n
.end\n"
            ),
        );
        // B is asserted when lockout ends, throughout A's 50 ps wire pulse.
        let out = icarus_1t_4t(&b, &[], 1);
        for (domain, ps) in [("physical", -100.4), ("wire", -100.)] {
            let name = format!("timing_ph_{domain}_non_overlap_ab_slack_s");
            let slack = scalar(&out, &name);
            assert!((slack * 1e12 - ps).abs() < 1e-6, "{name} = {slack}");
        }
    }

    #[test]
    fn non_overlap_counts_an_active_low_phase_between_drives() {
        let b = active_low_bench(r#"{"tx_ps":20}"#);
        // Only B -> A has a gap. B deasserts at 138 ps and A asserts at 221 ps.
        phase_deck(
            &b,
            STEP,
            "PWL(0 0 100p 0 100p 1 200p 1 201p 0 300p 0 301p 1)",
            BETWEEN_DRIVES,
        );
        let gap = icarus_1t_4t(&b, &[], 5);
        // At A's release, B has already fallen and risen again before delivery.
        check_icarus_checkpoints(&b, &[], &["120"], 5, |out| {
            let timing = |line: &&str| line.starts_with("timing_");
            assert!(
                out.lines().filter(timing).eq(gap.lines().filter(timing)),
                "{out}"
            );
        });
        // Both wires stay asserted from zero until the same DRIVE at 138 ps.
        // The physical overlap spans just 110.3 to 117.7 ps.
        phase_deck(&b, STEP, BETWEEN_DRIVES, BETWEEN_DRIVES);
        let overlap = icarus_1t_4t(&b, &[], 1);
        for (domain, gap_ps, overlap_ps) in [("physical", 32.6, -57.4), ("wire", 33., -188.)] {
            for (out, direction, ps) in [(&gap, "ba", gap_ps), (&overlap, "ab", overlap_ps)] {
                let name = format!("timing_ph_{domain}_non_overlap_{direction}_slack_s");
                let slack = scalar(out, &name);
                assert!((slack * 1e12 - ps).abs() < 1e-6, "{name} = {slack}");
            }
        }
    }

    #[test]
    fn non_overlap_preserves_the_active_low_interval_on_an_unrelated_drive() {
        let b = phase_bench(
            r#"{"tx_ps":20}"#,
            "module sar(input a,b,wake); endmodule",
            &format!(r#"{ACTIVE_LOW_PORTS},"host":[{{"port":"wake","width":1,"init":"0"}}]"#),
        );
        phase_deck(&b, STEP, BETWEEN_DRIVES, BETWEEN_DRIVES);
        // Both pads are low at the extra DRIVE. Neither wire changes until 138 ps.
        b.put("wake.dtl", "#zams.dtl/1 tick_fs=1000\n115 wake 1\n");
        let out = icarus_1t_4t(&b, &["--branch-stim", "wake.dtl"], 1);
        let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
        assert!(log.contains("115.0000000000000000\thost\twake\t1"), "{log}");
        let slack = scalar(&out, "timing_ph_wire_non_overlap_ab_slack_s");
        assert!((slack * 1e12 + 188.).abs() < 1e-6, "{slack}");
    }

    #[test]
    fn non_overlap_does_not_assert_active_low_enables_that_track_vdd() {
        let b = active_low_bench(r#"{"tx_ps":20}"#);
        for (supply, a, pad) in TRACKING_PADS {
            b.put(
                "s.sp",
                &format!("Enables\nVdd vdd 0 {supply}\n{a}\nVb b 0 {pad}\n.tran 10p 200p\n.end\n"),
            );
            for mode in ["event", "sampled"] {
                let out = icarus_1t_4t(&b, &["--mode", mode], 5);
                for domain in ["physical", "wire"] {
                    for direction in ["ab", "ba"] {
                        assert!(out.contains(&format!(
                            "timing_ph_{domain}_non_overlap_{direction}_slack_s = unresolved"
                        )));
                    }
                }
            }
        }

        // The first real active-low pulses still supply both gaps.
        b.put(
            "s.sp",
            "Enables
Vdd vdd 0 PWL(0 0 100p 1)
Va a 0 PWL(0 0 100p 1 500p 1 501p 0 700p 0 701p 1 1100p 1 1101p 0 1300p 0 1301p 1)
Vb b 0 PWL(0 0 100p 1 800p 1 801p 0 1000p 0 1001p 1)
.tran 10p 3n
.end\n",
        );
        let out = icarus_1t_4t(&b, &[], 0);
        for direction in ["ab", "ba"] {
            for (domain, ps) in [("physical", 49.6), ("wire", 50.)] {
                let name = format!("timing_ph_{domain}_non_overlap_{direction}_slack_s");
                let slack = scalar(&out, &name);
                assert!((slack * 1e12 - ps).abs() < 1e-6, "{name} = {slack}");
            }
        }
    }

    #[test]
    fn non_overlap_ignores_initial_x_during_min_span_lockout() {
        let phases = timing_run(RAMP, PHASE_A, PHASE_B, r#"{"min_span_v":0.5}"#, PHASES, 0);
        for direction in ["ab", "ba"] {
            let name = format!("timing_ph_wire_non_overlap_{direction}_slack_s");
            assert!((scalar(&phases, &name) - 50e-12).abs() < 1e-18);
        }
    }

    #[test]
    fn leakage_on_a_pulled_down_enable_does_not_clock_the_dut() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "module sar(input ck,output reg q=0); always @(posedge ck) q<=1; endmodule",
        );
        for (ramp, settings) in [
            ("0 1n 1", "{}"),
            ("1u 1n 1", "{}"),
            // Keep the 0.1 µV leakage between VIL and VIH for multiple ticks.
            // Even a transition from 0 to X would clock the DUT.
            ("0 100p 1u 1n 1", r#"{"x_policy":"x"}"#),
        ] {
            b.put(
                "map.json",
                &format!(
                    r#"{{"schema_version":3,"structure":{{"settings":{settings},"ports":{{
                    "a2d":[{{"port":"ck","node":"ck"}}],
                    "d2a":[{{"port":"q","node":"q0"}}]}}}}}}"#
                ),
            );
            b.put(
                "s.sp",
                &format!(
                    "Leakage
Vdd vdd 0 PWL(0 {ramp})
Rpd ck 0 100k
Ileak 0 ck 1p
Rq q0 0 1k
.tran 10p 4.8n
.end\n"
                ),
            );
            let out = icarus_1t_4t(&b, &["--probe", "v(q0),v(ck)"], 0);
            assert_eq!(scalar(&out, "v(ck)"), 1e-7);
            assert_eq!(scalar(&out, "v(q0)"), 0.);
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            assert_eq!(log.matches("\ta2d\tck\t").count(), 1, "{log}");
            assert!(log.contains("\ta2d\tck\t0\n"), "{log}");
        }
    }

    fn enable_bench() -> Bench {
        let b = Bench::new();
        b.put(
            "s.sp",
            "Enables\nVdd vdd 0 1\nR1 pa 0 1k\nR2 pb 0 1k\n.tran 10p 3n\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{"io":[
            {"out":"o1","oe":"oe1","in":"i1","node":"pa"},
            {"out":"o2","oe":"oe2","in":"i2","node":"pb"}]}},
            "checks":{"non_overlap":[{"name":"bbm","a":"oe1","b":"oe2","non_overlap_ps":20}]}}"#,
        );
        b
    }

    #[test]
    fn non_overlap_ignores_pre_reset_x_until_each_enable_is_known() {
        let b = enable_bench();
        b.put(
            "dut.sv",
            "`timescale 1ps/1fs
module sar(output reg o1, oe1, o2, oe2, input i1, i2);
 initial begin o1=1; o2=1;
 #50 oe1=1'bz; #50 oe2=1; #100 oe1=0;
 #805 oe2=0; #25 oe1=1;
 #470 oe1=0; #100 oe2=1; #500 oe2=0;
 end
endmodule",
        );
        let out = icarus_1t_4t(&b, &[], 0);
        assert!((scalar(&out, "timing_bbm_wire_non_overlap_ba_slack_s") - 5e-12).abs() < 1e-18);
        assert!((scalar(&out, "timing_bbm_wire_non_overlap_ab_slack_s") - 80e-12).abs() < 1e-18);
    }

    #[test]
    fn non_overlap_is_inconclusive_when_an_enable_is_never_known() {
        let b = enable_bench();
        b.put(
            "dut.sv",
            "`timescale 1ps/1fs
module sar(output reg o1, oe1, o2, oe2, input i1, i2);
 initial begin o1=1; o2=1; oe2=0;
 #100 oe2=1; #100 oe1=1'bz; #100 oe2=0; #100 oe1=1'bx;
 end
endmodule",
        );
        let out = icarus_1t_4t(&b, &[], 5);
        for direction in ["ab", "ba"] {
            assert!(out.contains(&format!(
                "timing_bbm_wire_non_overlap_{direction}_slack_s = unresolved"
            )));
        }
    }

    #[test]
    fn non_overlap_counts_possible_enable_time_through_x_and_z() {
        let b = enable_bench();
        for (bit, resolved, exit, expected) in [
            ("1", 1, 1, -75.),
            ("x", 1, 1, -75.),
            ("z", 1, 1, -75.),
            ("x", 0, 1, -75.),
            ("z", 0, 1, -75.),
            ("0", 1, 0, 5.),
        ] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1fs
module sar(output reg o1, oe1, o2, oe2, input i1, i2);
 initial begin o1=1; o2=1; oe1=0; oe2=1;
 #950 oe1=1'b{bit}; #55 oe2=0; #25 oe1={resolved};
 #470 oe1=0; #100 oe2=1; #500 oe2=0;
 end
endmodule"
                ),
            );
            let out = icarus_1t_4t(&b, &[], exit);
            let slack = scalar(&out, "timing_bbm_wire_non_overlap_ba_slack_s");
            assert!((slack * 1e12 - expected).abs() < 1e-6, "{bit}: {slack}");
        }
    }

    #[test]
    fn delayed_receiver_preserves_a_pulse_that_returns_to_the_band() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "hysteresis
Vdd vdd 0 1
Vin in 0 PWL(0 0 100p 0 101p 0.72 102p 0.5 199p 0.5 200p 0.72 201p 0
+ 400p 0 401p 0.72 500p 0.72 501p 0)
Vshort glitch 0 PWL(0 0 550p 0 551p 0.72 552p 0)
R0 n0 0 10k
R1 n1 0 10k
.tran 1p 600p
.end\n",
        );
        b.put(
            "dut.sv",
            "module sar(input a,b,c, output reg p=0,q=0);
            always @(posedge a) p <= ~p;
            always @(posedge b) q <= ~q;
            endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{
            "settings":{"low_ratio":0.4,"high_ratio":0.6,"tr_ps":0},"ports":{
            "a2d":[{"port":"a","node":"in"},{"port":"b","node":"in","tx_ps":5},
                   {"port":"c","node":"glitch","tx_ps":5}],
            "d2a":[{"port":"p","node":"n0"},{"port":"q","node":"n1"}]}}}"#,
        );
        let out = repeat(
            &b,
            &["--digital-backend", "icarus", "--probe", "v(n0),v(n1)"],
        );
        let log = b.bytes("cosim.events");
        let (a, b) = (edges(&log, "a"), edges(&log, "b"));
        assert_eq!((a.len(), b.len()), (4, 4));
        assert!(edges(&log, "c").is_empty());
        for ((t, level), (delayed, observed)) in a.into_iter().zip(b) {
            assert_eq!(level, observed);
            assert!((delayed - t - 5.).abs() < 1e-10, "{t} -> {delayed}");
        }
        assert_eq!(scalar(&out, "v(n0)"), 0.);
        assert_eq!(scalar(&out, "v(n1)"), 0.);
    }

    #[test]
    fn held_drive_checks_receiver_edges_after_the_cut_2083() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "Delayed data
Vdd vdd 0 1
Vck ck 0 PWL(0 0 200p 0 201p 1 300p 1 301p 0 600p 0 601p 1 700p 1 701p 0)
Vd d 0 PWL(0 0 100p 0 101p 1 400p 1 401p 0 580p 0 581p 1)
Vs s 0 PWL(0 0 500p 0 900p 1)
.tran 1p 1n
.end\n",
        );
        b.put("dut.sv", "module sar(input ck, d, input real s); endmodule");
        // The ramp forces an exchange between the two clock pulses in event mode.
        b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{
            "a2d":[{"port":"ck","node":"ck"},{"port":"d","node":"d","tx_ps":15}],
            "a2d_real":[{"port":"s","node":"s","delta_abs":0.05}]}},
            "checks":{"setup_hold":[{"name":"s","data":"d","clock":"ck","setup_ps":10,"hold_ps":10}]}}"#);
        for mode in ["event", "sampled"] {
            let image = format!("{mode}.ckp");
            let run = |args: &[&str]| {
                let common = ["--digital-backend", "icarus", "--mode", mode];
                let out = expect_code(b.cosim("dut.sp", &[&common[..], args].concat()), 1);
                scalar(&out, "timing_s_wire_setup_slack_s")
            };
            let cold = run(&["--save-at", "450ps", "--save-state", &image]);
            assert_eq!(cold, -5e-12);
            assert_eq!(
                run(&["--restart", &image, "--held-drive", "--no-wave"]),
                cold
            );
        }
    }

    #[test]
    fn celox_keeps_mapped_bit_names_with_unrelated_ranges_2084() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "Unequal pulses
Vdd vdd 0 1
Vck ck 0 pulse(0 1 1n 10p 10p 90p 1n)
Vcw ckw 0 pulse(0 1 1n 10p 10p 490p 1n)
R0 n0 0 10k
R1 n1 0 10k
R2 n2 0 10k
R3 n3 0 10k
.tran 10p 3n
.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{
            "a2d":[{"port":"clk","node":"ck"},{"port":"clkw","node":"ckw"}],
            "d2a":[{"port":"ph","nodes":["n0","n1","n2","n3"]}]}},
            "checks":{"pulse":[{"name":"w0","signal":"ph[0]","high_ps":300,"low_ps":100}]}}"#,
        );
        let celox = celox_available();
        for range in ["[1:0][3:0]", "[2*W-1:0]"] {
            let src = format!(
                "module sar #(parameter W=4)(input logic clk, clkw,
                output logic [0:3] ph, output logic {range} dbg);
                assign ph = {{clk,2'b00,clkw}}; assign dbg = 0; endmodule"
            );
            b.put("dut.sv", &src);
            let run = |backend| {
                let out = expect_code(b.cosim("dut.sp", &["--digital-backend", backend]), 1);
                assert!((scalar(&out, "timing_w0_wire_high_slack_s") + 200e-12).abs() < 1e-24);
                b.bytes("cosim.events")
            };
            let expected = run("icarus");
            if celox {
                assert_eq!(run("celox"), expected);
            }
            // Mapped ranges must fail before the runner is launched.
            b.put("dut.sv", &src.replace("[0:3]", range));
            let out = b.cosim(
                "dut.sp",
                &["--digital-backend", "celox", "--digital-bin", "./absent"],
            );
            assert!(
                String::from_utf8_lossy(&out.stderr).contains("COSIM-WIDTH"),
                "{out:?}"
            );
            expect_code(out, 3);
        }
    }

    #[test]
    fn adc_spectrum_is_invariant_to_fractional_clock_periods() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "ADC clock
.param f=250meg
Vdd vdd 0 1
Vck ck 0 PULSE(0 1 {0.5/f} 20p 20p {0.5/f-20p} {1/f})
Rc c 0 1k
.tran 20p {ceil(38/f*1e9)*1n}
.end",
        );
        b.put(
            "dut.sv",
            "`timescale 1ns/1ps
module sar(input clk, output reg stb, output reg [7:0] code);
    integer k;
    initial begin k = 0; code = 0; stb = 0; end
    always @(posedge clk) begin
        stb <= 1; code <= $rtoi(128 + 100*$sin(6.283185307179586*5*k/32)); k = k + 1;
    end
    always @(negedge clk) stb <= 0;
endmodule",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},
            "ports":{"a2d":[{"port":"clk","node":"ck"}],"d2a":[{"port":"stb","node":"c"}]},
            "captures":{"adc":{"code":"code","strobe":"stb"}}},
            "report":{"adc_spectrum":{"samples":32,"bin":5}}}"#,
        );
        let mut baseline = None;
        for f in ["f=250meg", "f=300meg", "f=48meg", "f=1.2g", "f=122.88meg"] {
            let out = success(b.cosim(
                "dut.sp",
                &[
                    "--digital-backend",
                    "icarus",
                    "--threads",
                    "1",
                    "--set",
                    f,
                    "--no-wave",
                ],
            ));
            let metrics = ["adc_enob", "adc_sinad_db", "adc_sfdr_dbc", "adc_thd_dbc"]
                .map(|key| scalar(&out, key));
            assert!((metrics[0] - 7.845).abs() < 0.0005);
            assert_eq!(metrics, *baseline.get_or_insert(metrics));
        }
    }

    #[test]
    fn scalar_inout_net_spellings_share_drive_and_sense() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "pad\nVdd vdd 0 1.2\nRp pad 0 1k\nRy y 0 1k\n.tran 1p 50p\n.end\n",
        );
        for kind in ["", "wire", "logic", "wire logic", "tri"] {
            b.put("dut.sv", &format!("module sar(inout {kind} pad, output y); assign pad = 1'b1; assign y = pad; endmodule"));
            for key in ["io", "acmi"] {
                b.put("map.json", &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"{key}":[{{"port":"pad","node":"pad"}}],"d2a":[{{"port":"y","node":"y"}}]}}}}}}"#));
                let out = success(b.cosim(
                    "dut.sp",
                    &[
                        "--digital-backend",
                        "icarus",
                        "--no-wave",
                        "--probe",
                        "v(pad),v(y)",
                    ],
                ));
                for pin in ["v(pad)", "v(y)"] {
                    assert!(
                        (scalar(&out, pin) - 1200. / 1050.).abs() < 1e-14,
                        "{kind} {key}: {out}"
                    );
                }
            }
        }
    }

    #[test]
    fn auto_connect_uses_the_preprocessed_top_2087() {
        let b = Bench::new();
        b.put(
            "dut.sv",
            "`ifdef REV_A
            module sar(output logic q); assign q=1; endmodule
            `else
            module sar(output logic q, en); assign q=1; assign en=1; endmodule
            `endif\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"auto_connect":true,"settings":{"vdd":"vdd"}}}"#,
        );
        let deck = "Auto\nVdd vdd 0 1\nRq q 0 1k\nRe en 0 1k\n.tran 10p 1n\n.end\n";
        b.put("dut.sp", deck);
        let run = |args: &[&str]| {
            b.cosim(
                "dut.sp",
                &[&["--digital-backend", "icarus"][..], args].concat(),
            )
        };
        let report = success(run(&["--ie-report", "--json"]));
        assert!(report.contains(r#""port":"en","node":"en""#), "{report}");
        let out = success(run(&["--no-wave", "--probe", "v(en)"]));
        assert!((scalar(&out, "v(en)") - 1000. / 1050.).abs() < 1e-14);
        b.put("dut.sp", &deck.replace("Re en 0 1k\n", ""));
        let out = run(&[]);
        assert!(String::from_utf8_lossy(&out.stderr).contains(r#""code":"unmatched","port":"en""#));
        expect_code(out, 3);
        success(run(&["-D", "REV_A", "--no-wave"]));
    }

    #[test]
    fn auto_connect_reads_initializers_and_non_ansi_bus_declarations() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "auto\nVdd vdd 0 1\nVa a 0 1\nV0 b_0 0 0\nV1 b_1 0 1\nRq q 0 1k\n.tran 1p 10p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"auto_connect":true}}"#,
        );
        for body in [
            "(input a, output reg q = 0); always @* q = a;",
            "(input a, output reg q = 1'b0); always @* q = a;",
            "(a,b,q); input a; input [1:0] b; output q; assign q = b[1];",
        ] {
            b.put("dut.sv", &format!("module sar{body} endmodule"));
            let out = success(b.cosim(
                "dut.sp",
                &[
                    "--digital-backend",
                    "icarus",
                    "--no-wave",
                    "--probe",
                    "v(q)",
                ],
            ));
            assert!(
                (scalar(&out, "v(q)") - 1000. / 1050.).abs() < 1e-14,
                "{out}"
            );
        }
    }

    #[test]
    fn auto_connect_rejects_ascending_sv_even_with_width_only_celox_ports() {
        let b = Bench::new();
        // Exercise the normalized V4 declaration even without the companion.
        #[cfg(unix)]
        executable::write(
            &b.0.join("width-only"),
            "#!/bin/sh\ntest \"$1\" = --emit-ports || exit 1\necho 'module sar(output [2:0] data); endmodule'\n",
        )
        .unwrap();
        b.put("dut.sp", "auto\nVdd vdd 0 1\nR0 data[0] 0 1k\nR1 data[1] 0 1k\nR2 data[2] 0 1k\n.tran 1p 15p\n.end\n");
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"auto_connect":true,"settings":{"tr_ps":0}}}"#,
        );
        let celox = celox_available();
        for range in ["0:2", "5:3"] {
            b.put(
                "dut.sv",
                &format!("module sar(output wire [{range}] data); assign data=3'b100; endmodule"),
            );
            #[cfg(unix)]
            reject(
                &b,
                &[
                    "--digital-backend",
                    "celox",
                    "--digital-bin",
                    "./width-only",
                ],
                "COSIM-AUTO-CONNECT",
            );
            for backend in ["icarus", "xezim"] {
                reject(&b, &["--digital-backend", backend], "COSIM-AUTO-CONNECT");
            }
            if celox {
                reject(&b, &["--digital-backend", "celox"], "COSIM-AUTO-CONNECT");
            }
        }
        assert!(!b.0.join("cosim.events").exists());
        b.put(
            "dut.sv",
            "module sar(output wire [2:0] data); assign data=3'b100; endmodule",
        );
        for backend in std::iter::once("icarus").chain(celox.then_some("celox")) {
            let out = repeat(
                &b,
                &[
                    "--digital-backend",
                    backend,
                    "--probe",
                    "v(data[2]),v(data[0])",
                ],
            );
            assert!((scalar(&out, "v(data[2])") - 1000. / 1050.).abs() < 1e-14);
            assert_eq!(scalar(&out, "v(data[0])"), 0.);
        }
        if celox {
            b.put("Veryl.toml", "[project]\nname = 'bus'\nversion = '0.1.0'\n");
            b.put(
                "dut.veryl",
                "pub module sar (data: output logic<3>,) { assign data = 3'b100; }",
            );
            let out = repeat_project(
                &b,
                &["--veryl", "Veryl.toml"],
                &["--probe", "v(data[2]),v(data[0])"],
            );
            assert!((scalar(&out, "v(data[2])") - 1000. / 1050.).abs() < 1e-14);
            assert_eq!(scalar(&out, "v(data[0])"), 0.);
        }
    }

    fn host_bench() -> Bench {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "host\nVdd vdd 0 1\nRa a 0 1k\nRb b 0 1k\n.tran 1p 15p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{
            "host":[{"port":"sel","width":2,"init":"10"}],
            "d2a":[{"port":"a","node":"a"},{"port":"b","node":"b"}]}}}"#,
        );
        b.put(
            "input.dtl",
            "#zams.dtl/1 tick_fs=1000\n5 sel 01\n10 sel 10\n",
        );
        b
    }

    #[test]
    fn package_typedef_host_drives_the_declared_bits() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "host\nVdd vdd 0 1\nV0 a0 0 0\nV1 a1 0 1\nR0 qa 0 1k\nR1 qb 0 1k\n.tran 10p 1n\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
            "host":[{"port":"sel","width":2,"init":"10"}],
            "a2d":[{"port":"a","nodes":["a0","a1"]}],
            "d2a":[{"port":"qa","node":"qa"},{"port":"qb","node":"qb"}]}}}"#,
        );
        b.put(
            "dut.sv",
            "`timescale 1ps/1fs
            package p; typedef logic [1:0] sel_t; endpackage
            module sar(input wire [1:0] a, input p::sel_t sel, output wire qa, qb);
                assign qa = sel[0] ^ a[0];
                assign qb = sel[1] & a[1];
            endmodule",
        );
        let out = success(b.cosim(
            "dut.sp",
            &[
                "--digital-backend",
                "icarus",
                "--no-wave",
                "--probe",
                "v(qa),v(qb),d(sel[0]),d(sel[1])",
            ],
        ));
        assert_eq!(scalar(&out, "d(sel[0])"), 0.);
        assert_eq!(scalar(&out, "d(sel[1])"), 1.);
        assert_eq!(scalar(&out, "v(qa)"), 0.);
        assert!((scalar(&out, "v(qb)") - 1000. / 1050.).abs() < 1e-12);
    }

    #[test]
    fn host_constant_ranges_and_packed_types_preserve_bit_order() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "host\nVdd vdd 0 1\nR1 q 0 1k\n.tran 1n 20n\n.end\n",
        );
        for (ty, init, high, low) in [
            ("logic [3:0]", "1010", 3, 0),
            ("logic [2*W-1:0]", "1010", 3, 0),
            ("logic [p::W-1:0]", "1010", 3, 0),
            ("logic [BITS-1:0]", "1010", 3, 0),
            ("logic [2**W-1:0]", "1010", 3, 0),
            ("logic [(1<<W)-1:0]", "1010", 3, 0),
            ("p::word_t [1:0]", "1010", 3, 0),
            ("word_t [1:0]", "1010", 3, 0),
            ("logic [$clog2(16)-1:0]", "1010", 3, 0),
            ("logic [W:W+p::W-1]", "1010", 2, 5),
            ("logic [1:0][1:0]", "1010", 3, 0),
            ("p::state_t", "10", 1, 0),
            ("p::pair_t", "1010", 3, 0),
        ] {
            b.put(
                "map.json",
                &format!(
                    r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd"}},"ports":{{
                "host":[{{"port":"sel","width":{},"init":"{init}"}}],
                "d2a":[{{"port":"q","node":"q"}}]}}}}}}"#,
                    init.len()
                ),
            );
            let check = if init.len() == 2 { "p::C" } else { "4'b1010" };
            b.put(
                "dut.sv",
                &format!(
                    "package p;
                parameter W=4, BITS=W;
                typedef logic [1:0] word_t;
                typedef enum logic [1:0] {{A,B,C,D}} state_t;
                typedef struct packed {{logic [1:0] a,b;}} pair_t;
            endpackage
            module sar import p::*; #(parameter W=2) (input {ty} sel, output q,
                output [2*W-1:0] dbg, output [1:0][1:0] trace);
                assign q = sel == {check};
                assign dbg = '0;
                assign trace = '0;
            endmodule"
                ),
            );
            let msb = format!("d(sel[{high}])");
            let lsb = format!("d(sel[{low}])");
            let out = b.deterministic_recording(&["--probe", &format!("v(q),{msb},{lsb}")]);
            assert_eq!(scalar(&out, &msb), 1.);
            assert_eq!(scalar(&out, &lsb), 0.);
            assert!((scalar(&out, "v(q)") - 1000. / 1050.).abs() < 1e-14, "{ty}");
        }
    }

    #[test]
    fn host_rejects_unresolved_and_mismatched_explicit_ranges() {
        let b = host_bench();
        for (range, reason) in [
            ("W-1:0", "COSIM-WIDTH: unresolved range [W-1:0] on sar.sel"),
            ("2:0", "COSIM-WIDTH: host width mismatch on sel"),
        ] {
            b.put(
                "dut.sv",
                &format!(
                    "module sar(input wire [{range}] sel, output a,b);
                     localparam W=2;
                     assign a=sel[1]; assign b=sel[0]; endmodule"
                ),
            );
            reject(&b, &["--digital-backend", "icarus"], reason);
        }
    }

    #[test]
    fn host_probes_waves_and_stimulus_use_declared_indices() {
        let b = host_bench();
        for (left, right) in [(0, 1), (5, 4)] {
            b.put(
                "dut.sv",
                &format!(
                    "module sar(input [{left}:{right}] sel, output a,b);
                assign a=sel[{left}]; assign b=sel[{right}]; endmodule"
                ),
            );
            let msb = format!("d(sel[{left}])");
            let lsb = format!("d(sel[{right}])");
            let probes = format!("{msb},{lsb},d(a),d(b)");
            let out = repeat(
                &b,
                &[
                    "--digital-backend",
                    "icarus",
                    "--branch-stim",
                    "input.dtl",
                    "--probe",
                    &probes,
                ],
            );
            let mut wave = b.wave("cosim.zwf");
            for (host, pin, value) in [(&msb, "d(a)", 1.), (&lsb, "d(b)", 0.)] {
                assert_eq!(scalar(&out, host), value);
                assert_eq!(scalar(&out, pin), value);
                assert_eq!(column(&mut wave, host), column(&mut wave, pin));
            }
            let events = String::from_utf8(b.bytes("cosim.events")).unwrap();
            assert!(events.contains(&format!("5.0000000000000000\thost\tsel[{left}]\t0")));
            assert!(events.contains(&format!("5.0000000000000000\thost\tsel[{right}]\t1")));
            let trials = success(b.run(&[
                "mc",
                "--analysis",
                "cosim",
                "--runs",
                "2",
                "--netlist",
                "dut.sp",
                "--sv",
                "dut.sv",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "--digital-backend",
                "icarus",
                "--probe",
                &probes,
            ]));
            assert_eq!(trials.matches(",ok,1,0,1,0,").count(), 2, "{trials}");
        }
        for probe in ["d(sel[0])", "d(sel[1])"] {
            reject(
                &b,
                &["--digital-backend", "icarus", "--probe", probe],
                "unknown cosim probe",
            );
        }
        fs::create_dir(b.0.join("inc")).unwrap();
        b.put("inc/sel.svh", "`define SELECT [5:4]\n");
        b.put(
            "dut.sv",
            "`include \"sel.svh\"\nmodule sar(input `SELECT sel, output a,b);
            assign a=sel[5]; assign b=sel[4]; endmodule",
        );
        let out = repeat(
            &b,
            &[
                "--digital-backend",
                "icarus",
                "-Iinc",
                "--probe",
                "d(sel[5])",
            ],
        );
        assert_eq!(scalar(&out, "d(sel[5])"), 1.);
    }

    #[test]
    fn host_ranges_follow_the_mixed_top_and_reject_unknown_sv_bounds() {
        let b = host_bench();
        b.put(
            "dut.sv",
            "typedef logic [0:1] sel_t; module sar(input sel_t sel, output a,b);
             assign a=sel[0]; assign b=sel[1]; endmodule",
        );
        reject(
            &b,
            &["--digital-backend", "icarus", "--probe", "d(sel[0])"],
            "COSIM-WIDTH",
        );
        if !celox_available() {
            return;
        }
        b.put(
            "Veryl.toml",
            "[project]\nname = 'mixed'\nversion = '0.1.0'\n",
        );
        b.put(
            "core.veryl",
            "pub module Core (d: input logic, q: output logic,) { assign q = d; }",
        );
        let mixed = ["--veryl", "core.veryl"];
        reject(&b, &mixed, "COSIM-WIDTH");
        b.put(
            "dut.sv",
            "module sar(input [0:1] sel, output a,b);
             assign a=sel[0]; assign b=sel[1]; endmodule",
        );
        b.put("project.f", "dut.sv\n");
        let probes = [
            "--branch-stim",
            "input.dtl",
            "--probe",
            "d(sel[0]),d(sel[1]),d(a),d(b)",
        ];
        let options = [&mixed[..], &probes].concat();
        for sources in [["--sv", "dut.sv"], ["-f", "project.f"]] {
            let out = repeat_project(&b, &sources, &options);
            let mut wave = b.wave("cosim.zwf");
            for (host, pin, value) in [("d(sel[0])", "d(a)", 1.), ("d(sel[1])", "d(b)", 0.)] {
                assert_eq!(scalar(&out, host), value);
                assert_eq!(column(&mut wave, host), column(&mut wave, pin));
            }
        }
        b.put(
            "dut.sv",
            "module child(input d, output q); assign q=d; endmodule",
        );
        b.put(
            "core.veryl",
            "pub module sar (sel: input logic<2>, a: output logic, b: output logic,) {
                assign a = sel[1]; assign b = sel[0];
            }",
        );
        let out = repeat(&b, &options);
        assert_eq!(scalar(&out, "d(sel[1])"), 1.);
        assert_eq!(scalar(&out, "d(sel[0])"), 0.);
    }

    #[test]
    fn raw_pad_procedural_reads_follow_the_pullup() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "pad\nVdd vdd 0 1\nRp vdd pad 1k\nR0 q 0 1k\n.tran 10p 1n\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
            "io":[{"port":"pad","node":"pad"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
        );
        let check = |backend: &str, bin: &str, body| {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1fs
                    module sar(inout wire pad, output logic q);
                        function automatic logic f(input logic v); f=v; endfunction
                        assign pad = 1'bz;
                        {body}
                    endmodule"
                ),
            );
            let out = b.cosim(
                "dut.sp",
                &native(backend, bin, &["--no-wave", "--probe", "v(q)"]),
            );
            let q = scalar(&expect_code(out, 0), "v(q)");
            assert!((q - 1000. / 1050.).abs() < 1e-14, "{body}: {q}");
        };
        for body in [
            "always_comb begin q=0; unique case (pad) 1: q=f(1); default: q=f(0); endcase end",
            "always_comb begin q=0; priority case (pad) 1: q=f(1); default: q=f(0); endcase end",
            "function automatic logic g(input logic dummy); logic t; t=dummy; return f(pad); endfunction assign q=g(pad);",
        ] {
            check("icarus", "iverilog", body);
        }
        // Icarus 12 does not parse unique if.
        if let Some(bin) = xezim::binary() {
            check(
                "xezim",
                bin.to_str().unwrap(),
                "always_comb begin q=0; unique if (pad) q=f(1); else q=f(0); end",
            );
        }
    }

    #[test]
    fn raw_pad_rejects_child_and_gate_drives_but_preserves_direct_assign() {
        let b = Bench::new();
        b.put(
            "dut.sp",
            "pad\nVdd vdd 0 1\nRpu vdd pad 1k\n.tran 1p 15p\n.end\n",
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"ports":{
            "inout":[{"port":"pad","node":"pad","rlo":50,"tr_ps":0}]}}}"#,
        );
        let dut = |drive| {
            b.put(
                "dut.sv",
                &format!(
                    "module child(inout wire p); assign p=1'b0; endmodule
            module sar(inout wire pad); {drive} endmodule"
                ),
            )
        };
        for drive in ["child u(.p(pad));", "bufif1 g(pad,1'b0,1'b1);"] {
            dut(drive);
            for backend in ["xezim", "icarus"] {
                reject(
                    &b,
                    &["--digital-backend", backend],
                    "COSIM-INOUT: child or gate connection to pad",
                );
            }
        }
        dut("assign pad = 1'b0;");
        let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
        peers.extend(xezim::binary().map(|bin| ("xezim", bin)));
        for (backend, bin) in peers {
            let out = repeat(
                &b,
                &[
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--probe",
                    "v(pad)",
                ],
            );
            assert!((scalar(&out, "v(pad)") - 50. / 1050.).abs() < 1e-14);
        }
    }
}

#[test]
fn xezim_lookup_prefers_configuration_then_path_then_workspace_release() {
    use std::path::Path;
    use zams_cli::env_compat::executable_path;

    let b = Bench::new();
    let manifest = b.0.join("crates/zams-cli");
    let release = executable_path(b.0.join("xezim/target/release/xezim"));
    fs::create_dir_all(&manifest).unwrap();
    fs::create_dir_all(release.parent().unwrap()).unwrap();
    fs::write(&release, []).unwrap();
    let bin = b.0.join("bin");
    fs::create_dir(&bin).unwrap();
    let resolve = |configured| xezim::locate(configured, bin.as_os_str(), &manifest);
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&release, fs::Permissions::from_mode(0o644)).unwrap();
        assert_eq!(resolve(None), None);
        fs::set_permissions(&release, fs::Permissions::from_mode(0o755)).unwrap();
    }
    assert_eq!(resolve(None), Some(release.clone()));
    let worktree = b.0.join("worktrees/wt-test/crates/zams-cli");
    assert_eq!(
        xezim::locate(None, bin.as_os_str(), &worktree),
        Some(release.clone())
    );
    assert_eq!(
        xezim::locate(None, bin.as_os_str(), &worktree.join("deeper")),
        None
    );
    let on_path = executable_path(bin.join("xezim"));
    fs::copy(&release, &on_path).unwrap();
    assert_eq!(resolve(None), Some(on_path.clone()));
    assert_eq!(resolve(Some(Path::new("xezim"))), Some(on_path));
    assert_eq!(resolve(Some(&release)), Some(release.clone()));
    assert_eq!(resolve(Some(Path::new("missing"))), None);
}

#[test]
fn sar_matches_pure_analog_decisions_and_crossings_and_replays_bit_exactly() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    b.put("map.json", include_str!("cosim/map.json"));
    for (vin, expected) in [("0.68", 5), ("0.32", 2)] {
        let deck = include_str!("cosim/sar.cir").replace("0.68", vin);
        b.put("sar.cir", &deck);
        // The reference determines each retained DAC bit from the analog input
        // and prior retained bits. It consumes no SV outputs or event log.
        b.put(
            "reference.cir",
            &deck.replace(
                ".end",
                &format!("{}\n.end", include_str!("cosim/reference.inc")),
            ),
        );
        success(b.run(&[
            "sim",
            "--netlist",
            "reference.cir",
            "--probe",
            "v(cmp),v(b0),v(b1),v(b2)",
            "--wave-out",
            "reference.zwf",
        ]));
        let mut reference = b.wave("reference.zwf");
        let reference_code = code(&mut reference, ["v(b0)", "v(b1)", "v(b2)"]);
        assert_eq!(reference_code, expected);
        let times = column(&mut reference, "time_s");
        let values = column(&mut reference, "v(cmp)");
        let mut high = values[0] >= 0.52;
        let mut crossings = vec![];
        for (t, v) in times.windows(2).zip(values.windows(2)) {
            let threshold = if high { 0.48 } else { 0.52 };
            if (high && v[1] <= threshold) || (!high && v[1] >= threshold) {
                high = !high;
                let at = t[0] + (t[1] - t[0]) * (threshold - v[0]) / (v[1] - v[0]);
                crossings.push((at * 1e12, u8::from(high)));
            }
        }
        assert!(crossings.len() >= 2);
        let mut baseline = None;
        for (run, threads) in ["1", "1", "20", "20"].into_iter().enumerate() {
            let wave_path = format!("sar-{vin}-{run}.zwf");
            let event_path = format!("sar-{vin}-{run}.events");
            let out = success(b.cosim(
                "sar.cir",
                &[
                    "--digital-backend",
                    "icarus",
                    "--threads",
                    threads,
                    "--wave-out",
                    &wave_path,
                    "--event-log",
                    &event_path,
                ],
            ));
            let log = b.bytes(&event_path);
            let hash = zams_solve::fnv1a(zams_solve::FNV_OFFSET, &log);
            assert!(out
                .lines()
                .any(|l| l == format!("event_log_hash={hash:016x}")));
            assert!(out.contains(&format!("SAR code {reference_code:03b}")));
            let mut wave = b.wave(&wave_path);
            assert_eq!(
                code(&mut wave, ["d(trial[0])", "d(trial[1])", "d(trial[2])"]),
                reference_code
            );
            let sample_times = column(&mut wave, "time_s");
            let sampled: Vec<_> = column(&mut wave, "d(cmp)")
                .windows(2)
                .zip(&sample_times[1..])
                .filter(|(bits, _)| bits[0] != bits[1])
                .map(|(bits, t)| (t * 1e12, bits[1] as u8))
                .collect();
            assert_eq!(sampled.len(), crossings.len());
            for ((tm, bit), &(ta, expected_bit)) in sampled.into_iter().zip(&crossings) {
                assert_eq!(bit, expected_bit);
                assert!((tm - ta).abs() <= 1., "sampled {tm} vs {ta} ps");
            }
            let mixed = edges(&log, "cmp");
            assert_eq!(mixed.len(), crossings.len());
            for ((tm, bit), &(ta, expected_bit)) in mixed.into_iter().zip(&crossings) {
                assert_eq!(bit, expected_bit);
                assert!((tm - ta).abs() <= 1., "{tm} vs {ta} ps");
            }
            let recording = (log, b.bytes(&wave_path));
            assert_eq!(
                baseline.get_or_insert_with(|| recording.clone()),
                &recording
            );
        }
    }
}

#[test]
fn spectre_supply_droop_hysteresis_and_four_state_drives() {
    let b = Bench::new();
    b.put(
        "rails.scs",
        "simulator lang=spectre
Vdd (dd 0) vsource type=pwl file=\"supply.pwl\"
Vss (ss 0) vsource dc=0.2
Vpad (fixed 0) vsource dc=0.85
Rpull (dd pin) resistor r=1000
run tran stop=22p step=1p",
    );
    b.put("supply.pwl", "0 2.2\n10p 1.2\n20p 2.2\n");
    b.put("map.json",r#"{"schema_version":3,"structure":{"sample_ps":4,"settings":{"vdd":"dd","vss":"ss","low_ratio":0.4,"high_ratio":0.5,"rhi":40,"rlo":80,"rz":1000000},"ports":{
      "a2d":[{"port":"cmp","node":"fixed"}],"d2a":[{"port":"pin","node":"pin"}]}}}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps
module sar(input wire cmp, output reg pin);
initial begin pin=1'bx; #4 pin=1'bz; #4 pin=1; #4 pin=0; end
endmodule",
    );
    success(b.cosim("rails.scs", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.zwf");
    assert_eq!(column(&mut w, "d(cmp)"), [0., 0., 1., 1., 1., 0., 0.]);
    assert_eq!(column(&mut w, "d(pin)"), [2., 3., 1., 0., 0., 0., 0.]);
    let dd = column(&mut w, "v(dd)");
    let pad = column(&mut w, "v(pin)");
    for i in 0..pad.len() {
        let (up, down) = match i {
            0 => (1. / 40., 1. / 80.),
            1 => (0., 1e-6),
            2 => (1. / 40., 0.),
            _ => (0., 1. / 80.),
        };
        let ideal = ((up + 0.001) * dd[i] + down * 0.2) / (up + 0.001 + down);
        assert!(
            (ideal - pad[i]).abs() < 1e-8,
            "sample {i}: {ideal} vs {}",
            pad[i]
        );
    }
    let edge = edges(&b.bytes("cosim.events"), "cmp");
    assert_eq!(edge.len(), 2);
    for ((time, bit), (t, b)) in edge.into_iter().zip([(7., 1), (16.25, 0)]) {
        assert_eq!(bit, b);
        assert!((time - t).abs() < 1e-6);
    }
    assert!((*column(&mut w, "time_s").last().unwrap() - 22e-12).abs() < 1e-25);
}

#[test]
fn wide_four_state_reply_and_nonblocking_sample_order() {
    let b = Bench::new();
    b.put(
        "wide.cir",
        "wide bus\nVdd vdd 0 1\nVmid mid 0 0.5\nRload q 0 1k\n.tran 1p 4p\n.end",
    );
    let mut nodes = vec!["\"0\""; 65];
    nodes[0] = "\"vdd\"";
    nodes[1] = "\"mid\"";
    nodes[64] = "\"vdd\"";
    b.put(
        "map.json",
        &format!(
            r#"{{"schema_version":3,"structure":{{"ports":{{"a2d":[{{"port":"sense","nodes":[{}]}}],"d2a":[{{"port":"q","node":"q"}}]}}}}}}"#,
            nodes.join(",")
        ),
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input wire [64:0] sense, output reg q);
initial begin
    q = 0;
    #1 q <= (sense === {1'b1, 62'b0, 2'bx1});
    #1.25 q = 0;
    #0.25 q = 1;
end
endmodule",
    );
    success(b.cosim("wide.cir", &["--wave-grid", "uniform"]));
    let mut wave = b.wave("cosim.zwf");
    assert_eq!(column(&mut wave, "d(q)"), [0., 1., 1., 1., 1.]);
    assert_eq!(column(&mut wave, "d(sense[1])"), [2.; 5]);
}

#[test]
fn rejects_bad_maps_unsupported_backends_and_incomplete_sessions() {
    let b = Bench::new();
    b.put("sar.cir", include_str!("cosim/sar.cir"));
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    let map = include_str!("cosim/map.json");
    for bad in [
        map.replace("b0", "typo"),
        map.replace("0.48", "0.9"),
        map.replace("\"vdd\":", "\"vdd\":\"vdd\", \"vdd\":"),
        map.replace("ready", "bad.name"),
        map.replace(", \"b2\"", ""),
    ] {
        b.put("map.json", &bad);
        assert!(!b.cosim("sar.cir", &[]).status.success());
    }
    b.put("map.json", map);
    for backend in ["unknown", "unsupported"] {
        let out = b.cosim("sar.cir", &["--digital-backend", backend]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("unsupported digital backend"));
    }
    b.put(
        "dut.sv",
        "module sar(input cmp, ready, output [2:0] trial); initial $finish; endmodule",
    );
    let out = b.cosim("sar.cir", &[]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("before exchange"));
    assert!(!b.0.join("cosim.zwf").exists());
    assert!(!b.0.join("cosim.events").exists());

    // Drive the opposite of the declared default. An omitted pin with a
    // default must fail before any backend can treat it as an open wire.
    b.put(
        "default.sp",
        "input default\nVdd vdd 0 1\nVa a 0 0\nRq q 0 1k\n.tran 1p 5p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    let mut backends = vec![vec!["--digital-backend", "icarus"]];
    let xe = xezim::binary();
    if let Some(bin) = &xe {
        backends.push(vec![
            "--digital-backend",
            "xezim",
            "--digital-bin",
            bin.to_str().unwrap(),
        ]);
    }
    for mut args in backends {
        args.extend(["--probe", "d(q)", "--no-wave"]);
        let dut = "`timescale 1ps/1ps\nmodule sar(input logic a=1'b1, output wire q); assign q=a; endmodule";
        b.put(
            "dut.sv",
            &dut.replace("output", "input logic rst=1'b1, output"),
        );
        let out = b.cosim("default.sp", &args);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("COSIM-INPUT-UNBOUND"),
            "{out:?}"
        );
        b.put("dut.sv", dut);
        let out = success(b.cosim("default.sp", &args));
        assert_eq!(boundary::scalar(&out, "d(q)"), 0.);
    }
}

fn inverter(b: &Bench) {
    b.put(
        "inverter.cir",
        "inverter\nVdd vdd 0 1\nVin input 0 PWL(0 0 1p 0 2p 1)\nRload pad 0 1k\n.tran 1p 3p\n.end",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"cmp","node":"input"},{"port":"rail","node":"VDD"},{"port":"zero","node":"gnd"}],"d2a":[{"port":"drv","node":"pad"}]}}}"#);
    b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(input cmp,rail,zero, output drv); assign drv = ~cmp; initial $write(\"DUT startup\"); endmodule");
}

#[cfg(unix)]
#[test]
fn default_icarus_honors_env_only_override_even_for_veryl_named_sv_sources() {
    let b = Bench::new();
    inverter(&b);
    executable::write(
        &b.0.join("compiler"),
        "#!/bin/sh\necho invoked > marker\nexec iverilog \"$@\"\n",
    )
    .unwrap();
    for source in ["dut.sv", "dut.veryl", "Veryl.toml"] {
        if source != "dut.sv" {
            fs::copy(b.0.join("dut.sv"), b.0.join(source)).unwrap();
        }
        let output = b
            .command(&[
                "cosim",
                "--netlist",
                "inverter.cir",
                "--connect",
                "map.json",
                "--sv",
                source,
                "--top",
                "sar",
                "--wave-out",
                &format!("{source}.zwf"),
                "--event-log",
                &format!("{source}.events"),
            ])
            .env("ZAMS_DIGITAL_BIN", b.0.join("compiler"))
            .env("XEZIM_BIN", "wrong-xezim")
            .output()
            .unwrap();
        assert!(success(output).contains("DUT startup"));
        assert_eq!(b.bytes("marker"), b"invoked\n");
        fs::remove_file(b.0.join("marker")).unwrap();
    }
}

#[cfg(unix)]
#[test]
fn external_controller_rejects_unterminated_crlf_and_four_state_frames() {
    let b = Bench::new();
    inverter(&b);
    b.put("controller.veryl", "module sar {}");
    executable::write(
        &b.0.join("peer"),
        "#!/bin/sh\nprintf 'ZAMS_COSIM 0\\n'\nread -r senses\nprintf '%s' \"$DRIVE\"\n",
    )
    .unwrap();
    for mode in ["event", "sampled"] {
        for (frame, reason) in [
            ("ZAMS_COSIM 0 0", "protocol mismatch"),
            ("ZAMS_COSIM 0 0\r\n", "protocol mismatch"),
            ("ZAMS_COSIM 0 x\n", "protocol mismatch"),
            ("ZAMS_COSIM 0 z\n", "protocol mismatch"),
        ] {
            let out = b
                .command(&[
                    "cosim",
                    "--netlist",
                    "inverter.cir",
                    "--connect",
                    "map.json",
                    "--veryl",
                    "controller.veryl",
                    "--top",
                    "sar",
                    "--mode",
                    mode,
                    "--digital-backend",
                    "cmd",
                    "--digital-bin",
                    "./peer",
                ])
                .env("DRIVE", frame)
                .output()
                .unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains(reason),
                "{frame:?}: {err}"
            );
            assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
        }
    }
}

#[cfg(unix)]
#[test]
fn closed_reply_pipe_reports_the_unfinished_exchange() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    // Close stdin before announcing the frame so the reply must get EPIPE.
    for script in [
        "#!/bin/sh\nexec 0<&-\necho 'ZAMS_COSIM 0'\n",
        "#!/bin/sh\necho 'ZAMS_COSIM 0'\nread -r senses\nexec 0<&-\necho 'ZAMS_COSIM 0 0'\n",
    ] {
        b.put("backend", &handshaking_peer(script));
        fs::set_permissions(b.0.join("backend"), fs::Permissions::from_mode(0o700)).unwrap();
        let out = b.cosim(
            "inverter.cir",
            &["--digital-backend", "sv-cmd", "--digital-bin", "./backend"],
        );
        assert!(!out.status.success());
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("SV stopped before exchange at 0 ps"), "{err}");
        assert!(!b.0.join("cosim.zwf").exists());
        assert!(!b.0.join("cosim.events").exists());
    }
}

#[cfg(unix)]
#[test]
fn vpi_v1_loopback_fst_matches_repeated_wave_exports() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output drv);
    assign drv = cmp;
endmodule",
    );
    for id in ["first", "second"] {
        let live = format!("{id}.fst");
        b.recording(
            "inverter.cir",
            "sar",
            id,
            &[
                "--digital-backend",
                "icarus",
                "--sync",
                "vpi",
                "--mode",
                "sampled",
                "--wave-grid",
                "uniform",
                "--fst-out",
                &live,
            ],
        );
        let wave = format!("{id}.zwf");
        let events = format!("{id}.events");
        let mut recording = b.wave(&wave);
        assert_eq!(column(&mut recording, "d(cmp)"), [0., 0., 1., 1.]);
        assert_eq!(column(&mut recording, "d(drv)"), [0., 0., 1., 1.]);
        let pad = column(&mut recording, "v(pad)");
        assert!(pad[0] < 0.1 && pad[3] > 0.9);
        assert!(!b.bytes(&events).is_empty());
        let offline = format!("{id}-export.fst");
        success(b.run(&[
            "wave", "export", &wave, "--format", "fst", "--events", &events, "--out", &offline,
        ]));
        let bytes = b.bytes(&live);
        // The FST header stores the first and last ticks in femtoseconds.
        assert_eq!(&bytes[9..17], &0u64.to_be_bytes());
        assert_eq!(&bytes[17..25], &3000u64.to_be_bytes());
        assert_eq!(bytes[73] as i8, -15);
        assert_eq!(bytes, b.bytes(&offline));
    }
    for ext in ["zwf", "events", "fst"] {
        assert_eq!(
            b.bytes(&format!("first.{ext}")),
            b.bytes(&format!("second.{ext}"))
        );
    }
}

#[test]
fn cosim_fst_preserves_wire_and_eenet_pulses_between_xwf2_samples() {
    use std::io::Cursor;
    use zams_cli::fst::{
        Decl::{Scope, Upscope, Var},
        Kind::{Real, Wire},
        Writer,
    };

    let b = wire_and_norton_net_pulse();
    b.recording(
        "dut.sp",
        "sar",
        "pulse",
        &[
            "--tick",
            "100fs",
            "--wave-grid",
            "uniform",
            "--fst-out",
            "live.fst",
        ],
    );

    // Only the event log sees the pulse. The sampled node voltages stay flat
    // even when the receiver and the Norton words change between rows.
    let mut wave = b.wave("pulse.zwf");
    assert_eq!(column(&mut wave, "time_s"), [0., 4e-12]);
    assert_eq!(column(&mut wave, "d(pad__out)"), [3., 3.]);
    assert_eq!(column(&mut wave, "r(bias)"), [0., 0.]);
    // FST handles follow declaration order, with Norton values before the wires.
    let declarations = [
        Scope("cosim"),
        Scope("analog"),
        Var("v(0)", Real),
        Var("v(b)", Real),
        Var("v(p)", Real),
        Var("v(vdd)", Real),
        Var("r(bias)", Real),
        Var("r(bias__g)", Real),
        Var("r(bias__j)", Real),
        Upscope,
        Scope("digital"),
        Var("pad__out", Wire),
        Var("pad__oe", Wire),
        Var("pad", Wire),
        Upscope,
        Upscope,
    ];
    let idle = [0., 0., 0., 1., 0., 0., 0., 3., 0., 0.];
    let active = [0., 0., 0., 1., 1., 0.25, 0.5, 1., 1., 1.];
    let export = ["wave", "export", "pulse.zwf", "--format", "fst"];
    for (out, events) in [
        ("merged.fst", &["--events", "pulse.events"][..]),
        ("samples.fst", &[]),
    ] {
        success(b.run(&[&export[..], &["--out", out], events].concat()));
        let mut expected = Cursor::new(Vec::new());
        let mut writer = Writer::new_scoped(&mut expected, declarations).unwrap();
        writer.row(0, &idle).unwrap();
        if !events.is_empty() {
            writer.row(1200, &active).unwrap();
            writer.row(2700, &idle).unwrap();
            assert_eq!(b.bytes("live.fst"), b.bytes(out));
        }
        writer.row(4000, &idle).unwrap();
        writer.finish().unwrap();
        assert_eq!(b.bytes(out), expected.into_inner(), "{out}");
    }
}

#[test]
fn portable_norton_sums_elaborated_generate_drivers() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "generated pad\nVdd vdd 0 1.2\nVa a 0 1.2\nRp pad 0 1k\n.tran 1p 50p\n.end\n",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"a2d":[{"port":"a","node":"a"}],"io_udn":[{"port":"pad","node":"pad"}]}}}"#);
    for (body, resistance) in [
        (
            "genvar i; generate for (i=0; i<N; i=i+1) begin : g
            assign pad = norton_thv(a, 1.2, 600.0);
          end endgenerate",
            300.,
        ),
        (
            "generate if (N==1) begin : g1
            assign pad = norton_thv(a, 1.2, 100.0);
          end else begin : g2
            assign pad = norton_thv(a, 1.2, 200.0);
          end endgenerate",
            200.,
        ),
        (
            "if (N==0) assign pad = norton_thv(a, 1.2, 0.0);
          for (genvar i=0; i<0; i++) assign pad = norton_isrc(1,1.0);
          assign pad = norton_thv(a, 1.2, 200.0);",
            200.,
        ),
        (
            "for (genvar i=0; i<N; i++) begin : g
                for (genvar j=0; j<N; j++) begin : h
                    assign pad = norton_thv(a, 1.2, 1200.0);
                end
            end",
            300.,
        ),
        (
            "for (genvar i=N; i>0; i--) begin : g
            if (i==2) assign pad = norton_thv(a, 1.2, 100.0*i);
          end",
            200.,
        ),
    ] {
        b.put("dut.sv", &format!("`timescale 1ps/1ps\nimport zams_norton_pkg::*;\nmodule sar #(parameter N=2)(input logic a, inout norton_net pad);\n{body}\nendmodule"));
        for (backend, bin) in sv_compilers() {
            b.recording(
                "dut.sp",
                "sar",
                backend,
                &native(backend, &bin, &["--threads", "1"]),
            );
            let mut wave = b.wave(&format!("{backend}.zwf"));
            for (label, expected) in [
                ("r(pad__g)", 1. / resistance),
                ("r(pad__j)", 1.2 / resistance),
                ("v(pad)", 1200. / (1000. + resistance)),
            ] {
                let value = *column(&mut wave, label).last().unwrap();
                assert!(
                    (value - expected).abs() < 1e-14,
                    "{backend} {body}: {label} = {value}"
                );
            }
        }
    }
}

fn wire_and_norton_net_pulse() -> Bench {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "pulse\nVdd vdd 0 1\nRpull p 0 1k\nRb b 0 4\n.tran 1p 4p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":4,"ports":{"io_udn":[{"port":"bias","node":"b"}],
           "io":[{"port":"pad","node":"p","rhi":5,"tr_ps":0}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout norton_net bias, inout wire pad);
    reg en = 0;
    assign bias = norton_thv(en, 2.0, 4.0);
    assign pad = en ? 1'b1 : 1'bz;
    initial begin #1.2 en = 1; #1.5 en = 0; end
endmodule"#,
    );
    b
}

#[test]
fn chained_checkpoints_preserve_fst_pulse_between_xwf2_rows() {
    let b = wire_and_norton_net_pulse();
    let run = |name: &str, extra: &[&str], cut_fs: Option<u64>| {
        let fst = format!("{name}.fst");
        let flags = [
            "--tick",
            "100fs",
            "--wave-grid",
            "uniform",
            "--fst-out",
            &fst,
        ];
        let out = b.recording_output("dut.sp", "sar", name, &[&flags[..], extra].concat());
        if let Some(fs) = cut_fs {
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains(&format!("saved cosim checkpoint at {fs} fs")),
                "{name}: {err}"
            );
        }
        success(out);
    };
    run("cold", &[], None);
    // The pulse rises at 1200 fs and falls at 2700 fs. Neither edge is
    // sampled, so the second checkpoint must carry both events in its prefix.
    run(
        "rise",
        &["--save-at", "1ps", "--save-state", "rise.ckpt"],
        Some(1200),
    );
    run(
        "direct",
        &["--save-at", "2ps", "--save-state", "direct.ckpt"],
        Some(2700),
    );
    run(
        "chained",
        &[
            "--restart",
            "rise.ckpt",
            "--save-at",
            "2ps",
            "--save-state",
            "chained.ckpt",
        ],
        Some(2700),
    );
    run("restored", &["--restart", "chained.ckpt"], None);
    assert!(
        b.bytes("direct.ckpt") == b.bytes("chained.ckpt"),
        "checkpoint differs at falling edge"
    );
    assert_eq!(column(&mut b.wave("restored.zwf"), "time_s"), [0., 4e-12]);
    for ext in ["zwf", "events", "fst"] {
        let cold = b.bytes(&format!("cold.{ext}"));
        for name in ["rise", "direct", "chained", "restored"] {
            assert!(
                b.bytes(&format!("{name}.{ext}")) == cold,
                "{name}.{ext} differs from cold"
            );
        }
    }
    let export = ["wave", "export", "restored.zwf", "--format", "fst"];
    success(b.run(&[&export[..], &["--out", "samples.fst"]].concat()));
    let merged = ["--events", "restored.events", "--out", "merged.fst"];
    success(b.run(&[&export[..], &merged].concat()));
    assert_ne!(b.bytes("samples.fst"), b.bytes("merged.fst"));
    assert_eq!(b.bytes("merged.fst"), b.bytes("cold.fst"));
}

#[test]
fn combinational_drive_uses_this_ticks_senses_including_at_startup() {
    let b = Bench::new();
    inverter(&b);
    let stdout = success(b.cosim("inverter.cir", &["--wave-grid", "uniform"]));
    assert!(stdout.lines().any(|s| s == "DUT startup"));
    let mut wave = b.wave("cosim.zwf");
    assert_eq!(column(&mut wave, "d(cmp)"), [0., 0., 1., 1.]);
    assert_eq!(column(&mut wave, "d(drv)"), [1., 1., 0., 0.]);
    assert_eq!(
        wave.labels().iter().filter(|s| s.starts_with("v(")).count(),
        4
    );
    assert!(column(&mut wave, "v(pad)")[0] > 0.9);
}

#[cfg(unix)]
#[test]
fn initial_low_sense_does_not_trigger_a_falling_edge() {
    let b = Bench::new();
    inverter(&b);
    // The initial X -> 0 fires once. Holding the input low must not fire again.
    b.put(
        "dut.sv",
        r#"module sar(input cmp, rail, zero, output reg drv = 0);
        always @(negedge cmp) drv <= ~drv;
    endmodule"#,
    );
    for (backend, bin) in vpi::peers() {
        for mode in ["event", "sampled"] {
            for sync in ["sv", "vpi"] {
                let id = format!("{backend}-{mode}-{sync}");
                b.recording(
                    "inverter.cir",
                    "sar",
                    &id,
                    &[
                        "--mode",
                        mode,
                        "--sync",
                        sync,
                        "--wave-grid",
                        "uniform",
                        "--digital-backend",
                        backend,
                        "--digital-bin",
                        bin.to_str().unwrap(),
                    ],
                );
                let mut wave = b.wave(&format!("{id}.zwf"));
                assert_eq!(column(&mut wave, "d(cmp)"), [0., 0., 1., 1.], "{id}");
                assert_eq!(column(&mut wave, "d(drv)"), [1.; 4], "{id}");
            }
        }
    }
}

fn check_nba_drive_at_sense_tick(stages: &str) {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        &format!(
            "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output logic drv = 0);
    {stages}
endmodule"
        ),
    );
    success(b.cosim("inverter.cir", &["--wave-grid", "uniform"]));
    let mut wave = b.wave("cosim.zwf");
    assert_eq!(column(&mut wave, "d(cmp)"), [0., 0., 1., 1.]);
    assert_eq!(column(&mut wave, "d(drv)"), [0., 0., 1., 1.]);
}

#[test]
fn divided_clock_nba_reaches_the_drive_at_the_sense_tick() {
    check_nba_drive_at_sense_tick(
        "logic divided = 0;
         always_ff @(posedge cmp) divided <= ~divided;
         always_ff @(posedge divided) drv <= 1;",
    );
}

#[test]
fn three_stage_nba_reaches_the_drive_at_the_sense_tick() {
    check_nba_drive_at_sense_tick(
        "logic a = 0, b = 0;
         always_ff @(posedge cmp) a <= 1;
         always_ff @(posedge a) b <= 1;
         always_ff @(posedge b) drv <= 1;",
    );
}

#[test]
fn oscillating_nba_drive_fails_before_publishing() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output logic drv = 0);
    integer changes = 0;
    always @(posedge cmp or drv) if (cmp && changes < 128) begin
        changes = changes + 1;
        drv <= ~drv;
    end
endmodule",
    );
    let out = b.cosim("inverter.cir", &[]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("drives did not settle at 2 ps"),
        "{out:?}"
    );
    assert!(!b.0.join("cosim.zwf").exists());
    assert!(!b.0.join("cosim.events").exists());
}

#[test]
fn icarus_keeps_the_error_location_across_a_multiline_banner() {
    let b = output_pad();
    for (task, exit) in [("$display", 0), ("$error", 4)] {
        b.put(
            "dut.sv",
            &format!(
                r#"module sar(output reg q);
                    initial begin
                        q = 0;
                        {task}("\nERROR: code %0d exceeds limit", 9);
                    end
                endmodule"#
            ),
        );
        let out = b.cosim("dut.sp", &["--digital-backend", "icarus", "--no-wave"]);
        let stdout = expect_code(out, exit);
        assert!(stdout.contains("ERROR: code 9 exceeds limit"), "{stdout}");
    }
}

#[test]
fn icarus_replay_checks_muted_errors_before_the_cut() {
    for sync in ["sv", "vpi"] {
        if sync == "vpi" && !cfg!(unix) {
            continue;
        }
        let b = output_pad();
        b.put(
            "dut.sv",
            r#"`timescale 1ps/1ps
                module sar(output reg q);
                    reg [127:0] path;
                    integer fd, n, limit;
                    initial begin
                        q = 0;
                        path = "limit.txt";
                        fd = $fopen(path, "r");
                        n = $fscanf(fd, "%d", limit);
                        $fclose(fd);
                        #2 q = 1;
                        $display("prefix text");
                        if (limit < 5) $error("\nERROR: limit %0d is below 5", limit);
                        #6 q = 0;
                    end
                endmodule"#,
        );
        let run = |extra: &[&str]| {
            let args = ["--digital-backend", "icarus", "--sync", sync];
            b.cosim("dut.sp", &[&args[..], extra].concat())
        };
        let cache = ["--incremental", "--incremental-dir", "cache"];
        let restore = ["--restart", "saved.ckp"];
        b.put("limit.txt", "9\n");
        success(run(&["--save-at", "5ps", "--save-state", "saved.ckp"]));
        success(run(&cache));
        assert!(!success(run(&restore)).contains("prefix text"));
        let hit = run(&cache);
        assert!(String::from_utf8_lossy(&hit.stderr).contains("cache_hit=true"));
        success(hit);

        b.put("limit.txt", "3\n");
        let held = ["--restart", "saved.ckp", "--held-drive"];
        for options in [&restore[..], &cache, &held] {
            let out = run(options);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                err.contains("limit 3 is below 5"),
                "{sync} {options:?}: {out:?}"
            );
            assert!(!expect_code(out, 4).contains("prefix text"));
        }
    }
}

#[test]
fn icarus_preserves_runtime_memory_on_either_output_path() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        r#"module sar(input cmp,rail,zero, output drv);
    reg mem [0:0];
    initial $readmemh("rom.hex", mem);
    assign drv = mem[0];
endmodule"#,
    );
    b.put("rom.hex", "1\n");
    for flag in ["--wave-out", "--event-log"] {
        let out = b.cosim(
            "inverter.cir",
            &["--digital-backend", "icarus", flag, "rom.hex"],
        );
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
        assert_eq!(b.bytes("rom.hex"), b"1\n");
        assert!(!b.0.join("cosim.zwf").exists());
        assert!(!b.0.join("cosim.events").exists());
    }
}

#[test]
fn cosim_resolves_source_relative_and_explicit_sv_includes() {
    let b = Bench::new();
    inverter(&b);
    for dir in ["rtl", "shared headers", "common"] {
        fs::create_dir(b.0.join(dir)).unwrap();
    }
    b.put("rtl/top.sv", "`include \"defs.svh\"\n");
    b.put(
        "defs.svh",
        "// A same-named file in the caller's directory must not shadow rtl/defs.svh.\n",
    );
    fs::copy(b.0.join("dut.sv"), b.0.join("rtl/defs.svh")).unwrap();
    let args = [
        "cosim",
        "--netlist",
        "inverter.cir",
        "--sv",
        "rtl/top.sv",
        "--top",
        "sar",
        "--connect",
        "map.json",
    ];
    success(b.run(&[&args[..], &["--wave-grid", "uniform"]].concat()));
    assert_eq!(column(&mut b.wave("cosim.zwf"), "d(drv)"), [1., 1., 0., 0.]);

    b.put("rtl/defs.svh", "`include \"ports.svh\"\n");
    b.put("shared headers/ports.svh", "`include \"body.svh\"\n");
    fs::copy(b.0.join("dut.sv"), b.0.join("common/body.svh")).unwrap();
    let sweep = |extra: &[&str]| {
        let output =
            success(b.run(&[&args[..], &["--sweep", "--probe", "d(drv)"], extra].concat()));
        assert!(
            output.lines().nth(1).unwrap().starts_with("0,0,"),
            "{output}"
        );
    };
    sweep(&["--sv-include", "shared headers", "--sv-include", "common"]);
    if let Some(bin) = xezim::binary() {
        sweep(&[
            "-I",
            "shared headers",
            "--include-dir",
            "common",
            "--digital-backend",
            "xezim",
            "--digital-bin",
            bin.to_str().unwrap(),
        ]);
    }
}

fn output_pad() -> Bench {
    let b = Bench::new();
    b.put("dut.sp", "pad\nVdd vdd 0 1\nR1 q 0 1k\n.tran 1p 10p");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    b
}

#[test]
fn each_source_uses_its_own_header_in_either_filelist_order() {
    let b = output_pad();
    for (dir, bits) in [("dac", 8), ("adc", 4)] {
        fs::create_dir(b.0.join(dir)).unwrap();
        b.put(
            &format!("{dir}/params.svh"),
            &format!("`define N_BITS {bits}\n"),
        );
    }
    b.put(
        "dac/ctl.sv",
        r#"`timescale 1ps/1fs
`include "params.svh"
module ctl(output wire w); assign w = `N_BITS == 8; endmodule
"#,
    );
    b.put(
        "adc/top.sv",
        r#"`timescale 1ps/1fs
`include "params.svh"
module dut(output wire q);
    wire w; ctl u(w);
    assign q = w && (`N_BITS == 4);
endmodule
"#,
    );
    check_header_orders(
        &b,
        [
            "dac/ctl.sv\nadc/top.sv\n",
            "+incdir+adc\nadc/top.sv\ndac/ctl.sv\n",
        ],
    );
}

#[test]
fn nested_includes_prefer_siblings_then_incdir_then_source_directories() {
    let b = output_pad();
    for dir in ["dac", "dac/inc", "adc", "config"] {
        fs::create_dir(b.0.join(dir)).unwrap();
    }
    b.put("dac/inc/params.svh", "`define LOCAL_BITS 8\n");
    b.put("adc/params.svh", "`define LOCAL_BITS 4\n");
    b.put("dac/inc/types.svh", "`define TYPE_BITS 3\n");
    b.put(
        "dac/inc/defs.svh",
        "`include \"params.svh\"\n`include \"inc/types.svh\"\n",
    );
    b.put("dac/shared.svh", "`define SHARED_BITS 1\n");
    b.put("config/shared.svh", "`define SHARED_BITS 2\n");
    b.put(
        "dac/ctl.sv",
        r#"`timescale 1ps/1fs
`include "inc/defs.svh"
module ctl(output wire w); assign w = `LOCAL_BITS == 8 && `TYPE_BITS == 3; endmodule
"#,
    );
    b.put(
        "adc/top.sv",
        r#"`timescale 1ps/1fs
`include "params.svh"
`include "shared.svh"
module dut(output wire q);
    wire w; ctl u(w);
    assign q = w && (`LOCAL_BITS == 4) && (`SHARED_BITS == `EXPECTED);
endmodule
"#,
    );
    check_header_orders(
        &b,
        [
            "+define+EXPECTED=1\ndac/ctl.sv\nadc/top.sv\n",
            "+incdir+adc+config\n+define+EXPECTED=2\nadc/top.sv\ndac/ctl.sv\n",
        ],
    );
}

fn check_header_orders(b: &Bench, orders: [&str; 2]) {
    for order in orders {
        b.put("rtl.f", order);
        for (backend, bin) in sv_compilers() {
            let out = success(b.run(&[
                "cosim",
                "dut.sp",
                "-f",
                "rtl.f",
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--digital-backend",
                backend,
                "--digital-bin",
                &bin,
                "--probe",
                "d(q)",
                "--no-wave",
            ]));
            assert!(out.contains("d(q) = 1"), "{backend} {order} {out}");
        }
    }
}

#[test]
fn icarus_checks_elaboration_after_lowering_norton_ports() {
    let b = wire_and_norton_net_pulse();
    b.put(
        "guard.svh",
        r#"if (`MODE != 0) $error("bad lowered MODE");"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout norton_net bias, inout wire pad);
    `include "guard.svh"
    assign bias = norton_thv(1, 2.0, 4.0);
    assign pad = 1'b1 ? 1'b1 : 1'bz;
endmodule
"#,
    );
    let run = |mode: &str| {
        b.cosim(
            "dut.sp",
            &["--digital-backend", "icarus", "-D", mode, "--no-wave"],
        )
    };
    success(run("MODE=0"));
    let bad = run("MODE=1");
    assert!(
        String::from_utf8_lossy(&bad.stderr).contains("bad lowered MODE"),
        "{bad:?}"
    );
    expect_code(bad, 4);
}

fn sv_compilers() -> Vec<(&'static str, String)> {
    mc::backends()
}

fn native<'a>(backend: &'a str, bin: &'a str, options: &[&'a str]) -> Vec<&'a str> {
    [
        &["--digital-backend", backend, "--digital-bin", bin],
        options,
    ]
    .concat()
}

#[test]
fn elaboration_errors_stop_only_selected_generate_branches() {
    let b = output_pad();
    b.put(
        "checks.svh",
        r#"module div #(parameter N=2)(output wire q);
        localparam MODE = N == 6;
        wire a = 1;
        logic y;
        if (MODE == 0) always_comb y = a; else $error("bad MODE");
        if (N % 2) $error("N must be even");
        generate if (N == 0) begin : bad
            $fatal(1, "N must be positive");
        end endgenerate
        initial begin if (N < 0) $error("runtime check"); end
        assign q = y;
    endmodule
    "#,
    );
    for (backend, bin) in sv_compilers() {
        for (n, message) in [
            (3, "N must be even"),
            (0, "N must be positive"),
            (6, "bad MODE"),
            (4, ""),
        ] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1fs\n`include \"checks.svh\"\n\
                module dut(output wire q); div #(.N({n})) u(q); endmodule\n"
                ),
            );
            let out = b.cosim_top(
                "dut.sp",
                "dut",
                &[
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    &bin,
                    "--probe",
                    "v(q)",
                    "--no-wave",
                ],
            );
            if message.is_empty() {
                success(out);
            } else {
                let stderr = String::from_utf8_lossy(&out.stderr);
                assert!(stderr.contains(message), "{backend}: {out:?}");
                assert!(!expect_code(out, 4).contains("v(q) ="));
            }
        }
    }
}

#[test]
fn included_headers_survive_either_output_path() {
    let b = Bench::new();
    inverter(&b);
    let dut = b.bytes("dut.sv");
    b.put("dut.sv", "`include \"outer.svh\"");
    b.put("outer.svh", "`include \"inner.svh\"");
    fs::write(b.0.join("inner.svh"), &dut).unwrap();
    for flag in ["--event-log", "--wave-out", "--vcd-out"] {
        let out = b.cosim("inverter.cir", &[flag, "inner.svh"]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
        assert_eq!(b.bytes("inner.svh"), dut);
        assert!(!b.0.join("cosim.events").exists());
        assert!(!b.0.join("cosim.zwf").exists());
    }
}

#[cfg(unix)]
#[test]
fn stop_acknowledgement_closes_stdin_before_draining_stdout_and_publishing_events() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    b.put("negotiate", HANDSHAKE);
    // A bounded read makes an EOF regression fail without hanging the suite.
    b.put(
        "backend",
        r#"#!/bin/bash
set -eu
. ./negotiate
for tick in 0 1 2 3; do
    echo "ZAMS_COSIM $tick"
    read -r senses
    echo "ZAMS_COSIM $tick 0"
    read -r ack
    test "$ack" = 0
done
status=0
read -r -t 3 extra || status=$?
test "$status" = 1
echo 'received EOF'
if test -f fail-wave; then mkdir cosim.zwf; fi
"#,
    );
    fs::set_permissions(b.0.join("backend"), fs::Permissions::from_mode(0o700)).unwrap();
    let run = || {
        b.cosim(
            "inverter.cir",
            &[
                "--mode",
                "sampled",
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "./backend",
            ],
        )
    };
    let stdout = success(run());
    assert!(stdout.contains("received EOF"));
    assert!(stdout.lines().any(|line| line == "ipc_exchanges=4"));
    fs::remove_file(b.0.join("cosim.zwf")).unwrap();
    fs::remove_file(b.0.join("cosim.events")).unwrap();
    b.put("fail-wave", "");
    let out = run();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("received EOF"));
    assert!(!b.0.join("cosim.events").exists());
}

#[test]
fn deck_options_reach_loader_and_supply_aliases_cannot_be_driven() {
    let b = Bench::new();
    inverter(&b);
    for (key, value, diagnostic) in [
        ("--variation", "all", "requires a Spectre statistics block"),
        ("--param-seed", "bad", "invalid digit"),
        ("--osdi", "absent.osdi", "absent.osdi"),
        ("--parasitics", "absent.dspf", "absent.dspf"),
    ] {
        let out = b.cosim("inverter.cir", &[key, value]);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
    }
    for pad in ["GND", "Vdd", "input"] {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vss":"input"}},"ports":{{"d2a":[{{"port":"drv","node":"{pad}"}}]}}}}}}"#),
        );
        let out = b.cosim("inverter.cir", &[]);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("cannot drive"),
            "{out:?}"
        );
    }
}

#[test]
fn nonblocking_drives_settle_at_startup_and_each_posedge_including_stop() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input cmp,rail,zero, output pad);
    bit clk;
    always #1 clk = ~clk;
    logic drv;
    initial drv <= 1'b0;
    always @(posedge clk) drv <= ~drv;
    assign pad = drv;
endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"bindings":{"open":["cmp","rail","zero"]},"ports":{"d2a":[{"port":"pad","node":"pad"}]}}}"#,
    );
    success(b.cosim("inverter.cir", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.zwf");
    assert_eq!(column(&mut w, "d(pad)"), [0., 1., 1., 0.]);
    let voltages = column(&mut w, "v(pad)");
    assert!(voltages[0].abs() < 1e-9 && voltages[3].abs() < 1e-9);
    assert!(voltages[1] > 0.9 && voltages[2] > 0.9);
    assert_eq!(String::from_utf8(b.bytes("cosim.events")).unwrap(), "0.0000000000000000\td2a\tpad\t0\n1.0000000000000000\td2a\tpad\t1\n3.0000000000000000\td2a\tpad\t0\n");
}

#[cfg(unix)]
#[test]
fn opaque_backends_preserve_include_files_and_icarus_preserves_its_compiler() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    inverter(&b);
    let source = b.bytes("dut.sv");
    fs::write(b.0.join("logic.inc"), &source).unwrap();
    b.put("dut.sv", "`include \"logic.inc\"");
    for backend in ["sv-cmd", "xezim"] {
        for flag in ["--wave-out", "--event-log"] {
            let out = b.cosim(
                "inverter.cir",
                &[
                    "--digital-bin",
                    "/bin/false",
                    "--digital-backend",
                    backend,
                    flag,
                    "logic.inc",
                ],
            );
            assert!(!out.status.success());
            assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
            assert_eq!(b.bytes("logic.inc"), source);
        }
    }
    let wrapper = "#!/bin/sh\nexec iverilog \"$@\"\n";
    b.put("compiler", wrapper);
    fs::set_permissions(b.0.join("compiler"), fs::Permissions::from_mode(0o700)).unwrap();
    std::os::unix::fs::symlink("compiler", b.0.join("alias")).unwrap();
    // The OS skips the first PATH candidate when its interpreter is absent.
    // The compiler actually invoked through the bare name must remain protected.
    let early = b.0.join("early");
    fs::create_dir(&early).unwrap();
    b.put("early/compiler", "#!/nonexistent/zams-interpreter\n");
    fs::set_permissions(early.join("compiler"), fs::Permissions::from_mode(0o700)).unwrap();
    let search = std::env::join_paths(
        [early, b.0.clone()]
            .into_iter()
            .chain(std::env::split_paths(&std::env::var_os("PATH").unwrap())),
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&b.0)
        .env("PATH", search)
        .args([
            "cosim",
            "--netlist",
            "inverter.cir",
            "--connect",
            "map.json",
            "--sv",
            "dut.sv",
            "--top",
            "sar",
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "compiler",
            "--wave-out",
            "alias",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("conflicting"),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(b.bytes("compiler"), wrapper.as_bytes());
    for flag in ["--wave-out", "--event-log"] {
        let out = b.cosim(
            "inverter.cir",
            &["--digital-bin", "./compiler", flag, "alias"],
        );
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("conflicting"),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(b.bytes("compiler"), wrapper.as_bytes());
    }
}

#[test]
fn rejects_negative_behavioral_resistance_between_sv_samples() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input wire sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":10,"ports":{"a2d":[{"port":"sense","node":"vdd"}]}}}"#,
    );
    b.put("corner.sp", "interior corner\nVdd vdd 0 1\nVctrl ctrl 0 PWL(0 1 4.49p 1 4.5p -1 8p 1)\nRbad vdd 0 r='1k*v(ctrl)'\n.tran 1p 20p");
    let out = b.cosim("corner.sp", &[]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && err.contains("rbad: behavioral resistance must be finite and positive")
            && err.contains("at t=4.5e-12"),
        "{err}"
    );
}

#[test]
fn early_drives_discard_bounded_work_as_stop_increases() {
    let b = Bench::new();
    b.put("map.json", r#"{"schema_version":3,"structure":{"sample_ps":100,"ports":{"a2d":[{"port":"ready","node":"vdd"}],"d2a":[{"port":"d","node":"pad"}]}}}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input ready, output reg d = 0);
    initial repeat (8) #10 d <= ~d;
endmodule",
    );
    let mut baseline = None;
    for stop in [1000, 5000] {
        b.put(
            "quiet.sp",
            &format!("quiet receiver\nVdd vdd 0 1\nRload pad 0 1k\n.tran 1p {stop}p"),
        );
        let stdout = success(b.cosim(
            "quiet.sp",
            &[
                "--wave-out",
                &format!("{stop}.zwf"),
                "--event-log",
                &format!("{stop}.events"),
            ],
        ));
        let metric = |key| {
            stdout
                .lines()
                .find_map(|s| s.strip_prefix(key))
                .unwrap()
                .parse::<u64>()
                .unwrap()
        };
        let rollbacks = metric("rollback_count=");
        let wasted = metric("wasted_steps=");
        assert!(
            (1..=8).contains(&rollbacks) && wasted <= rollbacks * 257,
            "{stdout}"
        );
        assert_eq!(*baseline.get_or_insert(wasted), wasted);
    }
}

#[test]
fn speculative_failure_yields_to_an_earlier_drive() {
    let b = Bench::new();
    b.put("future.sp", "future invalid load\nVdd vdd 0 1\nRload pad 0 1k\nBload pad 0 I=if(time>=8p&&v(pad)<0.5,sqrt(-1),0)\n.tran 1p 16p");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"pad"}],"a2d":[{"port":"ready","node":"vdd"}]}}}"#,
    );
    let dut = "`timescale 1ps/1fs
module sar(input ready, output reg d = 0);
    initial #4 d <= 1;
endmodule";
    b.put("dut.sv", dut);
    for mode in ["sampled", "event"] {
        let wave = format!("{mode}.zwf");
        let log = format!("{mode}.events");
        let stdout = success(b.cosim(
            "future.sp",
            &[
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--wave-out",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        if mode == "event" {
            // Startup, the drive at 4 ps that interrupts the safe prefix, and stop.
            assert!(stdout.lines().any(|s| s == "ipc_exchanges=3"), "{stdout}");
        }
    }
    assert_eq!(b.bytes("sampled.zwf"), b.bytes("event.zwf"));
    assert_eq!(b.bytes("sampled.events"), b.bytes("event.events"));

    // Without the correcting drive, the committed advance must still fail.
    b.put("dut.sv", &dut.replace("#4 d <= 1", "#4 d <= 0"));
    let out = b.cosim("future.sp", &[]);
    assert_eq!(out.status.code(), Some(4));
    assert!(b.wave("cosim.zwf").rows() > 0);
}

#[test]
fn ten_ps_nba_clock_captures_new_sense_at_event_deadline() {
    let b = Bench::new();
    // The analog threshold and internal NBA clock coincide at 10 ps.
    b.put(
        "ramp.sp",
        "ramp\nVdd vdd 0 1\nVin in 0 PWL(0 0 10p 0.5 20p 1)\nRload pad 0 1k\n.tran 1p 20p",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"settings":{"high_ratio":0.5},"ports":{"a2d":[{"port":"sense","node":"in"}],"d2a":[{"port":"q","node":"pad"}]}}}"#);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input sense, output reg q = 0);
    reg clk = 0;
    initial #10 clk <= 1;
    always @(posedge clk) q <= sense;
endmodule",
    );
    let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
    peers.extend(xezim::binary().map(|bin| ("xezim", bin)));
    for (backend, bin) in peers {
        for mode in ["sampled", "event"] {
            let id = format!("{backend}-{mode}");
            b.recording(
                "ramp.sp",
                "sar",
                &id,
                &[
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--mode",
                    mode,
                    "--wave-grid",
                    "uniform",
                ],
            );
            let q = column(&mut b.wave(&format!("{id}.zwf")), "d(q)");
            assert_eq!(&q[9..=10], &[0., 1.], "{id}");
            for ext in ["events", "zwf"] {
                assert!(
                    b.bytes(&format!("{id}.{ext}")) == b.bytes(&format!("icarus-sampled.{ext}")),
                    "{id} {ext}"
                );
            }
        }
    }
}

#[test]
fn interrupted_rc_prediction_matches_analytic_crossings_and_sampled_replay() {
    let b = Bench::new();
    b.put(
        "rc.sp",
        "RC step response\nVdd vdd 0 1\nR1 pad out 950\nC1 out 0 10f\n.tran 0.05p 50p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"out"}]}}}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input sense, output reg drive);
    initial begin drive <= 1; #4 drive <= 0; #16 drive <= 1; #17 drive <= 0; end
    always @(sense) $display(\"SENSE %0d %b\", $time, sense);
endmodule",
    );
    // Both rail paths have R = 950 + 50 ohms, so tau = 10 ps. The
    // interrupted first charge never reaches the rising threshold.
    let tau = 10_f64;
    let v20 = (1. - (-4. / tau).exp()) * (-16. / tau).exp();
    let rise = 20. + tau * (3. * (1. - v20)).ln();
    let v37 = 1. - (1. - v20) * (-17. / tau).exp();
    let fall = 37. + tau * (3. * v37).ln();
    let mut baseline = None;
    for (mode, threads) in [("sampled", "1"), ("event", "1"), ("event", "20")] {
        let name = format!("{mode}-{threads}");
        let wave = format!("{name}.zwf");
        let log = format!("{name}.events");
        let stdout = success(b.cosim(
            "rc.sp",
            &[
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--threads",
                threads,
                "--wave-out",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        let recorded = b.bytes(&log);
        let crossings = edges(&recorded, "sense");
        assert_eq!(crossings.len(), 2);
        for ((actual, bit), (analytic, expected_bit)) in
            crossings.into_iter().zip([(rise, 1), (fall, 0)])
        {
            assert_eq!(bit, expected_bit);
            assert!(
                (actual - analytic).abs() < 0.01,
                "{actual} vs {analytic} ps"
            );
            assert!(stdout
                .lines()
                .any(|l| l == format!("SENSE {} {bit}", analytic.ceil())));
        }
        let trace = (b.bytes(&wave), recorded);
        assert_eq!(
            baseline.get_or_insert_with(|| trace.clone()),
            &trace,
            "{name}"
        );
    }
}

#[cfg(unix)]
#[test]
fn event_ack_delivers_jump_then_reserves_stop_and_closes_the_pipe() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    b.put("negotiate", HANDSHAKE);
    b.put(
        "pad.sp",
        "direct feedback\nVdd vdd 0 1\nRload pad 0 1k\n.tran 1p 100p\n.end",
    );
    b.put("dut.sv", "module sar(output d, input s); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"pad"}],"a2d":[{"port":"s","node":"pad"}]}}}"#,
    );
    b.put(
        "peer",
        r#"#!/bin/bash
set -eu
. ./negotiate
exchange() {
    echo "ZAMS_COSIM $1"
    read -r -t 5 sense
    test "$sense" = "$2"
    echo "ZAMS_COSIM $1 $3"
    read -r -t 5 deadline
    test "$deadline" = "$4"
}
exchange 0 0 1 1
exchange 1 1 1 100
exchange 70 1 0 71
exchange 71 0 0 100
exchange 100 0 0 100
rc=0
read -r -t 5 extra || rc=$?
test "$rc" = 1
"#,
    );
    fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
    let stdout = success(b.cosim(
        "pad.sp",
        &[
            "--wave-grid",
            "uniform",
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "./peer",
        ],
    ));
    assert!(stdout.lines().any(|line| line == "ipc_exchanges=5"));
    let mut w = b.wave("cosim.zwf");
    assert_eq!(w.rows(), 101);
    let dv = column(&mut w, "d(d)");
    assert!(dv[..70].iter().all(|&v| v == 1.));
    assert!(dv[70..].iter().all(|&v| v == 0.));
}

#[path = "cosim/psp103.rs"]
mod psp103;

fn profile_ms(profile: &str) -> f64 {
    [
        "compile_prep_ms",
        "sv_wait_io_ms",
        "analog_open_ms",
        "analog_settle_ms",
        "analog_reserve_ms",
        "grid_seal_record_ms",
    ]
    .iter()
    .map(|key| {
        let prefix = format!("{key}=");
        let ms: f64 = profile
            .lines()
            .find_map(|l| l.strip_prefix(&prefix))
            .unwrap()
            .parse()
            .unwrap();
        assert!(ms > 0., "{key}={ms}");
        ms
    })
    .sum()
}

#[path = "cosim/pmic.rs"]
mod pmic;

#[test]
fn issue_1984_recording_starts_at_tran_start_on_every_grid() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(output q); assign q = 1'b0; endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":100,"settings":{"vdd":1},"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    for (start, first) in [("1.5n", 1.5e-9), ("1550.5p", 1550.5e-12)] {
        b.put(
            "dut.sp",
            &format!(
                "supply after startup
V1 in 0 PWL(0 0 1n 1)
R1 in 0 1k
Rq q 0 1k
.save v(in)
.tran 250p 2n {start} 10p
.meas tran low min v(in)
.meas tran mean avg v(in)
.end"
            ),
        );
        for options in [&[][..], &["--wave-grid", "uniform"], &["--mode", "sampled"]] {
            let args = [&["--digital-backend", "icarus"][..], options].concat();
            success(b.cosim("dut.sp", &args));
            let mut wave = b.wave("cosim.zwf");
            let times = column(&mut wave, "time_s");
            assert!((times[0] - first).abs() < 1e-23, "{options:?} {times:?}");
            assert_eq!(times.last(), Some(&2e-9));
            assert!(column(&mut wave, "v(in)").iter().all(|&v| v == 1.));
            if !options.is_empty() {
                assert_eq!(times.len(), 6);
                assert_eq!(times[1], 1600. * 1e-12);
            }
            for measure in ["min", "avg"] {
                let spec = format!(".meas tran result {measure} v(in)");
                let report = success(b.run(&["wave", "meas", "cosim.zwf", "--meas", &spec]));
                assert!(
                    report.contains(r#""result":1.00000000000000000e0"#),
                    "{report}"
                );
            }
        }
    }
}

#[test]
fn delayed_trace_replays_boundary_history_and_checks_early_pulses() {
    let b = Bench::new();
    b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg q); initial begin q=0; #1 q=1; #1 q=0; #3 q=1; #5 q=0; end endmodule");
    b.put(
        "dut.sp",
        "late\nVdd vdd 0 1\nRq q 0 1k\n.tran 1p 15p 6.5p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    success(b.cosim(
        "dut.sp",
        &[
            "--digital-backend",
            "icarus",
            "-o",
            "late.vcd",
            "-o",
            "late.fst",
            "--min-pulse-ps",
            "1",
        ],
    ));
    let export = [
        "wave",
        "export",
        "cosim.zwf",
        "--format",
        "vcd",
        "--events",
        "cosim.events",
    ];
    let live = b.bytes("late.vcd");
    assert_eq!(live, success(b.run(&export)).as_bytes());
    assert_eq!(
        u64::from_be_bytes(b.bytes("late.fst")[9..17].try_into().unwrap()),
        6500
    );
    for (vcd, start) in [
        (String::from_utf8(live).unwrap(), "#6500"),
        (
            success(b.run(&[&export[..], &["--start", "8p"]].concat())),
            "#8000",
        ),
    ] {
        let mut lines = vcd.lines().skip_while(|line| !line.starts_with('#'));
        assert_eq!(lines.next(), Some(start), "{vcd}");
        assert!(
            lines
                .take_while(|line| !line.starts_with('#'))
                .any(|line| line.starts_with("1s")),
            "{vcd}"
        );
        assert!(vcd.contains("#10000"), "{vcd}");
    }
    let out = b.run(&[&export[..], &["--min-pulse-ps", "2"]].concat());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("pulse below --min-pulse-ps from 1 to 2"),
        "{out:?}"
    );
    expect_code(out, 1);

    let events = String::from_utf8(b.bytes("cosim.events")).unwrap();
    b.put(
        "cosim.events",
        events
            .strip_prefix("0.0000000000000000\td2a\tq\t0\n")
            .unwrap(),
    );
    let out = b.run(&[&export[..], &["--min-pulse-ps", "2"]].concat());
    assert!(!out.status.success(), "{out:?}");
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("missing initial event for d(q)"),
        "{out:?}"
    );
}

#[test]
fn issue_1984_replay_before_and_after_a_fractional_wave_start() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(output reg q=0);
initial begin #20 q=1; #54 q=0; end
endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":10,"settings":{"vdd":1},"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    b.put(
        "dut.sp",
        "record after startup
V1 in 0 PWL(0 0 100p 1)
R1 in 0 1k
Rq q 0 1k
.save v(in)
.tran 10p 105p 32.5p 1p
.end",
    );
    for (flag, value) in [
        ("--wave-grid", "adaptive"),
        ("--wave-grid", "uniform"),
        ("--mode", "sampled"),
    ] {
        let run = |extra: &[&str]| {
            let args = [&["--digital-backend", "icarus", flag, value][..], extra].concat();
            success(b.cosim("dut.sp", &args));
            [b.bytes("cosim.zwf"), b.bytes("cosim.events")]
        };
        let reference = run(&[]);
        let mut wave = b.wave("cosim.zwf");
        assert!((column(&mut wave, "v(in)")[0] - 0.325).abs() < 1e-14);
        assert_eq!(column(&mut wave, "d(q)")[0], 1.);
        for cut in ["20", "74"] {
            let image = format!("{value}-{cut}.ckpt");
            assert!(
                reference == run(&["--save-at", &format!("{}ps", cut), "--save-state", &image])
            );
            assert!(reference == run(&["--restart", &image]));
        }
    }
}

#[test]
fn mode_selects_the_recording_grid() {
    let b = Bench::new();
    inverter(&b);
    b.put(
        "map.json",
        &String::from_utf8(b.bytes("map.json")).unwrap().replacen(
            r#""structure":{"#,
            r#""structure":{"sample_ps":2,"#,
            1,
        ),
    );
    for (mode, expected) in [("event", "adaptive"), ("sampled", "uniform")] {
        for grid in ["default", expected] {
            let wave = format!("{mode}-{grid}.zwf");
            let log = format!("{mode}-{grid}.events");
            let mut flags = vec!["--mode", mode, "--wave-out", &wave, "--event-log", &log];
            if grid != "default" {
                flags.extend(["--wave-grid", grid]);
            }
            success(b.cosim("inverter.cir", &flags));
        }
        for ext in ["events", "zwf"] {
            assert_eq!(
                b.bytes(&format!("{mode}-default.{ext}")),
                b.bytes(&format!("{mode}-{expected}.{ext}"))
            );
        }
    }
    assert_eq!(
        column(&mut b.wave("sampled-default.zwf"), "time_s"),
        [0., 2e-12, 3e-12]
    );
    assert!(b.wave("event-default.zwf").rows() > 3);
}

#[test]
fn uniform_preflight_counts_the_terminal_partial_period_before_launch() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":2,"ports":{"a2d":[{"port":"sense","node":"missing"}]}}}"#,
    );
    for (stop, diagnostic) in [
        ("19999998p", "unknown analog node"),
        ("19999999p", "10000001 rows"),
    ] {
        b.put(
            "long.sp",
            &format!("long run\nVdd vdd 0 1\n.tran 1n {stop}\n.end"),
        );
        for mode in ["event", "sampled"] {
            let out = b.cosim("long.sp", &["--mode", mode, "--wave-grid", "uniform"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains(diagnostic), "{err}");
            if stop == "19999999p" {
                assert!(
                    err.contains("--wave-grid adaptive") && err.contains("sample_ps to at least 3"),
                    "{err}"
                );
            }
        }
    }
    assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
}

#[test]
fn uniform_profile_probes_and_offline_vcd_share_one_recording() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    b.put("dut.sp", include_str!("cosim/sar.cir"));
    let map = include_str!("cosim/map.json");
    b.put("map.json", map);
    let normal = success(b.cosim("dut.sp", &["--wave-grid", "uniform"]));
    assert!(!normal.contains("compile_prep_ms"));
    let start = std::time::Instant::now();
    let profile = success(b.cosim(
        "dut.sp",
        &[
            "--wave-grid",
            "uniform",
            "--profile",
            "--wave-out",
            "profile.wave",
            "--event-log",
            "profile.events",
            "--vcd-out",
            "profile.vcd",
        ],
    ));
    let elapsed = start.elapsed().as_secs_f64() * 1000.;
    let total = profile_ms(&profile);
    assert!(
        total <= elapsed,
        "buckets sum to {total} ms in {elapsed} ms"
    );
    assert_eq!(b.bytes("cosim.zwf"), b.bytes("profile.wave"));
    assert_eq!(b.bytes("cosim.events"), b.bytes("profile.events"));

    b.put(
        "map.json",
        &map.replacen('{', r#"{"observe":{"probes":["err","in","VDD","ERR"]},"#, 1),
    );
    success(b.cosim(
        "dut.sp",
        &[
            "--wave-grid",
            "uniform",
            "--wave-out",
            "probe.wave",
            "--event-log",
            "probe.events",
            "--vcd-out",
            "probe.vcd",
        ],
    ));
    assert_eq!(b.bytes("cosim.events"), b.bytes("probe.events"));
    let mut wave = b.wave("probe.wave");
    assert!(column(&mut wave, "v(in)")
        .iter()
        .all(|v| (*v - 0.68).abs() < 1e-10));
    assert!(column(&mut wave, "v(err)").windows(2).any(|w| w[0] != w[1]));
    assert_eq!(wave.labels().len(), b.wave("cosim.zwf").labels().len() + 2);
    let offline = b.run(&[
        "wave",
        "export",
        "probe.wave",
        "--format",
        "vcd",
        "--events",
        "probe.events",
    ]);
    assert!(offline.status.success(), "{offline:?}");
    assert_eq!(offline.stdout, b.bytes("probe.vcd"));

    b.put(
        "map.json",
        &map.replacen('{', r#"{"observe":{"probes":["missing"]},"#, 1),
    );
    let out = b.cosim("dut.sp", &[]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown analog node"));
}

#[test]
fn issue_991_receiver_pulses_cross_x_in_live_and_recorded_checks() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "short and long pulses
Vdd vdd 0 1
Vd d 0 pwl(0 0 1n 0 1.01n 1 1.013n 1 1.023n 0)
Ve e 0 pwl(0 0 1n 0 1.01n 1 2n 1 2.01n 0)
Rq q 0 1k
.tran 10p 3n
.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(input d,e, output q); assign q=0; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{
        "settings":{"vdd":"vdd","low_ratio":0.3,"high_ratio":0.7},
        "ports":{"a2d":[{"port":"d","node":"d","x_policy":"x"},{"port":"e","node":"e"}],
                 "d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    let args = ["--min-pulse-ps", "50", "--json"];
    let live = b.cosim(
        "dut.sp",
        &[&["--digital-backend", "icarus"][..], &args].concat(),
    );
    let export = [
        "wave",
        "export",
        "cosim.zwf",
        "--format",
        "vcd",
        "--out",
        "pins.vcd",
        "--events",
        "cosim.events",
    ];
    let offline = b.run(&[&export[..], &args].concat());
    for output in [live, offline] {
        let doc = json::parse(&expect_code(output, 1));
        assert_eq!(doc["summary"]["pulse_violations"].number(), 1.);
        let check = &doc["checks"].array()[0];
        assert_eq!(check["kind"].string(), "min_pulse");
        assert_eq!(check["value"].number(), 13e-12);
    }
    // The X transitions must still be visible to the waveform consumer.
    let edges = String::from_utf8(b.bytes("cosim.events")).unwrap();
    assert_eq!(edges.matches("\ta2d\td\tx\n").count(), 2);
    success(b.run(&[&export[..], &["--probe", "d(d)", "--min-pulse-ps", "13"]].concat()));
}

#[test]
fn short_spice_pulse_limits_reject_a_ten_ps_drive() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(output reg d); initial begin d=0; #5 d=1; #10 d=0; end endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"d"}]}}}"#,
    );
    b.put(
        "dut.sp",
        "pulse\nVdd vdd 0 1\nR1 d 0 1k\n.tran 1p 40p\n.end",
    );
    for limit in ["50p", "0.05n"] {
        let out = b.cosim("dut.sp", &["--min-pulse-ps", limit]);
        assert_eq!(out.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&out.stderr).contains("pulse below --min-pulse-ps"));
    }
    let saved = success(b.cosim(
        "dut.sp",
        &[
            "--min-pulse-ps",
            "10p",
            "--save-at",
            "20p",
            "--save-state",
            "pulse.ckp",
        ],
    ));
    assert!(saved.lines().any(|line| line == "branch.t_requested=20"));
}

#[test]
fn pulse_failure_leaves_all_cosim_destinations_unpublished() {
    let b = Bench::new();
    b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg q=0); initial begin #1 q=1; #1 q=0; end endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"pad"}]}}}"#,
    );
    b.put(
        "dut.sp",
        "pulse\nVdd vdd 0 1\nRpad pad 0 1k\n.tran 1p 4p\n.end",
    );
    for trace_args in [
        vec![],
        vec!["--vcd-out", "failed.vcd"],
        vec!["--fst-out", "failed.fst"],
    ] {
        let mut args = vec!["--min-pulse-ps", "1.0000000000000000000001"];
        args.extend(trace_args);
        let out = b.cosim("dut.sp", &args);
        assert!(!out.status.success());
        assert_eq!(out.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&out.stderr).contains("d(q) high pulse"));
        for file in ["cosim.zwf", "cosim.events"]
            .into_iter()
            .chain(args.iter().copied().filter(|a| a.starts_with("failed.")))
        {
            assert!(!b.bytes(file).is_empty());
        }
    }
    success(b.cosim("dut.sp", &["--min-pulse-ps", "1"]));
    // A validated recording can be replaced on a subsequent successful run.
    success(b.cosim("dut.sp", &["--min-pulse-ps", "1"]));
}

#[cfg(unix)]
#[path = "cosim/split.rs"]
mod split;

#[path = "cosim/domains.rs"]
mod domains;

#[test]
fn icarus_native_real_acmi_closed_loop() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("cosim/real_feedback.sv"));
    b.put(
        "loop.sp",
        "Real feedback\nRload pad 0 10\n.tran 1p 11p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"acmi":[{"port":"drive","node":"pad","r_ohm":10},{"port":"sense","node":"pad"}]}}}"#,
    );

    for mode in ["event", "sampled"] {
        b.recording(
            "loop.sp",
            "controller",
            mode,
            &[
                "--digital-backend",
                "icarus",
                "--digital-bin",
                "iverilog",
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
            ],
        );
        let mut wave = b.wave(&format!("{mode}.zwf"));
        let drive = column(&mut wave, "r(drive)");
        let pad = column(&mut wave, "v(pad)");
        let sense = column(&mut wave, "r(sense)");

        // Equal source and load resistances halve the drive. Each new drive
        // subtracts the previous pad voltage from 1.5 V.
        let mut expected = 1.5;
        for tick in [0, 3, 6, 9] {
            assert!((drive[tick] - expected).abs() < 1e-9, "{mode}: {drive:?}");
            let settled = tick + 2;
            let voltage = expected / 2.0;
            assert!((pad[settled] - voltage).abs() < 1e-9, "{mode}: {pad:?}");
            assert!((sense[settled] - voltage).abs() < 1e-9, "{mode}: {sense:?}");
            expected = 1.5 - voltage;
        }
    }
}

#[path = "cosim/acmi.rs"]
mod acmi;

#[path = "cosim/sv_top.rs"]
mod sv_top;

#[path = "cosim/real_ports.rs"]
mod real_ports;

#[path = "cosim/rnm.rs"]
mod rnm;

#[path = "cosim/udn.rs"]
mod udn;

#[path = "cosim/portable.rs"]
mod portable;

#[path = "cosim/floating.rs"]
mod floating;

#[cfg(unix)]
#[path = "cosim/sweep.rs"]
mod sweep;

#[cfg(unix)]
#[path = "cosim/checkpoint.rs"]
mod checkpoint;

#[path = "cosim/ie_report.rs"]
mod ie_report;

#[path = "../../zams-solve/tests/support/json.rs"]
#[allow(dead_code)]
mod json;

#[cfg(unix)]
#[path = "cosim/spice_top.rs"]
mod spice_top;

#[cfg(unix)]
#[path = "cosim/open_pdk.rs"]
mod open_pdk;

#[test]
fn ie_report_resolves_manifest_and_library_relative_to_config() {
    let b = Bench::new();
    fs::create_dir(b.0.join("sub")).unwrap();
    b.put("sub/Veryl.toml", "[project]\nname='ctrl'\nversion='0.1.0'");
    b.put(
        "sub/io.vams",
        "connectmodule tx(input logic d, output electrical a);
        parameter real vsup=1.8, rhi=73;
    endconnectmodule",
    );
    b.put(
        "sub/views.cfg",
        r#"amsd {
        config inst=U project="Veryl.toml" top=Ctrl
        ie scope=U source="io.vams" connectmodule=tx
    }"#,
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"drive","node":"pad","instance":"U"}]}}}"#,
    );

    let manifest = success(b.run(&["cosim", "--ie-report", "sub/Veryl.toml"]));
    assert!(manifest.contains("instance=*"), "{manifest}");
    let report = success(b.run(&["cosim", "--ie-report", "--json", "sub/views.cfg"]));
    let doc = json::parse(&report);
    let instance = &doc["summary"]["instances"].array()[1];
    assert_eq!(instance["instance"].string(), "U");
    assert_eq!(instance["view"].string(), "veryl");
    assert_eq!(instance["rhi"].number(), 73.);
    let mapped = success(b.run(&[
        "cosim",
        "--ie-report",
        "--config",
        "sub/views.cfg",
        "--connect",
        "map.json",
    ]));
    assert!(
        mapped.contains("L2E port=drive ") && mapped.contains(" rhi=73 "),
        "{mapped}"
    );
}

#[test]
fn solver_overrides_match_deck_settings_and_preserve_default_tran() {
    let b = Bench::new();
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":1000,"ports":{"a2d":[{"port":"sense","node":"out"}]}}}"#,
    );
    b.put("dut.sv", "module sar(input sense); endmodule");
    let run = |name: &str, tran: &str, preset: &str, flags: &[&str]| {
        b.put("rc.sp", &format!("RC ramp\nVdd vdd 0 1\nVr in 0 PWL(0 0 10n 1 30n 0)\nR1 in out 100\nC1 out 0 100p\n.option method=trbdf2 errpreset={preset} reltol=1e-4\n.tran {tran}\n.end"));
        let wave = format!("{name}.zwf");
        let events = format!("{name}.events");
        let mut args = vec!["--wave-out", &wave, "--event-log", &events];
        args.extend_from_slice(flags);
        let stdout = success(b.cosim("rc.sp", &args));
        stdout
            .lines()
            .find(|s| s.starts_with("committed_trajectory_hash="))
            .unwrap()
            .to_owned()
    };
    let default = run("two", "1n 100n", "moderate", &[]);
    assert_eq!(default, run("four", "1n 100n 0 1n", "moderate", &[]));
    let step = run("step", "1n 100n", "moderate", &["--max-step", "5e-9"]);
    assert_ne!(default, step);
    assert_eq!(step, run("deck_step", "1n 100n 0 5n", "moderate", &[]));
    let both = run(
        "both",
        "1n 100n",
        "moderate",
        &["--max-step", "5ns", "--errpreset", "liberal"],
    );
    assert_ne!(step, both);
    assert_eq!(both, run("deck_both", "1n 100n 0 5n", "liberal", &[]));
    for (flag, value) in [
        ("--max-step", "0"),
        ("--max-step", "-2"),
        ("--max-step", "NaN"),
        ("--max-step", "1fortnight"),
        ("--errpreset", "bad"),
    ] {
        let out = b.cosim("rc.sp", &[flag, value]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains(flag.trim_start_matches('-')));
    }
}

fn long_mixed_timescale(backend: &str, exe: &str) {
    let b = Bench::new();
    b.put(
        "quiet.sp",
        "Quiet pad\nVdd vdd 0 1\nRpad pad 0 1k\n.tran 1 21000000000004p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":21000000000001,"ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ns/1ps
module sar(output drive);
    reg arm=0;
    initial begin
        repeat (42) #500000000;
        arm=1;
    end
    fine pulse(arm,drive);
endmodule
`timescale 1fs/1fs
module fine(input arm, output reg drive=0);
    always @(posedge arm) begin
        #1 drive <= 1;
        if ($time != 64'd21000000000000001) $fatal(1, "lost first fs");
        // Occurs in the ACK window of the first event-mode exchange after 21 s.
        #1000 drive <= 0;
        if ($time != 64'd21000000000001001) $fatal(1, "lost ACK-window edge");
    end
    final if ($time != 64'd21000000000004001) $fatal(1, "incorrect final ACK time");
endmodule"#,
    );
    for (mode, fall, count) in [("event", 2, 4), ("sampled", 4, 3)] {
        let wave = format!("{mode}.zwf");
        let log = format!("{mode}.events");
        let stdout = success(b.cosim(
            "quiet.sp",
            &[
                "--mode",
                mode,
                "--digital-backend",
                backend,
                "--digital-bin",
                exe,
                "--wave-out",
                &wave,
                "--event-log",
                &log,
            ],
        ));
        assert!(
            stdout.contains(&format!("ipc_exchanges={count}\n")),
            "{stdout}"
        );
        assert_eq!(
            String::from_utf8(b.bytes(&log)).unwrap(),
            format!(
                "0.0000000000000000\td2a\tdrive\t0\n\
             21000000000001.0000000000000000\td2a\tdrive\t1\n\
             2100000000000{fall}.0000000000000000\td2a\tdrive\t0\n"
            )
        );
    }
}

#[test]
fn long_mixed_timescale_icarus() {
    long_mixed_timescale("icarus", "iverilog");
}

#[test]
fn xezim_event_watch_matches_icarus_with_and_without_logic_drives() {
    let Some(bin) = xezim::binary() else { return };
    let b = Bench::new();
    b.put(
        "dut.sp",
        "100 MHz clock\nVdd vdd 0 1\nRq q 0 1k\nVc c 0 PULSE(0 1 5n 1n 1n 4n 10n)\nRc c 0 1k\n.tran 10n 320n\n.end\n",
    );
    for (dut, outputs) in [
        ("module sar(input c); endmodule", ""),
        (
            "module sar(input c, output reg q); initial q = 0; always @(c) q <= c; endmodule",
            r#","d2a":[{"port":"q","node":"q"}]"#,
        ),
    ] {
        b.put("dut.sv", &format!("`timescale 1ns/1ps\n{dut}\n"));
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd","vss":"0"}},"ports":{{"a2d":[{{"port":"c","node":"c"}}]{outputs}}}}}}}"#),
        );
        assert_eq!(
            b.trajectory_hash("xezim", bin.to_str().unwrap()),
            b.trajectory_hash("icarus", "iverilog"),
            "{dut}"
        );
    }
}

#[test]
fn long_mixed_timescale_xezim() {
    if let Some(exe) = xezim::binary() {
        long_mixed_timescale("xezim", exe.to_str().unwrap());
    }
}

#[path = "cosim/subps.rs"]
mod subps;

#[test]
fn only_unit_dependent_delays_require_a_dut_timebase() {
    let b = Bench::new();
    b.put(
        "pad.sp",
        "Timing preflight\nVdd vdd 0 1\nRpad pad 0 1k\n.tran 1p 4p\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"bindings":{"unmapped":"open"},"ports":{"d2a":[{"port":"q","node":"pad"}]}}}"#,
    );
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(xezim::binary().map(|p| ("xezim", p)));
    for (backend, bin) in peers {
        for (i, (source, reject)) in [
            ("module sar(output reg q=0); initial #1.5 q=1; endmodule", true),
            ("module sar(input a, output q); buf (q,a); specify (a => q) = 0.9; endspecify endmodule", true),
            ("`include \"scaled.svh\"\n`resetall\nmodule sar(input a, output q); buf (q,a); specify (a => q) = `DELAY; endspecify endmodule", true),
            ("`timescale 1ps/1ps\nmodule child; endmodule\n`resetall\nmodule sar(output reg q=0); initial #(2) q=1; endmodule", true),
            ("module sar #(parameter N=2)(output q); child #(N) a(q); endmodule\nmodule child #(parameter N=1)(output reg q=0); initial begin #0 q=1; $display(\"#9\"); end endmodule // #7", false),
            ("module sar(output reg q=0); timeunit 1ps; timeprecision 1fs; initial #2 q=1; endmodule", false),
            ("`include \"scaled.svh\"\nmodule sar(output reg q=0); initial #`DELAY q=1; endmodule", false),
            ("`include \"scaled.svh\"\n`resetall\nmodule sar(output reg q=0); initial #`DELAY q=1; endmodule", true),
        ].into_iter().enumerate() {
            b.put("scaled.svh", "`timescale 1ps/1fs\n`define DELAY 2\n");
            b.put("dut.sv",source);
            let wave = format!("{backend}{i}.zwf");
            let out = b.cosim("pad.sp",&["--digital-backend",backend,"--digital-bin",bin.to_str().unwrap(),"--wave-out",&wave,"--event-log",&format!("{backend}{i}.events")]);
            if reject {
                assert_eq!(out.status.code(), Some(3), "{backend} {i}: {out:?}");
                assert!(String::from_utf8_lossy(&out.stderr).contains("COSIM-UNTIMED-DELAY"), "{backend} {i}: {out:?}");
                assert!(!b.0.join(wave).exists());
            } else { success(out); }
        }
    }
}

#[cfg(unix)]
#[path = "cosim/trannoise.rs"]
mod trannoise;

#[path = "cosim/islands.rs"]
mod islands;

#[test]
fn issue_1117_deck_outputs_use_the_committed_coupled_waveform() {
    let b = Bench::new();
    let deck = include_str!("../../../tests/fixtures/issues/1117/cosim.sp");
    b.put("dut.sp", deck);
    b.put(
        "dut.sv",
        include_str!("../../../tests/fixtures/issues/1117/dut.sv"),
    );
    b.put(
        "map.json",
        include_str!("../../../tests/fixtures/issues/1117/map.json"),
    );
    let run = |args: &[&str]| {
        b.cosim_top(
            "dut.sp",
            "dut",
            &[&["--digital-backend", "icarus"][..], args].concat(),
        )
    };
    let output = run(&[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(".four v(c) at 2000000000 Hz, THD = "),
        "{stderr}"
    );
    assert!(success(output).contains("m1 = "));
    let mut wave = b.wave("cosim.zwf");
    assert_eq!(wave.labels().iter().filter(|s| *s == "v(c)").count(), 1);
    let c = column(&mut wave, "v(c)");
    let q = column(&mut wave, "v(q)");
    let diff = column(&mut wave, "v(q,c)");
    assert!(c.iter().any(|&v| v > 0.99));
    for ((q, c), d) in q.iter().zip(c).zip(diff) {
        assert_eq!(q - c, d);
    }

    let report = json::parse(&success(run(&["--json", "--no-wave"])));
    let trial = &report["runs"].array()[0];
    assert!(trial["results"]["m1"].number() > 0.99);
    let four = &trial["four"].array()[0];
    assert_eq!(four["probe"].string(), "v(c)");
    assert_eq!(four["fundamental_hz"].number(), 2e9);
    let bins = four["harmonics"].array();
    assert_eq!(bins.len(), 10);
    // The odd harmonics of a unit square wave are filtered by the RC pole
    // including the 1 ohm output resistance of the digital driver.
    let amplitude = |k: f64| {
        let wrc = std::f64::consts::TAU * 2e9 * 2001. * 20e-15;
        2. / (std::f64::consts::PI * k * (k * wrc).hypot(1.))
    };
    let thd = 100.
        * [3., 5., 7., 9.]
            .map(amplitude)
            .into_iter()
            .fold(0., f64::hypot)
        / amplitude(1.);
    assert!((bins[1]["amplitude"].number() - amplitude(1.)).abs() < 1e-4);
    assert!((four["thd_percent"].number() - thd).abs() < 0.01);

    // Sampled mode must request the dense stream even without any .meas.
    b.put("dut.sp", &deck.replace(".meas tran m1 max v(c)", ""));
    let sampled = json::parse(&success(run(&["--mode", "sampled", "--json", "--no-wave"])));
    let result = &sampled["runs"].array()[0]["four"].array()[0];
    assert!((result["thd_percent"].number() - thd).abs() < 0.01);

    for (card, reason) in [
        (".save v(missing)", "missing"),
        (".print tran v(missing)", "missing"),
        (".four 2g v(missing)", "missing"),
        (".save all", "explicit voltages"),
        (".print tran i(Vdd)", "only voltages"),
        (".four 2meg v(c)", "complete fundamental period"),
    ] {
        b.put("dut.sp", &deck.replace(".end", &format!("{card}\n.end")));
        let report = json::parse(&expect_code(run(&["--json", "--no-wave"]), 3));
        let message = report["diagnostics"].array()[0]["message"].string();
        assert!(message.contains(reason), "{card}: {message}");
    }
}

#[test]
fn cosim_rejects_enabled_savecurrents_before_recording() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(output wire q); assign q=1; endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"pad"}]}}}"#,
    );
    let run = |options| {
        b.put(
            "dut.sp",
            &format!("Recording\nVdd vdd 0 1\nRpad pad 0 1k\n{options}\n.tran 1p 4p\n.end"),
        );
        b.cosim("dut.sp", &["--digital-backend", "icarus", "--json"])
    };
    for options in [
        ".option savecurrents",
        ".options savecurrents=on\n.save v(pad)",
    ] {
        let report = json::parse(&expect_code(run(options), 3));
        let message = report["diagnostics"].array()[0]["message"].string();
        assert!(message.contains("savecurrents") && message.contains("only voltages"));
        assert!(!b.0.join("cosim.zwf").exists());
    }
    expect_code(
        run(".option savecurrents\n.options savecurrents=off\n.save v(pad)"),
        0,
    );
    assert!(b.wave("cosim.zwf").labels().iter().any(|s| s == "v(pad)"));
}

#[test]
fn dense_measurements_and_final_probes_survive_grid_changes_and_restore() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "scalar discontinuities
Vdd vdd 0 1
Rpad pad 0 1
Vtriangle hidden 0 PWL(0 0 3p 0 4p 3 5p 0)
.tran 1p 8p
.meas tran area integ v(pad)
.meas tran peak max v(hidden)
.meas tran incoming find v(pad) at=8p
.meas tran final_edge when v(pad)=0.5 rise=last
.meas tran slope deriv v(pad) at=8p
.meas tran edge_slope deriv v(pad) when v(pad)=0.5 rise=last
.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":8,"ports":{"a2d":[{"port":"rail","node":"vdd"}],
        "d2a_real":[{"port":"word","node":"pad","r_ohm":1}]}}}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input rail, output reg [63:0] word);
initial begin word=0; #2 word=$realtobits(2.0); #2 word=0; #4 word=$realtobits(2.0); end
endmodule",
    );
    for (tag, mode, grid, checkpoint) in [
        (
            "uniform",
            "event",
            "uniform",
            vec!["--save-at", "4ps", "--save-state", "cut"],
        ),
        ("restore", "event", "uniform", vec!["--restart", "cut"]),
        ("adaptive", "event", "adaptive", vec![]),
        ("sampled", "sampled", "uniform", vec![]),
    ] {
        let wave = format!("{tag}.wave");
        let events = format!("{tag}.events");
        let mut args = vec![
            "--mode",
            mode,
            "--wave-grid",
            grid,
            "--wave-out",
            &wave,
            "--event-log",
            &events,
            "--probe",
            "r(word),v(pad),d(rail),v(hidden)",
        ];
        args.extend(checkpoint);
        let stdout = success(b.cosim("dut.sp", &args));
        let scalars: Vec<_> = stdout
            .lines()
            .filter_map(|line| line.split_once(" = "))
            .collect();
        let labels: Vec<_> = scalars.iter().map(|&(name, _)| name).collect();
        assert_eq!(
            labels,
            [
                "r(word)",
                "v(pad)",
                "d(rail)",
                "v(hidden)",
                "area",
                "peak",
                "incoming",
                "final_edge",
                "slope",
                "edge_slope"
            ]
        );
        let number = |i: usize| scalars[i].1.parse::<f64>().unwrap();
        assert_eq!(number(0), 2.);
        assert!((number(1) - 1.).abs() < 1e-9);
        assert_eq!((number(2), number(3)), (1., 0.));
        let expected = if mode == "event" { 2e-12 } else { 0. };
        assert!((number(4) - expected).abs() < 1e-21, "{tag}: {scalars:?}");
        assert_eq!((number(5), number(6), number(7)), (3., 0., 8e-12));
        assert!(scalars[8..].iter().all(|&(_, value)| value == "unresolved"));
        if grid == "uniform" {
            assert_eq!(b.wave(&wave).rows(), 2);
        }
    }
}

#[test]
fn measurements_keep_independent_zero_time_jumps_beside_a_settled_drive() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module sar(output logic q); assign q = 1'b1; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    let run = |network: &str| {
        b.put(
            "dut.sp",
            &format!(
                "Independent startup
Vdd vdd 0 1.8
Rq q 0 10k
.tran 10p 6n
.meas tran driven find v(q) at=0
.meas tran minimum min v(q)
{network}
.end"
            ),
        );
        let doc = json::parse(&success(b.cosim("dut.sp", &["--no-wave", "--json"])));
        let values = &doc["runs"].array()[0]["results"];
        assert!(values["driven"].number() > 1.7);
        assert!(values["minimum"].number() > 1.7);
        doc
    };
    let step = run("V1 a 0 PWL(0 0 0 1 2n 1 2.1n 0 3n 0 3.1n 1)
R1 a b 1k
R2 b 0 1k
.meas tran c1 when v(b)=0.2 cross=1
.meas tran c2 when v(b)=0.2 cross=2");
    let values = &step["runs"].array()[0]["results"];
    assert_eq!(values["c1"].number(), 0.);
    assert!((values["c2"].number() - 2.06e-9).abs() < 1e-20);

    let ic = run("V1 s 0 PULSE(1.8 0 2n 0.1n 0.1n 1n 10n)
R1 s a 1k
R2 a 0 10k
.ic v(a)=0.2
.meas tran a0 find v(a) at=0
.meas tran c2 when v(a)=0.9 cross=2
.meas tran i1 min i(V1) to=1n");
    let values = &ic["runs"].array()[0]["results"];
    assert_eq!(values["a0"].number(), 0.2);
    assert!((values["c2"].number() - 2.045e-9).abs() < 1e-20);
    assert!((values["i1"].number() + 1.6e-3).abs() < 1e-15);
}

#[test]
fn measurements_start_at_settled_drive_and_use_decimal_tick_coordinates() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "drive measurements
Vdd vdd 0 1
Rrst rst 0 1k
Rout pad 0 1k
Vsin tone 0 SIN(0 1 1g)
.tran 1n 4n
.meas tran minimum min v(rst)
.meas tran initial find v(rst) at=0
.meas tran phantom when v(rst)=0.5 rise=1
.meas tran flat deriv v(rst) at=0
.meas tran ns find v(pad) at=3n
.meas tran ps find v(pad) at=3000p
.meas tran dns deriv v(pad) at=3n
.meas tran dps deriv v(pad) at=3000p
.param later=3000.000000000001p nan=3n
.meas tran later find v(pad) at=3000.000000000001p
.meas tran parameter find v(pad) at={later}
.meas tran named find v(pad) at={nan}
.meas tran delayed when v(pad)=0.5 rise=1 td=3n
.meas tran before min v(pad) from=3n to=3000p
.meas tran after max v(pad) from=3000p to=3n
.meas tran tone_rms rms v(tone)
.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ns/1fs
module sar(output reg rst_n, output reg drive);
initial rst_n = 1'b1;
initial begin drive = 0; #3 drive = 1; end
endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"rst_n","node":"rst"},{"port":"drive","node":"pad"}]}}}"#,
    );
    let output = success(b.cosim("dut.sp", &[]));
    let results: std::collections::BTreeMap<_, _> =
        output.lines().filter_map(|l| l.split_once(" = ")).collect();
    let number = |name: &str| results[name].parse::<f64>().unwrap();
    let rst = column(&mut b.wave("cosim.zwf"), "v(rst)")[0];
    assert!(rst > 0.9);
    assert!((number("minimum") - rst).abs() < 1e-12);
    assert_eq!(number("initial"), rst);
    assert_eq!(results["phantom"], "unresolved");
    assert_eq!(number("flat"), 0.);
    assert_eq!(number("ns"), number("ps"));
    assert_eq!(number("ns"), number("named"));
    assert_eq!(number("later"), number("parameter"));
    assert_eq!(number("delayed"), 3e-9);
    assert_eq!(number("before"), number("ns"));
    assert!(number("after") > 0.9);
    assert!(number("ns") < 0.01 && number("later") > 0.9);
    assert_eq!(
        (results["dns"], results["dps"]),
        ("unresolved", "unresolved")
    );
    assert!((number("tone_rms") - 0.5_f64.sqrt()).abs() < 1e-4);
}

#[test]
fn resistor_deck_parameter_and_literal_share_the_drive_edge() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "native parameter times
.param edge_t=3ns edge_ps=3000ps
Vdd vdd 0 1
Rpad pad 0 1k
.tran 1n 4n
.meas tran literal find v(pad) at=3n
.meas tran parameter find v(pad) at={edge_t}
.meas tran picoseconds find v(pad) at={edge_ps}
.meas tran window min v(pad) from={edge_t} to=3n",
    );
    b.put(
        "dut.sv",
        "`timescale 1ns/1fs
module sar(output reg drive); initial begin drive=0; #3 drive=1; end endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
    );
    let output = success(b.cosim("dut.sp", &[]));
    let readings: std::collections::BTreeMap<_, _> =
        output.lines().filter_map(|l| l.split_once(" = ")).collect();
    assert!(readings["literal"].parse::<f64>().unwrap() < 0.01);
    assert_eq!(readings["literal"], readings["parameter"]);
    assert_eq!(readings["literal"], readings["picoseconds"]);
    assert_eq!(readings["literal"], readings["window"]);
}

#[path = "cosim/mc.rs"]
mod mc;

#[path = "cosim/adc.rs"]
mod adc;

#[path = "cosim/power.rs"]
mod power;

#[path = "cosim/jitter.rs"]
mod jitter;

#[path = "cosim/vams.rs"]
mod vams;

#[cfg(unix)]
#[path = "cosim/vpi.rs"]
mod vpi;

fn fixed_receiver_report(b: &Bench) -> Output {
    b.run(&[
        "cosim",
        "--ie-report",
        "--config",
        "fixed.cfg",
        "--connect",
        "map.json",
    ])
}

#[test]
fn strict_continuous_receiver_checks_the_mapped_return() {
    let b = Bench::new();
    b.put(
        "fixed.cfg",
        r#"amsd { ie source="rx.vams" connectmodule=rx }"#,
    );
    let rx = "connectmodule rx(input electrical a, output logic q);
        parameter real vsup=2, vss=0;
        assign q = V(a) > 1;
    endconnectmodule";
    b.put("rx.vams", rx);
    let map = r#"{"schema_version":3,"structure":{"islands":{"die":"die.sp"},"ports":{
        "a2d":[{"port":"sense","nodes":["die.lo","die.hi"],"vss":"ss"}]}}}"#;
    for ss in ["ss", "die.ss", "unknown.gnd"] {
        b.put("map.json", &map.replace(r#""ss""#, &format!(r#""{ss}""#)));
        let out = fixed_receiver_report(&b);
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr)
                    .contains("strict comparator equality requires a grounded local return"),
            "{out:?}"
        );
    }
    b.put("map.json", &map.replace(r#""ss""#, r#""die.GnD""#));
    success(fixed_receiver_report(&b));
    b.put("rx.vams", &rx.replace(" > ", " >= "));
    b.put("map.json", map);
    success(fixed_receiver_report(&b));
}

#[test]
fn mixed_behavioral_receiver_checks_nominal_and_mapped_returns() {
    let b = Bench::new();
    b.put("fixed.cfg", "amsd { ie vsup=2 }");
    let map = r#"{"schema_version":3,"structure":{"connectmodules":["rx.vams"],"rules":{"input":{"vss":"ss"}},"ports":{
        "a2d":[{"port":"sense","node":"a","rule":"input","connectmodule":"rx"}]}}}"#;
    let receiver = |rails: &str, lo: &str, hi: &str| {
        b.put(
            "rx.vams",
            &format!(
                "connectmodule rx(input electrical a, output logic q);
                 parameter real {rails};
                 analog begin
                     if (V(a) {lo}) q = 0;
                     if (V(a) {hi}) q = 1;
                 end
                 endconnectmodule"
            ),
        );
    };
    receiver("vsup=2, vss=0", "<= 0.5", "> 1");
    b.put("map.json", map);
    let out = fixed_receiver_report(&b);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr)
                .contains("mixed comparator equality requires a grounded local return"),
        "{out:?}"
    );
    // The pin override takes precedence over the rule's floating return.
    b.put(
        "map.json",
        &map.replace(r#""node":"a""#, r#""node":"a","vss":"0""#),
    );
    success(fixed_receiver_report(&b));
    receiver("vsup=2, vss=0.25", "<= 0.5", "> 1");
    let out = fixed_receiver_report(&b);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("fixed supply requires vss=0"),
        "{out:?}"
    );

    // Grounding the pin cannot make a nonzero nominal return valid for
    // a fixed receiver. Trips outside the nominal rails fail at compile time.
    for (lo, hi, reason) in [
        ("< 0.3", ">= 0.7", "fixed supply requires vss=0"),
        ("<= 0.3", "> 0.7", "fixed supply requires vss=0"),
        ("< 0.1", ">= 0.7", "vss <= low < high <= vsup"),
        ("<= 0.3", "> 1.3", "vss <= low < high <= vsup"),
    ] {
        receiver("vsup=1.2, vss=0.2", lo, hi);
        let out = b.run(&["cosim", "--ie-report", "--connect", "map.json"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{lo} {hi}: {err}");
        assert!(err.contains(reason), "{lo} {hi}: {err}");
    }
}

#[test]
fn json_keeps_metrics_separate_from_dut_and_report_text() {
    let b = Bench::new();
    b.put(
        "buffer.sp",
        include_str!("../../../tests/fixtures/issues/1267/buffer.sp"),
    );
    b.put(
        "map.json",
        include_str!("../../../tests/fixtures/issues/1267/map.json"),
    );
    for (message, extra) in [
        ("hello", &[][..]),
        ("{ts:0}", &[]),
        (r#"{\"runs\":[]}"#, &[]),
        ("hello", &["--islands", "--profile"]),
        ("staged", &["--incremental", "--verify-cold"]),
    ] {
        b.put(
            "dut.sv",
            &format!(
                r#"module sar(input d, output q);
            assign q = d;
            initial $display("{message}");
        endmodule"#
            ),
        );
        let flags = [
            "--digital-backend",
            "icarus",
            "--no-wave",
            "--probe",
            "v(q)",
            "--json",
        ];
        let out = b.cosim("buffer.sp", &[&flags[..], extra].concat());
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let doc = json::parse(&success(out));
        assert_eq!(doc["status"].string(), "COMPLETED");
        assert_eq!(doc["total_rows"].number(), 1.);
        let metrics = doc["runs"].array()[0]["metrics"].array();
        for name in ["pk", "v(q)"] {
            let m = metrics.iter().find(|m| m["name"].string() == name).unwrap();
            assert!((m["value"].number() - 10_000. / 10_050.).abs() < 1e-12);
        }
        assert!(stderr.contains(&message.replace('\\', "")), "{stderr}");
        if extra.contains(&"--islands") {
            assert!(
                stderr.contains("islands[") && stderr.contains("lte_rejections="),
                "{stderr}"
            );
        }
        if extra.contains(&"--verify-cold") {
            assert_eq!(stderr.matches(message).count(), 1, "{stderr}");
        }
    }
}

#[test]
fn behavioral_receiver_uses_its_supply_before_map_overrides() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input ramp); endmodule");
    let rx = include_str!("../../../tests/fixtures/issues/1329/rx.vams");
    for (id, module, rail, pin, span) in [
        ("own", rx.to_owned(), "Vdd vdd 0 1.8", "", 1.),
        ("alias", rx.replace("vsup", "vdd"), "", "", 1.),
        ("pin", rx.to_owned(), "", r#","vdd":1.2"#, 1.2),
        (
            "live",
            rx.to_owned(),
            "Vdd core 0 0.9",
            r#","vdd":"core""#,
            0.9,
        ),
    ] {
        b.put("rx.vams", &module);
        b.put(
            "ramp.sp",
            &format!("ramp\n{rail}\nV1 a 0 pwl(0 0 1n 1 2n 0)\nR1 a 0 1k\n.tran 2p 2n"),
        );
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"connectmodules":["rx.vams"],
            "ports":{{"a2d":[{{"port":"ramp","node":"a","connectmodule":"rx"{pin}}}]}}}}}}"#
            ),
        );
        b.recording("ramp.sp", "sar", id, &["--digital-backend", "icarus"]);
        let events = edges(&b.bytes(&format!("{id}.events")), "ramp");
        assert_eq!(events.len(), 2, "{id} {events:?}");
        for ((time, bit), (expected, logic)) in events
            .into_iter()
            .zip([(700. * span, 1), (2000. - 300. * span, 0)])
        {
            assert_eq!(bit, logic, "{id}");
            assert!((time - expected).abs() < 0.01, "{id} {time} vs {expected}");
        }
    }
}

#[test]
fn behavioral_receiver_respects_equality_at_both_thresholds() {
    let b = Bench::new();
    b.put("dut.sv", "module sar(input [1:0] sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"connectmodules":["rx.vams"],"ports":{
        "a2d":[{"port":"sense","nodes":["lo","hi"],"connectmodule":"rx"}]}}}"#,
    );
    b.put("fixed.cfg", "amsd { ie vsup=1 }");
    // A strict guard holds the initial unknown (wave code 2) at equality.
    let fixed = &["--config", "fixed.cfg"][..];
    // 0.92 / 1.8 * 1.8 rounds down. On the 1.2 V rail the two
    // products round in opposite directions. Both must honor equality.
    for (supply, low, high, mixed) in [
        ("parameter real vsup=1.8;", 0.25, 0.92, &[][..]),
        ("parameter real vsup=1.2;", 0.7, 0.9, &[][..]),
        ("", 0.25, 0.75, fixed),
    ] {
        b.put(
            "levels.sp",
            &format!("thresholds\nVdd vdd 0 1\nVlo lo 0 {low}\nVhi hi 0 {high}\n.tran 1p 2p"),
        );
        for (id, lo, hi, options, expected) in [
            ("strict", "<", ">", &[][..], [2., 2.]),
            ("inclusive", "<=", ">=", &[][..], [0., 1.]),
            ("strict-low", "<", ">=", mixed, [2., 1.]),
            ("strict-high", "<=", ">", mixed, [0., 2.]),
        ] {
            b.put(
                "rx.vams",
                &format!(
                    "connectmodule rx(input electrical a, output logic q);
                     {supply}
                     analog begin
                         if (V(a) {lo} {low}) q = 0;
                         if (V(a) {hi} {high}) q = 1;
                     end
                     endconnectmodule"
                ),
            );
            b.recording("levels.sp", "sar", id, options);
            let mut wave = b.wave(&format!("{id}.zwf"));
            for (i, code) in expected.into_iter().enumerate() {
                let samples = column(&mut wave, &format!("d(sense[{i}])"));
                assert_eq!(samples[0], code, "{supply} {lo} {hi} bit {i}");
            }
        }
    }
    let out = b.run(&["cosim", "--ie-report", "--connect", "map.json"]);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("requires a fixed vsup"),
        "{out:?}"
    );
}

#[test]
fn behavioral_receiver_switches_at_decimal_trips_on_common_rails() {
    let b = Bench::new();
    let mut count = 0;
    // Each input sees the same linear ramp from 0 to its supply in 10 ns.
    for rail in [8, 9, 10, 11, 12, 15, 18, 25, 33, 50] {
        let supply = rail as f64 / 10.;
        let mut modules = String::new();
        let mut pins = Vec::new();
        let mut ports = Vec::new();
        for i in 1..rail {
            let trip = i as f64 / 10.;
            modules.push_str(&format!(
                "connectmodule rx{i}(input electrical a, output logic q);
                 parameter real vsup={supply};
                 analog begin
                     if (V(a) < 0.05) q = 0;
                     if (V(a) > {trip}) q = 1;
                 end
                 endconnectmodule\n"
            ));
            pins.push(format!(
                r#"{{"port":"s{i}","node":"a","connectmodule":"rx{i}"}}"#
            ));
            ports.push(format!("input s{i}"));
        }
        b.put("rx.vams", &modules);
        b.put(
            "dut.sv",
            &format!("module sar({}); endmodule", ports.join(",")),
        );
        b.put(
            "ramp.sp",
            &format!("ramp\nV1 a 0 pwl(0 0 10n {supply})\n.tran 2p 10n"),
        );
        b.put("map.json", &format!(
            r#"{{"schema_version":3,"structure":{{"connectmodules":["rx.vams"],"ports":{{"a2d":[{}]}}}}}}"#,
            pins.join(",")
        ));
        b.recording("ramp.sp", "sar", "ramp", &["--digital-backend", "icarus"]);
        let log = b.bytes("ramp.events");
        for i in 1..rail {
            let events = edges(&log, &format!("s{i}"));
            let expected = 10_000. * i as f64 / rail as f64;
            assert!(
                matches!(&events[..], [(t, 1)] if (t - expected).abs() < 0.01),
                "{i}/{rail}: expected a rising edge at {expected} ps, got {events:?}"
            );
            count += 1;
        }
    }
    assert_eq!(count, 181);
}

#[test]
fn behavioral_connectmodules_dispatch_at_startup_and_on_crossings() {
    let b = Bench::new();
    inverter(&b);
    // Cross the upper threshold before the checkpoint. After replay, hold
    // inside the hysteresis band and then cross the lower threshold.
    b.put(
        "inverter.cir",
        "inverter\nVdd vdd 0 1\nVin input 0 PWL(0 0 1p 0 2p 1 3p 0.4 4p 0.4 5p 0)\nRload pad 0 1k\n.tran 1p 6p\n.end",
    );
    b.put(
        "custom.vams",
        r#"
        connectmodule tx(input logic d, output electrical a);
            parameter real slew = 1e-12;
            parameter real vsup = 1.8;
            parameter real rout = 80;
            analog V(a) <+ transition(d ? 0 : vsup, 0, slew);
        endconnectmodule
        connectmodule rx(input electrical a, output logic q);
            analog begin
                if (V(a) < 0.2) q = 1;
                if (V(a) > 0.8) q = 0;
            end
        endconnectmodule
    "#,
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{
        "connectmodules":["custom.vams"],
        "rules":{"send":{"connectmodule":"tx","rhi":500}},"ports":{
        "a2d":[{"port":"cmp","node":"input","connectmodule":"rx"},
               {"port":"rail","node":"VDD"},{"port":"zero","node":"gnd"}],
        "d2a":[{"port":"drv","node":"pad","rule":"send","rhi":1000,"tr_ps":0}]
    }}}"#,
    );
    let report = success(b.run(&["cosim", "--ie-report", "--connect", "map.json"]));
    let tx = report
        .lines()
        .find(|line| line.contains("connectmodule=tx"))
        .unwrap();
    assert!(
        tx.contains("rhi=1000 rlo=80") && tx.contains("trise_s=0e0 tfall_s=0e0"),
        "{tx}"
    );
    let rx = report
        .lines()
        .find(|line| line.contains("connectmodule=rx"))
        .unwrap();
    assert!(rx.contains("low_ratio=0.2 high_ratio=0.8"), "{rx}");
    assert_boundary_parity(&b, "inverter.cir", "2");
    let mut wave = b.wave("icarus-1-cold.zwf");
    assert_eq!(column(&mut wave, "d(cmp)"), [1., 1., 0., 0., 0., 1., 1.]);
    assert_eq!(column(&mut wave, "d(drv)"), [0., 0., 1., 1., 1., 0., 0.]);
    let pad = column(&mut wave, "v(pad)");
    assert!(
        // The 1.8 V module drives a matched 1 kΩ load through 1 kΩ.
        (pad[0] - 0.9).abs() < 1e-6 && pad[3].abs() < 1e-6 && pad[6] == pad[0],
        "{pad:?}"
    );
    let src = String::from_utf8(b.bytes("custom.vams")).unwrap();
    b.put("custom.vams", &src.replace("0.2", "0.3"));
    let out = b.cosim(
        "inverter.cir",
        &[
            "--threads",
            "1",
            "--wave-grid",
            "uniform",
            "--restart",
            "icarus-1.ckpt",
        ],
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("COSIM-RESTORE-DIVERGED"),
        "{err}"
    );
}

// Compare every recorded bit, including timestamps and X/Z codes. Checkpoint
// identity includes the worker budget, so replay each image at its own budget.
fn assert_boundary_parity(b: &Bench, deck: &str, cut: &str) {
    let mut peers = vec![("icarus", PathBuf::from("iverilog"))];
    peers.extend(xezim::binary().map(|bin| ("xezim", bin)));
    let mut baseline = None;
    for (backend, bin) in &peers {
        for threads in ["1", "20"] {
            let id = format!("{backend}-{threads}");
            let state = format!("{id}.ckpt");
            let common = [
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--threads",
                threads,
                "--wave-grid",
                "uniform",
            ];
            let mut run = |kind: &str, extra: &[&str]| {
                let name = format!("{id}-{kind}");
                b.recording(deck, "sar", &name, &[&common[..], extra].concat());
                let files = ["events", "zwf"].map(|ext| b.bytes(&format!("{name}.{ext}")));
                if let Some(expected) = &baseline {
                    assert!(&files == expected, "{name} differs from Icarus 1T");
                } else {
                    baseline = Some(files);
                }
            };
            run("cold", &[]);
            run(
                "save",
                &["--save-at", &format!("{}ps", cut), "--save-state", &state],
            );
            run("resume", &["--restart", &state]);
            if *backend == "xezim" {
                let cross = b.cosim(
                    deck,
                    &[
                        &common[..],
                        &["--restart", &format!("icarus-{threads}.ckpt")],
                    ]
                    .concat(),
                );
                assert_eq!(cross.status.code(), Some(3));
                assert!(String::from_utf8_lossy(&cross.stderr)
                    .contains("peer_sha256 mismatch (backend)"));
            }
        }
    }
}

#[test]
fn raw_wire_and_portable_eenet_are_bit_exact_across_backends_and_checkpoints() {
    use zams_solve::{NortonDriver, NortonNet};
    let b = Bench::new();
    b.put(
        "dut.sp",
        "mixed pads\nVdd vdd 0 1\nRpull vdd p 1k\nRload q 0 4\n.tran 1p 10p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"portable_udn":true,"ports":{"acmi":[{"port":"pad","node":"p","rlo":5,"tr_ps":0},
                                        {"port":"bias","node":"q"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module sar(inout wire pad, inout norton_net bias);
    reg pull_low = 0;
    assign pad = pull_low ? 1'b0 : 1'bz;
    initial begin #2 pull_low = 1; #4 pull_low = 0; end
    assign bias = norton_thv(pad, 4.0, 4.0);
    assign bias = norton_isrc(1, 1e16);
    assign bias = norton_thv(pad, 4.0, 4e16);
    assign bias = norton_isrc(1, -1e16);
    assign bias = norton_thv(pad, 4.0, 4e16);
    // Check the DUT's own field reads after the host has returned the voltage.
    initial begin
        #9 if ($realtobits(bias.V) !== 64'h4000000000000001 ||
               $realtobits(bias.G) !== 64'h3fd0000000000001 ||
               $realtobits(bias.J) !== 64'h3ff0000000000001)
            $fatal(1, "incorrect norton_net readback");
    end
endmodule"#,
    );
    assert_boundary_parity(&b, "dut.sp", "2");
    let mut wave = b.wave("icarus-1-cold.zwf");
    // Each weak leg rounds away on its own. Together they raise both G and J
    // by one ULP, even with the large opposing currents in the J sum.
    let weak_leg = NortonDriver::Thevenin { v: 4., r: 4e16 };
    let expected = NortonNet::resolve(&[
        NortonDriver::Host(2.0),
        NortonDriver::Thevenin { v: 4., r: 4. },
        NortonDriver::Current(1e16),
        weak_leg,
        NortonDriver::Current(-1e16),
        weak_leg,
    ])
    .unwrap();
    assert_eq!(expected.g.to_bits(), 0.25_f64.to_bits() + 1);
    assert_eq!(expected.j.to_bits(), 1.0_f64.to_bits() + 1);
    let drive = column(&mut wave, "d(pad__out)");
    let enable = column(&mut wave, "d(pad__oe)");
    let sense = column(&mut wave, "d(pad)");
    let voltage = column(&mut wave, "v(p)");
    let g = column(&mut wave, "r(bias__g)");
    let j = column(&mut wave, "r(bias__j)");
    let bias = column(&mut wave, "r(bias)");
    for ps in [1, 4, 8] {
        if ps == 4 {
            assert_eq!((drive[ps], enable[ps], sense[ps]), (0., 1., 0.));
            assert!(voltage[ps] < 0.01);
            assert_eq!((g[ps], j[ps], bias[ps]), (0., 0., 0.));
        } else {
            assert_eq!((drive[ps], enable[ps], sense[ps]), (3., 0., 1.));
            assert!(voltage[ps] > 0.99);
            assert_eq!(g[ps].to_bits(), expected.g.to_bits());
            assert_eq!(j[ps].to_bits(), expected.j.to_bits());
            assert_eq!(bias[ps], expected.j / (expected.g + 0.25));
        }
    }
}

#[test]
fn verilator_deprecation_warns_once_on_stderr_and_preserves_json() {
    // The v0.82.0 warning is now an error. No command may reach its inputs,
    // start the named executable or select another simulator.
    let b = Bench::new();
    b.put("map.json", include_str!("cosim/map.json"));
    let backend = ["--digital-backend", "verilator"];
    for args in [
        &["cosim"][..],
        &["cosim", "--ie-report", "--connect", "map.json"],
        &["cosim", "--ie-report", "--connect", "map.json", "--json"],
        &["cosim", "--sv", "missing.sv", "--digital-bin", "iverilog"],
        &["cosim", "-f", "missing.f", "--tick", "1fs"],
        &["cosim", "--sv", "missing.sv", "--sync", "vpi"],
        &["cosim", "--sv", "missing.sv", "--digital-engine", "jit"],
        &["cosim", "--wire-format", "binary-batch", "missing.sv"],
        &[
            "mc",
            "--netlist",
            "missing.sp",
            "--analysis",
            "cosim",
            "--runs",
            "1",
        ],
    ] {
        let out = b.run(&[args, &backend].concat());
        retired::check(&out);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!err.contains("deprecated"), "{args:?}: {err}");
        if args.contains(&"--json") {
            let stdout = String::from_utf8(out.stdout).unwrap();
            assert_eq!(json::parse(&stdout)["exit_code"].number(), 3.);
        }
    }
    let out = b.run(&["cosim", "--ie-report", "--connect", "map.json", "--json"]);
    assert!(out.stderr.is_empty(), "{out:?}");
    success(out);
}

#[test]
fn retired_backend_precedes_held_drive_and_checkpoint_checks() {
    let b = Bench::new();
    for options in [
        &["--held-drive"][..],
        &["--save-at", "1ps"],
        &["--save-state", "missing/parent.ckp"],
        &["--restart", "missing.ckp", "--branch-stim", "missing.dtl"],
    ] {
        let args = [&["cosim", "--digital-backend", "verilator"], options].concat();
        retired::check(&b.run(&args));
    }
}

#[test]
fn retired_branch_backend_precedes_missing_checkpoint_and_hdl() {
    let b = Bench::new();
    b.put(
        "branches.json",
        r#"{"schema":"zams.branches/1","checkpoint":"missing.ckp",
            "cosim":{"--digital-backend":"verilator","--sv":"missing.sv","--top":"sar",
                     "--netlist":"missing.sp","--connect":"missing.json"},
            "branches":[{"name":"a","stim":"missing.dtl"}]}"#,
    );
    retired::check(&b.run(&["study", "branches", "branches.json", "--out", "runs"]));
    assert!(!b.0.join("runs").exists());
}

#[test]
fn verilator_dpi_preempts_deadlines_in_dut_time_units() {
    let b = Bench::new();
    b.put("sar.cir", include_str!("cosim/sar.cir"));
    b.put("map.json", include_str!("cosim/map.json"));
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    for (backend, bin) in sv_compilers() {
        let output = b.recording("sar.cir", "sar", backend, &native(backend, &bin, &[]));
        assert!(output.contains("SAR code 101"), "{output}");
        // The three trial changes interrupt analog work at 10 ps intervals.
        // The final comparison at 40 ps leaves the low bit unchanged.
        for expected in ["exchanges_digital=3", "rollback_count=3"] {
            assert!(
                output.lines().any(|line| line == expected),
                "{backend}: {output}"
            );
        }
        let events = b.bytes(&format!("{backend}.events"));
        let drives: Vec<_> = std::str::from_utf8(&events)
            .unwrap()
            .lines()
            .filter(|line| line.contains("\td2a\t") && !line.starts_with("0."))
            .collect();
        assert_eq!(
            drives,
            [
                "10.0000000000000000\td2a\ttrial[2]\t1",
                "20.0000000000000000\td2a\ttrial[1]\t1",
                "30.0000000000000000\td2a\ttrial[0]\t1",
                "30.0000000000000000\td2a\ttrial[1]\t0",
            ],
            "{backend}"
        );
        if backend != "icarus" {
            assert_eq!(events, b.bytes("icarus.events"), "{backend} events");
            assert!(
                b.bytes(&format!("{backend}.zwf")) == b.bytes("icarus.zwf"),
                "{backend} zwf"
            );
        }
    }
    let out = b.recording_output(
        "sar.cir",
        "sar",
        "retired",
        &["--digital-backend", "verilator"],
    );
    retired::check(&out);
    assert!(!b.0.join("retired.zwf").exists() && !b.0.join("retired.events").exists());
}

fn mock_cosim(b: &Bench) -> PathBuf {
    let binary =
        b.0.join(zams_cli::env_compat::executable_path("mock_cosim"));
    success(
        Command::new("rustc")
            .arg("--edition=2021")
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/support/mock_cosim.rs"
            ))
            .arg("-o")
            .arg(&binary)
            .output()
            .unwrap(),
    );
    binary
}

fn configure_real_runner(cmd: &mut Command, name: &str, design: &str) {
    let (backend, language, runner) = match name {
        "icarus" => ("icarus", "sv", None),
        "celox-sv" => ("celox", "sv", Some("ZAMS_CELOX_RUNNER")),
        "celox-veryl" => ("celox", "veryl", Some("ZAMS_CELOX_RUNNER")),
        "celox-mixed" => ("celox", "mixed", Some("ZAMS_CELOX_RUNNER")),
        _ => unreachable!(),
    };
    if language == "mixed" {
        // Exercise automatic backend selection and filelist expansion.
        cmd.args(["--veryl", "core.veryl", "-f", "mixed.f"]);
    } else {
        if language != "veryl" {
            cmd.args(["--digital-backend", backend]);
        }
        cmd.arg(format!("--{language}"))
            .arg(format!("{design}.{language}"));
    }
    // Without an override, exercise actual sibling/PATH discovery.
    if let Some(path) = runner.and_then(std::env::var_os).filter(|v| !v.is_empty()) {
        cmd.arg("--digital-bin")
            .arg(zams_api::clean_canonicalize(&PathBuf::from(path)).unwrap());
    }
}

fn mixed_wrapper(b: &Bench, source: &str, top: &str, ports: &str) {
    let veryl = String::from_utf8(b.bytes(source)).unwrap();
    b.put(
        "core.veryl",
        &veryl.replace(&format!("module {top} "), "module Core "),
    );
    b.put(
        "wrapper.sv",
        &format!("module {top}({ports}); Core core(.*); endmodule"),
    );
    b.put("mixed.f", "wrapper.sv\n");
}

fn startup_bench() -> Bench {
    let b = Bench::new();
    b.put(
        "startup.cir",
        "Active-low startup
Vdd vdd 0 1
Vrst rst_n 0 PWL(0 0 1p 0 2p 1)
Vclk clk 0 PWL(0 0 3p 0 4p 1)
Rq q 0 1k
Ry y 0 1k
.tran 1p 5p
.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"clk","node":"clk"},{"port":"rst_n","node":"rst_n"},
                   {"port":"din","node":"rst_n"}],
            "d2a":[{"port":"q","node":"q"},{"port":"y","node":"y"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"module startup(input wire clk, rst_n, din, output reg q, y);
        always @(posedge clk or negedge rst_n) begin
            if (!rst_n) q <= 1'b1;
            else q <= 1'b0;
        end
        always @* y = !din;
    endmodule"#,
    );
    b.put(
        "Veryl.toml",
        "[project]\nname='startup_test'\nversion='0.1.0'",
    );
    b.put(
        "dut.veryl",
        r#"pub module startup (
        clk: input clock, rst_n: input reset_async_low, din: input logic,
        q: output logic, y: output logic,
    ) {
        always_ff (clk, rst_n) {
            if_reset { q = 1; }
            else { q = 0; }
        }
        always_comb { y = !din; }
    }"#,
    );
    b
}

fn check_startup_wave(b: &Bench, id: &str) {
    let mut wave = b.wave(&format!("{id}.zwf"));
    let reset_n = [0., 0., 1., 1., 1., 1.];
    assert_eq!(
        column(&mut wave, "d(clk)"),
        [0., 0., 0., 0., 1., 1.],
        "{id}"
    );
    assert_eq!(column(&mut wave, "d(rst_n)"), reset_n, "{id}");
    assert_eq!(column(&mut wave, "d(din)"), reset_n, "{id}");
    // Reset takes effect before any clock edge. Only din can wake always @*.
    assert_eq!(column(&mut wave, "d(q)"), [1., 1., 1., 1., 0., 0.], "{id}");
    assert_eq!(column(&mut wave, "d(y)"), [1., 1., 0., 0., 0., 0.], "{id}");
}

#[test]
fn active_low_reset_and_always_star_at_time_zero() {
    let b = startup_bench();
    let xezim = xezim::binary();
    for mode in ["event", "sampled"] {
        let options = ["--mode", mode, "--wave-grid", "uniform"];
        b.recording("startup.cir", "startup", mode, &options);
        check_startup_wave(&b, mode);
        if let Some(bin) = &xezim {
            let id = format!("xezim-{mode}");
            let backend = [
                "--digital-backend",
                "xezim",
                "--digital-bin",
                bin.to_str().unwrap(),
            ];
            b.recording("startup.cir", "startup", &id, &[options, backend].concat());
            check_startup_wave(&b, &id);
        }
    }
}

#[test]
fn mc_cosim_accepts_filelist() {
    let b = startup_bench();
    b.put("project.f", "-f nested.f\n");
    b.put("nested.f", "dut.sv\n");
    let run = |source, path| {
        success(b.run(&[
            "mc",
            "--analysis",
            "cosim",
            "--runs",
            "2",
            "--netlist",
            "startup.cir",
            "--top",
            "startup",
            "--connect",
            "map.json",
            "--probe",
            "d(q),d(y)",
            source,
            path,
        ]))
    };
    let csv = run("-f", "project.f");
    assert_eq!(csv.matches(",ok,").count(), 2, "{csv}");
    assert_eq!(csv, run("--sv", "dut.sv"));
}

#[test]
fn celox_preprocessed_three_level_hierarchy_restores_the_same_wave() {
    if std::env::var("ZAMS_REQUIRE_CELOX").as_deref() != Ok("1") {
        return;
    }
    let b = startup_bench();
    let leaf = String::from_utf8(b.bytes("dut.veryl")).unwrap();
    b.put(
        "core.veryl",
        &format!(
            r#"{}
        module startup (
            clk: input clock, rst_n: input reset_async_low, din: input logic,
            q: output logic, y: output logic,
        ) {{
            inst middle: $sv::Middle (clk, rst_n, din, q, y);
        }}"#,
            leaf.replace("module startup", "module Leaf")
        ),
    );
    // Inference and execution both require the two headers and both defines.
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"acmi":[{"port":"clk","node":"clk"},{"port":"rst_n","node":"rst_n"},
        {"port":"din","node":"rst_n"},{"port":"q","node":"q"},{"port":"y","node":"y"}]}}}"#,
    );
    for dir in ["rtl", "rtl/inc", "user headers"] {
        fs::create_dir(b.0.join(dir)).unwrap();
    }
    b.put("mixed.f", "-f rtl/child.f\n");
    b.put(
        "rtl/child.f",
        "+incdir+inc +define+BUILD_MIDDLE\nwrapper.sv\n",
    );
    b.put(
        "rtl/inc/ports.svh",
        "`define PORTS input wire clk, rst_n, din, output wire q, y\n",
    );
    b.put("user headers/leaf.svh", "`define CHILD `LEAF\n");
    b.put(
        "rtl/wrapper.sv",
        r#"`include "ports.svh"
`include "leaf.svh"
`ifdef BUILD_MIDDLE
module Middle(`PORTS);
    `CHILD core(.*);
endmodule
`endif
"#,
    );
    for (id, options) in [
        (
            "full",
            &[
                "-I",
                "user headers",
                "-D",
                "LEAF=Leaf",
                "--save-at",
                "3ps",
                "--save-state",
                "mixed.ckp",
            ][..],
        ),
        (
            "resumed",
            &[
                "--include-dir",
                "user headers",
                "--define",
                "LEAF=Leaf",
                "--restart",
                "mixed.ckp",
            ][..],
        ),
    ] {
        let mut cmd = b.command(&[
            "cosim",
            "--netlist",
            "startup.cir",
            "--connect",
            "map.json",
            "--top",
            "startup",
            "--wave-grid",
            "uniform",
            "--wave-out",
            &format!("{id}.zwf"),
            "--event-log",
            &format!("{id}.events"),
        ]);
        configure_real_runner(&mut cmd, "celox-mixed", "dut");
        success(cmd.args(options).output().unwrap());
        check_startup_wave(&b, id);
    }
    assert_eq!(b.bytes("full.events"), b.bytes("resumed.events"));
    assert!(b.bytes("full.zwf") == b.bytes("resumed.zwf"));
}

#[test]
fn celox_derived_clock_and_data_driven_guard_in_cosim() {
    if std::env::var("ZAMS_REQUIRE_CELOX").as_deref() != Ok("1") {
        return;
    }
    let b = startup_bench();
    let run = |id: &str, clock: &str| {
        b.put(
            "dut.sv",
            &format!(
                r#"module startup(input logic clk, rst_n, din, output logic q = 1, y);
            logic divided = 0;
            always_ff @(posedge clk) divided <= ~divided;
            wire derived = {clock};
            always_ff @(posedge derived) q <= ~q;
            assign y = !din;
        endmodule"#
            ),
        );
        let mut cmd = b.command(&[
            "cosim",
            "--netlist",
            "startup.cir",
            "--connect",
            "map.json",
            "--top",
            "startup",
            "--wave-grid",
            "uniform",
            "--wave-out",
            &format!("{id}.zwf"),
            "--event-log",
            &format!("{id}.events"),
        ]);
        configure_real_runner(&mut cmd, "celox-sv", "dut");
        cmd.output().unwrap()
    };
    success(run("derived", "divided"));
    check_startup_wave(&b, "derived");
    let rejected = run("rejected", "divided | din");
    assert!(!rejected.status.success());
    assert!(
        String::from_utf8_lossy(&rejected.stderr).contains("data-driven internal clock"),
        "{rejected:?}"
    );
}

fn real_runners() -> Vec<&'static str> {
    let mut peers = vec!["icarus"];
    if std::env::var("ZAMS_REQUIRE_CELOX").as_deref() == Ok("1") {
        peers.extend(["celox-sv", "celox-veryl", "celox-mixed"]);
    }
    peers
}

fn run_veryl(b: &Bench, peer: &str, threads: &str, args: &[&str]) -> Output {
    let mut cmd = b.command(&["cosim", "dut.sp", "--top", "dut", "--connect", "map.json"]);
    configure_real_runner(&mut cmd, peer, "core");
    cmd.env("RAYON_NUM_THREADS", threads)
        .args(["--threads", threads])
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn veryl_unsupported_blocks_never_pass_cosim() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "checks\nVdd vdd 0 1\nVc c 0 PWL(0 0 4p 0 5p 1)\nRq q 0 1k\n.tran 1p 20p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"c","node":"c"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    b.put("mixed.f", "other.sv\n");
    b.put(
        "other.sv",
        "module Other(input x, output y); assign y=x; endmodule",
    );
    let source = r#"module dut #(param DIV: u32 = 3,) (c: input logic, q: output logic) {
        // embed (inline) sv{{{ in a comment }}}
        always_comb { $assert(DIV == 3, "initial { final { embed (inline) sv"); }
        BLOCK
    }"#;
    let rtl = |block: &str| source.replace("BLOCK", block);
    let valid = rtl("assign q = c;");
    b.put("checks.sv", r#"initial $error("ignored");"#);
    for peer in real_runners() {
        if !matches!(peer, "celox-veryl" | "celox-mixed") {
            continue;
        }
        let process_error = |block| match block {
            "initial" => "unsupported Veryl initial block",
            _ => "unsupported Veryl final block",
        };
        let inline = "unsupported Veryl embed (inline) sv block";
        for threads in ["1", "4"] {
            let run = |text: &str| {
                b.put("core.veryl", text);
                run_veryl(&b, peer, threads, &["--no-wave"])
            };
            success(run(&valid));
            for (text, expected) in [
                (
                    rtl(r#"assign q = c; always_comb { $assert(false, "comb failed"); }"#),
                    "comb failed",
                ),
                (
                    rtl(
                        r#"assign q = c; embed (inline) sv{{{ always @(posedge c) assert (0) else $error("bad"); }}}"#,
                    ),
                    inline,
                ),
                (
                    rtl("embed /* comment */ ( inline ) sv{{{ assign q = c; }}}"),
                    inline,
                ),
                (format!(r#"{valid} include (inline, "checks.sv");"#), inline),
                (
                    rtl(r#"assign q = c; initial { $assert(DIV % 2 == 0, "odd"); }"#),
                    process_error("initial"),
                ),
                (
                    rtl(r#"assign q = c; final { $assert(q == 0, "bad state"); }"#),
                    process_error("final"),
                ),
            ] {
                let out = run(&text);
                let error = String::from_utf8_lossy(&out.stderr);
                assert!(
                    out.status.code() == Some(4) && error.contains(expected),
                    "{peer} {text}: {out:?}"
                );
            }
        }
    }
}

#[test]
fn celox_mixed_pin_expressions_are_bit_exact_across_threads() {
    if !real_runners().contains(&"celox-mixed") {
        return;
    }
    let b = Bench::new();
    let loads: String = (0..16).map(|i| format!("R{i} q{i} 0 1k\n")).collect();
    b.put(
        "dut.sp",
        &format!("pins\nVdd vdd 0 1\nVc c 0 PWL(0 0 4p 0 5p 1)\n{loads}.tran 1p 20p\n.end\n"),
    );
    let nodes = (0..16)
        .map(|i| format!(r#""q{i}""#))
        .collect::<Vec<_>>()
        .join(",");
    b.put(
        "map.json",
        &r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"c","node":"c"}],"d2a":[{"port":"q","nodes":[NODES]}]}}}"#
            .replace("NODES", &nodes),
    );
    b.put("mixed.f", "child.sv\n");
    b.put(
        "child.sv",
        "module child(input logic [7:0] a, b, output logic [15:0] y);
        assign y = {a, b}; endmodule",
    );
    for (pins, before, after) in [
        ("a: {l, 4'ha}, b: v, y: q", 0x2a0f, 0x3a0f),
        ("a: {h, l}, b: 8'h0f, y: q", 0xd20f, 0xc30f),
        ("a: {h, l}, b: v, y: q", 0xd20f, 0xc30f),
        ("a: ~v, b: v, y: q", 0xf00f, 0xf00f),
        ("a: h + h, b: K, y: q", 0x1a0f, 0x180f),
        ("a: v, b: h + h, y: q", 0x0f1a, 0x0f18),
        ("a: ~l, b: P, y: q", 0xfd0e, 0xfc0e),
        ("a: '1, b: v, y: q", 0xff0f, 0xff0f),
        ("a: if c ? '1 : '0, b: v, y: q", 0x000f, 0xff0f),
        ("a: s + s, b: s, y: q", 0xfafd, 0xf8fc),
        ("a: hl >> 4, b: {l, h, l} >> 4, y: q", 0x0d2d, 0x0c3c),
        ("a: l[c], b: v, y: q", 0x000f, 0x010f),
        ("a: hl, b: v, y: q", 0xd20f, 0xc30f),
    ] {
        b.put(
            "core.veryl",
            &format!(
                "module dut #(param P: logic<8> = 8'h0e,) (c: input logic, q: output logic<16>) {{
            const K: logic<8> = 8'h0f;
            var h: logic<4>; var l: logic<4>; var v: logic<8>; var hl: logic<8>;
            let s: signed logic<4> = h;
            assign h = {{3'b110, ~c}}; assign l = {{3'b001, c}};
            assign v = 8'h0f; assign hl = {{h, l}};
            inst u: $sv::child ({pins});
        }}"
            ),
        );
        let run = |threads| {
            let stdout = success(run_veryl(&b, "celox-mixed", threads, &[]));
            (stdout, b.bytes("cosim.events"), b.bytes("cosim.zwf"))
        };
        assert!(run("1") == run("4"), "recording mismatch for {pins}");
        let mut wave = b.wave("cosim.zwf");
        for i in 0..16 {
            let bits = column(&mut wave, &format!("d(q[{i}])"));
            assert_eq!(bits[0], f64::from((before >> i) & 1), "{pins} bit {i}");
            assert_eq!(
                *bits.last().unwrap(),
                f64::from((after >> i) & 1),
                "{pins} bit {i}"
            );
        }
    }
}

#[test]
fn real_runner_sar_parity_and_cross_backend_restore() {
    let peers = real_runners();
    if peers.len() == 1 {
        return;
    }
    for mode in ["event", "sampled"] {
        let sar = resettable_sar();
        mixed_wrapper(
            &sar,
            "sar.veryl",
            "sar",
            "input wire clk, rst, cmp, output wire [2:0] trial",
        );
        check_sar_peers(&sar, mode, &peers, |cmd, name, _| {
            configure_real_runner(cmd, name, "sar");
        });
        // CI selects this test by exact name for the real runner comparison.
        let b = startup_bench();
        mixed_wrapper(
            &b,
            "dut.veryl",
            "startup",
            "input wire clk, rst_n, din, output wire q, y",
        );
        for &name in &peers {
            let mut cmd = b.command(&[
                "cosim",
                "--netlist",
                "startup.cir",
                "--top",
                "startup",
                "--connect",
                "map.json",
                "--mode",
                mode,
                "--wave-grid",
                "uniform",
                "--wave-out",
                &format!("{name}.zwf"),
                "--event-log",
                &format!("{name}.events"),
            ]);
            configure_real_runner(&mut cmd, name, "dut");
            success(cmd.output().unwrap());
            check_startup_wave(&b, name);
            for ext in ["events", "zwf"] {
                assert!(
                    b.bytes(&format!("{name}.{ext}")) == b.bytes(&format!("icarus.{ext}")),
                    "{mode} {name} {ext}"
                );
            }
        }
    }
}

fn resettable_sar() -> Bench {
    let b = Bench::new();
    // A SPICE clock drives four rising edges at 10, 20, 30 and 40 ps.
    // Each decision closes the DAC -> comparator -> controller loop.
    b.put(
        "sar.cir",
        &include_str!("cosim/sar.cir").replace(
            ".tran",
            "
Vclk clk 0 pulse(0 1 9p 1p 1p 4p 10p)
Vrst rst 0 pwl(0 1 3p 1 4p 0)
.subckt sar clk rst cmp trial
.ends
.subckt sar__veryl clk rst cmp trial
.ends
Xctrl clk rst cmp b0 sar
.tran",
        ),
    );
    b.put("views.json", r#"{"views":{"Xctrl":{"view":"veryl"}}}"#);
    b.put("Veryl.toml", "[project]\nname='feedback'\nversion='0.1.0'");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"low_ratio":0.48,"high_ratio":0.52},"ports":{"acmi":[
        {"port":"cmp","node":"cmp"},{"port":"clk","node":"clk"},
        {"port":"rst","node":"rst"},{"port":"trial","nodes":["b0","b1","b2"]}]}}}"#,
    );
    b.put(
        "sar.sv",
        r#"module sar(input wire clk, rst, cmp, output reg [2:0] trial);
        reg [1:0] step_idx;
        always @(posedge clk or posedge rst) begin
            if (rst) begin
                step_idx <= 0;
                trial <= 0;
            end else begin
                case (step_idx)
                    0: trial <= 3'b100;
                    1: trial <= {cmp, 2'b10};
                    2: trial <= {trial[2], cmp, 1'b1};
                    3: trial[0] <= cmp;
                endcase
                step_idx <= step_idx + 1'b1;
            end
        end
    endmodule"#,
    );
    b.put(
        "sar.veryl",
        r#"pub module sar (
        clk: input clock, rst: input reset_async_high,
        cmp: input logic, trial: output logic<3>,
    ) {
        var step_idx: logic<2>;
        always_ff (clk, rst) {
            if_reset {
                step_idx = 0;
                trial = 0;
            } else {
                case step_idx {
                    0: trial = 3'b100;
                    1: trial = {cmp, 2'b10};
                    2: trial = {trial[2], cmp, 1'b1};
                    default: trial[0] = cmp;
                }
                step_idx = step_idx + 1;
            }
        }
    }"#,
    );
    b
}

fn check_sar_peers(
    b: &Bench,
    mode: &str,
    peers: &[&str],
    configure: impl Fn(&mut Command, &str, bool),
) {
    let run = |name: &str, from: Option<&str>| {
        let id = match from {
            Some(src) => format!("{src}-to-{name}"),
            None => name.to_owned(),
        };
        let mut cmd = b.command(&[
            "cosim",
            "--netlist",
            "sar.cir",
            "--mode",
            mode,
            "--config",
            "views.json",
            "--top",
            "sar",
            "--connect",
            "map.json",
            "--wave-out",
            &format!("{id}.zwf"),
            "--event-log",
            &format!("{id}.events"),
        ]);
        configure(&mut cmd, name, from.is_some());
        if let Some(src) = from {
            cmd.args(["--restart", &format!("{src}.ckp")]);
        } else {
            cmd.args(["--save-at", "20ps", "--save-state", &format!("{name}.ckp")]);
        }
        let output = cmd.output().unwrap();
        if from.is_some_and(|src| src != name) {
            let err = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(3), "{mode} {id}: {err}");
            assert!(err.contains("COSIM-RESTORE-DIVERGED"), "{mode} {id}: {err}");
            return Vec::new();
        }
        if from.is_none() {
            let err = String::from_utf8_lossy(&output.stderr);
            assert!(
                err.contains("saved cosim checkpoint at 20 ps"),
                "{mode} {id}: {err}"
            );
        }
        let out = success(output);
        // XWF2 bytes cover every adaptive-mesh time, voltage and pin at 0 ULP.
        for ext in ["events", "zwf"] {
            assert!(
                b.bytes(&format!("{id}.{ext}")) == b.bytes(&format!("icarus.{ext}")),
                "{mode} {id} {ext}"
            );
        }
        out.lines()
            .filter(|line| {
                line.starts_with("committed_trajectory_hash=")
                    || line.starts_with("event_log_hash=")
            })
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let reference = run("icarus", None);
    assert_eq!(reference.len(), 2);
    assert_eq!(column(&mut b.wave("icarus.zwf"), "d(rst)")[0], 1.);
    assert!(edges(&b.bytes("icarus.events"), "cmp").len() >= 2);
    assert_eq!(
        code(
            &mut b.wave("icarus.zwf"),
            ["d(trial[0])", "d(trial[1])", "d(trial[2])"]
        ),
        5
    );
    for &name in &peers[1..] {
        assert_eq!(run(name, None), reference, "{name}");
        let common = |peer: &str| {
            let image = b.bytes(&format!("{peer}.ckp"));
            let backend = match peer {
                name if name.starts_with("celox") => "celox",
                name => name,
            };
            ckp5::common(&image, backend).0
        };
        assert!(common(name) == common("icarus"), "{name} checkpoint");
    }
    for &name in peers {
        for &src in peers {
            let result = run(name, Some(src));
            if src == name {
                assert_eq!(result, reference, "{mode} {src} -> {name}");
            }
        }
    }
}

#[test]
fn zero_delay_sar_cross_backend_parity_and_bidirectional_checkpoints() {
    let b = resettable_sar();
    let mock = mock_cosim(&b);
    let xezim = xezim::binary();
    let mut peers = vec!["icarus"];
    if xezim.is_some() {
        peers.push("xezim");
    }
    peers.extend(["celox-veryl", "celox", "cmd"]);
    let empty = b.0.join("empty");
    fs::create_dir(&empty).unwrap();
    check_sar_peers(&b, "event", &peers, |cmd, name, _| {
        match name {
            "celox-veryl" => {
                cmd.env("PATH", &empty).env("MOCK_LANGUAGE", "veryl");
                // Resolve the same implicit project on save and replay.
                cmd.env("ZAMS_DIGITAL_BIN", &mock);
            }
            "celox" => {
                cmd.env("PATH", &empty)
                    .env("MOCK_LANGUAGE", "sv")
                    .args(["--sv", "sar.sv", "--digital-backend", name, "--digital-bin"])
                    .arg(&mock);
            }
            "cmd" => {
                cmd.env("PATH", &empty)
                    .env("MOCK_LANGUAGE", "veryl")
                    .args([
                        "--veryl",
                        "sar.veryl",
                        "--digital-backend",
                        "cmd",
                        "--digital-bin",
                    ])
                    .arg(&mock);
            }
            "icarus" => {
                cmd.args([
                    "--sv",
                    "sar.sv",
                    "--digital-backend",
                    name,
                    "--digital-bin",
                    "iverilog",
                ]);
            }
            "xezim" => {
                cmd.args(["--sv", "sar.sv", "--digital-backend", name, "--digital-bin"])
                    .arg(xezim.as_ref().unwrap());
            }
            _ => unreachable!(),
        }
    });
    // The common override also works without a view or SV declarations.
    {
        let bin = &mock;
        success(
            b.command(&[
                "cosim",
                "--netlist",
                "sar.cir",
                "--veryl",
                "sar.veryl",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "--digital-bin",
            ])
            .arg(bin)
            .env("MOCK_LANGUAGE", "veryl")
            .env("PATH", &empty)
            .output()
            .unwrap(),
        );
        assert!(b.bytes("cosim.zwf") == b.bytes("icarus.zwf"));
        assert_eq!(b.bytes("cosim.events"), b.bytes("icarus.events"));
    }
    let mismatch = b
        .command(&[
            "cosim",
            "--netlist",
            "sar.cir",
            "--config",
            "views.json",
            "--top",
            "sar",
            "--connect",
            "map.json",
            "--veryl",
            "sar.veryl",
            "--digital-backend",
            "celox",
            "--restart",
            "icarus.ckp",
            "--wave-out",
            "bad.zwf",
            "--event-log",
            "bad.events",
        ])
        .env("ZAMS_DIGITAL_BIN", &mock)
        .env("MOCK_LANGUAGE", "veryl")
        .env("MOCK_BAD_DRIVE", "1")
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&mismatch.stderr);
    assert!(
        !mismatch.status.success()
            && error.contains("COSIM-RESTORE-DIVERGED")
            && error.contains("backend"),
        "{error}"
    );
    assert!(!b.0.join("bad.zwf").exists() && !b.0.join("bad.events").exists());
}

#[test]
fn digital_options_validate_before_loading_the_deck() {
    let b = Bench::new();
    let help = success(b.run(&["cosim", "--help"]));
    assert!(help.contains("--digital-backend icarus|xezim|celox|cmd"));
    assert!(help.contains("--digital-bin PATH"));
    for old in ["--sv-backend", "--sv-bin", "--veryl-runner", "--xezim-bin"] {
        assert!(!help.contains(old));
        for args in [
            vec!["cosim", old, "cmd"],
            vec!["cosim", old, "cmd", "--digital-bin", "cmd"],
            vec!["cosim", "--digital-backend", "cmd", old, "cmd"],
            vec!["cosim", "--ie-report", "--connect", "missing", old, "cmd"],
            vec!["mc", "--analysis", "cosim", old, "cmd"],
        ] {
            let out = b.run(&args);
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(2), "{args:?} {err}");
            assert!(err.contains(old), "{args:?} {err}");
        }
    }
    for (source, backend) in [
        ("--veryl", "veryl"),
        ("--sv", "veryl"),
        ("-f", "veryl"),
        ("--veryl", "icarus"),
        ("--veryl", "xezim"),
        ("--veryl", "verilator"),
        ("--veryl", "unknown"),
    ] {
        let out = b.run(&["cosim", source, "missing", "--digital-backend", backend]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && err.contains(backend), "{err}");
        if backend == "veryl" {
            assert_eq!(out.status.code(), Some(3), "{err}");
            assert!(
                err.contains("--digital-backend celox") && err.contains("default for --veryl"),
                "{err}"
            );
        }
        if backend == "verilator" {
            retired::check(&out);
        }
    }
}

#[test]
fn external_runner_precedence_and_missing_diagnostic() {
    let b = Bench::new();
    b.put("sar.veryl", "module sar {}");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"acmi":[{"port":"cmp","node":"cmp"}]}}}"#,
    );
    let args = [
        "cosim",
        "--ie-report",
        "--connect",
        "map.json",
        "--top",
        "sar",
        "--veryl",
        "sar.veryl",
    ];
    // Keep installed sibling runners out of the missing-executable check.
    let bin = b.0.join("bin");
    fs::create_dir(&bin).unwrap();
    let zams = bin.join(zams_cli::env_compat::executable_path("zams"));
    fs::copy(env!("CARGO_BIN_EXE_zams"), &zams).unwrap();
    let mock = &mock_cosim(&b);
    let report = || {
        let mut cmd = Command::new(&zams);
        cmd.current_dir(&b.0)
            .args(args)
            .env("MOCK_LANGUAGE", "veryl")
            .env_remove("ZAMS_DIGITAL_BIN")
            .env_remove("ZAMS_VERYL_RUNNER")
            .env("PATH", &b.0)
            .env("XEZIM_BIN", "bad-xezim");
        cmd
    };
    success(
        report()
            .arg("--digital-bin")
            .arg(mock)
            .env("ZAMS_DIGITAL_BIN", "bad-bin")
            .output()
            .unwrap(),
    );
    success(report().env("ZAMS_DIGITAL_BIN", mock).output().unwrap());
    for key in [
        "ZAMS_VERYL_RUNNER",
        "ZAMS_SV_BIN",
        "ZAMS_SV_BACKEND",
        "ZAMS_COSIM_RUNNER_V3",
    ] {
        let retired = report().env(key, mock).output().unwrap();
        assert_eq!(retired.status.code(), Some(2));
        assert!(String::from_utf8_lossy(&retired.stderr)
            .contains(&format!("unsupported environment variable \"{key}\"")));
    }
    success(
        report()
            .args(["--digital-backend", "cmd", "--digital-bin"])
            .arg(mock)
            .env("MOCK_LANGUAGE", "veryl")
            .output()
            .unwrap(),
    );
    let missing = report()
        .args(["--digital-backend", "cmd"])
        .output()
        .unwrap();
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr).contains("cmd backend requires --digital-bin"));
    let missing = report()
        .args(["--digital-backend", "celox"])
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&missing.stderr);
    assert!(
        !missing.status.success()
            && error.contains("COSIM-RUNNER-MISSING")
            && error.contains("celox-cosim")
            && error.contains("--digital-bin")
            && error.contains("ZAMS_DIGITAL_BIN"),
        "{error}"
    );

    for stale in ["veryl-cosim", "zams-veryl-cosim"] {
        fs::hard_link(mock, b.0.join(zams_cli::env_compat::executable_path(stale))).unwrap();
    }
    let missing = report().output().unwrap();
    let error = String::from_utf8_lossy(&missing.stderr);
    assert!(
        !missing.status.success()
            && error.contains("COSIM-BACKEND-MISSING")
            && error.contains("zams-celox-cosim"),
        "{error}"
    );

    let name = zams_cli::env_compat::executable_path("celox-cosim");
    fs::hard_link(mock, b.0.join(&name)).unwrap();
    success(report().output().unwrap());
    fs::hard_link(mock, bin.join(&name)).unwrap();
    fs::remove_file(b.0.join(&name)).unwrap();
    success(report().output().unwrap());
    fs::rename(
        bin.join(&name),
        bin.join(zams_cli::env_compat::executable_path("zams-celox-cosim")),
    )
    .unwrap();
    success(report().output().unwrap());
    // Even with both companions available, a retired selection cannot be aliased.
    let retired = report()
        .args(["--digital-backend", "veryl"])
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&retired.stderr);
    assert_eq!(retired.status.code(), Some(3), "{error}");
    assert!(
        error.contains("--digital-backend celox") && error.contains("default for --veryl"),
        "{error}"
    );
    success(
        report()
            .args(["--digital-backend", "celox"])
            .env("MOCK_LANGUAGE", "veryl")
            .output()
            .unwrap(),
    );
}

#[cfg(unix)]
#[test]
fn unified_sv_cmd_keeps_the_dpi_wrapper_argv_for_source_and_filelist() {
    let b = Bench::new();
    b.put("sar.cir", include_str!("cosim/sar.cir"));
    b.put("dut.sv", include_str!("cosim/sar.sv"));
    b.put("sources.f", "dut.sv");
    b.put("map.json", include_str!("cosim/map.json"));
    executable::write(
        &b.0.join("wrapper"),
        r#"#!/bin/sh
set -eu
test "$#" = 4
test "$1" = -s
test "$2" = zams_cosim_harness
test "${3##*/}" = dut.sv
test "${4##*/}" = cosim.sv
test -f "${4%/*}/zams_dpi.sv"
test -f "${4%/*}/zams_dpi.cpp"
iverilog -g2012 -o image "$@"
exec vvp -n image
"#,
    )
    .unwrap();
    for source in [["--sv", "dut.sv"], ["-f", "sources.f"]] {
        let out = b
            .command(&[
                "cosim",
                "--netlist",
                "sar.cir",
                "--top",
                "sar",
                "--connect",
                "map.json",
            ])
            .args(source)
            .args([
                "--wave-out",
                &format!("{}.zwf", source[1]),
                "--event-log",
                &format!("{}.events", source[1]),
            ])
            .args(["--digital-backend", "sv-cmd", "--digital-bin", "./wrapper"])
            .env("ZAMS_DIGITAL_BIN", "bad-bin")
            .output()
            .unwrap();
        assert!(success(out).contains("SAR code 101"));
    }
}

#[test]
fn digital_engine_validation_precedes_loading_the_deck() {
    let b = Bench::new();
    assert!(success(b.run(&["cosim", "--help"])).contains("--digital-engine interp|jit|auto"));
    let out = b.run(&["cosim", "--sv", "missing.sv", "--digital-engine", "auto"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr)
        .contains("--digital-engine requires the celox or cmd backend"));
    let retired = b.run(&[
        "cosim",
        "--digital-backend",
        "veryl",
        "--digital-engine",
        "auto",
    ]);
    let error = String::from_utf8_lossy(&retired.stderr);
    assert_eq!(retired.status.code(), Some(3), "{error}");
    assert!(
        error.contains(
            "--digital-backend veryl was removed. Use --digital-backend celox (the default for --veryl)."
        ),
        "{error}"
    );
    for (backend, engine, reason) in [
        ("celox", "native", "interp, jit or auto"),
        ("icarus", "interp", "the celox or cmd backend"),
        ("xezim", "auto", "the celox or cmd backend"),
        ("sv-cmd", "auto", "the celox or cmd backend"),
    ] {
        let out = b.run(&[
            "cosim",
            "--digital-backend",
            backend,
            "--digital-engine",
            engine,
        ]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains(&format!("--digital-engine requires {reason}")),
            "{err}"
        );
    }
}

#[cfg(unix)]
#[test]
fn digital_engine_reaches_interface_and_event_only_when_explicit() {
    let b = resettable_sar();
    let mock = mock_cosim(&b);
    // Check each invocation and remove the optional pair before calling
    // the original V1 peer, which rejects all unknown arguments.
    executable::write(
        &b.0.join("runner"),
        r#"#!/bin/sh
set -eu
mode=$1
if [ "$mode" = --protocol ]; then exec "$MOCK" "$@"; fi
engine=
value=no
for arg do
    shift
    if [ "$value" = yes ]; then
        engine=$arg
        value=no
    elif [ "$arg" = --engine ]; then
        test -z "$engine"
        value=yes
    else
        set -- "$@" "$arg"
    fi
done
test "$value" = no
test "$engine" = "$EXPECTED"
echo "$mode $engine" >> "$LOG"
exec "$MOCK" "$@"
"#,
    )
    .unwrap();
    for (backend, engine) in [
        ("auto", ""),
        ("auto", "interp"),
        ("celox", "jit"),
        ("cmd", "auto"),
    ] {
        let mut cmd = b.command(&[
            "cosim",
            "--netlist",
            "sar.cir",
            "--top",
            "sar",
            "--connect",
            "map.json",
            "--veryl",
            "sar.veryl",
            "--digital-backend",
            backend,
            "--digital-bin",
            "./runner",
            "--wave-out",
            &format!("sar-{engine}.zwf"),
            "--event-log",
            &format!("sar-{engine}.events"),
        ]);
        if !engine.is_empty() {
            cmd.args(["--digital-engine", engine]);
        }
        cmd.env("MOCK_LANGUAGE", "veryl");
        b.put("argv", "");
        success(
            cmd.env("EXPECTED", engine)
                .env("MOCK", &mock)
                .env("LOG", b.0.join("argv"))
                .output()
                .unwrap(),
        );
        assert_eq!(
            b.bytes("argv"),
            format!("--emit-ports {engine}\n-s {engine}\n").as_bytes()
        );
    }
}

#[cfg(unix)]
const HANDSHAKE: &str = r#"
for file do :; done
offer=$(grep -o 'ZAMS_COSIM_RUNNER_V4 07 [^"]*' "$file")
echo "$offer"
read -r digest
test "$digest" = "$(printf %s "$offer"|sha256sum|cut -d' ' -f1)" || exit 1
echo "ZAMS_COSIM_RUNNER_V4 $digest"
"#;
#[cfg(unix)]
fn handshaking_peer(script: &str) -> String {
    script.replacen('\n', &format!("\n{HANDSHAKE}\n"), 1)
}

#[test]
fn unloaded_switch_control_resolves_the_initial_high_ramp() {
    let b = Bench::new();
    b.put(
        "sh.sp",
        "Sample and hold
Vdd vdd 0 1.8
Vin in 0 sin(0.9 0.5 50meg)
Ss out in smp 0 ts
.model ts sw(ron=100 roff=1e13 vt=0.9 vh=0.05)
Ch out 0 1p
.tran 50p 20n
.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(output reg smp); initial smp = 1; endmodule",
    );
    for (r, tr) in [(20, 0.5), (50, 5.), (50, 10.)] {
        b.put("map.json", &format!(
            r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd","rhi":{r},"rlo":{r},"tr_ps":{tr}}},
"ports":{{"d2a":[{{"port":"smp","node":"smp"}}]}}}}}}"#
        ));
        let out = b.recording(
            "sh.sp",
            "dut",
            "sh",
            &["--digital-backend", "icarus", "--probe", "v(out)"],
        );
        let v = out
            .lines()
            .find_map(|s| s.strip_prefix("v(out) = "))
            .unwrap()
            .parse::<f64>()
            .unwrap();
        // After one period, the closed 100 ohm switch and 1 pF capacitor
        // lag the sine by atan(wRC).
        let wrc = std::f64::consts::TAU * 50e6 * 100. * 1e-12;
        assert!(
            (v - (0.9 - 0.5 * wrc / (1. + wrc * wrc))).abs() < 1e-4,
            "{out}"
        );
        let pad = column(&mut b.wave("sh.zwf"), "v(smp)");
        assert_eq!(pad[0], 0.);
        assert!(pad.iter().any(|&v| v > 0.1 && v < 1.7));
        assert!((pad.last().unwrap() - 1.8).abs() < 1e-10);
    }
}

#[test]
fn replayed_filter_crossing_precedes_the_digital_drive_response() {
    let b = Bench::new();
    let circuit = "LC filter
Vdd vdd 0 1
Vs a 0 pulse(0 1 1u 10n 10n 200u 400u)
R1 a m 30
L1 m b 10u
C1 b 0 0.3n
Rck ck 0 1k
.tran 10n 4u
";
    let map = r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
"d2a":[{"port":"ck","node":"ck"}],"a2d":[{"port":"s","node":"b"}]}}}"#;
    let run = |t| {
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1fs
module dut(output reg ck, input wire s);
    initial begin ck = 0; #{t} ck = 1; end
endmodule"
            ),
        );
        b.recording(
            "filter.sp",
            "dut",
            "filter",
            &["--digital-backend", "icarus"],
        );
        edges(&b.bytes("filter.events"), "s")
    };
    b.put("filter.sp", &format!("{circuit}.end"));
    b.put("map.json", map);
    for t in [1075200, 1075220, 1075240] {
        let changes = run(t);
        assert_eq!(changes.len(), 1, "{changes:?}");
        assert_eq!(changes[0].1, 1);
        assert!((changes[0].0 - 1_075_100.).abs() < 200., "{changes:?}");
        assert_eq!(column(&mut b.wave("filter.zwf"), "d(s)").last(), Some(&1.));
    }
    // Now subtract the clock voltage from the observation. The shortened
    // step recovers the rising edge, then the clock immediately undoes it.
    b.put("filter.sp", &format!("{circuit}E1 obs b ck 0 -1\n.end"));
    b.put("map.json", &map.replace("\"b\"", "\"obs\""));
    assert_eq!(&run(1075220)[..2], &[(1_075_220., 1), (1_075_220., 0)]);
}

#[test]
fn coincident_real_crossing_reaches_the_settled_clock_row_and_exports() {
    let b = Bench::new();
    b.put(
        "a.sp",
        "Sine\nVs in 0 sin(0.5 0.4 1g)\nR1 out 0 1k\n.tran 1p 2n\n.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(output reg ck, input real vi);
    initial begin ck = 0; forever #500 ck = ~ck; end
endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":1.0},"ports":{
"a2d_real":[{"port":"vi","node":"in","delta_abs":0.1}],
"d2a":[{"port":"ck","node":"out"}]}}}"#,
    );
    b.recording(
        "a.sp",
        "dut",
        "a",
        &[
            "--digital-backend",
            "icarus",
            "--min-pulse-ps",
            "10",
            "-o",
            "live.vcd",
            "-o",
            "live.fst",
        ],
    );
    let mut wave = b.wave("a.zwf");
    let times = column(&mut wave, "time_s");
    let i = times.iter().rposition(|&t| t == 1500. * 1e-12).unwrap();
    assert_eq!(times[i - 1], times[i]);
    assert_eq!(&column(&mut wave, "d(ck)")[i - 1..=i], &[0., 1.]);
    assert_eq!(&column(&mut wave, "r(vi)")[i - 1..=i], &[0.6, 0.5]);
    for ext in ["vcd", "fst"] {
        let export = format!("export.{ext}");
        success(b.run(&[
            "wave", "export", "a.zwf", "--format", ext, "--events", "a.events", "--out", &export,
        ]));
        assert_eq!(b.bytes(&format!("live.{ext}")), b.bytes(&export));
    }
    // Looking across the boundary must not commit an extra analog step.
    for (name, file, restore) in [
        ("saved", "first.ckpt", &[][..]),
        ("resumed", "again.ckpt", &["--restart", "first.ckpt"]),
    ] {
        let flags = [
            "--digital-backend",
            "icarus",
            "--save-at",
            "1500ps",
            "--save-state",
            file,
        ];
        b.recording("a.sp", "dut", name, &[&flags[..], restore].concat());
        for ext in ["events", "zwf"] {
            assert_eq!(
                b.bytes(&format!("{name}.{ext}")),
                b.bytes(&format!("a.{ext}"))
            );
        }
    }
    assert!(b.bytes("first.ckpt") == b.bytes("again.ckpt"));
}

#[test]
fn issue_965_ramp_end_at_a_source_breakpoint_keeps_the_midpoint() {
    let b = Bench::new();
    for (edge, rise, step) in [(1674, 1, "10p"), (1674, 1, "0.1p"), (1000, 50, "10p")] {
        let end = edge + rise;
        b.put(
            "dut.sp",
            &format!(
                "Coincident breakpoints
Vdd vdd 0 1
Vd d 0 pwl(0 0 {end}p 0 {}p 1)
Rd d 0 1k
Rq q 0 1k
.tran 10p 3n
.meas tran t50 when v(q)=0.4761904762 rise=1
.end",
                end + 2
            ),
        );
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1fs
module dut(output reg q); initial begin q=0; #{edge} q=1; end endmodule"
            ),
        );
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd","tr_ps":{rise}}},
"ports":{{"d2a":[{{"port":"q","node":"q"}}]}}}}}}"#
            ),
        );
        let out = success(b.cosim_top(
            "dut.sp",
            "dut",
            &[
                "--digital-backend",
                "icarus",
                "--no-wave",
                "--max-step",
                step,
                "--probe",
                "t50",
            ],
        ));
        let t50 = out
            .lines()
            .find_map(|s| s.strip_prefix("t50 = "))
            .unwrap()
            .parse::<f64>()
            .unwrap();
        assert!(
            (t50 * 1e12 - f64::from(edge) - f64::from(rise) / 2.).abs() < 1e-6,
            "{out}"
        );
    }
}

#[test]
fn issue_1691_reactive_output_does_not_repeat_a_fractional_rc_crossing() {
    let b = Bench::new();
    let clock = "monotone clock edges
Vc ck 0 pulse(0 1 100n 10n 10n 90n 200n)
R1 ck a 1k
C1 a 0 10p
Vd d 0 1
Rq q 0 10k
.tran 2n 1.05u
.end";
    let fast = clock
        .replace("100n 10n 10n 90n 200n", "1n 100p 100p 900p 2n")
        .replace("0 10p", "0 100f")
        .replace("2n 1.05u", "20p 10.5n");
    for (input, trigger, port, edges) in [
        (
            "hi",
            "posedge (hi === 1'b1)",
            r#""a2d":[{"port":"hi","node":"a","x_policy":"x"}]"#,
            5,
        ),
        (
            "real v",
            "posedge (v >= 0.6)",
            r#""a2d_real":[{"port":"v","node":"a","levels":[0.4,0.6]}]"#,
            5,
        ),
        (
            "real v",
            "v",
            r#""a2d_real":[{"port":"v","node":"a","slope":3e7}]"#,
            10,
        ),
        (
            "hi",
            "hi",
            r#""a2d":[{"port":"hi","node":"d","vdd":"a","min_span_v":0.6}]"#,
            10,
        ),
    ] {
        b.put("map.json", &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":1.0,"low_ratio":0.4,"high_ratio":0.6}},
        "ports":{{{port},"d2a":[{{"port":"q","node":"q"}}]}}}}}}"#));
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1fs
module sar(input {input}, output reg q);
  initial q = 0;
  always @({trigger}) if ($realtime > 0) q <= ~q;
endmodule"
            ),
        );
        let euler = clock.replace(".tran", ".option method=be\n.tran");
        let mut cases = vec![(clock, "1ps")];
        if trigger.starts_with("posedge") {
            cases.push((fast.as_str(), "10fs"));
        } else if trigger == "v" {
            cases.push((euler.as_str(), "1ps"));
        }
        for (deck, tick) in cases {
            b.put("dut.sp", deck);
            b.compare_recordings(
                &["--sv", "dut.sv", "--digital-backend", "icarus"],
                &["--tick", tick],
                &["4", "8"],
            );
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            let changes = log.lines().filter(|l| l.contains("\td2a\tq\t")).count();
            assert_eq!(changes, 1 + edges, "{port} {tick}\n{log}");
        }
    }
}

#[test]
fn issue_1691_isolated_drive_does_not_repeat_a_zero_slope_crossing() {
    isolated_slope_crossing(0., 1., "102p");
    // At this bias the TR-BDF2 charge projection rounds the pad voltage
    // by one ulp, enough to perturb the nearly cancelled RC current.
    isolated_slope_crossing(0., 1.7, "181p");
}

#[test]
fn issue_1691_isolated_drive_does_not_repeat_a_low_slope_crossing() {
    isolated_slope_crossing(-1e4, 1., "102p");
}

fn isolated_slope_crossing(slope: f64, peak: f64, step: &str) {
    let b = Bench::new();
    b.put(
        "map.json",
        &format!(
            r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":1.0}},
            "ports":{{"a2d_real":[{{"port":"v","node":"a","slope":{slope}}}],
                      "d2a":[{{"port":"q","node":"q"}}]}}}}}}"#
        ),
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module sar(input real v, output reg q);
  initial q = 0;
  always @(v) if ($realtime > 0) q <= 1;
endmodule",
    );
    // On the falling ramp, with u measured in 10 ns from the corner,
    // dv/dt = peak * 1e8 ((2 - exp(-1)) exp(-u) - 1). The load on q
    // forces a replay at the next tick without changing this solution.
    let expected_ps = 10_000. * (1. + ((2. - (-1_f64).exp()) / (1. + slope / (peak * 1e8))).ln());
    // Allow for the first-order Euler error on the 10 ns time constant.
    for (method, tolerance_ps) in [("trbdf2", 0.25), ("be", 60.)] {
        b.put(
            "dut.sp",
            &format!(
                "isolated slope replay
Vc ck 0 pwl(0 0 10n {peak} 20n 0)
R1 ck a 1k
C1 a 0 10p
Rq q 0 1k
.option method={method}
.tran {step} 20n
.end"
            ),
        );
        b.compare_recordings(
            &["--sv", "dut.sv", "--digital-backend", "icarus"],
            &["--tick", "10fs"],
            &["4", "8"],
        );
        let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
        let ticks = |port: &str| {
            log.lines()
                .filter_map(|line| line.split_once(port))
                .map(|(stamp, _)| event_time_ps(stamp))
                .filter(|&t| t > 0.)
                .collect::<Vec<_>>()
        };
        let sensed = ticks("\ta2d_real\tv\t");
        assert_eq!(sensed.len(), 1, "{method} {slope} {step}\n{log}");
        assert!(
            (sensed[0] * 0.01 - expected_ps).abs() < tolerance_ps,
            "{method} {slope} {step}\n{log}"
        );
        assert_eq!(ticks("\td2a\tq\t"), [sensed[0].ceil()], "{log}");
    }
}

#[test]
fn issue_1691_coupled_slope_reverses_at_the_returned_drive() {
    let b = Bench::new();
    for (initial, target, slope) in [(1, 0, "3e7"), (0, 1, "-3e7")] {
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":1.0}},
            "ports":{{"a2d_real":[{{"port":"v","node":"a","slope":{slope}}}],
                      "d2a":[{{"port":"q","node":"q","rhi":50,"rlo":50}}]}}}}}}"#
            ),
        );
        // Let the initial drive settle before responding to the clock.
        b.put(
            "dut.sv",
            &format!(
                "`timescale 1ps/1fs
module sar(input real v, output reg q);
  initial q = {initial};
  always @(v) if ($realtime > 100000) q <= {target};
endmodule"
            ),
        );
        for method in ["trbdf2", "be"] {
            b.put(
                "dut.sp",
                &format!(
                    "coupled slope feedback
Vc ck 0 pulse({target} {initial} 100n 10n 10n 90n 200n)
R1 ck a 1k
C1 a 0 10p
Rq q a 1k
.option method={method}
.tran 2n 180n
.end"
                ),
            );
            b.compare_recordings(
                &["--sv", "dut.sv", "--digital-backend", "icarus"],
                &["--tick", "1ps"],
                &["4", "8"],
            );
            let log = String::from_utf8(b.bytes("cosim.events")).unwrap();
            let times = |port: &str| {
                log.lines()
                    .filter(|line| line.contains(port))
                    .map(|line| event_time_ps(line.split_once('\t').unwrap().0))
                    .filter(|&t| t >= 100_000.)
                    .collect::<Vec<_>>()
            };
            let sensed = times("\ta2d_real\tv\t");
            let drives = times("\td2a\tq\t");
            assert_eq!(drives.len(), 1, "{method} {slope}\n{log}");
            assert_eq!(sensed.len(), 2, "{method} {slope}\n{log}");
            // During the ramp |dv/dt| = 1e8 k (1 - exp(-t/tau)),
            // k = 1050/2050 and tau = 10 ns k. Allow 0.1 ns for the
            // first-order Euler fit, but the reversal must be immediate.
            let k = 1050.0_f64 / 2050.;
            let crossing = 100_000. - 10_000. * k * (1. - 0.3 / k).ln();
            assert!((sensed[0] - crossing).abs() < 100., "{log}");
            assert_eq!(drives[0], sensed[0].ceil(), "{log}");
            assert!((sensed[1] - drives[0]).abs() < 1e-9, "{log}");
        }
    }
}

#[test]
fn issue_969_feedback_preserves_x_band_and_supply_lockout_crossings() {
    let b = Bench::new();
    let ramp = "Vdd vdd 0 1\nVd d 0 pwl(0 0 1.1n 1 2.2n 0)";
    let rc = "Vdd vdd 0 1\nVs s 0 pulse(0 1 0.1n 10p 10p 5n 10n)\nR1 s d 1k\nC1 d 0 1p";
    let span = "Vdd vdd 0 pwl(0 1 1.1n 0 2.2n 1)\nVd d 0 1";
    for (stimulus, policy, expected, final_q) in [
        (
            ramp,
            r#""x_policy":"x""#,
            "0@0 x@330 1@770 x@1430 0@1870",
            0.,
        ),
        (
            rc,
            r#""x_policy":"x""#,
            "0@0 x@461 1@1308 x@5464 0@6312",
            0.,
        ),
        (span, r#""min_span_v":0.7"#, "1@0 x@330 1@1870", 1. / 1.05),
    ] {
        b.put(
            "dut.sp",
            &format!("X receiver\n{stimulus}\nRq q 0 1k\n.tran 10p 8n\n.end"),
        );
        b.put("map.json", &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd","tr_ps":1,"low_ratio":0.3,"high_ratio":0.7}},
"ports":{{"a2d":[{{"port":"d","node":"d",{policy}}}],"d2a":[{{"port":"q","node":"q"}}]}}}}}}"#));
        for delay in ["", "#1", "#13"] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1fs
module dut(input d, output q); assign {delay} q = d; endmodule"
                ),
            );
            let out = b.recording(
                "dut.sp",
                "dut",
                "rx",
                &["--digital-backend", "icarus", "--probe", "v(q)"],
            );
            let q = out
                .lines()
                .find_map(|s| s.strip_prefix("v(q) = "))
                .unwrap()
                .parse::<f64>()
                .unwrap();
            assert!((q - final_q).abs() < 1e-9, "{out}");
            let events = String::from_utf8(b.bytes("rx.events")).unwrap();
            let trace = events
                .lines()
                .filter_map(|line| {
                    let (t, value) = line.split_once("\ta2d\td\t")?;
                    Some(format!("{value}@{}", t.split_once('.')?.0))
                })
                .collect::<Vec<_>>()
                .join(" ");
            assert_eq!(trace, expected, "{stimulus}, delay={delay}\n{events}");
        }
    }
    // At 660 ps d reaches 0.3 V. The zero-rise-time response pulls it
    // above 0.7 V through the divider, so both deliveries are real.
    b.put(
        "dut.sp",
        "Pad feedback\nVdd vdd 0 1\nVd s 0 pwl(0 0 1.1n 1)\nR1 s d 550\nR2 d q 500\n.tran 10p 3n\n.end",
    );
    b.put(
        "dut.sv",
        "module dut(input d, output q); assign q = (d !== 1'b0); endmodule",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd","tr_ps":0,"low_ratio":0.3,"high_ratio":0.7},
"ports":{"a2d":[{"port":"d","node":"d","x_policy":"x"}],"d2a":[{"port":"q","node":"q"}]}}}"#);
    b.recording("dut.sp", "dut", "jump", &["--digital-backend", "icarus"]);
    let log = String::from_utf8(b.bytes("jump.events")).unwrap();
    let edges: Vec<_> = log
        .lines()
        .filter_map(|line| line.strip_prefix("660.0000000000000000\ta2d\td\t"))
        .collect();
    assert_eq!(edges, ["x", "1"], "{log}");
}

#[cfg(unix)]
#[test]
fn interrupted_crossing_exports_only_the_recorded_prefix() {
    let b = Bench::new();
    inverter(&b);
    // Stop after receiving the comparator edge, before settling tick 2.
    executable::write(
        &b.0.join("peer"),
        &handshaking_peer(
            r#"#!/bin/sh
for t in 0 1 2; do
    echo "ZAMS_COSIM $t"
    read -r senses
    if [ "$senses" = 011 ]; then exit 0; fi
    echo "ZAMS_COSIM $t 0"
    read -r deadline
done
"#,
        ),
    )
    .unwrap();
    for options in [
        &["-o", "pins.vcd", "-o", "pins.fst"][..],
        &["--min-pulse-ps", "50"],
    ] {
        let report = ["-o", "run.json"];
        success(b.cosim(
            "inverter.cir",
            &["--digital-backend", "icarus", "-o", "run.json"],
        ));
        let peer = ["--digital-backend", "sv-cmd", "--digital-bin", "./peer"];
        let out = b.cosim("inverter.cir", &[&peer[..], &report, options].concat());
        assert_eq!(out.status.code(), Some(4), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("SV stopped before exchange at 2 ps"));
        let doc = json::parse(std::str::from_utf8(&b.bytes("run.json")).unwrap());
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["exit_code"].number(), 4.);
        let files = doc["artifacts"].array();
        assert_eq!(files.len(), if options.len() == 4 { 4 } else { 2 });
        for file in files {
            assert!(matches!(file["complete"], json::Json::False));
            assert!(file["bytes"].number() > 0.);
        }
    }
    let trace = String::from_utf8(b.bytes("pins.vcd")).unwrap();
    assert_eq!(trace.lines().rfind(|s| s.starts_with('#')), Some("#1000"));
    // Offline export must still flag an unmatched event in a supplied log.
    let offline = b.run(&[
        "wave",
        "export",
        "cosim.zwf",
        "--format",
        "vcd",
        "--events",
        "cosim.events",
    ]);
    assert!(!offline.status.success());
    assert!(String::from_utf8_lossy(&offline.stderr).contains("boundary event after"));
}

#[test]
fn issue_1434_algebraic_peak_between_steps_is_measured_on_the_print_grid() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule sar(output reg q); initial begin q=0; #1000 q=1; end endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    // The decimal stop also rounds up to the last digital tick.
    b.put(
        "dut.sp",
        "Algebraic peak
Vdd vdd 0 1
Rq q 0 1meg
V1 a 0 PWL(0 0 1u 1)
B1 y 0 V=10*exp(-((v(a)-0.251)/0.001)^2)
R1 y 0 1k
.tran 1n 9.999999999999997e-7 0 100n
.meas tran pk max v(y)
.meas tran sample find v(y) at=251n
.meas tran offgrid find v(y) at=251.5n
.meas tran prior find v(q) at=0.55n
.end",
    );
    let out = b.compare_recordings(&["dut.sv", "--digital-backend", "icarus"], &[], &["4", "8"]);
    for (name, expected) in [
        ("pk", 10.),
        ("sample", 10.),
        ("offgrid", 10. * (-0.25_f64).exp()),
        ("prior", 0.),
    ] {
        assert!(
            (boundary::scalar(&out, name) - expected).abs() < 1e-8,
            "{out}"
        );
    }
}

#[test]
fn cosim_measures_resistor_and_mos_currents_on_committed_steps() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module sar(input a, output y); assign y=a; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":4,"structure":{"ports":{"a2d":[{"port":"a","node":"g"}],"d2a":[]}}}"#,
    );
    b.put(
        "dut.sp",
        "device measurements
Vdd vdd 0 1
Vg g 0 PWL(0 0 1n 1 2n 0)
R1 g 0 1k
.model n nmos(level=1 vto=.4 kp=100u)
M1 vdd g 0 0 n w=2u l=1u
.tran 100p 3n
.meas tran peak max @m1[id]
.meas tran ir max i(R1)
.end",
    );
    let report = json::parse(&success(b.cosim("dut.sp", &["--no-wave", "--json"])));
    let results = &report["runs"].array()[0]["results"];
    assert!(
        (results["peak"].number() - 36e-6).abs() < 2e-12,
        "{report:?}"
    );
    assert!((results["ir"].number() - 1e-3).abs() < 1e-15, "{report:?}");
}
