//! CLI regressions from the v0.15.2 analysis and CoSim dogfood runs.
#![forbid(unsafe_code)]
#[cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;
#[path = "../cosim/retired.rs"]
mod retired;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("zams-dogfood"));
        case.write("dut.sp", deck);
        case
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn success(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn wave_fft_checks_selected_intervals_against_sample_rate() {
    let case = Case::new("ramp\nV1 x 0 PWL(0 0 4n 4)\nR1 x 0 1k\n.tran 1n 2.1n\n.end\n");
    case.success(&[
        "sim",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(x)",
        "--wave-out",
        "trace.zwf",
    ]);
    let args = [
        "wave",
        "fft",
        "trace.zwf",
        "--probe",
        "v(x)",
        "--sample-rate",
    ];
    for (rate, window) in [("1g", &[][..]), ("2g", &["--end", "1n"][..])] {
        let out = case.run(&[&args[..], &[rate], window].concat());
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            err.contains("uniform") && err.contains("--sample-rate"),
            "{err}"
        );
    }
    case.success(&[&args[..], &["1g", "--end", "1n"]].concat());
}

#[test]
fn wave_fft_accepts_uniform_steps_far_from_time_zero() {
    // Write only the selected .tran window, skipping 99 million warm-up steps.
    let case = Case::new("");
    let write = |shortening: f64| {
        let file = fs::File::create(case.0.join("trace.zwf")).unwrap();
        let mut trace =
            zams_cli::zwf::Writer::new(file, &["time_s".into(), "v(x)".into()]).unwrap();
        for i in 0..256 {
            let step = f64::from(i) - if i == 255 { shortening } else { 0. };
            trace.row(&[9.9e-3 + step * 1e-10, f64::from(i)]).unwrap();
        }
        trace.finish().unwrap();
    };
    let args = [
        "wave",
        "fft",
        "trace.zwf",
        "--probe",
        "v(x)",
        "--sample-rate",
        "10g",
    ];
    write(0.);
    assert_eq!(case.success(&args).matches("frequency_hz").count(), 129);
    write(1e-6);
    let out = case.run(&args);
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("uniform"),
        "{out:?}"
    );
}

// Interpolate the analytic transfer function over the two refined samples
// bracketing the crossing. The first coordinate crosses zero (dB or degrees).
fn loop_crossing(hz: [f64; 2], response: impl Fn(f64) -> (f64, f64)) -> (f64, f64) {
    let [(a, x), (b, y)] = hz.map(|f| response(std::f64::consts::TAU * f));
    assert!(a * b < 0.);
    let u = a / (a - b);
    (hz[0] * (hz[1] / hz[0]).powf(u), x + u * (y - x))
}

#[test]
fn stb_ac_coupled_margin_is_independent_of_sweep_start() {
    // Three buffered high-pass stages and a 5 ns output pole. The phase
    // can unwrap to -438 degrees at the falling unity crossing.
    // The crossing lies between the midpoint and third quarter of the
    // 10^8.18 to 10^8.20 Hz interval on both sweeps.
    let lo = 10_f64.powf(8.18);
    let hi = 10_f64.powf(8.20);
    let mid = lo.midpoint(hi);
    let (unity, margin) = loop_crossing([mid, mid.midpoint(hi)], |w| {
        let x = 1. / (w * 1.5e-6);
        let y = w * 5e-9;
        let gain = 5. / (1. + x * x).powf(1.5) / y.hypot(1.);
        (
            20. * gain.log10(),
            180. + (3. * x.atan() - y.atan()).to_degrees(),
        )
    });
    for start in ["100k", "1meg"] {
        let case = Case::new(&format!(
            "AC coupled loop
Rp p 0 1k
Rn n 0 1k
E0 a0 0 n 0 1
C0 a0 b0 1500p
R0 b0 0 1k
E1 a1 0 b0 0 1
C1 a1 b1 1500p
R1 b1 0 1k
E2 a2 0 b1 0 1
C2 a2 b2 1500p
R2 b2 0 1k
Gforward p 0 b2 0 10m
Cp p 0 10p
Vprobe p n 0
.stb Vprobe dec 50 {start} 1g
.end\n"
        ));
        let csv = case.success(&["stb", "--netlist", "dut.sp"]);
        let crossing = csv
            .lines()
            .rev()
            .find(|line| line.split(',').nth(5).is_some_and(|s| !s.is_empty()))
            .unwrap();
        let fields: Vec<_> = crossing.split(',').collect();
        let hz: f64 = fields[5].parse().unwrap();
        let pm: f64 = fields[6].parse().unwrap();
        assert!(
            (hz - unity).abs() < 1. && (pm - margin).abs() < 1e-5,
            "{crossing}"
        );
    }
}

#[test]
fn stb_five_pole_lag_fails_mc_phase_margin_spec() {
    // Five buffered 1 MHz poles with K=1000 accumulate 377 degrees of lag.
    let deck = "loop
Rp p 0 1k
Rn n 0 1k
E0 a0 0 0 n 1000
R1 a0 b1 1k
C1 b1 0 159.155p
E1 a1 0 b1 0 1
R2 a1 b2 1k
C2 b2 0 159.155p
E2 a2 0 b2 0 1
R3 a2 b3 1k
C3 b3 0 159.155p
E3 a3 0 b3 0 1
R4 a3 b4 1k
C4 b4 0 159.155p
E4 a4 0 b4 0 1
R5 a4 b5 1k
C5 b5 0 159.155p
E5 a5 0 b5 0 1
Rout a5 p 1m
Vprobe p n 0
.stb Vprobe dec 40 1k 1g
.end\n";
    let case = Case::new(deck);
    let csv = case.success(&["stb", "--netlist", "dut.sp"]);
    let metric = |i: usize| {
        csv.lines()
            .skip(1)
            .find_map(|line| line.split(',').nth(i)?.parse::<f64>().ok())
            .unwrap()
    };
    // The 1 milliohm output drives two parallel 1 kilohm loads. Each
    // buffered pole contributes -atan(wRC) and a factor 1/|1+jwRC|.
    let response = |w: f64| {
        let x = w * 159.155e-9;
        let gain = 1000. / (1. + 2e-6) / x.hypot(1.).powi(5);
        (20. * gain.log10(), 180. - 5. * x.atan().to_degrees())
    };
    // Quarter samples bracket -180 degrees. The unity interval is
    // bisected once more, so its bracket spans the third to fourth eighth.
    let bracket = |start: f64, parts: f64| {
        let lo = 10_f64.powf(start);
        let mid = lo.midpoint(10_f64.powf(start + 1. / 40.));
        [mid - (mid - lo) / parts, mid]
    };
    let (phase_hz, gm) = loop_crossing(bracket(5.85, 2.), |w| {
        let (db, phase) = response(w);
        (phase, -db)
    });
    let (unity_hz, pm) = loop_crossing(bracket(6.575, 4.), response);
    assert!((metric(7) - phase_hz).abs() < 1.);
    assert!((metric(8) - gm).abs() < 1e-5);
    assert!((metric(5) - unity_hz).abs() < 1.);
    assert!((metric(6) - pm).abs() < 1e-5);
    let out = case.run(&[
        "mc",
        "--analysis",
        "stb",
        "--netlist",
        "dut.sp",
        "--runs",
        "2",
        "--spec",
        "phase_margin_deg > 45",
        "--min-yield",
        "90",
    ]);
    assert_eq!(out.status.code(), Some(1), "{out:?}");
    let summary = String::from_utf8(out.stdout).unwrap();
    let mean: f64 = summary
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(mean, metric(6));
    assert!(String::from_utf8_lossy(&out.stderr).contains("yield below"));

    // Force the sensitivity solver and start after the -180 degree crossing.
    let late = deck
        .replace("0 n 1000", "0 n {agauss(1000,1,1)}")
        .replace("40 1k", "40 2meg");
    case.write("late.sp", &late);
    let csv = case.success(&["mismatch", "stb", "--netlist", "late.sp"]);
    let pm = csv
        .lines()
        .find(|line| line.contains("phase_margin_deg"))
        .unwrap();
    let nominal: f64 = pm.split(',').nth(1).unwrap().parse().unwrap();
    assert!((nominal + 197.26066).abs() < 1e-4, "{pm}");
}

#[test]
fn direct_cli_sweep_trace_mismatch_is_a_deck_error() {
    let case = Case::new(
        "sweep\n.step param drive list 1 2\nV1 x 0 {drive}\nR1 x 0 1k\n.tran 1n 2n\n.end\n",
    );
    for name in ["out.fst", "out.vcd"] {
        let out = case.run(&["dut.sp", "-o", name]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("one transient trace"));
        assert!(!case.0.join(name).exists());
    }
}

#[test]
fn mc_hb_samples_dc_offset_without_removing_sin() {
    check_mc_hb_tone("DC 0 SIN(0 1 1meg)");
}

#[test]
fn mc_hb_samples_bare_sin_offset_without_removing_tone() {
    check_mc_hb_tone("SIN(0 1 1meg)");
}

fn check_mc_hb_tone(source: &str) {
    let case = Case::new(&format!(
        "tone\nV1 x 0 {source}\nR1 x 0 1k\n.hb 1meg 3\n.end\n"
    ));
    for mean in ["0", "0.25"] {
        let csv = case.success(&[
            "mc",
            "--analysis",
            "hb",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(x)",
            "--harmonic",
            "0,1",
            "--source",
            "V1",
            "--mean",
            mean,
            "--sigma",
            "0",
            "--runs",
            "2",
        ]);
        assert_eq!(csv.lines().count(), 3);
        for row in csv.lines().skip(1) {
            let f: Vec<_> = row.split(',').collect();
            assert_eq!(f[2], "ok");
            assert!(
                (f[3].parse::<f64>().unwrap() - mean.parse::<f64>().unwrap()).abs() < 1e-12,
                "{row}"
            );
            assert!((f[8].parse::<f64>().unwrap() - 0.5).abs() < 1e-12, "{row}");
        }
    }
}

#[test]
fn noise_raw_uses_reference_source_units() {
    for (source, unit) in [
        ("I1 0 x", "current-density"),
        ("V1 in 0", "voltage-density"),
    ] {
        let case = Case::new(&format!(
            "noise\n{source} DC 0 AC 1\nR1 x 0 1k\nR2 in x 1k\n.noise v(x) {} dec 2 1k 10k\n.end\n",
            &source[..2]
        ));
        for extra in [&[][..], &["--top-k", "1"]] {
            case.success(
                &[
                    &[
                        "noise",
                        "--netlist",
                        "dut.sp",
                        "--raw-out",
                        "noise.raw",
                        "--raw-ascii",
                    ][..],
                    extra,
                ]
                .concat(),
            );
            let raw = fs::read_to_string(case.0.join("noise.raw")).unwrap();
            assert!(
                raw.contains("\tonoise_spectrum\tvoltage-density\n"),
                "{raw}"
            );
            assert!(
                raw.contains(&format!("\tinoise_spectrum\t{unit}\n")),
                "{raw}"
            );
        }
    }
}

#[test]
fn mc_raw_keeps_measurements_distinct_from_voltage_probes() {
    let case = Case::new("ramp\nV1 rise 0 PWL(0 0 2n 1)\nR1 rise 0 1k\n.tran 1n 2n\n.meas tran rise when v(rise)=0.5\n.end\n");
    case.success(&[
        "mc",
        "--analysis",
        "tran",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(rise)",
        "--runs",
        "2",
        "--raw-out",
        "mc.raw",
        "--raw-ascii",
    ]);
    let raw = fs::read_to_string(case.0.join("mc.raw")).unwrap();
    assert_eq!(
        raw.matches("\t0\tv(rise)\tvoltage\n\t1\trise\tnotype\n")
            .count(),
        2,
        "{raw}"
    );
}

#[cfg(unix)]
#[test]
fn cosim_auto_connect_runner_scalars_and_vectors() {
    check_runner_ports("a", "y");
}

#[cfg(unix)]
#[test]
fn cosim_auto_connect_runner_single_bit_vectors() {
    check_runner_ports("a_0", "y[0]");
}

#[cfg(unix)]
fn check_runner_ports(a: &str, y: &str) {
    let case = Case::new(&format!("pins\nVdd vdd 0 1\nVa {a} 0 1\nRy {y} 0 1k\nR0 data_0 0 1k\nR1 data_1 0 1k\n.tran 1p 4p\n.end\n"));
    case.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"auto_connect":true,"settings":{"vdd":"vdd"}}}"#,
    );
    case.write(
        "dut.sv",
        "module dut(input logic a, output logic y, output logic [1:0] data); endmodule",
    );
    case.write(
        "dut.veryl",
        "module dut (a: input logic, y: output logic, data: output logic<2>,) {}",
    );
    // Match Celox's --emit-ports output without requiring optional binaries.
    let runner = case.0.join("runner");
    executable::write(
        &runner,
        r#"#!/bin/sh
test "$1" = --emit-ports || exit 1
echo 'module dut(input [0:0] a, output [0:0] y, output [1:0] data); endmodule'
"#,
    )
    .unwrap();
    for (backend, flag, source) in [
        ("celox", "--sv", "dut.sv"),
        ("auto", "--veryl", "dut.veryl"),
    ] {
        let report = case.success(&[
            "cosim",
            "--ie-report",
            "--json",
            "--connect",
            "map.json",
            "--netlist",
            "dut.sp",
            "--top",
            "dut",
            "--digital-backend",
            backend,
            "--digital-bin",
            runner.to_str().unwrap(),
            flag,
            source,
        ]);
        for (port, node) in [
            ("a", a),
            ("y", y),
            ("data[0]", "data_0"),
            ("data[1]", "data_1"),
        ] {
            assert!(
                report.contains(&format!(r#""port":"{port}","node":"{node}""#)),
                "{backend} {report}"
            );
        }
    }
}

#[test]
fn cosim_verilator_rejects_unadapted_four_state_release() {
    let case = Case::new("release\nVdd vdd 0 1\nRpull vdd y 1k\n.tran 1p 4p\n.end\n");
    let args = [
        "cosim",
        "--netlist",
        "dut.sp",
        "--sv",
        "dut.sv",
        "--connect",
        "map.json",
        "--top",
        "dut",
        "--wave-out",
        "out.zwf",
        "--digital-backend",
    ];
    let reject = || {
        retired::check(&case.run(&[&args[..], &["verilator"]].concat()));
        assert!(!case.0.join("out.zwf").exists());
    };
    let icarus = Command::new("iverilog").arg("-V").output().is_ok();
    for (bit, settings) in [
        ('z', r#""rz":"inf""#),
        ('x', r#""r_off":2000"#),
        ('z', r#""rz":1e9"#),
    ] {
        case.write(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{
            "domains":{{"core":{{"vdd":"vdd",{settings}}}}},"settings":{{ "domain":"core"}},"ports":{{
            "d2a":[{{"port":"y","node":"y"}}]
        }}}}}}"#
            ),
        );
        case.write(
            "dut.sv",
            &format!("module dut(output y); assign y = 1'b{bit}; endmodule"),
        );
        reject();
        if icarus && bit == 'z' {
            // A four-state peer releases the pad to its pull-up.
            case.success(&[&args[..], &["icarus"]].concat());
            let wave = fs::File::open(case.0.join("out.zwf")).unwrap();
            let mut wave = zams_cli::zwf::Reader::open(std::io::BufReader::new(wave)).unwrap();
            let i = wave.labels().iter().position(|s| s == "v(y)").unwrap();
            let rows = wave.rows();
            for v in wave.samples(i, 0..rows).unwrap() {
                assert!((v - 1.).abs() < 1e-5, "{settings}: {v}");
            }
            fs::remove_file(case.0.join("out.zwf")).unwrap();
        }
    }
    case.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{ "vdd":1},"ports":{
        "a2d":[{"port":"a","node":"vdd","x_policy":"x"}],
        "d2a":[{"port":"y","node":"y"}]
    }}}"#,
    );
    case.write(
        "dut.sv",
        "module dut(input a, output y); assign y = a; endmodule",
    );
    reject();
}
