//! Regressions for Round 2 CoSim, analysis and measurement reports.
#![forbid(unsafe_code)]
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

fn available(program: &str) -> bool {
    let found = std::env::split_paths(&std::env::var_os("PATH").unwrap_or_default()).any(|dir| {
        dir.join(zams_cli::env_compat::executable_path(program))
            .is_file()
    });
    if !found {
        eprintln!("Skipping optional backend test, {program} is absent from PATH");
    }
    found
}

fn voltage(stdout: &str, node: &str, expected: f64) {
    let label = format!("v({node}) = ");
    let actual: f64 = stdout
        .lines()
        .find_map(|s| s.strip_prefix(&label))
        .unwrap_or_else(|| panic!("{stdout}"))
        .parse()
        .unwrap();
    assert!(
        (actual - expected).abs() < 1e-8,
        "{node} expected {expected}, got {actual}"
    );
}

#[test]
fn icarus_clock_samples_same_tick_real_input() {
    if !available("iverilog") || !available("vvp") {
        return;
    }
    let case = Case::new(
        "Simultaneous clock and sample
Vdd vdd 0 1.0
Vclk clk 0 PULSE(0 1 5p 0.5p 0.5p 4.5p 10p)
Vin ain 0 PWL(0 0.0 10p 1.0)
R1 drv 0 1k
R2 samp_out 0 1k
.tran 1p 10p
.end\n",
    );
    case.write(
        "dut.sv",
        "`timescale 1ps/1fs
module race(input logic clk, input real ain, output real sampled, output logic drv);
  real s = -1.0;
  always @(posedge clk) s <= ain;
  assign sampled = s;
  assign drv = (s > 0.55) ? 1'b1 : 1'b0;
endmodule\n",
    );
    case.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{"a2d":[{"port":"clk","node":"clk"}],
        "a2d_real":[{"port":"ain","node":"ain","delta_abs":0.05}],
        "d2a":[{"port":"drv","node":"drv"}],
        "d2a_real":[{"port":"sampled","r_ohm":1000.0,"node":"samp_out"}]}}}"#,
    );
    for mode in ["event", "sampled"] {
        for sync in ["sv", "vpi"] {
            if sync == "vpi" && !cfg!(unix) {
                continue;
            }
            let out = case.success(&[
                "cosim",
                "dut.sp",
                "dut.sv",
                "--top",
                "race",
                "--connect",
                "pins.json",
                "--digital-backend",
                "icarus",
                "--sync",
                sync,
                "--mode",
                mode,
                "--probe",
                "v(samp_out),v(drv)",
                "--no-wave",
            ]);
            voltage(&out, "samp_out", 0.30);
            voltage(&out, "drv", 1. / 1.05);
            if mode == "event" {
                assert!(
                    out.contains("committed_trajectory_hash=2a7650653c1e1101"),
                    "{out}"
                );
                assert!(out.contains("event_log_hash=92dfcb267b779d4b"), "{out}");
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn xezim_vpi_automatically_lowers_norton_ports() {
    let case = Case::new("Norton VPI\nR1 pad 0 1k\n.tran 1p 10p\n.end\n");
    case.write(
        "dut.sv",
        "`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(inout norton_net pad);
  assign pad = norton_thv(1, 1.2, 200.0);
endmodule\n",
    );
    case.write(
        "pins.json",
        r#"{"schema_version":3,"structure":{"auto_connect":false,"ports":{"io_udn":[{"port":"pad","node":"pad"}]}}}"#,
    );
    // A second host must be rejected by the common electrical allowlist,
    // before simulator launch, even on hosts without Xezim installed.
    case.write(
        "native.sv",
        "import zams_norton_pkg::*;
module dut(inout norton_net pad);
  assign pad = norton_host(1.0);
endmodule\n",
    );
    let rejected = case.run(&[
        "cosim",
        "dut.sp",
        "native.sv",
        "--top",
        "dut",
        "--connect",
        "pins.json",
        "--digital-backend",
        "xezim",
        "--digital-bin",
        "./absent",
        "--sync",
        "vpi",
        "--no-wave",
    ]);
    assert!(
        !rejected.status.success()
            && String::from_utf8_lossy(&rejected.stderr).contains("COSIM-UDN-DRIVER")
            && String::from_utf8_lossy(&rejected.stderr).contains("COSIM-SV-UNSUPPORTED"),
        "{rejected:?}"
    );
    // A resolved pair is a valid ordinary driver on the portable path.
    if available("iverilog") && available("vvp") {
        case.write(
            "pair.sv",
            "`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(inout norton_net pad);
  assign pad = norton_pair(0.005, 0.006);
endmodule\n",
        );
        let out = case.success(&[
            "cosim",
            "dut.sp",
            "pair.sv",
            "--top",
            "dut",
            "--connect",
            "pins.json",
            "--digital-backend",
            "icarus",
            "--sync",
            "vpi",
            "--probe",
            "v(pad)",
            "--no-wave",
        ]);
        voltage(&out, "pad", 1.);
    }
    if !available("xezim") {
        return;
    }
    for tick in ["1ps", "1fs"] {
        let out = case.success(&[
            "cosim",
            "dut.sp",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "pins.json",
            "--digital-backend",
            "xezim",
            "--sync",
            "vpi",
            "--tick",
            tick,
            "--probe",
            "v(pad)",
            "--no-wave",
        ]);
        voltage(&out, "pad", 1.);
        if tick == "1fs" {
            assert!(
                out.contains("committed_trajectory_hash=b7abbdef4b11643b"),
                "{out}"
            );
        }
    }
}

#[test]
fn celox_maps_bits_across_a_64_bit_boundary() {
    if !available("celox-cosim") {
        return;
    }
    let mut deck = String::from("Wide bus\nVdd vdd 0 1.0\n");
    let nodes: Vec<_> = (0..66)
        .map(|i| {
            deck.push_str(&format!("R{i} n{i} 0 1k\n"));
            format!("n{i}")
        })
        .collect();
    deck.push_str(".tran 1p 10p\n.end\n");
    let case = Case::new(&deck);
    case.write(
        "dut.sv",
        "module wide(output logic [65:0] y);
  assign y = 66'h2_0000_0000_0000_0001;
endmodule\n",
    );
    case.write(
        "pins.json",
        &format!(r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd"}},"ports":{{"d2a":[{{"port":"y","nodes":{nodes:?}}}]}}}}}}"#),
    );
    let out = case.success(&[
        "cosim",
        "dut.sp",
        "dut.sv",
        "--top",
        "wide",
        "--connect",
        "pins.json",
        "--digital-backend",
        "celox",
        "--probe",
        "v(n0),v(n64),v(n65)",
        "--no-wave",
    ]);
    voltage(&out, "n0", 1. / 1.05);
    voltage(&out, "n64", 0.);
    voltage(&out, "n65", 1. / 1.05);
}

#[test]
fn celox_discovers_real_ports_for_auto_connect_and_acmi() {
    if !available("celox-cosim") {
        return;
    }
    let case = Case::new("Real auto-connect\nVain ain 0 0.8\nR1 aout 0 1k\n.tran 1p 10p\n.end\n");
    case.write(
        "dut.sv",
        "module real_mod(input real ain, output real aout);
  assign aout = ain;
endmodule\n",
    );
    let args = [
        "cosim",
        "--netlist",
        "dut.sp",
        "--sv",
        "dut.sv",
        "--top",
        "real_mod",
        "--connect",
        "pins.json",
        "--digital-backend",
        "celox",
    ];
    for map in [
        r#"{"schema_version":3,"structure":{"auto_connect":true}}"#,
        r#"{"schema_version":3,"structure":{"auto_connect":false,"ports":{"acmi":[{"port":"ain","node":"ain"},{"port":"aout","node":"aout"}]}}}"#,
    ] {
        case.write("pins.json", map);
        let report = case.success(&[&args[..], &["--ie-report", "--format", "json"]].concat());
        assert!(report.contains("E2R") && report.contains("R2E"), "{report}");
        let out = case.success(&[&args[..], &["--probe", "v(aout)", "--no-wave"]].concat());
        voltage(&out, "aout", 0.8 / 1.05);
    }
}

fn check_split_pad(backend: &str, source: &str) {
    if !available(&format!("{backend}-cosim")) {
        return;
    }
    let case = Case::new("Split IO\nVdd vdd 0 1.2\nRpu p_io vdd 1k\n.tran 1p 10p\n.end\n");
    let (flag, filename) = if backend == "veryl" {
        ("--veryl", "pad.veryl")
    } else {
        ("--sv", "pad.sv")
    };
    case.write(filename, source);
    let args = [
        "cosim",
        "--netlist",
        "dut.sp",
        flag,
        filename,
        "--top",
        "Pad",
        "--connect",
        "pins.json",
        "--digital-backend",
        backend,
        "--probe",
        "v(p_io)",
        "--no-wave",
    ];
    for (policy, expected) in [
        ("release", 1.2 / 1.000001),
        ("drive", 1.2 / 21.),
        ("uncertain", 1.2 / 11.),
        ("fatal", 0.),
    ] {
        let map = format!(
            r#"{{"schema_version":3,"structure":{{"settings":{{"vdd":"vdd"}},"ports":{{"io":[{{"out":"o1","oe":"oe1","in":"i1",
                "node":"p_io","x_enable":"{policy}"}}]}}}}}}"#
        );
        case.write("pins.json", &map);
        if policy == "fatal" {
            let out = case.run(&args);
            assert!(
                !out.status.success()
                    && String::from_utf8_lossy(&out.stderr).contains("unknown output enable"),
                "{out:?}"
            );
        } else {
            voltage(&case.success(&args), "p_io", expected);
        }
    }
    // With a known enable the four-state data pin reaches the pad model too.
    case.write(
        filename,
        &source.replace("1'bx", "1'b1").replace("1'b0", "1'bz"),
    );
    voltage(&case.success(&args), "p_io", 1.2 * 21. / 41.);
}

#[test]
fn celox_split_pad_preserves_unknown_enable() {
    check_split_pad(
        "celox",
        "module Pad(output logic o1, oe1, input logic i1);
  assign o1 = 1'b0;
  assign oe1 = 1'bx;
endmodule\n",
    );
}

#[test]
fn veryl_split_pad_preserves_unknown_enable() {
    check_split_pad(
        "veryl",
        "pub module Pad (o1: output logic, oe1: output logic, i1: input logic,) {
  assign o1 = 1'b0;
  assign oe1 = 1'bx;
}\n",
    );
}

#[test]
fn dc_and_ac_probe_lists_match_with_and_without_raw_output() {
    let case = Case::new(
        "Divider
Vin in 0 DC 1 AC 1
R1 in out 1k
R2 out 0 1k
.dc Vin 0 1 0.5
.ac dec 2 1k 10k
.end\n",
    );
    for command in ["dc", "ac"] {
        let args = [command, "--netlist", "dut.sp", "--probe", "v(out),i(Vin)"];
        let csv = case.success(&args);
        let reference = case.success(&[&args[..], &["--raw-out", "out.raw"]].concat());
        assert_eq!(csv, reference);
        let header = csv.lines().next().unwrap();
        assert!(
            header.contains("v(out)") && header.contains("i(vin)"),
            "{csv}"
        );
        assert_eq!(csv.lines().count(), 4);
    }
}

#[path = "../../../zams-solve/tests/support/json.rs"]
pub mod json;

#[test]
fn control_run_measures_matching_completed_plots() {
    for (analyses, measures) in [
        (".tran 1n 5n\n.op", ""),
        (
            ".op\n.tran 1n 5n\n.ac dec 2 1k 10k",
            "meas ac gain MAX vm(out)",
        ),
        (
            ".tran 1n 5n\n.ac dec 2 1k 10k\n.dc Vin 0 2 1\n.op",
            "meas ac gain MAX vm(out)\nmeas dc bias MAX v(out)",
        ),
    ] {
        let case = Case::new(&format!(
            "Mixed control
Vin in 0 DC 1 AC 1 PULSE(0 1 0 1n 1n 5n 10n)
R1 in out 1k
R2 out 0 1k
{analyses}
.control
run
meas tran vmax MAX v(out)
{measures}
write out.raw v(out)
quit
.endc
.end\n"
        ));
        let out = case.success(&["-b", "dut.sp", "--json"]);
        let report = json::parse(&out);
        let runs = report["runs"].array();
        assert_eq!(runs.len(), analyses.lines().count());
        for run in runs {
            let (name, expected) = match run["analysis"].string() {
                "tran" => ("vmax", 0.5),
                "ac" => ("gain", 0.5),
                "dc" => ("bias", 1.),
                "op" => continue,
                other => panic!("unexpected {other}"),
            };
            assert!(
                (run["measurements"][name].number() - expected).abs() < 1e-10,
                "{out}"
            );
        }
        let raw = fs::read(case.0.join("out.raw")).unwrap();
        let plot = if analyses.ends_with(".op") {
            "Operating Point"
        } else {
            "AC Analysis"
        };
        assert!(String::from_utf8_lossy(&raw).contains(&format!("Plotname: {plot}")));
    }
}

#[test]
fn tran_measurements_observe_tstart_even_with_explicit_from() {
    let case = Case::new(
        "TSTART
Vin in 0 PWL(0 0 1n 0 2n 1 3n 0 14n 0 15n 1 16n 0 20n 0)
R1 in out 1k
R2 out 0 1k
.tran 0.5n 20n 10n
.meas tran t_when WHEN v(out)=0.25 RISE=1
.meas tran v_find FIND v(out) AT=2n
.meas tran v_der DERIV v(out) AT=1.5n
.meas tran boundary FIND v(out) AT=10n
.meas tran peak MAX v(out) FROM=0 TO=13n
.meas tran area INTEG v(out) FROM=0 TO=13n
.end\n",
    );
    let out = case.run(&["dut.sp", "--json"]);
    assert!(!out.status.success(), "{out:?}");
    let report = String::from_utf8(out.stdout).unwrap();
    for name in ["v_find", "v_der"] {
        assert!(
            report.contains(&format!("\"{name}\":null"))
                && report.contains(&format!("measurement {name} did not resolve")),
            "{report}"
        );
    }
    assert!(report.contains("\"t_when\":1.45e-8"), "{report}");
    for name in ["boundary", "peak", "area"] {
        assert!(report.contains(&format!("\"{name}\":0e0")), "{report}");
    }
}

#[test]
fn measurement_param_math_supports_prior_results_and_even_ties() {
    let case = Case::new(
        "Measurement math
.param ok_log10=log10(100) ok_pwr=pwr(2,3) ok_atan=atan(1)
Vin in 0 1
R1 in 0 1k
.tran 1n 5n
.meas tran v1 FIND v(in) AT=2n
.meas tran db PARAM='20*log10(100*v1)'
.meas tran power PARAM='pwr(-2*v1,3)'
.meas tran angle PARAM='atan(v1)'
.meas tran quadrant PARAM='atan2(v1,-1)'
.meas tran sign PARAM='sgn(-v1)+sgn(0)'
.meas tran length PARAM='hypot(3*v1,4)'
.meas tran even PARAM='nint(2.5)'
.meas tran odd PARAM='nint(-3.5*v1)'
.end\n",
    );
    let out = case.success(&["dut.sp", "--json"]);
    let report = json::parse(&out);
    let m = &report["runs"].array()[0]["measurements"];
    for (name, expected) in [
        ("db", 40.),
        ("power", 8.),
        ("angle", std::f64::consts::FRAC_PI_4),
        ("quadrant", 3. * std::f64::consts::FRAC_PI_4),
        ("sign", -1.),
        ("length", 5.),
        ("even", 2.),
        ("odd", -4.),
    ] {
        assert!((m[name].number() - expected).abs() < 1e-12, "{out}");
    }
}
