//! Mandatory portable M33 gate with additional live Xezim checks when available.
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../support/xezim.rs"]
mod xezim;
use std::{
    fs,
    io::Cursor,
    path::PathBuf,
    process::{Command, Output},
};
use zams_cli::{
    rnm_check::{self, Step},
    zwf::Reader,
};
use zams_solve::{api::*, *};

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("m33"))
    }
    fn put(&self, name: &str, data: &str) {
        fs::write(self.0.join(name), data).unwrap();
    }
    fn sim(&self, top: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([
                "cosim",
                "model.sp",
                "model.sv",
                "--connect",
                "pins.json",
                "--top",
                top,
                "--wave-grid",
                "uniform",
            ])
            .args(args)
            .output()
            .unwrap()
    }
    fn run(&self, top: &str, args: &[&str]) -> Wave {
        let o = self.sim(top, args);
        assert!(
            o.status.success(),
            "{top}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        Wave(Reader::open(Cursor::new(fs::read(self.0.join("cosim.zwf")).unwrap())).unwrap())
    }
    fn pad(&self, body: &str) {
        self.put("model.sv",&format!("`timescale 1ps/1fs\nimport zams_norton_pkg::*;\nmodule dut(inout EEnet pad);\n{body}\nendmodule\n"));
        self.put("model.sp", "pad\nRp pad 0 100k\n.tran 1p 120p\n.end\n");
        self.put("pins.json",r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"io_udn":[{"port":"pad","node":"pad","delta_abs":0.00001}]}},"observe":{"probes":["pad"]}}"#);
    }
}
struct Wave(Reader<Cursor<Vec<u8>>>);
impl Wave {
    fn column(&mut self, name: &str) -> Vec<f64> {
        let i = self
            .0
            .labels()
            .iter()
            .position(|s| s == name)
            .unwrap_or_else(|| panic!("missing {name}"));
        self.0.samples(i, 0..self.0.rows()).unwrap()
    }
    fn codes(&mut self) -> Vec<u8> {
        let mut codes = vec![0; 6];
        for bit in 0..8 {
            let v = self.column(&format!("d(dac_code[{bit}])"));
            for (k, code) in codes.iter_mut().enumerate() {
                let b = v[390 + 400 * k];
                assert!(b == 0. || b == 1.);
                *code |= (b as u8) << bit;
            }
        }
        codes
    }
}
const ICARUS: &[&str] = &["--digital-backend", "icarus"];

fn live_vpi(check: impl Fn(&[&str])) {
    if cfg!(unix) {
        check(&["--digital-backend", "icarus", "--sync", "vpi"]);
    } else {
        check(&["--digital-backend", "icarus", "--sync", "sv"]);
    }
    if cfg!(unix) {
        if let Some(bin) = xezim::binary() {
            check(&[
                "--digital-backend",
                "xezim",
                "--digital-bin",
                bin.to_str().unwrap(),
                "--sync",
                "vpi",
            ]);
        }
    }
}

#[test]
fn pad_draws_live_supply_current_in_the_same_settle() {
    let b = Bench::new();
    b.pad("assign pad = ee_supply(1, 1.0, 10.0, 0.0);");
    b.put("model.sp","supply\nVsrc src 0 PWL(0 1.8 4p 1.8 5p 1.7)\nRdd src rail 5\nIload pad 0 10m\nRp pad 0 1e9\n.tran 1p 12p\n.end\n");
    b.put("pins.json",r#"{"schema_version":3,"structure":{"sample_ps":1,"domains":{"io":{"vdd":"rail","vss":"0"}},"ports":{"acmi":[{"port":"pad","node":"pad"}]}},"observe":{"probes":["pad","rail"]}}"#);
    let syncs: &[&str] = if cfg!(unix) { &["sv", "vpi"] } else { &["sv"] };
    for &sync in syncs {
        let mut w = b.run("dut", &["--digital-backend", "icarus", "--sync", sync]);
        let rail = w.column("v(rail)");
        let pad = w.column("v(pad)");
        for (i, src) in [(3, 1.8), (5, 1.7)] {
            let load = 0.01 + pad[i] / 1e9;
            assert!(((src - rail[i]) / 5. - load).abs() < 1e-10);
            assert!(((rail[i] - pad[i]) / 10. - load).abs() < 1e-10);
        }
        assert!((pad[3] - pad[5] - 0.1).abs() < 1e-8);
    }
    b.put("pins.json",r#"{"schema_version":3,"structure":{"domains":{"one":{"vdd":"rail","vss":"0"},"two":{"vdd":"src","vss":"0"}},"ports":{"acmi":[{"port":"pad","node":"pad"}]}}}"#);
    let o = b.sim("dut", ICARUS);
    assert!(
        !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("ambiguous"),
        "{o:?}"
    );
}

#[test]
fn high_impedance_mid_slew_preserves_charge_and_replay() -> Result<()> {
    let mut reference = None;
    for workers in [1, 20] {
        for depth in [2, 4, 260] {
            for reversed in [false, true] {
                let mut c = CircuitBuilder::new();
                let node = c.node("pad");
                c.resistor(node, GROUND, 1e6);
                let id = c.norton_port_between_with_ramp(node, GROUND, 1., 1., 0., 100e-12)?;
                let contributions = |enable| {
                    let mut drivers = [
                        NortonDriver::Host(0.),
                        NortonDriver::Electrical {
                            enable,
                            v: 1.,
                            r: 100.,
                            c: 1e-12,
                            relative: false,
                        },
                        NortonDriver::Electrical {
                            enable: Logic::Low,
                            v: 0.,
                            r: 0.,
                            c: 2e-12,
                            relative: false,
                        },
                        NortonDriver::Current(1e12),
                        NortonDriver::Current(-1e12),
                        NortonDriver::Current(1e-18),
                    ];
                    if reversed {
                        drivers.reverse();
                    }
                    NortonNet::resolve(&drivers).unwrap()
                };
                let active = contributions(Logic::High);
                let off = contributions(Logic::Low);
                assert_eq!(active.cap, off.cap);
                assert_eq!(active.j, 0.01 + 1e-18);
                assert_eq!(off.j, 1e-18);
                c.norton_capacitance(id, active.cap)?;
                let config = Config {
                    initial_step: 1e-12,
                    max_step: 1e-12,
                    adaptive: false,
                    osdi_workers: workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.build()?, config, vec![], true)?;
                sim.current_probes
                    .push(CurrentProbe::new(node, GROUND, 1e-6));
                let mut b = AnalogSolverBridge::new(sim, 1e-12, depth)?;
                b.bind_norton_port(
                    0,
                    0,
                    id,
                    AmsDriverHandle {
                        net: AmsSignalId(0),
                        ordinal: 1,
                    },
                )?;
                b.open(SvTick(0))?;
                b.settle(PhysTime(0), 1, &[active.change(0)])?;
                b.negotiate(Some(SvTick(600)), 1)?;
                b.open(SvTick(53))?;
                b.invalidate(2, &[0])?;
                assert!(b.metrics().rollback_count > 0);
                b.settle(PhysTime::at(SvTick(53)), 2, &[off.change(0)])?;
                let end = SvTick(400);
                let at = PhysTime::at(end);
                b.open(end)?;
                b.settle(at, 2, &[])?;
                b.seal(end, at)?;
                let v = b.voltage_at(at, node)?;
                assert!(v > 0.01 && v < 1.);
                let q = b.norton_port_charge(0, id)? + b.simulator().current_probes[0].charge;
                assert!(
                    (q + active.cap * v).abs() < 1e-6 * active.cap * v,
                    "{q} {v}"
                );
                let record = (
                    b.event_hash(),
                    b.committed_trajectory_hash(),
                    q.to_bits(),
                    v.to_bits(),
                );
                assert_eq!(*reference.get_or_insert(record), record);
            }
        }
    }
    let bench = Bench::new();
    bench.pad("assign pad = ee_abs(1, 1.0, 10.0, pad.V > 0.5 ? 1e-12 : 2e-12);");
    let bad = bench.sim("dut", ICARUS);
    assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("COSIM-EE-CAP"));
    Ok(())
}

#[test]
fn sampled_open_loop_ghz_clock_buffer_does_not_oscillate() {
    let check = |args: &[&str]| {
        check_clock_buffer(args, "", "", r#""a2d":[{"port":"clk","node":"clk"}]"#);
    };
    check(&["--digital-backend", "icarus", "--sync", "sv"]);
    live_vpi(check);
}

#[test]
fn passive_receivers_do_not_close_the_sampled_ghz_clock_loop() {
    live_vpi(|args| {
        check_clock_buffer(
            args,
            ", input logic mon",
            "",
            r#""a2d":[{"port":"clk","node":"clk"},{"port":"mon","node":"pad"}]"#,
        );
        check_clock_buffer(
            args,
            ", input logic mon, output wire observed",
            "assign observed = mon;",
            r#""a2d":[{"port":"clk","node":"clk"},{"port":"mon","node":"pad"}]"#,
        );
        // Follow the whole chain, even when the last assignment comes first.
        check_clock_buffer(
            args,
            ", input [63:0] mon, output wire observed",
            "wire mid; assign observed = mid; assign mid = $bitstoreal(mon) > 0.5;",
            r#""a2d":[{"port":"clk","node":"clk"}],"a2d_real":[{"port":"mon","node":"pad"}]"#,
        );
    });
}

fn check_clock_buffer(args: &[&str], inputs: &str, body: &str, receivers: &str) {
    let b = Bench::new();
    b.put(
        "model.sp",
        "clock buffer
Vdd vdd 0 1
Vclk clk 0 PULSE(0 1 250p 1p 1p 499p 1n)
Rp pad 0 1k
.tran 500p 25n
.end",
    );
    b.put(
        "model.sv",
        &format!(
            "`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(input logic clk{inputs}, inout EEnet pad);
    {body}
    assign pad = ee_abs(1, clk ? 1.0 : 0.0, 10.0, 0.0);
endmodule"
        ),
    );
    b.put("pins.json", &format!(r#"{{"schema_version":3,"structure":{{"sample_ps":500,"ports":{{{receivers},"io_udn":[{{"port":"pad","node":"pad"}}]}}}},"observe":{{"probes":["pad"]}}}}"#));
    let mut wave = b.run("dut", &[args, &["--mode", "sampled"]].concat());
    let pad = wave.column("v(pad)");
    assert_eq!(pad.len(), 51);
    for (i, v) in pad.iter().enumerate() {
        let expected = if i % 2 == 0 { 0. } else { 1000. / 1010. };
        assert!((v - expected).abs() < 1e-8, "{args:?} sample {i}: {v}");
    }
}

fn check_receiver_inverter(kind: &str, ty: &str, prelude: &str, body: &str, high: &str) {
    let b = Bench::new();
    b.put(
        "model.sp",
        "inverter\nVdd vdd 0 1\nRp pad 0 100k\n.tran 1p 120p\n.end\n",
    );
    b.put(
        "model.sv",
        &format!(
            "`timescale 1ps/1fs
import zams_norton_pkg::*;
{prelude}
module dut(input {ty} mon, inout EEnet pad);
    {body}
    assign pad = ee_abs(1, {high} ? 0.0 : 1.0, 10.0, 0.0);
endmodule"
        ),
    );
    b.put("pins.json", &format!(r#"{{"schema_version":3,"structure":{{"sample_ps":1,"ports":{{"{kind}":[{{"port":"mon","node":"pad"}}],"io_udn":[{{"port":"pad","node":"pad"}}]}}}}}}"#));
    live_vpi(|args| {
        let o = b.sim("dut", args);
        assert!(
            !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("COSIM-OSC"),
            "{args:?} {kind} {body}: {o:?}"
        );
    });
}

#[test]
fn eenet_inverter_through_a_separate_receiver_oscillates() {
    check_receiver_inverter("a2d", "logic", "", "", "mon");
    check_receiver_inverter("a2d_real", "[63:0]", "", "", "$bitstoreal(mon) > 0.5");
    check_receiver_inverter(
        "a2d",
        "logic",
        "",
        "wire mid = mon; wire high; assign high = mid;",
        "high",
    );
    check_receiver_inverter(
        "a2d",
        "logic",
        "",
        "wire mid, high; assign high = mid; assign mid = mon;",
        "high",
    );
    check_receiver_inverter(
        "a2d_real",
        "[63:0]",
        "",
        "logic high; always_comb if ($bitstoreal(mon) > 0.5) high = 1; else high = 0;",
        "high",
    );
}

#[test]
fn eenet_feedback_through_child() {
    check_receiver_inverter(
        "a2d",
        "logic",
        "module child(input x, output y); assign y = x; endmodule",
        "wire h; child u(mon, h);",
        "h",
    );
}

#[test]
fn eenet_feedback_through_buf() {
    check_receiver_inverter("a2d", "logic", "", "wire h; buf (h, mon);", "h");
}

#[test]
fn eenet_feedback_through_concatenated_target() {
    check_receiver_inverter(
        "a2d",
        "logic",
        "",
        "wire h, k; assign {h,k} = {mon,mon};",
        "h",
    );
}

#[test]
fn eenet_feedback_through_second_conditional_statement() {
    check_receiver_inverter(
        "a2d",
        "logic",
        "",
        "logic h, k; always_comb if (mon) begin k = 0; h = 1; end else begin k = 1; h = 0; end",
        "h",
    );
}

#[test]
fn eenet_feedback_through_event_control() {
    check_receiver_inverter(
        "a2d",
        "logic",
        "",
        "logic h = 0; always @(posedge mon) h = 1; always @(negedge mon) h = 0;",
        "h",
    );
}

#[test]
fn eenet_feedback_through_macro() {
    check_receiver_inverter("a2d", "logic", "`define M mon", "", "`M");
}

#[test]
fn eenet_feedback_through_one_branch_of_real_receiver_fanout() {
    check_receiver_inverter(
        "a2d_real",
        "[63:0]",
        "",
        "wire a, b, observed, h;
         assign observed = b;
         buf (h, b);
         assign b = a;
         assign a = $bitstoreal(mon) > 0.5;",
        "h",
    );
}

#[test]
fn oscillation_is_not_a_count_of_edits() {
    let b = Bench::new();
    b.pad("assign pad = ee_abs(1, pad.V > 0.5 ? 0.0 : 1.0, 10.0, 0.0);");
    let o = b.sim("dut", ICARUS);
    assert!(
        !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("COSIM-OSC"),
        "{o:?}"
    );
    b.pad("assign pad = ee_abs(1, 1.0 + 0.9*(1.0-pad.V), 10.0, 0.0);");
    let mut wave = b.run("dut", ICARUS);
    let v = wave.column("v(pad)");
    assert!(v.windows(2).filter(|w| w[0] != w[1]).count() > 60);
    assert!((v.last().unwrap() - 1.).abs() < 0.001);
}

#[test]
fn four_closed_loop_views() {
    let mut executed = 0;
    for name in ["pad", "sar_ctrl", "pll", "ldo_trim"] {
        let b = Bench::new();
        let src = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/real_ams/views");
        let file = |ext: &str| fs::read_to_string(src.join(format!("{name}.{ext}"))).unwrap();
        let deck = file("sp");
        b.put("model.sp", &deck);
        b.put("model.sv", &file("sv"));
        let pins = file("json");
        b.put("pins.json", &pins);
        let run = |view: &str| {
            b.put(
                "view.json",
                &format!(r#"{{"views":{{"top.Xcore":"{view}"}}}}"#),
            );
            b.run(
                name,
                &["--config", "view.json", "--digital-backend", "icarus"],
            )
        };
        let mut mos = run("spice");
        let mut model = run("svrnm");
        match name {
            "sar_ctrl" => {
                let codes = mos.codes();
                assert_eq!(codes, [8, 245, 72, 168, 126, 128]);
                rnm_check::sar(&codes, &model.codes()).unwrap();
            }
            "pll" => {
                let f = |w: &mut Wave| {
                    rnm_check::frequency(&w.column("d(vco)")[5600..], 1e-11).unwrap()
                };
                let hz = f(&mut mos);
                assert!((hz / 1e9 - 1.).abs() < 0.01);
                assert!(mos.column("d(dn)").contains(&1.) && model.column("d(dn)").contains(&1.));
                eprintln!(
                    "PLL frequency error {}",
                    rnm_check::relative(hz, f(&mut model)).unwrap()
                );
            }
            _ => {
                let window = |w: &mut Wave| {
                    let v = w.column("v(out)");
                    Step::measure(
                        &v[4000..if name == "pad" { 7000 } else { 4700 }],
                        if name == "pad" { 5e-12 } else { 5e-11 },
                    )
                    .unwrap()
                };
                let reference = window(&mut mos);
                let band = if name == "pad" {
                    0.
                } else {
                    pins.split_once("\"delta_abs\":")
                        .unwrap()
                        .1
                        .split_whitespace()
                        .next()
                        .unwrap()
                        .trim_end_matches(',')
                        .parse()
                        .unwrap()
                };
                let errors = reference.compare(window(&mut model), band).unwrap();
                eprintln!("{name} {reference:?} relative errors {errors:?}");
                assert!(reference.compare(reference, 0.001).is_err());
                if name == "pad" {
                    let identical = reference.compare(window(&mut run("spice")), 0.).unwrap();
                    assert_eq!((identical.droop, identical.settling), (0., 0.));
                    b.put("model.sp", &deck.replace("ron=10.11 ", "ron=10.4133 "));
                    let perturbed = window(&mut run("svrnm"));
                    assert!((perturbed.droop / reference.droop - 1.) > 0.025);
                    assert!(reference.compare(perturbed, 0.).is_err());
                }
            }
        }
        executed += 1;
    }
    assert_eq!(executed, 4);
}

#[cfg(unix)]
#[path = "../support/executable.rs"]
mod executable;

#[cfg(unix)]
#[test]
fn stale_peers_stop_before_sense_and_checkpoint_rejects_v2() {
    use zams_solve::incremental_cache::DigitalCheckpointEnvelope;
    assert!(DigitalCheckpointEnvelope::replay_header(2, &b""[..], b"wire").is_err());
    let b = Bench::new();
    b.put(
        "model.sp",
        "pad\nVdd vdd 0 1.8\nRpad pad 0 1000\n.tran 1p 3p\n.end\n",
    );
    b.put(
        "model.sv",
        "`timescale 1ps/1fs\nmodule dut(output logic d); assign d=1; endmodule\n",
    );
    b.put(
        "model.veryl",
        "module dut(d: output logic,) {assign d=1;}\n",
    );
    b.put(
        "pins.json",
        r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"d2a":[{"port":"d","node":"pad"}]}}}"#,
    );
    executable::write(&b.0.join("compiler"), "#!/bin/sh\nexec iverilog \"$@\"\n").unwrap();
    executable::write(
        &b.0.join("dpi"),
        r#"#!/usr/bin/env python3
from pathlib import Path
import sys,shutil
obj=Path(sys.argv[sys.argv.index("--Mdir")+1])
obj.mkdir(exist_ok=True)
top=sys.argv[sys.argv.index("--top-module")+1]
shutil.copy(Path(__file__).with_name("peer"),obj/("V"+top))
"#,
    )
    .unwrap();
    let script = r#"#!/usr/bin/env python3
import os,sys,socket,hashlib
from pathlib import Path
base=Path(os.environ["BENCH"])
fault=os.environ["FAULT"]
kind=os.environ["PEER"]
v=b"ZAMS_COSIM_RUNNER_V4"
offer=v+b" 07 1000 0 d:O:L:1:0000000000000000"
reader=sys.stdin.buffer
fd=1
if kind=="vpi":
    path=os.environ["ZAMS_VPI_SOCK"]
    fd=0
    if path!="inherited":
        sock=socket.socket(socket.AF_UNIX)
        sock.connect(path)
        fd=sock.fileno()
    reader=os.fdopen(fd,"rb",closefd=False)
def send(line):
    os.write(fd,line+b"\n")
(base/"started").touch()
if fault=="empty":sys.exit()
if fault in ("V1","V2"):
    send(v[:-2]+fault.encode())
    sys.exit()
if sys.argv[1:]==["--protocol"] or kind=="vpi":
    send(v)
    if fault=="exit":sys.exit(1)
    if kind!="vpi":sys.exit()
if fault=="exit":
    send(v)
    sys.exit(1)
if fault=="cap":
    send(offer.rsplit(b":",1)[0])
else:
    send(offer)
    digest=reader.readline().strip()
    if digest!=hashlib.sha256(offer).hexdigest().encode():
        if digest:(base/"sense").touch()
        sys.exit(2)
    (base/"checked").touch()
    send((v+b" " if kind in ("vpi","dpi") else b"")+b"0"*64)
if kind in ("vpi","dpi"):send(b"ZAMS_COSIM 0")
if reader.readline():(base/"sense").touch()
"#;
    for file in ["peer", "vvp"] {
        executable::write(&b.0.join(file), script).unwrap();
    }
    for backend in ["cmd", "celox", "celox-veryl", "vpi", "dpi"] {
        for fault in ["V1", "V2", "empty", "digest", "cap", "exit"] {
            for name in ["started", "checked"] {
                let _ = fs::remove_file(b.0.join(name));
            }
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
            cmd.current_dir(&b.0)
                .env("FAULT", fault)
                .env("PEER", backend)
                .env("BENCH", &b.0)
                .args([
                    "cosim",
                    "model.sp",
                    "--connect",
                    "pins.json",
                    "--top",
                    "dut",
                ]);
            if backend == "celox-veryl" {
                cmd.args(["--veryl", "model.veryl"]);
            } else {
                cmd.args(["--sv", "model.sv"]);
            }
            match backend {
                "celox-veryl" => cmd.args(["--digital-bin", "./peer"]),
                "vpi" => cmd.args([
                    "--sync",
                    "vpi",
                    "--digital-backend",
                    "icarus",
                    "--digital-bin",
                    "./compiler",
                ]),
                "dpi" => cmd.args(["--digital-backend", "verilator", "--digital-bin", "./dpi"]),
                _ => cmd.args(["--digital-backend", backend, "--digital-bin", "./peer"]),
            };
            let o = cmd.output().unwrap();
            assert!(
                !o.status.success()
                    && b.0.join("started").exists()
                    && !b.0.join("sense").exists()
                    && !b.0.join("cosim.events").exists()
                    && (fault != "digest" || b.0.join("checked").exists()),
                "{backend} {fault}: {o:?}"
            );
        }
    }
}

#[test]
fn common_electrical_syntax_reports_the_source_line() {
    let b = Bench::new();
    for drive in [
        "initial force pad = ee_abs(1,1.0,10.0,0.0);",
        "always_comb pad = ee_abs(1,1.0,10.0,0.0);",
        "assign #1 pad = ee_abs(1,1.0,10.0,0.0);",
        "alias pad = other;",
        "tran(pad,other);",
        "child u(.p(pad));",
        "EE_pkg::EEnet other;",
    ] {
        b.pad(drive);
        for backend in ["icarus", "xezim", "verilator", "celox", "cmd"] {
            let o = b.sim(
                "dut",
                &["--digital-backend", backend, "--digital-bin", "/bin/false"],
            );
            let err = String::from_utf8_lossy(&o.stderr);
            assert!(
                !o.status.success()
                    && err.contains("COSIM-SV-UNSUPPORTED")
                    && err.contains("model.sv:4"),
                "{drive} {backend}: {err}"
            );
        }
    }
}

#[test]
fn indirect_eenet_drives_are_rejected_before_backend_launch() {
    let b = Bench::new();
    b.pad("");
    b.put("extra.f", "extra.sv\n");
    let child = "module child(inout EEnet pad); assign pad = ee_abs(1, 0.0, 10.0, 0.0); endmodule";
    for (instance, extra, location) in [
        (
            "generate if (1) begin: g child u(.*); end endgenerate",
            child.to_string(),
            "model.sv:4:",
        ),
        (
            "",
            format!("bind driver child u(.pad(pad));\n{child}"),
            "extra.sv:2:",
        ),
        (
            "child u();",
            "module child; assign dut.pad = ee_abs(1, 0.0, 10.0, 0.0); endmodule".to_string(),
            "extra.sv:2:",
        ),
    ] {
        b.put(
            "model.sv",
            &format!(
                "import zams_norton_pkg::*;
module driver(inout EEnet pad);
    assign pad = ee_abs(1, 1.0, 10.0, 0.0);
    {instance}
endmodule"
            ),
        );
        b.put(
            "extra.sv",
            &format!("import zams_norton_pkg::*;\n{extra}\n"),
        );
        for backend in ["icarus", "xezim", "verilator", "celox", "cmd"] {
            let o = b.sim(
                "driver",
                &[
                    "-f",
                    "extra.f",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    "/bin/false",
                ],
            );
            let err = String::from_utf8_lossy(&o.stderr);
            assert!(
                !o.status.success()
                    && err.contains("COSIM-SV-UNSUPPORTED")
                    && err.contains(location),
                "{instance} {extra} {backend}: {err}"
            );
        }
    }
}

#[test]
fn eenet_rejects_cli_defined_bind_before_backend_launch() {
    let b = Bench::new();
    b.pad("assign pad = ee_abs(1, 1.0, 10.0, 0.0);");
    let model = fs::read_to_string(b.0.join("model.sv")).unwrap();
    b.put(
        "model.sv",
        &format!("{model}module child(inout EEnet pad); endmodule\n`B dut child u(.pad(pad));\n"),
    );
    let o = b.sim(
        "dut",
        &[
            "--define",
            "B=bind",
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "/bin/false",
        ],
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success() && err.contains("COSIM-SV-UNSUPPORTED") && err.contains("bind"),
        "{o:?}"
    );
}

#[test]
fn eenet_screens_nested_includes_and_macro_bind_targets() {
    live_vpi(|args| {
        let b = Bench::new();
        b.pad("initial $display(\"bind\"); assign pad = ee_abs(1, 1.0, 10.0, 0.0);");
        let model = fs::read_to_string(b.0.join("model.sv")).unwrap();
        fs::create_dir_all(b.0.join("inc/sub")).unwrap();
        b.put(
            "inc/sub/outer.svh",
            "`ifndef OUTER\n`define OUTER\n`include \"inner.svh\"\n`endif\n",
        );
        b.put("inc/sub/inner.svh", "`include \"outer.svh\"\n// bind\n");
        let include = "`include \"sub/outer.svh\"";
        let args = [args, &["-I", "inc"]].concat();
        b.put("model.sv", &format!("{model}{include}\n"));
        b.run("dut", &args);
        let child =
            "module child(inout EEnet pad); assign pad = ee_abs(1, 0.0, 10.0, 0.0); endmodule";
        for (extra, inner, location) in [
            (include, "\nbind dut child u(.pad(pad));", "inner.svh:2:"),
            (include, "bind other child u();", "inner.svh:1:"),
            (
                "`define T dut\nbind `T child u(.pad(pad));",
                "",
                "model.sv:8:",
            ),
            (include, "`include \"missing.svh\"", "inner.svh:1:"),
            (include, "`include `HEADER", "inner.svh:1:"),
        ] {
            b.put("model.sv", &format!("{model}{child}\n{extra}\n"));
            b.put("inc/sub/inner.svh", inner);
            let o = b.sim("dut", &args);
            let err = String::from_utf8_lossy(&o.stderr);
            assert!(
                !o.status.success()
                    && err.contains("COSIM-SV-UNSUPPORTED")
                    && err.contains(location),
                "{args:?} {extra} {inner}: {o:?}"
            );
        }
    });
}

#[test]
fn eenet_checks_included_module_items_before_acmi_preprocessing() {
    let b = Bench::new();
    b.pad("`include \"body.svh\"");
    b.put("extra.f", "+incdir+inc\n");
    fs::create_dir(b.0.join("inc")).unwrap();
    for (body, location) in [
        ("// indirect drive\nchild u(.*);", "body.svh:2:"),
        ("`include \"missing.svh\"", "body.svh:1:"),
    ] {
        b.put("inc/body.svh", body);
        for binding in ["io_udn", "acmi"] {
            b.put(
                "pins.json",
                &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"{binding}":[{{"port":"pad","node":"pad"}}]}}}}}}"#),
            );
            let o = b.sim("dut", &["--digital-backend", "icarus", "-f", "extra.f"]);
            let err = String::from_utf8_lossy(&o.stderr);
            assert!(
                !o.status.success()
                    && err.contains("COSIM-SV-UNSUPPORTED")
                    && err.contains(location),
                "{binding} {body}: {o:?}"
            );
        }
    }
}

#[test]
fn electrical_replay_keeps_disabled_charge_and_driver_order() {
    let bench = Bench::new();
    let a = "assign pad = ee_abs(en, 1.0, 100.0, 1e-12);";
    let b = "assign pad = ee_abs(0, 0.0, 0.0, 2e-12);";
    let mut reference = None;
    for (first, second, threads) in [(a, b, "1"), (b, a, "20")] {
        let _ = fs::remove_file(bench.0.join("mid"));
        bench.pad(&format!("reg en=1; initial #53 en=0;\n{first}\n{second}"));
        bench.put("pins.json",r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"io_udn":[{"port":"pad","node":"pad","tr_ps":100,"delta_abs":0.00001}]}},"observe":{"probes":["pad"]}}"#);
        for opts in [
            ["--save-at", "53ps", "--save-state", "mid"].as_slice(),
            ["--restart", "mid"].as_slice(),
        ] {
            let o = bench.sim("dut", &[ICARUS, &["--threads", threads], opts].concat());
            assert!(o.status.success(), "{o:?}");
            let hashes = String::from_utf8(o.stdout)
                .unwrap()
                .lines()
                .filter(|line| {
                    line.starts_with("event_log_hash=")
                        || line.starts_with("committed_trajectory_hash=")
                })
                .map(str::to_owned)
                .collect::<Vec<_>>();
            assert_eq!(hashes.len(), 2);
            let events = fs::read_to_string(bench.0.join("cosim.events")).unwrap();
            assert_eq!(events.matches("pad__c").count(), 1);
            assert!(events.contains(&format!("pad__c\t{:016x}", (1e-12_f64 + 2e-12).to_bits())));
            let data = (hashes, events, fs::read(bench.0.join("cosim.zwf")).unwrap());
            assert!(reference.get_or_insert_with(|| data.clone()) == &data);
        }
    }
    // The V2-era envelope used CKP1. Recompute the outer hash to prove that
    // version rejection is independent of file-integrity checking.
    let mut image = fs::read(bench.0.join("mid")).unwrap();
    assert!(image.starts_with(b"ZAMSCOSIMCKP5"));
    image[b"ZAMSCOSIMCKP".len()] = b'1';
    image.truncate(image.len() - 64);
    use zams_cli::pdk_install::{hex, sha256_bytes};
    image.extend(hex(&sha256_bytes(&image)).bytes());
    fs::write(bench.0.join("old"), image).unwrap();
    let o = bench.sim("dut", &[ICARUS, &["--restart", "old"]].concat());
    assert!(
        !o.status.success()
            && String::from_utf8_lossy(&o.stderr).contains("COSIM-RESTORE-DIVERGED"),
        "{o:?}"
    );
}

#[cfg(unix)]
#[test]
fn adc_strobe_and_code_are_ordinary_output_bindings() {
    let b = Bench::new();
    b.put("model.sp","ADC\nVdd vdd 0 1\nVclk clk 0 pulse(0 1 1p 1p 1p 1p 4p)\nRclk clk 0 1k\n.tran 1p 256p\n.end\n");
    b.put(
        "model.sv",
        "module dut(input clk,output ready,output [15:0] code); endmodule",
    );
    b.put("pins.json",r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"clk","node":"clk"}]},"captures":{"adc":{"code":"code","strobe":"ready"}}},"report":{"adc_spectrum":{"samples":64,"bin":15}}}"#);
    executable::write(&b.0.join("peer"),r#"#!/usr/bin/env python3
import sys,struct,hashlib,math
args=sys.argv[1:]
v="ZAMS_COSIM_RUNNER_V4"
if args==["--protocol"]:
    print(v)
    sys.exit()
if args[0]=="--emit-ports":
    print("module dut(input clk, output ready, output [15:0] code); endmodule")
    sys.exit()
assert "--adc" not in args
assert [args[i+1] for i,x in enumerate(args) if x=="--d2a"]==["ready:1","code:16"]
offer=v+" 07 1000 0 clk:I:L:1:0000000000000000 ready:O:L:1:0000000000000000 code:O:L:16:0000000000000000"
print(offer,flush=True)
digest=input()
assert digest==hashlib.sha256(offer.encode()).hexdigest()
print(digest,flush=True)
def logic(width,n):
    return b"L"+struct.pack(">IQQ",width,n,0)
count=0
last=0
code=0
for line in sys.stdin:
    tag,t,n,kind,width,clk,mask=struct.unpack(">cQIcIQQ",bytes.fromhex(line.split()[1]))
    assert (tag,n,kind,width,mask)==(b"S",1,b"L",1,0)
    if clk and not last:
        code=round(32768+20000*math.sin(2*math.pi*15*count/64))
        count+=1
    last=clk
    drive=b"D"+struct.pack(">QI",t,2)+logic(1,clk)+logic(16,code)
    print(v,drive.hex(),flush=True)
assert count==64
"#).unwrap();
    let o = b.sim(
        "dut",
        &["--digital-backend", "cmd", "--digital-bin", "./peer"],
    );
    assert!(
        o.status.success() && String::from_utf8_lossy(&o.stdout).contains("adc_sinad_db"),
        "{o:?}"
    );
}

#[test]
fn mixed_electrical_coordinates_match_native_resolution_bit_for_bit() -> Result<()> {
    let bench = Bench::new();
    let mut assignments = [
        "assign pad = ee_supply(1,0.3,37.0,2e-12);",
        "assign pad = ee_abs(1,0.6,110.0,1e-12);",
        "assign pad = norton_isrc(1,1e12);",
        "assign pad = ee_supply(0,0.0,0.0,4e-12);",
        "assign pad = ee_supply(1,0.9,87.0,0.0);",
        "assign pad = norton_isrc(1,-1e12);",
    ];
    let electrical = |enable, v, r, c, relative| NortonDriver::Electrical {
        enable,
        v,
        r,
        c,
        relative,
    };
    let mut drivers = [
        electrical(Logic::High, 0.3, 37., 2e-12, true),
        electrical(Logic::High, 0.6, 110., 1e-12, false),
        NortonDriver::Current(1e12),
        electrical(Logic::Low, 0., 0., 4e-12, true),
        electrical(Logic::High, 0.9, 87., 0., true),
        NortonDriver::Current(-1e12),
        NortonDriver::Host(0.1),
    ];
    let mut reference = None;
    for _ in 0..3 {
        bench.pad(&assignments.join("\n"));
        bench.put("model.sp", "mixed pad\nVsrc src 0 1.8\nRdd src rail 5\nVss vss 0 0.1\nRp pad vss 1k\n.tran 1p 20p\n.end\n");
        bench.put("pins.json", r#"{"schema_version":3,"structure":{"sample_ps":1,"domains":{"io":{"vdd":"rail","vss":"vss"}},"ports":{"acmi":[{"port":"pad","node":"pad"}]}},"observe":{"probes":["pad","rail"]}}"#);
        let mut wave = bench.run("dut", ICARUS);
        let events = fs::read_to_string(bench.0.join("cosim.events")).unwrap();
        let net = NortonNet::resolve(&drivers)?;
        assert_eq!(net.j, 0.6 / 110.);
        for (name, value) in [
            ("up", net.up),
            ("down", net.down),
            ("g", net.g),
            ("j", net.j),
            ("c", net.cap),
        ] {
            let expected = format!(
                "0.0000000000000000\td2a_real\tpad__{name}\t{:016x}",
                value.to_bits()
            );
            assert!(events.lines().any(|line| line == expected), "{expected}");
        }
        let record = (events, wave.column("v(pad)"), wave.column("v(rail)"));
        assert_eq!(reference.get_or_insert_with(|| record.clone()), &record);
        assignments.rotate_left(1);
        drivers.rotate_left(1);
    }
    Ok(())
}

#[test]
fn m35_1_sampled_protocol_transactors() {
    // Each positive edge advances one half-bit. Check the loaded analog
    // pads after each edge, including the open-drain turnaround for ACK.
    let b = Bench::new();
    let pins = [
        "scl", "sda", "sck", "csn", "mosi", "q0", "q1", "q2", "q3", "tx", "tck", "tms", "tdi",
    ];
    let mut deck =
        "Serial pads\nVdd vdd 0 1\nVclk clk 0 PULSE(0 1 250p 1p 1p 499p 1n)\n".to_string();
    let mut ports = vec![];
    let mut probes = vec![];
    let mut bindings = vec![];
    let mut drives = String::new();
    for pin in pins {
        deck.push_str(&format!("R{pin} {pin} vdd 1k\n"));
        ports.push(format!("inout EEnet {pin}"));
        probes.push(format!(r#""{pin}""#));
        bindings.push(format!(r#"{{"port":"{pin}","node":"{pin}"}}"#));
        if matches!(pin, "sda" | "scl") {
            drives.push_str(&format!(
                "assign {pin} = ee_abs(!d_{pin}, 0.0, 10.0, 0.0);\n"
            ));
        } else {
            drives.push_str(&format!(
                "assign {pin} = ee_abs(1, d_{pin} ? 1.0 : 0.0, 10.0, 0.0);\n"
            ));
        }
    }
    b.put("model.sp", &format!("{deck}.tran 500p 38n\n.end\n"));
    b.put("pins.json", &format!(r#"{{"schema_version":3,"structure":{{"sample_ps":500,"ports":{{"a2d":[{{"port":"clk","node":"clk"}}],"io_udn":[{}]}}}},"observe":{{"probes":[{}]}}}}"#,bindings.join(","),probes.join(",")));
    b.put(
        "model.sv",
        &format!(
            r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(input logic clk, {});
    integer p = 0;
    always @(posedge clk) p <= p + 1;
    wire [7:0] data = 8'h96;
    // SPI mode 0 and quad data phase, MSB first.
    wire d_csn = p < 2 || p >= 18;
    wire d_sck = !d_csn && p[0];
    wire d_mosi = d_csn ? 0 : data[7-(p-2)/2];
    wire [31:0] word = 32'h3ac59e70;
    wire [3:0] quad = d_csn ? 0 : word >> (4*(7-(p-2)/2));
    wire d_q0 = quad[0], d_q1 = quad[1], d_q2 = quad[2], d_q3 = quad[3];
    // I2C START, address + write bit, target ACK and STOP.
    wire d_scl = p < 2 || p >= 21 || p[0];
    wire d_sda = p == 0 || p >= 22 || (p >= 2 && p < 18 && data[7-(p-2)/2])
                 || p == 18 || p == 19;
    assign sda = ee_abs(p == 18 || p == 19, 0.0, 10.0, 0.0);
    // UART 8N1 with two phases per bit.
    wire d_tx = p < 2 || p >= 20 || (p >= 4 && data[(p-4)/2]);
    // JTAG: five reset clocks, idle, select DR, capture, shift, update, idle.
    wire d_tck = p[0];
    wire d_tms = p/2 < 5 || p/2 == 6 || p/2 == 16 || p/2 == 17;
    wire d_tdi = p >= 18 && p < 34 && data[p/2-9];
    {drives}
endmodule"#,
            ports.join(", ")
        ),
    );
    let sync = if cfg!(unix) { "vpi" } else { "sv" };
    let mut wave = b.run(
        "dut",
        &[
            "--digital-backend",
            "icarus",
            "--sync",
            sync,
            "--mode",
            "sampled",
        ],
    );
    let columns = pins.map(|pin| wave.column(&format!("v({pin})")));
    let bit = |pin: &str, phase: usize| {
        let v = columns[pins.iter().position(|&s| s == pin).unwrap()][phase * 2];
        assert!(
            (v - 1.).abs() < 1e-8 || (v - 1. / 101.).abs() < 1e-8,
            "{pin} {phase}: {v}"
        );
        u32::from(v > 0.5)
    };
    let serial = |pin: &str, start: usize| {
        (0usize..8).fold(0, |acc, i| (acc << 1) | bit(pin, start + 2 * i))
    };
    assert_eq!(serial("sda", 3), 0x96);
    for (p, state) in [(0, 3), (1, 2), (19, 2), (20, 0), (21, 2), (22, 3)] {
        assert_eq!(2 * bit("scl", p) + bit("sda", p), state);
    }
    assert_eq!(serial("mosi", 3), 0x96);
    assert_eq!((bit("csn", 1), bit("csn", 18)), (1, 1));
    let mut word = 0;
    for p in (3..18).step_by(2) {
        assert_eq!((bit("sck", p - 1), bit("sck", p), bit("csn", p)), (0, 1, 0));
        for pin in ["q3", "q2", "q1", "q0"] {
            word = (word << 1) | bit(pin, p);
        }
    }
    assert_eq!(word, 0x3ac59e70);
    assert_eq!((bit("tx", 3), serial("tx", 5), bit("tx", 21)), (0, 0x69, 1));
    assert_eq!(serial("tdi", 19), 0x69);
    for (i, tms) in "1111101000000000110".bytes().enumerate() {
        assert_eq!(bit("tck", 2 * i + 1), 1);
        assert_eq!(bit("tms", 2 * i + 1), u32::from(tms - b'0'));
    }
}
