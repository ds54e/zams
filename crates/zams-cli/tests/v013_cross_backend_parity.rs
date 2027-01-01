//! One sampled circuit for native SV, portable SV, DPI and typed runner V4.
//! Each backend must match both the circuit solution and the runner-core recording.
#![cfg(unix)]
#![forbid(unsafe_code)]

#[path = "support/test_dir.rs"]
mod test_dir;
#[path = "cosim/verilator.rs"]
mod verilator;
#[path = "support/xezim.rs"]
mod xezim;

use std::{
    env, fs,
    io::Cursor,
    path::{Path, PathBuf},
    process::Command,
    sync::OnceLock,
};
use zams_cli::{
    fst::{
        Decl::{Scope, Upscope, Var},
        Kind::{Real, Vector, Wire},
        Writer,
    },
    zwf::Reader,
};

const DECK: &str = "Cross-backend parity
Vdd vdd 0 1
Vmid mid 0 0.5
Vstep step 0 PWL(0 0 1p 0 2p 1 4p 1)
Vin vin 0 PWL(0 1.0000000000000002 1p 1.0000000000000002 2p 0.3750000000000002 4p 0.3750000000000002)
Rlo lo 0 4
Rhi hi 0 4
Rx unknown 0 4
Ro vdd z_released 4
Rf vdd finite 8
Rload load 0 4
Rbits bits 0 4
Rp p 0 4
.tran 1p 4p
.end
";

fn mapping(backend: &str, portable: bool) -> String {
    let pad = if matches!(backend, "icarus" | "xezim") {
        r#""io_udn":[{"node":"p","port":"pad"}]"#
    } else {
        r#""io_real":[{"node":"p","sense_port":"pad","g_port":"pad__g","j_port":"pad__j"}]"#
    };
    format!(
        r#"{{
    "schema_version":3,"structure":{{ "sample_ps":1, "portable_udn":{portable},
    "settings":{{"vdd":"vdd", "r_on":4, "r_off":8, "tr_ps":0}},"ports":{{
    "a2d":[{{"port":"rx","nodes":["step","vdd","mid"],"x_policy":"x"}}],
    "d2a":[{{"port":"bus","nodes":["lo","hi","unknown","z_released"],"rz":"inf"}},
           {{"port":"leak","node":"finite"}}],
    "a2d_real":[{{"port":"sample","node":"vin","delta_abs":0.5}}],
    "d2a_real":[{{"port":"echo","node":"load","r_ohm":4}},
                {{"port":"raw","node":"bits","r_ohm":4}}],
    {pad}
}}}}}}"#
    )
}

const SV: &str = r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(input [2:0] rx, output [3:0] bus, output leak,
           input real sample, output real echo, output [63:0] raw, inout norton_net pad);
    import zams_norton_pkg::*;
    assign bus = {1'bz, rx};
    assign leak = 1'bz;
    always @* echo = sample;
    assign raw = rx[0] ? 64'd1 : 64'h8000000000000000;
    assign pad = norton_thv(1, 2.0, 4.0);
    assign pad = norton_isrc(1, -1.0);
    assign pad = norton_thv(rx[0], 0.5, 2.0);
endmodule
"#;

// Verilator carries aval on the pins and bval in the DPI package.
const DPI: &str = r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(input [2:0] rx, output [3:0] bus, output leak,
           input real sample, output real echo, output [63:0] raw,
           input [63:0] pad, output [63:0] pad__g, pad__j);
    import zams_norton_pkg::*;
    assign zams_dpi::sense_four_state = '1;
    assign zams_dpi::drive_bval = {2'b11, zams_dpi::sense_bval};
    assign bus = {1'b0, rx};
    assign leak = 1'b0;
    always @* echo = sample;
    assign raw = rx[0] ? 64'd1 : 64'h8000000000000000;
    __zams_norton_resolve #(3) sum({norton_thv(rx[0], 0.5, 2.0),
        norton_thv(1, 2.0, 4.0), norton_isrc(1, -1.0)}, pad__g, pad__j);
endmodule
"#;

// Celox accepts the resolved contribution as a pair of unidirectional pins.
const CELOX: &str = r#"module dut(input logic [2:0] rx, output logic [3:0] bus, output logic leak,
           input real sample, output real echo, output [63:0] raw,
           input real pad, output real pad__g, pad__j);
    assign bus = {1'bz, rx};
    assign leak = 1'bz;
    assign echo = sample;
    assign raw = rx[0] ? 64'd1 : 64'h8000000000000000;
    assign pad__g = rx[0] ? 0.75 : 0.25;
    assign pad__j = rx[0] ? -0.25 : -0.5;
endmodule
"#;

// Veryl carries binary64 words on packed pins. The two Norton outputs
// encode the same resolved conductance and current as the SV drivers.
const VERYL: &str = r#"pub module dut (
    rx: input logic<3>, bus: output logic<4>, leak: output logic,
    sample: input bit<64>, echo: output bit<64>, raw: output bit<64>,
    pad: input bit<64>, conductance: output bit<64>, current: output bit<64>,
) {
    assign bus = {1'bz, rx};
    assign leak = 1'bz;
    assign echo = sample;
    assign raw = if rx[0] ? 64'd1 : 64'h8000000000000000;
    assign conductance = if rx[0] ? 64'h3fe8000000000000 : 64'h3fd0000000000000;
    assign current = if rx[0] ? 64'hbfd0000000000000 : 64'hbfe0000000000000;
}
"#;

// Vin falls by 0.625 V over 1 ps. The 0.5 V observation threshold triggers
// at 1.8 ps. The sample and its echo must retain the low bits at both levels.
const SAMPLE: f64 = 1.0000000000000002;
const NEXT: f64 = SAMPLE - 0.5;
const TINY: f64 = f64::from_bits(1);

// Settled values before and after the 2 ps delivery. The open Z pin sees
// only its pull-up. The finite Z pin has an 8 ohm pull-up and an 8 ohm
// return, different from the 4 ohm on resistance. The unknown driver connects
// both rails, so its extra load to ground makes a three-way divider.
// V(p) = I_eq / (G_eq + 1/4) for the shunt Rp.
const ANALOG: &[(&str, f64, f64)] = &[
    ("v(0)", 0., 0.),
    ("v(bits)", 0., 0.),
    ("v(finite)", 0.5, 0.5),
    ("v(hi)", 0.5, 0.5),
    ("v(lo)", 0., 0.5),
    ("v(load)", SAMPLE / 2., NEXT / 2.),
    ("v(mid)", 0.5, 0.5),
    ("v(p)", -1., -0.25),
    ("v(step)", 0., 1.),
    ("v(unknown)", 1. / 3., 1. / 3.),
    ("v(vdd)", 1., 1.),
    ("v(vin)", SAMPLE, SAMPLE - 0.625),
    ("v(z_released)", 1., 1.),
    ("r(sample)", SAMPLE, NEXT),
    ("r(pad)", -1., -0.25),
    ("r(echo)", SAMPLE, NEXT),
    ("r(raw)", -0., TINY),
    ("r(pad__g)", 0.25, 0.75),
    ("r(pad__j)", -0.5, -0.25),
];

fn check_samples(backend: &str, bytes: &[u8]) {
    let mut wave = Reader::open(Cursor::new(bytes)).unwrap();
    assert_eq!(wave.rows(), 5, "{backend}");
    let mut check = |label: &str, expected: [f64; 5]| {
        let col = wave
            .labels()
            .iter()
            .position(|s| s == label)
            .unwrap_or_else(|| panic!("{backend} missing {label}"));
        let actual = wave.samples(col, 0..5).unwrap();
        for (tick, (&value, want)) in actual.iter().zip(expected).enumerate() {
            assert_eq!(
                value.to_bits(),
                want.to_bits(),
                "{backend} {label} at {tick} ps: got {value:?}, expected {want:?}"
            );
        }
    };
    check("time_s", [0., 1e-12, 2e-12, 3e-12, 4e-12]);
    let digital = [
        ("d(bus[0])", 0., 1.),
        ("d(bus[1])", 1., 1.),
        ("d(bus[2])", 2., 2.),
        ("d(bus[3])", 3., 3.),
        ("d(leak)", 3., 3.),
        ("d(rx[0])", 0., 1.),
        ("d(rx[1])", 1., 1.),
        ("d(rx[2])", 2., 2.),
    ];
    for &(name, a, b) in ANALOG.iter().chain(&digital) {
        check(name, [a, a, b, b, b]);
    }
}

// Build a complete expected FST from circuit values and crossing times,
// independently of the CLI's XWF2 / event-log merge and bus packing.
fn expected_fst() -> Vec<u8> {
    let mut decls = vec![Scope("cosim"), Scope("analog")];
    decls.extend(ANALOG.iter().map(|&(name, _, _)| Var(name, Real)));
    decls.extend([
        Upscope,
        Scope("digital"),
        Var("bus[3:0]", Vector(4)),
        Var("leak", Wire),
        Var("rx[2:0]", Vector(3)),
        Upscope,
        Upscope,
    ]);
    let mut out = Cursor::new(Vec::new());
    let mut fst = Writer::new_scoped(&mut out, decls).unwrap();
    let bus = ANALOG.len();
    let rx = bus + 2;
    for (i, &(name, a, _)) in ANALOG.iter().enumerate() {
        if name == "r(pad)" {
            fst.change_at(0, i, 0.).unwrap(); // DC before the first drive
        }
        fst.change_at(0, i, a).unwrap();
    }
    fst.change_vector_at(0, bus, b"zx10").unwrap();
    fst.change_vector_at(0, bus + 1, b"z").unwrap();
    fst.change_vector_at(0, rx, b"x10").unwrap();
    // PWL voltages hold through 1 ps. The receiver crosses 1/3 and 2/3 V
    // between sample ticks, while the output changes on the next delivery.
    for (i, &(name, a, b)) in ANALOG.iter().enumerate() {
        if name.starts_with("v(") && a.to_bits() != b.to_bits() {
            fst.change_at(1000, i, a).unwrap();
        }
    }
    fst.change_vector_at(1333, rx, b"x1x").unwrap();
    fst.change_vector_at(1667, rx, b"x11").unwrap();
    let sample = ANALOG.iter().position(|v| v.0 == "r(sample)").unwrap();
    fst.change_at(1800, sample, NEXT).unwrap();
    fst.change_vector_at(2000, bus, b"zx11").unwrap();
    for (i, &(_, a, b)) in ANALOG.iter().enumerate() {
        if i != sample && a.to_bits() != b.to_bits() {
            fst.change_at(2000, i, b).unwrap();
        }
    }
    fst.time(4000).unwrap();
    fst.finish().unwrap();
    out.into_inner()
}

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn success(cmd: &mut Command) {
    let out = cmd.output().unwrap_or_else(|e| panic!("{cmd:?}: {e}"));
    assert!(
        out.status.success(),
        "{cmd:?} {}\n{}\n{}",
        out.status,
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

struct Recording {
    wave: Vec<u8>,
    events: String,
    fst: Vec<u8>,
}

fn run(backend: &str, bin: &Path, sync: &str) -> Recording {
    let dir = Dir(test_dir::create("v013-parity"));
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&dir.0)
        .env_remove("ZAMS_VERYL_RUNNER")
        .args([
            "cosim",
            "--netlist",
            "c.sp",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--mode",
            "sampled",
            "--wave-grid",
            "uniform",
            "--fst-out",
            "trace.fst",
            "--digital-backend",
            backend,
            "--digital-bin",
        ])
        .arg(bin);
    let source = if backend == "veryl" {
        cmd.args(["--veryl", "dut.veryl"]);
        "dut.veryl"
    } else {
        cmd.args(["--sv", "dut.sv"]);
        "dut.sv"
    };
    let design = match backend {
        "cmd" => {
            cmd.args(["--runner-a2d", "rx:3 sample:wreal pad:real"]);
            CELOX
        }
        "celox" => CELOX,
        "veryl" => {
            cmd.args([
                "--runner-d2a",
                "bus:4 leak:1 echo:real raw:real conductance,current:norton_net",
            ]);
            VERYL
        }
        "verilator" => {
            verilator::configure(&mut cmd);
            DPI
        }
        _ => {
            cmd.args(["--sync", sync]);
            SV
        }
    };
    let portable = backend == "icarus" || sync == "vpi";
    fs::write(dir.0.join("c.sp"), DECK).unwrap();
    fs::write(dir.0.join("map.json"), mapping(backend, portable)).unwrap();
    fs::write(dir.0.join(source), design).unwrap();
    success(&mut cmd);
    let wave = fs::read(dir.0.join("cosim.zwf")).unwrap();
    check_samples(backend, &wave);
    Recording {
        wave,
        events: fs::read_to_string(dir.0.join("cosim.events")).unwrap(),
        fst: fs::read(dir.0.join("trace.fst")).unwrap(),
    }
}

// Link the actual dependency-free runner-core in a temporary directory. Its
// standalone DFF and this peer use the public V4 bridge
// even on machines with no HDL toolchain or prebuilt Celox runner.
const PEER: &str = r#"
use std::{env, io};
use zams_cosim_runner_core::{
    BridgeV4, FrameV4, LogicVector, NortonNet, PortValue::*, ProtocolCapabilities,
    Result, PROTOCOL_V4,
};

fn main() -> Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    if args == ["--protocol"] {
        println!("{PROTOCOL_V4}");
        return Ok(());
    }
    for flag in ["--stdio", "sample:real", "pad__g,pad__j:norton_net"] {
        assert!(args.iter().any(|a| a == flag), "{args:?}");
    }
    let caps = ProtocolCapabilities {
        checkpoint: false, observe:false, snapshot:false,
        multi_island: false,
        ..ProtocolCapabilities::FULL
    };
    assert_eq!(caps.flags(), 0x07);
    let names=|flag:&str|args.windows(2).filter(|a|a[0]==flag).map(|a|a[1].clone()).collect::<Vec<_>>();
    let offer=zams_cosim_runner_core::layout::offer(args[args.iter().position(|x|x=="--quantum-fs").unwrap()+1].parse().unwrap(),false,&names("--a2d"),&names("--d2a"));
    let mut bridge = BridgeV4::accept(io::stdin().lock(), io::stdout().lock(), &offer)?;
    assert_eq!(bridge.capabilities(), caps);
    for (tick, pad) in [0., -1., -1., -0.25, -0.25].into_iter().enumerate() {
        let tick = tick as u64;
        let high = tick >= 2;
        let bits = if high { 0x3fe0000000000002 } else { 0x3ff0000000000001 };
        let sample = Real(f64::from_bits(bits));
        let aval = if high { 0b111 } else { 0b110 };
        let sense = FrameV4::Sense {
            tick,
            values: vec![
                Logic(LogicVector::new(3, vec![aval], vec![0b100])?),
                sample.clone(),
                Real(pad),
            ],
        };
        assert_eq!(bridge.receive()?, Some(sense));
        let (g_eq, i_eq) = if high { (0.75, -0.25) } else { (0.25, -0.5) };
        bridge.send(&FrameV4::Drive {
            tick,
            values: vec![
                Logic(LogicVector::new(4, vec![aval], vec![0b1100])?),
                Logic(LogicVector::new(1, vec![0], vec![1])?),
                sample,
                Real(if high { f64::from_bits(1) } else { -0. }),
                Norton(NortonNet { up:0.,down:0.,cap:0., g_eq, i_eq }),
            ],
        })?;
    }
    assert_eq!(bridge.receive()?, None);
    Ok(())
}
"#;

fn reference() -> &'static Recording {
    static REFERENCE: OnceLock<Recording> = OnceLock::new();
    REFERENCE.get_or_init(|| {
        let dir = Dir(test_dir::create("v013-runner"));
        let core = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tools/zams-cosim-runner-core/src/lib.rs");
        let rustc = env::var_os("RUSTC").unwrap_or_else(|| "rustc".into());
        success(
            Command::new(&rustc)
                .current_dir(&dir.0)
                .args([
                    "--edition=2021",
                    "--crate-type=rlib",
                    "--crate-name=zams_cosim_runner_core",
                ])
                .arg(core),
        );
        fs::write(dir.0.join("peer.rs"), PEER).unwrap();
        success(Command::new(rustc).current_dir(&dir.0).args([
            "--edition=2021",
            "--extern",
            "zams_cosim_runner_core=libzams_cosim_runner_core.rlib",
            "peer.rs",
        ]));
        run("cmd", &dir.0.join("peer"), "v3")
    })
}

fn check_bytes(label: &str, actual: &[u8], expected: &[u8]) {
    assert_eq!(actual.len(), expected.len(), "{label} length");
    if let Some(i) = actual.iter().zip(expected).position(|(a, b)| a != b) {
        panic!(
            "{label} differs at byte {i}: got {:#04x}, expected {:#04x}",
            actual[i], expected[i]
        );
    }
}

#[test]
fn runner_core_v2_host_and_scoped_fst() {
    check_bytes("runner-core scoped FST", &reference().fst, &expected_fst());
}

fn compare(backend: &str, bin: &Path, sync: &str) {
    let expected = reference();
    eprintln!("Checking {backend} {sync} via {}", bin.display());
    let actual = run(backend, bin, sync);
    assert_eq!(actual.events, expected.events, "{backend} {sync} events");
    check_bytes(
        &format!("{backend} {sync} XWF2"),
        &actual.wave,
        &expected.wave,
    );
    check_bytes(&format!("{backend} {sync} FST"), &actual.fst, &expected.fst);
}

#[test]
fn xezim_native_and_vpi_zero_ulp() {
    if let Some(bin) = xezim::binary() {
        compare("xezim", &bin, "sv");
        compare("xezim", &bin, "vpi");
    }
}

#[test]
fn iverilog_portable_and_vpi_zero_ulp() {
    if let Some(bin) = on_path("iverilog") {
        compare("icarus", &bin, "sv");
        compare("icarus", &bin, "vpi");
    } else {
        eprintln!("Skipping Icarus because iverilog is unavailable");
    }
}

#[test]
fn verilator_dpi_zero_ulp() {
    if verilator::available() {
        compare("verilator", Path::new("verilator"), "dpi");
    }
}

fn on_path(name: &str) -> Option<PathBuf> {
    env::split_paths(&env::var_os("PATH")?)
        .map(|dir| dir.join(name))
        .find(|p| p.is_file())
        .map(|p| zams_api::clean_canonicalize(&p).unwrap())
}

fn runner(backend: &str) -> Option<PathBuf> {
    let key = format!("ZAMS_{}_RUNNER", backend.to_ascii_uppercase());
    if let Some(bin) = env::var_os(&key).filter(|b| !b.is_empty()) {
        return Some(
            zams_api::clean_canonicalize(&PathBuf::from(bin)).expect("resolve configured runner"),
        );
    }
    let zams = Path::new(env!("CARGO_BIN_EXE_zams"));
    let target = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("../../tools/zams-cosim-{backend}/target"));
    for name in &[format!("zams-{backend}-cosim"), format!("{backend}-cosim")] {
        for path in [
            zams.with_file_name(name),
            target.join("debug").join(name),
            target.join("release").join(name),
        ] {
            if path.is_file() {
                return Some(path);
            }
        }
        if let Some(bin) = on_path(name) {
            return Some(bin);
        }
    }
    None
}

#[test]
fn celox_v2_zero_ulp() {
    if let Some(bin) = runner("celox") {
        compare("celox", &bin, "v3");
    } else {
        assert_ne!(
            env::var("ZAMS_REQUIRE_CELOX").as_deref(),
            Ok("1"),
            "celox-cosim is required"
        );
        eprintln!("Skipping Celox V4. Set ZAMS_CELOX_RUNNER or install celox-cosim.");
    }
}

#[test]
fn veryl_v2_zero_ulp() {
    if let Some(bin) = runner("veryl") {
        compare("veryl", &bin, "v3");
    } else {
        assert_ne!(
            env::var("ZAMS_REQUIRE_VERYL").as_deref(),
            Ok("1"),
            "veryl-cosim is required"
        );
        eprintln!("Skipping Veryl V4. Set ZAMS_VERYL_RUNNER or install veryl-cosim.");
    }
}
