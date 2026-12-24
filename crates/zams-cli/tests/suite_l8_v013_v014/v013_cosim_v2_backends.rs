//! Exercise the real CLI, including the VPI shim, DPI harness and FST writer.
#![cfg(unix)]

#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../cosim/verilator.rs"]
mod verilator;
#[path = "../support/xezim.rs"]
mod xezim;

use std::{fs, path::PathBuf, process::Command};
use zams_cli::xwf2::Reader;

struct Dir(PathBuf);
impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const UDN: &str = r#""io_udn":[{"node":"p","port":"pad"}]"#;
const PAIR: &str =
    r#""io_real":[{"node":"p","sense_port":"pad","g_port":"pad__g","j_port":"pad__j"}]"#;

fn design(backend: &str, portable: bool) -> String {
    let (pins, outputs) = match backend {
        "verilator" => (
            "input [63:0] pad, output [63:0] pad__g, pad__j",
            r#"
    assign zams_dpi::sense_four_state = '1;
    initial #1 if (rx != {1'b1, 62'b0, 2'b11} ||
                   zams_dpi::sense_bval != {1'b1, 62'b0, 2'b10}) $fatal(1, "sense planes");
    assign zams_dpi::drive_bval = {zams_dpi::sense_bval[64], 2'b11, planes[63:0]};
    assign bus = {rx[64], 2'b01, planes[127:64]};
    __zams_norton_resolve #(4) sum({
        norton_pair(0.25, 0.5), norton_isrc(1, -1e16),
        norton_isrc(1, 1e16), norton_isrc(1, -0.75)}, pad__g, pad__j);
"#,
        ),
        _ => (
            "inout norton_net pad",
            r#"
    assign bus = {rx[64], 2'bzx, logic_unpack(planes[127:64], planes[63:0])};
    initial #1 if (rx !== {1'bx, 62'b0, 2'bx1}) $fatal(1, "sense value");
    initial #1 if (logic_planes(bus[63:0]) !== planes) $fatal(1, "plane round trip");
    assign pad = @DRIVER@;
    assign pad = norton_isrc(1, 1e16);
    assign pad = norton_isrc(1, -0.75);
    assign pad = norton_isrc(1, -1e16);
"#,
        ),
    };
    // The CLI lowers direct Thevenin and current drivers on portable UDNs.
    let driver = if portable {
        "norton_thv(1, 2.0, 4.0)"
    } else {
        "norton_pair(0.25, 0.5)"
    };
    let outputs = outputs.replace("@DRIVER@", driver);
    // A mask-only event at 2 ps changes X/Z to 1/0. Its aval stays fixed.
    format!(
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(input [64:0] rx, output [66:0] bus, input real near_one, output real echo,
           output [63:0] raw, {pins});
    import zams_norton_pkg::*;
    reg active = 1;
    reg tiny = 0;
    initial begin #2 active = 0; #1 tiny = 1; end
    wire [127:0] planes = logic_resolve(
        {{64'haaaaaaaaaaaaaaaa, active ? 64'h3333333333333333 : 64'b0}},
        {{64'b0, 64'hffffffffffffffff}});
    initial begin
        // Opposing known drivers resolve to X, Z is neutral.
        if (logic_resolve(128'b0, {{64'hffffffffffffffff, 64'b0}}) !== {{128{{1'b1}}}})
            $fatal(1, "conflicting drivers");
    end
    always @* echo = near_one;
    assign raw = real_bits(real_from_bits(tiny ? 64'd1 : 64'h8000000000000000));
    {outputs}
endmodule
"#
    )
}

fn run(backend: &str, bin: PathBuf, sync: &str) -> Vec<u8> {
    let dir = Dir(test_dir::create("cosim-v2"));
    let put = |name: &str, data: &str| fs::write(dir.0.join(name), data).unwrap();
    put("c.sp", "V2\nVdd vdd 0 1\nVx x 0 0.5\nVin vin 0 1.0000000000000002\nRp p 0 4\nRa a 0 10\nRb b 0 10\nRd d 0 10\n.tran 1p 4p\n.end\n");
    let dpi = backend == "verilator";
    let net = if dpi { PAIR } else { UDN };
    let portable = backend == "icarus" || sync == "vpi";
    let nodes = ["d"; 67];
    let mut senses = ["0"; 65];
    senses[0] = "vdd";
    senses[1] = "x";
    senses[64] = "x";
    put(
        "map.json",
        &format!(
            r#"{{
        "schema_version":3,"structure":{{"portable_udn":{portable},"ports":{{
        "a2d":[{{"port":"rx","nodes":{senses:?},"x_policy":"x"}}],
        "d2a":[{{"port":"bus","nodes":{nodes:?},"tr_ps":0}}],
        "a2d_real":[{{"port":"near_one","node":"vin"}}],
        "d2a_real":[{{"port":"echo","node":"a","r_ohm":10}},
                    {{"port":"raw","node":"b","r_ohm":10}}],
        {net}
    }}}}}}"#
        ),
    );
    put("dut.sv", &design(backend, portable));
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    if dpi {
        verilator::configure(&mut cmd);
    }
    let out = cmd
        .current_dir(&dir.0)
        .args([
            "cosim",
            "c.sp",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--sync",
            sync,
            "--digital-backend",
            backend,
            "--digital-bin",
        ])
        .arg(bin)
        .args(["--wave-grid", "uniform", "--fst-out", "trace.fst"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{backend} {sync}\n{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let mut wave = Reader::open(fs::File::open(dir.0.join("cosim.xwf2")).unwrap()).unwrap();
    assert_eq!(wave.rows(), 5);
    let mut check = |name: &str, expected: [f64; 5]| {
        let i = wave.labels().iter().position(|s| s == name).unwrap();
        let samples = wave.samples(i, 0..5).unwrap();
        assert_eq!(
            samples
                .iter()
                .copied()
                .map(f64::to_bits)
                .collect::<Vec<_>>(),
            expected.map(f64::to_bits),
            "{backend} {sync} {name} {samples:?}"
        );
    };
    for k in 0..64 {
        let before = [3., 2., 0., 1.][k % 4];
        let after = (k % 2) as f64;
        check(
            &format!("d(bus[{k}])"),
            [before, before, after, after, after],
        );
    }
    check("d(rx[64])", [2.; 5]);
    check("d(bus[64])", [2.; 5]);
    check("d(bus[65])", [3.; 5]);
    check("d(bus[66])", [2.; 5]);
    check("r(echo)", [1.0000000000000002; 5]);
    let tiny = f64::from_bits(1);
    check("r(raw)", [-0., -0., -0., tiny, tiny]);
    check("r(pad__g)", [0.25; 5]);
    check("r(pad__j)", [-0.25; 5]);
    check("r(pad)", [-0.5; 5]);

    let fst = fs::read(dir.0.join("trace.fst")).unwrap();
    // FST_BL_HDR end time in fs and scope count (cosim, analog, digital).
    assert_eq!(&fst[17..25], &4000_u64.to_be_bytes());
    assert_eq!(&fst[41..49], &3_u64.to_be_bytes());
    check_hierarchy(&fst, wave.labels());
    fst
}

fn check_hierarchy(fst: &[u8], labels: &[String]) {
    use std::io::Cursor;
    use zams_cli::fst::{
        Decl::{Scope, Upscope, Var},
        Kind::{Real, Vector},
        Writer,
    };
    let mut declarations = vec![Scope("cosim"), Scope("analog")];
    for label in labels {
        if label.starts_with("v(") || label.starts_with("r(") {
            declarations.push(Var(label, Real));
        }
    }
    declarations.extend([
        Upscope,
        Scope("digital"),
        Var("bus[66:0]", Vector(67)),
        Var("rx[64:0]", Vector(65)),
        Upscope,
        Upscope,
    ]);
    // Compare the complete compressed hierarchy and geometry before value data.
    let mut expected = Cursor::new(Vec::new());
    Writer::new_scoped(&mut expected, declarations).unwrap();
    let blocks = expected.into_inner();
    assert_eq!(&fst[330..blocks.len()], &blocks[330..]);
}

#[test]
fn runner_v2_multiword_logic_real_and_norton_zero_ulp() {
    let mut peers = vec![];
    if Command::new("iverilog").arg("-V").output().is_ok() {
        peers.push(("icarus", "iverilog".into(), "vpi"));
        peers.push(("icarus", "iverilog".into(), "sv"));
    }
    if let Some(bin) = xezim::binary() {
        peers.push(("xezim", bin.clone(), "sv"));
        peers.push(("xezim", bin, "vpi"));
    }
    if verilator::available() {
        peers.push(("verilator", "verilator".into(), "sv"));
    }
    if peers.is_empty() {
        eprintln!("Skipping backend comparison because no SV simulator is installed");
        return;
    }
    let mut reference = None;
    for (backend, bin, sync) in peers {
        let fst = run(backend, bin, sync);
        if let Some(expected) = &reference {
            assert!(expected == &fst, "{backend} {sync} FST differs");
        } else {
            reference = Some(fst);
        }
    }
}
