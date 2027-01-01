//! The same indexed calls in four independent decks have different masters
//! and different available adapters. Power-good crosses back through the DUT
//! to enable the other three islands.
use super::{fails, xezim, Project, Recording, ICARUS};
use std::fs;

const DUAL_LDO: &str = "Dual LDO
.subckt pass_stage i o
Rpass i o 10
.ends
.subckt pass_stage__osdi i o
Rpass i o 40
.ends
.subckt dual_ldo en main aux
Eref ref 0 en 0 0.9
Xleg[0] ref main pass_stage
Xleg[1] ref aux pass_stage
.ends
Xbank pad main aux dual_ldo
Rmain main 0 1k
Raux aux 0 500
Vdd vdd 0 1
.tran 1p 80p
.end";

const SSTL2: &str = "SSTL-2 data and strobe termination
.subckt termination p bias
Rt p bias 50
.ends
.subckt byte_lane data dq dqs vtt
Rdata data dq 50
Xleg[0] dq vtt termination
Xleg[1] dqs vtt termination
.ends
.subckt byte_lane__rtl data dq dqs vtt
Rdata data dq 25
Xleg[0] dq vtt termination
Xleg[1] dqs vtt termination
.ends
Xbank pad dq dqs vtt byte_lane
Rstrobe dqs 0 50
Vtt vtt 0 1.25
Vdd vdd 0 2.5
.tran 1p 80p
.end";

const SAR: &str = "SAR ADC binary weighted trial DAC
.subckt bit_switch bit rnm out
Ron bit out 1k
.ends
.subckt bit_switch__svrnm bit rnm out
Edrive src 0 rnm 0 1
Ron src out 1k
.ends
.subckt dac trial rnm out
Xleg[0] 0 rnm out bit_switch
Xleg[1] trial rnm out bit_switch m=2
Rdummy out 0 1k
.ends
Xbank pad rnm dac dac
Rtrial pad 0 10k
Rrnm rnm 0 990
Vin vin 0 0.68
Ecmp err 0 vin dac 1
Vdd vdd 0 1
.tran 1p 80p
.end";

const PLL: &str = "PLL charge pump and loop filter
.subckt pump_leg gate p n
Gpump n p gate 0 100u
.ends
.subckt pump_leg__osdi gate p n
Gpump n p gate 0 200u
.ends
.subckt charge_pump up down ctrl enabled=1
.if enabled
Xleg[0] up ctrl 0 pump_leg
.endif
Xleg[1] down 0 ctrl pump_leg
.ends
Xbank pad down ctrl charge_pump
Vdown down 0 0.25
Rleak ctrl 0 1k
Cfilt ctrl 0 1f
Etune tune 0 ctrl 0 2
Vdd vdd 0 1
.tran 0.1p 80p
.end";

const DECKS: [(&str, &str); 4] = [
    ("dut.sp", DUAL_LDO),
    ("sstl.sp", SSTL2),
    ("sar.sp", SAR),
    ("pll.sp", PLL),
];

const SOURCES: [&str; 2] = ["-f", "project.f"];
const PROBES: &str = "v(ldo.pad),v(ldo.main),v(ldo.aux),v(io.pad),v(io.dq),v(io.dqs),v(adc.pad),v(adc.dac),v(adc.err),v(pll.pad),v(pll.ctrl),v(pll.tune),d(good)";

fn project() -> Project {
    let p = Project::new(DUAL_LDO);
    for (name, deck) in &DECKS[1..] {
        p.write(name, deck);
    }
    p.write(
        "map.json",
        r#"{"schema_version":3,"structure":{
        "islands":{"ldo":"dut.sp","io":"sstl.sp","adc":"sar.sp","pll":"pll.sp"},
        "sample_ps":1,"ports":{
        "d2a":[{"port":"enable","node":"ldo.pad"},
               {"port":"data","node":"io.pad","vdd":"vdd","vss":"0"},
               {"port":"trial","node":"adc.pad"},
               {"port":"up","island":"pll","node":"pad"}],
        "a2d":[{"port":"good","node":"ldo.main"}],
        "d2a_real":[{"port":"msb","node":"adc.rnm","r_ohm":10,"dc_v":0}]
    }}}"#,
    );
    fs::create_dir_all(p.0.join("rtl lists/include")).unwrap();
    p.write(
        "project.f",
        "+define+START_PS=5\r\n-f \"rtl lists/top.f\"\r\n",
    );
    p.write(
        "rtl lists/top.f",
        "+incdir+include\n\"power sequence.sv\" // DUT",
    );
    p.write("rtl lists/include/trial.svh", "`define MSB_V 0.75\n");
    p.write(
        "rtl lists/power sequence.sv",
        r#"`timescale 1ps/1ps
`include "trial.svh"
module dut(input wire good, output reg enable, output wire data, trial, up, output real msb);
initial begin enable=0; #`START_PS enable=1; end
assign data=good;
assign trial=good;
assign up=good;
always @* msb = good ? `MSB_V : 0.0;
endmodule"#,
    );
    p
}

const MIXED: &str = "amsd {
    config inst=top.Xbank view=rtl fallback=spice
    config inst=Xbank.Xleg[0] view=osdi fallback=spice
    config inst=top.Xbank.Xleg[1] view=svrnm fallback=spice
}";

#[test]
fn indexed_multi_island_view_errors_identify_the_deck_and_call() {
    let p = project();
    p.write(
        "views.cfg",
        &MIXED.replace("view=rtl fallback=spice", "view=rtl"),
    );
    fails(
        p.run_with_sources(SOURCES, &[]),
        &[
            "sar.sp:",
            "top.Xbank",
            "dac__rtl",
            "no implicit spice fallback",
        ],
    );
    p.write("views.cfg", MIXED);
    p.write(
        "pll.sp",
        &PLL.replace("pump_leg__osdi gate p n", "pump_leg__osdi gate n p"),
    );
    fails(
        p.run_with_sources(SOURCES, &[]),
        &["pll.sp:", "Xbank.Xleg[0]", "pump_leg__osdi", "pin mismatch"],
    );
    // The guarded PLL leg is absent in just one of the four islands.
    p.write("pll.sp", &PLL.replace("enabled=1", "enabled=0"));
    fails(
        p.run_with_sources(SOURCES, &[]),
        &["pll.sp:", "unmatched instance path", "Xbank.Xleg[0]"],
    );
    p.write("pll.sp", PLL);
    p.write("views.cfg", &MIXED.replace("Xleg[0]", "Xleg[10]"));
    fails(
        p.run_with_sources(SOURCES, &[]),
        &["sar.sp:", "unmatched instance path", "Xbank.Xleg[10]"],
    );
}

fn check_outputs(run: &Recording, osdi: bool, rtl: bool, svrnm: bool) {
    let check = |node, expected: f64| {
        assert!(
            (run.volts(node) - expected).abs() < 1e-9,
            "expected {node}={expected}, {}",
            run.stdout
        );
    };
    for island in ["ldo", "io", "adc", "pll"] {
        assert!(run
            .stdout
            .contains(&format!("island[{island}].accepted_steps=")));
        assert!(run.volts(&format!("{island}.pad")) > 0.7, "{}", run.stdout);
    }
    let reference = 0.9 * run.volts("ldo.pad");
    check(
        "ldo.main",
        reference * 1000. / if osdi { 1040. } else { 1010. },
    );
    check("ldo.aux", reference * 500. / 510.);
    let series = if rtl { 25. } else { 50. };
    check(
        "io.dq",
        (run.volts("io.pad") * 50. + 1.25 * series) / (50. + series),
    );
    check("io.dqs", 0.625);
    let dac = if svrnm {
        0.75 * 0.99
    } else {
        run.volts("adc.pad")
    } / 2.;
    check("adc.dac", dac);
    check("adc.err", 0.68 - dac);
    let ctrl = run.volts("pll.pad") * if osdi { 0.2 } else { 0.1 } - 0.025;
    check("pll.ctrl", ctrl);
    check("pll.tune", 2. * ctrl);
}

#[test]
fn indexed_multi_island_dual_ldo_sstl2_sar_adc_pll_view_matrix() {
    let p = project();
    let xezim = xezim::binary();
    let reader = xezim
        .as_ref()
        .map_or(ICARUS, |bin| ["xezim", bin.to_str().unwrap()]);
    for (mode, amsd, rules) in [
        (
            "spice",
            "amsd { config inst=Xbank view=spice }",
            "default liblist spice;",
        ),
        (
            "rtl",
            "amsd { config inst=Xbank view=rtl fallback=spice }",
            "instance Chip.Xbank liblist rtl spice;",
        ),
        (
            "svrnm",
            "amsd { config inst=Xbank.Xleg[1] view=svrnm fallback=spice }",
            "cell work.bit_switch use models.svrnm; instance Chip.Xbank.Xleg[0] use spice;",
        ),
        (
            "mixed",
            MIXED,
            "cell work.byte_lane use models.rtl;
            instance Chip.Xbank.Xleg[0] liblist osdi spice;
            instance Chip.Xbank.Xleg[1] liblist svrnm spice;
            default liblist spice;",
        ),
    ] {
        let ieee = format!("config views; design work.Chip; {rules} endconfig : views");
        let common = ["--probe", PROBES, "--wave-grid", "uniform"];
        p.write("views.cfg", amsd);
        let cold = p.record(SOURCES, mode, &[&common[..], &["--threads", "1"]].concat());
        check_outputs(
            &cold,
            mode == "mixed",
            matches!(mode, "rtl" | "mixed"),
            matches!(mode, "svrnm" | "mixed"),
        );
        if mode == "mixed" {
            for (file, target) in [
                ("dut.sp", "dual_ldo__rtl"),
                ("sstl.sp", "termination__osdi"),
                ("sar.sp", "bit_switch__osdi"),
                ("pll.sp", "pump_leg__svrnm"),
            ] {
                assert!(
                    cold.stderr.lines().any(|line| line.contains(file)
                        && line.contains(target)
                        && line.contains("falling back to spice")),
                    "{}",
                    cold.stderr
                );
            }
        }
        p.write("views.cfg", &ieee);
        let sync = if cfg!(unix) { "vpi" } else { "sv" };
        let flags = [&common[..], &["--threads", "20", "--sync", sync]].concat();
        let image = format!("{mode}.ckpt");
        let saved = p.record_with_backend(
            SOURCES,
            reader,
            &format!("{mode}-save"),
            &[&flags[..], &["--save-at", "4ps", "--save-state", &image]].concat(),
        );
        saved.assert_matches(&cold, mode);
        let replay = p.record_with_backend(
            SOURCES,
            reader,
            &format!("{mode}-resume"),
            &[&flags[..], &["--restart", &image]].concat(),
        );
        replay.assert_matches(&cold, mode);
    }
    for (file, deck) in DECKS {
        assert_eq!(fs::read_to_string(p.0.join(file)).unwrap(), deck);
    }
}

// Exercise the native device loader as well as the portable adapter matrix.
// Only the main pass stage should use the compiled model.
#[cfg(unix)]
#[test]
fn indexed_dual_ldo_pass_stage_uses_osdi_only_on_the_selected_leg() {
    let p = project();
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    assert!(std::process::Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(source)
        .args(["-lm", "-o"])
        .arg(p.0.join("pass.osdi"))
        .status()
        .unwrap()
        .success());
    let deck = DUAL_LDO.replace(
        "Rpass i o 40",
        ".model pass_model resistor resistance=40\nNpass i o pass_model",
    );
    p.write("dut.sp", &deck);
    let args = ["--osdi", "pass.osdi", "--probe", PROBES];
    p.write(
        "views.cfg",
        "amsd { config inst=top.Xbank.Xleg[0] view=osdi fallback=spice }",
    );
    let amsd = p.record(
        SOURCES,
        "osdi-amsd",
        &[&args[..], &["--threads", "1"]].concat(),
    );
    check_outputs(&amsd, true, false, false);
    p.write(
        "views.cfg",
        "config die; design work.Chip;
        cell pass_stage use models.osdi;
        cell pump_leg use models.osdi;
        instance Chip.Xbank.Xleg[1] use spice;
        endconfig",
    );
    let ieee = p.record(
        SOURCES,
        "osdi-ieee",
        &[&args[..], &["--threads", "20"]].concat(),
    );
    ieee.assert_matches(&amsd, "osdi");
    assert_eq!(fs::read_to_string(p.0.join("dut.sp")).unwrap(), deck);
}
