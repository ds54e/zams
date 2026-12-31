//! Reduced SPICE-top circuits with electrically distinguishable sibling adapters.
//! Each pair shares a leaf definition. Only the first instance should change.
use super::{fails, Project};
use std::fs;

fn nested_views(
    deck: &str,
    cell: &str,
    selected: &str,
    sibling: &str,
    nodes: [&str; 2],
    expected: impl Fn(f64, usize) -> [f64; 2],
) {
    let project = Project::new(deck);
    fs::create_dir_all(project.0.join("rtl/lists")).unwrap();
    fs::create_dir(project.0.join("rtl/include")).unwrap();
    fs::copy(
        project.0.join("dut.sv"),
        project.0.join("rtl/include/driver.svh"),
    )
    .unwrap();
    project.write("project.f", "+define+DRIVE_PAD\n-f rtl/design.f");
    project.write("rtl/design.f", "-f lists/sources.f");
    project.write(
        "rtl/lists/sources.f",
        "+incdir+../include\n\"../pad driver.sv\"",
    );
    project.write(
        "rtl/pad driver.sv",
        "`ifdef DRIVE_PAD\n`include \"driver.svh\"\n`endif",
    );
    let sources = ["-f", "project.f"];
    let probes = format!("v(pad),v({}),v({}),d(drive)", nodes[0], nodes[1]);
    let parent = selected.rsplit_once('.').unwrap().0;
    // No parent has an RTL adapter. An explicit fallback must still visit
    // its selected child, without affecting another call of the same cell.
    project.write(
        "views.cfg",
        &format!("amsd {{ config inst=top.{parent} view=rtl }}"),
    );
    fails(
        project.run_with_sources(sources, &[]),
        &[parent, "__rtl", "no implicit spice fallback"],
    );

    for (index, view) in ["spice", "osdi", "svrnm", "rtl"].into_iter().enumerate() {
        let amsd = format!(
            "amsd {{
                config inst=top.{parent} view=rtl fallback=spice
                config inst={selected} view={view}
                config inst=top.{sibling} view=spice
            }}"
        );
        let ieee = format!(
            "config mixed; design work.Chip;
                default liblist spice;
                instance Chip.{parent} liblist rtl spice;
                cell work.{cell} use models.{view};
                instance Chip.{sibling} use spice;
            endconfig : mixed"
        );
        let mut reference = None;
        for (format, config) in [("amsd", amsd), ("ieee", ieee)] {
            project.write("views.cfg", &config);
            for threads in ["1", "20"] {
                let tag = format!("{view}-{format}-{threads}");
                let common = ["--threads", threads, "--probe", &probes];
                let mut args = common.to_vec();
                // Checkpoint the fallback path after the pad transition.
                let checkpoint = format == "amsd" && threads == "20";
                let image = format!("{tag}.ckpt");
                if checkpoint {
                    args.extend(["--save-at", "10ps", "--save-state", &image]);
                }
                let run = project.record(sources, &tag, &args);
                if format == "amsd" {
                    assert!(
                        run.stderr
                            .lines()
                            .any(|line| line.contains(parent)
                                && line.contains("falling back to spice")),
                        "{tag}: {}",
                        run.stderr
                    );
                }
                let pad = run.volts("pad");
                assert!(pad > 0.8, "{tag}: {}", run.stdout);
                for (node, target) in nodes.into_iter().zip(expected(pad, index)) {
                    assert!(
                        (run.volts(node) - target).abs() < 1e-9,
                        "{tag}: expected {node}={target}, {}",
                        run.stdout
                    );
                }
                if checkpoint {
                    let replay = format!("{tag}-replay");
                    let args = [&common[..], &["--restart", &image]].concat();
                    project
                        .record(sources, &replay, &args)
                        .assert_matches(&run, &replay);
                }
                if let Some(expected) = &reference {
                    run.assert_matches(expected, &tag);
                } else {
                    reference = Some(run);
                }
            }
        }
    }
    assert_eq!(fs::read_to_string(project.0.join("dut.sp")).unwrap(), deck);
}

#[test]
fn dual_ldo_nested_views_keep_auxiliary_regulator_in_spice() {
    nested_views(
        "Dual LDO with finite pass resistances
.subckt pass_stage p q
Rpass (p) (q) 10
.ends
.subckt pass_stage__osdi p q
Rpass p (q) 20
.ends
.subckt pass_stage__svrnm p q
Rpass p q 30
.ends
.subckt pass_stage__rtl p q
Rpass p q 40
.ends
.subckt ldo ref out
Ereg reg 0 ref 0 0.9
Xpass reg out pass_stage
.ends
.subckt dual_ldo ref main aux
Xmain ref main ldo
Xaux ref aux ldo
.ends
Xpmic pad main aux dual_ldo
Rmain main 0 1k
Raux aux 0 500
Vdd vdd 0 1
.tran 1p 30p
.end",
        "pass_stage",
        "Xpmic.Xmain.Xpass",
        "Xpmic.Xaux.Xpass",
        ["main", "aux"],
        |pad, i| {
            let pass = [10., 20., 30., 40.][i];
            [0.9 * pad * 1000. / (1000. + pass), 0.9 * pad * 500. / 510.]
        },
    );
}

#[test]
fn sstl_2_nested_views_select_only_data_termination() {
    nested_views(
        "SSTL-2 data and strobe receivers terminated at half supply
.subckt termination pin vtt
Rt pin vtt 50
.ends
.subckt termination__osdi pin vtt
Rt pin vtt 55
.ends
.subckt termination__svrnm pin vtt
Rt pin vtt 60
.ends
.subckt termination__rtl pin vtt
Rt pin vtt 65
.ends
.subckt byte_lane data strobe vtt
.subckt receiver pin bias
Xterm pin bias termination
.ends
Xdq data vtt receiver
Xdqs strobe vtt receiver
.ends
Xbyte dq dqs vtt byte_lane
Rdata pad dq 50
Rstrobe 0 dqs 50
Vdd vdd 0 2.5
Vtt vtt 0 1.25
.tran 1p 30p
.end",
        "termination",
        "Xbyte.Xdq.Xterm",
        "Xbyte.Xdqs.Xterm",
        ["dq", "dqs"],
        |pad, i| {
            let rt = [50., 55., 60., 65.][i];
            [(pad * rt + 1.25 * 50.) / (50. + rt), 0.625]
        },
    );
}

#[test]
fn sar_nested_views_preserve_binary_weight_and_comparator_error() {
    nested_views(
        "SAR ADC first trial, MSB asserted and LSB grounded
.subckt unit_switch bit tap
Ron bit tap 1k
.ends
.subckt unit_switch__osdi bit tap
Ron bit tap 2k
.ends
.subckt unit_switch__svrnm bit tap
Ron bit tap 3k
.ends
.subckt unit_switch__rtl bit tap
Ron bit tap 4k
.ends
.subckt bit_cell bit tap
Xswitch bit tap unit_switch
.ends
.subckt dac trial out
Xmsb trial out bit_cell m=2
Xlsb 0 out bit_cell
Rdummy out 0 1k
.ends
.subckt sar trial vin out err
Xdac trial out dac
Ecompare err 0 vin out 1
.ends
Xadc pad vin dac err sar
Vin vin 0 0.68
Vdd vdd 0 1
.tran 1p 30p
.end",
        "unit_switch",
        "Xadc.Xdac.Xmsb.Xswitch",
        "Xadc.Xdac.Xlsb.Xswitch",
        ["dac", "err"],
        |pad, i| {
            let dac = pad / [2., 3., 4., 5.][i];
            [dac, 0.68 - dac]
        },
    );
}

#[test]
fn pll_nested_views_change_charge_pump_source_but_keep_sink_current() {
    nested_views(
        "PLL charge pump with a leaky loop filter and VCO tuning buffer
.subckt pump_leg gate p n
Gpump n p gate 0 100u
.ends
.subckt pump_leg__osdi gate p n
Gpump n p gate 0 200u
.ends
.subckt pump_leg__svrnm gate p n
Gpump n p gate 0 300u
.ends
.subckt pump_leg__rtl gate p n
Gpump n p gate 0 400u
.ends
.subckt branch gate p n
Xleg gate p n pump_leg
.ends
.subckt charge_pump up down ctrl
Xsource up ctrl 0 branch
Xsink down 0 ctrl branch
.ends
.subckt pll up down ctrl tune
Xpump up down ctrl charge_pump
Rleak ctrl 0 1k
Cfilt ctrl 0 1f
Etune tune 0 ctrl 0 2
.ends
Xpll pad down ctrl tune pll
Vdown down 0 0.25
Vdd vdd 0 1
.tran 0.1p 60p
.end",
        "pump_leg",
        "Xpll.Xpump.Xsource.Xleg",
        "Xpll.Xpump.Xsink.Xleg",
        ["ctrl", "tune"],
        |pad, i| {
            let ctrl = pad * [0.1, 0.2, 0.3, 0.4][i] - 0.025;
            [ctrl, 2. * ctrl]
        },
    );
}
