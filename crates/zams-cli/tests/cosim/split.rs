use super::{column, success, Bench};
use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};

#[test]
fn i2c_arbitration_and_stretching_match_conductance_replay() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("i2c.sv"));
    b.put("map.json", include_str!("i2c.json"));
    b.put("bus.sp", include_str!("i2c.sp"));
    b.put(
        "cmd",
        "#!/bin/sh\nset -eu\niverilog -g2012 -o \"$0.vvp\" \"$@\"\nexec vvp -n \"$0.vvp\"\n",
    );
    fs::set_permissions(b.0.join("cmd"), fs::Permissions::from_mode(0o700)).unwrap();
    let mut backends = vec![
        ("icarus", "iverilog".to_owned()),
        ("sv-cmd", "./cmd".into()),
    ];
    if let Some(bin) = super::xezim::binary() {
        backends.push(("xezim", bin.to_str().unwrap().into()));
    }
    let mut baseline = None;
    for (backend, bin) in backends {
        for threads in ["1", "20"] {
            let id = format!("{backend}-{threads}");
            let wave = format!("{id}.zwf");
            let log = format!("{id}.events");
            let out = success(b.cosim(
                "bus.sp",
                &[
                    "--wave-grid",
                    "uniform",
                    "--digital-backend",
                    backend,
                    "--digital-bin",
                    &bin,
                    "--threads",
                    threads,
                    "--wave-out",
                    &wave,
                    "--event-log",
                    &log,
                ],
            ));
            assert!(out.contains("A lost arbitration") && out.contains("SCL stretched"));
            let pair = (b.bytes(&wave), b.bytes(&log));
            if let Some(reference) = &baseline {
                assert!(reference == &pair, "recording mismatch for {id}");
                println!("{id} matched baseline event log and XWF2 bytes");
                continue;
            }
            baseline = Some(pair);
            let mut reader = b.wave(&wave);
            let pad = column(&mut reader, "v(sda)");
            let clock = column(&mut reader, "v(scl)");
            let samples: String = pad
                .iter()
                .zip(clock)
                .enumerate()
                .map(|(ps, (v, c))| format!("{ps} {v} {c}\n"))
                .collect();
            b.put("samples", &samples);
            let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim/i2c_replay.py");
            let result = Command::new(if cfg!(windows) { "python" } else { "python3" })
                .arg("-B")
                .arg(script)
                .arg(&log)
                .current_dir(&b.0)
                .output()
                .unwrap();
            print!("{}", success(result));
        }
    }
}

fn pad(b: &Bench, policies: &str, body: &str) {
    b.put(
        "map.json",
        &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"io":[{{"out":"o","oe":"e","in":"i","node":"p"{policies}}}]}}}}}}"#),
    );
    b.put(
        "dut.sv",
        &format!("`timescale 1ps/1fs\nmodule sar(output logic o,e, input i);\n{body}\nendmodule"),
    );
    b.put(
        "pad.sp",
        "pad\nVdd vdd 0 1\nRpull vdd p 50\n.tran 1p 100p\n.end\n",
    );
}

#[test]
fn unknown_enable_has_only_the_possible_legs() {
    for (mode, expected) in [
        ("open_drain", [2. / 3., 1., 2. / 3., 0.5, 2. / 3., 1.]),
        ("push_pull", [2. / 3., 1., 0.75, 0.5, 2. / 3., 1.]),
    ] {
        let b = Bench::new();
        pad(&b, &format!(r#","drive":"{mode}","oe_polarity":"low""#),
            "initial begin e=1'bx; o=0; #1 o=1; #1 e=1'bz; o=1'bx; #1 e=0; o=0; #1 o=1'bz; #1 e=1; end");
        success(b.cosim("pad.sp", &["--wave-grid", "uniform"]));
        let values = column(&mut b.wave("cosim.zwf"), "v(p)");
        for (&v, want) in values.iter().zip(expected) {
            assert!((v - want).abs() < 1e-6, "{mode} {v} vs {want}");
        }
    }
}

#[test]
fn feedback_watchdog_counts_sealed_reversals_and_ignores_a_clock() {
    for mode in ["event", "sampled"] {
        let b = Bench::new();
        pad(&b, "", "assign e=1; assign o=~i;");
        b.put(
            "pad.sp",
            "pad\nVdd vdd 0 1\nRpull vdd p 2k\n.tran 1p 100p\n.end\n",
        );
        let out = b.cosim("pad.sp", &["--mode", mode]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("COSIM-OSC: i at 32 ps"),
            "{out:?}"
        );
        assert_eq!(out.status.code(), Some(4));
        assert!(b.0.join("cosim.events").is_file() && b.wave("cosim.zwf").rows() > 0);
        b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg o=1, output e,input i); assign e=1; always #1 o=~o; endmodule");
        success(b.cosim("pad.sp", &["--mode", mode]));
        b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg o=1, output e,input i); assign e=1; always #1 o<=~o; endmodule");
        success(b.cosim(
            "pad.sp",
            &[
                "--mode",
                mode,
                "--wave-out",
                "nba.zwf",
                "--event-log",
                "nba.events",
            ],
        ));
    }
}

#[test]
fn two_stage_nba_clock_completes_without_feedback_in_both_modes() {
    for mode in ["event", "sampled"] {
        let b = Bench::new();
        pad(
            &b,
            "",
            "reg clk=0; assign e=1; initial o=0; always #1 clk<=~clk; always @(clk) o<=clk;",
        );
        b.put(
            "pad.sp",
            "clocked pad\nVdd vdd 0 1\nRpull vdd p 2k\n.tran 1p 100p\n.end",
        );
        success(b.cosim("pad.sp", &["--mode", mode, "--wave-grid", "uniform"]));
        let mut wave = b.wave("cosim.zwf");
        for label in ["d(o)", "d(i)"] {
            assert_eq!(
                column(&mut wave, label),
                (0..=100).map(|t| (t % 2) as f64).collect::<Vec<_>>()
            );
        }
    }
}

#[test]
fn sampled_feedback_uses_the_period_and_each_shared_node_receiver() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module sar(output off, off_oe, o, e, input quiet, i);
        assign off=0; assign off_oe=0; assign e=1; assign o=~i; endmodule",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":3,"ports":{"io":[
        {"out":"off","oe":"off_oe","in":"quiet","node":"p","vdd":"high"},
        {"out":"o","oe":"e","in":"i","node":"p"}]}}}"#,
    );
    b.put(
        "pad.sp",
        "pad\nVdd vdd 0 1\nVhi high 0 10\nRpull vdd p 2k\n.tran 1p 100p\n.end",
    );
    let out = b.cosim("pad.sp", &["--mode", "sampled"]);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("COSIM-OSC: i at 96 ps"),
        "{out:?}"
    );
}

#[test]
fn raw_inout_maps_fail_before_launch() {
    let b = Bench::new();
    pad(&b, "", "");
    for raw in [
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"p","node":"p"}],"d2a":[{"port":"p","node":"p"}]}}}"#,
        r#"{"schema_version":3,"structure":{"ports":{"inout":[{"port":"p","node":"p"}]}}}"#,
        r#"{"schema_version":3,"structure":{"ports":{"io":[{"port":"p","node":"p"}]}}}"#,
        r#"{"schema_version":3,"structure":{"ports":{"io":[{"out":"p","oe":"e","in":"p","node":"p"}]}}}"#,
    ] {
        b.put("map.json", raw);
        let out = b.cosim(
            "pad.sp",
            &[
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "missing-peer",
            ],
        );
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("COSIM-INOUT")
        );
    }
}

#[test]
fn physical_inout_in_one_legacy_direction_fails_before_launch() {
    let b = Bench::new();
    pad(&b, "", "");
    b.put(
        "pads.svh",
        "`define PAD inout wire\nmodule sar(`PAD p); endmodule",
    );
    for declaration in [
        "`include \"pads.svh\"",
        "module sar #(parameter W=1)(output unrelated, inout wire [W-1:0] other, p); endmodule",
        "module sar(other, p); inout wire other, p; endmodule",
    ] {
        b.put("dut.sv", declaration);
        for direction in ["d2a", "a2d"] {
            b.put(
                "map.json",
                &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"{direction}":[{{"port":"p","node":"p"}}]}}}}}}"#),
            );
            let out = if declaration.starts_with('`') {
                b.cosim("pad.sp", &["--digital-backend", "icarus"])
            } else {
                b.cosim(
                    "pad.sp",
                    &[
                        "--digital-backend",
                        "sv-cmd",
                        "--digital-bin",
                        "missing-peer",
                    ],
                )
            };
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains("COSIM-INOUT") && err.contains("sar.p"),
                "{err}"
            );
        }
    }
}

#[test]
fn directive_validation_uses_the_selected_backend() {
    let b = Bench::new();
    pad(&b, "", "");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"p","node":"p"}]}}}"#,
    );
    b.put("dut.sv", "`ifdef AMS_XEZIM\nmodule sar(inout p); endmodule\n`else\nmodule sar(input p); endmodule\n`endif");
    // This peer implements only the Xezim preprocessing invocation.
    b.put(
        "xezim",
        r#"#!/bin/sh
if [ "$1" = -V ]; then echo "xezim version 0.12.0"; exit 0; fi
if [ "$1" = --no-cache ]; then echo "zams-rtl fc 08 04 f0"; exit 0; fi
[ "$1" = "--preprocess" ] && [ "$2 $3 $4 $5" = "-D AMS_XEZIM=1 -D AMS_STDIN_FOPEN=1" ] || exit 2
[ "$6" = "-I" ] && [ "$7" = "$(dirname "$8")" ] || exit 2
[ -f "$8" ] && [ "$#" = 8 ] || exit 2
touch preprocessed
echo 'module sar(inout p); endmodule'
"#,
    );
    fs::set_permissions(b.0.join("xezim"), fs::Permissions::from_mode(0o700)).unwrap();
    for (backend, bin, message) in [
        ("xezim", "./xezim", "COSIM-INOUT"),
        ("sv-cmd", "missing-peer", "requires preprocessed --sv input"),
    ] {
        let out = b.cosim(
            "pad.sp",
            &["--digital-backend", backend, "--digital-bin", bin],
        );
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(message),
            "{out:?}"
        );
    }
    assert!(b.0.join("preprocessed").is_file());
}

#[test]
fn physical_inout_scan_respects_the_top_and_declaration_scope() {
    let b = Bench::new();
    pad(&b, "", "");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"p","node":"p"}]}}}"#,
    );
    b.put(
        "dut.sv",
        r#"module other(inout p); endmodule
module sar(inout spare, output wire p);
  // inout p;
  task echo(inout p); $display("inout p;"); endtask
  assign p=1;
endmodule"#,
    );
    success(b.cosim("pad.sp", &[]));
}

#[test]
fn unknown_enable_policy_and_push_pull_contention_on_legacy_probe() {
    let b = Bench::new();
    b.put(
        "pad.sp",
        "pad\nVdd vdd 0 1\nRpull vdd p 1k\n.tran 1p 5p\n.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(output a,b, output reg ea,eb,input ia,ib,probe);
        assign a=1; assign b=0;
        initial begin ea=1; eb=1; #1 ea=1'bx; eb=1'bz; #1 ea=0; #1 eb=0; end endmodule",
    );
    let map = r#"{"schema_version":3,"structure":{"ports":{"io":[{"out":"a","oe":"ea","in":"ia","node":"p","x_enable":"release"},
                        {"out":"b","oe":"eb","in":"ib","node":"p","x_enable":"drive"}],
                  "a2d":[{"port":"probe","node":"p"}]}}}"#;
    b.put("map.json", map);
    success(b.cosim("pad.sp", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.zwf");
    let v = column(&mut w, "v(p)");
    assert!((v[0] - 21. / 41.).abs() < 1e-8);
    assert!((v[1] - 0.001 / (0.021 + 1e-9)).abs() < 1e-8 && v[1] == v[2]);
    assert!((v[3] - 0.001 / (0.001 + 2e-9)).abs() < 1e-8);
    for input in ["d(ia)", "d(ib)"] {
        assert_eq!(column(&mut w, input), column(&mut w, "d(probe)"));
    }

    b.put("map.json", &map.replace("\"release\"", "\"fatal\""));
    let out = b.cosim(
        "pad.sp",
        &["--wave-out", "fatal.zwf", "--event-log", "fatal.events"],
    );
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("ea at 1 ps"));
    assert!(!b.0.join("fatal.zwf").exists() && !b.0.join("fatal.events").exists());
}

#[test]
fn sub_ps_feedback_watchdog_measures_elapsed_time_across_a_checkpoint() {
    for tick in ["100fs", "10fs"] {
        let b = Bench::new();
        pad(&b, "", "assign e=1; assign o=~i;");
        b.put(
            "pad.sp",
            "pad\nVdd vdd 0 1\nRpull vdd p 2k\n.tran 1p 33p\n.end\n",
        );
        for args in [
            vec!["--save-at", "19ps", "--save-state", "image"],
            vec!["--restart", "image"],
        ] {
            let out = b.cosim("pad.sp", &[&["--tick", tick][..], &args].concat());
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains("COSIM-OSC: i at 32 ps"),
                "{err}"
            );
        }
    }
}

#[test]
fn sub_ps_sampled_watchdog_breaks_the_chain_after_a_gap_over_one_ps() {
    let b = Bench::new();
    pad(&b, "", "assign e=1; assign o=~i;");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":2,"ports":{"io":[{"out":"o","oe":"e","in":"i","node":"p"}]}}}"#,
    );
    b.put(
        "pad.sp",
        "pad\nVdd vdd 0 1\nRpull vdd p 2k\n.tran 1p 70p\n.end\n",
    );
    success(b.cosim("pad.sp", &["--mode", "sampled", "--tick", "10fs"]));
}

#[test]
fn mapped_directions_are_checked_before_launch() {
    let b = Bench::new();
    pad(&b, "", "");
    let reject = |module: &str, name: &str, mapping: &str, actual: &str, expected: &str| {
        b.put("dut.sv", module);
        let out = if module.starts_with('`') {
            b.cosim("pad.sp", &["--digital-backend", "icarus"])
        } else {
            b.cosim(
                "pad.sp",
                &[
                    "--digital-backend",
                    "sv-cmd",
                    "--digital-bin",
                    "missing-peer",
                ],
            )
        };
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && err.contains(&format!(
                    "sar.{name} is {actual}, expected {expected} for {mapping}"
                )),
            "{module}: {err}"
        );
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
    };
    reject(
        "module sar(output o, input i,e); endmodule",
        "e",
        "d2a",
        "input",
        "output",
    );
    reject(
        "module sar(output o,e,i); endmodule",
        "i",
        "a2d",
        "output",
        "input",
    );
    for (mapping, actual, expected) in [("d2a", "input", "output"), ("a2d", "output", "input")] {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"{mapping}":[{{"port":"enable","node":"p"}}]}}}}}}"#),
        );
        for module in [
            format!("module sar({actual} enable); endmodule"),
            format!("module sar({actual} wire [1:0] other, enable); endmodule"),
            format!("module sar(other, enable); {actual} other, enable; endmodule"),
            format!("module sar(.enable(a)); {actual} a; endmodule"),
            format!("module sar(.enable({{a[0],b}})); {expected} a; {actual} b; endmodule"),
            format!("`define DIR {actual}\nmodule sar(`DIR enable); endmodule"),
        ] {
            reject(&module, "enable", mapping, actual, expected);
        }
    }
    // An alias need not be a hierarchical name usable by the harness's
    // $bits check. Verify that a valid alias reaches peer launch.
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"enable","node":"p"}]}}}"#,
    );
    b.put(
        "dut.sv",
        "module sar(.enable({a,b})); output a,b; task t(input a); endtask endmodule",
    );
    let out = b.cosim(
        "pad.sp",
        &[
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "missing-peer",
        ],
    );
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("starting missing-peer"),
        "{out:?}"
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a_real":[{"node":"p","port":"v","r_port":"r"}]}}}"#,
    );
    reject(
        "module sar(output [63:0] v, input [63:0] r); endmodule",
        "r",
        "d2a_real",
        "input",
        "output",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d_real":[{"node":"p","port":"sense"}]}}}"#,
    );
    reject(
        "module sar(output [63:0] sense); endmodule",
        "sense",
        "a2d_real",
        "output",
        "input",
    );
}

#[test]
fn valid_ansi_and_non_ansi_drivers_raise_a_grounded_pad() {
    for module in [
        "module sar(output wire unused, enable, input sense); assign enable=1; endmodule",
        "module sar(enable,sense); output enable; input sense; task t(input enable, output sense); endtask assign enable=1; endmodule",
    ] {
        let b = Bench::new();
        b.put("pad.sp", "pad\nVdd vdd 0 1\nRpad p 0 1k\n.tran 1p 5p\n.end");
        b.put("dut.sv", module);
        b.put("map.json", r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"enable","node":"p"}],"a2d":[{"port":"sense","node":"p"}]}}}"#);
        success(b.cosim("pad.sp", &[]));
        let mut wave = b.wave("cosim.zwf");
        assert!(column(&mut wave, "v(p)").iter().all(|&v| v > 0.9));
        assert!(column(&mut wave, "d(sense)").iter().all(|&v| v == 1.));
    }
}

#[test]
fn dq_turnaround_rc_eye_and_readback_handshake_are_bit_exact() {
    let b = Bench::new();
    b.put(
        "link.sp",
        "terminated link
Vreturn ss 0 0.2
Vsupply dd ss 1
Rpull dd dq 400
Ctrace dq ss 40f
.tran 0.25p 1200p
.end",
    );
    b.put(
        "core.sp",
        "readback buffer
Vcore vdd 0 0.8
Vsample clk 0 PULSE(0 0.8 48.5p 2p 2p 9.5p 100p)
Rload dd 0 1k
.tran 0.5p 1200p
.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{
        "islands":{"link":"link.sp","core":"core.sp"},
        "domains":{"pad":{"vdd":"link.dd","vss":"link.ss"}},
        "rules":{"bus":{"domain":"pad","rlo":50,"rhi":50,"low_ratio":0.3,"high_ratio":0.7}},"ports":{
        "io":[{"out":"dq_o","oe":"dq_oe","in":"dq_i","node":"link.dq","rule":"bus"}],
        "a2d":[{"port":"strobe","node":"core.clk","low_ratio":0.25,"high_ratio":0.5}],
        "d2a":[{"port":"echo","island":"core","node":"dd"}]
    }},"checks":{
        "setup_hold":[{"name":"dq","data":"dq_i","clock":"strobe","report_only":true,"setup_ps":10,"hold_ps":5}]}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(output reg dq_o, dq_oe, input wire dq_i, strobe, output wire echo);
    assign echo = dq_i;
    initial begin
        dq_o=0; dq_oe=1;
        repeat (3) begin
            #100 dq_oe <= 0;
            #25 dq_o <= 1;
            #75 begin dq_o <= 0; dq_oe <= 1; end
            #100 dq_o <= 1;
            #100 dq_o <= 0;
        end
    end
    integer bit_number = 0;
    always @(posedge strobe) begin
        if (dq_i !== bit_number[0]) $fatal(1, "bad data at UI %d", bit_number);
        bit_number = bit_number + 1;
    end
endmodule"#,
    );
    let mut baseline = None;
    for threads in ["1", "20"] {
        let summary = b.recording(
            "link.sp",
            "sar",
            threads,
            &[
                "--digital-backend",
                "icarus",
                "--mode",
                "event",
                "--threads",
                threads,
                "--wave-grid",
                "uniform",
            ],
        );
        for expected in [
            "cross_island_rollbacks=0",
            "exchanges_startup=1",
            "exchanges_stop=1",
            "exchanges_crossing=36",
        ] {
            assert!(summary.lines().any(|l| l == expected), "{summary}");
        }
        assert!(!summary.contains("ZAMS_COSIM"));
        // Strobe crosses at 49.5 ps and reaches SV at 50 ps. The latest
        // data rise is passive, the earliest is driven through 50 ohms.
        let rise = (8f64 / 9. / 0.3).ln();
        let margins = [
            ("physical_setup", 49.5 - 16. * rise - 10.),
            (
                "physical_hold",
                50.5 + (16. / 9.) * (8f64 / 9. / 0.7).ln() - 5.,
            ),
            ("wire_setup", 50. - 18. - 10.),
            ("wire_hold", 50. + 2. - 5.),
        ]
        .map(|(key, ps)| {
            let prefix = format!("timing_dq_{key}_slack_s = ");
            let slack = summary
                .lines()
                .find_map(|l| l.strip_prefix(&prefix))
                .unwrap_or_else(|| panic!("missing {prefix} in {summary}"))
                .parse::<f64>()
                .unwrap();
            assert!(
                (slack * 1e12 - ps).abs() < 0.03,
                "{key}: {slack} vs {ps} ps"
            );
            slack.to_bits()
        });
        let file = format!("{threads}.zwf");
        let events = b.bytes(&format!("{threads}.events"));
        let eye = success(b.run(&[
            "wave",
            "eye",
            &file,
            "--probe",
            "v(link.dq,link.ss)",
            "--ui",
            "100p",
            "--threshold",
            "0.5",
        ]));
        let metric = |name: &str| -> f64 {
            eye.split_once(&format!("\"{name}\":"))
                .unwrap()
                .1
                .split([',', '}'])
                .next()
                .unwrap()
                .parse()
                .unwrap()
        };
        assert_eq!(metric("crossings"), 12., "{eye}");
        assert!((88e-12..93e-12).contains(&metric("eye_width")), "{eye}");
        assert!((0.84..0.86).contains(&metric("eye_height")), "{eye}");
        let trajectory = summary
            .lines()
            .find_map(|line| line.strip_prefix("committed_trajectory_hash="))
            .unwrap();
        let recording = (b.bytes(&file), events, eye, margins, trajectory.to_owned());
        if let Some(reference) = &baseline {
            assert!(
                &recording == reference,
                "different XWF2, events, eye, margins or trajectory at {threads} threads"
            );
            continue;
        }
        let mut wave = b.wave(&file);
        let pad = column(&mut wave, "v(link.dq)");
        let echo = column(&mut wave, "v(core.dd)");
        let sense = column(&mut wave, "d(dq_i)");
        assert_eq!(pad.len(), 1201);
        for bit in 0..12 {
            let i = bit * 100 + 50;
            let target = match bit % 4 {
                1 => 1.2 - (8. / 9.) * (-50f64 / 16.).exp(),
                3 => 1.2,
                _ => 0.2 + 1. / 9.,
            };
            assert!((pad[i] - target).abs() < 5e-4, "UI {bit}: {}", pad[i]);
            assert_eq!(sense[i], (bit % 2) as f64);
            assert!((echo[i] - sense[i] * 0.8 * 1000. / 1050.).abs() < 1e-7);
        }
        check_dq_handshake(&recording.1);
        baseline = Some(recording);
    }
}

// A data change during release is visible on the wire but cannot restart
// the passive rise. Each crossing must reach SV exactly once, rounded up
// to the first whole tick. The combinational echo witnesses that delivery.
fn check_dq_handshake(events: &[u8]) {
    let log = std::str::from_utf8(events).unwrap();
    let mut previous = (0, 0);
    let mut drives = std::collections::BTreeMap::<_, Vec<_>>::new();
    let mut crossings = Vec::new();
    let mut strobe = Vec::new();
    for line in log.lines() {
        let mut fields = line.split('\t');
        let (whole, frac) = fields.next().unwrap().split_once('.').unwrap();
        let stamp = (
            whole.parse::<usize>().unwrap(),
            u64::from_str_radix(frac, 16).unwrap(),
        );
        assert!(stamp >= previous, "{log}");
        previous = stamp;
        let direction = fields.next().unwrap();
        let port = fields.next().unwrap();
        let value = fields.next().unwrap().parse::<u8>().unwrap();
        assert_eq!(fields.next(), None);
        match (direction, port) {
            ("a2d", "dq_i" | "strobe") => {
                let ps = stamp.0 as f64 + stamp.1 as f64 * 2f64.powi(-64);
                if port == "strobe" {
                    strobe.push((ps, value));
                } else {
                    crossings.push((ps, value));
                }
            }
            ("d2a", "echo" | "dq_o" | "dq_oe") => {
                assert_eq!(stamp.1, 0);
                drives.entry(port).or_default().push((stamp.0, value));
            }
            _ => panic!("unexpected event {line}"),
        }
    }
    assert_eq!(previous, (1200, 0));
    assert_eq!(strobe.len(), 25, "{log}");
    assert_eq!(strobe[0], (0., 0));
    for (i, &(ps, value)) in strobe[1..].iter().enumerate() {
        let expected = 100. * (i / 2) as f64 + [49.5, 61.5][i % 2];
        assert!((ps - expected).abs() < 1e-6, "{strobe:?}");
        assert_eq!(value, [1, 0][i % 2]);
    }
    assert_eq!(crossings.len(), 13, "{log}");
    assert_eq!(crossings[0], (0., 1));
    let replies = &drives["echo"];
    assert_eq!(replies.len(), 13, "{log}");
    assert_eq!(replies[0], (0, 1));
    // With a 1 V span the divider sits at 1/9 V above return.
    // (400 || 50) ohm times 40 fF gives 16/9 ps while driving,
    // versus 16 ps through the pull-up alone during release.
    for (bit, &(ps, value)) in crossings[1..].iter().enumerate() {
        let delay = match bit % 4 {
            1 => 16. * (8f64 / 9. / 0.3).ln(),
            3 => (16. / 9.) * (8f64 / 9. / 0.3).ln(),
            _ => (16. / 9.) * ((8f64 / 9.) / (0.3 - 1. / 9.)).ln(),
        };
        assert!(
            (ps - 100. * bit as f64 - delay).abs() < 0.03,
            "{crossings:?}"
        );
        assert_eq!(value, (bit % 2) as u8);
        assert_eq!(replies[bit + 1], (ps.ceil() as usize, value));
    }
    let mut expected_oe = vec![(0, 1)];
    let mut expected_data = vec![(0, 0)];
    for start in [0, 400, 800] {
        expected_oe.extend([(start + 100, 0), (start + 200, 1)]);
        expected_data.extend([
            (start + 125, 1),
            (start + 200, 0),
            (start + 300, 1),
            (start + 400, 0),
        ]);
    }
    assert_eq!(drives["dq_oe"], expected_oe);
    assert_eq!(drives["dq_o"], expected_data);
}

#[test]
fn split_dq_protects_supplies_only_in_their_declaring_island() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module sar(output dq_o, dq_oe, input dq_i);
        assign dq_o=1; assign dq_oe=1; endmodule",
    );
    b.put(
        "a.sp",
        "local supplies
Vdd vdd 0 1
Vret ret 0 0.1
Vaux aux ret 0.8
Rpad pad 0 1k
.tran 1p 10p
.end",
    );
    b.put(
        "b.sp",
        "other die
Vdd vdd 0 1
Rpad pad 0 1k
Ra aux 0 1k
Rr ret 0 1k
.tran 1p 10p
.end",
    );
    let map = |node: &str, extra: &str| {
        b.put(
            "map.json",
            &format!(
                r#"{{"schema_version":3,"structure":{{
            "islands":{{"a":"a.sp","b":"b.sp"}},
            {extra}
            "ports":{{"io":[{{"node":"{node}","out":"dq_o","oe":"dq_oe","in":"dq_i"}}]}}
        }}}}"#
            ),
        );
    };
    let meter = r#""power_rails":[{"name":"bias","island":"a","node":"aux","ref_node":"ret","branch":"Vaux"}],"#;
    let rule = r#""domains":{"bias":{"vdd":"a.aux","vss":"0"}},
        "rules":{"local":{"domain":"bias","vss":"ret"}},"#;
    for (node, declaration, diagnostic) in [
        ("a.AUX", meter, "supply rail"),
        ("a.ret", meter, "supply rail"),
        ("a.RET", rule, "supply rail"),
        (
            "a.pad",
            r#""settings":{"domain":"bias"},"domains":{"bias":{"vdd":"a.aux","vss":"0"}},
                "rules":{"invalid":{"vss":"b.ret"}},"#,
            "cross-island",
        ),
        (
            "a.pad",
            r#""power_rails":[{"name":"m","node":"aux","branch":"Vaux"}],"#,
            "ambiguous island",
        ),
        (
            "a.pad",
            r#""domains":{"d":{"vdd":"a.aux","vss":"b.ret"}},"#,
            "cross-island",
        ),
        (
            "a.pad",
            r#""domains":{"d":{"vdd":"a.aux","vss":"AUX"}},"#,
            "distinct",
        ),
        (
            "a.pad",
            r#""power_rails":[{"island":"a","name":"m","node":"aux","ref_node":"AUX","branch":"Vaux"}],"#,
            "distinct",
        ),
    ] {
        map(node, declaration);
        let out = b.cosim(
            "a.sp",
            &[
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "missing-peer",
            ],
        );
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{node} {out:?}"
        );
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
    }
    for (node, declaration) in [("aux", meter), ("ret", rule)] {
        map(&format!("b.{node}"), declaration);
        b.recording("a.sp", "sar", node, &[]);
        let v = column(&mut b.wave(&format!("{node}.zwf")), &format!("v(b.{node})"));
        assert!(!v.is_empty() && v.iter().all(|&x| (x - 1000. / 1050.).abs() < 1e-8));
    }
}

#[test]
fn routed_dq_uses_the_selected_corner_and_the_extracted_subcircuit_pin() {
    let b = Bench::new();
    // Synthetic corner library. Only the nominal section is usable. The
    // 700 ohm pull-up and the extracted 300 ohms give a 20 ps release.
    fs::create_dir(b.0.join("kit models")).unwrap();
    b.put(
        "link.sp",
        "synthetic pad\r\n.LiB 'kit models/cornerMOSlv.lib' MOS_tt $ nominal\r\n\
         Vdd vdd 0 1\r\nXbank (dq, vdd) bank\r\n.tran 0.25p 220p\r\n.end",
    );
    fs::write(
        b.0.join("kit models/cornerMOSlv.lib"),
        b"\xef\xbb\xbf.LIB mos_ss\r\n.include missing.inc\r\n.ENDL mos_ss\r\n\
        .LIB mos_tt $typical\r\n* 25\xb0 C\r\n.inc \"cells; nominal.inc\" $ wrappers\r\n.ENDL MOS_TT $ end",
    ).unwrap();
    b.put(
        "kit models/cells; nominal.inc",
        ".subckt bank signal power
Xlane (signal, power) termination
+ params: rp=700 $ local override
.ends bank
.subckt termination (pin[2], vdd_in) params: rp=1k
Rpull pin[2] vdd_in {rp}
.ends termination",
    );
    b.put(
        "route.pex",
        &concat!(
            "\u{feff}",
            r#"// extracted link
*spef "IEEE 1481-1998"
*DIVIDER |
*DELIMITER :
*BUS_DELIMITER []
*R_UNIT 1 kohm
*C_UNIT 1 fF
*NAME_MAP
*1 DQ
*2 Xbank
*3 Xlane
*4 PIN
*5 VDD
*6 VSS
*PORTS
*1 B *C 40 2
*DEFINE *2 "bank"
*2|*3 "termination"
*power_nets *5
*ground_nets
*6
*d_net *1 19:20:21
*CONN
*P *1 B
*I *2|*3:*4\[2\] I *C 3 7 *D termination
*CAP
1 *1 1.9e1:20:21
*RES
1 *1 *2|*3:pin[2] 0.2:0.3:0.4 // extracted metal
*END"#
        )
        .replace('\n', "\r\n"),
    );
    b.put(
        "map.json",
        "\u{feff}{\"schema_version\":3,\"structure\":{\"ports\":{\"io\":[{\"oe\":\"dq_oe\",\"in\":\"dq_i\",\"node\":\"dq\",\"out\":\"dq_o\"}]}}}",
    );
    let mut reference = None;
    for (style, header) in [
        "module sar #(parameter W=1)(output reg dq_o, /* separate OE */ dq_oe, input wire [W-1:0] dq_i);",
        "module sar(dq_i, dq_oe, dq_o); input dq_i; output reg dq_o, dq_oe;",
    ].into_iter().enumerate() {
        b.put("dut.sv", &format!("`timescale 1ps/1fs\n{header}
        initial begin
            dq_o = 0; dq_oe = 1;
            #40 dq_oe <= 0;
            #10 dq_o <= 1;
            #100 dq_oe <= 1;
            #20 dq_o <= 0;
        end
        endmodule"));
        for threads in ["1", "20"] {
            let id = format!("{style}-{threads}");
            b.recording("link.sp", "sar", &id, &[
                "--parasitics", "route.pex", "--mode", "event", "--wave-grid", "uniform",
                "--threads", threads, "--digital-backend", "icarus",
            ]);
            let file = format!("{id}.zwf");
            let mut wave = b.wave(&file);
            let pad = column(&mut wave, "v(dq)");
            let sense = column(&mut wave, "d(dq_i)");
            assert_eq!(pad.len(), 221);
            assert!((pad[35] - 1. / 21.).abs() < 1e-6, "{}", pad[35]);
            assert!((pad[60] - (1. - 20. / 21. / std::f64::consts::E)).abs() < 5e-4, "{}", pad[60]);
            assert_eq!([sense[35], sense[140], sense[215]], [0., 1., 0.]);
            let recording = (b.bytes(&file), b.bytes(&format!("{id}.events")));
            assert!(!recording.1.is_empty());
            if let Some(expected) = &reference {
                assert!(expected == &recording, "{header} at {threads} threads");
            } else {
                reference = Some(recording);
            }
        }
    }
}

#[test]
fn incomplete_or_ambiguous_split_declarations_fail_before_peer_launch() {
    let b = Bench::new();
    b.put("pad.sp", "pad\nVdd vdd 0 1\nRpull vdd dq 1k\n.tran 1p 5p");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"io":[{"out":"dq_o","oe":"dq_oe","in":"dq_i","node":"dq"}]}}}"#,
    );
    for (ports, expected) in [
        (
            "(output dq_o, input dq_i); wire dq_oe;",
            "missing mapped port sar.dq_oe",
        ),
        (
            "(output dq_o, dq_oe, dq_oe, input dq_i);",
            "duplicate port sar.dq_oe",
        ),
        (
            "(dq_o, dq_oe, dq_i); output dq_o; input dq_i; task t(output dq_oe); endtask",
            "missing direction for sar.dq_oe",
        ),
        (
            "(dq_o, .dq_oe({en, other}), dq_i); output dq_o, en; input dq_i;",
            "missing direction for sar.dq_oe",
        ),
        ("(output dq_o, dq_oe, input dq_i;", "expected );"),
        ("(output dq_o, inout tri dq_oe, input dq_i);", "COSIM-INOUT"),
        ("(output dq_o, input dq_oe, dq_i);", "sar.dq_oe is input"),
        (
            "(output dq_o, output logic [7:0] other, dq_oe, input dq_i);",
            "sar.dq_oe must be scalar",
        ),
        (
            "(dq_o, dq_oe, dq_i); output dq_o,dq_oe; input [1:0] dq_i;",
            "sar.dq_i must be scalar",
        ),
        (
            "(dq_o, .dq_oe(), dq_i); output dq_o; input dq_i;",
            "empty alias sar.dq_oe",
        ),
    ] {
        b.put("dut.sv", &format!("module sar{ports} endmodule"));
        let out = b.cosim(
            "pad.sp",
            &[
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "missing-peer",
            ],
        );
        let log = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && log.contains(expected)
                && !log.contains("panicked")
                && !log.contains("starting missing-peer"),
            "{ports}: {log}"
        );
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.zwf").exists());
    }
}

#[test]
fn issue_2174_generate_local_wire_never_drives_the_inout() {
    let b = Bench::new();
    b.put("dut.sp", "pad loads\nVdd vdd 0 1.2\nVa a 0 1.2\nVb b 0 0\nRp pad 0 1k\nRy y 0 1k\n.tran 1p 50p\n.end");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"a","node":"a"},{"port":"b","node":"b"}],
        "d2a":[{"port":"y","node":"y"}],"io":[{"port":"pad","node":"pad"}]}}}"#,
    );
    let high = 1.2 * 1000. / 1050.;
    for (drive, invert, expected) in [("b ? 1'b1 : 1'bz", "", 0.), ("a", "~", high)] {
        for local in ["inner", "pad"] {
            b.put(
                "dut.sv",
                &format!(
                    "`timescale 1ps/1ps
module sar(input logic a, b, inout wire pad, output wire y);
  assign pad = {drive};
  if (1) begin : g
    wire {local};
    assign {local} = {invert}a;
    assign y = {invert}{local};
  end
endmodule"
                ),
            );
            b.deterministic_recording(&[]);
            let mut wave = b.wave("cosim.zwf");
            for (label, want) in [("v(pad)", expected), ("v(y)", high)] {
                let got = *column(&mut wave, label).last().unwrap();
                assert!(
                    (got - want).abs() < 1e-8,
                    "{drive}, {local}: {label} = {got}, expected {want}"
                );
            }
        }
    }
}
