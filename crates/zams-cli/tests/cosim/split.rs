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
    let mut backends = vec![("icarus", "iverilog".to_owned()), ("cmd", "./cmd".into())];
    if let Some(bin) = super::xezim::binary() {
        backends.push(("xezim", bin.to_str().unwrap().into()));
    }
    let mut baseline = None;
    for (backend, bin) in backends {
        for threads in ["1", "20"] {
            let id = format!("{backend}-{threads}");
            let wave = format!("{id}.xwf2");
            let log = format!("{id}.events");
            let out = success(b.cosim(
                "bus.sp",
                &[
                    "--wave-grid",
                    "uniform",
                    "--sv-backend",
                    backend,
                    "--sv-bin",
                    &bin,
                    "--threads",
                    threads,
                    "--wave",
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
            let result = Command::new("python3")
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
        &format!(r#"{{"io":[{{"out":"o","oe":"e","in":"i","node":"p"{policies}}}]}}"#),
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
        let values = column(&mut b.wave("cosim.xwf2"), "v(p)");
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
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.xwf2").exists());
        b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg o=1, output e,input i); assign e=1; always #1 o=~o; endmodule");
        success(b.cosim("pad.sp", &["--mode", mode]));
        b.put("dut.sv", "`timescale 1ps/1fs\nmodule sar(output reg o=1, output e,input i); assign e=1; always #1 o<=~o; endmodule");
        success(b.cosim(
            "pad.sp",
            &[
                "--mode",
                mode,
                "--wave",
                "nba.xwf2",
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
        let mut wave = b.wave("cosim.xwf2");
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
        r#"{"sample_ps":3,"io":[
        {"out":"off","oe":"off_oe","in":"quiet","node":"p","vdd":"high"},
        {"out":"o","oe":"e","in":"i","node":"p"}]}"#,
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
        r#"{"a2d":[{"port":"p","node":"p"}],"d2a":[{"port":"p","node":"p"}]}"#,
        r#"{"inout":[{"port":"p","node":"p"}]}"#,
        r#"{"io":[{"port":"p","node":"p"}]}"#,
        r#"{"io":[{"out":"p","oe":"e","in":"p","node":"p"}]}"#,
    ] {
        b.put("map.json", raw);
        let out = b.cosim(
            "pad.sp",
            &["--sv-backend", "cmd", "--sv-bin", "missing-peer"],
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
                &format!(r#"{{"{direction}":[{{"port":"p","node":"p"}}]}}"#),
            );
            let out = if declaration.starts_with('`') {
                b.cosim("pad.sp", &["--sv-backend", "icarus"])
            } else {
                b.cosim(
                    "pad.sp",
                    &["--sv-backend", "cmd", "--sv-bin", "missing-peer"],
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
    b.put("map.json", r#"{"a2d":[{"port":"p","node":"p"}]}"#);
    b.put("dut.sv", "`ifdef AMS_XEZIM\nmodule sar(inout p); endmodule\n`else\nmodule sar(input p); endmodule\n`endif");
    // This peer implements only the Xezim preprocessing invocation.
    b.put(
        "xezim",
        r#"#!/bin/sh
[ "$1" = "--preprocess" ] && [ "$2 $3 $4 $5" = "-D AMS_XEZIM=1 -D AMS_STDIN_FOPEN=1" ] || exit 2
[ -f "$6" ] && [ "$#" = 6 ] || exit 2
touch preprocessed
echo 'module sar(inout p); endmodule'
"#,
    );
    fs::set_permissions(b.0.join("xezim"), fs::Permissions::from_mode(0o700)).unwrap();
    for (backend, bin, message) in [
        ("xezim", "./xezim", "COSIM-INOUT"),
        ("cmd", "missing-peer", "requires preprocessed --sv input"),
    ] {
        let out = b.cosim("pad.sp", &["--sv-backend", backend, "--sv-bin", bin]);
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
    b.put("map.json", r#"{"d2a":[{"port":"p","node":"p"}]}"#);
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
    let map = r#"{"io":[{"out":"a","oe":"ea","in":"ia","node":"p","x_enable":"release"},
                        {"out":"b","oe":"eb","in":"ib","node":"p","x_enable":"drive"}],
                  "a2d":[{"port":"probe","node":"p"}]}"#;
    b.put("map.json", map);
    success(b.cosim("pad.sp", &["--wave-grid", "uniform"]));
    let mut w = b.wave("cosim.xwf2");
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
        &["--wave", "fatal.xwf2", "--event-log", "fatal.events"],
    );
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("ea at 1 ps"));
    assert!(!b.0.join("fatal.xwf2").exists() && !b.0.join("fatal.events").exists());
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
        for args in [vec!["--save-at", "19", "image"], vec!["--restore", "image"]] {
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
        r#"{"sample_ps":2,"io":[{"out":"o","oe":"e","in":"i","node":"p"}]}"#,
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
            b.cosim("pad.sp", &["--sv-backend", "icarus"])
        } else {
            b.cosim(
                "pad.sp",
                &["--sv-backend", "cmd", "--sv-bin", "missing-peer"],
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
        assert!(!b.0.join("cosim.events").exists() && !b.0.join("cosim.xwf2").exists());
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
            &format!(r#"{{"{mapping}":[{{"port":"enable","node":"p"}}]}}"#),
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
    b.put("map.json", r#"{"d2a":[{"port":"enable","node":"p"}]}"#);
    b.put(
        "dut.sv",
        "module sar(.enable({a,b})); output a,b; task t(input a); endtask endmodule",
    );
    let out = b.cosim(
        "pad.sp",
        &["--sv-backend", "cmd", "--sv-bin", "missing-peer"],
    );
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("starting missing-peer"),
        "{out:?}"
    );
    b.put(
        "map.json",
        r#"{"d2a_real":[{"node":"p","port":"v","r_port":"r"}]}"#,
    );
    reject(
        "module sar(output [63:0] v, input [63:0] r); endmodule",
        "r",
        "d2a_real",
        "input",
        "output",
    );
    b.put("map.json", r#"{"a2d_real":[{"node":"p","port":"sense"}]}"#);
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
        b.put("map.json", r#"{"d2a":[{"port":"enable","node":"p"}],"a2d":[{"port":"sense","node":"p"}]}"#);
        success(b.cosim("pad.sp", &[]));
        let mut wave = b.wave("cosim.xwf2");
        assert!(column(&mut wave, "v(p)").iter().all(|&v| v > 0.9));
        assert!(column(&mut wave, "d(sense)").iter().all(|&v| v == 1.));
    }
}
