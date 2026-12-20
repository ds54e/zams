//! Exercise both real Celox frontends, including process boundaries on restore.
use std::io::Write;
use std::process::{Command, Output, Stdio};

fn invoke(args: &str, input: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_celox-cosim"))
        .args(args.split_ascii_whitespace())
        .current_dir("tests/hdl")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

fn run(args: &str, input: &str) -> String {
    let output = invoke(args, input);
    assert!(output.status.success(), "{args}: {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn protocol_and_elaborated_ports() {
    assert_eq!(run("--protocol", ""), "ZAMS_COSIM_RUNNER_V1\n");
    for lang in ["veryl", "sv"] {
        assert_eq!(
            run(&format!("--emit-ports --top Sar --lang {lang} sar.{lang}"), ""),
            "module Sar(input [0:0] clk, input [0:0] rst_n, input [0:0] cmp, output [2:0] trial, output [0:0] done); endmodule\n"
        );
    }
    assert_eq!(
        run("--emit-ports -s Split split.sv", ""),
        "module Split(input [0:0] clk, output [3:0] word, input [1:0] data); endmodule\n"
    );
}

#[test]
fn sar_three_bits_and_clockless_reset_in_both_languages() {
    // Start in reset at low clock, convert 101, then assert reset with clk held high.
    let input = "000\n1\n011\n2\n110\n3\n111\n4\n010\n5\n011\n6\n110\n7\n111\n8\n101\n8\n";
    let trials = [
        "000", "100", "100", "110", "110", "101", "101", "101", "000",
    ];
    let mut expected = String::new();
    for (t, trial) in trials.iter().enumerate() {
        let done = u8::from(t == 7);
        expected.push_str(&format!(
            "ZAMS_COSIM {t}\nZAMS_COSIM {t} {trial} {done} {trial}\n"
        ));
    }
    for lang in ["sv", "veryl"] {
        let args = format!(
            "-s Sar --event --stop 8 --a2d clk:1 --a2d rst_n:1 --a2d cmp:1 \
                            --d2a trial:3 --adc done trial --lang {lang} sar.{lang}"
        );
        assert_eq!(run(&args, input), expected, "{lang}");
    }
}

#[test]
fn split_observes_new_inputs_before_the_register_commits() {
    let args = "-s Split --event --stop 8 --split --a2d clk:1 --a2d data:2 --d2a word:4 split.sv";
    assert_eq!(
        run(args, "011\n4\n111\n8\n110\n8\n"),
        "ZAMS_COSIM 0\nZAMS_COSIM 0 1010 0000 0010\n\
         ZAMS_COSIM 4\nZAMS_COSIM 4 1000 1010 1000\n\
         ZAMS_COSIM 8\nZAMS_COSIM 8 1011 1000 1011\n"
    );
}

#[test]
fn pll_feedback_divides_vco_by_four() {
    let commands = format!(
        "step\nstep rst_n=1\n{}step rst_n=0\n",
        "step vco=1\nstep vco=0\n".repeat(6)
    );
    let expected = [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0]
        .map(|v| format!("outputs feedback={v}\n"))
        .concat();
    for source in ["pll", "pll/Veryl.toml", "pll/rtl/divider.veryl"] {
        assert_eq!(run(&format!("-s Divider {source}"), &commands), expected);
    }
}

#[test]
fn falling_edge_and_synchronous_reset_only_on_falling_edge() {
    let commands = "step c=1 clear=1\nstep c=0 valid=1\nstep c=1 clear=0 data=7\n\
                    step c=0\nstep clear=1\nstep c=1\nstep c=0\n";
    assert_eq!(
        run("-s Falling falling.veryl", commands),
        "outputs out_data=0\noutputs out_data=9\noutputs out_data=9\noutputs out_data=7\n\
         outputs out_data=7\noutputs out_data=7\noutputs out_data=9\n"
    );
}

#[test]
fn simultaneous_clocks_sample_old_count_and_async_high_reset_wins() {
    let commands = "step clear=1\nstep fast=1 slow=1 clear=0\nstep fast=0 slow=0\n\
                    step fast=1 slow=1\nstep clear=1\nstep fast=0 slow=0 clear=0\n\
                    step fast=1 slow=1 clear=1\n";
    assert_eq!(
        run("-s Clocks clocks.sv", commands),
        "outputs count=0 sampled=15\noutputs count=1 sampled=0\noutputs count=1 sampled=0\n\
         outputs count=2 sampled=1\noutputs count=0 sampled=15\noutputs count=0 sampled=15\n\
         outputs count=0 sampled=15\n"
    );
}

#[test]
fn masked_output_aborts_before_drive() {
    let args = "-s Masked --event --stop 0 --a2d select_z:1 --d2a bus:8 masked.sv";
    for (input, state) in [("0\n0\n", "X"), ("1\n0\n", "Z")] {
        let output = invoke(args, input);
        assert!(!output.status.success());
        assert_eq!(output.stdout, b"ZAMS_COSIM 0\n");
        assert!(String::from_utf8(output.stderr)
            .unwrap()
            .contains(&format!("{state} on two-state output bus")));
    }
}

#[test]
fn drive_replay_restores_hidden_phase_and_high_clock_across_processes() {
    let args = "--stdio -s Divider pll/rtl/divider.veryl";
    let prefix = "step\nstep rst_n=1 vco=1\n";
    let suffix = "step vco=1\nstep vco=0\nstep vco=1\nsave_state\n";
    let saved = run(args, &format!("{prefix}save_state\n"));
    let image = saved.split_once("state ").unwrap().1.trim_end();
    let continuous = run(args, &format!("{prefix}{suffix}"));
    let restored = run(args, &format!("restore_state {image}\n{suffix}"));
    assert!(restored.starts_with(
        "outputs feedback=0\noutputs feedback=0\noutputs feedback=0\noutputs feedback=1\nstate "
    ));
    assert_eq!(continuous, format!("outputs feedback=0\n{restored}"));
}

#[test]
fn port_width_limit_and_explicit_language_are_enforced() {
    let args = "--lang sv -s Word ports.sv";
    assert_eq!(
        run(args, "step a=18446744073709551615\n"),
        "outputs y=18446744073709551615\n"
    );
    for args in [
        "--emit-ports -s TooWide ports.sv",
        "--emit-ports --lang sv -s Sar sar.veryl",
        "--emit-ports --lang veryl -s Sar sar.sv",
        "--emit-ports -s Sar",
    ] {
        let output = invoke(args, "");
        assert!(!output.status.success(), "{args}");
        assert!(output.stdout.is_empty());
        assert!(!output.stderr.is_empty());
    }
}

#[test]
fn replay_rejects_changed_sources_even_with_identical_top_and_outputs() {
    let saved = run("-s Split split.sv", "step clk=1 data=2\nsave_state\n");
    let image = saved.split_once("state ").unwrap().1;
    let output = invoke(
        "--lang sv -s Split split.sv ports.sv",
        &format!("restore_state {image}"),
    );
    assert!(!output.status.success());
    assert!(output.stdout.is_empty());
    assert!(String::from_utf8(output.stderr)
        .unwrap()
        .contains("incompatible checkpoint"));
}

#[test]
fn ascending_and_descending_vectors_preserve_bit_significance() {
    let asc = 0x8123_4567_89ab_cdee_u64;
    let desc = 0x1234_5678_9abc_def1_u64;
    let args = "-s Ranges ports.sv --event --stop 0 --a2d asc:64 --a2d desc:64 \
                --d2a from_desc:64 --d2a from_asc:64 --d2a ends:4";
    // The first binding is the low word. Each range's left bound is its MSB.
    assert_eq!(
        run(args, &format!("{desc:064b}{asc:064b}\n0\n")),
        format!("ZAMS_COSIM 0\nZAMS_COSIM 0 1001{asc:064b}{desc:064b}\n")
    );
}

#[test]
fn veryl_build_source_excludes_sibling_testbench() {
    let args = "--emit-ports -s Scratch";
    assert!(run(&format!("{args} pll/tb/scratch.veryl"), "").starts_with("module Scratch("));
    for project in ["pll", "pll/Veryl.toml"] {
        let output = invoke(&format!("{args} {project}"), "");
        assert_eq!(output.status.code(), Some(1));
        assert!(output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr).contains("top_not_found"));
    }
}

#[test]
fn unsupported_sources_and_internal_events_fail_before_emitting_ports() {
    for (args, message) in [
        (
            "-s Divider dependencies",
            "Veryl dependencies are unsupported",
        ),
        (
            "-s Word include.sv",
            "include.sv:2:1: unsupported SystemVerilog preprocessor directive `include",
        ),
        (
            "-s FileMacro file_macro.sv",
            "file_macro.sv:2:16: unsupported SystemVerilog preprocessor directive `__FILE__",
        ),
        (
            "-s LineMacro line_macro.sv",
            "line_macro.sv:2:16: unsupported SystemVerilog preprocessor directive `__LINE__",
        ),
        (
            "-s Derived derived.sv",
            "internal clock/reset domain divided",
        ),
        (
            "-s DerivedReset derived.sv",
            "internal clock/reset domain reset",
        ),
    ] {
        let output = invoke(&format!("--emit-ports {args}"), "");
        assert_eq!(output.status.code(), Some(1), "{args}: {output:?}");
        assert!(output.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(message),
            "{args}: {output:?}"
        );
    }
}

#[test]
fn clocked_and_combinational_finish_abort_before_drive() {
    let args = "-s Halt halt.sv --event --stop 2 --a2d clk:1 --a2d halt:1 \
                --a2d immediate:1 --d2a q:1";
    for frame in ["011", "100"] {
        let output = invoke(args, &format!("001\n1\n000\n2\n{frame}\n2\n"));
        assert_eq!(output.status.code(), Some(1), "{output:?}");
        assert_eq!(
            output.stdout,
            b"ZAMS_COSIM 0\nZAMS_COSIM 0 1\nZAMS_COSIM 1\nZAMS_COSIM 1 0\nZAMS_COSIM 2\n"
        );
        assert!(String::from_utf8_lossy(&output.stderr).contains("$finish"));
    }
}
