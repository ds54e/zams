//! Exercise both real Celox frontends, including process boundaries on restore.
use std::io::Write;
use std::process::{Command, Output, Stdio};

#[path = "../../zams-cosim-runner-core/tests/support/deliveries.rs"]
mod deliveries;
fn invoke_fixture(args: &str, input: &str) -> Output {
    deliveries::execute(args, input)
}

fn invoke(args: &str, input: &str) -> Output {
    invoke_in(std::path::Path::new("tests/hdl"), args, input)
}

fn invoke_in(dir: &std::path::Path, args: &str, input: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_celox-cosim"))
        .args(args.split_ascii_whitespace())
        .current_dir(dir)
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

fn run_fixture(args: &str, input: &str) -> String {
    let out = invoke_fixture(args, input);
    assert!(out.status.success(), "{args}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn run(args: &str, input: &str) -> String {
    let output = invoke(args, input);
    assert!(output.status.success(), "{args}: {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn protocol_and_elaborated_ports() {
    assert_eq!(run("--protocol", ""), "ZAMS_COSIM_RUNNER_V4\n");
    for lang in ["veryl", "sv"] {
        assert_eq!(
            run(&format!("--emit-ports --top Sar --lang {lang} sar.{lang}"), ""),
            "module Sar(input [0:0] clk, input [0:0] rst_n, input [0:0] cmp, output [2:0] trial, output [0:0] done); endmodule\n"
        );
    }
    assert_eq!(
        run_fixture("--emit-ports -s Split split.sv", ""),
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
        assert_eq!(run_fixture(&args, input), expected, "{lang}");
    }
}

#[test]
fn split_observes_new_inputs_before_the_register_commits() {
    let args = "-s Split --event --stop 8 --split --a2d clk:1 --a2d data:2 --d2a word:4 split.sv";
    assert_eq!(
        run_fixture(args, "011\n4\n111\n8\n110\n8\n"),
        "ZAMS_COSIM 0\nZAMS_COSIM 0 1010 00xx 0010\n\
         ZAMS_COSIM 4\nZAMS_COSIM 4 1000 1010 1000\n\
         ZAMS_COSIM 8\nZAMS_COSIM 8 1011 1000 1011\n"
    );
}

#[test]
fn pll_feedback_divides_vco_by_four() {
    // Reset first with the clock stopped low, then with it held high.
    let commands = format!(
        "step\nstep rst_n=1\n{}step rst_n=0\n\
         step rst_n=1 vco=1\nstep vco=0\nstep vco=1\nstep rst_n=0\nstep rst_n=1\n",
        "step vco=1\nstep vco=0\n".repeat(6)
    );
    let expected = [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0]
        .map(|v| format!("outputs feedback={v}\n"))
        .concat();
    for source in ["pll", "pll/Veryl.toml", "pll/rtl/divider.veryl"] {
        assert_eq!(
            run_fixture(&format!("-s Divider {source}"), &commands),
            expected
        );
    }
}

#[test]
fn falling_edge_and_synchronous_reset_only_on_falling_edge() {
    let commands = "step c=1 clear=1\nstep c=0 valid=1\nstep c=1 clear=0 data=7\n\
                    step c=0\nstep clear=1\nstep c=1\nstep c=0\n";
    assert_eq!(
        run_fixture("-s Falling falling.veryl", commands),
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
        run_fixture("-s Clocks clocks.sv", commands),
        "outputs count=0 sampled=15\noutputs count=1 sampled=0\noutputs count=1 sampled=0\n\
         outputs count=2 sampled=1\noutputs count=0 sampled=15\noutputs count=0 sampled=15\n\
         outputs count=0 sampled=15\n"
    );
}

#[test]
fn masked_output_aborts_before_drive() {
    let args = "-s Masked --event --stop 0 --a2d select_z:1 --d2a bus:8 masked.sv";
    for (input, state) in [("0\n0\n", "X"), ("1\n0\n", "Z")] {
        let out = run_fixture(args, input);
        assert!(out.contains(&state.to_lowercase()), "{out}");
    }
}

#[test]
fn drive_replay_restores_hidden_phase_and_high_clock_across_processes() {
    let args = "--stdio -s Divider pll/rtl/divider.veryl";
    let prefix = "step\nstep rst_n=1 vco=1\n";
    let suffix = "step vco=1\nstep vco=0\nstep vco=1\nsave_state\n";
    let saved = run_fixture(args, &format!("{prefix}save_state\n"));
    let image = saved.split_once("state ").unwrap().1.trim_end();
    let continuous = run_fixture(args, &format!("{prefix}{suffix}"));
    let restore = format!("restore_state {image}\n{suffix}");
    let restored = run_fixture(args, &restore);
    assert!(restored.starts_with(
        "outputs feedback=0\noutputs feedback=0\noutputs feedback=0\noutputs feedback=1\nstate "
    ));
    assert_eq!(continuous, format!("outputs feedback=0\n{restored}"));
    assert_eq!(run_fixture(args, &restore.repeat(2)), restored.repeat(2));

    // The same divider loaded as a project has a different checkpoint identity.
    let rejected = invoke_fixture("-s Divider pll/Veryl.toml", &restore);
    assert!(!rejected.status.success() && rejected.stdout.is_empty());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("incompatible checkpoint"));
}

#[test]
fn port_width_limit_and_explicit_language_are_enforced() {
    let args = "--lang sv -s Word ports.sv";
    assert_eq!(
        run_fixture(args, "step a=18446744073709551615\n"),
        "outputs y=18446744073709551615\n"
    );
    for args in [
        "--emit-ports --lang sv -s Sar sar.veryl",
        "--emit-ports --lang veryl -s Sar sar.sv",
        "--emit-ports -s Sar",
        "--emit-ports -s Missing sar.veryl",
    ] {
        let output = invoke_fixture(args, "");
        assert!(!output.status.success(), "{args}");
        assert!(output.stdout.is_empty());
        assert!(!output.stderr.is_empty());
    }
}

#[test]
fn replay_rejects_changed_sources_even_with_identical_top_and_outputs() {
    let saved = run_fixture("-s Split split.sv", "step clk=1 data=2\nsave_state\n");
    let image = saved.split_once("state ").unwrap().1;
    let output = invoke_fixture(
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
        run_fixture(args, &format!("{desc:064b}{asc:064b}\n0\n")),
        format!("ZAMS_COSIM 0\nZAMS_COSIM 0 1001{asc:064b}{desc:064b}\n")
    );
}

#[test]
fn veryl_build_source_excludes_sibling_testbench() {
    let args = "--emit-ports -s Scratch";
    assert!(run_fixture(&format!("{args} pll/tb/scratch.veryl"), "").starts_with("module Scratch("));
    for project in ["pll", "pll/Veryl.toml"] {
        let output = invoke_fixture(&format!("{args} {project}"), "");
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
            "-s DataClock derived.sv",
            "internal clock/reset domain data_clock",
        ),
        ("-s Preprocessed preprocess.sv", "divider.svh"),
        ("-s Preprocessed -I headers preprocess.sv", "OFFSET"),
        (
            "-s DerivedReset derived.sv",
            "internal clock/reset domain reset",
        ),
    ] {
        let output = invoke_fixture(&format!("--emit-ports {args}"), "");
        assert_eq!(output.status.code(), Some(1), "{args}: {output:?}");
        assert!(output.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(message),
            "{args}: {output:?}"
        );
    }
}

#[test]
fn plain_sv_and_mixed_checkpoints_keep_the_w1_identity() {
    assert_eq!(
        run_fixture("-s Word ports.sv", "save_state\n"),
        "state 5a43523320653435616533623431616264646363340a33346364373139336635633631666332\n"
    );
    assert_eq!(
        run_fixture(SV_TOP, "step\nsave_state\n"),
        "outputs divided=0\nstate 5a43523320333264623965373731613831343765320a\
         445249564520303020300a35643036313965613333376436333333\n"
    );
}

#[test]
fn celox_017_journals_are_incompatible_even_with_unchanged_sources() {
    // The same two save_state commands above, recorded with Celox 0.17.0.
    let sv = "5a43523320623363643337623136633739343437640a31353639383039623139656461383932";
    let mixed = "5a43523320653761633936633964396133613365630a\
                 445249564520303020300a63343138313138643662323130326666";
    for (args, image) in [("-s Word ports.sv", sv), (SV_TOP, mixed)] {
        let out = invoke_fixture(args, &format!("restore_state {image}\n"));
        assert_eq!(out.status.code(), Some(1));
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("incompatible checkpoint"));
    }
}

#[test]
fn repeated_sv_paths_preserve_compilation_order_and_checkpoint_identity() {
    for (args, repeated) in [
        ("-s Word split.sv ports.sv", "split.sv"),
        ("-s Word include.sv", "include.sv"),
        (SV_TOP, "--sv-source mixed.sv"),
    ] {
        let commands = "step\nsave_state\n";
        assert_eq!(
            run_fixture(&format!("{args} {repeated}"), commands),
            run_fixture(args, commands),
            "{args}"
        );
    }
}

#[test]
fn inverted_reductions_are_one_bit_before_context_sizing() {
    let dir = std::env::temp_dir().join(format!("celox-reductions-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    std::fs::write(
        dir.join("dut.sv"),
        "`define NOR(x) ~|x
module dut(input logic [3:0] x, output logic [3:0] a,b,c,d,e,f,g);
    assign a = `NOR(x);
    assign b = ~&x;
    assign c = ~^x;
    assign d = 4'd5 & ~|x;
    assign e = ^~(x[3:0]);
    assign f = x ~^ 4'b0011;
    assign g = ~(|x);
endmodule",
    )
    .unwrap();
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let args = format!("--standalone --engine {engine} -s dut dut.sv");
        let out = invoke_in(&dir, &args, "step x=9\nstep x=0\n");
        assert!(out.status.success(), "{out:?}");
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            "outputs a=0 b=1 c=1 d=0 e=1 f=5 g=14\noutputs a=1 b=1 c=1 d=1 e=1 f=12 g=15\n"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn inverted_reductions_in_procedures_functions_ports_and_generate_blocks() {
    // At x=15 the combinational NAND is false, but saved changes only
    // on the next rising edge. The comparison in the if widens to 4 bits.
    let steps = "step x=0 clk=1\nstep x=15 clk=0\nstep clk=1\nstep x=1 clk=0\n";
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let args = format!("--engine {engine} -s Reductions reductions.sv");
        assert_eq!(
            run_fixture(&args, steps),
            "outputs comb=1 saved=1 cond=5 func=1 port_y=1 gen_y=1\n\
             outputs comb=0 saved=1 cond=2 func=1 port_y=0 gen_y=1\n\
             outputs comb=0 saved=0 cond=2 func=1 port_y=0 gen_y=1\n\
             outputs comb=0 saved=0 cond=5 func=0 port_y=0 gen_y=0\n"
        );
    }
}

#[test]
fn veryl_inverted_reductions_widen_from_one_bit() {
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let args = format!("--engine {engine} -s Reductions reductions.veryl");
        assert_eq!(
            run_fixture(&args, "step x=0\nstep x=15\nstep x=1\n"),
            "outputs a=1 b=1 c=1\noutputs a=0 b=0 c=1\noutputs a=0 b=1 c=0\n"
        );
    }
}

#[test]
fn native_preprocessing_handles_relative_includes_builtins_and_options() {
    assert_eq!(
        run_fixture("-s Word include.sv", "step a=9\n"),
        "outputs y=9\n"
    );
    assert_eq!(
        run_fixture("-s LineMacro line_macro.sv", "step\n"),
        "outputs y=2\n"
    );
    assert_eq!(
        run_fixture("-s FileMacro file_macro.sv", "step\n"),
        format!("outputs y={}\n", u64::from_be_bytes(*b"macro.sv"))
    );
    for opts in [
        "-I headers -D OFFSET=2 -DONE",
        "--include-dir headers --define OFFSET=2 --define ONE",
    ] {
        let args = format!("-s Preprocessed {opts} preprocess.sv");
        assert_eq!(run_fixture(&args, "step a=3\n"), "outputs y=6\n");
    }
}

#[test]
fn changed_header_invalidates_a_checkpoint_even_with_identical_drives() {
    let dir = std::env::temp_dir().join(format!("celox-header-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    std::fs::write(dir.join("preprocess.sv"), include_str!("hdl/preprocess.sv")).unwrap();
    let path = dir.join("divider.svh");
    std::fs::write(&path, "`define UNUSED 1\n").unwrap();
    let args = "--standalone -s Preprocessed -DOFFSET=2 -DONE preprocess.sv";
    let saved = invoke_in(&dir, args, "step a=3\nsave_state\n");
    assert!(saved.status.success(), "{saved:?}");
    let output = String::from_utf8(saved.stdout).unwrap();
    let image = output.split_once("state ").unwrap().1;
    std::fs::write(&path, "`define UNUSED 2\n").unwrap();
    let rejected = invoke_in(&dir, args, &format!("restore_state {image}"));
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("incompatible checkpoint"));
}

#[test]
fn derived_clocks_follow_edges_and_reject_data_only_transitions() {
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let divider = format!("--engine {engine} -s Derived derived.sv");
        let sequence = "step\nstep clk=1\nstep clk=0\nstep clk=1\nstep clk=0\nstep clk=1\n";
        assert_eq!(
            run_fixture(&divider, sequence),
            "outputs q=0\noutputs q=1\noutputs q=1\noutputs q=1\noutputs q=1\noutputs q=0\n"
        );
        let gated = format!("--engine {engine} -s Gated derived.sv");
        assert_eq!(run_fixture(&gated, "step enable=1\nstep clk=1\nstep clk=0\nstep enable=0\nstep clk=1\n"),
            "outputs q=0 direct=0\noutputs q=1 direct=1\noutputs q=1 direct=1\noutputs q=1 direct=1\noutputs q=1 direct=0\n");
        for change in ["enable=1", "enable=1 clk=0"] {
            let rejected = invoke_fixture(&gated, &format!("step clk=1\nstep {change}\n"));
            assert!(!rejected.status.success());
            assert_eq!(rejected.stdout, b"outputs q=0 direct=1\n");
            assert!(String::from_utf8_lossy(&rejected.stderr)
                .contains("data-driven internal clock gated"));
        }
    }
}

#[test]
fn three_level_veryl_sv_veryl_replays_hidden_state_and_binds_options() {
    let args = "--lang mixed -s Outer -f hierarchy.f --define INVERT=0 hierarchy.veryl pll/rtl/divider.veryl";
    assert_eq!(
        run(&format!("--emit-ports {args}"), ""),
        "module Outer(input [0:0] tick, input [0:0] clear_n, output [0:0] divided); endmodule\n"
    );
    let prefix = "step\nstep tick=1 clear_n=1\n";
    let suffix = "step tick=1\nstep tick=0\nstep tick=1\nsave_state\n";
    let saved = run_fixture(args, &format!("{prefix}save_state\n"));
    let image = saved.split_once("state ").unwrap().1;
    let resume = format!("restore_state {image}{suffix}");
    let restored = run_fixture(&format!("--engine auto {args}"), &resume);
    assert!(restored.starts_with(&format!("{DIVIDED}state ")));
    assert_eq!(
        run_fixture(args, &format!("{prefix}{suffix}")),
        format!("outputs divided=0\n{restored}")
    );
    for extra in ["-DUNUSED=2", "-I."] {
        let rejected = invoke_fixture(&format!("{args} {extra}"), &resume);
        assert!(!rejected.status.success());
        assert!(rejected.stdout.is_empty());
        assert!(String::from_utf8_lossy(&rejected.stderr).contains("incompatible checkpoint"));
    }
}

#[test]
fn issue_1004_assertion_and_output_use_stderr_without_corrupting_drives() {
    let dir = std::path::Path::new("../../tests/fixtures/issues/1004");
    let output = invoke_in(
        dir,
        "--standalone --engine interp -s dut dut.sv",
        "step d=0\nstep d=1\n",
    );
    assert_eq!(output.status.code(), Some(1), "{output:?}");
    assert_eq!(output.stdout, b"outputs q=0\n");
    let messages = String::from_utf8(output.stderr).unwrap();
    for expected in [
        "edge seen\n",
        "Warning:",
        "checking q",
        "Error:",
        "q is wrong",
    ] {
        assert!(messages.contains(expected), "{messages}");
    }
}

#[test]
fn clocked_and_combinational_finish_abort_before_drive() {
    let args = "-s Halt halt.sv --event --stop 2 --a2d clk:1 --a2d halt:1 \
                --a2d immediate:1 --d2a q:1";
    for frame in ["011", "100"] {
        let output = invoke_fixture(args, &format!("001\n1\n000\n2\n{frame}\n2\n"));
        assert_eq!(output.status.code(), Some(1), "{output:?}");
        assert_eq!(
            output.stdout,
            b"ZAMS_COSIM 0\nZAMS_COSIM 0 1\nZAMS_COSIM 1\nZAMS_COSIM 1 0\nZAMS_COSIM 2\n"
        );
        assert!(String::from_utf8_lossy(&output.stderr).contains("$finish"));
    }
}

const VERYL_TOP: &str = "--lang mixed -s VerylTop --sv-source child.sv mixed.veryl";
const SV_TOP: &str = "-s SvTop --sv-source mixed.sv pll/rtl/divider.veryl";
const DIVIDE: &str = "step\nstep tick=1 clear_n=1\nstep tick=0\nstep tick=1\n";
const DIVIDED: &str =
    "outputs divided=0\noutputs divided=0\noutputs divided=0\noutputs divided=1\n";

#[test]
fn mixed_veryl_top_with_sv_child_and_sv_top_with_veryl_child() {
    assert_eq!(
        run_fixture(
            &format!("{VERYL_TOP} --event --stop 1 --a2d z:4 --a2d a:4 --d2a result:4"),
            "00110010\n1\n10010001\n1\n"
        ),
        "ZAMS_COSIM 0\nZAMS_COSIM 0 1101\nZAMS_COSIM 1\nZAMS_COSIM 1 0010\n"
    );
    assert_eq!(run_fixture(SV_TOP, DIVIDE), DIVIDED);
}

#[test]
fn test_items_and_clock_domains_leave_rtl_intact() {
    assert_eq!(
        run_fixture(
            "-s Domain ../../../../tests/fixtures/issues/1851/tests.veryl",
            "step clk=0\nstep clk=1\n",
        ),
        "outputs q=0\noutputs q=1\n"
    );
}

#[test]
fn unsupported_veryl_blocks_stop_before_emitting_ports() {
    let dir = std::env::temp_dir().join(format!("celox-veryl-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let source = dir.join("dut.veryl");
    let args = "--emit-ports -s Inline dut.veryl";
    std::fs::write(
        &source,
        include_str!("../../../tests/fixtures/issues/1851/inline.veryl"),
    )
    .unwrap();
    let rejected = invoke_in(&dir, args, "");
    assert!(!rejected.status.success() && rejected.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&rejected.stderr).contains("dut.veryl:4: unsupported Veryl embed")
    );

    let rom = r#"module Inline (i: input logic, q: output logic<8>) {
        #[allow(initial_assign)]
        var rom: logic<8>[2];
        initial { $readmemh("data.hex", rom); }
        assign q = rom[i];
    }"#;
    std::fs::write(dir.join("data.hex"), "0f\naa\n").unwrap();
    std::fs::write(&source, rom).unwrap();
    let run = invoke_in(
        &dir,
        "--standalone -s Inline dut.veryl",
        "step i=1\nstep i=0\n",
    );
    assert!(run.status.success(), "{run:?}");
    assert_eq!(run.stdout, b"outputs q=170\noutputs q=15\n");
    for (block, reason) in [
        (
            r#"initial { $readmemh("data.hex", rom); $assert(false, "bad"); }"#,
            "initial",
        ),
        (r#"initial { $display("ignored"); }"#, "initial"),
        (r#"final { $assert(q == 0, "bad"); }"#, "final"),
    ] {
        std::fs::write(
            &source,
            rom.replace(r#"initial { $readmemh("data.hex", rom); }"#, block),
        )
        .unwrap();
        let out = invoke_in(&dir, args, "");
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr)
                .contains(&format!("unsupported Veryl {reason} block")),
            "{out:?}"
        );
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn mixed_expressions_keep_each_named_connection_and_its_direction() {
    let args = "--lang mixed -s Pins --sv-source child.sv pins.veryl";
    // Child adds the two nibbles. Check both halves of a concatenated output.
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        assert_eq!(
            run_fixture(&format!("--engine {engine} {args}"), "step x=1\nstep x=2\n"),
            "outputs hi=1 lo=3\noutputs hi=2 lo=3\n"
        );
    }
}

#[test]
fn mixed_open_output_and_generate_index_keep_later_pins_aligned() {
    let args = "--lang mixed -s Open --sv-source child.sv pins.veryl";
    assert_eq!(
        run_fixture(args, "step x=1\nstep x=2\n"),
        "outputs q=2\noutputs q=3\n"
    );
}

#[test]
fn mixed_imported_constant_keeps_the_following_output_aligned() {
    let args = "-s Imported --sv-source child.sv cfg.veryl core.veryl";
    assert_eq!(
        run_fixture(args, "step\n"),
        format!("outputs q={}\n", 0x2a0f)
    );
}

#[test]
fn mixed_generic_parameter_keeps_the_following_output_aligned() {
    let args = "-s Generic --sv-source child.sv cfg.veryl core.veryl";
    assert_eq!(
        run_fixture(args, "step\n"),
        format!("outputs q={}\n", 0x2a1b)
    );
}

#[test]
fn mixed_parameterized_inputs_accept_selects_and_qualified_constants() {
    let args = "-s Selected --sv-source child.sv cfg.veryl core.veryl";
    assert_eq!(
        run_fixture(args, "step bus=258\nstep bus=511\n"),
        "outputs lo=2 TRIM=15\noutputs lo=255 TRIM=15\n"
    );
}

#[test]
fn mixed_raw_pin_name_uses_the_sv_input_width() {
    let args = "-s RawPin --sv-source child.sv pins.veryl";
    assert_eq!(run_fixture(args, "step x=2\n"), "outputs q=253\n");
}

#[test]
fn mixed_sizing_rejects_unresolved_sv_widths() {
    let out = invoke(
        "--lang mixed --emit-ports -s Unresolved --sv-source child.sv unresolved.veryl",
        "",
    );
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
    assert!(
        error.contains("Sized.a: cannot determine SV input width") && error.contains("~x"),
        "{out:?}"
    );
}

#[test]
fn mixed_emit_ports_preserve_declaration_order_for_both_top_languages() {
    assert_eq!(
        run(&format!("--emit-ports {VERYL_TOP}"), ""),
        "module VerylTop(input [3:0] z, output [3:0] result, input [3:0] a); endmodule\n"
    );
    assert_eq!(
        run(&format!("--emit-ports {SV_TOP}"), ""),
        "module SvTop(input [0:0] tick, output [0:0] divided, input [0:0] clear_n); endmodule\n"
    );
}

#[test]
fn mixed_project_uses_emitted_module_names() {
    for project in ["pll", "pll/Veryl.toml"] {
        let args = format!("-s SvTop --sv-source project.sv {project}");
        assert_eq!(run_fixture(&args, DIVIDE), DIVIDED);
        let bare = invoke_fixture(&args.replace("project.sv", "mixed.sv"), "");
        assert!(!bare.status.success());
        assert!(
            String::from_utf8_lossy(&bare.stderr).contains("Divider"),
            "{bare:?}"
        );
    }
}

#[test]
fn mixed_checkpoint_replays_across_processes_and_rejects_changed_sv_source() {
    let saved = run_fixture(SV_TOP, "step\nstep tick=1 clear_n=1\nsave_state\n");
    let image = saved.split_once("state ").unwrap().1;
    let resume =
        format!("restore_state {image}step tick=1\nstep tick=0\nstep tick=1\nsave_state\n");
    let restored = run_fixture(SV_TOP, &resume);
    assert!(restored.starts_with(&format!("{DIVIDED}state ")));
    let continuous = run_fixture(
        SV_TOP,
        "step\nstep tick=1 clear_n=1\nstep tick=1\nstep tick=0\nstep tick=1\nsave_state\n",
    );
    assert_eq!(continuous, format!("outputs divided=0\n{restored}"));

    // Same port layout and behavior, different SV wiring.
    let changed = SV_TOP.replace("mixed.sv", "rewired.sv");
    assert_eq!(run_fixture(&changed, DIVIDE), DIVIDED);
    let rejected = invoke_fixture(&changed, &resume);
    assert!(!rejected.status.success());
    assert!(rejected.stdout.is_empty());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("incompatible checkpoint"));
}

#[test]
fn mixed_rejects_unknown_modules_and_missing_sv_source() {
    for (args, message) in [
        ("-s SvTop --sv-source mixed.sv sar.veryl", "Divider"),
        ("-s VerylTop --sv-source ports.sv mixed.veryl", "Child"),
        (
            "-s SvTop --sv-source project.sv dependencies",
            "external Veryl dependencies are unsupported",
        ),
        (
            "--lang mixed -s VerylTop mixed.veryl",
            "--lang mixed requires a Veryl source and at least one --sv-source",
        ),
    ] {
        let output = invoke_fixture(&format!("--emit-ports {args}"), "");
        assert_eq!(output.status.code(), Some(1), "{args}: {output:?}");
        assert!(output.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(message),
            "{args}: {output:?}"
        );
    }
}

const JIT_SUPPORTED: bool = cfg!(any(
    all(
        target_os = "linux",
        any(target_arch = "x86_64", target_arch = "aarch64")
    ),
    all(target_os = "windows", target_arch = "x86_64")
));

#[test]
fn event_stdout_matches_across_engines() {
    let args = "-s Sar --event --stop 4 --a2d clk:1 --a2d rst_n:1 --a2d cmp:1 --d2a trial:3 --adc done trial sar.sv";
    let input = "000\n1\n011\n2\n110\n3\n111\n4\n010\n4\n";
    let interp = run_fixture(&format!("--engine interp {args}"), input);
    assert!(interp.contains("ZAMS_COSIM 3 110 0 110\n"));
    assert_eq!(run_fixture(args, input), interp);
    assert_eq!(run_fixture(&format!("--engine auto {args}"), input), interp);
    if JIT_SUPPORTED {
        assert_eq!(run_fixture(&format!("--engine jit {args}"), input), interp);
    } else {
        let output = invoke_fixture(&format!("--engine jit {args}"), "");
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr)
            .contains("engine jit is unavailable on this target"));
    }
}

#[test]
fn only_auto_retries_native_build_errors() {
    // Missing top forces a build error in both engines. Only auto should
    // attempt both builds, and its diagnostic must stay off the wire.
    for flags in ["", "--engine auto", "--engine interp", "--engine jit"] {
        let output = invoke_fixture(&format!("{flags} -s Missing ports.sv"), "");
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        let error = String::from_utf8_lossy(&output.stderr);
        let fallback = matches!(flags, "" | "--engine auto") && JIT_SUPPORTED;
        assert_eq!(
            error.contains("celox-cosim: note: native engine unavailable ("),
            fallback,
            "{error}"
        );
        assert_eq!(error.contains("), using interpreter"), fallback, "{error}");
    }
}

#[test]
fn checkpoint_saved_under_one_engine_restores_under_the_other() {
    let other = if JIT_SUPPORTED { "jit" } else { "auto" };
    // The SV wrapper hides the phase of its Veryl divider. A held-high
    // clock after restore must not increment it a second time.
    let prefix = "step\nstep tick=1 clear_n=1\n";
    let suffix = "step tick=1\nstep tick=0\nstep tick=1\nsave_state\n";
    for (from, to) in [("interp", other), (other, "interp")] {
        let source = format!("--engine {from} {SV_TOP}");
        let saved = run_fixture(&source, &format!("{prefix}save_state\n"));
        let image = saved.split_once("state ").unwrap().1;
        let restored = run_fixture(
            &format!("--engine {to} {SV_TOP}"),
            &format!("restore_state {image}{suffix}"),
        );
        assert!(restored.starts_with(&format!("{DIVIDED}state ")));
        assert_eq!(
            run_fixture(&source, &format!("{prefix}{suffix}")),
            format!("outputs divided=0\n{restored}")
        );
    }
}

#[path = "../../zams-cosim-runner-core/tests/support/event_loop.rs"]
mod event_loop;

#[test]
#[cfg_attr(test, ignore = "manual event loop benchmark")]
fn bench_event_loop() {
    if JIT_SUPPORTED {
        event_loop::benchmark(
            "celox",
            env!("CARGO_BIN_EXE_celox-cosim"),
            "tests/hdl/bench.veryl",
        );
    }
}

#[path = "engine/v4.rs"]
mod v4;

#[test]
fn itor_extends_to_integer_before_interpreting_the_sign() {
    for engine in ["interp", "auto"] {
        assert_eq!(
            run_fixture(
                &format!("--engine {engine} -s Itor boundary.sv"),
                "step a=1\nstep a=0\n"
            ),
            "outputs q=110 r=206\noutputs q=30 r=30\n"
        );
    }
}

#[test]
fn generic_widths_survive_mixed_elaboration() {
    for engine in ["interp", "auto"] {
        assert_eq!(
            run_fixture(
                &format!("--engine {engine} -s GenericTop --sv-source child.sv mixed.veryl"),
                "step d=5\nstep d=15\n"
            ),
            "outputs q=12\noutputs q=0\n"
        );
    }
}
