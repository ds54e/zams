//! Veryl RTL regressions through the Celox CLI and the public V4 wire protocol.
use std::fmt::Write as _;
use std::io::Write;
use std::process::{Command, Output, Stdio};
use zams_cosim_runner_core::PortValue;

#[path = "../../zams-cosim-runner-core/tests/support/deliveries.rs"]
mod deliveries;

fn invoke(args: &str, input: &str) -> Output {
    let mut runner = Command::new(env!("CARGO_BIN_EXE_celox-cosim"))
        .current_dir("tests/hdl")
        .args(args.split_whitespace())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    runner
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    runner.wait_with_output().unwrap()
}

fn run_fixture(args: &str, input: &str) -> String {
    let out = deliveries::execute(args, input);
    assert!(out.status.success(), "{args}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn run(args: &str, input: &str) -> String {
    let result = invoke(args, input);
    assert!(
        result.status.success(),
        "{args}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn function_arguments_stay_out_of_module_ports() {
    for top in ["LocalFunction", "PackageFunction", "VoidFunction"] {
        for engine in ["auto", "interp"] {
            let args = format!("--engine {engine} -s {top} functions.veryl");
            assert_eq!(
                run_fixture(&format!("--emit-ports {args}"), ""),
                format!("module {top}(input [0:0] a, output [0:0] q); endmodule\n")
            );
            assert_eq!(
                run_fixture(&args, "step a=0\nstep a=1\n"),
                "outputs q=1\noutputs q=0\n"
            );
        }
    }
}

#[test]
fn modport_members_cannot_disappear_from_the_boundary() {
    for engine in ["auto", "interp"] {
        let args = format!("--emit-ports --engine {engine} -s Consumer modport.veryl");
        let out = invoke(&args, "");
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("unsupported interface port bus."),
            "{out:?}"
        );
    }
}

#[test]
fn function_only_modport_is_rejected_at_its_declaration() {
    for engine in ["auto", "interp"] {
        let args = format!("--emit-ports --engine {engine} -s Consumer function_modport.veryl");
        let out = invoke(&args, "");
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            err.contains("function_modport.veryl:8: unsupported interface port bus."),
            "{err}"
        );
    }
}

#[test]
fn sar_trials_and_adc_report_all_three_bit_codes() {
    let args = "--event --stop 7 -s Sar3 --a2d clk:1 --a2d rst:1 --a2d cmp:1 --a2d start:1 --d2a dac:3 --adc done code sar3.veryl";
    assert_eq!(
        run("--emit-ports -s Sar3 sar3.veryl", ""),
        "module Sar3(input [0:0] clk, input [0:0] rst, input [0:0] cmp, output [2:0] dac, input [0:0] start, output [0:0] done, output [2:0] code); endmodule\n"
    );
    for target in 0..8 {
        let mut input = String::new();
        let mut expected = String::new();
        let mut code = 0;
        let mut trial = 0;
        for tick in 0..=7 {
            let cmp = u8::from(target >= code + trial);
            let sense = match tick {
                0 => 0b0010, // clockless reset
                1 => {
                    trial = 4;
                    0b1001
                }
                _ => {
                    if tick % 2 == 1 {
                        code += trial * cmp;
                        trial >>= 1;
                    }
                    (cmp << 2) | (tick & 1)
                }
            };
            writeln!(input, "{sense:04b}\n{}", (tick + 1).min(7)).unwrap();
            writeln!(
                expected,
                "ZAMS_COSIM {tick}\nZAMS_COSIM {tick} {:03b} {} {code:03b}",
                code + trial,
                u8::from(tick == 7)
            )
            .unwrap();
        }
        assert_eq!(code, target);
        assert_eq!(run_fixture(args, &input), expected, "target {target:03b}");
    }
}

#[test]
fn project_manifest_and_directory_apply_clock_and_reset_defaults() {
    for source in ["defaults/Veryl.toml", "defaults"] {
        assert_eq!(
            run_fixture(
                &format!("-s ProjectDefaults {source}"),
                "step rst=1\nstep rst=0 clk=1\nstep clk=0\n"
            ),
            "outputs q=1\noutputs q=1\noutputs q=0\n",
            "{source}"
        );
    }
}

#[test]
fn derived_clocks_reject_data_only_edges_before_drive() {
    for top in ["GatedClock", "ScheduledClock", "OutputClock"] {
        let args =
            format!("-s {top} --event --stop 2 --a2d clk:1 --a2d enable:1 --d2a q:1 edges.veryl");
        // Clocking the gate is valid. Dropping enable with clk held high is not.
        let out = deliveries::execute(&args, "10\n1\n11\n2\n01\n2\n");
        assert!(!out.status.success(), "{top}: {out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("data-driven internal clock gated"),
            "{top}: {out:?}"
        );
        assert!(out.stdout.ends_with(b"ZAMS_COSIM 2\n"), "{top}: {out:?}");
    }
}

#[test]
fn aliased_internal_reset_clears_with_the_clock_stopped() {
    assert_eq!(
        run_fixture(
            "-s InternalReset edges.veryl",
            "step clear=1\nstep clear=0 clk=1\nstep clk=0\nstep clear=1\n"
        ),
        "outputs q=0\noutputs q=1\noutputs q=1\noutputs q=0\n"
    );
}

#[test]
fn split_reports_before_immediate_and_committed_levels() {
    let args = "-s Split --event --stop 1 --split --a2d clk:1 --a2d rst:1 --a2d d:1 --d2a q:1 --d2a direct:1 words.veryl";
    assert_eq!(
        run_fixture(args, "010\n1\n101\n1\n"),
        "ZAMS_COSIM 0\nZAMS_COSIM 0 00 10 00\nZAMS_COSIM 1\nZAMS_COSIM 1 11 00 10\n"
    );
}

#[test]
fn falling_edge_samples_synchronous_reset_only_on_fall() {
    let commands = "step rst=1 clk=1\nstep clk=0 valid=1\nstep rst=0 clk=1 d=3\nstep clk=0\nstep rst=1\nstep clk=1\nstep clk=0\n";
    assert_eq!(run_fixture("-s Falling edges.veryl", commands),
        "outputs q=0\noutputs q=9\noutputs q=9\noutputs q=3\noutputs q=3\noutputs q=3\noutputs q=9\n");
}

#[test]
fn simultaneous_clocks_swap_old_values_and_reset_together() {
    let commands =
        "step rst=1\nstep rst=0 a=1 b=1\nstep a=0 b=0\nstep a=1\nstep a=0\nstep rst=1 a=1 b=1\n";
    assert_eq!(run_fixture("-s TwoClocks edges.veryl", commands),
        "outputs x=1 y=2\noutputs x=2 y=1\noutputs x=2 y=1\noutputs x=1 y=1\noutputs x=1 y=1\noutputs x=1 y=2\n");
}

#[test]
fn asymmetric_words_preserve_both_bit_orders() {
    let args = "-s WordOrder --event --stop 1 --a2d data:64 --d2a descending:64 --d2a ascending:64 --d2a bit_zero:1 words.veryl";
    let mut input = String::new();
    let mut expected = String::new();
    for (tick, word) in [0x8123_4567_89ab_cde0_u64, 0x0123_4567_89ab_cdef]
        .into_iter()
        .enumerate()
    {
        writeln!(input, "{word:064b}\n1").unwrap();
        // A separate bit-zero probe catches matching reversals on input and output.
        writeln!(
            expected,
            "ZAMS_COSIM {tick}\nZAMS_COSIM {tick} {}{:064b}{word:064b}",
            word & 1,
            word.reverse_bits(),
        )
        .unwrap();
    }
    assert_eq!(run_fixture(args, &input), expected);
}

#[test]
fn word_outputs_preserve_known_and_masked_bits() {
    let args = "-s Words --event --stop 0 --a2d data:64 words.veryl";
    let bits = "1".repeat(64);
    let input = format!("{bits}\n0\n");
    assert_eq!(
        run_fixture(&format!("{args} --d2a word:64"), &input),
        format!("ZAMS_COSIM 0\nZAMS_COSIM 0 {bits}\n")
    );
    for (name, symbol) in [("unknown", "X"), ("floating", "Z")] {
        let output = run_fixture(&format!("{args} --d2a {name}:4"), &input);
        assert!(
            output.ends_with(&format!("1{}01\n", symbol.to_lowercase())),
            "{output}"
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
fn wide_veryl_keeps_planes_at_word_edges() {
    use zams_cosim_runner_core::{FrameV4, LogicVector, PortValue};
    let args = "-s Wide words.veryl";
    let (request, reply) = deliveries::handshake(args);
    let mut input = request.into_bytes();
    let mut expected = reply.into_bytes();
    let values = vec![PortValue::Logic(
        LogicVector::new(129, vec![1 << 63, 0, 1], vec![1 << 63, 1, 1]).unwrap(),
    )];
    FrameV4::Sense {
        tick: 0,
        values: values.clone(),
    }
    .write_line(&mut input)
    .unwrap();
    FrameV4::Drive { tick: 0, values }
        .write_line(&mut expected)
        .unwrap();
    assert_eq!(
        run(args, std::str::from_utf8(&input).unwrap()).as_bytes(),
        expected
    );
}

fn logic(width: u32, a: u64, b: u64) -> PortValue {
    use zams_cosim_runner_core::LogicVector;
    PortValue::Logic(LogicVector::new(width, vec![a], vec![b]).unwrap())
}

fn check_steps(args: &str, steps: &[(Vec<PortValue>, PortValue)]) {
    use zams_cosim_runner_core::FrameV4;
    for engine in ["interp", "auto"]
        .into_iter()
        .chain(JIT_SUPPORTED.then_some("jit"))
    {
        let args = format!("--engine {engine} {args}");
        let (request, reply) = deliveries::handshake(&args);
        let mut input = request.into_bytes();
        let mut expected = reply.into_bytes();
        for (tick, (sense, drive)) in steps.iter().enumerate() {
            let tick = tick as u64;
            FrameV4::Sense {
                tick,
                values: sense.clone(),
            }
            .write_line(&mut input)
            .unwrap();
            FrameV4::Drive {
                tick,
                values: vec![drive.clone()],
            }
            .write_line(&mut expected)
            .unwrap();
        }
        assert_eq!(
            run(&args, std::str::from_utf8(&input).unwrap()),
            String::from_utf8(expected).unwrap(),
            "{args}"
        );
    }
}

#[test]
fn sync_low_only_resets_on_a_clock_with_known_zero() {
    let step = |clk, a, b, q| (vec![logic(1, clk, 0), logic(1, a, b)], logic(4, q, 0));
    check_steps(
        "-s SyncLow edges.veryl",
        &[
            step(1, 0, 0, 0),
            step(0, 1, 1, 0),
            step(1, 1, 1, 1), // X
            step(0, 0, 1, 1),
            step(1, 0, 1, 2), // Z
            step(0, 0, 0, 2),
            step(1, 0, 0, 0),
        ],
    );
}

#[test]
fn signed_difference_extends_from_its_own_width() {
    for engine in ["interp", "auto"] {
        assert_eq!(
            run_fixture(
                &format!("--engine {engine} -s SignedDiff words.veryl"),
                "step n=14 k=4\nstep n=3 k=5\nstep n=5 k=3\n"
            ),
            "outputs q=250\noutputs q=254\noutputs q=2\n"
        );
    }
}

#[test]
fn signed_quotient_and_remainder_keep_their_own_fields() {
    for engine in ["interp", "auto"] {
        assert_eq!(
            run_fixture(
                &format!("--engine {engine} -s PackedDiv words.veryl"),
                "step s=226\nstep s=30\n"
            ),
            format!("outputs q={}\noutputs q={}\n", 0x4f95fe, 0x407502)
        );
    }
}

#[test]
fn unknown_condition_merges_only_disagreeing_bits() {
    let step = |a, b, q, mask| (vec![logic(1, a, b)], logic(4, q, mask));
    check_steps(
        "-s Merge words.veryl",
        &[
            step(0, 0, 6, 0),
            step(1, 1, 0b1110, 0b1100), // X
            step(1, 0, 10, 0),
            step(0, 1, 0b1110, 0b1100), // Z
        ],
    );
    // A Z/Z pair and a Z/X pair both become X.
    check_steps("-s MergeZ words.veryl", &[step(1, 1, 0b1110, 0b1110)]);
}

#[test]
fn nested_conditional_merges_computed_arms_only_when_ambiguous() {
    let step = |a, b, s, q, mask| {
        (
            vec![
                logic(1, a, b),
                logic(1, s, 0),
                logic(4, 9, 0),
                logic(4, 6, 0),
            ],
            logic(4, q, mask),
        )
    };
    check_steps(
        "-s NestedMerge words.veryl",
        &[
            step(1, 1, 1, 0b1110, 0b1100),
            step(1, 1, 0, 9, 0),
            step(1, 0, 1, 10, 0),
            step(0, 0, 1, 6, 0),
        ],
    );
}

#[test]
fn ff_mux_samples_computed_arms_on_the_current_edge() {
    let step = |clk, c, q| {
        (
            vec![logic(1, clk, 0), logic(1, c, 0), logic(4, 5, 0)],
            logic(4, q, 0),
        )
    };
    check_steps(
        "-s FfMux mux.veryl",
        &[
            step(1, 0, 6),
            step(0, 1, 6),
            step(1, 1, 7),
            step(0, 1, 7),
            step(1, 1, 8),
        ],
    );
}

#[test]
fn chained_instance_mux_inputs_settle_in_dependency_order() {
    let step = |c, q| (vec![logic(1, c, 0), logic(4, 3, 0)], logic(4, q, 0));
    check_steps("-s Chain mux.veryl", &[step(1, 7), step(0, 3)]);
}

#[test]
fn ambiguous_mux_merges_equal_z_bits_as_x_for_every_arm_form() {
    // Each pair is 1Z for a known selector and 1X for an ambiguous one.
    let z = logic(2, 0b10, 0b01);
    let step = |a, b, q| {
        (
            vec![logic(1, a, b), z.clone(), z.clone()],
            logic(8, q, 0x55),
        )
    };
    check_steps(
        "-s MergeForms mux.veryl",
        &[
            step(0, 0, 0xaa),
            step(1, 1, 0xff),
            step(1, 0, 0xaa),
            step(0, 1, 0xff),
        ],
    );
}

mod binary {
    use super::wire_stdio;

    use wire_stdio::{logic, register};
    use zams_cosim_runner_core::{CheckpointV4, Result};

    #[test]
    fn binary_batch_preserves_veryl_falling_edges_and_native_rollback() -> Result<()> {
        register(
            env!("CARGO_BIN_EXE_celox-cosim"),
            "-s Falling tests/hdl/edges.veryl",
            &["clk:1", "rst:1", "d:4", "valid:1"],
            "q:4",
            |tick, clk, d, q| CheckpointV4 {
                tick,
                sense: vec![
                    logic(1, 1 - clk, 0),
                    logic(1, 0, 0),
                    logic(4, d, 0),
                    logic(1, 1, 0),
                ],
                drive: vec![logic(4, q, 0)],
            },
        )
    }

    #[test]
    fn binary_veryl_boundary_carries_analog_words_and_observations() -> Result<()> {
        wire_stdio::boundary(
            env!("CARGO_BIN_EXE_celox-cosim"),
            "tests/hdl/boundary.veryl",
            "g_in,i_in",
            "copy_sample",
            "g_out,i_out",
        )
    }
}

#[path = "../../zams-cosim-runner-core/tests/support/wire_stdio.rs"]
mod wire_stdio;

#[test]
fn rejects_unpacked_ports_and_non_scalar_triggers_before_emitting_ports() {
    for (design, reason) in [
        ("Unpacked words.veryl", "unsupported port type on data"),
        ("WideClock edges.veryl", "expected scalar event input clk"),
        ("WideReset edges.veryl", "expected scalar event input rst"),
    ] {
        let out = invoke(&format!("--emit-ports -s {design}"), "");
        assert!(
            !out.status.success() && out.stdout.is_empty(),
            "{design}: {out:?}"
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{design}: {out:?}"
        );
    }
}

#[test]
fn bench_counts_and_resets_across_engines() {
    let step = |clk, rst, count| {
        (
            vec![logic(1, clk, 0), logic(1, rst, 0)],
            logic(16, count, 0),
        )
    };
    check_steps(
        "-s Bench bench.veryl",
        &[
            step(0, 1, 0),
            step(1, 0, 1),
            step(0, 0, 1),
            step(1, 0, 2),
            step(1, 1, 0),
        ],
    );
}

#[test]
fn masked_async_reset_only_wakes_sensitive_registers() {
    for (top, active) in [("SharedClock", 1), ("AliasedClock", 0)] {
        let step = |clk, reset, mask, p| (vec![logic(1, clk, 0), logic(1, reset, mask)], p);
        // p samples q only on a clock edge. An edge into X toggles q back
        // to zero without clocking p, even when p uses an alias of clk.
        check_steps(
            &format!("-s {top} --d2a p:1 edges.veryl"),
            &[
                step(0, active, 0, logic(1, 1, 1)),
                step(1, 1 - active, 0, logic(1, 0, 0)),
                step(0, 1 - active, 0, logic(1, 0, 0)),
                step(0, 1, 1, logic(1, 0, 0)),
                step(1, 1 - active, 0, logic(1, 0, 0)),
            ],
        );
    }
}
