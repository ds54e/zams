use std::fmt::Write as _;
use std::io::Write;
use std::process::{Command, Output, Stdio};
use zams_cosim_runner_core::PortValue;

#[path = "../../zams-cosim-runner-core/tests/support/deliveries.rs"]
mod deliveries;
fn invoke_fixture(args: &str, input: &str) -> Output {
    deliveries::execute(args, input)
}

fn invoke(args: &str, input: &str) -> Output {
    let mut runner = Command::new(env!("CARGO_BIN_EXE_veryl-cosim"))
        .current_dir("tests/rtl")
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
    let out = invoke_fixture(args, input);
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

fn reject(args: &str, input: &str, reason: &str) -> String {
    let result = invoke_fixture(args, input);
    let error = String::from_utf8(result.stderr).unwrap();
    assert!(
        !result.status.success() && error.contains(reason),
        "{args}: {error}"
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn protocol_and_interleaved_ports() {
    assert_eq!(run("--protocol", ""), "ZAMS_COSIM_RUNNER_V4\n");
    for args in [
        "--v2 --protocol",
        "--protocol-v2 --protocol",
        "--protocol-version 3 --protocol",
        "--protocol-version 1 --v2 --protocol",
    ] {
        let result = invoke(args, "");
        assert!(!result.status.success() && result.stdout.is_empty());
    }
    assert_eq!(
        run("--lang veryl --emit-ports --top Sar3 sar.veryl", ""),
        "module Sar3(input [0:0] clk, input [0:0] rst, input [0:0] cmp, output [2:0] dac, input [0:0] start, output [0:0] done, output [2:0] code); endmodule\n"
    );
    reject("--lang sv -s Sar3 sar.veryl", "", "requires --lang veryl");
    reject(
        "--lang mixed -s Sar3 --sv-source child.sv sar.veryl",
        "",
        "requires --lang veryl",
    );
    reject("--lang veryl -s Sar3", "", "expected one");
    reject("--emit-ports -s Missing sar.veryl", "", "missing Veryl top");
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
fn inline_sv_is_rejected_before_port_inference() {
    let stdout = reject(
        "--emit-ports -s Inline ../../../../tests/fixtures/issues/1851/inline.veryl",
        "",
        "inline.veryl:4: unsupported Veryl embed (inline) sv",
    );
    assert!(stdout.is_empty());
}

#[test]
fn function_arguments_stay_out_of_module_ports() {
    for top in ["LocalFunction", "PackageFunction"] {
        let args = format!("-s {top} functions.veryl");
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

#[test]
fn unsupported_ports_are_rejected_before_emitting_a_declaration() {
    assert_eq!(
        reject(
            "--emit-ports -s Unpacked words.veryl",
            "",
            "packed bit-vector"
        ),
        ""
    );
}

#[test]
fn clock_and_reset_triggers_must_be_scalar() {
    for (top, port) in [("WideClock", "clk"), ("WideReset", "rst")] {
        assert_eq!(
            reject(
                &format!("--emit-ports -s {top} edges.veryl"),
                "",
                &format!("trigger port {port} must be scalar"),
            ),
            ""
        );
    }
}

#[test]
fn only_top_level_inputs_can_trigger_events() {
    // ScheduledClock has a derived schedule without an event handler.
    // OutputClock has an event keyed by an output with no derived schedule.
    for top in [
        "GatedClock",
        "ScheduledClock",
        "OutputClock",
        "InternalReset",
    ] {
        for (mode, reason) in [
            (
                "--emit-ports",
                "unsupported internal/derived clock or reset domain",
            ),
            ("--event --stop 0", "--digital-backend celox"),
        ] {
            assert_eq!(
                reject(&format!("{mode} -s {top} edges.veryl"), "", reason),
                ""
            );
        }
    }
}

#[test]
fn sar_trials_and_adc_report_all_three_bit_codes() {
    let args = "--event --stop 7 -s Sar3 --a2d clk:1 --a2d rst:1 --a2d cmp:1 --a2d start:1 --d2a dac:3 --adc done code sar.veryl";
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
        assert_eq!(run_fixture(args, &input), expected);
    }
}

#[test]
fn split_reports_before_immediate_and_committed_levels() {
    let args = "-s Split --event --stop 1 --split --a2d clk:1 --a2d rst:1 --a2d d:1 --d2a q:1 --d2a direct:1 words.veryl";
    assert_eq!(
        run_fixture(args, "010\n1\n101\n1\n"),
        "ZAMS_COSIM 0\nZAMS_COSIM 0 00 x0 00\nZAMS_COSIM 1\nZAMS_COSIM 1 11 00 10\n"
    );
}

const DIVIDER: &str = "-s PllDivider --stdio divider.veryl";

#[test]
fn pll_divider_counts_edges_and_resets_with_clock_stopped() {
    // rst_n is already low at the first delivery. A held high clock
    // must not increment the counter, even when reset is released.
    let commands = format!(
        "step\nstep rst_n=1 osc=1\nstep\n{}step rst_n=0\nstep rst_n=1\n",
        "step osc=0\nstep osc=1\n".repeat(5)
    );
    let expected: String = [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0]
        .iter()
        .map(|v| format!("outputs feedback={v}\n"))
        .collect();
    assert_eq!(run_fixture(DIVIDER, &commands), expected);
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
fn only_sampled_words_must_be_two_state() {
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
    assert_eq!(
        reject(DIVIDER, "outputs\n", "X on two-state output feedback"),
        ""
    );
}

#[test]
fn project_manifest_and_directory_apply_clock_and_reset_defaults() {
    for source in ["Veryl.toml", "."] {
        assert_eq!(
            run_fixture(
                &format!("-s ProjectDefaults {source}"),
                "step rst=1\nstep rst=0 clk=1\nstep clk=0\n"
            ),
            "outputs q=1\noutputs q=1\noutputs q=0\n"
        );
    }
}

#[test]
fn checkpoint_replays_hidden_count_and_edge_history_across_processes() {
    let prefix = "step\nstep rst_n=1 osc=1\nsave_state\n";
    let saved = run_fixture(DIVIDER, prefix);
    let image = saved
        .lines()
        .last()
        .unwrap()
        .strip_prefix("state ")
        .unwrap();
    let suffix = "step osc=1\nstep osc=0\nstep osc=1\nsave_state\n";
    let cold = run_fixture(DIVIDER, &format!("{prefix}{suffix}"));
    let tail = cold.strip_prefix(&saved).unwrap();
    assert!(tail.starts_with("outputs feedback=0\noutputs feedback=0\noutputs feedback=1\n"));
    let restore = format!("restore_state {image}\n{suffix}");
    assert_eq!(
        run_fixture(DIVIDER, &restore.repeat(2)),
        format!("outputs feedback=0\n{tail}").repeat(2)
    );
    // Same top and ports, different source set and project configuration.
    reject(
        "-s PllDivider Veryl.toml",
        &restore,
        "incompatible checkpoint",
    );
}

const JIT_SUPPORTED: bool = cfg!(all(
    target_arch = "x86_64",
    any(target_os = "linux", target_os = "windows")
));

#[test]
fn event_stdout_matches_across_engines() {
    let args = "-s Bench --event --stop 4 --a2d clk:1 --a2d rst:1 --d2a count:16 bench.veryl";
    let input = "10\n1\n01\n2\n00\n3\n01\n4\n10\n4\n";
    let interp = run_fixture(&format!("--engine interp {args}"), input);
    assert!(interp.contains("ZAMS_COSIM 3 0000000000000010\n"));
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
fn checkpoint_saved_under_one_engine_restores_under_the_other() {
    let other = if JIT_SUPPORTED { "jit" } else { "auto" };
    let prefix = "step\nstep rst_n=1 osc=1\n";
    let suffix = "step osc=1\nstep osc=0\nstep osc=1\nsave_state\n";
    for (from, to) in [("interp", other), (other, "interp")] {
        let source = format!("--engine {from} {DIVIDER}");
        let saved = run_fixture(&source, &format!("{prefix}save_state\n"));
        let image = saved.split_once("state ").unwrap().1;
        let restored = run_fixture(
            &format!("--engine {to} {DIVIDER}"),
            &format!("restore_state {image}{suffix}"),
        );
        assert!(restored.contains("outputs feedback=1\nstate "));
        assert_eq!(
            run_fixture(&source, &format!("{prefix}{suffix}")),
            format!("outputs feedback=0\n{restored}")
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
            "veryl",
            env!("CARGO_BIN_EXE_veryl-cosim"),
            "tests/rtl/bench.veryl",
        );
    }
}

fn assert_masked_reset_stops(args: &str, samples: &[(u64, u64, u64)], reason: &str) {
    use zams_cosim_runner_core::{FrameV4, LogicVector, PortValue};
    let bit = |a, b| PortValue::Logic(LogicVector::new(1, vec![a], vec![b]).unwrap());
    let mut input = deliveries::handshake(args).0.into_bytes();
    for (tick, &(clk, reset, mask)) in samples.iter().enumerate() {
        FrameV4::Sense {
            tick: tick as u64,
            values: vec![bit(clk, 0), bit(reset, mask)],
        }
        .write_line(&mut input)
        .unwrap();
    }
    let output = invoke(args, std::str::from_utf8(&input).unwrap());
    assert!(!output.status.success());
    let error = String::from_utf8(output.stderr).unwrap();
    assert!(
        error.contains(&format!(
            "unsupported X/Z edge on asynchronous reset {reason}"
        )),
        "{error}"
    );
    // Capabilities and one Drive for every sample except the last.
    assert_eq!(
        String::from_utf8(output.stdout).unwrap().lines().count(),
        samples.len() + 1
    );
}

#[test]
fn shared_clock_stops_before_drive_only_on_a_masked_assertion() {
    // A falling edge into X on active-high rst does not wake the block.
    // The rising edge into Z must stop before emitting a fourth Drive.
    assert_masked_reset_stops(
        "-s SharedClock edges.veryl",
        &[(0, 1, 0), (0, 1, 1), (0, 0, 0), (0, 0, 1)],
        "rst: clock clk",
    );
}

#[test]
fn aliased_clock_stops_before_drive_on_unknown_reset_assertion() {
    // After a real clock edge q = 1 and p = 0. With clk held low, rst_n
    // falling from 1 to X must never clock p through the alias g.
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        assert_masked_reset_stops(
            &format!("--engine {engine} -s AliasedClock edges.veryl"),
            &[(0, 0, 0), (1, 1, 0), (0, 1, 0), (0, 1, 1)],
            "rst_n: clock g",
        );
    }
}

#[test]
fn typed_stream_preserves_masks_and_binary64_carriers() {
    use zams_cosim_runner_core::{FrameV4, LogicVector, NortonNet, PortValue};
    let mut input = Vec::new();
    let mut output = Vec::new();
    for (tick, mask) in [(0, 0x3c), (17, 0)] {
        let values = vec![
            PortValue::Logic(LogicVector::new(8, vec![0x96], vec![mask]).unwrap()),
            PortValue::Real(-0.0),
            PortValue::Norton(NortonNet {
                up: 0.,
                down: 0.,
                cap: 0.,
                g_eq: f64::from_bits(1),
                i_eq: -1.75,
            }),
        ];
        FrameV4::Sense {
            tick,
            values: values.clone(),
        }
        .write_line(&mut input)
        .unwrap();
        FrameV4::Drive { tick, values }
            .write_line(&mut output)
            .unwrap();
    }
    for mode in ["", "--stdio"] {
        let args = format!("{mode} -s Boundary boundary.veryl --a2d data:8 --a2d sample:real --a2d g,i:norton_net --d2a mirror:8 --d2a echo:real --d2a go,io:norton_net");
        assert_eq!(
            run(
                &args,
                &(deliveries::handshake(&args).0 + std::str::from_utf8(&input).unwrap())
            ),
            deliveries::handshake(&args).1 + std::str::from_utf8(&output).unwrap()
        );
    }
}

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
