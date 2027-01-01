use super::{deliveries::handshake, invoke, run, JIT_SUPPORTED};
use std::io::BufReader;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use zams_cosim_runner_core::{
    layout, BridgeV4, FrameV4, LogicVector, NortonNet, Observation, PortValue,
    ProtocolCapabilities as Caps, Resolution, Result,
};

const OFFER: Caps = Caps {
    observe: false,
    snapshot: false,
    checkpoint: false,
    multi_island: false,
    ..Caps::FULL
};
const FOUR: Caps = Caps {
    four_state: true,
    ..Caps::TWO_STATE_ONLY
};
const BOUNDARY: &str = "-s Boundary --a2d data:8 --a2d sample:real --a2d g_in,i_in:norton_net \
    --d2a mirror:8 --d2a copy_sample:real --d2a g_out,i_out:norton_net";

fn logic(width: u32, a: u64, b: u64) -> PortValue {
    PortValue::Logic(LogicVector::new(width, vec![a], vec![b]).unwrap())
}

fn line(frame: FrameV4) -> String {
    let mut bytes = vec![];
    frame.write_line(&mut bytes).unwrap();
    String::from_utf8(bytes).unwrap()
}

// Compare every output byte (including the handshake) with the core codec
// for the expected HDL results, independently of the execution engine.
fn exchange(args: &str, caps: Caps, steps: Vec<(u64, Vec<PortValue>, Vec<PortValue>)>) {
    OFFER.negotiate(caps).unwrap();
    let (mut input, mut expected) = handshake(args);
    for (tick, sense, drive) in steps {
        input += &line(FrameV4::Sense {
            tick,
            values: sense,
        });
        expected += &line(FrameV4::Drive {
            tick,
            values: drive,
        });
    }
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let cmd = format!("--engine {engine} {args}");
        assert_eq!(run(&cmd, &input), expected, "{cmd}");
    }
}

#[test]
fn celox_time_tracks_exchange_ticks_for_pulse_width_checks() {
    let args = "-s PulseWidth --quantum-fs 100 pulse_width.sv";
    let (mut input, mut expected) = handshake(args);
    for (tick, level, q) in [(0, 0, 0), (110, 1, 1), (310, 0, 1), (510, 1, 5)] {
        input += &line(FrameV4::Sense {
            tick,
            values: vec![logic(1, level, 0)],
        });
        expected += &line(FrameV4::Drive {
            tick,
            values: vec![logic(4, q, 0)],
        });
    }
    let short = line(FrameV4::Sense {
        tick: 550,
        values: vec![logic(1, 0, 0)],
    });
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let cmd = format!("--engine {engine} {args}");
        assert_eq!(run(&cmd, &input), expected);
        let out = invoke(&cmd, &format!("{input}{short}"));
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("pulse too short"));
    }
}

#[test]
fn probes_select_the_protocol_without_loading_hdl() {
    assert_eq!(run("--protocol", ""), "ZAMS_COSIM_RUNNER_V4\n");
    for args in [
        "--v2 --protocol",
        "--protocol-v2 --protocol",
        "--protocol-version 3 --protocol",
        "--protocol-version",
        "--protocol-version 1 --v2 --protocol",
    ] {
        let output = invoke(args, "");
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
    }
}

#[test]
fn live_host_negotiates_before_sending_and_reads_each_drive_before_eof() -> Result<()> {
    live_masked(false, "07")
}

#[test]
fn live_host_explicitly_requests_multi_island() -> Result<()> {
    live_masked(true, "17")
}

type Host = BridgeV4<BufReader<ChildStdout>, ChildStdin>;

fn connect(args: &str, offer: &str) -> Result<(Child, Host)> {
    let mut child = Command::new(env!("CARGO_BIN_EXE_celox-cosim"))
        .arg("--stdio")
        .args(args.split_ascii_whitespace())
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()?;
    let host = BridgeV4::connect(
        BufReader::new(child.stdout.take().unwrap()),
        child.stdin.take().unwrap(),
        offer,
    )?;
    Ok((child, host))
}

fn observe(engine: &str, lang: &str, paths: &[&str]) -> Result<(Child, Host)> {
    let mut args = format!("--engine {engine} -s Observe tests/hdl/observe.{lang}");
    for path in paths {
        args.push_str(&format!(" --observe {path}"));
    }
    let paths = paths.iter().map(|&p| p.to_owned()).collect::<Vec<_>>();
    let ports = layout::offer(1000, false, &["a:2".into()], &["y:2".into()]);
    connect(&args, &layout::extensions(ports, &paths, false))
}

#[test]
fn observe_rejects_instance_arrays_at_any_depth() -> Result<()> {
    let ambiguous = Resolution {
        status: 2,
        kind: b'L',
        width: 0,
    };
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        for (lang, paths) in [
            (
                "sv",
                &[
                    "pair.tap",
                    "offset.tap",
                    "singleton.tap",
                    "branch.pair.tap",
                    "branches.single_probe.tap",
                    "branches.pair.tap",
                ][..],
            ),
            ("veryl", &["pair.tap", "singleton.tap"][..]),
        ] {
            let (mut child, mut host) = observe(engine, lang, paths)?;
            assert_eq!(
                host.receive()?,
                Some(FrameV4::Resolve(vec![ambiguous.clone(); paths.len()])),
                "{engine} {lang}"
            );
            assert_eq!(host.receive()?, None);
            assert!(child.wait()?.success());
        }
    }
    Ok(())
}

#[test]
fn observe_distinguishes_missing_paths_and_unpacked_variables() -> Result<()> {
    let (mut child, mut host) = observe("interp", "sv", &["missing.pair.tap", "branch.memory"])?;
    let Some(FrameV4::Resolve(items)) = host.receive()? else {
        panic!("missing resolutions");
    };
    assert_eq!(items.iter().map(|r| r.status).collect::<Vec<_>>(), [1, 3]);
    drop(host);
    assert!(child.wait()?.success());
    Ok(())
}

#[test]
fn observe_reads_scalar_hierarchy_beside_instance_arrays() -> Result<()> {
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let (mut child, mut host) = observe(engine, "sv", &["branch.single_probe.tap"])?;
        assert_eq!(
            host.receive()?,
            Some(FrameV4::Resolve(vec![Resolution {
                status: 0,
                kind: b'L',
                width: 1
            }]))
        );
        for (tick, a) in [(0, 1), (1, 2)] {
            let values = vec![logic(2, a, 0)];
            host.send(&FrameV4::Sense {
                tick,
                values: values.clone(),
            })?;
            assert_eq!(
                host.receive()?,
                Some(FrameV4::ObservedDrive {
                    tick,
                    values,
                    overflow: false,
                    records: vec![Observation {
                        fs: tick * 1000,
                        idx: 0,
                        value: logic(1, a >> 1, 0)
                    }],
                })
            );
        }
        drop(host);
        assert!(child.wait()?.success());
    }
    Ok(())
}

fn live_masked(multi_island: bool, mask: &str) -> Result<()> {
    let extra = if multi_island { "--multi-island" } else { "" };
    let (mut child, mut host) = connect(
        &format!("-s Masked tests/hdl/masked.sv {extra}"),
        &format!("ZAMS_COSIM_RUNNER_V4 {mask} 1000 0 select_z:I:L:1:0000000000000000 bus:O:L:8:0000000000000000"),
    )?;
    assert_eq!(
        host.capabilities(),
        Caps {
            multi_island,
            ..OFFER
        }
    );
    for (tick, select, a) in [(3, 0, 0xb5), (u64::MAX, 1, 0xa5)] {
        host.send(&FrameV4::Sense {
            tick,
            values: vec![logic(1, select, 0)],
        })?;
        assert_eq!(
            host.receive()?,
            Some(FrameV4::Drive {
                tick,
                values: vec![logic(8, a, 0x10)]
            })
        );
    }
    drop(host);
    assert!(child.wait()?.success());
    Ok(())
}

#[test]
fn four_state_real_and_norton_round_trip_on_both_frontends() {
    for source in ["boundary.sv", "boundary.veryl", "packed_boundary.veryl"] {
        let mut steps = Vec::new();
        for (tick, data, sample, g_eq, i_eq) in [
            (0, logic(8, 0x96, 0x3c), -0.0, f64::from_bits(1), -0.0),
            (17, logic(8, 0, 0xff), f64::from_bits(1), -0.0, 0.0),
            (33, logic(8, 0xff, 0xff), -f64::MAX, 0.0, -1.75),
            (
                72,
                logic(8, 0x96, 0),
                f64::from_bits(1.0f64.to_bits() + 1),
                0.25,
                1e-13,
            ),
        ] {
            let values = vec![
                data,
                PortValue::Real(sample),
                PortValue::Norton(NortonNet {
                    up: 0.,
                    down: 0.,
                    cap: 0.,
                    g_eq,
                    i_eq,
                }),
            ];
            steps.push((tick, values.clone(), values));
        }
        exchange(&format!("{BOUNDARY} {source}"), OFFER, steps);
    }
}

#[test]
fn real_ports_are_inferred_from_sv_metadata() {
    let values = vec![
        logic(8, 52, 0),
        PortValue::Real(-0.0),
        PortValue::Real(2.25),
        PortValue::Real(-1.25),
    ];
    exchange(
        "-s Boundary boundary.sv",
        Caps {
            real_ports: true,
            ..Caps::TWO_STATE_ONLY
        },
        vec![(0, values.clone(), values)],
    );
    assert!(!invoke("--protocol-version 1 -s Boundary boundary.sv", "")
        .status
        .success());
}

#[test]
fn wide_planes_survive_the_hdl_and_return_to_known_zero() {
    let wide = PortValue::Logic(
        LogicVector::new(65, vec![0x8123_4567_89ab_cdef, 0], vec![0x4321, 1]).unwrap(),
    );
    let zero = PortValue::Logic(LogicVector::new(65, vec![0, 0], vec![0, 0]).unwrap());
    exchange(
        "-s TooWide ports.sv",
        FOUR,
        vec![
            (4, vec![wide.clone()], vec![wide]),
            (9, vec![zero.clone()], vec![zero]),
        ],
    );
}

#[test]
fn clocked_mask_capture_and_held_clock_use_real_hdl_state() {
    for lang in ["sv", "veryl"] {
        let first = logic(8, 0x95, 0x36);
        let next = logic(8, 0xc2, 0x82);
        exchange(
            &format!("-s Register boundary.{lang} --a2d data:8 --a2d clk:1"),
            FOUR,
            vec![
                (0, vec![first.clone(), logic(1, 1, 0)], vec![first.clone()]),
                (1, vec![next.clone(), logic(1, 1, 0)], vec![first.clone()]),
                (2, vec![next.clone(), logic(1, 0, 0)], vec![first]),
                // 0 -> X and Z -> 1 rise. Neither X -> Z nor Z -> Z fires.
                (3, vec![next.clone(), logic(1, 1, 1)], vec![next.clone()]),
                (4, vec![logic(8, 3, 0), logic(1, 0, 1)], vec![next.clone()]),
                (5, vec![logic(8, 4, 0), logic(1, 0, 1)], vec![next]),
                (
                    6,
                    vec![logic(8, 5, 0), logic(1, 1, 0)],
                    vec![logic(8, 5, 0)],
                ),
            ],
        );
    }
}

#[test]
fn both_edges_of_one_top_level_clock_fire_independently() {
    let step = |tick, clk, rise, fall| {
        (
            tick,
            vec![logic(1, clk, 0)],
            vec![logic(1, rise, 0), logic(1, fall, 0)],
        )
    };
    exchange(
        "-s DualEdge dual_edge.sv",
        Caps::TWO_STATE_ONLY,
        vec![
            step(0, 1, 1, 0),
            step(1, 1, 1, 0),
            step(2, 0, 1, 1),
            step(3, 0, 1, 1),
            step(4, 1, 0, 1),
            step(5, 0, 0, 0),
        ],
    );
}

#[test]
fn native_snapshot_restores_four_state_register_and_held_clock() -> Result<()> {
    let offer = "ZAMS_COSIM_RUNNER_V4 47 1000 0 clk:I:L:1:0000000000000000 \
                 data:I:L:8:0000000000000000 q:O:L:8:0000000000000000";
    let first = || logic(8, 0x95, 0x36);
    let next = || logic(8, 0xc2, 0x82);
    let step = |host: &mut Host, tick, clk, data, q| -> Result<()> {
        host.send(&FrameV4::Sense {
            tick,
            values: vec![logic(1, clk, 0), data],
        })?;
        assert_eq!(
            host.receive()?,
            Some(FrameV4::Drive {
                tick,
                values: vec![q]
            })
        );
        Ok(())
    };
    for engine in ["interp", if JIT_SUPPORTED { "jit" } else { "auto" }] {
        let args = format!("--snapshot --engine {engine} -s Register tests/hdl/boundary.sv");
        let (mut child, mut host) = connect(&args, offer)?;
        step(&mut host, 1, 1, first(), first())?;
        // Change D without an edge so the last Sense alone cannot recover Q.
        step(&mut host, 2, 1, next(), first())?;
        host.send(&FrameV4::Save(2))?;
        let Some(FrameV4::Saved(state)) = host.receive()? else {
            panic!("missing native snapshot");
        };
        assert_eq!((state.tick, state.kind), (2, 1));
        drop(host);
        assert!(child.wait()?.success());

        let (mut child, mut host) = connect(&args, offer)?;
        host.send(&FrameV4::Restore(state))?;
        assert_eq!(
            host.receive()?,
            Some(FrameV4::Restored { tick: 2, status: 0 })
        );
        step(&mut host, 3, 1, next(), first())?;
        step(&mut host, 4, 0, next(), first())?;
        step(&mut host, 5, 1, next(), next())?;
        drop(host);
        assert!(child.wait()?.success());
    }
    Ok(())
}

#[test]
fn masked_clear_samples_both_domains_once_even_with_a_coincident_clock() {
    let step = |tick, fast, clear, count, sampled| {
        (
            tick,
            vec![logic(1, fast, 0), logic(1, 0, 0), clear],
            vec![logic(4, count, 0), logic(4, sampled, 0)],
        )
    };
    exchange(
        "-s Clocks clocks.sv",
        FOUR,
        vec![
            step(0, 0, logic(1, 1, 0), 0, 15),
            step(1, 0, logic(1, 0, 0), 0, 15),
            // The slow clock stays stopped. Its block samples the old count.
            step(2, 0, logic(1, 1, 1), 1, 0),
            step(3, 0, logic(1, 0, 1), 1, 0),
            step(4, 0, logic(1, 0, 0), 1, 0),
            step(5, 1, logic(1, 0, 1), 2, 1),
        ],
    );
}

#[test]
fn mixed_hierarchy_and_async_reset_use_the_same_loop() {
    let steps = [(0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1), (1, 0, 0)]
        .into_iter()
        .enumerate()
        .map(|(tick, (clk, rst_n, q))| {
            (
                tick as u64,
                vec![logic(1, clk, 0), logic(1, rst_n, 0)],
                vec![logic(1, q, 0)],
            )
        })
        .collect();
    exchange("--lang mixed -s Outer -f hierarchy.f --define INVERT=0 hierarchy.veryl pll/rtl/divider.veryl", Caps::TWO_STATE_ONLY, steps);
}

#[test]
fn invalid_sessions_stop_before_a_drive() {
    let sense = |values| line(FrameV4::Sense { tick: 0, values });
    let word = "-s Word ports.sv";
    let require = handshake(word).0;
    for (args, input, diagnostic) in [
        (word, sense(vec![]), "digest"),
        (word, "ZAMS_COSIM_RUNNER_V4 520f\n".to_owned(), "digest"),
        (
            word,
            require.clone() + "ZAMS_COSIM_RUNNER_V4 5201\n",
            "unknown V4 frame tag",
        ),
        (
            word,
            require.clone() + &sense(vec![logic(63, 0, 0)]),
            "width mismatch",
        ),
        (
            word,
            require.clone() + &sense(vec![]),
            "expected 1 V4 inputs",
        ),
        (
            word,
            require.clone() + &sense(vec![PortValue::Real(-0.0)]),
            "type",
        ),
        (
            word,
            require.clone()
                + &line(FrameV4::Drive {
                    tick: 7,
                    values: vec![],
                }),
            "expected V4 Sense",
        ),
        (
            "-s Register boundary.sv",
            handshake("-s Register boundary.sv").0 + &sense(vec![logic(2, 1, 1), logic(8, 0, 0)]),
            "width mismatch",
        ),
    ] {
        let output = invoke(args, &input);
        assert!(!output.status.success(), "{output:?}");
        assert!(String::from_utf8_lossy(&output.stdout).lines().count() <= 2);
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(diagnostic),
            "{output:?}"
        );
    }
}

#[test]
fn norton_only_negotiation_distinguishes_conductance_and_current() {
    let args = "-s Driver boundary.sv --a2d g_in,i_in:norton_net --d2a g_out,i_out:norton_net";
    let caps = Caps {
        norton_net: true,
        ..Caps::TWO_STATE_ONLY
    };
    let pair = |g_eq, i_eq| {
        vec![PortValue::Norton(NortonNet {
            up: 0.,
            down: 0.,
            cap: 0.,
            g_eq,
            i_eq,
        })]
    };
    exchange(args, caps, vec![(0, pair(0.75, -0.125), pair(0.25, -0.25))]);

    // G_out goes negative. Validate the entire drive before writing any of it.
    let bad = handshake(args).0
        + &line(FrameV4::Sense {
            tick: 1,
            values: pair(0.25, 0.0),
        });
    for (input, diagnostic) in [
        (bad, "g_eq >= 0"),
        ("ZAMS_COSIM_RUNNER_V4 5201\n".to_owned(), "digest"),
    ] {
        let output = invoke(args, &input);
        assert!(!output.status.success(), "{output:?}");
        assert!(String::from_utf8_lossy(&output.stdout).lines().count() <= 2);
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(diagnostic),
            "{output:?}"
        );
    }
}

#[test]
fn a_repeated_tick_does_not_commit_or_emit_a_second_drive() {
    let values = vec![logic(64, 123, 0)];
    let sense = line(FrameV4::Sense {
        tick: 10,
        values: values.clone(),
    });
    let (request, reply) = handshake("-s Word ports.sv");
    let input = request + &sense + &sense;
    let output = invoke("-s Word ports.sv", &input);
    assert!(!output.status.success());
    let expected = reply + &line(FrameV4::Drive { tick: 10, values });
    assert_eq!(output.stdout, expected.as_bytes());
    assert!(String::from_utf8_lossy(&output.stderr).contains("non-advancing"));
}

#[test]
fn input_only_bindings_emit_empty_v2_drive() {
    let (request, reply) = handshake("-s Word --a2d a:64 --no-d2a ports.sv");
    let input = request
        + &line(FrameV4::Sense {
            tick: 10,
            values: vec![logic(64, 1, 0)],
        })
        + &line(FrameV4::Sense {
            tick: 20,
            values: vec![logic(64, 2, 0)],
        });
    let output = invoke("-s Word --a2d a:64 --no-d2a ports.sv", &input);
    assert!(output.status.success(), "{output:?}");
    let expected = reply
        + &line(FrameV4::Drive {
            tick: 10,
            values: vec![],
        })
        + &line(FrameV4::Drive {
            tick: 20,
            values: vec![],
        });
    assert_eq!(output.stdout, expected.as_bytes());

    let conflict = invoke("-s Word --a2d a:64 --no-d2a --d2a y:64 ports.sv", &input);
    assert!(!conflict.status.success());
    assert!(String::from_utf8_lossy(&conflict.stderr).contains("conflicting --no-d2a"));

    let input_conflict = invoke("-s Word --no-a2d --a2d a:64 --d2a y:64 ports.sv", &input);
    assert!(!input_conflict.status.success());
    assert!(String::from_utf8_lossy(&input_conflict.stderr).contains("conflicting --no-a2d"));
}

#[test]
fn discovery_preserves_wide_and_real_port_types() {
    assert_eq!(
        run("--emit-ports --lang sv -s TooWide ports.sv", ""),
        "module TooWide(input [64:0] a, output [64:0] y); endmodule\n"
    );
    assert_eq!(
        run("--emit-ports --lang sv -s Boundary boundary.sv", ""),
        "module Boundary(input [7:0] data, output [7:0] mirror, input real sample, output real copy_sample, input real g_in, input real i_in, output real g_out, output real i_out); endmodule\n"
    );
}

#[test]
fn split_captures_preserve_four_state_logic_across_input_delivery() {
    let x = logic(8, 0xb5, 0x10);
    let z = logic(8, 0xa5, 0x10);
    // Initial X select merges the X and Z branches into X.
    exchange(
        "-s Masked --split masked.sv",
        FOUR,
        vec![
            (
                0,
                vec![logic(1, 0, 0)],
                vec![x.clone(), x.clone(), x.clone()],
            ),
            (1, vec![logic(1, 1, 0)], vec![z.clone(), x, z]),
        ],
    );
}

#[test]
fn issue_1929_unknown_real_condition_zeroes_the_whole_expression() {
    use PortValue::Real;
    let mut steps = Vec::new();
    for (tick, value, mask, truth) in [
        (0, 0, 1, None),
        (1, 1, 1, None),
        (2, 0, 0, Some(false)),
        (3, 1, 0, Some(true)),
        (4, 2, 1, Some(true)),
    ] {
        let inputs = vec![logic(2, value, mask), Real(0.9), Real(0.8)];
        let mut outputs = match truth {
            None => vec![Real(0.), Real(2.), Real(0.6), Real(0.8), logic(4, 14, 6)],
            Some(true) => vec![Real(0.9), Real(3.), Real(0.6), Real(0.9), logic(4, 12, 0)],
            Some(false) => vec![Real(0.8), Real(0.5), Real(0.6), Real(0.8), logic(4, 10, 0)],
        };
        outputs.push(logic(2, value >> 1, 0));
        steps.push((tick, inputs, outputs));
    }
    // Distinct signals with equal values also retain their common value.
    steps.push((
        5,
        vec![logic(2, 1, 1), Real(0.7), Real(0.7)],
        vec![
            Real(0.7),
            Real(2.),
            Real(0.6),
            Real(0.7),
            logic(4, 14, 6),
            logic(2, 0, 0),
        ],
    ));
    steps.push((
        6,
        vec![logic(2, 2, 0), Real(0.7), Real(0.8)],
        vec![
            Real(0.7),
            Real(3.),
            Real(0.6),
            Real(0.7),
            logic(4, 12, 0),
            logic(2, 2, 0),
        ],
    ));
    exchange("-s RealMux boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_nested_real_muxes_compare_guarded_values() {
    use PortValue::Real;
    let mut steps = Vec::new();
    for (tick, value, mask, cm, chain) in [
        (0, 3, 3, 0.75, 0.0), // xx
        (1, 1, 0, 0.75, 0.75),
        (2, 2, 0, 0.25, 0.75),
        (3, 3, 0, 1.25, 0.75),
        (4, 3, 1, 0.75, 0.75), // 1x
        (5, 3, 2, 0.0, 0.75),  // x1
    ] {
        steps.push((
            tick,
            vec![logic(2, value, mask), Real(0.75), Real(0.5)],
            vec![Real(cm), Real(chain)],
        ));
    }
    exchange("-s NestedRealMux boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_imported_fields_type_parameters_and_enum_defaults() {
    use PortValue::Real;
    let mut steps = Vec::new();
    for (tick, value, mask, voltage, mode) in
        [(0, 1, 1, 0., 1), (1, 0, 0, 0.8, 1), (2, 1, 0, 0.9, 0)]
    {
        steps.push((
            tick,
            vec![logic(1, value, mask), Real(0.9), Real(0.8)],
            vec![Real(voltage), Real(voltage), logic(1, mode, mask)],
        ));
    }
    exchange("-s RealTypes boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_enum_specialization_and_cast_defaults_preserve_enum_type() {
    let mut steps = Vec::new();
    for (tick, value, mask) in [(0, 1, 1), (1, 0, 0), (2, 1, 0)] {
        let bit = logic(1, value, mask);
        steps.push((tick, vec![bit.clone()], vec![bit.clone(), bit]));
    }
    exchange("-s EnumTypes boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_instance_overrides_and_dimensions_remain_constant() {
    use PortValue::Real;
    exchange(
        "-s MuxConstants boundary.sv",
        OFFER,
        vec![
            (0, vec![logic(1, 1, 1), Real(0.75)], vec![Real(0.)]),
            (1, vec![logic(1, 0, 0), Real(0.75)], vec![Real(0.75)]),
            (2, vec![logic(1, 1, 0), Real(0.75)], vec![Real(1.5)]),
        ],
    );
}

#[test]
fn issue_1929_selector_advances_once_per_rising_edge() {
    use PortValue::Real;
    let mut steps = Vec::new();
    for (tick, clk, rst, count, y) in [
        (0, 1, 1, 0, 0.0),
        (1, 0, 0, 0, 0.0),
        (2, 1, 0, 1, 0.5),
        (3, 0, 0, 1, 0.5),
        (4, 1, 0, 2, -0.5),
    ] {
        steps.push((
            tick,
            vec![logic(1, clk, 0), logic(1, rst, 0)],
            vec![logic(4, count, 0), Real(y)],
        ));
    }
    exchange("-s MuxAdvance boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_digital_bus_preserves_precision_unknowns_and_high_impedance() {
    use PortValue::Real;
    let wide = logic(64, 0x0020_0000_0000_0001, 0);
    let unknown = logic(64, 0x81, 0x80);
    let released = logic(64, 0, u64::MAX);
    let mut steps = Vec::new();
    for (tick, sel, y, pad) in [
        (0, 1, wide.clone(), released),
        (1, 0, unknown.clone(), wide.clone()),
    ] {
        let inputs = vec![
            logic(1, sel, 0),
            logic(1, tick, 0),
            wide.clone(),
            unknown.clone(),
            Real(0.5),
            Real(1.),
        ];
        steps.push((tick, inputs, vec![y, pad, Real(0.75)]));
    }
    exchange("-s Bus boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_same_field_name_selects_real_or_bitwise_merge_by_receiver() {
    use PortValue::Real;
    let high = 0x0020_0000_0000_0000;
    let mut steps = Vec::new();
    for (tick, sel, mask, voltage) in [(0, 1, 1, 0.), (1, 1, 0, 0.75), (2, 0, 0, 0.5)] {
        let inputs = vec![
            logic(1, sel, mask),
            Real(0.75),
            Real(0.5),
            logic(64, high | 1, 0),
            logic(64, high, 0),
        ];
        steps.push((
            tick,
            inputs,
            vec![Real(voltage), logic(64, high | sel, mask)],
        ));
    }
    exchange("-s StructBus boundary.sv", OFFER, steps);
}

#[test]
fn issue_1929_parameter_arithmetic_keeps_the_assignment_width() {
    exchange(
        "-s AddSub boundary.sv",
        FOUR,
        vec![
            (
                0,
                vec![logic(1, 0, 0), logic(8, 0xff, 0), logic(8, 1, 0)],
                vec![logic(9, 0x100, 0)],
            ),
            (
                1,
                vec![logic(1, 1, 0), logic(8, 0, 0), logic(8, 1, 0)],
                vec![logic(9, 0x1ff, 0)],
            ),
        ],
    );
}

#[test]
fn issue_1929_whole_packed_arrays_keep_every_element() {
    let a = logic(32, 0x1234_5678, 0);
    let b = logic(32, 0x89ab_cdef, 0x8000_0000);
    exchange(
        "-s ArrayMux boundary.sv",
        FOUR,
        vec![
            (
                0,
                vec![logic(1, 0, 0), a.clone(), b.clone()],
                vec![b.clone()],
            ),
            (1, vec![logic(1, 1, 0), a.clone(), b], vec![a]),
        ],
    );
}

#[test]
fn issue_1929_vector_and_packed_struct_specializations_merge_bitwise() {
    let mut steps = Vec::new();
    for (tick, sel, mask, value, merged) in [
        (0, 1, 1, 0xae, 0x06),
        (1, 0, 0, 0xaa, 0),
        (2, 1, 0, 0xac, 0),
    ] {
        let y = logic(8, value, merged);
        steps.push((
            tick,
            vec![logic(1, sel, mask), logic(8, 0xac, 0), logic(8, 0xaa, 0)],
            vec![y.clone(), y],
        ));
    }
    exchange("-s PackedTypes boundary.sv", FOUR, steps);
}

#[test]
fn issue_1929_pure_function_arm_uses_real_unknown_semantics() {
    use PortValue::Real;
    exchange(
        "-s MuxGain boundary.sv",
        OFFER,
        vec![
            (
                0,
                vec![logic(1, 1, 1), Real(0.75)],
                vec![Real(0.), Real(0.)],
            ),
            (
                1,
                vec![logic(1, 1, 0), Real(0.75)],
                vec![Real(1.5), Real(1.5)],
            ),
            (
                2,
                vec![logic(1, 0, 0), Real(0.75)],
                vec![Real(0.), Real(1.)],
            ),
            (3, vec![logic(1, 1, 1), Real(0.5)], vec![Real(0.), Real(1.)]),
        ],
    );
}

#[test]
fn issue_2168_two_state_counters_start_at_zero_and_discard_unknowns() {
    // Exercise the reported fourth rise, then wrap the narrow counters.
    let steps = (0u64..=18)
        .map(|tick| {
            let rises = tick.div_ceil(2);
            // 1XZ, Z1X and a fully known value.
            let (a, b, converted) = [(6, 3, 4), (3, 5, 2), (7, 0, 7)][tick as usize % 3];
            (
                tick,
                vec![logic(1, tick & 1, 0), logic(3, a, b)],
                vec![
                    logic(1, rises & 1, 0),
                    logic(3, rises & 7, 0),
                    logic(32, rises, 0),
                    logic(6, (((3 * rises) & 7) << 3) | (rises & 7), 0),
                    logic(3, 7, 7),
                    logic(3, 0, 0),
                    logic(3, converted, 0),
                ],
            )
        })
        .collect();
    exchange("-s TwoState two_state.veryl", FOUR, steps);
}

#[test]
fn issue_2172_unsigned_preserves_signed_operations_before_widening() {
    // -112 gives 0xc8 and 0x00c8. Negative odd values also distinguish
    // arithmetic shift (round down) from division (truncate toward zero).
    let wide = [-(1i64 << 32), -3, -1, 0, 1, (1 << 32) - 1];
    let bits33 = |v: i64| (v as u64) & 0x1_ffff_ffff;
    let steps = [i8::MIN, -112, -111, -3, -2, -1, 0, 1, 2, 3, 126, i8::MAX]
        .into_iter()
        .enumerate()
        .map(|(tick, s)| {
            let w = wide[tick % wide.len()];
            (
                tick as u64,
                vec![logic(8, s as u8 as u64, 0), logic(33, bits33(w), 0)],
                vec![
                    logic(8, (s >> 1) as u8 as u64, 0),
                    logic(16, (s / 2) as u8 as u64, 0),
                    logic(33, bits33(w >> 1), 0),
                    logic(64, bits33(w / 2), 0),
                ],
            )
        })
        .collect();
    exchange("-s UnsignedCast unsigned.veryl", FOUR, steps);
}

#[test]
fn issue_2173_negative_struct_fields_preserve_upper_bits() {
    // Both -6 / 3 and -5 % 3 must pack as 01_1110. Also cross a 32-bit
    // boundary with a changing upper field to detect stale or leaked bits.
    let cases = [
        (-6, 3, -(1i64 << 32), 0),
        (-5, 3, -5, 0b10101),
        (-8, 1, -1, 0b01010),
        (-7, -3, 0, 0b10000),
        (0, 1, 1, 0b00001),
        (7, -3, 5, 0b11000),
        (7, 3, (1 << 32) - 1, 0b00111),
    ];
    let low4 = |v: i64| v as u64 & 0xf;
    let low33 = |v: i64| v as u64 & 0x1_ffff_ffff;
    let steps = cases
        .into_iter()
        .enumerate()
        .map(|(tick, (p, q, w, tag))| {
            (
                tick as u64,
                vec![
                    logic(4, low4(p), 0),
                    logic(4, low4(q), 0),
                    logic(33, low33(w), 0),
                    logic(5, tag, 0),
                ],
                vec![
                    logic(6, 0x10 | low4(p / q), 0),
                    logic(6, 0x10 | low4(p % q), 0),
                    logic(38, (tag << 33) | low33(w / 3), 0),
                    logic(38, (tag << 33) | low33(w % 3), 0),
                ],
            )
        })
        .collect();
    exchange("-s PackedDivision packed_division.veryl", FOUR, steps);
}
